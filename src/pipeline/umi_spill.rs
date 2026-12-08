use std::cmp::Reverse;
use std::collections::BinaryHeap;
use std::fs::File;
use std::io::{self, BufRead, BufReader, BufWriter, Read, Write};
use std::mem::size_of;
use std::path::Path;

use anyhow::{Context, Result};
use rustc_hash::FxHashMap as HashMap;
use tempfile::{NamedTempFile, TempDir, TempPath};

const BUFFER_BYTES: usize = 32 * 1024 * 1024;
const MERGE_FAN_IN: usize = 16;
const IO_BUFFER_BYTES: usize = 256 * 1024;

type Pair = (String, String);
type Entry = (Pair, String);

/// Count exactly distinct canonical UMIs for each pair without retaining every key in RAM.
pub(super) struct UmiSpill {
    // Run slots are grouped by merge level, with fewer than MERGE_FAN_IN files per level.
    runs: Vec<Vec<TempPath>>,
    directory: TempDir,
    buffer: Vec<Entry>,
    buffer_bytes: usize,
    buffer_limit: usize,
}

impl UmiSpill {
    pub(super) fn new(scratch: &Path) -> Result<Self> {
        Self::with_buffer_limit(scratch, BUFFER_BYTES)
    }

    fn with_buffer_limit(scratch: &Path, buffer_limit: usize) -> Result<Self> {
        let directory = tempfile::Builder::new()
            .prefix("flora-pair-umis-")
            .tempdir_in(scratch)
            .with_context(|| format!("create pair UMI scratch under {}", scratch.display()))?;
        Ok(Self {
            runs: Vec::new(),
            directory,
            buffer: Vec::new(),
            buffer_bytes: 0,
            buffer_limit,
        })
    }

    pub(super) fn insert(&mut self, pair: &Pair, umi: String) -> Result<()> {
        let bytes = size_of::<Entry>() + pair.0.len() + pair.1.len() + umi.capacity();
        if self.buffer_bytes + bytes > self.buffer_limit {
            self.flush().context("spill pair UMI keys to scratch")?;
        }
        self.buffer.push((pair.clone(), umi));
        self.buffer_bytes += bytes;
        Ok(())
    }

    pub(super) fn finish(mut self) -> Result<HashMap<Pair, usize>> {
        let mut counts = HashMap::default();
        if self.runs.is_empty() {
            self.buffer.sort_unstable();
            self.buffer.dedup();
            for (pair, _) in self.buffer {
                *counts.entry(pair).or_default() += 1;
            }
            return Ok(counts);
        }

        self.flush()
            .context("spill final pair UMI keys to scratch")?;
        drop(self.buffer);
        let mut runs: Vec<_> = self.runs.into_iter().flatten().collect();
        while runs.len() > MERGE_FAN_IN {
            let mut tail = runs.split_off(MERGE_FAN_IN);
            tail.push(merge_to_run(self.directory.path(), &runs).context("merge pair UMI runs")?);
            runs = tail;
        }
        merge_entries(&runs, |(pair, _)| {
            if let Some(count) = counts.get_mut(pair) {
                *count += 1;
            } else {
                counts.insert(pair.clone(), 1);
            }
            Ok(())
        })
        .context("count distinct UMIs from scratch runs")?;
        Ok(counts)
    }

    fn flush(&mut self) -> io::Result<()> {
        if self.buffer.is_empty() {
            return Ok(());
        }
        self.buffer.sort_unstable();
        self.buffer.dedup();
        let mut temp = NamedTempFile::new_in(self.directory.path())?;
        {
            let mut writer = BufWriter::with_capacity(IO_BUFFER_BYTES, temp.as_file_mut());
            for entry in self.buffer.drain(..) {
                write_entry(&mut writer, &entry)?;
            }
            writer.flush()?;
        }
        self.buffer_bytes = 0;
        let mut run = temp.into_temp_path();
        for level in &mut self.runs {
            level.push(run);
            if level.len() < MERGE_FAN_IN {
                return Ok(());
            }
            run = merge_to_run(self.directory.path(), level)?;
            level.clear();
        }
        self.runs.push(vec![run]);
        Ok(())
    }
}

fn merge_to_run(scratch: &Path, runs: &[TempPath]) -> io::Result<TempPath> {
    let mut file = NamedTempFile::new_in(scratch)?;
    {
        let mut writer = BufWriter::with_capacity(IO_BUFFER_BYTES, file.as_file_mut());
        merge_entries(runs, |entry| write_entry(&mut writer, entry))?;
        writer.flush()?;
    }
    Ok(file.into_temp_path())
}

fn merge_entries(
    runs: &[TempPath],
    mut emit: impl FnMut(&Entry) -> io::Result<()>,
) -> io::Result<()> {
    let mut readers = Vec::with_capacity(runs.len());
    let mut heap = BinaryHeap::new();
    for (index, run) in runs.iter().enumerate() {
        let mut reader = BufReader::with_capacity(IO_BUFFER_BYTES, File::open(run)?);
        if let Some(entry) = read_entry(&mut reader)? {
            heap.push(Reverse((entry, index)));
        }
        readers.push(reader);
    }

    let mut previous = None;
    while let Some(Reverse((entry, index))) = heap.pop() {
        if previous.as_ref() != Some(&entry) {
            emit(&entry)?;
            previous = Some(entry);
        }
        if let Some(next) = read_entry(&mut readers[index])? {
            heap.push(Reverse((next, index)));
        }
    }
    Ok(())
}

fn write_entry(writer: &mut impl Write, ((left, right), umi): &Entry) -> io::Result<()> {
    for field in [left, right, umi] {
        let size = u32::try_from(field.len())
            .map_err(|error| io::Error::new(io::ErrorKind::InvalidInput, error))?;
        writer.write_all(&size.to_le_bytes())?;
        writer.write_all(field.as_bytes())?;
    }
    Ok(())
}

fn read_entry(reader: &mut impl BufRead) -> io::Result<Option<Entry>> {
    if reader.fill_buf()?.is_empty() {
        return Ok(None);
    }
    Ok(Some((
        (read_field(reader)?, read_field(reader)?),
        read_field(reader)?,
    )))
}

fn read_field(reader: &mut impl Read) -> io::Result<String> {
    let mut size = [0; 4];
    reader.read_exact(&mut size)?;
    let mut data = vec![0; u32::from_le_bytes(size) as usize];
    reader.read_exact(&mut data)?;
    String::from_utf8(data).map_err(|error| io::Error::new(io::ErrorKind::InvalidData, error))
}

#[cfg(test)]
mod tests {
    use super::{UmiSpill, MERGE_FAN_IN};
    use anyhow::Result;

    #[test]
    fn exact_counts_across_sorted_runs_and_merge_levels() -> Result<()> {
        let scratch = tempfile::tempdir()?;
        let first = ("AAC".to_string(), "GGT".to_string());
        let second = ("GGT".to_string(), "TTT".to_string());
        let mut spill = UmiSpill::with_buffer_limit(scratch.path(), 1)?;
        for i in 0..500 {
            let umi = match i % 3 {
                0 => "AA|TT",
                1 => "",
                _ => "C|N",
            };
            spill.insert(&first, umi.to_string())?;
            spill.insert(&second, "AA|TT".to_string())?;
        }
        assert!(spill.runs.len() >= 3);
        assert!(spill.runs.iter().map(Vec::len).sum::<usize>() > MERGE_FAN_IN);

        let counts = spill.finish()?;

        assert_eq!(counts.len(), 2);
        assert_eq!(counts.get(&first), Some(&3));
        assert_eq!(counts.get(&second), Some(&1));
        assert_eq!(scratch.path().read_dir()?.count(), 0);
        Ok(())
    }

    #[test]
    fn exact_counts_without_spilling() -> Result<()> {
        let scratch = tempfile::tempdir()?;
        let pair = ("AA".to_string(), "AA".to_string());
        let mut spill = UmiSpill::new(scratch.path())?;
        spill.insert(&pair, "A|".to_string())?;
        spill.insert(&pair, "|A".to_string())?;
        spill.insert(&pair, "A|".to_string())?;
        assert_eq!(spill.finish()?.get(&pair), Some(&2));
        Ok(())
    }
}
