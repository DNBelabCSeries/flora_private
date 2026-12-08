use std::fs::File;
use std::marker::PhantomData;
use std::path::Path;

use anyhow::{Context, Result};
use serde::{de::DeserializeOwned, Serialize};
use tempfile::NamedTempFile;

pub(super) struct RowSpool<T> {
    writer: csv::Writer<NamedTempFile>,
    row: PhantomData<T>,
}

impl<T: Serialize + DeserializeOwned> RowSpool<T> {
    pub(super) fn new(dir: &Path) -> Result<Self> {
        let file = tempfile::Builder::new()
            .prefix("flora-row-spool-")
            .suffix(".csv")
            .tempfile_in(dir)
            .with_context(|| format!("create row spool in {}", dir.display()))?;
        let writer = csv::WriterBuilder::new()
            .has_headers(false)
            .from_writer(file);
        Ok(Self {
            writer,
            row: PhantomData,
        })
    }

    pub(super) fn push(&mut self, row: &T) -> Result<()> {
        self.writer
            .serialize(row)
            .with_context(|| format!("write row spool {}", self.writer.get_ref().path().display()))
    }

    pub(super) fn reader(&mut self) -> Result<csv::DeserializeRecordsIntoIter<File, T>> {
        self.writer.flush().with_context(|| {
            format!("flush row spool {}", self.writer.get_ref().path().display())
        })?;
        let file = self.writer.get_ref();
        let reader = file
            .reopen()
            .with_context(|| format!("reopen row spool {}", file.path().display()))?;
        Ok(csv::ReaderBuilder::new()
            .has_headers(false)
            .from_reader(reader)
            .into_deserialize())
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[derive(Debug, PartialEq, serde::Serialize, serde::Deserialize)]
    struct DebugRow {
        index: usize,
        read_id: String,
        score: Option<u32>,
    }

    #[test]
    fn keeps_debug_rows_in_order_across_multiple_readers() {
        let dir = tempfile::tempdir().unwrap();
        let mut spool = RowSpool::new(dir.path()).unwrap();
        let expected: Vec<_> = (0..1024)
            .map(|index| DebugRow {
                index,
                read_id: format!("read-{index},\"quoted\"\nsecond line\t细胞"),
                score: (index % 2 == 0).then_some(index as u32),
            })
            .collect();
        for row in &expected {
            spool.push(row).unwrap();
        }

        let mut first = spool.reader().unwrap();
        assert_eq!(first.next().unwrap().unwrap(), expected[0]);
        let second = spool
            .reader()
            .unwrap()
            .collect::<csv::Result<Vec<_>>>()
            .unwrap();
        assert_eq!(second, expected);
        let remainder = first.collect::<csv::Result<Vec<_>>>().unwrap();
        assert_eq!(remainder, expected[1..]);
    }

    #[test]
    fn empty_spool_reads_and_cleans_up_its_own_file() {
        let dir = tempfile::tempdir().unwrap();
        let other = dir.path().join("keep-me");
        std::fs::write(&other, "owned by the caller").unwrap();
        {
            let mut spool = RowSpool::<DebugRow>::new(dir.path()).unwrap();
            assert!(spool.reader().unwrap().next().is_none());
            assert_eq!(std::fs::read_dir(dir.path()).unwrap().count(), 2);
        }
        assert_eq!(std::fs::read_dir(dir.path()).unwrap().count(), 1);
        assert_eq!(
            std::fs::read_to_string(other).unwrap(),
            "owned by the caller"
        );
    }

    #[test]
    fn reports_missing_scratch_directory() {
        let dir = tempfile::tempdir().unwrap();
        assert!(RowSpool::<DebugRow>::new(&dir.path().join("missing")).is_err());
    }
}
