use std::collections::HashSet;
use std::fs::File;
use std::io::Read;
use std::path::{Path, PathBuf};

use anyhow::{Context, Result};
use clap::Parser;
use flate2::read::MultiGzDecoder;

#[derive(Debug, Parser)]
#[command(
    version,
    about = "Prepare Sockeye-style read tag table from Flora assigned reads"
)]
struct Cli {
    /// Assigned reads (.csv, .tsv, or either compressed with gzip)
    #[arg(long)]
    input: PathBuf,

    #[arg(long)]
    output: PathBuf,

    #[arg(long = "read-id-col", default_value = "read_id")]
    read_id_col: String,

    #[arg(long = "cell-col", default_value = "cell_id")]
    cell_col: String,

    #[arg(long = "umi-primary-col", default_value = "putative_umi_5p")]
    umi_primary_col: String,

    #[arg(long = "umi-backup-col", default_value = "putative_umi")]
    umi_backup_col: String,

    #[arg(long = "barcode-5p-col", default_value = "BC5n")]
    barcode_5p_col: String,

    #[arg(long = "barcode-3p-col", default_value = "BC3n")]
    barcode_3p_col: String,
}

pub fn main() -> Result<()> {
    let cli = Cli::parse();
    run(cli)
}

fn run(cli: Cli) -> Result<()> {
    let compressed = cli
        .input
        .extension()
        .and_then(|extension| extension.to_str())
        == Some("gz");
    let extension = if compressed {
        cli.input
            .file_stem()
            .and_then(|name| Path::new(name).extension())
    } else {
        cli.input.extension()
    };
    let delimiter = if extension.and_then(|suffix| suffix.to_str()) == Some("csv") {
        b','
    } else {
        b'\t'
    };
    let file = File::open(&cli.input).with_context(|| format!("read {}", cli.input.display()))?;
    let input: Box<dyn Read> = if compressed {
        Box::new(MultiGzDecoder::new(file))
    } else {
        Box::new(file)
    };
    let mut reader = csv::ReaderBuilder::new()
        .delimiter(delimiter)
        .from_reader(input);
    let headers = reader.headers()?.clone();

    let read_idx = required_idx(&headers, &cli.read_id_col)?;
    let cell_idx = required_idx(&headers, &cli.cell_col)?;
    let umi_primary_idx = required_idx(&headers, &cli.umi_primary_col)?;
    let umi_backup_idx = required_idx(&headers, &cli.umi_backup_col)?;
    let barcode_5p_idx = required_idx(&headers, &cli.barcode_5p_col)?;
    let barcode_3p_idx = required_idx(&headers, &cli.barcode_3p_col)?;

    let mut writer = csv::WriterBuilder::new()
        .delimiter(b'\t')
        .from_path(&cli.output)
        .with_context(|| format!("write {}", cli.output.display()))?;
    writer.write_record([
        "read_id",
        "cell_id",
        "barcode_5p",
        "barcode_3p",
        "barcode_dual",
        "umi_primary",
        "umi_backup",
        "umi_for_clustering",
    ])?;

    let mut seen = HashSet::new();
    for record in reader.records() {
        let record = record?;
        let read_id = clean(record.get(read_idx));
        let cell_id = clean(record.get(cell_idx));
        let barcode_5p = clean(record.get(barcode_5p_idx));
        let barcode_3p = clean(record.get(barcode_3p_idx));
        let umi_primary = clean(record.get(umi_primary_idx));
        let umi_backup = clean(record.get(umi_backup_idx));
        let umi_for_clustering = if umi_primary.is_empty() {
            umi_backup.clone()
        } else {
            umi_primary.clone()
        };
        if read_id.is_empty() || cell_id.is_empty() || umi_for_clustering.is_empty() {
            continue;
        }
        if !seen.insert(read_id.clone()) {
            continue;
        }
        let barcode_dual = format!("{barcode_5p}+{barcode_3p}");
        writer.write_record([
            read_id,
            cell_id,
            barcode_5p,
            barcode_3p,
            barcode_dual,
            umi_primary,
            umi_backup,
            umi_for_clustering,
        ])?;
    }
    writer.flush()?;
    Ok(())
}

fn required_idx(headers: &csv::StringRecord, name: &str) -> Result<usize> {
    headers
        .iter()
        .position(|header| header == name)
        .with_context(|| format!("missing required column: {name}"))
}

fn clean(value: Option<&str>) -> String {
    value.unwrap_or("").trim().to_string()
}

#[cfg(test)]
mod tests {
    use super::*;
    use flate2::{write::GzEncoder, Compression};
    use std::{fs, io::Write};

    #[test]
    fn plain_and_gzip_assignments_produce_the_same_tags() -> Result<()> {
        let directory = tempfile::tempdir()?;
        let expected = concat!(
            "read_id\tcell_id\tbarcode_5p\tbarcode_3p\tbarcode_dual\tumi_primary\tumi_backup\tumi_for_clustering\n",
            "q1\tcell_1\t\tBC3\t+BC3\t\tU3\tU3\n",
            "q2\tcell_2\tBC5\t\tBC5+\tU5\tU3\tU5\n",
        );
        let rows = [
            [
                "read_id",
                "cell_id",
                "putative_umi_5p",
                "putative_umi",
                "BC5n",
                "BC3n",
            ],
            ["q1", "cell_1", "", "", "", "BC3"],
            [" q1 ", " cell_1 ", "", " U3 ", "", " BC3 "],
            ["q1", "other_cell", "different", "", "BC5", ""],
            ["q2", "cell_2", "U5", "U3", "BC5", ""],
        ];
        for (delimiter, extension) in [(b',', "csv"), (b'\t', "tsv")] {
            let mut writer = csv::WriterBuilder::new()
                .delimiter(delimiter)
                .from_writer(Vec::new());
            for row in rows {
                writer.write_record(row)?;
            }
            let table = writer.into_inner()?;
            for gzip in [false, true] {
                let name = if gzip {
                    format!("assignments.{extension}.gz")
                } else {
                    format!("assignments.{extension}")
                };
                let input = directory.path().join(name);
                let output = directory.path().join("tags.tsv");
                if gzip {
                    let mut file = fs::File::create(&input)?;
                    for chunk in table.chunks(table.len() / 2) {
                        let mut encoder = GzEncoder::new(&mut file, Compression::fast());
                        encoder.write_all(chunk)?;
                        encoder.finish()?;
                    }
                } else {
                    fs::write(&input, &table)?;
                }
                run(Cli::try_parse_from([
                    "prepare_read_tags",
                    "--input",
                    input.to_str().unwrap(),
                    "--output",
                    output.to_str().unwrap(),
                ])?)
                .with_context(|| format!("convert {}", input.display()))?;
                assert_eq!(fs::read_to_string(output)?, expected, "{}", input.display());
            }
        }
        Ok(())
    }
}
