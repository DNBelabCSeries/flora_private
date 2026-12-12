[![English](https://img.shields.io/badge/Language-English-2563eb)](README.md)
[![中文](https://img.shields.io/badge/Language-中文-0f766e)](README_zh-CN.md)

# Flora

Flora is an end-to-end workflow for full-length single-cell RNA sequencing. It is optimized for MGI C4 single-cell libraries sequenced with the Cyclone long-read platform.

Flora performs:

- full-length cDNA identification, orientation, trimming, and chimeric-read rescue;
- dual-end barcode extraction, correction, merging, and cell assignment;
- UMI extraction and directional clustering;
- gene and isoform expression matrix generation;
- RNA QC and saturation analysis;
- Scanpy RNA clustering and UMAP visualization;
- generation of a self-contained HTML report.

[Glycine](https://github.com/CycloneSEQ-Bioinformatics/Glycine) is integrated into Flora. Users do not need to install Glycine separately or provide `--glycine-bin-dir`.

## Platform

For native execution, the current binary release requires:

- Linux x86_64;
- glibc at or above the `required_glibc` value in the release's `BUILD_INFO.txt`;
- Conda, Miniforge, Mambaforge, or Micromamba;
- Python 3.11, installed by the bundled environment file.

The release is not compatible with macOS, ARM Linux, or Windows.

Check the system architecture and glibc version before downloading:

```bash
uname -m
ldd --version | head -n 1
```

The expected architecture is `x86_64`. Use the Singularity procedure below if
the host's glibc is older than the release requires.

## Download

Open [GitHub Releases](https://github.com/brilliantlee2/Flora/releases) and
download these two files from the latest release:

```text
Flora-<version>-linux-x86_64.tar.gz
Flora-<version>-linux-x86_64.tar.gz.sha256
```

Set `version` to the downloaded version. Verify the archive before extracting it.

```bash
version=0.1.5
archive="Flora-${version}-linux-x86_64.tar.gz"
sha256sum -c "${archive}.sha256" &&
  tar -xzf "$archive" &&
  cd "Flora-${version}-linux-x86_64"
```

## Install the runtime environment

```bash
export LANG=C.UTF-8
export LC_ALL=C.UTF-8
export PYTHONUTF8=1

conda env create -f environment.yml
conda activate flora
./flora setup-tools
```

Verify the installation:

```bash
python --version
samtools --version
minimap2 --version
bedtools --version

./flora --version
./flora --help
./flora mixed --help
./flora glycine --help
```

For this release, `./flora --version` should print `flora 0.1.5`. Check the
executable you will use for analysis, especially if you have older copies. The
version is also recorded in the archive's `BUILD_INFO.txt`.

`./flora setup-tools` downloads Bonefish CPU 0.5.0 and builds the same-start
StringTie 2.2.2. It verifies the SHA-256 checksums of the archives listed in the
bundled `runtime-tools.json`. Flora automatically finds the installed binaries
under `${XDG_DATA_HOME:-$HOME/.local/share}/flora/tools`. Set `FLORA_TOOLS_DIR`
before setup and workflow runs to use a different directory.

Flora uses Bonefish for genome alignment by default. Use
`--genome-aligner minimap2` to select minimap2. The ONT feature backend uses
minimap2 for transcript remapping with either genome aligner. Select existing
binaries with `--bonefish-bin` or `--stringtie-bin`.

`--bonefish-seam-retry` is experimental and off by default. It requires an
explicit `--bonefish-bin` pointing to a patched Bonefish 0.5.0 executable.
`setup-tools` installs the standard build.

Large temporary files use `<out-dir>/.flora-scratch` by default. Use
`--ont-temp-dir /path/to/scratch` to choose another filesystem. For ONT feature
assignment, see `logs/04_gene.log` for scratch space and storage errors.

The embedded Python modules require Python 3.11. If Flora reports
`Bad magic number in .pyc file`, reactivate the Flora environment and check
that `python3 --version` shows 3.11.x.

For reproducible runs, always provide the 10 bp barcode whitelist explicitly with `--barcode-list-10bp /path/to/BC_1536.txt`. Automatic discovery of a whitelist placed next to the executable is not guaranteed in the current release.

## Use Singularity

For older HPC systems such as glibc 2.17 hosts, build a Singularity SIF on a
separate Linux x86_64 build machine and copy the resulting single SIF to the
cluster. The container uses Ubuntu 22.04 with glibc 2.35, so Flora no longer
depends directly on the host's older glibc. The host must still be able to run
Singularity, and the build machine must support `--fakeroot`; running the final
SIF normally does not require root.

The build machine needs network access for Ubuntu packages, Conda dependencies,
and tool archives. The matching SIF recipe uses `flora setup-tools` to install
Bonefish CPU 0.5.0 and same-start StringTie 2.2.2 in `/opt/flora/tools`.
The resulting image supplies the workflow's Conda environment and tools. Pass
`--genome-aligner minimap2` to select the image's minimap2 for genome alignment.

### 1. Create the build directory

```bash
mkdir -p flora_singularity_build
cd flora_singularity_build
```

Run the remaining commands from this directory.

### 2. Download the Flora release archive

Open [GitHub Releases](https://github.com/brilliantlee2/Flora/releases), download
the archive and checksum matching the version referenced by `Flora.def`, and
save or copy both files into the new `flora_singularity_build` directory. These
commands use version 0.1.5, which matches the accompanying `Flora.def`:

```text
Flora-0.1.5-linux-x86_64.tar.gz
Flora-0.1.5-linux-x86_64.tar.gz.sha256
```

Verify the archive from inside the build directory:

```bash
sha256sum -c Flora-0.1.5-linux-x86_64.tar.gz.sha256
```

Do not extract the archive for the SIF build. `Flora.def` copies and extracts it
inside the image automatically.

### 3. Download Flora.def

Still inside `flora_singularity_build`, run:

```bash
wget https://raw.githubusercontent.com/brilliantlee2/Flora/main/Flora.def
```

Check that the archive named in `Flora.def` under `%files` matches the local
archive before building. For older releases, use their matching recipe.

### 4. Prepare the Ubuntu 22.04 base SIF

The following commands create the validated Ubuntu 22.04/glibc 2.35 base SIF
from the Docker image:

```bash
docker run --rm quay.io/nf-core/ubuntu:22.04 \
  bash -c 'cat /etc/os-release; getconf GNU_LIBC_VERSION'

docker save quay.io/nf-core/ubuntu:22.04 \
  -o flora-base-ubuntu22.04.tar

singularity build --fakeroot \
  flora-base-ubuntu22.04.sif \
  docker-archive://flora-base-ubuntu22.04.tar
```

If the build host cannot access the Docker socket, run `docker save` on a
machine with Docker access, then copy `flora-base-ubuntu22.04.tar` into the
current build directory. Do not make `/var/run/docker.sock` world-writable. If
`flora-base-ubuntu22.04.sif` is already available, place it in the build
directory and skip this step.

### 5. Download the Miniforge installer

```bash
curl -L --fail --retry 5 --retry-delay 5 \
  -o Miniforge3-Linux-x86_64.sh \
  https://mirror.nju.edu.cn/github-release/conda-forge/miniforge/LatestRelease/Miniforge3-Linux-x86_64.sh
```

### 6. Check the build inputs

The `flora_singularity_build` directory should now contain at least:

```text
Flora.def
Flora-0.1.5-linux-x86_64.tar.gz
Flora-0.1.5-linux-x86_64.tar.gz.sha256
Miniforge3-Linux-x86_64.sh
flora-base-ubuntu22.04.sif
```

The `.sha256` file is used only for verification; the other four files are the
actual SIF build inputs.

### 7. Build and validate the final SIF

```bash
env -u LD_LIBRARY_PATH \
singularity build --fakeroot \
  Flora-0.1.5-linux-x86_64.sif \
  Flora.def

singularity test --cleanenv Flora-0.1.5-linux-x86_64.sif
singularity run --cleanenv Flora-0.1.5-linux-x86_64.sif --version  # Expected: flora 0.1.5
```

Bind the directories containing inputs, references, and outputs for a real run:

```bash
singularity run --cleanenv \
  --bind /data:/data \
  Flora-0.1.5-linux-x86_64.sif \
  --fastq /data/sample.fastq.gz \
  --barcode-list-10bp /data/BC_1536.txt \
  --ref-dir /data/GRCh38_flora \
  --out-dir /data/sample_output \
  --sample-id sample
```

If the cluster provides Apptainer, replace `singularity` with `apptainer` in
the commands above.

## Prepare a reference

`--ref-dir` must contain:

```text
reference/
├── genome.fa
├── genes.gtf
├── genes.bed
└── chrom_sizes.tsv
```

Generate the auxiliary files with:

```bash
samtools faidx genome.fa
paftools.js gff2bed -j genes.gtf > genes.bed
cut -f1,2 genome.fa.fai | sort -V > chrom_sizes.tsv
```

`paftools.js` is distributed with minimap2 and runs with the `k8` JavaScript
interpreter.

Chromosome or contig names must match across `genome.fa`, `genes.gtf`, `genes.bed`, and `chrom_sizes.tsv`. For example, do not mix `chr1` with `1` between files. An explicit `--isoform-gtf` can be supplied when the isoform annotation differs from `genes.gtf`; otherwise Flora reuses `genes.gtf`.

A prebuilt splice index supplied with `--genome-mmi` must match the reference
FASTA. Bonefish needs a regular cDNA FASTQ for a multi-part index. Add
`--full-output` for that case so Flora writes the cDNA FASTQ before alignment.

## Analyze raw FASTQ

The integrated Glycine stage runs automatically:

```bash
./flora \
  --fastq /data/sample.fastq.gz \
  --barcode-list-10bp /data/BC_1536.txt \
  --ref-dir /data/GRCh38_flora \
  --out-dir ./sample_output \
  --sample-id sample
```

For chunked sequencing output, provide multiple files after one `--fastq`:

```bash
./flora \
  --fastq /data/sample_1.fastq.gz /data/sample_2.fastq.gz /data/sample_10.fastq.gz \
  --barcode-list-10bp /data/BC_1536.txt \
  --ref-dir /data/GRCh38_flora \
  --out-dir ./sample_output \
  --sample-id sample
```

Alternatively, let Flora discover `.fastq.gz` and `.fq.gz` files at the top
level of a directory. The filename check is case-insensitive.

```bash
./flora --fastq-dir /data/sample_chunks \
  --barcode-list-10bp /data/BC_1536.txt \
  --ref-dir /data/GRCh38_flora \
  --out-dir ./sample_output \
  --sample-id sample
```

Glycine runs up to 10 files concurrently by default and shares a total budget
of 64 threads across them. Override these independently with
`--glycine-jobs` and `--glycine-threads`. Flora writes one merged
`*.full-length-plus-rescued.fq.gz` and one merged
`*.identifying_statistic.txt`; counts are summed and percentages are
recalculated from the merged totals.

## Analyze an existing full-length FASTQ

```bash
./flora \
  --skip-glycine \
  --full-length-fastq /data/sample.full-length-plus-rescued.fq.gz \
  --barcode-list-10bp /data/BC_1536.txt \
  --ref-dir /data/GRCh38_flora \
  --out-dir ./sample_output \
  --sample-id sample
```

## Mixed-species analysis

```bash
./flora mixed \
  --skip-glycine \
  --full-length-fastq /data/mixed.full-length-plus-rescued.fq.gz \
  --barcode-list-10bp /data/BC_1536.txt \
  --ref-dir /data/merged_reference \
  --out-dir ./mixed_output \
  --sample-id mixed_sample
```

Mixed-species runs add a Barnyard QC section to the HTML report and write
`qc/barnyard_qc/barnyard_summary.tsv` and `qc/barnyard_qc/barnyard_per_cell.tsv`.

## Measured resource usage

A monitored memory-optimized `flora mixed --skip-glycine` run used a 149 GB compressed full-length FASTQ containing 138,615,368 reads. With 32 workflow threads and 16 cluster threads, the process tree completed in approximately 884 minutes (14 h 44 min). The observed peak PSS was 94.964 GiB and the observed peak summed RSS was 94.973 GiB.

## Outputs

Flora writes to `--out-dir` and uses `--sample-id` as the file prefix.
For `--out-dir ./sample_output --sample-id sample`, open
`./sample_output/qc/sample.single_cell_report.html`. The main files from a
successful run in default light-output mode are listed relative to `--out-dir`.

| Path | Contents |
| --- | --- |
| `qc/<sample>.single_cell_report.html`, `qc/metrics_summary.xlsx` | HTML report and metrics workbook. |
| `qc/<sample>.rna_qc_metrics.tsv`, `qc/<sample>.per_cell_qc.tsv`, `qc/<sample>.saturation.tsv` | RNA QC, per-cell metrics, and saturation data. |
| `qc/<sample>.parameters.tsv` | Effective workflow settings. |
| `matrix/<sample>.gene_expression.tsv`, `matrix/<sample>.isoform_expression.tsv` | Gene and isoform expression. |
| `matrix/<sample>.rna_cluster.tsv` | RNA clustering and UMAP coordinates, when available. |
| `matrix/<sample>.filtered.tagged.sorted.bam`, `matrix/<sample>.filtered.tagged.sorted.bam.bai` | Final tagged alignment and index. |
| `upstream/barcode_to_cell.csv` | Barcode-to-cell mapping. |
| `glycine/<sample>.full-length-plus-rescued.fq.gz` | Full-length reads when Glycine runs with its default output path. |
| `logs/` | Stage logs. Start with `01_alignment.log` for alignment and `04_gene.log` for feature assignment. |

The default ONT feature backend also writes
`transcriptome/<sample>.transcriptome.fa.gz`,
`transcriptome/<sample>.transcriptome.gtf.gz`, and
`transcriptome/tool_versions.json`. Its MEX paths under `matrix/` are listed
below.

| Matrix | Raw UMI counts | Filtered, normalized expression |
| --- | --- | --- |
| Gene | `<sample>.gene_raw_feature_bc_matrix/` | `<sample>.gene_processed_feature_bc_matrix/` |
| Transcript | `<sample>.transcript_raw_feature_bc_matrix/` | `<sample>.transcript_processed_feature_bc_matrix/` |

Each MEX directory contains `matrix.mtx.gz`, `features.tsv.gz`, and
`barcodes.tsv.gz` with Flora cell IDs. `--skip-isoform` omits isoform expression
and transcript MEX matrices.
`--upstream-only` stops after barcode and cell assignment and reports the
files available under `upstream/`.

After a successful light-output run, Flora removes intermediates such as the
aligned BAM and read-level assignment tables, then removes an empty
`alignment/` directory.

Single- and mixed-species ONT workflows write
`alignment/<sample>.filtered.cb_ur.sorted.bam` and its index by default. In
light-output mode, Flora removes both after GN/TX assignment and indexing
succeed, before UMI clustering. Allow disk space for the intermediate BAM
while GN/TX output is being written. The tagging stage loads the read tags
into memory.

In light-output mode, use `--ont-inline-cb-ur` to reduce tagger memory and
avoid writing the separate BAM. Inline tagging uses a temporary SQLite
read-tag index in the scratch directory. `--no-ont-inline-cb-ur` explicitly
selects the separate BAM. In ONT runs, `--save-intermediate` and
`--full-output` retain the separate CB/UR BAM and its index.

- `--save-intermediate` retains debugging files, including the trimmed cDNA FASTQ and aligned BAM.
- `--full-output` also writes matched, unmatched, and cell-assigned FASTQs under `upstream/`.
- `--remove-final-bam` removes the workflow BAMs and indexes under `alignment/` and `matrix/` after successful completion, including the final tagged BAM. This takes precedence over either retention option for those files. Saved BAMs under `transcriptome/intermediates/` follow the intermediate-retention settings.

## Support

Please report reproducible problems through [GitHub Issues](https://github.com/brilliantlee2/Flora/issues). Include the Flora version, command, operating system, input size, requested resources, and the relevant stage log. Do not upload private FASTQ/BAM data.

## License notices

No project-wide license has been declared for Flora. The integrated Glycine component retains its MIT license and attribution; third-party notices are included in every release archive.

## GitHub release files

Keep only the README files, `Flora.def`, release notes, and license files in the
Git repository. Upload at least these assets to each formal GitHub Release:

```text
Flora-<version>-linux-x86_64.tar.gz
Flora-<version>-linux-x86_64.tar.gz.sha256
```

A prebuilt SIF and its `.sha256` may be added as optional Release assets. Do not
upload the base SIF, Docker tar, Miniforge installer, Conda environment, or any
private source code to the public repository.
