# FlowMeta: Automated End-to-End Metagenomic & Amplicon Profiling Pipeline

**FlowMeta** packages two end-to-end bioinformatics workflows into a single Python package that can be deployed on any Linux/WSL environment:

- **`flowmeta base`** (shotgun metagenomics): 10-step pipeline covering fastp → Bowtie2 → Kraken2/Bracken → host-taxid filtering → per-rank matrix merge.
- **`flowmeta amplicon`** (16S amplicon): 5-step pipeline covering QIIME2 import → QC → denoise (DADA2/VSEARCH) → taxonomy classification → export.

Each processing phase writes checkpoint flags so you can resume or re-run individual stages with confidence.

## Highlights

- End-to-end orchestration for both shotgun metagenomic and 16S amplicon workflows.
- Auto-detection of paired-end vs single-end reads with optimal `trunc_len` defaults.
- Supports both DADA2 (ASV) and VSEARCH (97% OTU) denoising for amplicon data.
- Smart checkpointing (`SAMPLE.task.complete` per sample, `step10.task.complete` for the shotgun merge step, `stepN.done` per amplicon step) for incremental runs.
- Shared-memory (optional) caching for Kraken2 databases.
- Configurable project prefix applied to merged outputs.
- Detailed per-step logs stored alongside generated data.

## Graphical Abstract

![Graphical Abstract](docs/FlowMeta-workflow.png)

## Installation

### Option A: From environment.yml (recommended)

```bash
conda env create -f environment.yml
conda activate flowmeta
pip install flowmeta
```

### Option B: Manual setup

```bash
conda create -n flowmeta python=3.9 -y
conda activate flowmeta

# Shotgun metagenomics tools (flowmeta base)
conda install -c bioconda fastp bowtie2 samtools kraken2 bracken -y
conda install -c conda-forge scipy pandas pigz seqkit -y

# 16S amplicon tools — QIIME2 + all plugins (flowmeta amplicon)
# Note: q2-dada2 automatically pulls in R (4.3.x) and the dada2 R package
conda install -c qiime2 -c conda-forge -c bioconda \
    qiime2 q2cli q2-types q2-quality-filter q2-dada2 \
    q2-feature-classifier q2-vsearch q2-taxa biom-format -y

# Install flowmeta
pip install flowmeta
```

### Post-install: verify DADA2 R dependencies

DADA2 requires R packages (`dada2`, `GenomeInfoDbData`) that may not install correctly via conda. Verify:

```bash
R -e 'library(dada2); cat("dada2 OK\n")'
```

If you see `Error in library(dada2)` or DADA2 fails with "Error matrix is NULL" at runtime:

```bash
# Fix: reinstall GenomeInfoDbData from Bioconductor
R -e 'if (!requireNamespace("BiocManager", quietly=TRUE)) install.packages("BiocManager", repos="https://cloud.r-project.org"); BiocManager::install("GenomeInfoDbData", ask=FALSE, update=FALSE)'
```

### Validate

```bash
flowmeta -h
```

### Verified dependency versions

| Component | Version |
| --- | --- |
| Python | 3.9.x |
| R | 4.3.3 |
| QIIME2 plugins (q2-*) | 2024.5.0 |
| DADA2 (R) | 1.30.0 |
| Rcpp / RcppParallel | 1.1.0 / 5.1.9 |
| GenomeInfoDbData | 1.2.11 |

External executables for shotgun mode: fastp, bowtie2, samtools, kraken2, bracken, pigz, seqkit.

## Quick Start

### Shotgun Metagenomics (`flowmeta base`)

```bash
# Subcommand mode (recommended)
flowmeta base \
    --input_dir /mnt/data/01-raw \
    --output_dir /mnt/data/flowmeta-out \
    --db_bowtie2 /mnt/db/GRCh38_noalt_as/GRCh38_noalt_as \
    --db_kraken /mnt/db/k2ppf \
    --threads 8 \
    --project_prefix SMOOTH-

# Legacy mode (backward compatible)
flowmeta_base \
    --input_dir /mnt/data/01-raw \
    --output_dir /mnt/data/flowmeta-out \
    --db_bowtie2 /mnt/db/GRCh38_noalt_as/GRCh38_noalt_as \
    --db_kraken /mnt/db/k2ppf \
    --threads 8 \
    --project_prefix SMOOTH-
```

### 16S Amplicon (`flowmeta amplicon`)

```bash
# DADA2 denoising (auto-detects paired/single-end, auto trunc_len)
flowmeta amplicon \
    --input_dir /mnt/data/16S-raw \
    --output_dir /mnt/data/16S-out \
    --method dada2 \
    --silva_db /mnt/db/silva16s/silva138_classifier.qza \
    --threads 16

# VSEARCH denoising (OTU clustering at 97%)
flowmeta amplicon \
    --input_dir /mnt/data/16S-raw \
    --output_dir /mnt/data/16S-out \
    --method vsearch \
    --silva_db /mnt/db/silva16s/silva138_classifier.qza \
    --threads 16

# Override trunc_len manually (0 = auto: 140 for single-end, 250 for paired-end)
flowmeta amplicon \
    --input_dir /mnt/data/16S-raw \
    --output_dir /mnt/data/16S-out \
    --method dada2 \
    --silva_db /mnt/db/silva16s/silva138_classifier.qza \
    --threads 16 \
    --trunc_len 200

# Standalone command (also available)
flowmeta_amplicon \
    --input_dir /mnt/data/16S-raw \
    --output_dir /mnt/data/16S-out \
    --method dada2 \
    --silva_db /mnt/db/silva16s/silva138_classifier.qza \
    --threads 16
```

## CLI Reference

### `flowmeta base` — Shotgun Metagenomics

| Flag | Description |
| --- | --- |
| `--input_dir` | Directory containing raw FASTQ files (paired `_1.fastq.gz`/`_2.fastq.gz`). |
| `--output_dir` | Target workspace; creates `02-qc` … `08-merge`. |
| `--db_bowtie2` | Path prefix of the host Bowtie2 index. |
| `--db_kraken` | Kraken2 database directory (must include `hash.k2d`, `opts.k2d`, `taxo.k2d`). |
| `--threads` | Worker threads per sample (default 32). |
| `--batch` | Samples processed in parallel for fastp/Kraken (default 2). |
| `--fastp_retries` / `--host_retries` / `--kraken_retries` | Retries per sample when fastp (+ integrity check), Bowtie2 host removal or Kraken2/Bracken fails (default 3 each). |
| `--fastp_length_required` | fastp `--length_required`, minimum read length (default 50). |
| `--suffix1` / `--suffix2` | Read 1 / Read 2 FASTQ suffixes used for pairing (default `_1.fastq.gz` / `_2.fastq.gz`). |
| `--bracken_read_len` | Bracken read length `-r` (default 150; must match `database<N>mers.kmer_distrib` in Kraken2 DB). |
| `--min_count` | Bracken minimum read threshold `-t` (default 10). |
| `--skip_integrity_checks` | Skip FASTQ integrity checks. |
| `--check_result` | Enable integrity checks (Steps 2 and 4). |
| `--kraken_confidence` | 0–1 threshold passed to kraken2 `--confidence` (default `0.2`; pass `0` to disable). Changing it invalidates existing Step 7+ outputs — rerun with `--force`. |
| `--project_prefix` | Label prepended to merged outputs (e.g. `SMOOTH-`). |
| `--force` | Recompute even if checkpoint markers exist. |
| `--step` | Resume from step N (1–10). |
| `--step_only` | With `--step`, run only that step and stop. |
| `--skip_host_extract` | Skip samtools host FASTQ extraction (Step 5). |
| `--no_shm`/`--shm_path` | Control Kraken2 shared-memory caching. |
| `--se` | Treat input as single-end reads. |
| `--dry_run` / `--print_config` | Print the resolved config (JSON for `--print_config`) and exit without running. |

### `flowmeta amplicon` — 16S Amplicon

| Flag | Description |
| --- | --- |
| `--input_dir` | Directory containing FASTQ files (paired or single-end, auto-detected). |
| `--output_dir` | Target workspace; creates `02-qc` … `06-export`. |
| `--method` | Denoising method: `dada2` or `vsearch` (required). |
| `--silva_db` | Path to SILVA classifier QZA file (required). |
| `--threads` | Number of threads (default 16). |
| `--trunc_len` | DADA2 truncation length. `0` = auto: 140 for single-end, 250 for paired-end (default 0). |
| `--n_reads_learn` | Number of reads for DADA2 error model training (default 1000000). |
| `--force` | Ignore step completion markers and rerun. |

## Step Maps

### Shotgun Metagenomics (10 Steps)

| Step | Purpose |
| --- | --- |
| 1 | fastp trimming and QC. |
| 2 | fastp integrity verification (requires `--check_result`). |
| 3 | Bowtie2 host depletion. |
| 4 | Host-removed FASTQ integrity check (requires `--check_result`). |
| 5 | Optional samtools host-read export. |
| 6 | Stage Kraken2 DB to shared memory. |
| 7 | Kraken2 classification, then Bracken at Genus/Species level on the full-spectrum report (host reads still included) → `06-tax/`. |
| 8 | Kraken report validation. |
| 9 | Host-taxid filtering of the reports and of the Step 7 Bracken tables (fractions renormalised to 1) → `07-taxnh/`. |
| 10 | Merge the `07-taxnh` results into per-rank matrices: `kraken_count_{genus,species}`, `kraken_count_lineage`, `bracken_{count,fraction}_{genus,species}`, `diversity_{genus,species}` → `08-merge/`. |

### 16S Amplicon

| Step | DADA2 | VSEARCH | Output |
| --- | --- | --- | --- |
| 1 | Import FASTQ into QIIME2 artifact | Import FASTQ into QIIME2 artifact | `02-qc/01-demux.qza` |
| 2 | *(skipped — DADA2 has built-in QC)* | Quality filtering (q-score) | `03-trim/03-trimmed-seqs.qza` |
| 3 | DADA2 denoise-paired/single | VSEARCH dereplicate + 97% OTU | `04-denoise/06-table.qza`, `07-rep-seqs.qza` |
| 4 | Taxonomy classification (sklearn) | Taxonomy classification (sklearn) | `05-taxonomy/taxonomy.qza` |
| 5 | Export OTU table + taxonomy TSV | Export OTU table + taxonomy TSV | `06-export/otu_table.tsv`, `taxonomy.tsv` |

> **Note (DADA2):** Input FASTQ files must have real, variable quality scores. Data with uniform/flat quality scores (e.g. some SRA downloads where all Q=30) will cause DADA2's error rate estimation to fail. VSEARCH is not affected by this limitation.

## Output Layout

### Shotgun Metagenomics

```
02-qc/            # fastp outputs + integrity checks
03-hr/            # host-removed FASTQ
04-bam/           # Bowtie2 BAM/indices
05-host/          # optional host reads (samtools)
06-tax/           # Kraken2 reports + Bracken Genus/Species tables + diversity (host reads still included)
07-taxnh/         # Host-filtered reports + Bracken Genus/Species tables (host rows dropped, fractions renormalised) + diversity
08-merge/         # Merged per-rank matrices (host-filtered; see table below)
```

`08-merge/` tables (shared layout `name`, `taxonomy_id`, one column per sample; the lineage and diversity tables start with `taxonomy` / `Sample_ID` instead):

| File | Content |
| --- | --- |
| `kraken_count_genus.txt`, `kraken_count_species.txt` | Kraken2 clade read counts at genus / species (integer; taxon + descendants, not re-estimated). Rows lacking the rank in a sample are `0`. |
| `kraken_count_lineage.txt` | All-rank lineage table (`d__…|…|s__…`, integer clade counts): the per-sample `*.nohuman.kraken.mpa.std.txt` files merged. |
| `bracken_count_genus.txt`, `bracken_count_species.txt` | Bracken `new_est_reads` per genus / species. |
| `bracken_fraction_genus.txt`, `bracken_fraction_species.txt` | `new_est_reads` divided by the sample's microbial total (5 decimals; sums to 1 per sample). |
| `diversity_genus.txt`, `diversity_species.txt` | Alpha-diversity metrics per sample (`Sample_ID`, `Shannon_Diversity`, …). |
| `step10.task.complete` | Checkpoint flag (`[<prefix>]step10.task.complete` with `--project_prefix`). |

All values come from `07-taxnh/`: rows of the host lineage are dropped, Kraken2 counts keep their original clade totals (in the lineage table, ancestors such as `root` still include human reads), only Bracken fractions are renormalised. Higher ranks (family/order/class) are available only through the lineage table.

### 16S Amplicon

```
02-qc/            # QIIME2 demux artifact + manifest
03-trim/          # Quality-filtered sequences
04-denoise/       # Feature table + representative sequences
05-taxonomy/      # Taxonomy classification
06-export/        # otu_table.tsv + taxonomy.tsv
```

## Reference Databases

### Kraken2 (shotgun)
- Download pre-built libraries: <https://benlangmead.github.io/aws-indexes/k2>
- Extract and point `--db_kraken` to the directory containing `hash.k2d`, `opts.k2d`, `taxo.k2d`.

### Bowtie2 (shotgun host reference)
```bash
wget https://ftp.ncbi.nlm.nih.gov/genomes/all/GCA/000/001/405/GCA_000001405.28_GRCh38.p13/GCA_000001405.28_GRCh38.p13_genomic.fna.gz
gunzip GCA_000001405.28_GRCh38.p13_genomic.fna.gz
seqkit grep -rvp 'alt|PATCH' GCA_000001405.28_GRCh38.p13_genomic.fna > GRCh38_noalt.fna
bowtie2-build GRCh38_noalt.fna GRCh38_noalt_as/GRCh38_noalt_as
```

### SILVA (amplicon taxonomy)
- Download SILVA reference sequences and taxonomy from <https://www.arb-silva.de/>
- Train a classifier compatible with your sklearn version:
```bash
qiime feature-classifier fit-classifier-naive-bayes \
    --i-reference-reads silva-138-99-seqs.qza \
    --i-reference-taxonomy silva-138-99-tax.qza \
    --o-classifier silva138_classifier.qza
```

## Claude Code Skill

FlowMeta ships with a **Claude Code skill** that lets you run both pipelines through natural language. After installing the package:

```bash
flowmeta install-skill
```

This copies the skill to `~/.claude/skills/flowmeta/`. Then in Claude Code, type `/flowmeta` to invoke it. Example prompts:

- "I have paired-end FASTQ files in /data/raw, run shotgun metagenomics with Kraken2"
- "Analyze my 16S amplicon data using DADA2, the FASTQ files are in /data/16S"
- "My DADA2 run failed with Error matrix is NULL, what should I do?"

The skill guides Claude through environment verification, command construction, troubleshooting, and result interpretation.

## Build & Publish

```bash
pip install build
python -m build --wheel
ls dist/
```

## Documentation

- Companion README (中文操作指南): [`README.zh.md`](README.zh.md)
- HTML tutorial: [`docs/tutorial.html`](docs/tutorial.html)

## Release Notes

### 0.5.1

- Fixed `Fisher's alpha` being reported as `NA` on NumPy ≥ 2: the solver hands its equation a 1-element array, which NumPy ≥ 2 refuses to convert inside `math.log()`, and step 9 fell back to `NA`. NumPy 1.x results are unchanged.

### 0.5.0

- **`08-merge` rebuilt as per-rank matrices** with one shared layout: `name`, `taxonomy_id`, then one column per sample (samples sorted by id).
  - `kraken_count_genus.txt` / `kraken_count_species.txt` — Kraken2 clade read counts (integer; taxon + descendants, not re-estimated).
  - `kraken_count_lineage.txt` — all-rank lineage table (per-sample MPA reports merged; replaces `1-combine_mpa_std.txt`).
  - `bracken_count_{genus,species}.txt` / `bracken_fraction_{genus,species}.txt` — Bracken `new_est_reads` and its per-sample fraction (sums to 1 per sample).
  - `diversity_genus.txt` / `diversity_species.txt` — alpha-diversity table (`Sample_ID` + one column per metric).
- Removed: `2-combined_bracken_results_*.txt` (interleaved `_num`/`_frac` columns), `count_separated/count_data_{C,O,F,G,S}.csv`, `01-/02-<project>-diversity.*.txt`. The merge checkpoint flag is now `step10.task.complete` (was `step6.task.complete`).
- Step 10 no longer shells out to `helper/kraken2otu.py`; it reads the `07-taxnh` outputs directly. Regenerate `08-merge` of an existing run with `flowmeta base --step 10 --force` (Kraken2/Bracken are not re-run).

### 0.4.0

- **Output directories renamed**: `06-ku` / `07-bracken` / `08-ku2` / `09-mpa` → `06-tax` / `07-taxnh` / `08-merge`. Each Bracken table now sits next to the Kraken2 report it was computed from.
- **Bracken at Genus and Species only** (`SAMPLE.g.bracken`, `SAMPLE.s.bracken`). Family/Order tables and the merged family/order matrices are no longer produced.
- **The Kraken2 report is the Step 7 checkpoint**: an existing report is kept and only missing Bracken tables are recomputed; `*.kraken.output.txt` may be deleted after a run.
- `--enable_bracken_step7` was removed (Bracken always runs in Step 7). Step 9 no longer runs Bracken: it drops host-lineage rows from the Step 7 tables and renormalises the fractions.
- Runs produced by ≤ 0.3.x can be relabelled in place: `tools/migrate_layout_v0.4.0.sh <output_dir>` (old directories are archived with a sha256 manifest first).

## Support

**Dongqiang Zeng** · interlaken@smu.edu.cn

GitHub: <https://github.com/SkinMicrobe/FlowMeta>
