---
name: flowmeta
description: >
  Microbiome analysis with FlowMeta pipeline — shotgun metagenomics (WGS) and 16S amplicon.
  Use this skill whenever the user mentions metagenomics, microbiome, microbial community,
  16S rRNA, amplicon sequencing, shotgun sequencing, whole-genome shotgun, taxonomic profiling,
  Kraken2, Bracken, DADA2, VSEARCH, QIIME2, host removal, host depletion, OTU table, ASV,
  SILVA, species abundance, or wants to analyze FASTQ files for microbial composition or
  diversity. Also use when the user has sequencing data and wants to know what microbes are
  present, or asks about microbial diversity, even if they don't mention FlowMeta by name.
---

# FlowMeta — Microbiome Analysis Pipeline

FlowMeta is an end-to-end bioinformatics pipeline for microbiome analysis. It has two modes:

- **`flowmeta base`**: 10-step shotgun metagenomics pipeline (fastp → Bowtie2 → Kraken2/Bracken → host filtering → matrix merge)
- **`flowmeta amplicon`**: 5-step 16S amplicon pipeline (QIIME2 import → QC → DADA2/VSEARCH denoise → taxonomy → export)

Both modes support checkpointing so runs can be resumed after failures.

## Step 1: Identify the Analysis Type

Determine which pipeline the user needs based on their description:

| Signal | Pipeline |
|--------|----------|
| WGS, whole-genome shotgun, metagenomics, Kraken2, Bracken, host removal, species abundance from shotgun | `flowmeta base` |
| 16S, 18S, ITS, amplicon, DADA2, VSEARCH, QIIME2, ASV, OTU clustering, SILVA | `flowmeta amplicon` |

If unclear, ask the user: "What type of sequencing was done — whole-genome shotgun or 16S amplicon?"

## Step 2: Verify Environment and Prerequisites

Before constructing any command, verify the environment is ready.

### Conda environment
```bash
source /home/bio/miniconda3/etc/profile.d/conda.sh 2>/dev/null; conda activate flowmeta
which flowmeta
```

If `flowmeta` is not installed:
```bash
conda env create -f environment.yml
conda activate flowmeta
pip install flowmeta
```

### Tool check — shotgun (`flowmeta base`)
```bash
which fastp bowtie2 samtools kraken2 bracken pigz seqkit
```
Requires two databases:
- **Bowtie2 host index**: a path prefix with `.bt2` files (e.g., `/db/GRCh38_noalt_as/GRCh38_noalt_as`)
- **Kraken2 database**: a directory containing `hash.k2d`, `opts.k2d`, `taxo.k2d`

### Tool check — amplicon (`flowmeta amplicon`)
```bash
which qiime
```
Requires:
- **SILVA classifier QZA** file (e.g., `/db/silva138_classifier.qza`)

### DADA2 R dependency (common pitfall)
```bash
R -e 'library(dada2); cat("dada2 OK\n")'
```
If this fails or DADA2 later errors with "Error matrix is NULL":
```bash
R -e 'if (!requireNamespace("BiocManager", quietly=TRUE)) install.packages("BiocManager", repos="https://cloud.r-project.org"); BiocManager::install("GenomeInfoDbData", ask=FALSE, update=FALSE)'
```

## Step 3: Construct and Run the Command

### Shotgun Metagenomics

```bash
flowmeta base \
    --input_dir <RAW_DIR> \
    --output_dir <OUT_DIR> \
    --db_bowtie2 <BT2_INDEX> \
    --db_kraken <K2_DB> \
    --threads <N> \
    --project_prefix <PREFIX>
```

**Key parameters to discuss with the user:**

| Flag | Default | When to adjust |
|------|---------|----------------|
| `--threads` | 32 | Match available cores |
| `--project_prefix` | (none) | Adds label to merged outputs, e.g. `PROJECT-` |
| `--se` | auto | Force single-end mode |
| `--batch` | 2 | Parallel sample batches; increase for many samples |
| `--step N` | all | Resume from step N (1–10) after a failure |
| `--step_only` | off | With `--step`, run only that step |
| `--force` | off | Ignore checkpoints, rerun everything |
| `--check_result` | off | Enable integrity checks on steps 2 and 4 |
| `--skip_host_extract` | off | Skip host FASTQ export (step 5) |
| `--no_shm` | off | Disable Kraken2 RAM caching |
| `--kraken_confidence` | 0.2 | Pass a 0-1 threshold to kraken2 (pass `0` to disable). Changing it invalidates existing `06-tax/` results — rerun with `--force` from step 7 |
| `--bracken_read_len` | 150 | Bracken `-r` read length (must match `database<N>mers.kmer_distrib` in DB) |
| `--min_count` | 10 | Bracken `-t` minimum read threshold (official Bracken default 10) |
| `--fastp_retries` / `--host_retries` / `--kraken_retries` | 3 | Per-sample retries when fastp, host removal or Kraken2/Bracken fails |

**10-step workflow:**
1. fastp QC and trimming → `02-qc/`
2. FASTQ integrity check (needs `--check_result`)
3. Bowtie2 host removal → `03-hr/` + `04-bam/`
4. Host-removed FASTQ check (needs `--check_result`)
5. Optional host read extraction → `05-host/`
6. Kraken2 DB staging to shared memory
7. Kraken2 classification → Bracken Genus/Species tables on the full-spectrum report (host reads still included) → `06-tax/`
8. Kraken report validation (the report is the step-7 checkpoint: an existing report is kept and only missing Bracken tables are recomputed)
9. Host taxa dropped from the full-spectrum reports and from the step-7 Bracken tables (fractions renormalised to 1) → `07-taxnh/`; Bracken is not rerun
10. Matrix merging of the `07-taxnh/` results into per-rank matrices (`kraken_count_*`, `bracken_count_*`, `bracken_fraction_*`, `diversity_*`) → `08-merge/`

### 16S Amplicon

```bash
# DADA2 (recommended — produces exact ASVs)
flowmeta amplicon \
    --input_dir <RAW_DIR> \
    --output_dir <OUT_DIR> \
    --method dada2 \
    --silva_db <SILVA_QZA> \
    --threads <N>

# VSEARCH (97% OTU clustering)
flowmeta amplicon \
    --input_dir <RAW_DIR> \
    --output_dir <OUT_DIR> \
    --method vsearch \
    --silva_db <SILVA_QZA> \
    --threads <N>
```

**Key parameters:**

| Flag | Default | When to adjust |
|------|---------|----------------|
| `--method` | required | `dada2` for ASVs, `vsearch` for 97% OTUs |
| `--trunc_len` | 0 (auto) | Auto: 250 paired-end, 140 single-end. Override only if user specifies. |
| `--n_reads_learn` | 1,000,000 | DADA2 error model training reads |
| `--force` | off | Rerun completed steps |

**DADA2 vs VSEARCH decision:**
- **DADA2**: best for fresh sequencing data with real, variable quality scores
- **VSEARCH**: use when data has flat quality scores (common with SRA downloads where all Q=30), or when user explicitly wants 97% OTU clustering

The pipeline auto-detects paired-end vs single-end from filenames (`_R1`/`_R2` or `_1`/`_2`).

**5-step workflow:**
1. FASTQ → QIIME2 artifact → `02-qc/`
2. Quality filtering (VSEARCH only; DADA2 has built-in QC) → `03-trim/`
3. Denoise: DADA2 denoise-paired/single OR VSEARCH dereplicate + cluster → `04-denoise/`
4. Taxonomy classification (sklearn) → `05-taxonomy/`
5. Export OTU table + taxonomy TSV → `06-export/`

## Step 4: Handle Failures and Resume

### Resume from a specific step
```bash
# Resume shotgun pipeline from step 7
flowmeta base --step 7 --input_dir ... --output_dir ... --db_bowtie2 ... --db_kraken ...

# Run only step 7
flowmeta base --step 7 --step_only --input_dir ... --output_dir ... --db_bowtie2 ... --db_kraken ...
```
Resuming step 7 keeps existing Kraken2 reports and only recomputes missing Bracken tables; add `--force` to reclassify. Step 9 needs the step-7 Bracken tables and stops with a clear error when they are missing. Step 10 only reads `07-taxnh/`: `--step 10 --force` rebuilds `08-merge/` (e.g. after upgrading a run from < 0.5.0) without touching Kraken2/Bracken results. Run directories written by flowmeta ≤ 0.3.x must first be relabelled with `tools/migrate_layout_v0.4.0.sh <OUT_DIR>` (`06-ku/07-bracken/08-ku2/09-mpa` → `06-tax/07-taxnh/08-merge`).

### Common errors

| Error | Cause | Fix |
|-------|-------|-----|
| DADA2 "Error matrix is NULL" | Flat quality scores (all Q=30, common from SRA) | Use `--method vsearch` |
| DADA2 GenomeInfoDbData missing | Incomplete R install | Reinstall: `BiocManager::install("GenomeInfoDbData")` |
| "Input must be a valid sequence table" | trunc_len too short for paired-end merge | Use auto (250 for PE) or increase |
| Kraken2 DB not found | Wrong path or missing .k2d files | Verify `hash.k2d`, `opts.k2d`, `taxo.k2d` exist |
| bowtie2 index not found | Not built | `bowtie2-build reference.fna prefix` |
| "Step 9 requires the Genus/Species Bracken tables produced by step 7" | Step 7 did not finish, or the run directory still uses the ≤ 0.3.x layout | Relabel old runs with `tools/migrate_layout_v0.4.0.sh`, then rerun with `--step 7` |
| Empty OTU table | No reads pass quality filters | Check fastp reports, try lower `--trunc_len` |

## Step 5: Database Setup Reference

If the user doesn't have databases, help them set up:

### Kraken2 database
```bash
wget https://genome-idx.s3.amazonaws.com/kraken/k2_standard_08gb.tar.gz
tar -xzf k2_standard_08gb.tar.gz -C /path/to/kraken2_db
# Point --db_kraken to the extracted directory
```

### Bowtie2 host index (human GRCh38)
```bash
# Download GRCh38 reference
wget https://ftp.ncbi.nlm.nih.gov/genomes/all/GCA/000/001/405/GCA_000001405.28_GRCh38.p13/GCA_000001405.28_GRCh38.p13_genomic.fna.gz
gunzip GCA_000001405.28_GRCh38.p13_genomic.fna.gz
# Remove alt scaffolds and patches
seqkit grep -rvp "alt|PATCH" GCA_000001405.28_GRCh38.p13_genomic.fna > GRCh38_noalt.fna
# Build index
bowtie2-build GRCh38_noalt.fna GRCh38_noalt_as/GRCh38_noalt_as
```

### SILVA classifier (amplicon)
```bash
# Download from https://www.arb-silva.de/ then train:
qiime feature-classifier fit-classifier-naive-bayes \
    --i-reference-reads silva-138-99-seqs.qza \
    --i-reference-taxonomy silva-138-99-tax.qza \
    --o-classifier silva138_classifier.qza
```

## Step 6: Interpret Results

### Shotgun outputs (`08-merge/`, flowmeta ≥ 0.5.0)
Shared layout `name`, `taxonomy_id`, then one column per sample (sorted by sample id); all values come from the host-filtered `07-taxnh/`:
- `kraken_count_{genus,species}.txt` — Kraken2 clade read counts (integer; taxon + descendants, not re-estimated)
- `kraken_count_lineage.txt` — all-rank lineage table (`d__…|…|s__…` + sample columns, integer clade counts); the only place family/order/class counts exist
- `bracken_count_{genus,species}.txt` — Bracken `new_est_reads`
- `bracken_fraction_{genus,species}.txt` — the same counts as a per-sample fraction (5 decimals; host rows dropped, each column sums to 1)
- `diversity_{genus,species}.txt` — per-sample alpha diversity (`Sample_ID`, Shannon, Simpson, Berger-Parker, Fisher's alpha, …)
- `step10.task.complete` — checkpoint flag (prefixed with `--project_prefix` when given, as are all tables above)

Runs made by flowmeta < 0.5.0 instead contain `1-combine_mpa_std.txt`, `2-combined_bracken_results_*.txt` and `count_separated/`; rerun `--step 10 --force` to get the layout above.

### Amplicon outputs (`06-export/`)
- `otu_table.tsv` — feature (ASV/OTU) abundance table
- `taxonomy.tsv` — taxonomic classification per feature

These outputs can be used directly with downstream tools: phyloseq (R), vegan (R), MicrobiomeAnalyst, STAMP, LEfSe, etc.
