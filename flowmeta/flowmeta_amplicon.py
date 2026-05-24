"""Amplicon (16S) analysis pipeline using QIIME2 for flowmeta."""

import subprocess
from pathlib import Path

from .utils import log_info, log_success, log_warning, log_error, print_colorful_message
from .flowmeta_base import FlowMetaError


# FlowMeta: Automated End-to-End Metagenomic Profiling Pipeline
# Author: Dongqiang Zeng
# Email: interlaken@smu.edu.cn
# Affiliation: Southern Medical University
def _run_cmd(cmd, log_file=None):
    log_info(f"Running: {cmd}")
    try:
        if log_file:
            with open(log_file, "a") as f:
                subprocess.run(cmd, shell=True, stdout=f, stderr=f, check=True)
        else:
            subprocess.run(cmd, shell=True, check=True)
    except subprocess.CalledProcessError:
        raise FlowMetaError(f"Command failed: {cmd}")


def _check_step_complete(flag_file):
    return Path(flag_file).exists()


def _mark_step_complete(flag_file):
    Path(flag_file).touch()
    log_success(f"Step completed: {flag_file}")


def detect_paired_end(input_dir):
    """Detect whether input directory contains paired-end FASTQ files."""
    files = list(Path(input_dir).glob("*.fastq.gz"))
    r1 = [f for f in files if "_R1" in f.name or "_1" in f.name]
    r2 = [f for f in files if "_R2" in f.name or "_2" in f.name]
    return len(r1) > 0 and len(r2) > 0 and len(r1) == len(r2)


class FlowMetaAmplicon:
    """16S amplicon analysis pipeline: import -> QC -> denoise -> taxonomy -> export."""

    def __init__(self, args):
        self.args = args
        self.outdir = Path(args.output_dir)
        self.outdir.mkdir(parents=True, exist_ok=True)
        self.is_paired = detect_paired_end(args.input_dir)
        log_info(f"Detected: {'PAIRED-END' if self.is_paired else 'SINGLE-END'}")

        # Auto trunc_len: single-end=140, paired-end=250; user can override
        if getattr(args, "trunc_len", 0) == 0:
            args.trunc_len = 250 if self.is_paired else 140
            log_info(f"Auto trunc_len: {args.trunc_len}")
        else:
            log_info(f"User trunc_len: {args.trunc_len}")

        self.qc_dir = self.outdir / "02-qc"
        self.trim_dir = self.outdir / "03-trim"
        self.denoise_dir = self.outdir / "04-denoise"
        self.tax_dir = self.outdir / "05-taxonomy"
        self.export_dir = self.outdir / "06-export"

        for d in [self.qc_dir, self.trim_dir, self.denoise_dir, self.tax_dir, self.export_dir]:
            d.mkdir(exist_ok=True)

    def step1_import(self):
        flag = self.qc_dir / "step1.done"
        if _check_step_complete(flag) and not self.args.force:
            log_info("Step1: Import already done")
            return
        manifest = self.qc_dir / "manifest.txt"
        demux_qza = self.qc_dir / "01-demux.qza"

        if self.is_paired:
            r1 = sorted(
                list(Path(self.args.input_dir).glob("*_R1*.fastq.gz"))
                + list(Path(self.args.input_dir).glob("*_1.fastq.gz"))
            )
            r2 = sorted(
                list(Path(self.args.input_dir).glob("*_R2*.fastq.gz"))
                + list(Path(self.args.input_dir).glob("*_2.fastq.gz"))
            )
            with open(manifest, "w") as f:
                f.write("sample-id\tforward-absolute-filepath\treverse-absolute-filepath\n")
                for f1, f2 in zip(r1, r2):
                    s = f1.name.replace("_R1.fastq.gz", "").replace("_1.fastq.gz", "")
                    f.write(f"{s}\t{f1}\t{f2}\n")
            cmd = (
                f"qiime tools import "
                f"--type 'SampleData[PairedEndSequencesWithQuality]' "
                f"--input-path {manifest} --output-path {demux_qza} "
                f"--input-format PairedEndFastqManifestPhred33V2"
            )
        else:
            fqs = sorted(Path(self.args.input_dir).glob("*.fastq.gz"))
            with open(manifest, "w") as f:
                f.write("sample-id\tabsolute-filepath\n")
                for fq in fqs:
                    s = fq.name.replace(".fastq.gz", "")
                    f.write(f"{s}\t{fq}\n")
            cmd = (
                f"qiime tools import "
                f"--type 'SampleData[SequencesWithQuality]' "
                f"--input-path {manifest} --output-path {demux_qza} "
                f"--input-format SingleEndFastqManifestPhred33V2"
            )

        _run_cmd(cmd, self.qc_dir / "step1.log")
        _mark_step_complete(flag)

    def step2_quality_filter(self):
        flag = self.trim_dir / "step2.done"
        if _check_step_complete(flag) and not self.args.force:
            log_info("Step2: Quality filter done")
            return
        demux = self.qc_dir / "01-demux.qza"
        trimmed = self.trim_dir / "03-trimmed-seqs.qza"
        cmd = (
            f"qiime quality-filter q-score "
            f"--i-demux {demux} "
            f"--o-filtered-sequences {trimmed} "
            f"--o-filter-stats {self.trim_dir}/filter-stats.qza"
        )
        _run_cmd(cmd, self.trim_dir / "step2.log")
        _mark_step_complete(flag)

    def step3_denoise(self):
        flag = self.denoise_dir / "step3.done"
        if _check_step_complete(flag) and not self.args.force:
            log_info("Step3: Denoise done")
            return
        trimmed = self.trim_dir / "03-trimmed-seqs.qza"
        demux = self.qc_dir / "01-demux.qza"
        table = self.denoise_dir / "06-table.qza"
        repseq = self.denoise_dir / "07-rep-seqs.qza"

        if self.args.method == "dada2":
            n_reads_learn = getattr(self.args, "n_reads_learn", 1000000)
            # DADA2 has built-in quality filtering; use demux directly
            input_qza = demux
            if self.is_paired:
                log_info("Using DADA2 (PAIRED-END MODE)")
                cmd = (
                    f"qiime dada2 denoise-paired "
                    f"--i-demultiplexed-seqs {input_qza} "
                    f"--p-trim-left-f 0 --p-trim-left-r 0 "
                    f"--p-trunc-len-f {self.args.trunc_len} --p-trunc-len-r {self.args.trunc_len} "
                    f"--p-max-ee-f 5 --p-max-ee-r 5 "
                    f"--p-n-threads {self.args.threads} "
                    f"--p-n-reads-learn {n_reads_learn} "
                    f"--o-table {table} "
                    f"--o-representative-sequences {repseq} "
                    f"--o-denoising-stats {self.denoise_dir}/stats.qza"
                )
            else:
                log_info("Using DADA2 (SINGLE-END MODE)")
                cmd = (
                    f"qiime dada2 denoise-single "
                    f"--i-demultiplexed-seqs {input_qza} "
                    f"--p-trim-left 0 --p-trunc-len {self.args.trunc_len} "
                    f"--p-max-ee 5 --p-n-threads {self.args.threads} "
                    f"--p-n-reads-learn {n_reads_learn} "
                    f"--o-table {table} "
                    f"--o-representative-sequences {repseq} "
                    f"--o-denoising-stats {self.denoise_dir}/stats.qza"
                )
            _run_cmd(cmd, self.denoise_dir / "step3.log")
        else:
            log_info("Using VSEARCH")
            cmd1 = (
                f"qiime vsearch dereplicate-sequences "
                f"--i-sequences {trimmed} "
                f"--o-dereplicated-table {self.denoise_dir}/tab.qza "
                f"--o-dereplicated-sequences {self.denoise_dir}/rep.qza"
            )
            cmd2 = (
                f"qiime vsearch cluster-features-de-novo "
                f"--i-table {self.denoise_dir}/tab.qza "
                f"--i-sequences {self.denoise_dir}/rep.qza "
                f"--p-perc-identity 0.97 --p-threads {self.args.threads} "
                f"--o-clustered-table {table} "
                f"--o-clustered-sequences {repseq}"
            )
            _run_cmd(cmd1, self.denoise_dir / "step3.log")
            _run_cmd(cmd2, self.denoise_dir / "step3.log")

        _mark_step_complete(flag)

    def step4_taxonomy(self):
        flag = self.tax_dir / "step4.done"
        if _check_step_complete(flag) and not self.args.force:
            log_info("Step4: Taxonomy done")
            return
        repseq = self.denoise_dir / "07-rep-seqs.qza"
        tax = self.tax_dir / "taxonomy.qza"
        cmd = (
            f"qiime feature-classifier classify-sklearn "
            f"--i-classifier {self.args.silva_db} "
            f"--i-reads {repseq} "
            f"--o-classification {tax} "
            f"--p-n-jobs 2 --p-reads-per-batch 1000"
        )
        _run_cmd(cmd, self.tax_dir / "step4.log")
        _mark_step_complete(flag)

    def step5_export(self):
        out = self.export_dir
        _run_cmd(
            f"qiime tools export --input-path {self.denoise_dir}/06-table.qza --output-path {out}",
            self.export_dir / "step5.log",
        )
        _run_cmd(
            f"biom convert -i {out}/feature-table.biom -o {out}/otu_table.tsv --to-tsv",
            self.export_dir / "step5.log",
        )
        _run_cmd(
            f"qiime tools export --input-path {self.tax_dir}/taxonomy.qza --output-path {out}",
            self.export_dir / "step5.log",
        )
        log_success("All export done")

    def run(self):
        print_colorful_message("===============================================", "blue")
        print_colorful_message(" flowmeta amplicon: 16S Analysis Pipeline (QIIME2)", "cyan")
        print_colorful_message("===============================================", "blue")

        self.step1_import()
        if self.args.method == "vsearch":
            self.step2_quality_filter()
        self.step3_denoise()
        self.step4_taxonomy()
        self.step5_export()

        log_success("flowmeta amplicon pipeline finished successfully")


# FlowMeta: Automated End-to-End Metagenomic Profiling Pipeline
# Author: Dongqiang Zeng
# Email: interlaken@smu.edu.cn
# Affiliation: Southern Medical University
def flowmeta_amplicon(
    input_dir,
    output_dir,
    method,
    silva_db,
    threads=16,
    trunc_len=0,
    n_reads_learn=1000000,
    force=False,
):
    """Run the 5-step amplicon pipeline end-to-end."""
    import argparse

    args = argparse.Namespace(
        input_dir=input_dir,
        output_dir=output_dir,
        method=method,
        silva_db=silva_db,
        threads=threads,
        trunc_len=trunc_len,
        n_reads_learn=n_reads_learn,
        force=force,
    )
    FlowMetaAmplicon(args).run()
