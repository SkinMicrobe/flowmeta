"""Command-line interface for flowmeta pipeline."""

import argparse
import json
import sys
from pathlib import Path
from .flowmeta_base import flowmeta_base, DEFAULT_SUFFIX1, DEFAULT_SUFFIX2


# FlowMeta: Automated End-to-End Metagenomic Profiling Pipeline
# Author: Dongqiang Zeng
# Email: interlaken@smu.edu.cn
# Affiliation: Southern Medical University
def _version():
    return "0.3.1"


def build_base_parser(prog=None, add_help=True):
    """Build argument parser for the base (metagenomic) pipeline."""
    if prog is None:
        prog = "flowmeta base"

    parser = argparse.ArgumentParser(
        prog=prog,
        description="Run the integrated flowmeta metagenomic pipeline",
        formatter_class=argparse.ArgumentDefaultsHelpFormatter,
        add_help=add_help,
        epilog=(
            "Step map: 1 fastp QC; 2 fastp integrity check (requires --check_result and no --skip_integrity_checks); "
            "3 Bowtie2 host removal; 4 host-removal integrity check; 5 optional host read export; "
            "6 Kraken2 DB copy to shared memory (disable with --no_shm); "
            "7 Kraken2/Bracken classification; 8 report validation; 9 re-Bracken on full-spectrum reports + host-taxid filtering; "
            "10 merge OTU/MPA/Bracken matrices. Use --step N to resume from a specific step."
        ),
    )
    if add_help:
        parser.add_argument("-v", "--version", action="version", version=f"{prog} {_version()}")
    parser.add_argument("--input_dir", required=True, help="Directory containing raw FASTQ files")
    parser.add_argument("--output_dir", required=True, help="Directory to write pipeline outputs")
    parser.add_argument("--db_bowtie2", required=True, help="Path prefix to Bowtie2 host index")
    parser.add_argument("--db_kraken", required=True, help="Path to Kraken2 database")
    parser.add_argument("--threads", type=int, default=32, help="Threads per process")
    parser.add_argument("--batch", type=int, default=2, help="Sample batch size for fastp/Kraken parallelism")
    parser.add_argument("--se", action="store_true", help="Treat input as single-end; default expects paired-end suffix1/suffix2")
    parser.add_argument("--fastp_retries", type=int, default=3, help="Retries when fastp or integrity check fails")
    parser.add_argument("--host_retries", type=int, default=3, help="Retries when Bowtie2 host removal fails")
    parser.add_argument("--kraken_retries", type=int, default=3, help="Retries when Kraken2/Bracken fails")
    parser.add_argument("--kraken_confidence", type=float, default=0.2, help="kraken2 --confidence score threshold (0-1); default 0.2 (pass 0 to disable)")
    parser.add_argument("--enable_bracken_step7", action="store_true", help="Enable Bracken during step 7; default runs Kraken2 only in step 7")
    parser.add_argument("--fastp_length_required", type=int, default=50, help="fastp --length_required (minimum read length)")
    parser.add_argument("--bracken_read_len", type=int, default=150, help="Bracken read length (-r); must match database<N>mers.kmer_distrib in Kraken2 DB")
    parser.add_argument("--min_count", type=int, default=10, help="Bracken minimum read threshold (-t) for abundance re-estimation")
    parser.add_argument("--suffix1", default=DEFAULT_SUFFIX1, help="Read1 FASTQ suffix for pairing")
    parser.add_argument("--suffix2", default=DEFAULT_SUFFIX2, help="Read2 FASTQ suffix for pairing")
    parser.add_argument("--skip_host_extract", action="store_true", help="Skip samtools host-read export (step 5)")
    parser.add_argument("--skip_integrity_checks", action="store_true", help="Skip all integrity checks for speed; overrides --check_result")
    parser.add_argument("--force", action="store_true", help="Ignore .task.complete markers and rerun steps")
    parser.add_argument("--project_prefix", default="", help="Prefix merged outputs in step 10 to label projects")
    parser.add_argument("--no_shm", action="store_true", help="Do not copy Kraken2 DB to shared memory (step 6)")
    parser.add_argument("--shm_path", default=None, help="Shared-memory path for Kraken2 DB cache (default: /dev/shm/<db_name>); ignored with --no_shm")
    parser.add_argument("--check_result", action="store_true", help="Enable integrity checks for steps 2/4; disabled if --skip_integrity_checks is set")
    parser.add_argument("--dry_run", action="store_true", help="Print resolved config and exit without running steps")
    parser.add_argument("--print_config", action="store_true", help="Print parsed configuration as JSON for record/repro")
    parser.add_argument("--step_only", action="store_true", help="When combined with --step, run only that single step and stop; default runs subsequent steps too")
    parser.add_argument(
        "--step",
        type=int,
        help="Start from logical step N (1-10); default runs full pipeline from step 1",
    )
    return parser


def build_amplicon_parser(prog=None, add_help=True):
    """Build argument parser for the amplicon (16S) pipeline."""
    if prog is None:
        prog = "flowmeta amplicon"

    parser = argparse.ArgumentParser(
        prog=prog,
        description="Run the flowmeta amplicon 16S analysis pipeline (QIIME2)",
        formatter_class=argparse.ArgumentDefaultsHelpFormatter,
        add_help=add_help,
    )
    if add_help:
        parser.add_argument("-v", "--version", action="version", version=f"{prog} {_version()}")
    parser.add_argument("--input_dir", required=True, help="Input FASTQ folder")
    parser.add_argument("--output_dir", required=True, help="Output folder")
    parser.add_argument("--method", choices=["dada2", "vsearch"], required=True, help="Denoise method: dada2 or vsearch")
    parser.add_argument("--silva_db", required=True, help="SILVA classifier QZA file path")
    parser.add_argument("--threads", type=int, default=16, help="Number of threads")
    parser.add_argument("--trunc_len", type=int, default=0, help="DADA2 truncation length (0=auto: 140 single-end, 250 paired-end)")
    parser.add_argument("--n_reads_learn", type=int, default=1000000, help="Number of reads for DADA2 error model training")
    parser.add_argument("--force", action="store_true", help="Ignore step completion markers and rerun")
    return parser


def _install_skill():
    """Install the FlowMeta Claude Code skill to ~/.claude/skills/."""
    import shutil

    skill_src = Path(__file__).parent / "skill" / "SKILL.md"
    if not skill_src.exists():
        print(f"Error: skill source not found at {skill_src}", file=sys.stderr)
        return 1

    skill_dir = Path.home() / ".claude" / "skills" / "flowmeta"
    skill_dir.mkdir(parents=True, exist_ok=True)
    skill_dst = skill_dir / "SKILL.md"

    shutil.copy2(skill_src, skill_dst)
    print(f"FlowMeta skill installed to {skill_dst}")
    print("You can now invoke it in Claude Code with: /flowmeta")
    return 0


# FlowMeta: Automated End-to-End Metagenomic Profiling Pipeline
# Author: Dongqiang Zeng
# Email: interlaken@smu.edu.cn
# Affiliation: Southern Medical University
def build_parser(prog=None):
    """Build top-level parser with subcommands."""
    if prog is None:
        prog = Path(sys.argv[0]).name

    parser = argparse.ArgumentParser(
        prog=prog,
        description="FlowMeta: Integrated Metagenomic Workflow",
        formatter_class=argparse.ArgumentDefaultsHelpFormatter,
    )
    parser.add_argument("-v", "--version", action="version", version=f"{prog} {_version()}")

    subparsers = parser.add_subparsers(dest="command", help="Available subcommands")

    # 'base' subcommand
    base_parser = subparsers.add_parser(
        "base",
        parents=[build_base_parser(prog="flowmeta base", add_help=False)],
        help="Run metagenomic profiling pipeline (shotgun)",
        description="Run the integrated flowmeta metagenomic pipeline",
    )

    # 'amplicon' subcommand
    amplicon_parser = subparsers.add_parser(
        "amplicon",
        parents=[build_amplicon_parser(prog="flowmeta amplicon", add_help=False)],
        help="Run amplicon 16S analysis pipeline (QIIME2)",
        description="Run the flowmeta amplicon 16S analysis pipeline",
    )

    # 'install-skill' subcommand
    subparsers.add_parser(
        "install-skill",
        help="Install FlowMeta Claude Code skill (~/.claude/skills/flowmeta/)",
        description="Install the FlowMeta skill for Claude Code so you can use /flowmeta",
    )

    return parser


def _run_base(args):
    """Execute the base metagenomic pipeline."""
    config = {
        "input_dir": args.input_dir,
        "output_dir": args.output_dir,
        "db_bowtie2": args.db_bowtie2,
        "db_kraken": args.db_kraken,
        "threads": args.threads,
        "batch_size": args.batch,
        "se": args.se,
        "fastp_length_required": args.fastp_length_required,
        "fastp_retries": args.fastp_retries,
        "host_retries": args.host_retries,
        "kraken_retries": args.kraken_retries,
        "kraken_confidence": args.kraken_confidence,
        "enable_bracken_step7": args.enable_bracken_step7,
        "copy_db_to_shm": not args.no_shm,
        "shm_path": args.shm_path,
        "bracken_read_len": args.bracken_read_len,
        "min_count": args.min_count,
        "suffix1": args.suffix1,
        "suffix2": args.suffix2,
        "skip_host_extract": args.skip_host_extract,
        "skip_integrity_checks": args.skip_integrity_checks,
        "force": args.force,
        "project_prefix": args.project_prefix,
        "step": args.step,
        "step_only": args.step_only,
        "check_result": args.check_result,
    }

    if args.print_config:
        json.dump(config, sys.stdout, indent=2)
        sys.stdout.write("\n")

    if args.dry_run:
        return 0

    for key in ("input_dir", "output_dir", "db_bowtie2", "db_kraken"):
        config[key] = str(Path(config[key]).expanduser())

    flowmeta_base(**config)
    return 0


def _run_amplicon(args):
    """Execute the amplicon 16S pipeline."""
    from .flowmeta_amplicon import FlowMetaAmplicon

    FlowMetaAmplicon(args).run()
    return 0


# FlowMeta: Automated End-to-End Metagenomic Profiling Pipeline
# Author: Dongqiang Zeng
# Email: interlaken@smu.edu.cn
# Affiliation: Southern Medical University
def main(argv=None):
    """Main entry point: dispatch to base or amplicon pipeline.

    Supports two invocation styles:
    1. Subcommand mode:  flowmeta base ... / flowmeta amplicon ...
    2. Legacy mode:      flowmeta_base --input_dir ... (no subcommand = base)
    """
    # Detect legacy invocation: if argv[0] contains "flowmeta_base" or
    # the first positional arg looks like a flag (--xxx), use base parser directly.
    prog_name = Path(sys.argv[0]).name if argv is None else "flowmeta"

    # When called as 'flowmeta_base' command (legacy), skip subcommand parsing
    is_legacy_base = "flowmeta_base" in prog_name

    if is_legacy_base:
        parser = build_base_parser(prog="flowmeta_base")
        args = parser.parse_args(argv)
        return _run_base(args)

    # Subcommand mode: flowmeta base / flowmeta amplicon
    parser = build_parser(prog=prog_name)

    # If no subcommand given, check if first arg is a known flag
    # If so, route to base parser for backward compat
    raw_argv = argv if argv is not None else sys.argv[1:]
    if raw_argv and not raw_argv[0].startswith("-") and raw_argv[0] not in ("base", "amplicon", "install-skill"):
        parser.print_help()
        return 1

    if not raw_argv:
        parser.print_help()
        return 1

    args = parser.parse_args(raw_argv)

    if args.command == "base":
        return _run_base(args)
    elif args.command == "amplicon":
        return _run_amplicon(args)
    elif args.command == "install-skill":
        return _install_skill()
    else:
        parser.print_help()
        return 1


# Legacy entry point: when called as 'flowmeta_base' binary
def main_base(argv=None):
    """Legacy entry point for 'flowmeta_base' command."""
    parser = build_base_parser(prog="flowmeta_base")
    args = parser.parse_args(argv)
    return _run_base(args)


# Standalone amplicon entry point: when called as 'flowmeta_amplicon' binary
def main_amplicon(argv=None):
    """Standalone entry point for 'flowmeta_amplicon' command."""
    parser = build_amplicon_parser(prog="flowmeta_amplicon")
    args = parser.parse_args(argv)
    return _run_amplicon(args)


if __name__ == "__main__":
    raise SystemExit(main())
