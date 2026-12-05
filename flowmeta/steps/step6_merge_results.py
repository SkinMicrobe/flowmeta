"""Step 10: Merge the host-filtered Kraken2/Bracken results of one run into per-rank matrices.

Input  (07-taxnh): {sid}.nohuman.kraken.report.std.txt, {sid}.nohuman.kraken.mpa.std.txt,
                   {sid}.{g,s}.bracken, {sid}.diversity.{g,s}.txt
Output (08-merge): kraken_count_{genus,species}.txt  Kraken2 clade read counts (taxon + descendants), not re-estimated
                   kraken_count_lineage.txt            all-rank lineage table (the per-sample MPA reports merged)
                   bracken_{count,fraction}_{genus,species}.txt
                   diversity_{genus,species}.txt
                   step10.task.complete
Tables are `name`, `taxonomy_id`, then one column per sample (sorted by sample id).
"""

import os
import shutil
from typing import Dict, List, Optional, Tuple

import pandas as pd
from ..utils import log_info, log_success, log_warning, print_colorful_message

# rank code in the Kraken2 report / Bracken file suffix -> level name
LEVELS = {"g": "genus", "s": "species"}

MERGE_OUTPUT_NAMES = [
    "kraken_count_genus.txt",
    "kraken_count_species.txt",
    "kraken_count_lineage.txt",
    "bracken_count_genus.txt",
    "bracken_count_species.txt",
    "bracken_fraction_genus.txt",
    "bracken_fraction_species.txt",
    "diversity_genus.txt",
    "diversity_species.txt",
    "step10.task.complete",
]

# written by flowmeta < 0.5.0; removed when a run directory is merged again
LEGACY_MERGE_NAMES = [
    "1-combine_mpa_std.txt",
    "2-combined_bracken_results_genus.txt",
    "2-combined_bracken_results_species.txt",
    "count_separated",
    "step6.task.complete",
]


# FlowMeta: Automated End-to-End Metagenomic Profiling Pipeline
# Author: Dongqiang Zeng
# Email: interlaken@smu.edu.cn
# Affiliation: Southern Medical University
# Last Modified: 2025-11-15
def _outputs_ready(paths):
    return bool(paths) and all(os.path.exists(p) and os.path.getsize(p) > 0 for p in paths)


# FlowMeta: Automated End-to-End Metagenomic Profiling Pipeline
# Author: Dongqiang Zeng
# Email: interlaken@smu.edu.cn
# Affiliation: Southern Medical University
# Last Modified: 2025-11-15
def _prefix_name(prefix: str, name: str) -> str:
    return f"{prefix}{name}" if prefix else name


def _sample_files(directory: str, suffix: str) -> List[Tuple[str, str]]:
    """Return [(sample_id, path)] sorted by sample id; the suffix is removed as a whole, not by character set."""
    return sorted(
        (name[: -len(suffix)], os.path.join(directory, name))
        for name in os.listdir(directory)
        if name.endswith(suffix)
    )


def _write_matrix(path: str, rows, samples, cell) -> None:
    """Write `name, taxonomy_id, <sample columns>`; `cell(per_sample_counts, sample)` formats one value."""
    with open(path, "w") as fout:
        fout.write("name\ttaxonomy_id\t" + "\t".join(samples) + "\n")
        for (name, taxid), per_sample in sorted(rows):
            fout.write(f"{name}\t{taxid}\t" + "\t".join(cell(per_sample, s) for s in samples) + "\n")


def combine_kraken_counts(reports: List[Tuple[str, str]], out_dir: str, prefix: str = "") -> List[str]:
    """Per-rank clade read counts from the host-filtered Kraken2 reports."""
    samples = [sid for sid, _ in reports]
    counts: Dict[Tuple[str, str], Dict[str, int]] = {}  # (name, taxonomy_id) -> {sample: clade reads}
    ranks: Dict[Tuple[str, str], str] = {}
    for sid, path in reports:
        if os.path.getsize(path) == 0:
            log_warning(f"Skipped empty Kraken report {os.path.basename(path)}")
            continue
        with open(path, "r") as fin:
            for line in fin:
                parts = line.rstrip("\n").split("\t")
                if len(parts) < 6 or parts[3].lower() not in LEVELS:
                    continue
                key = (parts[5].strip(), parts[4])
                counts.setdefault(key, {})[sid] = int(parts[1])
                ranks[key] = parts[3].lower()

    outputs: List[str] = []
    for code, level in LEVELS.items():
        out = os.path.join(out_dir, _prefix_name(prefix, f"kraken_count_{level}.txt"))
        _write_matrix(out, [item for item in counts.items() if ranks[item[0]] == code], samples,
                      lambda per_sample, s: str(per_sample.get(s, 0)))
        outputs.append(out)
    return outputs


def combine_bracken_level(tables: List[Tuple[str, str]], level: str, out_dir: str, prefix: str = "") -> List[str]:
    """Write the count and fraction tables of one Bracken level; fractions are renormalised to 1 per sample."""
    samples = [sid for sid, _ in tables]
    counts: Dict[Tuple[str, str], Dict[str, int]] = {}  # (name, taxonomy_id) -> {sample: new_est_reads}
    totals = {sid: 0 for sid in samples}
    for sid, path in tables:
        with open(path, "r") as fin:
            next(fin, None)
            for line in fin:
                parts = line.rstrip("\n").split("\t")
                if len(parts) < 7:
                    continue
                try:
                    est = int(float(parts[5]))
                except ValueError:
                    est = 0
                counts.setdefault((parts[0], parts[1]), {})[sid] = est
                totals[sid] += est

    outputs: List[str] = []
    for kind in ("count", "fraction"):
        out = os.path.join(out_dir, _prefix_name(prefix, f"bracken_{kind}_{level}.txt"))
        if kind == "count":
            cell = lambda per_sample, s: str(per_sample.get(s, 0))
        else:
            cell = lambda per_sample, s: f"{per_sample.get(s, 0) / totals[s]:.5f}" if totals[s] else "0.00000"
        _write_matrix(out, counts.items(), samples, cell)
        outputs.append(out)
    return outputs


# Diversity combiner (embedded from flowmeta_merge_pipeline)
METRIC_MAPPING = {
    "Shannon's diversity": "Shannon_Diversity",
    "Shannon index": "Shannon_Diversity",
    "Shannon": "Shannon_Diversity",
    "Simpson's index of diversity": "Simpson_Index",
    "Simpson index": "Simpson_Index",
    "Simpson": "Simpson_Index",
    "Simpson's Reciprocal Index": "Simpson_Reciprocal_Index",
    "Berger-parker's diversity": "Berger_Parker_Index",
    "Berger-Parker": "Berger_Parker_Index",
    "Pielou's evenness": "Pielou_Evenness",
    "Pielou": "Pielou_Evenness",
    "Fisher's alpha": "Fisher_Alpha",
    "Fisher's index": "Fisher_Index",
    "Fisher alpha": "Fisher_Alpha",
    "Richness": "Richness",
    "Menhinick's richness": "Menhinick_Richness",
    "Margalef's richness": "Margalef_Richness",
}

ORDERED_COLUMNS = [
    "Sample_ID",
    "Shannon_Diversity",
    "Simpson_Index",
    "Simpson_Reciprocal_Index",
    "Berger_Parker_Index",
    "Pielou_Evenness",
    "Fisher_Alpha",
    "Fisher_Index",
    "Richness",
    "Menhinick_Richness",
    "Margalef_Richness",
]


def _clean_column_name(raw_name: str) -> str:
    raw_name = raw_name.strip()
    if raw_name in METRIC_MAPPING:
        return METRIC_MAPPING[raw_name]
    clean = raw_name.replace("'s", "").replace("'", "")
    clean = "".join([c if c.isalnum() else "_" for c in clean]).strip("_")
    return clean


def _parse_diversity_file(filepath: str, sample_id: str) -> Optional[Dict[str, object]]:
    data: Dict[str, object] = {"Sample_ID": sample_id}
    try:
        with open(filepath, "r") as f:
            for line in f:
                line = line.strip()
                if not line or ":" not in line:
                    continue
                key, val = line.split(":", 1)
                col = _clean_column_name(key)
                raw_val = val.strip()
                try:
                    if "loading" in raw_val.lower() or raw_val == "":
                        parsed = None
                    else:
                        parsed = float(raw_val)
                except Exception:
                    parsed = None
                if col:
                    data[col] = parsed
    except Exception:
        return None
    return data


def _process_diversity_level(file_list: List[str], in_dir: str, level_name: str) -> pd.DataFrame:
    rows = []
    for filename in file_list:
        sid = filename.replace(f".diversity.{level_name}.txt", "")
        row = _parse_diversity_file(os.path.join(in_dir, filename), sid)
        if row:
            rows.append(row)
    if not rows:
        return pd.DataFrame()
    df = pd.DataFrame(rows)
    cols = ["Sample_ID"]
    for c in ORDERED_COLUMNS:
        if c in df.columns and c != "Sample_ID":
            cols.append(c)
    for c in df.columns:
        if c not in cols:
            cols.append(c)
    return df[cols]


def combine_diversity(in_dir: str, out_dir: str, prefix: str = "") -> List[str]:
    files = sorted(os.listdir(in_dir))
    outputs: List[str] = []
    g_files = [f for f in files if f.endswith(".diversity.g.txt")]
    s_files = [f for f in files if f.endswith(".diversity.s.txt")]
    if g_files:
        df = _process_diversity_level(g_files, in_dir, "g")
        out = os.path.join(out_dir, _prefix_name(prefix, "diversity_genus.txt"))
        df.to_csv(out, sep="\t", index=False, na_rep="NA")
        outputs.append(out)
    if s_files:
        df = _process_diversity_level(s_files, in_dir, "s")
        out = os.path.join(out_dir, _prefix_name(prefix, "diversity_species.txt"))
        df.to_csv(out, sep="\t", index=False, na_rep="NA")
        outputs.append(out)
    return outputs


# FlowMeta: Automated End-to-End Metagenomic Profiling Pipeline
# Author: Dongqiang Zeng
# Email: interlaken@smu.edu.cn
# Affiliation: Southern Medical University
# Last Modified: 2025-11-15
def combine_mpa_tables(mpa_files: List[Tuple[str, str]], output: str) -> Optional[str]:
    """Merge the per-sample MPA lineage reports; values stay clade read counts and are written as integers."""
    frames = []
    for sid, path in mpa_files:
        if os.path.getsize(path) == 0:
            continue
        df = pd.read_csv(path, sep="\t", header=None, names=["taxonomy", sid])
        frames.append(df.set_index("taxonomy"))
    if not frames:
        return None

    merged = pd.concat(frames, axis=1, sort=True).fillna(0).astype("int64")
    merged.reset_index().to_csv(output, sep="\t", index=False)
    return output


def merge_results(kraken_dir, mpa_dir,
                  mpa_suffix='.nohuman.kraken.mpa.std.txt',
                  report_suffix='.nohuman.kraken.report.std.txt',
                  prefix=""):
    """Aggregate Kraken counts, Bracken tables, and diversity outputs of the host-filtered run."""
    os.makedirs(mpa_dir, exist_ok=True)
    produced = []

    log_info("Merging Kraken2 reports (clade read counts, Genus/Species)...")
    produced.extend(combine_kraken_counts(_sample_files(kraken_dir, report_suffix), mpa_dir, prefix))

    log_info("Merging Kraken MPA files...")
    combined_mpa = combine_mpa_tables(
        _sample_files(kraken_dir, mpa_suffix),
        os.path.join(mpa_dir, _prefix_name(prefix, 'kraken_count_lineage.txt')),
    )
    if combined_mpa:
        log_info("Combined lineage output ready")
        produced.append(combined_mpa)
    else:
        log_warning("No MPA files found to merge")

    log_info("Merging Bracken tables...")
    for code, level in LEVELS.items():
        produced.extend(combine_bracken_level(_sample_files(kraken_dir, f".{code}.bracken"), level, mpa_dir, prefix))

    produced.extend(combine_diversity(kraken_dir, mpa_dir, prefix))

    log_success("Combined Kraken/Bracken results ready")
    return produced


def _merge_output_names(prefix: str) -> List[str]:
    names = [_prefix_name(prefix, name) for name in MERGE_OUTPUT_NAMES + LEGACY_MERGE_NAMES]
    project = prefix or "project"
    return names + [f"01-{project}-diversity.genus.txt", f"02-{project}-diversity.species.txt"]


def _cleanup_merge_outputs(mpa_dir: str, prefix: str) -> None:
    removed = []
    for name in _merge_output_names(prefix):
        path = os.path.join(mpa_dir, name)
        if not os.path.exists(path):
            continue
        try:
            if os.path.isdir(path):
                shutil.rmtree(path)
            else:
                os.remove(path)
            removed.append(path)
        except Exception as exc:
            log_warning(f"Failed to remove stale merge artifact {path}: {exc}")
    if removed:
        log_info(f"Removed {len(removed)} stale merge artifacts before rerun")


# FlowMeta: Automated End-to-End Metagenomic Profiling Pipeline
# Author: Dongqiang Zeng
# Email: interlaken@smu.edu.cn
# Affiliation: Southern Medical University
# Last Modified: 2025-11-15
def run_merge_step(kraken_dir, mpa_dir,
                   mpa_suffix='.nohuman.kraken.mpa.std.txt',
                   report_suffix='.nohuman.kraken.report.std.txt',
                   force=False,
                   prefix="",
                   step_number=10):
    """Merge host-filtered Kraken/Bracken outputs of one run into per-rank matrices."""
    log_info("=" * 60)
    print_colorful_message(f"STEP {step_number}: Merge Kraken/Bracken outputs", 'cyan')
    log_info("=" * 60)

    done_flag = os.path.join(mpa_dir, _prefix_name(prefix, "step10.task.complete"))
    if os.path.exists(done_flag) and not force:
        log_info(f"Skipped step {step_number} (already merged)")
        return True

    _cleanup_merge_outputs(mpa_dir, prefix)

    outputs = merge_results(
        kraken_dir,
        mpa_dir,
        mpa_suffix=mpa_suffix,
        report_suffix=report_suffix,
        prefix=prefix
    )

    if _outputs_ready(outputs):
        with open(done_flag, 'w') as f:
            f.write('Merge step complete')
        log_success(f"STEP {step_number} completed successfully")
        return True

    log_warning(f"STEP {step_number} outputs incomplete; task flag not written")
    return False
