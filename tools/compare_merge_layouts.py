#!/usr/bin/env python3
"""Compare a flowmeta < 0.5.0 merge directory with the 0.5.0 one of the same run.

Usage: python tools/compare_merge_layouts.py <old_merge_dir> <new_merge_dir> [--frac_tol 1.5e-5]

Checks that the 0.5.0 per-rank tables carry the same taxa, samples and values as the files they replace:
  count_separated/count_data_{G,S}.csv                  <-> kraken_count_{genus,species}.txt
  1-combine_mpa_std.txt                                 <-> kraken_count_lineage.txt
  2-combined_bracken_results_{genus,species}.txt        <-> bracken_{count,fraction}_{genus,species}.txt
      (old columns {sid}_num / {sid}_frac)
  01-project-diversity.genus.txt / 02-project-diversity.species.txt <-> diversity_{genus,species}.txt (byte-identical)
Also checks that every fraction column of the new tables sums to 1 (rounding tolerance 1e-3).
Fractions are compared with a tolerance because 0.5.0 recomputes fraction = new_est_reads / sample total
instead of copying fraction_total_reads. Exit status 0 only when every check passes.
"""
import argparse
import os
import sys

import pandas as pd

LEVELS = {"genus": "G", "species": "S"}


def _table(path, key, sep="\t"):
    df = pd.read_csv(path, sep=sep, dtype=str, keep_default_na=False)
    return df.set_index(key)


def _compare(old, new, label, tol, failures):
    for name, df in (("old", old), ("new", new)):
        if df.index.duplicated().any():
            failures.append(f"{label}: duplicated keys in {name} table")
            return
    if set(old.columns) != set(new.columns):
        failures.append(f"{label}: sample sets differ ({len(old.columns)} vs {len(new.columns)} columns)")
        return
    if set(old.index) != set(new.index):
        only_old = len(set(old.index) - set(new.index))
        only_new = len(set(new.index) - set(old.index))
        failures.append(f"{label}: taxa differ (only old {only_old}, only new {only_new})")
        return
    cols = sorted(new.columns)
    o = old.loc[new.index, cols].astype(float).to_numpy()
    n = new[cols].astype(float).to_numpy()
    max_diff = float(abs(o - n).max())
    ok = max_diff <= tol
    print(f"{'OK  ' if ok else 'FAIL'} {label}: rows={len(n)} samples={len(cols)} max|old-new|={max_diff:.3g}")
    if not ok:
        failures.append(f"{label}: max diff {max_diff} > tol {tol}")


def _fraction_sums(new, label, failures):
    worst = float((new.astype(float).sum(axis=0) - 1).abs().max())
    ok = worst <= 1e-3
    print(f"{'OK  ' if ok else 'FAIL'} {label}: max|column sum - 1|={worst:.3g}")
    if not ok:
        failures.append(f"{label}: fraction columns do not sum to 1 (worst {worst})")


def _same_bytes(old_path, new_path, label, failures):
    with open(old_path, "rb") as fh:
        old = fh.read()
    with open(new_path, "rb") as fh:
        new = fh.read()
    ok = old == new
    print(f"{'OK  ' if ok else 'FAIL'} {label}: byte-identical={ok}")
    if not ok:
        failures.append(f"{label}: content differs")


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("old_dir", help="08-merge written by flowmeta < 0.5.0 (or its archive copy)")
    parser.add_argument("new_dir", help="08-merge written by flowmeta >= 0.5.0")
    parser.add_argument("--frac_tol", type=float, default=1.5e-5)
    args = parser.parse_args()

    old_dir, new_dir = args.old_dir, args.new_dir
    failures = []
    for level, code in LEVELS.items():
        _compare(_table(os.path.join(old_dir, "count_separated", f"count_data_{code}.csv"), "otu", ","),
                 _table(os.path.join(new_dir, f"kraken_count_{level}.txt"), "name").drop(columns=["taxonomy_id"]),
                 f"kraken_count_{level}", 0, failures)
        old_bracken = _table(os.path.join(old_dir, f"2-combined_bracken_results_{level}.txt"), ["name", "taxonomy_id"])
        sids = sorted(c[:-4] for c in old_bracken.columns if c.endswith("_num"))
        for kind, suffix in (("count", "_num"), ("fraction", "_frac")):
            new = _table(os.path.join(new_dir, f"bracken_{kind}_{level}.txt"), ["name", "taxonomy_id"])
            old = old_bracken[[s + suffix for s in sids]].copy()
            old.columns = sids
            _compare(old, new, f"bracken_{kind}_{level}", 0 if kind == "count" else args.frac_tol, failures)
            if kind == "fraction":
                _fraction_sums(new, f"bracken_fraction_{level}", failures)

    _compare(_table(os.path.join(old_dir, "1-combine_mpa_std.txt"), "taxonomy"),
             _table(os.path.join(new_dir, "kraken_count_lineage.txt"), "taxonomy"),
             "kraken_count_lineage", 0, failures)
    for level, old_name in (("genus", "01-project-diversity.genus.txt"), ("species", "02-project-diversity.species.txt")):
        _same_bytes(os.path.join(old_dir, old_name), os.path.join(new_dir, f"diversity_{level}.txt"),
                    f"diversity_{level}", failures)

    if failures:
        print("FAILED:\n  " + "\n  ".join(failures))
        return 1
    print("ALL CHECKS PASSED")
    return 0


if __name__ == "__main__":
    sys.exit(main())
