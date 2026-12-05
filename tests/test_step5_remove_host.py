"""Self-checks for step 9: Bracken runs on the full-spectrum report, host rows are dropped afterwards.

Run: python tests/test_step5_remove_host.py   (or pytest tests/)
"""
import os
import sys
import tempfile

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))

from flowmeta.steps.step5_remove_host_counts import (  # noqa: E402
    _drop_taxa_from_bracken,
    _standardize_report,
    process_one_sample_remove_host,
)

HEADER = ("name\ttaxonomy_id\ttaxonomy_lvl\tkraken_assigned_reads\tadded_reads\t"
          "new_est_reads\tfraction_total_reads")
REPORT = (
    "100.00\t3000\t500\tR\t1\troot\n"
    "60.00\t1800\t100\tR1\t131567\t  cellular organisms\n"
    "50.00\t1500\t50\tD\t2\t    Bacteria\n"
    "45.00\t1350\t10\tG\t561\t              Escherichia\n"
    "44.00\t1320\t1320\tS\t562\t                Escherichia coli\n"
    "40.00\t1200\t100\tR1\t2759\t  Eukaryota\n"
    "39.00\t1170\t10\tD\t33208\t    Metazoa\n"
    "38.00\t1140\t10\tP\t7711\t      Chordata\n"
    "30.00\t900\t900\tS\t9606\t                Homo sapiens\n"
)
# fake bracken: records its arguments and writes a fixed table to -o
FAKE_BRACKEN = """#!/bin/sh
echo "$@" > "$FAKE_LOG"
out=""
while [ $# -gt 0 ]; do
  if [ "$1" = "-o" ]; then out="$2"; fi
  shift
done
printf '%b\\n' "name\\ttaxonomy_id\\ttaxonomy_lvl\\tkraken_assigned_reads\\tadded_reads\\tnew_est_reads\\tfraction_total_reads" \\
  "Homo sapiens\\t9606\\tS\\t1000\\t0\\t1000\\t0.50000" \
  "Escherichia coli\\t562\\tS\\t500\\t500\\t1000\\t0.50000" > "$out"
"""


def _rows(path):
    with open(path) as fh:
        return [ln.split("\t") for ln in fh.read().splitlines()[1:]]


def test_drop_taxa_from_bracken():
    with tempfile.TemporaryDirectory() as tmp:
        path = os.path.join(tmp, "x.s.bracken")
        with open(path, "w") as fh:
            fh.write(HEADER + "\n")
            fh.write("Homo sapiens\t9606\tS\t1000\t0\t1000\t0.55556\n")
            fh.write("Escherichia coli\t562\tS\t500\t500\t1000\t0.38889\n")
            fh.write("Staphylococcus aureus\t1280\tS\t100\t200\t300\t0.05556\n")
        assert _drop_taxa_from_bracken(path, {"33208", "7711", "9606"}) == (1, 1000)
        rows = _rows(path)
        assert [r[1] for r in rows] == ["562", "1280"]
        assert [r[6] for r in rows] == ["0.76923", "0.23077"]


def test_standardize_report_collects_removed_taxids():
    with tempfile.TemporaryDirectory() as tmp:
        src, dst = os.path.join(tmp, "in.txt"), os.path.join(tmp, "out.txt")
        with open(src, "w") as fh:
            fh.write(REPORT)
        removed = set()
        assert _standardize_report(src, dst, {"33208", "7711", "9606"}, removed) is True
        assert removed == {"33208", "7711", "9606"}
        with open(dst) as fh:
            lines = fh.read().splitlines()
        assert [ln.split("\t")[4] for ln in lines] == ["1", "131567", "2", "561", "562", "2759"]


def test_step_runs_bracken_on_full_spectrum_then_drops_host():
    with tempfile.TemporaryDirectory() as tmp:
        in_dir, out_dir, bin_dir = (os.path.join(tmp, d) for d in ("in", "out", "bin"))
        for d in (in_dir, out_dir, bin_dir):
            os.makedirs(d)
        with open(os.path.join(in_dir, "s1.kraken.report.txt"), "w") as fh:
            fh.write(REPORT)
        fake_log = os.path.join(tmp, "bracken.args")
        fake = os.path.join(bin_dir, "bracken")
        with open(fake, "w") as fh:
            fh.write(FAKE_BRACKEN)
        os.chmod(fake, 0o755)

        old_env = (os.environ.get("PATH"), os.environ.get("FAKE_LOG"))
        os.environ["PATH"] = bin_dir + os.pathsep + (old_env[0] or "")
        os.environ["FAKE_LOG"] = fake_log
        try:
            process_one_sample_remove_host("s1", in_dir, out_dir, "/fake/db", None, force=True)
        finally:
            for key, val in zip(("PATH", "FAKE_LOG"), old_env):
                if val is None:
                    os.environ.pop(key, None)
                else:
                    os.environ[key] = val

        with open(fake_log) as fh:
            args = fh.read().split()
        assert args[args.index("-i") + 1] == os.path.join(in_dir, "s1.kraken.report.txt")
        assert args[args.index("-r") + 1] == "150" and args[args.index("-t") + 1] == "10"
        assert os.path.exists(os.path.join(out_dir, "s1.task.complete"))
        for code in "gsfo":
            path = os.path.join(out_dir, f"s1.{code}.bracken")
            with open(path) as fh:
                assert fh.readline().rstrip("\n") == HEADER
            rows = _rows(path)
            assert [r[1] for r in rows] == ["562"]
            assert rows[0][6] == "1.00000"
        with open(os.path.join(out_dir, "s1.nohuman.kraken.report.std.txt")) as fh:
            assert "9606" not in fh.read()


if __name__ == "__main__":
    for name, fn in sorted(globals().items()):
        if name.startswith("test_"):
            fn()
            print(f"PASS {name}")
