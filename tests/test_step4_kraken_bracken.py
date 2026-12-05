"""Self-checks for step 7: the Kraken2 report is the checkpoint; only Genus/Species Bracken tables are produced.

kraken2 and bracken are replaced by stubs that record their arguments.

Run: python tests/test_step4_kraken_bracken.py   (or pytest tests/)
"""
import os
import sys
import tempfile

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))

from flowmeta.steps.step4_kraken_bracken import (  # noqa: E402
    _sample_outputs_exist,
    check_kraken_results,
    process_one_sample_kraken,
)

REPORT_LINE = "100.00\t3000\t500\tR\t1\t1\troot\n"
FAKE_KRAKEN = """#!/bin/sh
echo "kraken2 $*" >> "$FAKE_CALLS"
while [ $# -gt 0 ]; do
  if [ "$1" = "--report" ]; then printf '%b' "{REPORT_LINE}" > "$2"; fi
  if [ "$1" = "--output" ]; then printf 'read\\t1\\n' > "$2"; fi
  shift
done
""".replace("{REPORT_LINE}", REPORT_LINE)
FAKE_BRACKEN = """#!/bin/sh
echo "bracken $*" >> "$FAKE_CALLS"
out=""; inp=""; lvl=""
while [ $# -gt 0 ]; do
  case "$1" in
    -o) out="$2";;
    -i) inp="$2";;
    -l) lvl="$2";;
  esac
  shift
done
printf '%b\\n' "name\\ttaxonomy_id\\ttaxonomy_lvl\\tkraken_assigned_reads\\tadded_reads\\tnew_est_reads\\tfraction_total_reads" \\
  "Homo sapiens\\t9606\\tS\\t1000\\t0\\t1000\\t0.50000" \\
  "Escherichia coli\\t562\\tS\\t500\\t500\\t1000\\t0.50000" > "$out"
printf 'modified report\\n' > "$(printf '%s' "$inp" | sed 's/\.txt$//')_bracken_${lvl}.txt"
"""
# stand-in for the helper scripts so the test does not need scipy
STUB_ALPHA = "import sys\nprint(f'{sys.argv[-1]}: 1.0')\n"
STUB_MPA = "pass\n"


def _calls(path):
    if not os.path.exists(path):
        return []
    with open(path) as fh:
        return fh.read().splitlines()


def _bracken_levels(path):
    return [ln.split()[ln.split().index("-l") + 1] for ln in _calls(path) if ln.startswith("bracken")]


def _setup(tmp):
    hr_dir, kraken_dir, bin_dir, helper = (os.path.join(tmp, d) for d in ("03-hr", "06-tax", "bin", "helper"))
    for d in (hr_dir, kraken_dir, bin_dir, helper):
        os.makedirs(d)
    for r in (1, 2):
        with open(os.path.join(hr_dir, f"s1_host_remove_R{r}.fastq.gz"), "w") as fh:
            fh.write("placeholder")
    for name, body in (("kraken2", FAKE_KRAKEN), ("bracken", FAKE_BRACKEN)):
        stub = os.path.join(bin_dir, name)
        with open(stub, "w") as fh:
            fh.write(body)
        os.chmod(stub, 0o755)
    for name, body in (("alpha_diversity.py", STUB_ALPHA), ("kreport2mpa.py", STUB_MPA)):
        with open(os.path.join(helper, name), "w") as fh:
            fh.write(body)
    calls = os.path.join(tmp, "calls.log")
    old = (os.environ.get("PATH"), os.environ.get("FAKE_CALLS"))
    os.environ["PATH"] = bin_dir + os.pathsep + (old[0] or "")
    os.environ["FAKE_CALLS"] = calls
    return hr_dir, kraken_dir, helper, calls, old


def _restore_env(old):
    for key, val in zip(("PATH", "FAKE_CALLS"), old):
        if val is None:
            os.environ.pop(key, None)
        else:
            os.environ[key] = val


def test_existing_report_skips_kraken2_and_builds_gs_tables():
    with tempfile.TemporaryDirectory() as tmp:
        hr_dir, kraken_dir, helper, calls, old = _setup(tmp)
        with open(os.path.join(kraken_dir, "s1.kraken.report.txt"), "w") as fh:
            fh.write(REPORT_LINE)
        try:
            process_one_sample_kraken("s1", hr_dir, kraken_dir, "/fake/db", helper)
        finally:
            _restore_env(old)

        lines = _calls(calls)
        assert not [ln for ln in lines if ln.startswith("kraken2")], "existing report must not trigger kraken2"
        assert _bracken_levels(calls) == ["G", "S"]
        args = lines[0].split()
        assert args[args.index("-i") + 1] == os.path.join(kraken_dir, "s1.kraken.report.txt")
        assert args[args.index("-r") + 1] == "150" and args[args.index("-t") + 1] == "10"
        assert os.path.exists(os.path.join(kraken_dir, "s1.task.complete"))
        assert _sample_outputs_exist("s1", kraken_dir)
        assert not os.path.exists(os.path.join(kraken_dir, "s1.kraken.output.txt"))
        for code in "gs":
            assert os.path.getsize(os.path.join(kraken_dir, f"s1.{code}.bracken")) > 0
            assert os.path.getsize(os.path.join(kraken_dir, f"s1.diversity.{code}.txt")) > 0
        for code in "fo":
            assert not os.path.exists(os.path.join(kraken_dir, f"s1.{code}.bracken"))
        assert not [n for n in os.listdir(kraken_dir) if "_bracken_" in n], "Bracken report by-product must be removed"


def test_rerun_skips_completed_sample_and_reuses_tables():
    with tempfile.TemporaryDirectory() as tmp:
        hr_dir, kraken_dir, helper, calls, old = _setup(tmp)
        with open(os.path.join(kraken_dir, "s1.kraken.report.txt"), "w") as fh:
            fh.write(REPORT_LINE)
        try:
            process_one_sample_kraken("s1", hr_dir, kraken_dir, "/fake/db", helper)
            n_done = len(_calls(calls))
            process_one_sample_kraken("s1", hr_dir, kraken_dir, "/fake/db", helper)
            assert len(_calls(calls)) == n_done, "completed sample must be skipped"
            os.remove(os.path.join(kraken_dir, "s1.s.bracken"))
            process_one_sample_kraken("s1", hr_dir, kraken_dir, "/fake/db", helper)
        finally:
            _restore_env(old)
        assert _bracken_levels(calls) == ["G", "S", "S"], "only the missing table is recomputed"


def test_force_reruns_kraken2():
    with tempfile.TemporaryDirectory() as tmp:
        hr_dir, kraken_dir, helper, calls, old = _setup(tmp)
        with open(os.path.join(kraken_dir, "s1.kraken.report.txt"), "w") as fh:
            fh.write("stale\n")
        try:
            process_one_sample_kraken("s1", hr_dir, kraken_dir, "/fake/db", helper, force=True)
        finally:
            _restore_env(old)
        lines = _calls(calls)
        assert len([ln for ln in lines if ln.startswith("kraken2")]) == 1
        assert _bracken_levels(calls) == ["G", "S"]
        with open(os.path.join(kraken_dir, "s1.kraken.report.txt")) as fh:
            assert fh.read() == REPORT_LINE


def test_check_removes_empty_report_and_its_derived_files():
    with tempfile.TemporaryDirectory() as tmp:
        with open(os.path.join(tmp, "s1.kraken.report.txt"), "w") as fh:
            fh.write(REPORT_LINE)
        stale = ["s2.kraken.report.txt", "s2.kraken.report.std.txt", "s2.g.bracken",
                 "s2.s.bracken", "s2.diversity.g.txt", "s2.task.complete"]
        for name in stale[1:]:
            with open(os.path.join(tmp, name), "w") as fh:
                fh.write("derived from an empty report")
        open(os.path.join(tmp, stale[0]), "w").close()
        assert check_kraken_results(tmp) == (1, 1)
        assert os.path.exists(os.path.join(tmp, "s1.kraken.report.txt"))
        assert not [n for n in stale if os.path.exists(os.path.join(tmp, n))]
        assert os.listdir(tmp) == ["s1.kraken.report.txt"]


if __name__ == "__main__":
    for name, fn in sorted(globals().items()):
        if name.startswith("test_"):
            fn()
            print(f"PASS {name}")
