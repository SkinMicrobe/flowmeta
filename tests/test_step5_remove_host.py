"""Self-checks for step 9: host taxa are dropped from the step-7 Bracken tables and from the reports,
and Fisher's alpha is solved instead of being reported as NA.

Bracken itself is not run here any more (it ran on the full-spectrum report in step 7).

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
    "31.00\t930\t30\tG\t9605\t              Homo\n"
    "30.00\t900\t900\tS\t9606\t                Homo sapiens\n"
)
# full-spectrum Bracken tables as step 7 writes them (host row still present)
FULL_SPECTRUM = {
    "g": (HEADER + "\n"
          "Homo\t9605\tG\t1000\t0\t1000\t0.50000\n"
          "Escherichia\t561\tG\t500\t500\t1000\t0.50000\n"),
    "s": (HEADER + "\n"
          "Homo sapiens\t9606\tS\t1000\t0\t1000\t0.50000\n"
          "Escherichia coli\t562\tS\t500\t500\t1000\t0.50000\n"),
}
# any bracken call in step 9 is a regression: leave a marker and fail
FAKE_BRACKEN = '#!/bin/sh\necho called > "$FAKE_MARKER"\nexit 1\n'


def _rows(path):
    with open(path) as fh:
        return [ln.split("\t") for ln in fh.read().splitlines()[1:]]


def _use_fake_bin(tmp, script):
    bin_dir = os.path.join(tmp, "bin")
    os.makedirs(bin_dir)
    fake = os.path.join(bin_dir, "bracken")
    with open(fake, "w") as fh:
        fh.write(script)
    os.chmod(fake, 0o755)
    marker = os.path.join(tmp, "bracken.was_called")
    old = (os.environ.get("PATH"), os.environ.get("FAKE_MARKER"))
    os.environ["PATH"] = bin_dir + os.pathsep + (old[0] or "")
    os.environ["FAKE_MARKER"] = marker
    return marker, old


def _restore_env(old):
    for key, val in zip(("PATH", "FAKE_MARKER"), old):
        if val is None:
            os.environ.pop(key, None)
        else:
            os.environ[key] = val


def test_drop_taxa_from_bracken():
    with tempfile.TemporaryDirectory() as tmp:
        src, dst = os.path.join(tmp, "in.s.bracken"), os.path.join(tmp, "out.s.bracken")
        with open(src, "w") as fh:
            fh.write(HEADER + "\n")
            fh.write("Homo sapiens\t9606\tS\t1000\t0\t1000\t0.55556\n")
            fh.write("Escherichia coli\t562\tS\t500\t500\t1000\t0.38889\n")
            fh.write("Staphylococcus aureus\t1280\tS\t100\t200\t300\t0.05556\n")
        assert _drop_taxa_from_bracken(src, dst, {"33208", "7711", "9606"}) == (1, 1000)
        rows = _rows(dst)
        assert [r[1] for r in rows] == ["562", "1280"]
        assert [r[6] for r in rows] == ["0.76923", "0.23077"]
        with open(dst) as fh:
            assert fh.readline().rstrip("\n") == HEADER
        with open(src) as fh:
            assert "9606" in fh.read()  # the full-spectrum table of step 7 stays untouched


def test_standardize_report_collects_removed_taxids():
    with tempfile.TemporaryDirectory() as tmp:
        src, dst = os.path.join(tmp, "in.txt"), os.path.join(tmp, "out.txt")
        with open(src, "w") as fh:
            fh.write(REPORT)
        removed = set()
        assert _standardize_report(src, dst, {"33208", "7711", "9606"}, removed) is True
        assert removed == {"33208", "7711", "9605", "9606"}
        with open(dst) as fh:
            lines = fh.read().splitlines()
        assert [ln.split("\t")[4] for ln in lines] == ["1", "131567", "2", "561", "562", "2759"]


def test_step_drops_host_from_step7_tables_without_running_bracken():
    with tempfile.TemporaryDirectory() as tmp:
        in_dir, out_dir = os.path.join(tmp, "06-tax"), os.path.join(tmp, "07-taxnh")
        os.makedirs(in_dir)
        with open(os.path.join(in_dir, "s1.kraken.report.txt"), "w") as fh:
            fh.write(REPORT)
        for code, text in FULL_SPECTRUM.items():
            with open(os.path.join(in_dir, f"s1.{code}.bracken"), "w") as fh:
                fh.write(text)

        marker, old = _use_fake_bin(tmp, FAKE_BRACKEN)
        try:
            process_one_sample_remove_host("s1", in_dir, out_dir, force=True)
        finally:
            _restore_env(old)

        assert not os.path.exists(marker), "step 9 must not call bracken"
        assert os.path.exists(os.path.join(out_dir, "s1.task.complete"))
        for code, bug in (("g", "561"), ("s", "562")):
            path = os.path.join(out_dir, f"s1.{code}.bracken")
            with open(path) as fh:
                assert fh.readline().rstrip("\n") == HEADER
            rows = _rows(path)
            assert [r[1] for r in rows] == [bug]
            assert rows[0][6] == "1.00000"
            assert os.path.getsize(os.path.join(out_dir, f"s1.diversity.{code}.txt")) > 0
        for code in "fo":
            assert not os.path.exists(os.path.join(out_dir, f"s1.{code}.bracken"))
        for name in ("s1.nohuman.kraken.report.std.txt", "s1.nohuman.kraken.report.txt"):
            with open(os.path.join(out_dir, name)) as fh:
                assert "9606" not in fh.read()
        assert os.path.getsize(os.path.join(out_dir, "s1.nohuman.kraken.mpa.std.txt")) > 0


def test_fishers_alpha_is_solved_instead_of_na():
    import math
    import warnings
    from flowmeta.steps import step5_remove_host_counts as m

    # fsolve hands its equation a 1-element ndarray. numpy >= 2 refuses to feed it to math.log() and the
    # error is swallowed into NA; on numpy 1.25+ that refusal is still only a DeprecationWarning, so make it an error.
    with warnings.catch_warnings():
        warnings.simplefilter("error", DeprecationWarning)
        for N, S in ((1000.0, 2), (3064074.0, 203), (12.0, 11)):
            alpha = m._fisher_alpha(N, S)
            assert alpha is not None and math.isfinite(alpha) and alpha > 0, (N, S, alpha)
            assert abs(alpha * math.log(1 + N / alpha) - S) < 1e-6 * S, (N, S, alpha)


def test_missing_step7_table_is_not_silently_accepted():
    with tempfile.TemporaryDirectory() as tmp:
        in_dir, out_dir = os.path.join(tmp, "06-tax"), os.path.join(tmp, "07-taxnh")
        os.makedirs(in_dir)
        with open(os.path.join(in_dir, "s1.kraken.report.txt"), "w") as fh:
            fh.write(REPORT)
        with open(os.path.join(in_dir, "s1.g.bracken"), "w") as fh:
            fh.write(FULL_SPECTRUM["g"])
        process_one_sample_remove_host("s1", in_dir, out_dir)
        assert not os.path.exists(os.path.join(out_dir, "s1.task.complete"))
        assert not os.path.exists(os.path.join(out_dir, "s1.g.bracken"))


if __name__ == "__main__":
    for name, fn in sorted(globals().items()):
        if name.startswith("test_"):
            fn()
            print(f"PASS {name}")
