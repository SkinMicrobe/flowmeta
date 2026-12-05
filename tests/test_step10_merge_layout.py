"""Self-checks for step 10: the host-filtered run is merged into the 0.5.0 per-rank tables.

Covers the file names, the shared `name / taxonomy_id / <samples>` layout, integer Kraken2 clade
counts, Bracken count/fraction split, integer lineage table, removal of the pre-0.5.0 files, and
that the sample-id suffix is cut as a whole (ids ending in a letter of the suffix must survive).

Run: python tests/test_step10_merge_layout.py   (or pytest tests/)
"""
import os
import sys
import tempfile

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))

from flowmeta.steps.step6_merge_results import run_merge_step  # noqa: E402

BRACKEN_HEADER = ("name\ttaxonomy_id\ttaxonomy_lvl\tkraken_assigned_reads\tadded_reads\t"
                  "new_est_reads\tfraction_total_reads")
# host-filtered reports as step 9 writes them (human lineage already gone)
REPORTS = {
    "S2": (
        "100.00\t1000\t100\tR\t1\troot\n"
        "90.00\t900\t0\tD\t2\t    Bacteria\n"
        "60.00\t600\t0\tG\t561\t              Escherichia\n"
        "50.00\t500\t500\tS\t562\t                Escherichia coli\n"
        "5.00\t50\t50\tS1\t2766745\t                  Malassezia sympodialis mycovirus\n"
        "20.00\t200\t0\tG\t55193\t              Malassezia\n"
        "15.00\t150\t150\tS\t76775\t                Malassezia restricta\n"
    ),
    "S10": (
        "100.00\t100\t10\tR\t1\troot\n"
        "90.00\t90\t0\tD\t2\t    Bacteria\n"
        "30.00\t30\t0\tG\t561\t              Escherichia\n"
        "20.00\t20\t20\tS\t562\t                Escherichia coli\n"
    ),
}
BRACKEN = {
    "S2": {
        "g": (BRACKEN_HEADER + "\n"
              "Malassezia\t55193\tG\t200\t0\t200\t0.66667\n"
              "Escherichia\t561\tG\t600\t0\t100\t0.33333\n"),
        "s": (BRACKEN_HEADER + "\n"
              "Malassezia restricta\t76775\tS\t150\t0\t150\t0.60000\n"
              "Escherichia coli\t562\tS\t500\t0\t100\t0.40000\n"),
    },
    "S10": {
        "g": (BRACKEN_HEADER + "\n"
              "Escherichia\t561\tG\t30\t0\t30\t1.00000\n"),
        "s": (BRACKEN_HEADER + "\n"
              "Escherichia coli\t562\tS\t20\t0\t20\t1.00000\n"),
    },
}
MPA = {
    "S2": "d__Bacteria\t900\nd__Bacteria|g__Escherichia\t600\nd__Bacteria|g__Escherichia|s__Escherichia_coli\t500\n",
    "S10": "d__Bacteria\t90\nd__Bacteria|g__Escherichia|s__Escherichia_coli\t20\n",
}
EXPECTED = {
    "kraken_count_genus.txt": ["name\ttaxonomy_id\tS10\tS2",
                               "Escherichia\t561\t30\t600",
                               "Malassezia\t55193\t0\t200"],
    "kraken_count_species.txt": ["name\ttaxonomy_id\tS10\tS2",
                                 "Escherichia coli\t562\t20\t500",
                                 "Malassezia restricta\t76775\t0\t150"],
    "bracken_count_genus.txt": ["name\ttaxonomy_id\tS10\tS2",
                                "Escherichia\t561\t30\t100",
                                "Malassezia\t55193\t0\t200"],
    "bracken_fraction_species.txt": ["name\ttaxonomy_id\tS10\tS2",
                                     "Escherichia coli\t562\t1.00000\t0.40000",
                                     "Malassezia restricta\t76775\t0.00000\t0.60000"],
    "kraken_count_lineage.txt": ["taxonomy\tS10\tS2",
                                 "d__Bacteria\t90\t900",
                                 "d__Bacteria|g__Escherichia\t0\t600",
                                 "d__Bacteria|g__Escherichia|s__Escherichia_coli\t20\t500"],
}
LEGACY = ["1-combine_mpa_std.txt", "2-combined_bracken_results_genus.txt", "step6.task.complete",
          "01-project-diversity.genus.txt", os.path.join("count_separated", "count_data_G.csv")]


def _lines(path):
    with open(path) as fh:
        return fh.read().splitlines()


def _write_inputs(in_dir):
    for sid, text in REPORTS.items():
        with open(os.path.join(in_dir, f"{sid}.nohuman.kraken.report.std.txt"), "w") as fh:
            fh.write(text)
        with open(os.path.join(in_dir, f"{sid}.nohuman.kraken.mpa.std.txt"), "w") as fh:
            fh.write(MPA[sid])
        for code in "gs":
            with open(os.path.join(in_dir, f"{sid}.{code}.bracken"), "w") as fh:
                fh.write(BRACKEN[sid][code])
            with open(os.path.join(in_dir, f"{sid}.diversity.{code}.txt"), "w") as fh:
                fh.write("Shannon's diversity: 1.25\nloading packages ... done\n")


def test_merge_layout_and_values():
    with tempfile.TemporaryDirectory() as tmp:
        in_dir, out_dir = os.path.join(tmp, "07-taxnh"), os.path.join(tmp, "08-merge")
        os.makedirs(in_dir)
        os.makedirs(os.path.join(out_dir, "count_separated"))
        _write_inputs(in_dir)
        for name in LEGACY:
            with open(os.path.join(out_dir, name), "w") as fh:
                fh.write("stale\n")

        assert run_merge_step(in_dir, out_dir)
        for name, expected in EXPECTED.items():
            assert _lines(os.path.join(out_dir, name)) == expected, name
        for name in LEGACY:
            assert not os.path.exists(os.path.join(out_dir, name)), name
        assert os.path.exists(os.path.join(out_dir, "step10.task.complete"))
        for level in ("genus", "species"):
            lines = _lines(os.path.join(out_dir, f"diversity_{level}.txt"))
            assert lines[0].split("\t")[:2] == ["Sample_ID", "Shannon_Diversity"]
            assert [ln.split("\t")[0] for ln in lines[1:]] == ["S10", "S2"]
            assert "1.25" in lines[1]

        # a second call is a checkpoint skip; with --force the same tables come back
        assert run_merge_step(in_dir, out_dir)
        with open(os.path.join(out_dir, "bracken_count_genus.txt"), "w") as fh:
            fh.write("broken\n")
        assert run_merge_step(in_dir, out_dir, force=True)
        assert _lines(os.path.join(out_dir, "bracken_count_genus.txt")) == EXPECTED["bracken_count_genus.txt"]

        # --project_prefix goes in front of every name and scopes its own files
        assert run_merge_step(in_dir, out_dir, force=True, prefix="PROJECT-")
        assert os.path.exists(os.path.join(out_dir, "PROJECT-kraken_count_species.txt"))
        assert os.path.exists(os.path.join(out_dir, "PROJECT-step10.task.complete"))
        assert os.path.exists(os.path.join(out_dir, "kraken_count_species.txt"))


def test_sample_id_ending_with_suffix_letter_is_kept():
    with tempfile.TemporaryDirectory() as tmp:
        in_dir, out_dir = os.path.join(tmp, "07-taxnh"), os.path.join(tmp, "08-merge")
        os.makedirs(in_dir)
        _write_inputs(in_dir)
        for suffix in ("nohuman.kraken.report.std.txt", "nohuman.kraken.mpa.std.txt",
                       "g.bracken", "s.bracken", "diversity.g.txt", "diversity.s.txt"):
            os.rename(os.path.join(in_dir, f"S2.{suffix}"), os.path.join(in_dir, f"sample_human.{suffix}"))
        assert run_merge_step(in_dir, out_dir)
        for name in ("kraken_count_genus.txt", "bracken_count_genus.txt", "kraken_count_lineage.txt"):
            header = _lines(os.path.join(out_dir, name))[0].split("\t")
            assert "sample_human" in header, name
        assert any(ln.startswith("sample_human\t") for ln in _lines(os.path.join(out_dir, "diversity_genus.txt")))


if __name__ == "__main__":
    for name, fn in sorted(globals().items()):
        if name.startswith("test_"):
            fn()
            print(f"PASS {name}")
