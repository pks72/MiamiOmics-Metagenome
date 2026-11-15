"""Unit tests for the Python helper scripts in bin/ (standard library only).

Run from the repository root:  python3 -m unittest discover -s tests/python -v
All inputs are small synthetic files written to a temporary folder.
"""
import csv
import importlib.util
import os
import sys
import tempfile
import unittest

BIN = os.path.join(os.path.dirname(__file__), "..", "..", "bin")


def load(name):
    spec = importlib.util.spec_from_file_location(name, os.path.join(BIN, f"{name}.py"))
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


merge_profiles = load("merge_profiles")
qc_summary = load("qc_summary")
taxprofiler_sheet = load("taxprofiler_to_profiles_sheet")
make_report = load("make_report")

# Synthetic Kraken2-style report: 6 columns, two-space indentation per level,
# an intermediate rank (P1) that must be folded into its parent.
KREPORT = (
    " 20.00\t20\t20\tU\t0\tunclassified\n"
    " 80.00\t80\t0\tR\t1\troot\n"
    " 80.00\t80\t0\tD\t2\t  Bacteria\n"
    " 80.00\t80\t0\tP\t1224\t    Pseudomonadota\n"
    " 80.00\t80\t0\tP1\t9999\t      Some subphylum\n"
    " 80.00\t80\t0\tG\t561\t        Escherichia\n"
    " 50.00\t50\t50\tS\t562\t          Escherichia coli\n"
    " 30.00\t30\t30\tS\t564\t          Escherichia fergusonii\n"
)
MPA = (
    "#mpa_vJun23_CHOCOPhlAnSGB_202403\n"
    "#clade_name\tNCBI_tax_id\trelative_abundance\tadditional_species\n"
    "UNCLASSIFIED\t-1\t10.0\t\n"
    "k__Bacteria\t2\t90.0\t\n"
    "k__Bacteria|p__Bacillota\t2|1239\t90.0\t\n"
)


def write(path, text):
    with open(path, "w") as h:
        h.write(text)
    return path


def read_tsv(path):
    with open(path) as h:
        return list(csv.reader(h, delimiter="\t"))


class TestMergeProfiles(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.mkdtemp()

    def test_kraken_lineages_and_counts(self):
        ab, summ = merge_profiles.parse_kraken_report(write(os.path.join(self.tmp, "a.txt"), KREPORT))
        self.assertEqual(summ, {"classified": 80, "unclassified": 20})
        self.assertEqual(ab["d__Bacteria|p__Pseudomonadota|g__Escherichia|s__Escherichia_coli"], 50)
        self.assertEqual(ab["d__Bacteria|p__Pseudomonadota|g__Escherichia"], 80)
        self.assertNotIn("Some_subphylum", "".join(ab))  # intermediate rank folded away
        self.assertEqual(ab["UNCLASSIFIED"], 20)

    def test_minimizer_columns_are_accepted(self):
        eight = "".join("\t".join(l.split("\t")[:3] + ["0", "0"] + l.split("\t")[3:]) for l in KREPORT.splitlines(True))
        ab, _ = merge_profiles.parse_kraken_report(write(os.path.join(self.tmp, "m.txt"), eight))
        self.assertEqual(ab["d__Bacteria|p__Pseudomonadota|g__Escherichia|s__Escherichia_fergusonii"], 30)

    def test_metaphlan(self):
        ab, summ = merge_profiles.parse_metaphlan_profile(write(os.path.join(self.tmp, "p.txt"), MPA))
        self.assertAlmostEqual(ab["k__Bacteria|p__Bacillota"], 90.0)
        self.assertAlmostEqual(summ["unclassified"], 10.0)

    def test_merge_cli_fills_missing_with_zero(self):
        a = write(os.path.join(self.tmp, "s1.kraken2.report.txt"), KREPORT)
        b = write(os.path.join(self.tmp, "s2.kraken2.report.txt"), KREPORT.replace("Escherichia fergusonii", "Escherichia albertii"))
        out = os.path.join(self.tmp, "k")
        merge_profiles.main(["--profiler", "kraken2", "--reports", b, a, "--outprefix", out])
        rows = read_tsv(out + ".lineage_table.tsv")
        self.assertEqual(rows[0], ["lineage", "s1", "s2"])  # samples sorted, names from files
        self.assertEqual(rows[1][0], "UNCLASSIFIED")
        alb = [r for r in rows if r[0].endswith("s__Escherichia_albertii")][0]
        self.assertEqual(alb[1:], ["0", "30"])

    def test_duplicate_sample_names_rejected(self):
        a = write(os.path.join(self.tmp, "x.txt"), KREPORT)
        with self.assertRaises(SystemExit):
            merge_profiles.main(["--profiler", "kraken2", "--reports", a, a, "--samples", "s", "s",
                                 "--outprefix", os.path.join(self.tmp, "d")])


class TestQcSummary(unittest.TestCase):
    def test_fastp_and_bowtie2(self):
        tmp = tempfile.mkdtemp()
        os.makedirs(os.path.join(tmp, "f")); os.makedirs(os.path.join(tmp, "b"))
        write(os.path.join(tmp, "f", "S1.fastp.json"),
              '{"summary":{"before_filtering":{"total_reads":200},"after_filtering":{"total_reads":150}}}')
        write(os.path.join(tmp, "b", "S1.bowtie2.log"), "75 reads; of these:\n  75 (100.00%) were paired\n4.00% overall alignment rate\n")
        out = os.path.join(tmp, "qc.tsv")
        qc_summary.main(["--fastp", os.path.join(tmp, "f"), "--bowtie2", os.path.join(tmp, "b"), "--output", out])
        rows = read_tsv(out)
        self.assertEqual(rows[1], ["S1", "200", "150", "75.0", "75", "4.0"])


class TestTaxprofilerSheet(unittest.TestCase):
    def test_collects_reports_and_sample_names(self):
        tmp = tempfile.mkdtemp()
        d = os.path.join(tmp, "kraken2", "db1"); os.makedirs(d)
        write(os.path.join(d, "S_1_db1.kraken2.kraken2.report.txt"), KREPORT)
        # intermediate Kraken2 report kept for Bracken (--bracken_save_intermediatekraken2): not a kraken2 profile
        write(os.path.join(d, "S_1_db1.bracken.kraken2.report.txt"), KREPORT)
        os.makedirs(os.path.join(tmp, "bracken", "db1"))
        # file names as written by nf-core/taxprofiler 2.0 (BRACKEN_BRACKEN ext.prefix + module suffix)
        write(os.path.join(tmp, "bracken", "db1", "S_1_db1.bracken.kraken2.report_bracken.txt"), KREPORT)
        write(os.path.join(tmp, "bracken", "db1", "S_1_db1.bracken.tsv"), "name\n")
        out = os.path.join(tmp, "p.csv")
        taxprofiler_sheet.main(["--taxprofiler_outdir", tmp, "--profilers", "kraken2,bracken", "--output", out])
        with open(out) as h:
            rows = list(csv.reader(h))
        self.assertEqual([r[:2] for r in rows[1:]], [["S_1", "bracken"], ["S_1", "kraken2"]])


class TestReport(unittest.TestCase):
    def test_report_embeds_tables_and_notes(self):
        tmp = tempfile.mkdtemp()
        t = write(os.path.join(tmp, "bracken_permanova.tsv"), "distance\tR2\tp\nbray\t0.5\t0.01\n")
        n = write(os.path.join(tmp, "bracken_da_SKIPPED.txt"), "skipped for a reason")
        out = os.path.join(tmp, "r.html")
        make_report.main(["--inputs", t, n, "--output", out])
        with open(out) as h:
            html = h.read()
        self.assertIn("bracken_permanova.tsv", html)
        self.assertIn("skipped for a reason", html)


if __name__ == "__main__":
    sys.exit(unittest.main())
