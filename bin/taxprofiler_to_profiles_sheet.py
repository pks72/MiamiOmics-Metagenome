#!/usr/bin/env python3
"""Create a ``--input_profiles`` sheet from an nf-core/taxprofiler
results directory, so its per-sample profiles can be analysed by this pipeline's
downstream entry.

It looks for per-sample reports in the standard taxprofiler layout:

  <outdir>/kraken2/<db_name>/<sample>_<db_name>.kraken2.kraken2.report.txt
  <outdir>/bracken/<db_name>/<sample>_<db_name>.bracken.kraken2.report_bracken*.txt
  <outdir>/metaphlan/<db_name>/<sample>_<db_name>.metaphlan_profile.txt

The intermediate Kraken2 reports that taxprofiler keeps for Bracken
(``--bracken_save_intermediatekraken2``: ``*.bracken.kraken2.report.txt``) are skipped,
so they are not mistaken for a second Kraken2 profile of the same sample.
Without ``--perform_runmerging`` taxprofiler names files ``<sample>_<run_accession>_<db>``,
so the sample names in the sheet will include the run accession.

and writes ``sample,profiler,report`` rows. Aggregated tables (e.g. taxprofiler's
``combine`` / ``taxpasta`` outputs) are ignored: this pipeline merges per-sample files
itself. Use ``--db`` when a profiler was run against several databases.
HUMAnN outputs (not produced by taxprofiler) can be added with ``--humann_dir``.

Standard library only.
"""
import argparse
import csv
import glob
import os
import re
import sys

__version__ = "1.0.0"

PATTERNS = {
    "kraken2": "*.kraken2.report.txt",
    "bracken": "*report_bracken*.txt",
    "metaphlan": "*metaphlan_profile.txt",
}
# files matching PATTERNS that are not profiles of that profiler
EXCLUDE = {
    "kraken2": ".bracken.kraken2.report.txt",
}
HUMANN = {
    "humann_pathabundance": "*_pathabundance.tsv",
    "humann_genefamilies": "*_genefamilies.tsv",
}


def sample_from_file(fname, db):
    """'<sample>_<db>.<suffix>' -> '<sample>'; fall back to text before the first dot."""
    marker = f"_{db}."
    if db and marker in fname:
        return fname[: fname.index(marker)]
    return fname.split(".")[0]


def collect(outdir, profiler, pattern, wanted_db):
    root = os.path.join(outdir, profiler)
    if not os.path.isdir(root):
        return []
    dbs = sorted(d for d in os.listdir(root) if os.path.isdir(os.path.join(root, d)))
    if wanted_db:
        dbs = [d for d in dbs if d == wanted_db]
    hits = {d: sorted(f for f in glob.glob(os.path.join(root, d, pattern))
                      if not (profiler in EXCLUDE and f.endswith(EXCLUDE[profiler])))
            for d in dbs}
    hits = {d: f for d, f in hits.items() if f}
    if len(hits) > 1:
        sys.exit(f"ERROR: {profiler} has results for several databases {sorted(hits)}; choose one with --db")
    rows = []
    for d, files in hits.items():
        for f in files:
            rows.append((sample_from_file(os.path.basename(f), d), profiler, os.path.abspath(f)))
    return rows


def main(argv=None):
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--taxprofiler_outdir", required=True, help="nf-core/taxprofiler --outdir")
    p.add_argument("--profilers", default="kraken2,bracken,metaphlan", help="Comma-separated profilers to collect")
    p.add_argument("--db", default=None,
                   help="Database sub-folder to use when several exist: one name for all profilers, "
                        "or per profiler, e.g. 'kraken2=k2_std,bracken=k2_std'")
    p.add_argument("--humann_dir", default=None, help="Folder with <sample>_pathabundance.tsv / _genefamilies.tsv")
    p.add_argument("--output", default="profiles.csv")
    p.add_argument("--version", action="version", version=f"%(prog)s {__version__}")
    args = p.parse_args(argv)

    db_for = {}
    if args.db and "=" in args.db:
        db_for = dict(x.strip().split("=", 1) for x in args.db.split(",") if x.strip())
    rows = []
    for prof in [x.strip() for x in args.profilers.split(",") if x.strip()]:
        if prof not in PATTERNS:
            sys.exit(f"ERROR: unknown profiler '{prof}' (supported: {', '.join(PATTERNS)})")
        rows += collect(args.taxprofiler_outdir, prof, PATTERNS[prof], db_for.get(prof) if db_for else args.db)
    if args.humann_dir:
        for prof, pat in HUMANN.items():
            for f in sorted(glob.glob(os.path.join(args.humann_dir, pat))):
                sample = re.sub(r"_(pathabundance|genefamilies)\.tsv$", "", os.path.basename(f))
                rows.append((sample, prof, os.path.abspath(f)))
    if not rows:
        sys.exit("ERROR: no per-sample profiles found; check --taxprofiler_outdir / --profilers")
    seen = set()
    for s, prof, _ in rows:
        if (s, prof) in seen:
            sys.exit(f"ERROR: sample '{s}' appears twice for {prof} (several runs per sample? use taxprofiler --perform_runmerging)")
        seen.add((s, prof))
    with open(args.output, "w", newline="") as out:
        w = csv.writer(out, lineterminator="\n")
        w.writerow(["sample", "profiler", "report"])
        w.writerows(sorted(rows, key=lambda r: (r[1], r[0])))
    print(f"[taxprofiler_to_profiles_sheet] {len(rows)} rows -> {args.output}", file=sys.stderr)


if __name__ == "__main__":
    main()
