#!/usr/bin/env python3
"""Summarise per-sample read counts through read QC (fastp JSON) and host removal
(Bowtie2 log) into one table.

Sample names are taken from the file names: ``<sample>.fastp.json`` and
``<sample>.bowtie2.log``. Either folder may be missing or empty.
Standard library only.
"""
import argparse
import csv
import glob
import json
import os
import re

__version__ = "1.0.0"


def read_fastp(path):
    with open(path) as handle:
        s = json.load(handle)["summary"]
    return s["before_filtering"]["total_reads"], s["after_filtering"]["total_reads"]


def read_bowtie2(path):
    """Return (input reads or pairs, overall alignment rate %) from a Bowtie2 log."""
    total, rate = None, None
    with open(path) as handle:
        for line in handle:
            m = re.match(r"\s*(\d+) reads; of these:", line)
            if m and total is None:
                total = int(m.group(1))
            m = re.match(r"\s*([\d.]+)% overall alignment rate", line)
            if m:
                rate = float(m.group(1))
    return total, rate


def main(argv=None):
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--fastp", default=None, help="Folder with <sample>.fastp.json files")
    p.add_argument("--bowtie2", default=None, help="Folder with <sample>.bowtie2.log files")
    p.add_argument("--output", default="qc_read_summary.tsv")
    p.add_argument("--version", action="version", version=f"%(prog)s {__version__}")
    args = p.parse_args(argv)

    rows = {}
    for f in sorted(glob.glob(os.path.join(args.fastp or "", "*.fastp.json"))) if args.fastp else []:
        s = os.path.basename(f)[: -len(".fastp.json")]
        raw, kept = read_fastp(f)
        rows.setdefault(s, {})
        rows[s].update(reads_raw=raw, reads_after_qc=kept, pct_kept_qc=round(100 * kept / raw, 2) if raw else "")
    for f in sorted(glob.glob(os.path.join(args.bowtie2 or "", "*.bowtie2.log"))) if args.bowtie2 else []:
        s = os.path.basename(f)[: -len(".bowtie2.log")]
        total, rate = read_bowtie2(f)
        rows.setdefault(s, {})
        rows[s].update(host_input_reads_or_pairs=total if total is not None else "",
                       host_alignment_pct=rate if rate is not None else "")
    cols = ["reads_raw", "reads_after_qc", "pct_kept_qc", "host_input_reads_or_pairs", "host_alignment_pct"]
    with open(args.output, "w", newline="") as out:
        w = csv.writer(out, delimiter="\t", lineterminator="\n")
        w.writerow(["sample"] + cols)
        for s in sorted(rows):
            w.writerow([s] + [rows[s].get(c, "") for c in cols])


if __name__ == "__main__":
    main()
