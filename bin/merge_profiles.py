#!/usr/bin/env python3
"""Merge per-sample taxonomic profiles into one lineage x sample abundance table.

Supported inputs
  kraken2   Kraken2 report (``--report``; 6 columns, or 8 with ``--report-minimizer-data``)
  bracken   Bracken Kraken-style report (``bracken -w``), same layout as a Kraken2 report
  metaphlan MetaPhlAn 3/4 profile (``#`` comment lines; clade, taxid, rel. abundance, ...)

Output (``<outprefix>``)
  .lineage_table.tsv   rows = taxa as MPA-style lineages (``d__Bacteria|p__...|s__...``),
                       columns = samples. Kraken2/Bracken values are clade read counts,
                       MetaPhlAn values are relative abundances (percent).
  .sample_summary.tsv  per-sample totals (classified / unclassified where available).

Only standard ranks are kept (domain, kingdom, phylum, class, order, family, genus,
species; plus t__ strains for MetaPhlAn). Intermediate Kraken ranks (e.g. ``P3``, ``S1``)
are folded into their parent: their reads are already included in the parent clade count.

Standard library only, so it runs in any Python >= 3.8 container.
"""
import argparse
import csv
import os
import re
import sys

__version__ = "1.0.0"

# Kraken rank code -> MPA prefix (only the standard ranks are emitted)
KRAKEN_RANKS = {"D": "d", "K": "k", "P": "p", "C": "c", "O": "o", "F": "f", "G": "g", "S": "s"}
UNCLASSIFIED = "UNCLASSIFIED"


def clean_name(name):
    """Make a taxon name safe for an MPA lineage: trim, spaces -> underscores, no pipes."""
    name = name.strip()
    name = re.sub(r"\s+", "_", name)
    return name.replace("|", "_")


def parse_kraken_report(path):
    """Return (dict lineage -> clade reads, summary dict) for a Kraken2/Bracken report."""
    abundances = {}
    summary = {"classified": 0, "unclassified": 0}
    stack = []  # list of (depth, mpa_token or None)
    with open(path) as handle:
        for raw in handle:
            if not raw.strip() or raw.startswith("#") or raw.startswith("%"):
                continue
            fields = raw.rstrip("\n").split("\t")
            if len(fields) == 8:      # --report-minimizer-data
                fields = fields[:3] + fields[5:]
            if len(fields) != 6:
                raise ValueError(f"{path}: expected 6 or 8 tab-separated columns, got {len(fields)}")
            _pct, clade_reads, _taxon_reads, rank, _taxid, name = fields
            clade_reads = float(clade_reads)
            depth = (len(name) - len(name.lstrip(" "))) // 2
            name = name.strip()
            if rank == "U":
                summary["unclassified"] += clade_reads
                if clade_reads > 0:
                    abundances[UNCLASSIFIED] = abundances.get(UNCLASSIFIED, 0) + clade_reads
                continue
            if rank == "R":
                summary["classified"] += clade_reads
            while stack and stack[-1][0] >= depth:
                stack.pop()
            prefix = KRAKEN_RANKS.get(rank)
            token = f"{prefix}__{clean_name(name)}" if prefix else None
            stack.append((depth, token))
            if token is None:
                continue
            lineage = "|".join(t for _, t in stack if t)
            abundances[lineage] = abundances.get(lineage, 0) + clade_reads
    return abundances, summary


def parse_metaphlan_profile(path):
    """Return (dict lineage -> relative abundance, summary dict) for a MetaPhlAn profile."""
    abundances = {}
    with open(path) as handle:
        for raw in handle:
            if not raw.strip() or raw.startswith("#"):
                continue
            fields = raw.rstrip("\n").split("\t")
            if len(fields) < 2:
                continue
            value_col = 2 if len(fields) >= 3 else 1
            try:
                value = float(fields[value_col])
            except ValueError:
                continue  # header-like line without '#'
            clade = fields[0].strip()
            clade = UNCLASSIFIED if clade.upper() == UNCLASSIFIED else clade
            abundances[clade] = abundances.get(clade, 0) + value
    summary = {"classified": 100 - abundances.get(UNCLASSIFIED, 0),
               "unclassified": abundances.get(UNCLASSIFIED, 0)}
    return abundances, summary


def sample_name_from_path(path, strip_regex):
    """Derive a sample name from a file name by removing a suffix pattern."""
    base = os.path.basename(path)
    return re.sub(strip_regex, "", base) if strip_regex else base


def merge(profiles):
    """profiles: list of (sample, dict). Returns sorted lineages and a dense matrix."""
    lineages = sorted({lin for _, ab in profiles for lin in ab})
    # Keep UNCLASSIFIED as the first row so it is easy to find and drop
    if UNCLASSIFIED in lineages:
        lineages.remove(UNCLASSIFIED)
        lineages.insert(0, UNCLASSIFIED)
    return lineages, [[ab.get(lin, 0) for _, ab in profiles] for lin in lineages]


def fmt(x):
    return str(int(x)) if float(x).is_integer() else f"{x:.6g}"


def main(argv=None):
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--profiler", required=True, choices=["kraken2", "bracken", "metaphlan"])
    p.add_argument("--reports", required=True, nargs="+", help="Per-sample report files")
    p.add_argument("--samples", nargs="+", help="Sample names, same order as --reports "
                   "(default: file name with --strip_regex removed)")
    p.add_argument("--strip_regex", default=r"(\.kraken2)?(\.report)?(_bracken)?(\.metaphlan_profile)?\.txt$|\.tsv$",
                   help="Regex removed from file names to get sample names when --samples is not given")
    p.add_argument("--outprefix", required=True, help="Output prefix, e.g. results/bracken")
    p.add_argument("--version", action="version", version=f"%(prog)s {__version__}")
    args = p.parse_args(argv)

    if args.samples and len(args.samples) != len(args.reports):
        p.error("--samples and --reports must have the same length")
    samples = args.samples or [sample_name_from_path(r, args.strip_regex) for r in args.reports]
    if len(set(samples)) != len(samples):
        p.error(f"duplicate sample names: {sorted(s for s in set(samples) if samples.count(s) > 1)}")

    parser = parse_metaphlan_profile if args.profiler == "metaphlan" else parse_kraken_report
    parsed = [parser(r) for r in args.reports]
    order = sorted(range(len(samples)), key=lambda i: samples[i])
    samples = [samples[i] for i in order]
    parsed = [parsed[i] for i in order]

    lineages, matrix = merge(list(zip(samples, [ab for ab, _ in parsed])))
    with open(f"{args.outprefix}.lineage_table.tsv", "w", newline="") as out:
        w = csv.writer(out, delimiter="\t", lineterminator="\n")
        w.writerow(["lineage"] + samples)
        for lin, row in zip(lineages, matrix):
            w.writerow([lin] + [fmt(v) for v in row])

    unit = "percent" if args.profiler == "metaphlan" else "reads"
    with open(f"{args.outprefix}.sample_summary.tsv", "w", newline="") as out:
        w = csv.writer(out, delimiter="\t", lineterminator="\n")
        w.writerow(["sample", "profiler", "unit", "classified", "unclassified", "n_lineages"])
        for s, (ab, summ) in zip(samples, parsed):
            w.writerow([s, args.profiler, unit, fmt(summ["classified"]), fmt(summ["unclassified"]),
                        sum(1 for k, v in ab.items() if k != UNCLASSIFIED and v > 0)])

    print(f"[merge_profiles] {args.profiler}: {len(samples)} samples, {len(lineages)} lineages", file=sys.stderr)


if __name__ == "__main__":
    main()
