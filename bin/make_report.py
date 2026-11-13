#!/usr/bin/env python3
"""Build a single self-contained HTML summary report from pipeline tables and figures.

All PNG figures are embedded (base64), so the report is one portable file. Tables are
shown as previews (first --max_rows rows); full tables stay in the results folders.
Files are grouped into sections by the profiler prefix of their name (e.g. ``bracken_``).
Standard library only.
"""
import argparse
import base64
import csv
import datetime
import html
import os
import sys

__version__ = "1.0.0"

SECTION_ORDER = ["bracken", "kraken2", "metaphlan", "humann", "qc"]
TABLE_PRIORITY = ["sample_summary", "sample_qc", "permanova", "betadisper", "alpha_tests",
                  "differential_abundance", "summary"]


def section_of(name):
    for s in SECTION_ORDER:
        if name.startswith(s):
            return s
    return "other"


def table_html(path, max_rows):
    with open(path, newline="") as handle:
        rows = list(csv.reader(handle, delimiter="\t"))
    if not rows:
        return "<p><em>empty table</em></p>"
    head, body = rows[0], rows[1:]
    out = ["<div class='tbl'><table><thead><tr>"]
    out += [f"<th>{html.escape(h)}</th>" for h in head]
    out.append("</tr></thead><tbody>")
    for r in body[:max_rows]:
        cells = []
        for c in r:
            try:
                v = float(c)
                c = f"{v:.4g}" if not v.is_integer() else c
            except ValueError:
                pass
            cells.append(f"<td>{html.escape(c[:80])}</td>")
        out.append("<tr>" + "".join(cells) + "</tr>")
    out.append("</tbody></table></div>")
    if len(body) > max_rows:
        out.append(f"<p class='note'>Showing {max_rows} of {len(body)} rows.</p>")
    return "".join(out)


def main(argv=None):
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--inputs", nargs="+", required=True, help="Tables (.tsv), figures (.png) and notes (.txt)")
    p.add_argument("--title", default="MiamiOmics-Metagenome summary report")
    p.add_argument("--versions", help="software_versions.yml to append")
    p.add_argument("--params", help="Optional text/YAML file with run parameters to append")
    p.add_argument("--max_rows", type=int, default=15)
    p.add_argument("--output", default="summary_report.html")
    p.add_argument("--version", action="version", version=f"%(prog)s {__version__}")
    args = p.parse_args(argv)

    files = sorted({os.path.basename(f): f for f in args.inputs if os.path.isfile(f)}.items())
    sections = {}
    for name, path in files:
        sections.setdefault(section_of(name), []).append((name, path))

    css = ("body{font-family:Helvetica,Arial,sans-serif;max-width:1100px;margin:2em auto;color:#222}"
           "h1{border-bottom:2px solid #444}h2{margin-top:2em;border-bottom:1px solid #bbb}"
           "img{max-width:100%;border:1px solid #ddd;margin:.5em 0}"
           ".tbl{overflow-x:auto}table{border-collapse:collapse;font-size:12px}"
           "td,th{border:1px solid #ccc;padding:2px 6px;text-align:left}th{background:#f2f2f2}"
           ".note{color:#666;font-size:12px}.skip{background:#fff6e0;padding:.4em;border-left:4px solid #e0a000}"
           "pre{background:#f6f6f6;padding:.6em;font-size:12px;overflow-x:auto}")
    out = [f"<!DOCTYPE html><html><head><meta charset='utf-8'><title>{html.escape(args.title)}</title>"
           f"<style>{css}</style></head><body><h1>{html.escape(args.title)}</h1>",
           f"<p class='note'>Generated {datetime.datetime.now():%Y-%m-%d %H:%M} by make_report.py {__version__}. "
           "Statistical results describe association only; check sample sizes, dispersion (betadisper) "
           "and filtering settings before interpreting.</p>"]
    order = [s for s in SECTION_ORDER + ["other"] if s in sections]
    out.append("<ul>" + "".join(f"<li><a href='#{s}'>{s}</a></li>" for s in order) + "</ul>")
    for s in order:
        items = sections[s]
        out.append(f"<h2 id='{s}'>{html.escape(s)}</h2>")
        for name, path in items:
            if name.endswith(".txt"):
                with open(path) as handle:
                    out.append(f"<p class='skip'><b>{html.escape(name)}</b>: {html.escape(handle.read().strip())}</p>")
        for name, path in items:
            if name.endswith(".png"):
                with open(path, "rb") as handle:
                    b64 = base64.b64encode(handle.read()).decode()
                out.append(f"<h3>{html.escape(name)}</h3><img alt='{html.escape(name)}' src='data:image/png;base64,{b64}'>")
        tables = [(n, pth) for n, pth in items if n.endswith(".tsv")]
        tables.sort(key=lambda t: next((i for i, k in enumerate(TABLE_PRIORITY) if k in t[0]), len(TABLE_PRIORITY)))
        for name, path in tables:
            out.append(f"<h3>{html.escape(name)}</h3>" + table_html(path, args.max_rows))
    for label, path in (("Run parameters", args.params), ("Software versions", args.versions)):
        if path and os.path.isfile(path):
            with open(path) as handle:
                out.append(f"<h2>{label}</h2><pre>{html.escape(handle.read())}</pre>")
    out.append("</body></html>")
    with open(args.output, "w") as handle:
        handle.write("\n".join(out))
    print(f"[make_report] wrote {args.output} ({len(files)} input files)", file=sys.stderr)


if __name__ == "__main__":
    main()
