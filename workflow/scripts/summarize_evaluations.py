"""
Produce a combined evaluation summary for one solver/type combination.

Output file contains:
  1. A fixed-width classification table (C4 copy counts, summed over haplotypes)
     for the truth contigs and each time-limit condition.
  2. Per-contig alignment statistics grouped by time limit, with matched pairs
     before cross pairs within each block.
"""

import re
import sys
from collections import defaultdict

try:
    sys.stdout = open(snakemake.log[0], "w")   # type: ignore[name-defined]
    sys.stderr = open(snakemake.log[1], "w")   # type: ignore[name-defined]
    eval_paths     = list(snakemake.input.evals)          # type: ignore[name-defined]
    class_path     = snakemake.input.classification       # type: ignore[name-defined]
    out_path       = snakemake.output[0]                  # type: ignore[name-defined]
    truth_contig   = snakemake.wildcards.truth_contig     # type: ignore[name-defined]
    solver         = snakemake.wildcards.solver           # type: ignore[name-defined]
    seq_type       = snakemake.wildcards.type             # type: ignore[name-defined]
    time_limits    = sorted(snakemake.params.time_limits, key=float)  # type: ignore[name-defined]
except NameError:
    import argparse
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--evals",          nargs="+", required=True)
    p.add_argument("--classification", required=True)
    p.add_argument("--out",            required=True)
    p.add_argument("--truth-contig",   required=True)
    p.add_argument("--solver",         required=True)
    p.add_argument("--type",           required=True, dest="seq_type")
    p.add_argument("--time-limits",    nargs="+", required=True)
    _args        = p.parse_args()
    eval_paths   = _args.evals
    class_path   = _args.classification
    out_path     = _args.out
    truth_contig = _args.truth_contig
    solver       = _args.solver
    seq_type     = _args.seq_type
    time_limits  = sorted(_args.time_limits, key=float)


# ── Evaluation blocks ──────────────────────────────────────────────────────────

pat = re.compile(r'_eval_[^.]+\.([^.]+)\.(\d+)\.[^.]+\.(\d+)\.txt$')
by_time = defaultdict(dict)
for f in eval_paths:
    m = pat.search(str(f))
    if m:
        tl, num, tnum = m.group(1), int(m.group(2)), int(m.group(3))
        by_time[tl][(num, tnum)] = str(f)


def read_lines(path):
    lines = open(path).read().rstrip().splitlines()
    header = lines[0] if lines and lines[0].startswith("Per contig:") else None
    data   = lines[1:] if header else lines
    return header, "\n".join(data)


blocks = []
for tl in sorted(by_time, key=lambda x: float(x)):
    group      = by_time[tl]
    col_header = None
    rows       = {}
    for k in [(0, 1), (1, 2), (0, 2), (1, 1)]:
        if k in group:
            hdr, data = read_lines(group[k])
            if col_header is None and hdr:
                col_header = hdr
            rows[k] = data

    header_line = (col_header + "\n") if col_header else ""
    matched = "\n".join(rows[k] for k in [(0, 1), (1, 2)] if k in rows)
    cross   = "\n".join(rows[k] for k in [(0, 2), (1, 1)] if k in rows)
    blocks.append(f"{seq_type} {tl}\n{header_line}{matched}\n\n{cross}")


# ── Classification summary ─────────────────────────────────────────────────────

groups = defaultdict(lambda: dict(C4AL=0, C4AS=0, C4BL=0, C4BS=0, Tot=0, warn=[]))

with open(class_path) as fh:
    for line in fh:
        parts = line.split()
        if len(parts) < 7:
            continue
        name = parts[0]
        try:
            int(parts[2])
        except ValueError:
            continue

        if name.startswith(truth_contig + "."):
            key = truth_contig
        else:
            key = next(
                (f"{solver}_{seq_type}.{tl}"
                 for tl in time_limits
                 if name.startswith(f"{solver}_{seq_type}.{tl}.")),
                None,
            )
        if key is None:
            continue

        g = groups[key]
        g["C4AL"] += int(parts[2])
        g["C4AS"] += int(parts[3])
        g["C4BL"] += int(parts[4])
        g["C4BS"] += int(parts[5])
        g["Tot"]  += int(parts[6])
        g["warn"] += parts[7:]

cls_keys    = [truth_contig] + [f"{solver}_{seq_type}.{tl}" for tl in time_limits]
col_headers = ["Haplotype", "C4AL", "C4AS", "C4BL", "C4BS", "Tot", "warn"]
cls_rows    = [col_headers]
for key in cls_keys:
    if key in groups:
        g = groups[key]
        cls_rows.append([
            key,
            str(g["C4AL"]), str(g["C4AS"]), str(g["C4BL"]),
            str(g["C4BS"]), str(g["Tot"]), " ".join(g["warn"]),
        ])

col_widths = [max(len(row[i]) for row in cls_rows) for i in range(len(col_headers))]
cls_lines  = [
    "  ".join(cell.ljust(col_widths[i]) for i, cell in enumerate(row)).rstrip()
    for row in cls_rows
]

with open(out_path, "w") as fh:
    fh.write("\n".join(cls_lines) + "\n\n\n")
    fh.write("\n\n\n".join(blocks) + "\n")
