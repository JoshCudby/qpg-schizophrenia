"""
Produce a combined evaluation summary for one solver/type combination.

Output file contains:
  1. A fixed-width classification table (C4 copy counts, summed over haplotypes)
     for the truth contigs and each time-limit condition.
  2. Per-contig alignment statistics grouped by time limit, with matched pairs
     before cross pairs within each block.
"""

import logging
import re
from collections import defaultdict

from common.logging_utils import setup_logging

log = logging.getLogger("pipeline")

try:
    setup_logging(                                               # type: ignore[name-defined]
        stdout_path=snakemake.log.stdout,                       # type: ignore[name-defined]
        stderr_path=snakemake.log.stderr,                       # type: ignore[name-defined]
    )
    eval_paths     = list(snakemake.input.evals)          # type: ignore[name-defined]
    class_path     = snakemake.input.classification       # type: ignore[name-defined]
    energy_paths   = list(snakemake.input.energy)         # type: ignore[name-defined]
    out_path       = snakemake.output[0]                  # type: ignore[name-defined]
    truth_contig   = snakemake.wildcards.truth_contig     # type: ignore[name-defined]
    solver         = snakemake.wildcards.solver           # type: ignore[name-defined]
    seq_type       = snakemake.wildcards.type             # type: ignore[name-defined]
    time_limits    = sorted(snakemake.params.time_limits, key=float) \
        if type(snakemake.params.time_limits) is list \
            else [snakemake.params.time_limits]  # type: ignore[name-defined]
except NameError:
    import argparse
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--evals",          nargs="+", required=True)
    p.add_argument("--classification", required=True)
    p.add_argument("--energy",         nargs="+", default=[])
    p.add_argument("--out",            required=True)
    p.add_argument("--truth-contig",   required=True)
    p.add_argument("--solver",         required=True)
    p.add_argument("--type",           required=True, dest="seq_type")
    p.add_argument("--time-limits",    nargs="+", required=True)
    _args        = p.parse_args()
    eval_paths   = _args.evals
    class_path   = _args.classification
    energy_paths = _args.energy
    out_path     = _args.out
    truth_contig = _args.truth_contig
    solver       = _args.solver
    seq_type     = _args.seq_type
    time_limits  = sorted(_args.time_limits, key=float)


def read_lines(path: str) -> tuple[str | None, str]:
    """Read an evaluation file, separating the column header from data rows.

    Returns (header, data) where header is the first line if it starts with
    'Per contig:', otherwise None, and data is the remaining lines joined.
    """
    lines = open(path).read().rstrip().splitlines()
    header = lines[0] if lines and lines[0].startswith("Per contig:") else None
    data   = lines[1:] if header else lines
    return header, "\n".join(data)


# Energy files: {solver}_energy.{time_limit}.txt — time_limit=0 for file-based solutions.
energy_filename_re = re.compile(r'_energy\.([^.]+)\.txt$')
energy_by_time_limit: dict[str, float] = {}
for f in energy_paths:
    m = energy_filename_re.search(str(f))
    if m:
        try:
            energy_by_time_limit[m.group(1)] = float(open(f).read().strip())
        except (ValueError, OSError):
            pass

# Eval files: {solver}_eval_{type}.{time_limit}.{solution_idx}.{path_num}.{tc}.{truth_num}.txt
eval_filename_re = re.compile(r'_eval_[^.]+\.([^.]+)\.(\d+)\.(\d+)\.[^.]+\.(\d+)\.txt$')
evals_by_time_sol = defaultdict(dict)
for f in eval_paths:
    m = eval_filename_re.search(str(f))
    if m:
        time_limit, sol_idx, path_num, truth_num = (
            m.group(1), int(m.group(2)), int(m.group(3)), int(m.group(4))
        )
        evals_by_time_sol[(time_limit, sol_idx)][(path_num, truth_num)] = str(f)


def _sort_key(ts):
    """Sort (time_limit, solution_idx) with numeric time_limit ordering."""
    tl, si = ts
    try:
        return (float(tl), si)
    except ValueError:
        return (float("inf"), si)


blocks = []
for (time_limit, sol_idx) in sorted(evals_by_time_sol, key=_sort_key):
    group      = evals_by_time_sol[(time_limit, sol_idx)]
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
    energy  = energy_by_time_limit.get(time_limit)
    energy_str = f"  energy={energy:.4f}" if energy is not None else ""
    blocks.append(
        f"{seq_type} {time_limit} sol={sol_idx}{energy_str}\n{header_line}{matched}\n\n{cross}"
    )


# Classification: match names of the form {solver}_{type}.{time_limit}.{sol_idx}.
# Extract (time_limit, sol_idx) dynamically so new solution indices are picked up
# automatically without needing a hardcoded list.
cls_name_re = re.compile(
    r'^' + re.escape(f"{solver}_{seq_type}") + r'\.([^.]+)\.(\d+)\.'
)
classification_groups = defaultdict(lambda: dict(C4AL=0, C4AS=0, C4BL=0, C4BS=0, Tot=0, warn=[]))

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
            m = cls_name_re.match(name)
            key = f"{solver}_{seq_type}.{m.group(1)}.{m.group(2)}" if m else None
        if key is None:
            continue

        group = classification_groups[key]
        group["C4AL"] += int(parts[2])
        group["C4AS"] += int(parts[3])
        group["C4BL"] += int(parts[4])
        group["C4BS"] += int(parts[5])
        group["Tot"]  += int(parts[6])
        group["warn"] += parts[7:]

# Build ordered keys: truth first, then (time_limit, sol_idx) pairs in sort order.
ordered_keys = [truth_contig] + [
    f"{solver}_{seq_type}.{tl}.{si}"
    for tl, si in sorted({(tl, si) for tl, si in evals_by_time_sol}, key=_sort_key)
]
col_headers  = ["Haplotype", "C4AL", "C4AS", "C4BL", "C4BS", "Tot", "warn"]
cls_rows     = [col_headers]
for key in ordered_keys:
    if key in classification_groups:
        group = classification_groups[key]
        cls_rows.append([
            key,
            str(group["C4AL"]), str(group["C4AS"]), str(group["C4BL"]),
            str(group["C4BS"]), str(group["Tot"]), " ".join(group["warn"]),
        ])

col_widths = [max(len(row[i]) for row in cls_rows) for i in range(len(col_headers))]
cls_lines  = [
    "  ".join(cell.ljust(col_widths[i]) for i, cell in enumerate(row)).rstrip()
    for row in cls_rows
]

with open(out_path, "w") as fh:
    fh.write("\n".join(cls_lines) + "\n\n\n")
    fh.write("\n\n\n".join(blocks) + "\n")
