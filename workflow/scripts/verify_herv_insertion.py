"""
Read a GAF produced by aligning herv_k_c4.fa against the final pangenome GFA
and emit a one-line diagnostic.

Pass: any alignment with identity >= MIN_IDENTITY
  → "ok\tHERV\tnodes=[n1,n2,...]"
Fail: no alignment meets the threshold
  → "fail\tHERV"   (exit code 1)

Identity is computed as residue_matches / alignment_block_length (cols 10/11).
"""

import re
import sys

MIN_IDENTITY = 0.75

try:
    sys.stdout = open(snakemake.log[0], "w")   # type: ignore[name-defined]
    sys.stderr = open(snakemake.log[1], "w")   # type: ignore[name-defined]
    gaf_path = snakemake.input.gaf             # type: ignore[name-defined]
    out_path  = snakemake.output.out           # type: ignore[name-defined]
except NameError:
    import argparse
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("gaf", help="GAF file from minigraph")
    p.add_argument("out", help="output diagnostic file")
    _args    = p.parse_args()
    gaf_path = _args.gaf
    out_path  = _args.out


def parse_nodes(path_field):
    """Return node IDs (as strings) from a GAF path like '>1<2>3'."""
    return re.findall(r"[<>]?(\d+)", path_field)


passing_nodes = []

with open(gaf_path) as fh:
    for line in fh:
        line = line.strip()
        if not line:
            continue
        cols = line.split("\t")
        if len(cols) < 11:
            print(f"WARNING: short GAF line skipped: {line}", file=sys.stderr)
            continue
        residue_matches = int(cols[9])
        block_len       = int(cols[10])
        identity = residue_matches / block_len if block_len else 0.0
        print(
            f"query={cols[0]}  identity={identity:.4f}"
            f"  ({residue_matches}/{block_len})  path={cols[5]}"
        )
        if identity >= MIN_IDENTITY:
            passing_nodes.extend(parse_nodes(cols[5]))

# Deduplicate while preserving order of first occurrence.
seen = set()
unique_nodes = []
for n in passing_nodes:
    if n not in seen:
        seen.add(n)
        unique_nodes.append(n)

if unique_nodes:
    line_out = f"ok\tHERV\tnodes=[{','.join(unique_nodes)}]"
else:
    line_out = "fail\tHERV"

print(line_out)
with open(out_path, "w") as fh:
    fh.write(line_out + "\n")

if not unique_nodes:
    sys.exit(1)
