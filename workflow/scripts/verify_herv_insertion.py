"""
Read a GAF produced by aligning herv_k_c4.fa against the final pangenome GFA
and emit a one-line diagnostic.

Pass: any alignment with identity >= MIN_IDENTITY
  → "ok\tHERV\tnodes=[n1,n2,...]"
Fail: no alignment meets the threshold
  → "fail\tHERV"   (exit code 1)

Identity is computed as residue_matches / alignment_block_length (cols 10/11).
"""

import logging
import re
import sys

from common.logging_utils import setup_logging

MIN_IDENTITY = 0.75

try:
    setup_logging(                                               # type: ignore[name-defined]
        stdout_path=snakemake.log.stdout,                       # type: ignore[name-defined]
        stderr_path=snakemake.log.stderr,                       # type: ignore[name-defined]
    )
    gaf_path = snakemake.input.gaf                             # type: ignore[name-defined]
    out_path  = snakemake.output.out                           # type: ignore[name-defined]
except NameError:
    setup_logging()
    import argparse
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("gaf", help="GAF file from minigraph")
    p.add_argument("out", help="output diagnostic file")
    _args    = p.parse_args()
    gaf_path = _args.gaf
    out_path  = _args.out

log = logging.getLogger("pipeline")


def parse_nodes(path_field: str) -> list[str]:
    """Return node IDs (as strings) from a GAF path like '>1<2>3'."""
    return re.findall(r"[<>]?(\d+)", path_field)


aligned_nodes = []

with open(gaf_path) as fh:
    for line in fh:
        line = line.strip()
        if not line:
            continue
        cols = line.split("\t")
        if len(cols) < 11:
            log.warning("Short GAF line skipped: %s", line)
            continue
        residue_matches = int(cols[9])
        block_len       = int(cols[10])
        identity = residue_matches / block_len if block_len else 0.0
        log.info("query=%s  identity=%.4f  (%d/%d)  path=%s",
                 cols[0], identity, residue_matches, block_len, cols[5])
        if identity >= MIN_IDENTITY:
            aligned_nodes.extend(parse_nodes(cols[5]))

seen = set()
unique_nodes = []
for n in aligned_nodes:
    if n not in seen:
        seen.add(n)
        unique_nodes.append(n)

if unique_nodes:
    line_out = f"ok\tHERV\tnodes=[{','.join(unique_nodes)}]"
else:
    line_out = "fail\tHERV"

log.info("%s", line_out)
with open(out_path, "w") as fh:
    fh.write(line_out + "\n")

if not unique_nodes:
    sys.exit(1)
