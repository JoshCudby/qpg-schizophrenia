"""
Search the C4 pangenome graph for diagnostic amino-acid motifs, including
sequences that span node boundaries.

Output (one line per tier-1 motif):
  ok\t<label>\tnodes=[n1,n2,...]
  fail\t<label>

Tier-2 (fallback) motifs are logged but not written to the output file.
Exits with code 1 if any tier-1 motif is absent.
"""

import logging
import sys
from collections import defaultdict
from Bio.Seq import Seq

from common.logging_utils import setup_logging

try:
    setup_logging(                                               # type: ignore[name-defined]
        stdout_path=snakemake.log.stdout,                       # type: ignore[name-defined]
        stderr_path=snakemake.log.stderr,                       # type: ignore[name-defined]
    )
    gfa_path = snakemake.input[0]                               # type: ignore[name-defined]
    out_path  = snakemake.output[0]                             # type: ignore[name-defined]
except NameError:
    setup_logging()
    import argparse
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("gfa", help="path-free GFA (alfapang.final.gfa)")
    p.add_argument("out", help="output diagnostic file")
    _args    = p.parse_args()
    gfa_path = _args.gfa
    out_path  = _args.out

log = logging.getLogger("pipeline")

PRIMARY   = {"LSPVIH": "C4B", "PCPVLD": "C4A"}
SECONDARY = {"HLLR": "C4B-fallback", "DDVL": "C4A-fallback"}

# Sufficient to find any 18-nt codon across up to 3 node boundaries with
# any frame offset (18 + 2*frame_max + some margin).
MAX_WINDOW = 100


def reverse_orient(orient: str) -> str:
    """Return the opposite GFA orientation symbol ('+' ↔ '-')."""
    return '-' if orient == '+' else '+'


nodes = {}
adj   = defaultdict(list)

with open(gfa_path) as f:
    for line in f:
        if line.startswith('S\t'):
            parts = line.split('\t')
            nodes[parts[1]] = parts[2].strip()
        elif line.startswith('L\t'):
            parts = line.split('\t')
            s, so, d, do = parts[1], parts[2], parts[3], parts[4]
            adj[(s, so)].append((d, do))
            adj[(d, reverse_orient(do))].append((s, reverse_orient(so)))

log.info("Graph: %d nodes, search window: %d bp", len(nodes), MAX_WINDOW)


def get_seq(node_id: str, orient: str) -> str:
    """Return the node sequence in the given orientation ('+' = forward, '-' = rc)."""
    seq = nodes[node_id]
    return seq if orient == '+' else str(Seq(seq).reverse_complement())


def contains_motif(seq: str, motif: str) -> bool:
    """Return True if motif is found in any of the three forward reading frames."""
    s = Seq(seq.upper())
    for frame in range(3):
        sub = s[frame:]
        sub = sub[:len(sub) - len(sub) % 3]
        if motif in str(sub.translate(to_stop=False)):
            return True
    return False


def find_in_graph(motif: str) -> list[list[str]]:
    """Return deduplicated node-path lists where the amino-acid motif is found.

    Checks individual nodes first, then junctions between adjacent nodes using
    MAX_WINDOW bp from each side to catch motifs that span node boundaries.
    """
    seen = set()
    hits = []

    for nid in nodes:
        for orient in ('+', '-'):
            if contains_motif(get_seq(nid, orient), motif):
                key = (nid,)
                if key not in seen:
                    seen.add(key)
                    hits.append([nid])

    for (n1, o1), neighbors in adj.items():
        for (n2, o2) in neighbors:
            junction = get_seq(n1, o1)[-MAX_WINDOW:] + get_seq(n2, o2)[:MAX_WINDOW]
            if contains_motif(junction, motif):
                key = (n1, n2)
                if key not in seen:
                    seen.add(key)
                    hits.append([n1, n2])

    return hits


output_lines   = []
missing_primary = []

for motif, label in PRIMARY.items():
    hits = find_in_graph(motif)
    if hits:
        seen_nodes = set()
        unique_nodes = []
        for node_path in hits:
            for n in node_path:
                if n not in seen_nodes:
                    seen_nodes.add(n)
                    unique_nodes.append(n)
            log.info("  ok    %-8s (%s, tier-1)  nodes=%s", motif, label, node_path)
        line_out = f"ok\t{label}\tnodes=[{','.join(unique_nodes)}]"
    else:
        log.warning("  FAIL  %-8s (%s, tier-1)  not found in graph", motif, label)
        missing_primary.append(motif)
        line_out = f"fail\t{label}"
    output_lines.append(line_out)

for motif, label in SECONDARY.items():
    hits = find_in_graph(motif)
    if hits:
        for node_path in hits:
            log.info("  ok    %-8s (%s, tier-2)  nodes=%s", motif, label, node_path)
    else:
        log.warning("  warn  %-8s (%s, tier-2)  not found in graph", motif, label)

if missing_primary:
    log.warning("FAIL — primary motif(s) missing: %s", missing_primary)
else:
    log.info("PASS — all primary C4 diagnostic motifs present.")

with open(out_path, "w") as fh:
    for line in output_lines:
        fh.write(line + "\n")

if missing_primary:
    sys.exit(1)
