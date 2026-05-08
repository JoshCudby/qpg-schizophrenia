"""
Search the C4 pangenome graph for diagnostic amino-acid motifs, including
sequences that span node boundaries.

Path lines are intentionally stripped before odgi unchop, so this script
works directly from the graph topology (S and L lines).  From each node it
follows edges, collecting sequence up to MAX_WINDOW bp, then searches all
6 reading frames for the target motifs.

Fails (sys.exit 1) if either primary tier-1 motif is absent, blocking the
downstream minigraph_cov step.
"""

import sys
from collections import defaultdict
from Bio.Seq import Seq

try:
    sys.stdout = open(snakemake.log[0], "w")  # type: ignore[name-defined]
    sys.stderr = open(snakemake.log[1], "w")  # type: ignore[name-defined]
    gfa_path = snakemake.input[0]             # type: ignore[name-defined]
    out_path  = snakemake.output[0]           # type: ignore[name-defined]
except NameError:
    import argparse
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("gfa",  help="path-free GFA (alfapang.final.gfa)")
    p.add_argument("out",  help="output report file")
    _args    = p.parse_args()
    gfa_path = _args.gfa
    out_path  = _args.out

print('Starting verify_c4_graph.py')

PRIMARY   = {"LSPVIH": "C4B", "PCPVLD": "C4A"}
SECONDARY = {"HLLR": "C4B-fallback", "DDVL": "C4A-fallback"}

# Sufficient to find any 18-nt codon across up to 3 node boundaries with
# any frame offset (18 + 2*frame_max + some margin).
MAX_WINDOW = 100


def rc_orient(o):
    return '-' if o == '+' else '+'


# ── Load graph ────────────────────────────────────────────────────────────────
nodes = {}
adj   = defaultdict(list)   # (node_id, orient) → [(node_id, orient)]

with open(gfa_path) as f:
    for line in f:
        if line.startswith('S\t'):
            parts = line.split('\t')
            nodes[parts[1]] = parts[2].strip()
        elif line.startswith('L\t'):
            parts = line.split('\t')
            s, so, d, do = parts[1], parts[2], parts[3], parts[4]
            adj[(s, so)].append((d, do))
            adj[(d, rc_orient(do))].append((s, rc_orient(so)))


def get_seq(nid, orient):
    seq = nodes[nid]
    return seq if orient == '+' else str(Seq(seq).reverse_complement())


def _contains_motif(seq, motif):
    s = Seq(seq.upper())
    for frame in range(3):
        sub = s[frame:]
        sub = sub[:len(sub) - len(sub) % 3]
        if motif in str(sub.translate(to_stop=False)):
            return True
    return False


# ── Search for AA motif across all windows ────────────────────────────────────
def find_in_graph(motif):
    """
    Return a deduplicated list of node-path tuples where motif is found.
    Checks individual nodes (any length), then junctions between adjacent
    nodes using MAX_WINDOW bp from each side.  Handles motifs that span
    node boundaries in large (>MAX_WINDOW) nodes — a case the original DFS
    missed because it stopped extending once len(seq) >= MAX_WINDOW.
    """
    seen = set()
    hits = []

    # Single-node check
    for nid in nodes:
        for orient in ('+', '-'):
            if _contains_motif(get_seq(nid, orient), motif):
                key = (nid,)
                if key not in seen:
                    seen.add(key)
                    hits.append([nid])

    # Two-node junction check: last MAX_WINDOW of n1 + first MAX_WINDOW of n2
    for (n1, o1), neighbors in adj.items():
        for (n2, o2) in neighbors:
            junction = get_seq(n1, o1)[-MAX_WINDOW:] + get_seq(n2, o2)[:MAX_WINDOW]
            if _contains_motif(junction, motif):
                key = (n1, n2)
                if key not in seen:
                    seen.add(key)
                    hits.append([n1, n2])

    return hits


# ── Report ────────────────────────────────────────────────────────────────────
lines = [
    f"C4 diagnostic check — {gfa_path}",
    f"Graph: {len(nodes)} nodes,  search window: {MAX_WINDOW} bp",
    "",
]

missing_primary = []
for motif, label in {**PRIMARY, **SECONDARY}.items():
    is_primary = motif in PRIMARY
    tier = "tier-1" if is_primary else "tier-2"
    hits = find_in_graph(motif)
    if hits:
        for node_path in hits:
            lines.append(f"  ok    {motif:<8} ({label}, {tier})  nodes={node_path}")
    else:
        tag = "FAIL" if is_primary else "warn"
        lines.append(f"  {tag}  {motif:<8} ({label}, {tier})  not found in graph")
        if is_primary:
            missing_primary.append(motif)

lines.append("")
if missing_primary:
    lines.append(f"FAIL — primary motif(s) missing: {missing_primary}")
    lines.append("Graph simplification destroyed a key C4 isotypic diagnostic site.")
else:
    lines.append("PASS — all primary C4 diagnostic motifs present.")

report = "\n".join(lines)
print(report)
with open(out_path, "w") as fh:
    fh.write(report + "\n")

if missing_primary:
    sys.exit(1)
