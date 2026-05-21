"""
Graft the C4B isotypic bubble (LSPVIH) back into alfapang.simplify.gfa.

Called between vg-simplify and the grep/unchop steps so the restored bubble
goes through odgi unchop along with everything else.

Algorithm:
  1. Find LSPVIH in smooth.gfa paths → extract C4B sequence around isotypic site
  2. Find PCPVLD in smooth.gfa paths → extract C4A sequence (same window)
  3. Compute the shared flanking sequence (LCP + LCS of the two windows)
  4. In simplify.gfa, find a PCPVLD-containing path and locate where:
       - anchor_left ends  (= end of LCP)
       - anchor_right starts (= start of LCS)
     Both must fall on node boundaries (verified against HG03453 data).
  5. Add a new S node holding the C4B-specific sequence.
  6. Add two L edges: left_anchor → C4B_node → right_anchor.

Idempotent: if LSPVIH is already present in simplify.gfa the file is copied
unchanged.
"""

import sys
from collections import defaultdict
from Bio.Seq import Seq

try:
    smooth_path   = snakemake.input.smooth    # type: ignore[name-defined]
    simplify_path = snakemake.input.simplify  # type: ignore[name-defined]
    out_path      = snakemake.output[0]       # type: ignore[name-defined]
    sys.stdout    = open(snakemake.log[0], "w")  # type: ignore[name-defined]
    sys.stderr    = open(snakemake.log[1], "w")  # type: ignore[name-defined]
except NameError:
    import argparse
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("smooth",   help="alfapang.smooth.gfa")
    p.add_argument("simplify", help="alfapang.simplify.gfa (post-vg-simplify, pre-unchop)")
    p.add_argument("output",   help="output GFA with C4B bubble grafted in")
    a = p.parse_args()
    smooth_path   = a.smooth
    simplify_path = a.simplify
    out_path      = a.output

MOTIF_C4B = "LSPVIH"
MOTIF_C4A = "PCPVLD"
WINDOW    = 400   # nt on each side of the motif for the bubble window


def flip_orient(orient: str) -> str:
    """Return the opposite GFA orientation symbol ('+' ↔ '-')."""
    return '-' if orient == '+' else '+'


def rev_comp(seq: str) -> str:
    """Return the reverse complement of a DNA sequence."""
    return str(Seq(seq).reverse_complement())


def get_seq(nodes: dict, node_id: str, orient: str) -> str:
    """Return the node sequence in the given orientation ('+' = forward, '-' = rc)."""
    s = nodes[node_id]
    return s if orient == '+' else rev_comp(s)


def has_motif(seq: str, motif: str) -> bool:
    """Return True if motif is found by translating the sequence in all three forward frames."""
    s = Seq(seq.upper())
    for f in range(3):
        sub = s[f:]
        sub = sub[:len(sub) - len(sub) % 3]
        if motif in str(sub.translate(to_stop=False)):
            return True
    return False


def motif_nt_pos(seq: str, motif: str) -> int:
    """Return the nucleotide start position of the first frame-translated motif hit, or -1."""
    s = Seq(seq.upper())
    for f in range(3):
        sub = s[f:]
        sub = sub[:len(sub) - len(sub) % 3]
        aa = str(sub.translate(to_stop=False))
        pos = aa.find(motif)
        if pos >= 0:
            return f + pos * 3
    return -1


def load_gfa(path: str) -> tuple[dict, dict, list]:
    """Parse a GFA file into nodes, paths, and raw lines.

    Returns:
        nodes: dict mapping node ID to sequence string.
        paths: dict mapping path name to list of (node_id, orient) tuples.
        raw:   list of raw line strings (without trailing newline).
    """
    nodes, paths, raw = {}, {}, []
    with open(path) as fh:
        for line in fh:
            raw.append(line.rstrip('\n'))
            if line.startswith('S\t'):
                parts = line.split('\t')
                nodes[parts[1]] = parts[2].strip()
            elif line.startswith('P\t'):
                parts = line.split('\t')
                segs = [s.strip() for s in parts[2].split(',')]
                paths[parts[1]] = [(s[:-1], s[-1]) for s in segs]
    return nodes, paths, raw


def path_seq(nodes: dict, path_nodes: list) -> str:
    """Reconstruct the full sequence of a GFA path from its node traversal list."""
    return ''.join(get_seq(nodes, n, o) for n, o in path_nodes)


print(f"Loading {smooth_path}")
smooth_nodes, smooth_paths, _ = load_gfa(smooth_path)
print(f"  {len(smooth_nodes)} nodes, {len(smooth_paths)} paths")

c4b_path_name = c4a_path_name = None
for pname, pnodes in smooth_paths.items():
    seq = path_seq(smooth_nodes, pnodes)
    if c4b_path_name is None and has_motif(seq, MOTIF_C4B):
        c4b_path_name = pname
    if c4a_path_name is None and has_motif(seq, MOTIF_C4A):
        c4a_path_name = pname
    if c4b_path_name and c4a_path_name:
        break

if not c4b_path_name:
    sys.exit(f"ERROR: {MOTIF_C4B} not found in {smooth_path}")
if not c4a_path_name:
    sys.exit(f"ERROR: {MOTIF_C4A} not found in {smooth_path}")

print(f"  C4B path: {c4b_path_name}  C4A path: {c4a_path_name}")

c4b_full_seq = path_seq(smooth_nodes, smooth_paths[c4b_path_name])
c4a_full_seq = path_seq(smooth_nodes, smooth_paths[c4a_path_name])

c4b_motif_pos = motif_nt_pos(c4b_full_seq, MOTIF_C4B)
c4a_motif_pos = motif_nt_pos(c4a_full_seq, MOTIF_C4A)

c4b_window = c4b_full_seq[max(0, c4b_motif_pos - WINDOW) : c4b_motif_pos + 18 + WINDOW]
c4a_window = c4a_full_seq[max(0, c4a_motif_pos - WINDOW) : c4a_motif_pos + 18 + WINDOW]

min_len = min(len(c4b_window), len(c4a_window))
shared_prefix_len = 0
while shared_prefix_len < min_len and c4b_window[shared_prefix_len] == c4a_window[shared_prefix_len]:
    shared_prefix_len += 1
shared_suffix_len = 0
while shared_suffix_len < min_len - shared_prefix_len and c4b_window[-(shared_suffix_len + 1)] == c4a_window[-(shared_suffix_len + 1)]:
    shared_suffix_len += 1

c4b_specific_seq = c4b_window[
    shared_prefix_len : len(c4b_window) - shared_suffix_len if shared_suffix_len else len(c4b_window)
]

print(f"\nBubble: shared_prefix={shared_prefix_len}bp  C4B_middle={len(c4b_specific_seq)}bp  shared_suffix={shared_suffix_len}bp")
if not c4b_specific_seq:
    sys.exit("ERROR: C4B middle is empty — cannot compute bubble boundaries")


print(f"\nLoading {simplify_path}")
simplify_nodes, simplify_paths, simplify_raw = load_gfa(simplify_path)
print(f"  {len(simplify_nodes)} nodes, {len(simplify_paths)} paths")

for seq in simplify_nodes.values():
    for s in (seq, rev_comp(seq)):
        if has_motif(s, MOTIF_C4B):
            print(f"{MOTIF_C4B} already present — writing unchanged")
            with open(out_path, 'w') as fh:
                fh.write('\n'.join(simplify_raw) + '\n')
            sys.exit(0)


c4a_ref_path = None
for pname, pnodes in simplify_paths.items():
    if has_motif(path_seq(simplify_nodes, pnodes), MOTIF_C4A):
        c4a_ref_path = pname
        break

if not c4a_ref_path:
    sys.exit(f"ERROR: {MOTIF_C4A} not found in any path in {simplify_path}")

print(f"  C4A reference path: {c4a_ref_path}")
ref_path_nodes = simplify_paths[c4a_ref_path]
ref_full_seq   = path_seq(simplify_nodes, ref_path_nodes)

pcpvld_pos = motif_nt_pos(ref_full_seq, MOTIF_C4A)
if pcpvld_pos < 0:
    sys.exit(f"ERROR: {MOTIF_C4A} not found by frame-translation in simplify.gfa C4A path")

# In the window, PCPVLD sits (WINDOW - shared_prefix_len) bp past the left bubble boundary
# and (WINDOW - shared_suffix_len) bp before the right bubble boundary (from motif end).
left_bubble_end    = pcpvld_pos - (WINDOW - shared_prefix_len)
right_bubble_start = pcpvld_pos + 18 + (WINDOW - shared_suffix_len)

if left_bubble_end < 0:
    print(f"  Left boundary predates path slice (left_bubble_end={left_bubble_end}); clamping to 0")
    left_bubble_end = 0
if right_bubble_start > len(ref_full_seq):
    print(f"  Right boundary extends past path end (right_bubble_start={right_bubble_start}); clamping to {len(ref_full_seq)}")
    right_bubble_start = len(ref_full_seq)

print(f"  PCPVLD at path pos {pcpvld_pos}, bubble boundaries: [{left_bubble_end}, {right_bubble_start})")


def pos_to_node(nodes: dict, path_nodes: list, pos: int, require_boundary: str, label: str):
    """Return (node_id, orient) where the given path position falls.

    require_boundary='end'   → pos must be exactly at the end of the returned node.
    require_boundary='start' → pos must be exactly at the start of the returned node.
    Falls back to the node containing pos, logging a mid-node warning.
    """
    cum = 0
    for nid, o in path_nodes:
        nlen = len(nodes[nid])
        if require_boundary == 'end' and cum + nlen == pos:
            return nid, o
        if require_boundary == 'start' and cum == pos:
            return nid, o
        cum += nlen
    cum = 0
    for nid, o in path_nodes:
        nlen = len(nodes[nid])
        if cum <= pos < cum + nlen:
            offset = pos - cum
            print(f"  WARNING: {label} lands mid-node {nid}{o} at offset {offset}/{nlen}")
            return nid, o
        cum += nlen
    return None, None


left_anchor_id,  left_anchor_orient  = pos_to_node(simplify_nodes, ref_path_nodes, left_bubble_end,    'end',   'anchor_left end')
right_anchor_id, right_anchor_orient = pos_to_node(simplify_nodes, ref_path_nodes, right_bubble_start, 'start', 'anchor_right start')

if left_anchor_id is None or right_anchor_id is None:
    sys.exit("ERROR: could not locate anchor nodes in simplify.gfa")

print(f"  Left  anchor node: {left_anchor_id}{left_anchor_orient}")
print(f"  Right anchor node: {right_anchor_id}{right_anchor_orient}")


max_node_id = max((int(n) for n in simplify_nodes if n.isdigit()), default=0)
c4b_node_id = str(max_node_id + 1)

print(f"\nAdding C4B node {c4b_node_id} ({len(c4b_specific_seq)} bp)")
print(f"  Edges: {left_anchor_id}{left_anchor_orient} → {c4b_node_id}+ → {right_anchor_id}{right_anchor_orient}")

with open(out_path, 'w') as fh:
    for line in simplify_raw:
        fh.write(line + '\n')
    fh.write(f'S\t{c4b_node_id}\t{c4b_specific_seq}\n')
    fh.write(f'L\t{left_anchor_id}\t{left_anchor_orient}\t{c4b_node_id}\t+\t0M\n')
    fh.write(f'L\t{c4b_node_id}\t+\t{right_anchor_id}\t{right_anchor_orient}\t0M\n')

print(f"Wrote {out_path}")


with open(out_path) as fh:
    out_nodes = {}
    out_adj = defaultdict(list)
    for line in fh:
        if line.startswith('S\t'):
            parts = line.split('\t')
            out_nodes[parts[1]] = parts[2].strip()
        elif line.startswith('L\t'):
            parts = line.split('\t')
            src, src_orient, dst, dst_orient = parts[1], parts[2], parts[3], parts[4].strip()
            out_adj[(src, src_orient)].append((dst, dst_orient))

found = any(
    has_motif(seq, MOTIF_C4B) or has_motif(rev_comp(seq), MOTIF_C4B)
    for seq in out_nodes.values()
)
if not found:
    for nid in out_nodes:
        for orient in ('+', '-'):
            node_seq = get_seq(out_nodes, nid, orient)
            for (n2, o2) in out_adj[(nid, orient)]:
                if has_motif(node_seq + get_seq(out_nodes, n2, o2), MOTIF_C4B):
                    found = True
                    break
            if found:
                break
        if found:
            break

print(f"\nVerification: {MOTIF_C4B} {'FOUND — PASS' if found else 'NOT FOUND — FAIL'}")
if not found:
    sys.exit(1)
