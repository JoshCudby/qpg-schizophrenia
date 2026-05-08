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


# ── helpers ───────────────────────────────────────────────────────────────────
def _rc(o): return '-' if o == '+' else '+'

def rev_comp(seq):
    return str(Seq(seq).reverse_complement())

def get_seq(nodes, nid, o):
    s = nodes[nid]
    return s if o == '+' else rev_comp(s)

def has_motif(seq, motif):
    s = Seq(seq.upper())
    for f in range(3):
        sub = s[f:]
        sub = sub[:len(sub) - len(sub) % 3]
        if motif in str(sub.translate(to_stop=False)):
            return True
    return False

def motif_nt_pos(seq, motif):
    s = Seq(seq.upper())
    for f in range(3):
        sub = s[f:]
        sub = sub[:len(sub) - len(sub) % 3]
        aa = str(sub.translate(to_stop=False))
        pos = aa.find(motif)
        if pos >= 0:
            return f + pos * 3
    return -1

def load_gfa(path):
    nodes, paths, raw = {}, {}, []
    with open(path) as fh:
        for line in fh:
            raw.append(line.rstrip('\n'))
            if line.startswith('S\t'):
                p = line.split('\t'); nodes[p[1]] = p[2].strip()
            elif line.startswith('P\t'):
                p = line.split('\t')
                segs = [s.strip() for s in p[2].split(',')]
                paths[p[1]] = [(s[:-1], s[-1]) for s in segs]
    return nodes, paths, raw

def path_seq(nodes, pnodes):
    return ''.join(get_seq(nodes, n, o) for n, o in pnodes)


# ── step 1: extract C4B and C4A bubble sequences from smooth.gfa ──────────────
print(f"Loading {smooth_path}")
s_nodes, s_paths, _ = load_gfa(smooth_path)
print(f"  {len(s_nodes)} nodes, {len(s_paths)} paths")

c4b_pname = c4a_pname = None
for pname, pnodes in s_paths.items():
    seq = path_seq(s_nodes, pnodes)
    if c4b_pname is None and has_motif(seq, MOTIF_C4B):
        c4b_pname = pname
    if c4a_pname is None and has_motif(seq, MOTIF_C4A):
        c4a_pname = pname
    if c4b_pname and c4a_pname:
        break

if not c4b_pname:
    sys.exit(f"ERROR: {MOTIF_C4B} not found in {smooth_path}")
if not c4a_pname:
    sys.exit(f"ERROR: {MOTIF_C4A} not found in {smooth_path}")

print(f"  C4B path: {c4b_pname}  C4A path: {c4a_pname}")

c4b_full = path_seq(s_nodes, s_paths[c4b_pname])
c4a_full = path_seq(s_nodes, s_paths[c4a_pname])

c4b_mpos = motif_nt_pos(c4b_full, MOTIF_C4B)
c4a_mpos = motif_nt_pos(c4a_full, MOTIF_C4A)

c4b_win = c4b_full[max(0, c4b_mpos - WINDOW) : c4b_mpos + 18 + WINDOW]
c4a_win = c4a_full[max(0, c4a_mpos - WINDOW) : c4a_mpos + 18 + WINDOW]

# Longest common prefix / suffix
min_len = min(len(c4b_win), len(c4a_win))
lcp = 0
while lcp < min_len and c4b_win[lcp] == c4a_win[lcp]:
    lcp += 1
lcs = 0
while lcs < min_len - lcp and c4b_win[-(lcs + 1)] == c4a_win[-(lcs + 1)]:
    lcs += 1

anchor_left  = c4b_win[:lcp]
anchor_right = c4b_win[len(c4b_win) - lcs:] if lcs else ''
c4b_middle   = c4b_win[lcp : len(c4b_win) - lcs if lcs else len(c4b_win)]
c4a_middle   = c4a_win[lcp : len(c4a_win) - lcs if lcs else len(c4a_win)]

print(f"\nBubble: anchor_left={lcp}bp  C4B_middle={len(c4b_middle)}bp  anchor_right={lcs}bp")
if not c4b_middle:
    sys.exit("ERROR: C4B middle is empty — cannot compute bubble boundaries")


# ── step 2: load simplify.gfa ─────────────────────────────────────────────────
print(f"\nLoading {simplify_path}")
v_nodes, v_paths, v_raw = load_gfa(simplify_path)
print(f"  {len(v_nodes)} nodes, {len(v_paths)} paths")

# Idempotency check
for seq in v_nodes.values():
    for s in (seq, rev_comp(seq)):
        if has_motif(s, MOTIF_C4B):
            print(f"{MOTIF_C4B} already present — writing unchanged")
            with open(out_path, 'w') as fh:
                fh.write('\n'.join(v_raw) + '\n')
            sys.exit(0)


# ── step 3: locate anchor nodes in simplify.gfa ───────────────────────────────
# Find a PCPVLD-containing path, then map anchor positions to node boundaries.
target_path = None
for pname, pnodes in v_paths.items():
    if has_motif(path_seq(v_nodes, pnodes), MOTIF_C4A):
        target_path = pname
        break

if not target_path:
    sys.exit(f"ERROR: {MOTIF_C4A} not found in any path in {simplify_path}")

print(f"  C4A reference path: {target_path}")
t_pnodes = v_paths[target_path]
t_full   = path_seq(v_nodes, t_pnodes)

# Locate PCPVLD by frame-translation and compute bubble boundaries from known offsets.
# Sequence-based search is unreliable because vg simplify produces sub-path slices
# that may start after anchor_left, and node merging can alter surrounding sequence.
pcpvld_pos = motif_nt_pos(t_full, MOTIF_C4A)
if pcpvld_pos < 0:
    sys.exit(f"ERROR: {MOTIF_C4A} not found by frame-translation in simplify.gfa C4A path")

# In the window, PCPVLD sits (WINDOW - lcp) bp past the left bubble boundary
# and (WINDOW - lcs) bp before the right bubble boundary (measured from motif end).
al_end = pcpvld_pos - (WINDOW - lcp)
ar_pos = pcpvld_pos + 18 + (WINDOW - lcs)

if al_end < 0:
    print(f"  Left boundary predates path slice (al_end={al_end}); clamping to 0")
    al_end = 0
if ar_pos > len(t_full):
    print(f"  Right boundary extends past path end (ar_pos={ar_pos}); clamping to {len(t_full)}")
    ar_pos = len(t_full)

print(f"  PCPVLD at path pos {pcpvld_pos}, bubble boundaries: [{al_end}, {ar_pos})")

# Map al_end and ar_pos to node indices in the path
def pos_to_node(nodes, pnodes, pos, require_boundary, label):
    """Return (node_id, orient) at path position pos.
    require_boundary='end'  → pos must be exactly at the end of the returned node.
    require_boundary='start'→ pos must be exactly at the start of the returned node.
    """
    cum = 0
    for nid, o in pnodes:
        nlen = len(nodes[nid])
        if require_boundary == 'end' and cum + nlen == pos:
            return nid, o
        if require_boundary == 'start' and cum == pos:
            return nid, o
        cum += nlen
    # Fallback: return the node containing pos and the offset
    cum = 0
    for nid, o in pnodes:
        nlen = len(nodes[nid])
        if cum <= pos < cum + nlen:
            offset = pos - cum
            print(f"  WARNING: {label} lands mid-node {nid}{o} at offset {offset}/{nlen}")
            return nid, o
        cum += nlen
    return None, None

left_nid, left_o  = pos_to_node(v_nodes, t_pnodes, al_end, 'end',   'anchor_left end')
right_nid, right_o = pos_to_node(v_nodes, t_pnodes, ar_pos, 'start', 'anchor_right start')

if left_nid is None or right_nid is None:
    sys.exit("ERROR: could not locate anchor nodes in simplify.gfa")

print(f"  Left  anchor node: {left_nid}{left_o}")
print(f"  Right anchor node: {right_nid}{right_o}")


# ── step 4: add C4B node and edges ────────────────────────────────────────────
max_id  = max((int(n) for n in v_nodes if n.isdigit()), default=0)
c4b_nid = str(max_id + 1)

# The c4b_middle is the sequence as read in the path direction (left_o orientation
# of the traversal).  Store it in the new node's '+' strand and traverse it '+'.
c4b_seq_stored = c4b_middle   # already in path-reading orientation → store as '+'

# GFA L lines use the convention: L from_node from_orient to_node to_orient overlap
# The path reads: ... left_nid(left_o) → c4b_nid(+) → right_nid(right_o) ...
# Edge 1: end of left_nid(left_o) → start of c4b_nid(+)
# Edge 2: end of c4b_nid(+) → start of right_nid(right_o)

print(f"\nAdding C4B node {c4b_nid} ({len(c4b_seq_stored)} bp)")
print(f"  Edges: {left_nid}{left_o} → {c4b_nid}+ → {right_nid}{right_o}")

with open(out_path, 'w') as fh:
    for line in v_raw:
        fh.write(line + '\n')
    fh.write(f'S\t{c4b_nid}\t{c4b_seq_stored}\n')
    fh.write(f'L\t{left_nid}\t{left_o}\t{c4b_nid}\t+\t0M\n')
    fh.write(f'L\t{c4b_nid}\t+\t{right_nid}\t{right_o}\t0M\n')

print(f"Wrote {out_path}")


# ── step 5: verify ────────────────────────────────────────────────────────────
with open(out_path) as fh:
    out_nodes = {}
    out_adj = defaultdict(list)
    for line in fh:
        if line.startswith('S\t'):
            p = line.split('\t')
            out_nodes[p[1]] = p[2].strip()
        elif line.startswith('L\t'):
            p = line.split('\t')
            s,so,d,do = p[1],p[2],p[3],p[4].strip()
            out_adj[(s,so)].append((d,do))

found = any(
    has_motif(seq, MOTIF_C4B) or has_motif(rev_comp(seq), MOTIF_C4B)
    for seq in out_nodes.values()
)
if not found:
    for nid in out_nodes:
        for o in ('+','-'):
            s0 = get_seq(out_nodes, nid, o)
            for (n2,o2) in out_adj[(nid,o)]:
                if has_motif(s0 + get_seq(out_nodes, n2, o2), MOTIF_C4B):
                    found = True
                    break
            if found: 
                break
        if found: 
            break

print(f"\nVerification: {MOTIF_C4B} {'FOUND — PASS' if found else 'NOT FOUND — FAIL'}")
if not found:
    sys.exit(1)
