#!/usr/bin/env python3
"""
C4 allele classifier using amino-acid translation + motif counting (CNV-aware).

Key improvement over original:
  The original 12-mer DNA motifs encode 4 consecutive codons.  Any synonymous
  codon variant in any one of those 4 positions silently breaks the match.
  For DDVL there are 96 valid DNA encodings; for HLLR there are 432.
  The script only covered 2 of each.

  Fix (inspired by C4Investigator's per-position SNP approach):
    Translate the sequence in all 6 reading frames and search for the
    amino-acid signature directly.  Codon usage is then irrelevant.
    Original NT motifs are kept as a secondary fallback.

  HERV fix:
    The 23-mer probe fails on any single SNP.  Multiple shorter sub-probes
    are now tried with fuzzy matching (≤2 mismatches), so a single SNP or
    small indel in the LTR no longer silently drops the call.

  Per-copy L/S classification:
    Rather than counting HERV insertions globally and isotypic hits globally,
    each isotypic hit (C4A or C4B) is paired with a HERV cluster by proximity
    and strand orientation — directly producing C4AL, C4AS, C4BL, C4BS counts.

Usage:
    python classify_c4.py *.fasta
    python classify_c4.py --debug sample.fasta   # verbose per-sequence output
"""

import os
import sys
from Bio import SeqIO
from Bio.Seq import Seq
import argparse
from collections import Counter

# ── Amino-acid diagnostic signatures ──────────────────────────────────────
# Primary (positions 1120-1125, Lögdberg et al. / C4Investigator paper):
#   6-mers are highly specific — false-positive rate ~1 in 64 M vs ~1 in 160 K
#   for the 4-mers below.
C4A_AA_PRIMARY = "PCPVLD"   # C4A isotypic hexapeptide
C4B_AA_PRIMARY = "LSPVIH"   # C4B isotypic hexapeptide

# Fallback (exon 26 tetrapeptide, Yu et al. / Dodds et al.):
#   Useful if the primary site carries an unusual allele.
C4A_AA_FALLBACK = "DDVL"
C4B_AA_FALLBACK = "HLLR"

# ── Nucleotide fallback motifs (diagnostic only) ───────────────────────────
C4A_NT_MOTIFS = ["GACGATGTGCTG", "GACGACGTGCTG"]
C4B_NT_MOTIFS = ["CATCTGCTGCGG", "CACCTTCTGCGG"]

# ── HERV-K(C4) LTR probes — fallback for CLI use without a PAF file ───────
# Primary detection uses minimap2 PAF alignment against the full ~6 kb HERV
# body (GRCh38 chr6:31,985,101-31,991,058). These LTR k-mer probes are kept
# as a fallback when running classify_c4.py directly without --paf files.
HERV_PROBES = [
    "TGTGGAATGTGTGTCAGTTTAGG",   # original 23-mer (most specific)
    "TGTGGAATGTGTGTCAG",          # 17-mer
    "TGTGTCAGTTTAGG",              # 14-mer
    "AATGTGTGTCAGT",               # 13-mer (3′ anchor)
]

# ── PAF-based HERV detection thresholds ───────────────────────────────────
HERV_PAF_MIN_ALN_LEN  = 3_000   # minimum aligned length in contig (bp)
HERV_PAF_MIN_IDENTITY = 0.75    # minimum fractional identity (matches/block)

# Distance window (bp) from an isotypic hit to its paired HERV centroid.
# HERV sits in intron 9 (~20% into the gene); the isotypic site is in exon 26
# (~58% into the gene).  For a fwd-strand gene the HERV is upstream of the
# isotypic hit (negative delta); for rc it is downstream (positive delta).
HERV_MIN_DIST =  3_000
HERV_MAX_DIST = 30_000


# ── Core helpers ───────────────────────────────────────────────────────────

def all_six_frames(seq_str: str) -> list[str]:
    """Return translated protein strings for all 6 reading frames."""
    seq = Seq(seq_str.upper())
    rc  = seq.reverse_complement()
    frames = []
    for s in (seq, rc):
        for i in range(3):
            subseq = s[i:]
            subseq = subseq[:len(subseq) - len(subseq) % 3]
            frames.append(str(subseq.translate(to_stop=False)))
    return frames


def find_aa_hits(seq_str: str, aa_motif: str) -> list[tuple[str, int, int]]:
    """
    Return (strand, frame, approx_nt_pos) for every hit of aa_motif.
    approx_nt_pos is the estimated nucleotide position in the original sequence.
    """
    seq = Seq(seq_str.upper())
    rc  = seq.reverse_complement()
    hits = []
    for strand_name, s in [("fwd", seq), ("rc", rc)]:
        for frame in range(3):
            subseq = s[frame:]
            subseq = subseq[:len(subseq) - len(subseq) % 3]
            protein = str(subseq.translate(to_stop=False))
            pos = 0
            while True:
                idx = protein.find(aa_motif, pos)
                if idx < 0:
                    break
                nt_pos = frame + idx * 3
                if strand_name == "rc":
                    nt_pos = len(seq_str) - nt_pos - len(aa_motif) * 3
                hits.append((strand_name, frame, nt_pos))
                pos = idx + 1
    return hits


def count_aa_hits(seq_str: str, aa_motif: str) -> int:
    """Count occurrences of *aa_motif* across all 6 reading frames."""
    return len(find_aa_hits(seq_str, aa_motif))


def dominant_strand(hits: list[tuple[str, int, int]]) -> str:
    """Return 'fwd', 'rc', 'mixed', or 'none' for a set of AA hits."""
    if not hits:
        return "none"
    strands = {h[0] for h in hits}
    return strands.pop() if len(strands) == 1 else "mixed"


def count_nt_hits(seq_str: str, motifs: list[str]) -> int:
    """Count non-overlapping occurrences of any motif on either strand."""
    seq = seq_str.upper()
    rc  = str(Seq(seq).reverse_complement())
    return sum(seq.count(m.upper()) + rc.count(m.upper()) for m in motifs)


def _hamming_hit(text: str, pattern: str, max_mm: int) -> int:
    """Return position of first match within *max_mm* mismatches, or -1."""
    m = len(pattern)
    for i in range(len(text) - m + 1):
        if sum(a != b for a, b in zip(text[i:i + m], pattern)) <= max_mm:
            return i
    return -1


def herv_cluster_positions(seq_str: str, max_mismatches: int = 2,
                            cluster_dist: int = 10_000) -> list[int]:
    """
    Return the fwd-coordinate centroid of each HERV-K(C4) insertion cluster.

    Each Long-form C4 gene has one ~6 kb HERV insertion in intron 9.  Both
    LTRs produce nearby probe hits; these are merged into one centroid per
    cluster.  Separate insertions (different gene copies) are >20 kb apart.
    """
    seq = seq_str.upper()
    rc  = str(Seq(seq).reverse_complement())
    n   = len(seq_str)

    pos_mm: list[tuple[int, int]] = []   # (position, mismatch_count)
    for probe in HERV_PROBES:
        p = probe.upper()
        m = len(p)
        for i in range(n - m + 1):
            mm = sum(a != b for a, b in zip(seq[i:i + m], p))
            if mm <= max_mismatches:
                pos_mm.append((i, mm))
            mm_rc = sum(a != b for a, b in zip(rc[i:i + m], p))
            if mm_rc <= max_mismatches:
                pos_mm.append((n - i - m, mm_rc))

    if not pos_mm:
        return []

    pos_mm.sort()
    groups: list[list[tuple[int, int]]] = [[pos_mm[0]]]
    for pos, mm in pos_mm[1:]:
        if pos - groups[-1][-1][0] > cluster_dist:
            groups.append([(pos, mm)])
        else:
            groups[-1].append((pos, mm))

    # A single probe hit in a cluster can be coincidental sequence similarity.
    # Reject a sole single-hit cluster only when the hit is weak (≥2 mm).
    # A lone hit with ≤1 mm is high-confidence (one LTR may be truncated or
    # absent in an incomplete assembly); keep it and let the distance pairing
    # with the isotypic site provide the second layer of validation.
    if len(groups) == 1 and len(groups[0]) < 2:
        best_mm = min(mm for _, mm in groups[0])
        if best_mm >= 2:
            return []

    return [sum(p for p, _ in g) // len(g) for g in groups]


def count_herv_insertions(seq_str: str, max_mismatches: int = 2,
                           cluster_dist: int = 10_000) -> int:
    return len(herv_cluster_positions(seq_str, max_mismatches, cluster_dist))


# ── PAF-based HERV detection ───────────────────────────────────────────────

def parse_paf(paf_path: str) -> dict[str, list[tuple[int, int, int, int]]]:
    """
    Parse a minimap2 PAF file into per-sequence alignment hits.

    Returns {seq_name: [(q_start, q_end, n_matches, block_len), ...]}
    where coordinates are query (contig) positions.  Each tuple represents
    one alignment block of the HERV reference against that contig sequence.
    """
    hits: dict[str, list[tuple[int, int, int, int]]] = {}
    with open(paf_path) as fh:
        for line in fh:
            if not line.strip():
                continue
            f = line.split('\t')
            name = f[0]
            hits.setdefault(name, []).append(
                (int(f[2]), int(f[3]), int(f[9]), int(f[10]))
            )
    return hits


def herv_cluster_positions_from_paf(
    hits: list[tuple[int, int, int, int]],
) -> list[int]:
    """
    Convert per-contig PAF alignment hits into HERV insertion centroid positions.

    Filters hits by HERV_PAF_MIN_ALN_LEN and HERV_PAF_MIN_IDENTITY, merges
    overlapping passing hits (split alignments from the same insertion), then
    returns one centroid per distinct non-overlapping region.
    """
    passing = [
        (s, e) for s, e, nm, bl in hits
        if (e - s) >= HERV_PAF_MIN_ALN_LEN and (nm / bl if bl else 0) >= HERV_PAF_MIN_IDENTITY
    ]
    if not passing:
        return []

    passing.sort()
    merged = [list(passing[0])]
    for s, e in passing[1:]:
        if s <= merged[-1][1]:
            merged[-1][1] = max(merged[-1][1], e)
        else:
            merged.append([s, e])

    return [(s + e) // 2 for s, e in merged]


# ── Per-copy L/S classification ────────────────────────────────────────────

def classify_gene_copies(
    a_hits: list[tuple[str, int, int]],
    b_hits: list[tuple[str, int, int]],
    herv_centroids: list[int],
) -> list[tuple[str, str, int, int, str, int | None]]:
    """
    Pair each isotypic hit with a HERV cluster to assign Long or Short form.

    For a fwd-strand gene the HERV lies upstream of the isotypic site
    (herv_pos - iso_pos is negative); for an rc-strand gene it lies downstream
    (positive delta).  Each HERV cluster is assigned to at most one isotypic
    hit, greedily by shortest distance.

    Returns list of (isotype, strand, frame, nt_pos, form, paired_herv_pos):
      isotype: 'C4A' | 'C4B'
      form: 'L' | 'S'
      paired_herv_pos: centroid of the paired HERV cluster, or None if Short
    """
    all_hits = [("C4A", s, f, p) for s, f, p in a_hits] + \
               [("C4B", s, f, p) for s, f, p in b_hits]

    candidates: list[tuple[int, int, int]] = []   # (dist, iso_idx, herv_idx)
    for i, (_, strand, _, iso_pos) in enumerate(all_hits):
        for j, herv_pos in enumerate(herv_centroids):
            delta = herv_pos - iso_pos
            if strand == "fwd" and -HERV_MAX_DIST <= delta <= -HERV_MIN_DIST:
                candidates.append((abs(delta), i, j))
            elif strand == "rc" and HERV_MIN_DIST <= delta <= HERV_MAX_DIST:
                candidates.append((abs(delta), i, j))

    candidates.sort()
    used_iso:  set[int] = set()
    used_herv: set[int] = set()
    paired: dict[int, int] = {}   # iso_idx → herv_idx

    for _, iso_idx, herv_idx in candidates:
        if iso_idx not in used_iso and herv_idx not in used_herv:
            used_iso.add(iso_idx)
            used_herv.add(herv_idx)
            paired[iso_idx] = herv_idx

    result = []
    for i, (isotype, strand, frame, pos) in enumerate(all_hits):
        if i in paired:
            result.append((isotype, strand, frame, pos, "L", herv_centroids[paired[i]]))
        else:
            result.append((isotype, strand, frame, pos, "S", None))

    orphaned_hervs = [herv_centroids[j] for j in range(len(herv_centroids))
                      if j not in used_herv]
    return result, orphaned_hervs


# ── Per-record classification ──────────────────────────────────────────────

def classify_c4(record, debug: bool = False, herv_max_mm: int = 2,
                paf_hits: list | None = None) -> dict:
    seq = str(record.seq)

    # ── Tier 1: 6-mer AA (positions 1120-1125, C4Investigator paper) ──────────
    n_A_primary = count_aa_hits(seq, C4A_AA_PRIMARY)
    n_B_primary = count_aa_hits(seq, C4B_AA_PRIMARY)

    # ── Tier 2: 4-mer AA fallback (exon 26 tetrapeptide) ────────────────────
    n_A_fallback = count_aa_hits(seq, C4A_AA_FALLBACK)
    n_B_fallback = count_aa_hits(seq, C4B_AA_FALLBACK)

    n_A_nt = count_nt_hits(seq, C4A_NT_MOTIFS)
    n_B_nt = count_nt_hits(seq, C4B_NT_MOTIFS)

    # Active hits for each isotype (tier-1 preferred, tier-2 as fallback)
    active_A_hits = find_aa_hits(seq, C4A_AA_PRIMARY if n_A_primary > 0 else C4A_AA_FALLBACK)
    active_B_hits = find_aa_hits(seq, C4B_AA_PRIMARY if n_B_primary > 0 else C4B_AA_FALLBACK)

    # ── Strand-consistency check ─────────────────────────────────────────────
    strand_A = dominant_strand(active_A_hits)
    strand_B = dominant_strand(active_B_hits)
    strand_conflict = (
        strand_A not in ("none", "mixed")
        and strand_B not in ("none", "mixed")
        and strand_A != strand_B
    )

    # Zero out the tier-2-only isotype whenever it falls on the opposite strand
    # from the tier-1-confirmed isotype — regardless of geometric plausibility.
    # Tier-2 4-mers (DDVL/HLLR) are short enough to match sequences embedded
    # within the opposite isotype's gene on the complementary strand; this is
    # the dominant false-positive pattern observed in ~50 kb contigs.
    strand_zeroed  = False
    zeroed_isotype = None
    if strand_conflict:
        if n_A_primary == 0 and n_B_primary > 0:
            active_A_hits  = []
            strand_zeroed  = True
            zeroed_isotype = "C4A"
        elif n_B_primary == 0 and n_A_primary > 0:
            active_B_hits  = []
            strand_zeroed  = True
            zeroed_isotype = "C4B"
        # Both tier-1: keep both, warn only

    # ── HERV clusters and per-copy L/S assignment ────────────────────────────
    if paf_hits is not None:
        herv_centroids = herv_cluster_positions_from_paf(paf_hits)
    else:
        herv_centroids = herv_cluster_positions(seq, max_mismatches=herv_max_mm)
    labeled, orphaned_hervs = classify_gene_copies(active_A_hits, active_B_hits, herv_centroids)
    n_orphan_herv = len(orphaned_hervs)

    n_AL = sum(1 for t in labeled if t[0] == "C4A" and t[4] == "L")
    n_AS = sum(1 for t in labeled if t[0] == "C4A" and t[4] == "S")
    n_BL = sum(1 for t in labeled if t[0] == "C4B" and t[4] == "L")
    n_BS = sum(1 for t in labeled if t[0] == "C4B" and t[4] == "S")
    n_A    = n_AL + n_AS
    n_B    = n_BL + n_BS
    total  = n_A + n_B
    n_long  = n_AL + n_BL
    n_short = n_AS + n_BS

    if debug:
        print(f"\n[DEBUG] {record.id}  ({len(seq):,} bp)")
        print(f"  Tier-1 AA (6-mer) — C4A (PCPVLD): {n_A_primary}  |  C4B (LSPVIH): {n_B_primary}")
        print(f"  Tier-2 AA (4-mer) — C4A  (DDVL):  {n_A_fallback}  |  C4B  (HLLR):  {n_B_fallback}")
        print(f"  NT motifs          — C4A: {n_A_nt}  |  C4B: {n_B_nt}")
        if n_A_primary != n_A_fallback:
            print(f"  ⚠  C4A tier-1/tier-2 disagree ({n_A_primary} vs {n_A_fallback})"
                  f" — possible unusual allele at one site")
        if n_B_primary != n_B_fallback:
            print(f"  ⚠  C4B tier-1/tier-2 disagree ({n_B_primary} vs {n_B_fallback})"
                  f" — possible unusual allele at one site")
        if strand_conflict:
            print(f"  ⚠  STRAND CONFLICT: C4A hits on {strand_A}, C4B hits on {strand_B}.")
            if strand_zeroed:
                print("     Tier-2-only isotype on opposite strand from tier-1 hit"
                      " — likely false positive within the opposite gene's sequence.")
                print(f"     → {zeroed_isotype} set to 0 (strand!)")
            else:
                print("     Both isotypes have tier-1 support — counts kept, manual review advised.")
        if labeled:
            print(f"  Per-copy classification (HERV window: {HERV_MIN_DIST:,}–{HERV_MAX_DIST:,} bp):")
            for isotype, strand, frame, nt_pos, form, herv_pos in labeled:
                if herv_pos is not None:
                    delta     = herv_pos - nt_pos
                    herv_info = f"paired HERV @ {herv_pos:,}  (delta={delta:+,})"
                else:
                    herv_info = "no HERV in window"
                print(f"    {isotype} strand={strand} ~nt_pos={nt_pos:,}  {herv_info}  →  {isotype}{form}")
        else:
            print("  ⚠  No isotypic AA found in any reading frame.")
            print("       • Sequence may not span the C4 isotypic region, OR")
            print("       • This is a genuine C4-null haplotype")
        if orphaned_hervs:
            print(f"  ⚠  {n_orphan_herv} orphaned HERV cluster(s) at {orphaned_hervs}:")
            print("     — Long-form gene(s) present but isotyping failed (no PCPVLD/DDVL hit in window)")
            print("     → counted as '?L' (isotype unknown, herv?)")
        print(f"  Result: C4AL={n_AL}  C4AS={n_AS}  C4BL={n_BL}  C4BS={n_BS}"
              + (f"  ?L={n_orphan_herv}" if n_orphan_herv else ""))

        # ── HERV detection detail ────────────────────────────────────────────
        if paf_hits is not None:
            passing = [
                (s, e, nm, bl) for s, e, nm, bl in paf_hits
                if (e - s) >= HERV_PAF_MIN_ALN_LEN
                and (nm / bl if bl else 0) >= HERV_PAF_MIN_IDENTITY
            ]
            if passing:
                print(f"  HERV detection (PAF): {len(herv_centroids)} cluster(s)"
                      f" at {herv_centroids}:")
                for s, e, nm, bl in sorted(passing):
                    ident = nm / bl if bl else 0
                    print(f"    contig_pos={s:,}-{e:,}  aln_len={e-s:,}"
                          f"  identity={ident:.3f}")
            else:
                print(f"  HERV detection (PAF): no alignments passed thresholds"
                      f" (min_aln_len={HERV_PAF_MIN_ALN_LEN:,},"
                      f" min_identity={HERV_PAF_MIN_IDENTITY})")
                for s, e, nm, bl in sorted(paf_hits):
                    ident = nm / bl if bl else 0
                    print(f"    rejected: pos={s:,}-{e:,}  aln_len={e-s:,}"
                          f"  identity={ident:.3f}")
        else:
            seq_up = seq.upper()
            rc_str = str(Seq(seq_up).reverse_complement())
            contributing: list[tuple[int, str, int]] = []
            for probe in HERV_PROBES:
                p = probe.upper()
                m = len(p)
                for i in range(len(seq_up) - m + 1):
                    mm = sum(a != b for a, b in zip(seq_up[i:i + m], p))
                    if mm <= herv_max_mm:
                        contributing.append((i, f"fwd/{m}bp", mm))
                    mm_rc = sum(a != b for a, b in zip(rc_str[i:i + m], p))
                    if mm_rc <= herv_max_mm:
                        contributing.append((len(seq_up) - i - m, f"rc/{m}bp", mm_rc))
            contributing.sort()
            if contributing:
                print(f"  HERV probe hits (max_mm={herv_max_mm}),"
                      f" {len(herv_centroids)} cluster(s) at {herv_centroids}:")
                for pos, label, mm in contributing:
                    print(f"    fwd_pos={pos:,}  probe={label}  mismatches={mm}")
            else:
                print(f"  No HERV hits within {herv_max_mm} mismatches.")
                for probe in HERV_PROBES:
                    p = probe.upper()
                    for strand_label, s in [("fwd", seq_up), ("rc", rc_str)]:
                        pos = _hamming_hit(s, p, max_mm=3)
                        if pos >= 0:
                            actual   = s[pos:pos + len(p)]
                            mm_count = sum(a != b for a, b in zip(actual, p))
                            print(f"    nearest miss ({strand_label}/{len(p)}bp)"
                                  f" @ {pos:,}: {actual}  [{mm_count} mm]")

    return {
        "name":          record.id,
        "len_bp":        len(seq),
        "C4AL":          n_AL,
        "C4AS":          n_AS,
        "C4BL":          n_BL,
        "C4BS":          n_BS,
        "C4A":           n_A,
        "C4B":           n_B,
        "total":         total,
        "Long":          n_long,
        "Short":         n_short,
        "strand_warn":   strand_conflict,
        "strand_zeroed": strand_zeroed,
        "orphan_herv":   n_orphan_herv,
    }


# ── Structure label helper ─────────────────────────────────────────────────

def structure_label(r: dict) -> str:
    """Convert per-copy counts to a hyphen-joined label, e.g. 'AL-BL', 'AL-BS', '?L-BS'."""
    parts = []
    for form, count in [("AL", r["C4AL"]), ("AS", r["C4AS"]),
                        ("BL", r["C4BL"]), ("BS", r["C4BS"])]:
        parts.extend([form] * count)
    parts.extend(["?L"] * r.get("orphan_herv", 0))
    return "-".join(parts) if parts else "null"


# ── Main ──────────────────────────────────────────────────────────────────

def run(fasta_files, out, paf_files=None, debug: bool = False, herv_max_mm: int = 2):
    """Classify C4 alleles from *fasta_files* and write the report to *out*.

    *paf_files* is an optional list of minimap2 PAF paths, one per FASTA, in
    the same order.  When provided, HERV insertion detection uses full-body
    alignment results instead of the LTR k-mer probes.
    """
    if paf_files is None:
        paf_files = [None] * len(fasta_files)

    print(f"{'Haplotype':<45} {'len_bp':>8}  C4AL  C4AS  C4BL  C4BS  Tot  warn", file=out)
    print("-" * 85, file=out)

    totals = Counter()
    structures: Counter = Counter()
    for fasta_file, paf_file in zip(fasta_files, paf_files):
        name = os.path.splitext(os.path.basename(fasta_file))[0]
        paf_data = parse_paf(paf_file) if paf_file else {}
        file_counts: Counter = Counter()
        file_len = 0
        any_zeroed = False
        any_strand_warn = False

        for record in SeqIO.parse(fasta_file, "fasta"):
            seq_paf_hits = paf_data.get(record.id, []) if paf_file else None
            r = classify_c4(record, debug=debug, herv_max_mm=herv_max_mm,
                            paf_hits=seq_paf_hits)
            file_len += r["len_bp"]
            for k in ("C4AL", "C4AS", "C4BL", "C4BS"):
                file_counts[k] += r[k]
            any_zeroed      |= r["strand_zeroed"]
            any_strand_warn |= r["strand_warn"]
            file_counts["orphan_herv"] += r["orphan_herv"]

        warns = []
        if any_zeroed:
            warns.append("strand!")
        elif any_strand_warn:
            warns.append("strand~")
        if file_counts["orphan_herv"]:
            warns.append("herv?")
        warn = " ".join(warns)
        file_total = sum(file_counts[k] for k in ("C4AL", "C4AS", "C4BL", "C4BS"))
        print(
            f"{name:<45} {file_len:>8,}  "
            f"{file_counts['C4AL']:>4}  {file_counts['C4AS']:>4}  "
            f"{file_counts['C4BL']:>4}  {file_counts['C4BS']:>4}  "
            f"{file_total:>3}  {warn}",
            file=out,
        )
        for k in ("C4AL", "C4AS", "C4BL", "C4BS"):
            totals[k] += file_counts[k]
        structures[structure_label(file_counts)] += 1

    print("-" * 85, file=out)
    total_all = totals["C4AL"] + totals["C4AS"] + totals["C4BL"] + totals["C4BS"]
    print(
        f"{'TOTALS':<45} {'':>8}  "
        f"{totals['C4AL']:>4}  {totals['C4AS']:>4}  {totals['C4BL']:>4}  {totals['C4BS']:>4}  "
        f"{total_all:>3}",
        file=out,
    )

    n_haps = sum(structures.values())
    print(f"\n{'Structure':<20} {'N':>4}  {'%':>6}", file=out)
    print("-" * 34, file=out)
    for label, count in sorted(structures.items(), key=lambda x: -x[1]):
        print(f"{label:<20} {count:>4}  {100 * count / n_haps:>5.1f}%", file=out)
    print("-" * 34, file=out)
    print(f"{'Total':<20} {n_haps:>4}", file=out)


def main():
    parser = argparse.ArgumentParser(
        description="Classify C4 alleles from assembled FASTA sequences."
    )
    parser.add_argument("fasta_files", nargs="+", metavar="FASTA")
    parser.add_argument(
        "--debug", action="store_true",
        help="Print per-sequence diagnostic information"
    )
    parser.add_argument(
        "--herv-mm", type=int, default=2, metavar="N",
        help="Maximum mismatches for LTR k-mer probe fallback (default: 2)"
    )
    parser.add_argument(
        "--paf", nargs="+", metavar="PAF",
        help="minimap2 PAF files, one per FASTA in matching order. "
             "When provided, uses full-body HERV alignment instead of LTR probes."
    )
    args = parser.parse_args()
    run(args.fasta_files, sys.stdout, paf_files=args.paf,
        debug=args.debug, herv_max_mm=args.herv_mm)


try:
    sys.stdout = open(snakemake.log.stdout, "w")   # type: ignore[name-defined]
    sys.stderr = open(snakemake.log.stderr, "w")   # type: ignore[name-defined]
    fasta_files = (                                 # type: ignore[name-defined]
        list(snakemake.input.truth) +              # type: ignore[name-defined]
        list(snakemake.input.candidate)            # type: ignore[name-defined]
    )
    paf_files = (                                   # type: ignore[name-defined]
        list(snakemake.input.truth_paf) +          # type: ignore[name-defined]
        list(snakemake.input.candidate_paf)        # type: ignore[name-defined]
    )
    with open(snakemake.output[0], "w") as _out:   # type: ignore[name-defined]
        run(fasta_files, _out, paf_files=paf_files)
except NameError:
    main()
