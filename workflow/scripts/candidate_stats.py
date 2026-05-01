#!/usr/bin/env python3
"""
Process two SAM files (candidate→truth and truth→candidate) and print
combined assembly evaluation statistics.

Usage:
    candidate_stats.py --truth truth.fa --candidate candidate.fa
                       --qt qt.sam --tq tq.sam

Output columns:
    rname  len-t  len-q  covered  %used  ncontig  nbreaks  nindel  ndiff  %identity
"""

import re
import sys

sys.stdout = open(snakemake.log[0], "w")
sys.stderr = open(snakemake.log[1], "w")
print('Starting candidate_stats.py')

INDEL_MAX = 10
DIFF_MAX  = 100
DIFF_PERC = 30


# ---------------------------------------------------------------------------
# FASTA loading
# ---------------------------------------------------------------------------

def load_fasta(path):
    seqs = {}
    name = ""
    chunks = []
    with open(path) as fh:
        for line in fh:
            line = line.rstrip()
            if line.startswith(">"):
                if name:
                    seqs[name] = "".join(chunks)
                name = line[1:].split()[0]
                chunks = []
            else:
                chunks.append(line)
    if name:
        seqs[name] = "".join(chunks)
    return seqs


# ---------------------------------------------------------------------------
# CIGAR parsing
# ---------------------------------------------------------------------------

def parse_cigar(cigar):
    """Return list of (length, op) tuples."""
    return [(int(n), op) for n, op in re.findall(r"(\d+)([MIDNSHP=X])", cigar)]


# ---------------------------------------------------------------------------
# SAM processing
# ---------------------------------------------------------------------------

def process_sam(sam_path, rseq):
    """
    Process a sorted SAM file against a reference sequence dict.

    Returns a dict keyed by rname, each value a dict of per-sequence stats:
        len, covered, ncontigs, nbreaks, nindels, ndiffs, id_yes, id_no
    """
    SQ_len   = {}
    cov      = {}
    match    = {}
    ins      = {}
    nindels  = {}
    ncontigs = {}
    nbreaks  = {}

    last_contig = ""

    with open(sam_path) as fh:
        for raw in fh:
            line = raw.rstrip()
            F = line.split("\t")

            # Header: @SQ lines define reference sequences
            if line.startswith("@SQ"):
                rname = re.search(r"SN:(\S+)", line).group(1)
                ln    = int(re.search(r"LN:(\d+)", line).group(1))
                SQ_len[rname]   = ln
                cov[rname]      = bytearray(b"0" * ln)
                match[rname]    = bytearray(b"." * ln)
                ins[rname]      = bytearray(ln)        # all zeros = no insertion
                nindels[rname]  = 0
                ncontigs[rname] = 0
                nbreaks[rname]  = 0
                continue

            if line.startswith("@"):
                continue

            # Skip secondary alignments
            if int(F[1]) & 0x100:
                continue

            rname = F[2]
            if rname not in SQ_len:
                continue

            qname = F[0]
            rpos  = int(F[3]) - 1
            cigar = F[5]
            seq   = F[9]

            if last_contig == "" or last_contig != qname:
                ncontigs[rname] += 1
            else:
                nbreaks[rname] += 1
            last_contig = qname

            # Process CIGAR operations
            qpos    = 0
            qstart  = -1
            left_H  = 0
            right_S = 0

            for length, op in parse_cigar(cigar):
                if op == "M":
                    if qstart == -1:
                        qstart = qpos

                    # Mark coverage
                    for i in range(length):
                        cov[rname][rpos + i] = ord("1")

                    # Mark match / mismatch
                    ref_chunk = rseq.get(rname, "")[rpos:rpos + length]
                    qry_chunk = seq[qpos:qpos + length]
                    for i, (rb, qb) in enumerate(zip(ref_chunk, qry_chunk)):
                        match[rname][rpos + i] = ord("y") if rb == qb else ord("n")

                    rpos += length
                    qpos += length

                elif op == "D":
                    if length >= INDEL_MAX:
                        nindels[rname] += 1
                        match[rname][rpos:rpos + length] = bytearray(b"d" * length)
                    else:
                        match[rname][rpos:rpos + length] = bytearray(b"n" * length)
                    rpos += length

                elif op == "I":
                    if length >= INDEL_MAX:
                        nindels[rname] += 1
                    ins_val = min(length, 255 - 48) + 48   # mirrors Perl chr("0"+...) logic
                    ins[rname][rpos] = ins_val
                    qpos += length

                elif op == "S":
                    if qstart == -1:
                        pass    # left soft-clip
                    else:
                        right_S = length
                    qpos += length

                elif op == "H":
                    if qstart == -1:
                        left_H = length

                else:
                    print(f"Unexpected CIGAR op {op}", file=sys.stderr)

    # Scoring pass: identity and diff-region counting
    diff_cost = 1.0 / (DIFF_PERC / 100.0)
    results = {}

    for rname in SQ_len:
        rlen    = SQ_len[rname]
        covered = cov[rname].count(ord("1"))

        id_yes      = 0
        id_no       = 0
        delta_score = 0.0
        start_pos   = 0
        end_pos     = 0
        max_pos     = 0
        max_score   = 0.0
        n_diffs     = 0

        m_arr = match[rname]
        i_arr = ins[rname]

        pos = 0
        while pos < rlen:
            if max_pos < pos:
                max_pos = pos

            d = chr(m_arr[pos])
            i = i_arr[pos]

            # Identity accounting (only for positions not yet surpassed by max_pos)
            if d != "." and pos >= max_pos:
                if d == "y" and i == 0:
                    id_yes += 1
                else:
                    if d != "y":
                        id_no += 1
                    if i != 0:
                        id_no += i - 48     # stored as ord("0") + length

            if (d == "y" or d == "d") and i == 0:
                # Match or big deletion — decrease score
                delta_score -= 1
                if delta_score < 0:
                    if max_score > 0 and end_pos - start_pos >= DIFF_MAX:
                        n_diffs += 1
                        pos = end_pos       # restart to find up-down-up combos
                        delta_score = 0.0
                        max_score   = 0.0
                        continue
                    delta_score = 0.0
                    max_score   = 0.0

            elif d != "." or i != 0:
                # Mismatch / small del / insertion
                if delta_score == 0:
                    start_pos = pos
                    end_pos   = pos + 1
                delta_score += diff_cost
                if delta_score > max_score:
                    max_score = delta_score
                    end_pos   = pos + 1
            # else: uncovered position — no change

            pos += 1

        # Catch a diff region still open at end of sequence
        if max_score > 0 and end_pos - start_pos >= DIFF_MAX:
            n_diffs += 1

        results[rname] = {
            "len":      rlen,
            "covered":  covered,
            "ncontigs": ncontigs[rname],
            "nbreaks":  nbreaks[rname],
            "nindels":  nindels[rname],
            "ndiffs":   n_diffs,
            "id_yes":   id_yes,
            "id_no":    id_no,
        }

    return results


# ---------------------------------------------------------------------------
# Output formatting
# ---------------------------------------------------------------------------

def compute_weighted_coverage(results):
    """Compute total length and length-weighted average coverage across all sequences."""
    total_len = 0
    total_cov = 0.0
    for r in results.values():
        total_len += r["len"]
        total_cov += r["len"] * (100.0 * r["covered"] / r["len"])
    weighted_cov = total_cov / total_len if total_len > 0 else 0.0
    return total_len, weighted_cov


def print_stats(qt_results, tq_results, outfile):
    """
    Print the combined header and one output row per reference sequence.

    Columns: rname  len-t  len-q  covered  %used  ncontig  nbreaks  nindel  ndiff  %identity
      - len-t, covered, ncontig, nbreaks, nindel, ndiff, %identity come from qt (candidate->truth)
      - len-q, %used come from tq (truth->candidate), aggregated across all sequences
    """
    # Aggregate tq direction for len-q and %used
    
    len_q, pct_used = compute_weighted_coverage(tq_results)
    with open(outfile, 'w') as f:
        f.write(
            "Per contig: (rname      len-t   len-q   covered %used   "
            "ncontig nbreaks nindel  ndiff   %identity)\n"
        )
        for rname in sorted(qt_results):
            r = qt_results[rname]
            identity = (r["id_yes"] + 0.01) / (r["id_yes"] + r["id_no"] + 0.01)
            covered_pct = 100.0 * r["covered"] / r["len"] if r["len"] > 0 else 0.0

            f.write(
                f"{rname:<20}\t"
                f"{r['len']}\t"
                f"{len_q}\t"
                f"{covered_pct:.2f}%\t"
                f"{pct_used:.2f}%\t"
                f"{r['ncontigs']}\t"
                f"{r['nbreaks']}\t"
                f"{r['nindels']}\t"
                f"{r['ndiffs']}\t"
                f"{100.0 * identity:.2f}%\n"
            )


def main():
    truth = snakemake.input["truth"]
    candidate = snakemake.input["candidate"]
    qt = snakemake.input["qt"]
    tq = snakemake.input["tq"]
    outfile = snakemake.output[0]
    
    truth_seqs     = load_fasta(truth)
    candidate_seqs = load_fasta(candidate)

    qt_results = process_sam(qt, truth_seqs)
    tq_results = process_sam(tq, candidate_seqs)

    print_stats(qt_results, tq_results, outfile)


if __name__ == "__main__":
    main()