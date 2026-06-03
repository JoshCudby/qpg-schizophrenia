#!/usr/bin/env python3
"""
Process two SAM files (candidate→truth and truth→candidate) and print
combined assembly evaluation statistics.

Usage:
    candidate_stats.py --truth truth.fa --candidate candidate.fa
                       --qt qt.sam --tq tq.sam --output stats.txt

Output columns:
    rname  len-t  len-q  covered  %used  ncontig  nbreaks  nindel  ndiff  %identity
"""

import logging
import re
import sys
import argparse

from common.logging_utils import setup_logging

log = logging.getLogger("pipeline")

INDEL_MAX = 10
DIFF_MAX  = 100
DIFF_PERC = 30

SAM_FLAG_SECONDARY = 0x100


def load_fasta(path: str) -> dict[str, str]:
    """Parse a FASTA file and return a dict mapping sequence name to sequence."""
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


def parse_cigar(cigar: str) -> list[tuple[int, str]]:
    """Return list of (length, op) tuples parsed from a CIGAR string."""
    return [(int(n), op) for n, op in re.findall(r"(\d+)([MIDNSHP=X])", cigar)]


def process_sam(sam_path: str, rseq: dict[str, str]) -> dict[str, dict]:
    """Process a sorted SAM file against a reference sequence dict.

    Returns a dict keyed by rname with per-sequence alignment stats:
        len, covered, ncontigs, nbreaks, nindels, ndiffs, match_count, mismatch_count
    """
    sq_lengths  = {}
    coverage    = {}
    match_arr   = {}
    ins_arr     = {}
    nindels     = {}
    ncontigs    = {}
    nbreaks     = {}

    last_contig = ""

    with open(sam_path) as fh:
        for raw in fh:
            line = raw.rstrip()
            fields = line.split("\t")

            if line.startswith("@SQ"):
                rname = re.search(r"SN:(\S+)", line).group(1)
                ln    = int(re.search(r"LN:(\d+)", line).group(1))
                sq_lengths[rname]  = ln
                coverage[rname]    = bytearray(b"0" * ln)
                match_arr[rname]   = bytearray(b"." * ln)
                ins_arr[rname]     = bytearray(ln)
                nindels[rname]     = 0
                ncontigs[rname]    = 0
                nbreaks[rname]     = 0
                continue

            if line.startswith("@"):
                continue

            if int(fields[1]) & SAM_FLAG_SECONDARY:
                continue

            rname = fields[2]
            if rname not in sq_lengths:
                continue

            qname = fields[0]
            rpos  = int(fields[3]) - 1
            cigar = fields[5]
            seq   = fields[9]

            if last_contig == "" or last_contig != qname:
                ncontigs[rname] += 1
            else:
                nbreaks[rname] += 1
            last_contig = qname

            qpos = 0

            for length, op in parse_cigar(cigar):
                if op == "M":
                    for i in range(length):
                        coverage[rname][rpos + i] = ord("1")

                    ref_chunk = rseq.get(rname, "")[rpos:rpos + length]
                    qry_chunk = seq[qpos:qpos + length]
                    for i, (rb, qb) in enumerate(zip(ref_chunk, qry_chunk)):
                        match_arr[rname][rpos + i] = ord("y") if rb == qb else ord("n")

                    rpos += length
                    qpos += length

                elif op == "D":
                    if length >= INDEL_MAX:
                        nindels[rname] += 1
                        match_arr[rname][rpos:rpos + length] = bytearray(b"d" * length)
                    else:
                        match_arr[rname][rpos:rpos + length] = bytearray(b"n" * length)
                    rpos += length

                elif op == "I":
                    if length >= INDEL_MAX:
                        nindels[rname] += 1
                    ins_arr[rname][rpos] = min(length, 255 - 48) + 48   # stored as ord("0") + length
                    qpos += length

                elif op == "S":
                    qpos += length

                elif op == "H":
                    pass

                else:
                    log.warning("Unexpected CIGAR op %s", op)

    # diff_cost converts a DIFF_PERC-length window of mismatches into a score of 1.0
    diff_cost = 1.0 / (DIFF_PERC / 100.0)
    results = {}

    for rname in sq_lengths:
        rlen    = sq_lengths[rname]
        covered = coverage[rname].count(ord("1"))

        match_count    = 0
        mismatch_count = 0
        delta_score    = 0.0
        start_pos      = 0
        end_pos        = 0
        max_pos        = 0
        max_score      = 0.0
        n_diffs        = 0

        m_arr = match_arr[rname]
        i_arr = ins_arr[rname]

        pos = 0
        while pos < rlen:
            if max_pos < pos:
                max_pos = pos

            d = chr(m_arr[pos])
            i = i_arr[pos]

            # Only count identity at positions not yet surpassed by the high-water mark
            if d != "." and pos >= max_pos:
                if d == "y" and i == 0:
                    match_count += 1
                else:
                    if d != "y":
                        mismatch_count += 1
                    if i != 0:
                        mismatch_count += i - 48     # stored as ord("0") + length

            if (d == "y" or d == "d") and i == 0:
                delta_score -= 1
                if delta_score < 0:
                    if max_score > 0 and end_pos - start_pos >= DIFF_MAX:
                        n_diffs += 1
                        pos = end_pos
                        delta_score = 0.0
                        max_score   = 0.0
                        continue
                    delta_score = 0.0
                    max_score   = 0.0

            elif d != "." or i != 0:
                if delta_score == 0:
                    start_pos = pos
                    end_pos   = pos + 1
                delta_score += diff_cost
                if delta_score > max_score:
                    max_score = delta_score
                    end_pos   = pos + 1

            pos += 1

        # Catch a diff region still open at the end of the sequence
        if max_score > 0 and end_pos - start_pos >= DIFF_MAX:
            n_diffs += 1

        results[rname] = {
            "len":            rlen,
            "covered":        covered,
            "ncontigs":       ncontigs[rname],
            "nbreaks":        nbreaks[rname],
            "nindels":        nindels[rname],
            "ndiffs":         n_diffs,
            "match_count":    match_count,
            "mismatch_count": mismatch_count,
        }

    return results


def compute_weighted_coverage(results: dict) -> tuple[int, float]:
    """Return total length and length-weighted average coverage across all sequences."""
    total_len = 0
    total_cov = 0.0
    for r in results.values():
        total_len += r["len"]
        total_cov += r["len"] * (100.0 * r["covered"] / r["len"])
    weighted_cov = total_cov / total_len if total_len > 0 else 0.0
    return total_len, weighted_cov


def print_stats(qt_results: dict, tq_results: dict, outfile: str) -> None:
    """Write combined per-reference alignment statistics to outfile.

    Columns: rname  len-t  len-q  covered  %used  ncontig  nbreaks  nindel  ndiff  %identity
      - len-t, covered, ncontig, nbreaks, nindel, ndiff, %identity from qt (candidate→truth)
      - len-q, %used from tq (truth→candidate), aggregated across all sequences
    """
    len_q, pct_used = compute_weighted_coverage(tq_results)
    with open(outfile, 'w') as f:
        f.write(
            "Per contig: (rname      len-t   len-q   covered %used   "
            "ncontig nbreaks nindel  ndiff   %identity)\n"
        )
        for rname in sorted(qt_results):
            r = qt_results[rname]
            identity = (r["match_count"] + 0.01) / (r["match_count"] + r["mismatch_count"] + 0.01)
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


def run(truth: str, candidate: str, qt: str, tq: str, outfile: str) -> None:
    """Compute and write assembly evaluation statistics from SAM alignment files."""
    truth_seqs     = load_fasta(truth)
    candidate_seqs = load_fasta(candidate)
    qt_results = process_sam(qt, truth_seqs)
    tq_results = process_sam(tq, candidate_seqs)
    print_stats(qt_results, tq_results, outfile)


def main():
    """Compute assembly evaluation statistics from candidate and truth SAM files."""
    setup_logging()
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--truth",     required=True, help="Truth FASTA file")
    parser.add_argument("--candidate", required=True, help="Candidate FASTA file")
    parser.add_argument("--qt",        required=True, help="Candidate→truth SAM file")
    parser.add_argument("--tq",        required=True, help="Truth→candidate SAM file")
    parser.add_argument("--output",    required=True, help="Output statistics file")
    args = parser.parse_args()
    run(args.truth, args.candidate, args.qt, args.tq, args.output)


try:
    setup_logging(                                       # type: ignore[name-defined]
        stdout_path=snakemake.log.stdout,               # type: ignore[name-defined]
        stderr_path=snakemake.log.stderr,               # type: ignore[name-defined]
    )
    run(                                                 # type: ignore[name-defined]
        snakemake.input["truth"],                       # type: ignore[name-defined]
        snakemake.input["candidate"],                   # type: ignore[name-defined]
        snakemake.input["qt"],                          # type: ignore[name-defined]
        snakemake.input["tq"],                          # type: ignore[name-defined]
        snakemake.output[0],                            # type: ignore[name-defined]
    )
except NameError:
    main()
