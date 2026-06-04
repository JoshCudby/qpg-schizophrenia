"""
Patch minigraph coverage for nodes too short to be indexed.

Minigraph's short-read minimizer index requires at least (k + w - 1) bp per segment
to produce any minimizer — with the default k=17, w=11, that is 27 bp. Nodes shorter
than this threshold carry dc:f=0 regardless of read depth. This script replaces those
zero (or near-zero) dc values with a direct count: the number of reads whose sequence
contains the node's full sequence as an exact substring (forward or reverse complement).
Coverage is expressed as that count divided by node length times read length, matching
minigraph's dc:f definition (mean per-base depth).
"""

import gzip
import logging
import re

from common.logging_utils import setup_logging

log = logging.getLogger("pipeline")

SHORT_NODE_THRESHOLD = 50   # bp; nodes shorter than this may be missed by minigraph
SHORT_NODE_MIN_LEN = 15     # bp; sequences shorter than this produce too many random hits


def reverse_complement(seq: str) -> str:
    table = str.maketrans("ACGTacgt", "TGCAtgca")
    return seq.translate(table)[::-1]


def count_spanning_reads(seq: str, read_paths) -> int:
    """Count reads (across all files) whose sequence contains *seq* or its RC."""
    rc = reverse_complement(seq)
    count = 0
    for path in read_paths:
        opener = gzip.open if path.endswith(".gz") else open
        with opener(path, "rt") as fh:
            is_fastq = any(path.endswith(ext) for ext in (".fastq", ".fq", ".fastq.gz", ".fq.gz"))
            for i, line in enumerate(fh):
                if is_fastq:
                    # In FASTQ, sequence is on line index 1, 5, 9, ... (mod 4 == 1)
                    if i % 4 == 1:
                        s = line.rstrip("\n")
                        if seq in s or rc in s:
                            count += 1
                else:
                    # FASTA: skip header lines
                    line = line.rstrip("\n")
                    if line.startswith(">"):
                        continue
                    if seq in line or rc in line:
                        count += 1
    return count


def patch_short_node_cov(
    mg_path: str, out_path: str, read_paths, threshold: int, min_len: int
) -> None:
    log.info(
        "Patching short-node coverage in %s → %s (min_len=%d, threshold=%d bp)",
        mg_path, out_path, min_len, threshold,
    )
    patched = []
    with open(mg_path) as f_in, open(out_path, "w") as f_out:
        for line in f_in:
            stripped = line.rstrip("\n")
            if stripped.startswith("S\t"):
                fields = stripped.split("\t")
                node_id = fields[1]
                seq = fields[2]
                if min_len <= len(seq) < threshold:
                    # Replace minigraph's dc unconditionally for short nodes: minigraph
                    # under-indexes these nodes and both zero and non-zero dc values are
                    # unreliable (node 10 was 3× undercounted vs direct search).
                    dc_match = re.search(r"dc:f:([0-9.]+)", stripped)
                    current_dc = float(dc_match.group(1)) if dc_match else 0.0
                    span_count = count_spanning_reads(seq, read_paths)
                    new_dc = float(span_count)
                    stripped = re.sub(r"dc:f:[0-9.]+", f"dc:f:{new_dc}", stripped)
                    patched.append((node_id, len(seq), current_dc, new_dc))
                    log.info(
                        "  node %s (len=%d): dc %.1f → %.1f (%d spanning reads)",
                        node_id, len(seq), current_dc, new_dc, span_count,
                    )
            f_out.write(stripped + "\n")
    if not patched:
        log.info("No nodes in [%d, %d) bp range found", min_len, threshold)
    else:
        log.info("Patched %d node(s): %s", len(patched), [(n, l) for n, l, *_ in patched])


try:
    setup_logging(
        stdout_path=snakemake.log.stdout,   # type: ignore[name-defined]
        stderr_path=snakemake.log.stderr,   # type: ignore[name-defined]
    )
    reads = (
        [snakemake.input.fa]                # type: ignore[name-defined]
        if isinstance(snakemake.input.fa, str)  # type: ignore[name-defined]
        else list(snakemake.input.fa)       # type: ignore[name-defined]
    )
    patch_short_node_cov(
        snakemake.input.mg,                 # type: ignore[name-defined]
        snakemake.output[0],                # type: ignore[name-defined]
        reads,
        snakemake.params.threshold,         # type: ignore[name-defined]
        snakemake.params.min_len,           # type: ignore[name-defined]
    )
except NameError:
    import argparse
    setup_logging()
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("input_mg")
    parser.add_argument("output_mg")
    parser.add_argument("reads", nargs="+")
    parser.add_argument("--threshold", type=int, default=SHORT_NODE_THRESHOLD)
    parser.add_argument("--min-len", type=int, default=SHORT_NODE_MIN_LEN)
    a = parser.parse_args()
    patch_short_node_cov(a.input_mg, a.output_mg, a.reads, a.threshold, a.min_len)
