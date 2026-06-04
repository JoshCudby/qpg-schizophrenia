"""
Convert vg giraffe GAF alignments to a KC/SC/EC tagged GFA.

vg autoindex chops all graph nodes to ≤32 bp internally. This script
reconstructs the mapping from vg internal node IDs to original GFA node IDs
by matching sequences (exact chunk lookup), then aggregates per-original-node
depth from the GAF traversal records.

SC:f = sum(bases of each read that fall within this node) / node_length
       = mean per-base depth, comparable to minigraph's dc:f.
KC:i = int(SC * node_length + 0.5)  (= total aligned bases, rounded)
EC:i = number of reads crossing each edge (either orientation).
"""

import logging
import re
import subprocess
from collections import defaultdict

from common.logging_utils import setup_logging

log = logging.getLogger("pipeline")

CHUNK_SIZE = 32  # vg autoindex node-chop size


def load_vg_graph(gbz_path: str) -> tuple[dict[str, str], dict[str, int]]:
    """Dump GBZ with `vg view -g` and return ({sequence: vg_id}, {vg_id: length})."""
    log.info("Dumping vg GBZ: %s", gbz_path)
    result = subprocess.run(
        ["vg", "view", "-g", gbz_path],
        capture_output=True, text=True, check=True,
    )
    seq_to_vg: dict[str, str] = {}
    vg_node_len: dict[str, int] = {}
    for line in result.stdout.splitlines():
        if line.startswith("S\t"):
            fields = line.split("\t")
            seq_to_vg[fields[2]] = fields[1]
            vg_node_len[fields[1]] = len(fields[2])
    log.info("Loaded %d vg internal nodes", len(vg_node_len))
    return seq_to_vg, vg_node_len


def build_id_mapping(
    gfa_path: str, seq_to_vg: dict[str, str]
) -> tuple[dict[str, str], dict[str, str]]:
    """
    Map each original GFA node to its vg sub-node IDs by sequence chunking.

    Returns:
        vg_to_orig: {vg_id: orig_id}   — used during GAF parsing
        orig_node_len: {orig_id: length} — used for SC:f normalisation
    """
    vg_to_orig: dict[str, str] = {}
    orig_node_len: dict[str, int] = {}
    missing = 0
    with open(gfa_path) as fh:
        for line in fh:
            if not line.startswith("S\t"):
                continue
            fields = line.rstrip("\n").split("\t")
            orig_id, seq = fields[1], fields[2]
            orig_node_len[orig_id] = len(seq)
            chunks = [seq[i : i + CHUNK_SIZE] for i in range(0, len(seq), CHUNK_SIZE)]
            for chunk in chunks:
                vg_id = seq_to_vg.get(chunk)
                if vg_id is None:
                    log.warning("Node %s: no vg match for chunk %.20s…", orig_id, chunk)
                    missing += 1
                else:
                    vg_to_orig[vg_id] = orig_id
    if missing:
        log.warning("%d chunks had no matching vg node (sequence collision or index mismatch)", missing)
    log.info("Mapped %d vg sub-nodes to %d original nodes", len(vg_to_orig), len(orig_node_len))
    return vg_to_orig, orig_node_len


def parse_gaf(
    gaf_path: str,
    vg_to_orig: dict[str, str],
    orig_node_len: dict[str, int],
    vg_node_len: dict[str, int],
) -> tuple[dict[str, float], dict[tuple[str, str], int]]:
    """
    Accumulate per-original-node depth and per-original-edge traversal counts.

    For each alignment the aligned bases are distributed across the traversed vg
    sub-nodes by computing the overlap of the read's alignment window
    [path_start, path_end) with each sub-node's path window
    [path_pos, path_pos + vg_node_len). path_start/path_end (GAF columns 7-8)
    are used rather than query_start/query_end because vg prepends leading
    context nodes to the path, making path_pos=0 correspond to the beginning
    of the first path node, not the beginning of the read alignment.
    Each base of the read is counted exactly once, against whichever original
    node it actually falls in.

    An edge (A, B) is counted once per read for every transition between
    distinct original nodes within a single path.

    Returns:
        node_depth: {orig_id: total_bases_mapped}
        edge_counts: {(orig_id_a, orig_id_b): count}
    """
    node_depth: dict[str, float] = defaultdict(float)
    edge_counts: dict[tuple[str, str], int] = defaultdict(int)
    n_reads = n_unmapped = 0

    with open(gaf_path) as fh:
        for line in fh:
            line = line.rstrip("\n")
            if not line:
                continue
            fields = line.split("\t")
            if len(fields) < 6:
                continue
            path_str = fields[5]
            if path_str == "*":
                n_unmapped += 1
                continue

            # Use path coordinates (cols 7-8): the alignment covers path positions
            # [path_start, path_end).  path_pos below tracks the cumulative offset
            # of each vg sub-node from the beginning of the path field, so the
            # overlap formula works in a consistent coordinate system.
            # (query_start / query_end are the same span but anchored to the read;
            # path_start accounts for any leading context vg prepends to the path.)
            path_start = int(fields[7])
            path_end = int(fields[8])

            # Parse ">id" and "<id" tokens from the path field
            vg_ids = re.findall(r"[><](\d+)", path_str)

            path_pos = 0
            prev_orig: str | None = None

            for vg_id in vg_ids:
                vlen = vg_node_len.get(vg_id, CHUNK_SIZE)
                orig_id = vg_to_orig.get(vg_id)

                # Bases of this read that fall within this vg sub-node's path window
                overlap = max(0, min(path_end, path_pos + vlen) - max(path_start, path_pos))

                if orig_id is not None and overlap > 0:
                    node_depth[orig_id] += overlap

                # Count one edge per transition between distinct original nodes
                if orig_id is not None and prev_orig is not None and orig_id != prev_orig:
                    edge_counts[(prev_orig, orig_id)] += 1

                if orig_id is not None:
                    prev_orig = orig_id

                path_pos += vlen

            n_reads += 1

    log.info(
        "Parsed %d aligned reads (%d unmapped); %d original nodes covered",
        n_reads, n_unmapped, len(node_depth),
    )
    return dict(node_depth), dict(edge_counts)


def write_tagged_gfa(
    in_gfa: str,
    out_gfa: str,
    node_depth: dict[str, float],
    orig_node_len: dict[str, int],
    edge_counts: dict[tuple[str, str], int],
) -> None:
    """Write a KC/SC/EC tagged copy of in_gfa."""
    log.info("Writing tagged GFA: %s", out_gfa)
    seg_count = edge_total = 0
    with open(in_gfa) as fin, open(out_gfa, "w") as fout:
        fout.write("H\tVN:Z:1.0\n")
        for line in fin:
            line = line.rstrip("\n")
            if line.startswith("H"):
                continue
            fields = line.split("\t")
            if line.startswith("S\t"):
                seg_count += 1
                orig_id = fields[1]
                node_len = orig_node_len.get(orig_id, len(fields[2]))
                total_bases = node_depth.get(orig_id, 0.0)
                sc = total_bases / node_len if node_len > 0 else 0.0
                kc = int(sc * node_len + 0.5)
                fout.write(f"{line}\tLN:i:{node_len}\tKC:i:{kc}\tSC:f:{sc:.4f}\n")
            elif line.startswith("L\t"):
                edge_total += 1
                a, b = fields[1], fields[3]
                ec = edge_counts.get((a, b), 0) + edge_counts.get((b, a), 0)
                fout.write(f"{line}\tEC:i:{ec}\n")
            else:
                fout.write(line + "\n")
    log.info("Tagged %d segments and %d edges", seg_count, edge_total)


try:
    setup_logging(
        stdout_path=snakemake.log.stdout,  # type: ignore[name-defined]
        stderr_path=snakemake.log.stderr,  # type: ignore[name-defined]
    )
    seq_to_vg, vg_node_len = load_vg_graph(snakemake.input.gbz)  # type: ignore[name-defined]
    vg_to_orig, orig_node_len = build_id_mapping(
        snakemake.input.gfa, seq_to_vg  # type: ignore[name-defined]
    )
    node_depth, edge_counts = parse_gaf(
        snakemake.input.gaf, vg_to_orig, orig_node_len, vg_node_len  # type: ignore[name-defined]
    )
    write_tagged_gfa(
        snakemake.input.gfa,  # type: ignore[name-defined]
        snakemake.output[0],  # type: ignore[name-defined]
        node_depth, orig_node_len, edge_counts,
    )
except NameError:
    import argparse

    setup_logging()
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("gaf", help="vg giraffe GAF output")
    parser.add_argument("gbz", help="vg GBZ index")
    parser.add_argument("gfa", help="Original pangenome GFA")
    parser.add_argument("output", help="Output tagged GFA")
    a = parser.parse_args()
    seq_to_vg, vg_node_len = load_vg_graph(a.gbz)
    vg_to_orig, orig_node_len = build_id_mapping(a.gfa, seq_to_vg)
    node_depth, edge_counts = parse_gaf(a.gaf, vg_to_orig, orig_node_len, vg_node_len)
    write_tagged_gfa(a.gfa, a.output, node_depth, orig_node_len, edge_counts)
