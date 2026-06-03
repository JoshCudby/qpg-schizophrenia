import logging
import re
import sys
import os
import argparse

from common.logging_utils import setup_logging

log = logging.getLogger("pipeline")


def reverse_complement(seq: str) -> str:
    """Return the reverse complement of a DNA sequence."""
    complement = str.maketrans('ACGT', 'TGCA')
    return seq.translate(complement)[::-1]


def parse_sample_name(path_name: str) -> str:
    """Convert a GFA path name with '#' delimiters to a FASTA header.

    Extracts sample and haplotype from names like 'sample#1#haplotype',
    appending '.1' or '.2' for haplotype 1 or 2, or '.0' otherwise.
    """
    match = re.match(r'([^#]+)#(.+)', path_name)
    if match:
        sample = match.group(1)
        haplotype = match.group(2)
        suffix = f".{haplotype[0]}" if haplotype[0] in ('1', '2') else ".0"
        return sample + suffix
    return path_name + ".0"


def extract_contigs(gfa_path: str, out_dir: str) -> None:
    """Extract per-path FASTA sequences from a GFA file into out_dir.

    Reads segment sequences and path definitions from the GFA, reconstructs
    each path's sequence by concatenating oriented node sequences, and writes
    one FASTA file per path named by the sample/haplotype derived from the
    path name.
    """
    os.makedirs(out_dir, exist_ok=True)

    segments = {}
    gfa_paths = []

    with open(gfa_path, 'r') as gfa_file:
        for line in gfa_file:
            fields = line.rstrip('\n').split('\t')
            if not fields:
                continue
            if fields[0] == 'S':
                segments[fields[1]] = fields[2].upper()
            elif fields[0] == 'P':
                path_nodes = [(seg[:-1], seg[-1]) for seg in fields[2].split(',')]
                gfa_paths.append((fields[1], path_nodes))

    for path_name, path_nodes in gfa_paths:
        seq_parts = []
        for node, strand in path_nodes:
            if node not in segments:
                log.warning("Node '%s' not found in GFA segments", node)
                continue
            node_seq = segments[node]
            if strand == '-':
                node_seq = reverse_complement(node_seq)
            seq_parts.append(node_seq)

        header = parse_sample_name(path_name)
        out_path = os.path.join(out_dir, f"{header}.fa")
        with open(out_path, 'w') as out_file:
            out_file.write(f">{header}\n")
            out_file.write(''.join(seq_parts) + '\n')

    log.info("Wrote %d FASTA file(s) to %s/", len(gfa_paths), out_dir)


def main():
    """Extract per-path FASTA sequences from a GFA file."""
    setup_logging()
    parser = argparse.ArgumentParser(
        description="Extract per-path FASTA sequences from a GFA file."
    )
    parser.add_argument("gfa", help="Input GFA file")
    parser.add_argument("output_dir", help="Output directory for FASTA files")
    args = parser.parse_args()
    extract_contigs(args.gfa, args.output_dir)


try:
    setup_logging(                                                        # type: ignore[name-defined]
        stdout_path=snakemake.log.stdout,                                # type: ignore[name-defined]
        stderr_path=snakemake.log.stderr,                                # type: ignore[name-defined]
    )
    extract_contigs(snakemake.input[0], snakemake.output[0])             # type: ignore[name-defined]
except NameError:
    main()
