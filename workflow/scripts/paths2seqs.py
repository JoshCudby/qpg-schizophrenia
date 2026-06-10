import logging
import sys
import re
import argparse
import gfapy

from common.logging_utils import setup_logging

log = logging.getLogger("pipeline")


def reverse_complement(seq: str) -> str:
    """Return the reverse complement of a DNA sequence."""
    complement = str.maketrans('ACGT', 'TGCA')
    return seq.translate(complement)[::-1]


def convert_paths_to_seqs(gfa_path: str, paths_file: str,
                           output_paths: list[str], sample_name: str) -> None:
    """Convert solver path representations into FASTA sequence files.

    Reads a GFA and a paths file produced by parse_solution.py, reconstructs
    sequences for each haplotype path by concatenating oriented node sequences,
    splitting at 'end' visits to produce separate contigs. Writes one FASTA
    file per path to the corresponding entry in output_paths.
    """
    gfa = gfapy.Gfa.from_file(gfa_path, vlevel=0)

    paths = []
    with open(paths_file, 'r') as path_file:
        for line in path_file:
            if len(line):
                path = []
                matches = re.finditer(r"\(([0-9]+), (?:'([a-zA-Z0-9]+)_([+-])'|'end')\)", line)
                current_time = None
                for match in matches:
                    if current_time == match.group(1):
                        raise Exception(f'Bad path: repeated time {current_time}')
                    current_time = match.group(1)
                    if match.group(2) is not None and match.group(3) is not None:
                        path.append((match.group(2), match.group(3)))
                    else:
                        path.append(('end', 'X'))
                paths.append(path)
    log.debug("Parsed paths: %s", paths)

    path_sequences = []
    for path in paths:
        contigs = []
        current_seq = ""
        for node, direction in path:
            if node == 'end':
                if current_seq:
                    contigs.append(current_seq)
                current_seq = ""
            else:
                segment = gfa.segment(node)
                if segment is None:
                    raise Exception(f'Could not find node {node} in .gfa')
                node_seq: str = segment.sequence
                if direction == '-':
                    node_seq = reverse_complement(node_seq)
                current_seq += node_seq
        if current_seq:
            contigs.append(current_seq)
        path_sequences.append(contigs)
    log.debug("Path sequences: %s", path_sequences)

    for path_idx, (contigs, out_path) in enumerate(zip(path_sequences, output_paths)):
        with open(out_path, 'w') as out_file:
            for i, seq in enumerate(contigs):
                out_file.write(f'>{sample_name}.{path_idx}.{i}\n')
                out_file.write(seq + '\n')


def main():
    """Convert solver path files to FASTA sequences using a GFA graph."""
    setup_logging()
    parser = argparse.ArgumentParser(
        description="Convert solver path representations into FASTA sequences."
    )
    parser.add_argument("gfa", help="Input GFA file")
    parser.add_argument("paths", help="Paths file from parse_solution.py")
    parser.add_argument("sample_name", help="Sample name prefix for FASTA headers")
    parser.add_argument("outputs", nargs="+", help="Output FASTA files (one per path)")
    args = parser.parse_args()
    convert_paths_to_seqs(args.gfa, args.paths, args.outputs, args.sample_name)


try:
    setup_logging(                                               # type: ignore[name-defined]
        stdout_path=snakemake.log.stdout,                       # type: ignore[name-defined]
        stderr_path=snakemake.log.stderr,                       # type: ignore[name-defined]
    )
    convert_paths_to_seqs(                                       # type: ignore[name-defined]
        snakemake.input[0],                                     # type: ignore[name-defined]
        snakemake.input[1],                                     # type: ignore[name-defined]
        list(snakemake.output),                                 # type: ignore[name-defined]
        snakemake.params[0],                                    # type: ignore[name-defined]
    )
except NameError:
    main()
