import logging
import re
import sys
import argparse

from common.logging_utils import setup_logging

log = logging.getLogger("pipeline")


def tag_gfa(infile_path: str, outfile_path: str) -> None:
    """Add KC, SC, and EC coverage tags to a GFA file based on the dc depth field.

    Segment lines receive KC (k-mer count, = dc * sequence_length) and SC
    (sequence coverage, = dc). All other lines receive EC (edge count, = dc
    rounded to the nearest integer).
    """
    log.info("Tagging GFA: %s → %s", infile_path, outfile_path)
    seg_count = edge_count_total = 0
    with open(infile_path, 'r') as infile, open(outfile_path, 'w') as outfile:
        outfile.write("H\tVN:Z:1.0\n")
        for line in infile:
            line = line.rstrip('\n')
            fields = line.split('\t')

            depth_match = re.search(r'dc:f:([0-9.]*)', line)
            if depth_match is None and not line.startswith('H'):
                log.warning("No dc:f depth tag: %.80s", line)
            depth_coverage = float(depth_match.group(1)) if depth_match else 0.0

            if line.startswith('S'):
                seg_count += 1
                kmer_count = int(depth_coverage * len(fields[2]) + 0.5)
                outfile.write(f"{line}\tKC:i:{kmer_count}\tSC:f:{depth_coverage}\n")
            else:
                edge_count_total += 1
                edge_count = int(depth_coverage + 0.5)
                outfile.write(f"{line}\tEC:i:{edge_count}\n")
    log.info("Tagged %d segment lines and %d edge lines", seg_count, edge_count_total)


def main():
    """Tag a GFA file with KC, SC, and EC coverage tags."""
    setup_logging()
    parser = argparse.ArgumentParser(
        description="Add KC, SC, and EC coverage tags to a GFA file based on the dc field."
    )
    parser.add_argument("input", help="Input GFA file")
    parser.add_argument("output", help="Output tagged GFA file")
    args = parser.parse_args()
    tag_gfa(args.input, args.output)


try:
    setup_logging(                                       # type: ignore[name-defined]
        stdout_path=snakemake.log.stdout,               # type: ignore[name-defined]
        stderr_path=snakemake.log.stderr,               # type: ignore[name-defined]
    )
    tag_gfa(snakemake.input[0], snakemake.output[0])   # type: ignore[name-defined]
except NameError:
    main()
