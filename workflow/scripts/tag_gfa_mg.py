import re
import sys

sys.stdout = open(snakemake.log[0], "w")
sys.stderr = open(snakemake.log[1], "w")


def tag_gfa(infile_path: str, outfile_path: str) -> None:
    """Add KC, SC, and EC coverage tags to a GFA file based on the dc depth field.

    Segment lines receive KC (k-mer count, = dc * sequence_length) and SC
    (sequence coverage, = dc). All other lines receive EC (edge count, = dc
    rounded to the nearest integer).
    """
    with open(infile_path, 'r') as infile, open(outfile_path, 'w') as outfile:
        outfile.write("H\tVN:Z:1.0\n")
        for line in infile:
            line = line.rstrip('\n')
            fields = line.split('\t')

            depth_match = re.search(r'dc:f:([0-9.]*)', line)
            depth_coverage = float(depth_match.group(1)) if depth_match else 0.0

            if line.startswith('S'):
                kmer_count = int(depth_coverage * len(fields[2]) + 0.5)
                outfile.write(f"{line}\tKC:i:{kmer_count}\tSC:f:{depth_coverage}\n")
            else:
                edge_count = int(depth_coverage + 0.5)
                outfile.write(f"{line}\tEC:i:{edge_count}\n")


tag_gfa(snakemake.input[0], snakemake.output[0])
