import sys
import re
import gfapy

sys.stdout = open(snakemake.log[0], "w")
sys.stderr = open(snakemake.log[1], "w")


def reverse_complement(seq: str) -> str:
    """Return the reverse complement of a DNA sequence."""
    complement = str.maketrans('ACGT', 'TGCA')
    return seq.translate(complement)[::-1]


gfa = gfapy.Gfa.from_file(snakemake.input[0], vlevel=0)

paths = []
with open(snakemake.input[1], 'r') as path_file:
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
print(paths)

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
print(path_sequences)

for path_idx, (contigs, out_path) in enumerate(zip(path_sequences, snakemake.output)):
    with open(out_path, 'w') as out_file:
        for i, seq in enumerate(contigs):
            out_file.write('>' + snakemake.params[0] + '.' + str(path_idx) + '.' + str(i) + '\n')
            out_file.write(seq + '\n')
