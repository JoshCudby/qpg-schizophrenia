import sys
import re
import gfapy

sys.stdout = open(snakemake.log[0], "w")
sys.stderr = open(snakemake.log[1], "w")


def reverse_complement(seq):
    complement = str.maketrans('ACGT', 'TGCA')
    return seq.translate(complement)[::-1]


gfa = gfapy.Gfa.from_file(snakemake.input[0], vlevel=0)

# Parse the path file
paths = []
with open(snakemake.input[1], 'r') as path_file:
    for line in path_file:
        if len(line):
            path = []
            matches = re.finditer(r"\(([0-9]+), (?:'([a-zA-Z0-9]+)_([+-])'|'end')\)", line)
            time = None
            for match in matches:
                if time == match.group(1):
                    raise Exception(f'Bad path: repeated time {time}')
                else:
                    time = match.group(1)
                if match.group(2) is not None and match.group(3) is not None:
                    path.append((match.group(2), match.group(3)))
                else:
                    path.append(('end', 'X'))
            paths.append(path)
print(paths)

# Build sequences: each path produces a list of contigs split at 'end' visits
path_contigs = []
for path in paths:
    contigs = []
    current = ""
    for node, direction in path:
        if node == 'end':
            if current:
                contigs.append(current)
            current = ""
        else:
            gfa_node = gfa.segment(node)
            if gfa_node is None:
                raise Exception(f'Could not find node {node} in .gfa')
            gseq: str = gfa_node.sequence
            if direction == '-':
                gseq = reverse_complement(gseq)
            current += gseq
    if current:
        contigs.append(current)
    path_contigs.append(contigs)
print(path_contigs)

for path_idx, (contigs, out_path) in enumerate(zip(path_contigs, snakemake.output)):
    with open(out_path, 'w') as out_file:
        for i, seq in enumerate(contigs):
            out_file.write('>' + snakemake.params[0] + '.' + str(path_idx) + '.' + str(i) + '\n')
            out_file.write(seq + '\n')