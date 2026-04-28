import re
import sys
import os

sys.stdout = open(snakemake.log[0], "w")
sys.stderr = open(snakemake.log[1], "w")
print('Starting extract_contigs.py')

x = ['ABC', 'BED']
y = filter(lambda s: re.match(r'^A', s) is None, x)

def reverse_complement(seq):
    complement = str.maketrans('ACGT', 'TGCA')
    return seq.translate(complement)[::-1]

def parse_sample_name(path_name):
    match = re.match(r'([^#]+)#(.+)', path_name)
    if match:
        sample = match.group(1)
        haplotype = match.group(2)
        suffix = f".{haplotype[0]}" if haplotype[0] in ('1', '2') else ".0"
        return sample + suffix
    return path_name + ".0"


out_dir = snakemake.output[0]
os.makedirs(out_dir, exist_ok=True)

# Parse GFA segments and paths
gfa_nodes = {}
paths = []

with open(snakemake.input[0], 'r') as gfa_file:
    for line in gfa_file:
        fields = line.rstrip('\n').split('\t')
        if not fields:
            continue

        if fields[0] == 'S':
            gfa_nodes[fields[1]] = fields[2].upper()

        elif fields[0] == 'P':
            path_name = fields[1]
            segments = []
            for seg in fields[2].split(','):
                node, strand = seg[:-1], seg[-1]
                segments.append((node, strand))
            paths.append((path_name, segments))

# Write one FASTA per path
for path_name, segments in paths:
    seq = []
    for node, strand in segments:
        if node not in gfa_nodes:
            print(f"Warning: node '{node}' not found in GFA segments", file=sys.stderr)
            continue
        gseq = gfa_nodes[node]
        if strand == '-':
            gseq = reverse_complement(gseq)
        seq.append(gseq)

    header = parse_sample_name(path_name)
    out_path = os.path.join(out_dir, f"{header}.fa")
    with open(out_path, 'w') as out_file:
        out_file.write(f">{header}\n")
        out_file.write(''.join(seq) + '\n')

print(f"Wrote {len(paths)} FASTA file(s) to {out_dir}/", file=sys.stderr)