import re
import sys

sys.stdout = open(snakemake.log[0], "w")
sys.stderr = open(snakemake.log[1], "w")
print('Starting tag_gfa_mg.py')

def tag_gfa(infile_path, outfile_path):
    with open(infile_path, 'r') as infile, open(outfile_path, 'w') as outfile:
        outfile.write("H\tVN:Z:1.0\n")
        for line in infile:
            line = line.rstrip('\n')
            fields = line.split('\t')

            match = re.search(r'dc:f:([0-9.]*)', line)
            dc = float(match.group(1)) if match else 0.0

            if line.startswith('S'):
                kc = int(dc * len(fields[2]) + 0.5)
                outfile.write(f"{line}\tKC:i:{kc}\tSC:f:{dc}\n")
            else:
                ec = int(dc + 0.5)
                outfile.write(f"{line}\tEC:i:{ec}\n")
           
tag_gfa(snakemake.input[0], snakemake.output[0])