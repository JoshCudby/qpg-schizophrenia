import gzip


def count_bases(path):
    opener = gzip.open if path.endswith(".gz") else open
    total = 0
    with opener(path, "rt") as fh:
        if path.endswith((".fastq", ".fastq.gz", ".fq", ".fq.gz")):
            for i, line in enumerate(fh):
                if i % 4 == 1:
                    total += len(line.rstrip())
        else:
            for line in fh:
                if not line.startswith(">"):
                    total += len(line.rstrip())
    return total


reads = snakemake.input.reads
if isinstance(reads, str):
    reads = [reads]

total_bases = sum(count_bases(r) for r in reads)

gfa_length = 0
with open(snakemake.input.gfa) as fh:
    for line in fh:
        if line.startswith("S\t"):
            gfa_length += len(line.split("\t")[2])

coverage = total_bases / gfa_length

with open(snakemake.log[0], "w") as log:
    log.write(f"total read bases: {total_bases}\n")
    log.write(f"total GFA sequence length: {gfa_length}\n")
    log.write(f"estimated coverage: {coverage:.2f}x\n")

with open(snakemake.output[0], "w") as out:
    out.write(f"{coverage:.4f}\n")
