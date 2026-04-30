import argparse
import random
import sys

COMPLEMENT = str.maketrans("ACGT", "TGCA")
def reverse_complement(seq: str) -> str:
    return seq.translate(COMPLEMENT)[::-1]

sys.stdout = open(snakemake.log[0], "w")
sys.stderr = open(snakemake.log[1], "w")


def shred(name: str, seq: str, length: int, err: float, depth: int,
          kmer: int, out_fh) -> None:
    slen = len(seq)
    if slen < length:
        raise ValueError(f"Sequence '{name}' (length {slen}) is shorter than read length {length}")

    seq2 = seq + seq
    rseq = reverse_complement(seq2)

    mod_slen = slen + length
    nreads = int(mod_slen / (length - kmer + 1) * depth)

    print(f"shred {name}, length {slen} => {nreads} reads", file=sys.stderr)

    bases = list("ACGT")

    for i in range(nreads):
        pos = random.randint(0, slen + length - 1) - length

        # Truncate pos and/or length for end overlaps
        len2 = length
        if pos < 0:
            len2 += pos
            pos = 0
        if pos + length >= slen:
            len2 -= pos + length - slen
        if len2 <= 0:
            continue

        # Produce a subsequence and reverse-complement at random
        if random.random() >= 0.5:
            sub = list(seq2[pos:pos + len2])
            out_pos = pos + 1
        else:
            sub = list(rseq[pos:pos + len2])
            out_pos = slen - (pos + len2 - 1)


        # Introduce sequencing errors
        nerr = err * len2
        ierr = int(nerr)
        if random.random() < nerr - ierr:
            ierr += 1

        for _ in range(ierr):
            p = random.randint(0, len2 - 1)
            original = sub[p]
            new_base = original
            while new_base == original:
                new_base = random.choice(bases)
            sub[p] = new_base

        out_fh.write(f">{name}#{out_pos}#{i}\n{''.join(sub)}\n")


def parse_fasta(fh):
    """Yield (name, sequence) tuples from a FASTA file handle."""
    name = None
    seq_parts = []
    for line in fh:
        line = line.rstrip("\n")
        if line.startswith(">"):
            if name is not None:
                yield name, "".join(seq_parts)
            header = line[1:].split()[0]
            name = header
            seq_parts = []
        else:
            seq_parts.append(line)
    if name is not None:
        yield name, "".join(seq_parts)


def main():
    """
    Shreds a FASTA file into a series of small reads, randomly subsampled
    many times over in either orientation. Errors may be introduced too.

    The purpose of this is to simulate short-read sequencing (single ended)
    of a sample so we can compare kmer mapping of sequenced fragments vs the
    one complete original fasta entry.

    Usage:
        python shred.py [options] in.fa out.fa

    Options:
        -l, --length INT    Read length (default: 100)
        -e, --err FLOAT     Error fraction (default: 0)
        -d, --depth INT     Coverage depth (default: 50)
        -s, --seed INT      Random seed (default: no seed)
        -k, --kmer INT      kmer size, corrects depth for end mismatches (default: 14)
    """
    if snakemake.params[0] >= 0:
        random.seed(snakemake.params[0])

    with open(snakemake.input[0], "r") as in_fh, open(snakemake.output[0], "w") as out_fh:
        for name, seq in parse_fasta(in_fh):
            shred(
                name=name,
                seq=seq.upper(),
                length=snakemake.params[1],
                err=snakemake.params[2],
                depth=snakemake.params[3],
                kmer=snakemake.params[4],
                out_fh=out_fh,
            )


if __name__ == "__main__":
    main()