import random
import sys

COMPLEMENT = str.maketrans("ACGT", "TGCA")


def reverse_complement(seq: str) -> str:
    """Return the reverse complement of a DNA sequence."""
    return seq.translate(COMPLEMENT)[::-1]


sys.stdout = open(snakemake.log[0], "w")
sys.stderr = open(snakemake.log[1], "w")


def shred(name: str, seq: str, length: int, err: float, depth: int,
          kmer: int, out_fh) -> None:
    """Generate simulated single-ended short reads from a sequence.

    Randomly subsamples fragments at the requested depth, choosing forward or
    reverse strand with equal probability. Introduces substitution errors at
    the given per-base rate. Output reads are written in FASTA format with
    headers encoding the source name, start position, and read index.

    Args:
        name: Source sequence name used in read headers.
        seq: Source sequence (should be uppercase DNA).
        length: Target read length in bp.
        err: Per-base substitution error rate as a fraction.
        depth: Coverage depth multiplier.
        kmer: K-mer size; corrects the read count for end-overlap effects.
        out_fh: Output file handle to write FASTA reads.
    """
    seq_len = len(seq)
    if seq_len < length:
        raise ValueError(f"Sequence '{name}' (length {seq_len}) is shorter than read length {length}")

    doubled_seq = seq + seq
    rc_seq = reverse_complement(doubled_seq)
    num_reads = int((seq_len + length) / (length - kmer + 1) * depth)

    print(f"shred {name}, length {seq_len} => {num_reads} reads", file=sys.stderr)

    bases = list("ACGT")

    for i in range(num_reads):
        pos = random.randint(0, seq_len + length - 1) - length

        read_len = length
        if pos < 0:
            read_len += pos
            pos = 0
        if pos + length >= seq_len:
            read_len -= pos + length - seq_len
        if read_len <= 0:
            continue

        if random.random() >= 0.5:
            read_bases = list(doubled_seq[pos:pos + read_len])
            start_pos = pos + 1
        else:
            read_bases = list(rc_seq[pos:pos + read_len])
            start_pos = seq_len - (pos + read_len - 1)

        expected_errors = err * read_len
        num_errors = int(expected_errors)
        if random.random() < expected_errors - num_errors:
            num_errors += 1

        for _ in range(num_errors):
            p = random.randint(0, read_len - 1)
            original = read_bases[p]
            new_base = original
            while new_base == original:
                new_base = random.choice(bases)
            read_bases[p] = new_base

        out_fh.write(f">{name}#{start_pos}#{i}\n{''.join(read_bases)}\n")


def parse_fasta(fh):
    """Yield (name, sequence) tuples from a FASTA file handle."""
    name = None
    seq_parts = []
    for line in fh:
        line = line.rstrip("\n")
        if line.startswith(">"):
            if name is not None:
                yield name, "".join(seq_parts)
            name = line[1:].split()[0]
            seq_parts = []
        else:
            seq_parts.append(line)
    if name is not None:
        yield name, "".join(seq_parts)


def main():
    """Shred all sequences in the input FASTA into simulated short reads."""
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
