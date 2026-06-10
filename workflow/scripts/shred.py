import logging
import random
import sys
import argparse

from common.logging_utils import setup_logging

log = logging.getLogger("pipeline")

COMPLEMENT = str.maketrans("ACGT", "TGCA")


def reverse_complement(seq: str) -> str:
    """Return the reverse complement of a DNA sequence."""
    return seq.translate(COMPLEMENT)[::-1]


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

    log.info("shred %s, length %d => %d reads", name, seq_len, num_reads)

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


def run(input_path: str, output_path: str, length: int, err: float,
        depth: int, kmer: int, seed: int = -1) -> None:
    """Shred all sequences in input_path and write reads to output_path."""
    if seed >= 0:
        random.seed(seed)
    with open(input_path, "r") as in_fh, open(output_path, "w") as out_fh:
        for name, seq in parse_fasta(in_fh):
            shred(name=name, seq=seq.upper(), length=length, err=err,
                  depth=depth, kmer=kmer, out_fh=out_fh)


def main():
    """Shred a FASTA file into simulated short reads."""
    setup_logging()
    parser = argparse.ArgumentParser(
        description="Generate simulated short reads from a FASTA file."
    )
    parser.add_argument("input", help="Input FASTA file")
    parser.add_argument("output", help="Output FASTA file of simulated reads")
    parser.add_argument("-l", "--length", type=int, default=100,
                        help="Read length in bp (default: 100)")
    parser.add_argument("-e", "--err", type=float, default=0.0,
                        help="Per-base error rate (default: 0)")
    parser.add_argument("-d", "--depth", type=int, default=50,
                        help="Coverage depth (default: 50)")
    parser.add_argument("-s", "--seed", type=int, default=-1,
                        help="Random seed, -1 for none (default: -1)")
    parser.add_argument("-k", "--kmer", type=int, default=14,
                        help="K-mer size for depth correction (default: 14)")
    args = parser.parse_args()
    run(args.input, args.output, args.length, args.err, args.depth, args.kmer, args.seed)


try:
    setup_logging(                                       # type: ignore[name-defined]
        stdout_path=snakemake.log.stdout,               # type: ignore[name-defined]
        stderr_path=snakemake.log.stderr,               # type: ignore[name-defined]
    )
    run(                                                 # type: ignore[name-defined]
        snakemake.input[0],                             # type: ignore[name-defined]
        snakemake.output[0],                            # type: ignore[name-defined]
        length=snakemake.params[1],                     # type: ignore[name-defined]
        err=snakemake.params[2],                        # type: ignore[name-defined]
        depth=snakemake.params[3],                      # type: ignore[name-defined]
        kmer=snakemake.params[4],                       # type: ignore[name-defined]
        seed=snakemake.params[0],                       # type: ignore[name-defined]
    )
except NameError:
    main()
