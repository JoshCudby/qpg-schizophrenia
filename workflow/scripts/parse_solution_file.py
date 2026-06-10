import logging
import argparse
import numpy as np
import json
import networkx
from common.parse_utils import (sample_list_to_paths, log_graph_breaks, log_paths, log_visits)
from common.logging_utils import setup_logging

log = logging.getLogger("pipeline")


def run(solutions_npz: str, qubo_by_contig: dict[str, str],
        output_by_contig: dict[str, str],
        energy_by_contig: dict[str, str]) -> None:
    """Parse an external npz of QUBO solution matrices and write per-sample haplotype paths."""
    solutions_data = np.load(solutions_npz)
    for contig in qubo_by_contig.keys():
        log.info("Contig: %s", contig)
        solutions = solutions_data[f'{contig}_states']
        energy = solutions_data[f'{contig}_energy']
        output_file = output_by_contig[contig]

        with open(qubo_by_contig[contig], 'r') as f:
            data = json.load(f)

        T      = data["T"]
        V      = data["V"]
        graph  = networkx.node_link_graph(data["graph"])
        all_paths = sample_list_to_paths(solutions, T, V, graph)
        # TODO: parse all solutions properly
        paths: list[list[tuple[int, str]]] = all_paths[0]

        with open(output_file, 'w') as f:
            for path in paths:
                for step in path:
                    f.write(str(step) + ', ')
                f.write('\n')
                log.info("Path: %s", path)

        with open(energy_by_contig[contig], 'w') as f:
            f.write(f"{energy}\n")

        log.info("Energy: %s", energy)
        log_paths(paths)
        log_graph_breaks(paths, graph)
        log_visits(paths, graph)


def _parse_kv(pairs: list[str]) -> dict[str, str]:
    """Parse a list of 'contig=path' strings into a dict."""
    result = {}
    for p in pairs:
        k, v = p.split("=", 1)
        result[k] = v
    return result


def main():
    """Parse an external npz of QUBO solution matrices into haplotype traversal paths."""
    parser = argparse.ArgumentParser(
        description="Decode QUBO solution matrices from an npz file into haplotype paths."
    )
    parser.add_argument("solutions", help="npz file containing solution matrices (resources/best_states_<solver>.npz)")
    parser.add_argument("--qubo-data", nargs="+", required=True, metavar="CONTIG=PATH",
                        help="contig=pkl pairs, e.g. HG00673=HG00673/qubo_matrix/qubo_data.pkl")
    parser.add_argument("--output", nargs="+", required=True, metavar="CONTIG=PATH",
                        help="contig=path pairs, e.g. HG00673=HG00673/solver/solver_parsed.0.txt")
    parser.add_argument("--energy", nargs="+", required=True, metavar="CONTIG=PATH",
                        help="contig=path pairs, e.g. HG00673=HG00673/solver/solver_energy.0.txt")
    args = parser.parse_args()

    qubo_by_contig   = _parse_kv(args.qubo_data)
    output_by_contig = _parse_kv(args.output)
    energy_by_contig = _parse_kv(args.energy)

    if not (qubo_by_contig.keys() == output_by_contig.keys() == energy_by_contig.keys()):
        parser.error("--qubo-data, --output, and --energy must specify the same set of contigs")

    run(args.solutions, qubo_by_contig, output_by_contig, energy_by_contig)


try:
    setup_logging(                                               # type: ignore[name-defined]
        stdout_path=snakemake.log.stdout,                       # type: ignore[name-defined]
        stderr_path=snakemake.log.stderr,                       # type: ignore[name-defined]
    )
    truth_contigs = snakemake.params.truth_contigs               # type: ignore[name-defined]
    run(                                                         # type: ignore[name-defined]
        snakemake.input.solutions,                              # type: ignore[name-defined]
        snakemake.params.qubo_by_contig,                        # type: ignore[name-defined]
        dict(zip(truth_contigs, snakemake.output.paths)),       # type: ignore[name-defined]
        dict(zip(truth_contigs, snakemake.output.energies)),    # type: ignore[name-defined]
    )
except NameError:
    main()
