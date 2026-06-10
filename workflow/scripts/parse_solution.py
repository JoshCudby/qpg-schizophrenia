import logging
import pickle
import argparse

from common.parse_utils import (parse_mqlib_solution, parse_gurobi_solution,
                                 log_graph_breaks, log_paths, log_visits)
from common.logging_utils import setup_logging

log = logging.getLogger("pipeline")


def run(qubo_pkl: str, solution_file: str, solver: str,
        output_file: str, energy_file: str) -> None:
    """Parse a solver output and write haplotype paths and energy to output files."""
    with open(qubo_pkl, 'rb') as f:
        data = pickle.load(f)

    graph  = data["graph"]
    offset = data["offset"]
    T      = data["T"]
    V      = data["V"]
    log.info("Offset: %s, T: %d, V: %d", offset, T, V)

    if solver == "mqlib":
        paths, energy = parse_mqlib_solution(solution_file, T, V, graph, offset)
    elif solver == "gurobi":
        paths, energy = parse_gurobi_solution(solution_file, T, V, graph, offset)
    else:
        raise ValueError(f"Unknown solver '{solver}'; expected 'mqlib' or 'gurobi'")

    with open(output_file, 'w') as f:
        for path in paths:
            for step in path:
                f.write(str(step) + ', ')
            f.write('\n')
            log.info("Path: %s", path)

    with open(energy_file, 'w') as f:
        f.write(f"{energy}\n")

    log.info("Energy: %s", energy)
    log_paths(paths)
    log_graph_breaks(paths, graph)
    log_visits(paths, graph)


def main():
    """Parse a QUBO solver output and write haplotype traversal paths."""
    setup_logging()
    parser = argparse.ArgumentParser(
        description="Parse solver output into haplotype path representations."
    )
    parser.add_argument("qubo",     help="Pickled QUBO data file (.pkl)")
    parser.add_argument("solution", help="Solver output file")
    parser.add_argument("output",        help="Output paths file")
    parser.add_argument("energy_file",   help="Output energy file")
    parser.add_argument("--solver", choices=["mqlib", "gurobi"], required=True,
                        help="Solver that produced the solution file")
    args = parser.parse_args()
    run(args.qubo, args.solution, args.solver, args.output, args.energy_file)


try:
    setup_logging(                                       # type: ignore[name-defined]
        stdout_path=snakemake.log.stdout,               # type: ignore[name-defined]
        stderr_path=snakemake.log.stderr,               # type: ignore[name-defined]
    )
    run(                                                 # type: ignore[name-defined]
        snakemake.input[0],                             # type: ignore[name-defined]
        snakemake.input[1],                             # type: ignore[name-defined]
        snakemake.params[0],                            # type: ignore[name-defined]
        snakemake.output[0],                            # type: ignore[name-defined]
        snakemake.output[1],                            # type: ignore[name-defined]
    )
except NameError:
    main()
