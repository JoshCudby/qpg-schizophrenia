import logging
import numpy as np
import pickle
import argparse

from common.parse_utils import log_graph_breaks, log_paths, log_visits
from common.logging_utils import setup_logging

log = logging.getLogger("pipeline")


def build_edge_list(graph):
    """Reproduce the sorted edge list from build_miqp_arc.py.

    Must stay in sync with build_miqp_arc.py: edges = sorted(edge_set).
    """
    nodes = list(graph.nodes)
    V = len(nodes) // 2
    END = 2 * V
    N = 2 * V + 1

    edge_set = set()
    for src, dst in graph.edges:
        edge_set.add((nodes.index(src), nodes.index(dst)))
    for k in range(N):
        edge_set.add((k, END))
        edge_set.add((END, k))
    return sorted(edge_set)


def miqp_solution_to_paths(solution: np.ndarray, T: int, V: int,
                            graph) -> list[list[tuple[int, str]]]:
    """Convert a flat MIQP arc-flow solution vector to two haplotype paths.

    The solution vector layout (from solve_gurobi_miqp.py) is:
      x variables: 2 * (T-1) * E entries, C-contiguous over (walk, transition, edge)
      visit_count variables: V entries

    Returns a list of two paths, each a list of (time_step, node_name) tuples.
    """
    nodes = list(graph.nodes)
    edges = build_edge_list(graph)
    E = len(edges)
    END = 2 * V

    x_vars = solution[:2 * (T - 1) * E].reshape((2, T - 1, E))

    paths = []
    for X in range(2):
        path_indices = []
        for t in range(T - 1):
            e = int(np.argmax(x_vars[X, t, :]))
            if t == 0:
                path_indices.append(edges[e][0])
            path_indices.append(edges[e][1])

        path = [
            (t, nodes[idx] if idx != END else 'end')
            for t, idx in enumerate(path_indices)
        ]
        paths.append(path)

    return paths


def run(qubo_pkl: str, solution_file: str, output_path: str, energy_file: str) -> None:
    """Parse a MIQP solver output and write haplotype paths and energy to output files."""
    with open(qubo_pkl, 'rb') as f:
        data = pickle.load(f)

    T = data['T']
    V = data['V']
    graph = data['graph']

    with open(solution_file, 'r') as f:
        lines = f.readlines()
    obj_val = float(lines[0])
    solution = np.array([int(x) for x in lines[1].split()])

    paths = miqp_solution_to_paths(solution, T, V, graph)

    log.info("MIQP objective (coverage error): %s", obj_val)

    with open(output_path, 'w') as f:
        for path in paths:
            for step in path:
                f.write(str(step) + ', ')
            f.write('\n')
            log.info("Path: %s", path)

    with open(energy_file, 'w') as f:
        f.write(f"{obj_val}\n")

    log_paths(paths)
    log_graph_breaks(paths, graph)
    log_visits(paths, graph)


def main():
    """Parse a MIQP arc-flow solver output and write haplotype traversal paths."""
    setup_logging()
    parser = argparse.ArgumentParser(
        description="Parse MIQP arc-flow solution into haplotype path representations."
    )
    parser.add_argument("qubo_pkl",  help="Pickled QUBO data file (.pkl)")
    parser.add_argument("solution",  help="MIQP solver output file")
    parser.add_argument("output",       help="Output paths file")
    parser.add_argument("energy_file",  help="Output energy file")
    args = parser.parse_args()
    run(args.qubo_pkl, args.solution, args.output, args.energy_file)


try:
    setup_logging(                                               # type: ignore[name-defined]
        stdout_path=snakemake.log.stdout,                       # type: ignore[name-defined]
        stderr_path=snakemake.log.stderr,                       # type: ignore[name-defined]
    )
    run(                                                         # type: ignore[name-defined]
        qubo_pkl=snakemake.input[0],                            # type: ignore[name-defined]
        solution_file=snakemake.input[1],                       # type: ignore[name-defined]
        output_path=snakemake.output[0],                        # type: ignore[name-defined]
        energy_file=snakemake.output[1],                        # type: ignore[name-defined]
    )
except NameError:
    main()
