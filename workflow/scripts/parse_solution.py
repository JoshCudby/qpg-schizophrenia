import numpy as np
import pickle
import sys
import re
import argparse


def sample_list_to_paths(sample_list: np.ndarray, T: int, V: int,
                          graph) -> list[list[tuple[int, str]]]:
    """Convert a flat binary solution array into two time-indexed traversal paths.

    Restores the missing end_- variable (removed from the QUBO formulation) by
    inserting zeros at the expected positions, then reshapes into a
    (2, T, V+1, 2) tensor representing two haplotype paths.

    Returns a list of two paths, each a list of (time_step, node_name) tuples.
    """
    for idx in [t * (V + 1) * 2 + V * 2 + 1 for t in range(T)]:
        sample_list = np.insert(sample_list, idx, 0)
    sample_array = sample_list.reshape((2, T, V+1, 2))
    paths = []
    for haplotype_array in [sample_array[0], sample_array[1]]:
        nonzero_indices = np.nonzero(haplotype_array == 1)
        nodes = list(graph.nodes)
        paths.append([
            (
                int(nonzero_indices[0][i]),
                nodes[nonzero_indices[1][i] * 2 + nonzero_indices[2][i]] if nonzero_indices[1][i] < V else 'end'
            ) for i in range(nonzero_indices[0].shape[0])
        ])
    return paths


def parse_mqlib_solution(mqlib_output: str, T: int, V: int,
                          graph, offset: float) -> tuple[list, float]:
    """Parse an MQLib solver output file into paths and solution energy.

    Returns the two haplotype traversal paths and the total QUBO energy
    (MQLib objective shifted by the formulation offset).
    """
    with open(mqlib_output, 'r') as f:
        lines = f.readlines()
    solution = np.array([int(x) for x in lines[3].split()])
    solution_energy = float(lines[0].split(',')[3])
    energy = offset - solution_energy
    return sample_list_to_paths(solution, T, V, graph), energy


def parse_gurobi_solution(gurobi_output: str, T: int, V: int,
                           graph, offset: float) -> tuple[list, float]:
    """Parse a Gurobi solver output file into paths and solution energy.

    Returns the two haplotype traversal paths and the total QUBO energy
    (Gurobi objective value shifted by the formulation offset).
    """
    with open(gurobi_output, 'r') as f:
        lines = f.readlines()
    solution = np.array([int(x) for x in lines[1].split()])
    obj_val = float(lines[0])
    energy = offset + obj_val
    return sample_list_to_paths(solution, T, V, graph), energy


def log_graph_breaks(paths: list[list[tuple[int, str]]], graph) -> None:
    """Print any consecutive path steps that do not follow a valid graph edge."""
    for idx, path in enumerate(paths):
        for i in range(len(path) - 1):
            if path[i+1][1] != 'end' and (path[i][1], path[i+1][1]) not in graph.edges:
                print(f'Graph step {(path[i][1], path[i+1][1])} in path {idx} at step {i} not in graph edges')


def log_paths(paths: list[list[tuple[int, str]]]) -> None:
    """Print both haplotype paths side-by-side with aligned time and node columns."""
    col_w = max(len(node) for path in paths for _, node in path) + 8
    header = f"{'Path 0':<{col_w}}  Path 1"
    print(header)
    print('-' * len(header))
    for (t0, n0), (t1, n1) in zip(paths[0], paths[1]):
        left = f't={t0:>3}  {n0}'
        print(f'{left:<{col_w}}  t={t1:>3}  {n1}')


def log_visits(paths: list[list[tuple[int, str]]], graph) -> None:
    """Print expected vs actual node visit counts across both haplotype paths."""
    visit_counts = {node: 0 for node in list(graph.nodes)}
    visit_counts['end'] = 0
    for path in paths:
        for _, node in path:
            visit_counts[node] += 1
    base_node_names = set(
        re.match(r'([a-zA-Z0-9]+)_[+-]', node).group(1) for node in graph.nodes
    )
    combined_visit_counts = {
        node: visit_counts[node + '_+'] + visit_counts[node + '_-']
        for node in base_node_names
    }
    print('Node &\tExpected &\tActual\\\\')
    for node in sorted(base_node_names):
        print(f'{node} &\t{graph.nodes[node + "_+"]["weight"]} &\t{combined_visit_counts[node]}\\\\')
    print(f'end &\t0 &\t {visit_counts["end"]}')


def run(qubo_pkl: str, solution_file: str, solver: str, output_file: str) -> None:
    """Parse a solver output and write the resulting haplotype paths to output_file."""
    with open(qubo_pkl, 'rb') as f:
        data = pickle.load(f)

    graph  = data["graph"]
    offset = data["offset"]
    T      = data["T"]
    V      = data["V"]
    print(offset, T, V)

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
            print(path)

    print(f'Energy: {energy}\n')
    log_paths(paths)
    log_graph_breaks(paths, graph)
    log_visits(paths, graph)


def main():
    """Parse a QUBO solver output and write haplotype traversal paths."""
    parser = argparse.ArgumentParser(
        description="Parse solver output into haplotype path representations."
    )
    parser.add_argument("qubo",     help="Pickled QUBO data file (.pkl)")
    parser.add_argument("solution", help="Solver output file")
    parser.add_argument("output",   help="Output paths file")
    parser.add_argument("--solver", choices=["mqlib", "gurobi"], required=True,
                        help="Solver that produced the solution file")
    args = parser.parse_args()
    run(args.qubo, args.solution, args.solver, args.output)


try:
    sys.stdout = open(snakemake.log[0], "w")   # type: ignore[name-defined]
    sys.stderr = open(snakemake.log[1], "w")   # type: ignore[name-defined]
    run(                                        # type: ignore[name-defined]
        snakemake.input[0],                    # type: ignore[name-defined]
        snakemake.input[1],                    # type: ignore[name-defined]
        snakemake.params[0],                   # type: ignore[name-defined]
        snakemake.output[0],                   # type: ignore[name-defined]
    )
except NameError:
    main()
