import numpy as np
import pickle
import sys
import re
import argparse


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
    visit_counts = {node: 0 for node in graph.nodes}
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


def run(qubo_pkl: str, solution_file: str, output_path: str) -> None:
    """Parse a MIQP solver output and write the resulting haplotype paths."""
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

    print(f'MIQP objective (coverage error): {obj_val}')

    with open(output_path, 'w') as f:
        for path in paths:
            for step in path:
                f.write(str(step) + ', ')
            f.write('\n')
            print(path)

    log_paths(paths)
    log_graph_breaks(paths, graph)
    log_visits(paths, graph)


def main():
    """Parse a MIQP arc-flow solver output and write haplotype traversal paths."""
    parser = argparse.ArgumentParser(
        description="Parse MIQP arc-flow solution into haplotype path representations."
    )
    parser.add_argument("qubo_pkl",  help="Pickled QUBO data file (.pkl)")
    parser.add_argument("solution",  help="MIQP solver output file")
    parser.add_argument("output",    help="Output paths file")
    args = parser.parse_args()
    run(args.qubo_pkl, args.solution, args.output)


try:
    sys.stdout = open(snakemake.log.stdout, "w")   # type: ignore[name-defined]
    sys.stderr = open(snakemake.log.stder,  "w")   # type: ignore[name-defined]
    run(                                            # type: ignore[name-defined]
        qubo_pkl=snakemake.input[0],               # type: ignore[name-defined]
        solution_file=snakemake.input[1],          # type: ignore[name-defined]
        output_path=snakemake.output[0],           # type: ignore[name-defined]
    )
except NameError:
    main()
