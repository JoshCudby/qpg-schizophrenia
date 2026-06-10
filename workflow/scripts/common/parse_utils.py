import logging
import re
import networkx as nx
import numpy as np

log = logging.getLogger(__name__)


def _row_to_paths(row: np.ndarray, T: int, V: int,
                   graph: nx.DiGraph) -> list[list[tuple[int, str]]]:
    """Convert a single flat binary solution vector into two haplotype paths."""
    nodes = list(graph.nodes)
    # Re-insert zeros at positions pruned by build_diploid_qubo_matrix (virtual end-node,
    # minus orientation).
    dead = [X * T * (V+1) * 2 + t * (V+1) * 2 + V * 2 + 1
            for X in range(2) for t in range(T)]
    for dk in dead:
        row = np.insert(row, dk, 0)
    sample_array = row.reshape((2, T, V+1, 2))
    paths = []
    for haplotype_array in [sample_array[0], sample_array[1]]:
        nz = np.nonzero(haplotype_array == 1)
        paths.append([
            (
                int(nz[0][i]),
                nodes[nz[1][i] * 2 + nz[2][i]] if nz[1][i] < V else 'end'
            ) for i in range(nz[0].shape[0])
        ])
    return paths


def sample_list_to_paths(sample_list: np.ndarray, T: int, V: int,
                          graph: nx.DiGraph) -> list[list[tuple[int, str]]] | list[list[list[tuple[int, str]]]]:
    """Convert a binary solution array into haplotype traversal paths.

    Restores the missing end_- variables (removed from the QUBO formulation) by
    inserting zeros at the expected positions, then reshapes into a
    (2, T, V+1, 2) tensor representing two haplotype paths.

    1-D input  → list of two paths (one per haplotype).
    2-D input  → list of per-row results, each a list of two paths.
    """
    if sample_list.ndim == 1:
        return _row_to_paths(sample_list, T, V, graph)
    return [_row_to_paths(row, T, V, graph) for row in sample_list]


def parse_mqlib_solution(mqlib_output: str, T: int, V: int,
                          graph: nx.DiGraph, offset: float) -> tuple[list, float]:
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
                           graph: nx.DiGraph, offset: float) -> tuple[list, float]:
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


def log_graph_breaks(paths: list[list[tuple[int, str]]], graph: nx.DiGraph) -> None:
    """Log any consecutive path steps that do not follow a valid graph edge."""
    for idx, path in enumerate(paths):
        for i in range(len(path) - 1):
            if path[i+1][1] != 'end' and (path[i][1], path[i+1][1]) not in graph.edges:
                log.info("Graph step %s in path %d at step %d not in graph edges",
                            (path[i][1], path[i+1][1]), idx, i)


def log_paths(paths: list[list[tuple[int, str]]]) -> None:
    """Log both haplotype paths side-by-side with aligned time and node columns."""
    col_w = max(len(node) for path in paths for _, node in path) + 8
    header = f"{'Path 0':<{col_w}}  Path 1"
    log.info(header)
    log.info('-' * len(header))
    for (t0, n0), (t1, n1) in zip(paths[0], paths[1]):
        left = f't={t0:>3}  {n0}'
        log.info('%s  t=%3d  %s', f'{left:<{col_w}}', t1, n1)


def log_visits(paths: list[list[tuple[int, str]]], graph: nx.DiGraph) -> None:
    """Log expected vs actual node visit counts across both haplotype paths."""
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
    rows = [(node,
             graph.nodes[node + "_+"]["weight"],
             graph.nodes[node + "_+"].get("length", 0),
             combined_visit_counts[node])
            for node in sorted(base_node_names)]
    rows.append(('end', 0, 0, visit_counts['end']))
    col_w = max(len(node) for node, *_ in rows)
    header = f"{'Node':<{col_w}}  {'Expected':>8}  {'Length':>8}  {'Actual':>6}  Match"
    sep    = '-' * len(header)
    log.info(header)
    log.info(sep)
    for node, expected, length, actual in rows:
        match = 'OK' if actual == expected else f'DIFF {actual - expected:+d}'
        log.info('%-*s  %8d  %8d  %6d  %s', col_w, node, expected, length, actual, match)
