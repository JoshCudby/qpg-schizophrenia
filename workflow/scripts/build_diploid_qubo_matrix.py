import logging
import numpy as np
from itertools import product
import pickle
import sys
import argparse
import networkx as nx

from common.graph_utils import oriented_graph_with_copy_numbers
from common.logging_utils import setup_logging

log = logging.getLogger("pipeline")


def qubo_matrix_from_graph(graph: nx.DiGraph,
                            diagnostic_nodes: list[str]) -> tuple[np.ndarray, float, int, int]:
    """Construct the QUBO matrix for a diploid path-finding problem on a node-weighted graph.

    The formulation encodes two simultaneous paths (haplotypes) through the graph
    over T time steps, with three penalty terms:

      traversal_penalty: enforces exactly one node active per haplotype per time step.
      graph_penalty: enforces that consecutive time steps follow a valid graph edge.
      weight_penalty: penalises deviation of total node visits from expected copy numbers.

    Penalty values are chosen so traversal_penalty >= 4 * graph_penalty, ensuring the
    optimal solution always satisfies the one-node-per-step constraint.

    The virtual 'end' node (index V) allows paths to terminate early to support
    multi-contig assemblies; leaving the end node has a reduced penalty (0.5x).

    Returns:
        Q: the upper-triangularised QUBO matrix.
        offset: constant energy term absorbed into the matrix formulation.
        T: number of time steps per path (= ceil(total_haploid_copy_number / 2)).
        V: number of graph nodes (excluding the virtual end node).
    """
    nodes = list(graph.nodes)
    V = int(len(nodes) / 2)
    total_weight = int(sum(dict(graph.nodes.data('weight')).values()) / 2)
    T = int((total_weight + 1) / 2)

    traversal_penalty = 200
    graph_penalty     = 50
    weight_penalty    = 1

    Q = np.zeros((2, T, V+1, 2, 2, T, V+1, 2))
    offset = 0

    # One node at a time: sum_{X,t} (sum_{i,s} x_{X,t,i,s} - 1)^2
    Q_time_constraint = np.ones((V+1, 2, V+1, 2))
    for i, sigma in product(range(V+1), range(2)):
        Q_time_constraint[i, sigma, i, sigma] = -1
    Q_time_constraint *= traversal_penalty

    for X, t in product(range(2), range(T)):
        Q[X, t, :, :, X, t, :, :] += Q_time_constraint
    offset += 2 * T * traversal_penalty

    # Follow valid edges: penalise transitions not in the graph
    Q_graph_constraint = np.zeros((V+1, 2, V+1, 2))
    for (node1, node2) in graph.edges:
        node1idx = nodes.index(node1)
        i, sigma = node1idx // 2, node1idx % 2
        node2idx = nodes.index(node2)
        j, tau = node2idx // 2, node2idx % 2
        Q_graph_constraint[i, sigma, j, tau] = -1
    Q_graph_constraint[:, :, V, 0] = -1
    # Reduced penalty for leaving the end node to allow multi-contig paths
    Q_graph_constraint[V, 0, :, :] = -0.5

    Q_graph_constraint *= graph_penalty

    for X, t in product(range(2), range(T - 1)):
        Q[X, t, :, :, X, t + 1, :, :] += Q_graph_constraint
    offset += 2 * (T-1) * graph_penalty

    # Visit counts match expected copy numbers
    weights = np.array([graph.nodes[nodes[2 * i]]["weight"] for i in range(V)])
    node_scalings = np.array([1] * V)
    for node_name in diagnostic_nodes:
        log.info("Increasing weight on node %s", node_name)
        node_scalings[nodes.index(node_name + '_+') // 2] *= 5

    for i in range(V):
        Q_weight_constraint = np.ones((2, T, 2, 2, T, 2))
        for X, t, sigma in product(range(2), range(T), range(2)):
            Q_weight_constraint[X, t, sigma, X, t, sigma] -= 2 * weights[i]
        Q[:, :, i, :, :, :, i, :] += Q_weight_constraint * weight_penalty * node_scalings[i]
    offset += weight_penalty * np.sum((weights ** 2 * node_scalings))

    Q = Q.reshape((2 * T * (V+1) * 2, 2 * T * (V+1) * 2))
    Q = 0.5 * (Q + Q.T)
    del_idx = [np.ravel_multi_index((X, t, V, 1), dims=(2, T, V+1, 2))
               for X in range(2) for t in range(T)]
    Q = np.delete(Q, del_idx, 0)
    Q = np.delete(Q, del_idx, 1)
    return Q, offset, T, V


def run(gfa_path: str, output_pkl: str, output_mqlib: str,
        coverage: float, diagnostic_nodes: list[str]) -> None:
    """Build and save the QUBO matrix from a GFA graph."""
    log.info("Building graph")
    oriented_graph = oriented_graph_with_copy_numbers(gfa_path, coverage)
    log.info("Building QUBO data")
    Q, offset, T, V = qubo_matrix_from_graph(oriented_graph, diagnostic_nodes)

    log.info("Saving data")
    to_save = {
        'Q': Q.tolist(),
        'offset': offset,
        'T': T,
        'V': V,
        'graph': oriented_graph
    }
    log.info("Offset: %s, T: %d, V: %d", offset, T, V)
    with open(output_pkl, 'wb') as file:
        pickle.dump(to_save, file)

    log.info("Writing to MQLib format")
    upper_triangular = np.triu(Q)
    nonzero_indices  = np.nonzero(upper_triangular)
    nonzero_count    = int(nonzero_indices[0].shape[0])

    with open(output_mqlib, 'w') as f:
        f.write(f'{Q.shape[0]} {nonzero_count}\n')
        write_buffer = ''
        for i in range(len(nonzero_indices[0])):
            write_buffer += f'{nonzero_indices[0][i] + 1} {nonzero_indices[1][i] + 1} {-Q[nonzero_indices[0][i], nonzero_indices[1][i]]} \n'
            if i % 500 == 0:
                f.write(write_buffer)
                write_buffer = ''
        f.write(write_buffer)


def main():
    """Build a diploid QUBO matrix from a GFA pangenome graph."""
    setup_logging()
    parser = argparse.ArgumentParser(
        description="Construct a QUBO matrix for diploid path-finding from a GFA graph."
    )
    parser.add_argument("gfa",          help="Input GFA file")
    parser.add_argument("output_pkl",   help="Output pickle file (.pkl)")
    parser.add_argument("output_mqlib", help="Output MQLib text file")
    parser.add_argument("--coverage", type=float, required=True,
                        help="Mean sequencing coverage (used for copy-number estimation)")
    parser.add_argument("--diagnostic-nodes", nargs="*", default=[],
                        help="Node names whose visit-count penalty should be upweighted")
    args = parser.parse_args()
    run(args.gfa, args.output_pkl, args.output_mqlib, args.coverage, args.diagnostic_nodes)


try:
    setup_logging(                                                    # type: ignore[name-defined]
        stdout_path=snakemake.log.stdout,                            # type: ignore[name-defined]
        stderr_path=snakemake.log.stderr,                            # type: ignore[name-defined]
    )
    run(                                                              # type: ignore[name-defined]
        snakemake.input[0],                                          # type: ignore[name-defined]
        snakemake.output[0],                                         # type: ignore[name-defined]
        snakemake.output[1],                                         # type: ignore[name-defined]
        snakemake.params.coverage,                                   # type: ignore[name-defined]
        snakemake.params.diagnostic_nodes,                           # type: ignore[name-defined]
    )
except NameError:
    main()
