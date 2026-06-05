import argparse
import json
import logging
import sys
from itertools import product

import numpy as np
import networkx as nx

from common.graph_utils import oriented_graph_with_copy_numbers
from common.logging_utils import setup_logging

log = logging.getLogger("pipeline")


def build_qubo_components(
    graph: nx.DiGraph,
    diagnostic_nodes: list[str],
) -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray, np.ndarray, np.ndarray, np.ndarray, dict, int, int]:
    """Build the three unscaled QUBO constraint matrices for diploid path-finding.

    Returns the raw matrices before penalty coefficients are applied, so the
    caller can explore different penalty weightings. Each matrix has the same
    shape as the final Q in build_diploid_qubo_matrix.py (after reshaping,
    symmetrisation, and pruning of the unused virtual-node orientation).

    Returns:
        Q_time:   traversal constraint — one node active per haplotype per step.
        Q_graph:  topology constraint — consecutive steps follow a valid edge.
        Q_weight: copy-number constraint — total visits match expected weights.
                  Diagnostic nodes are upweighted (×5) here as they affect the
                  structural weight, not the penalty scaling.
        A_time:   linear equality form of the traversal constraint, shape
                  (2*T, 2*T*(2*V+1)). Each row encodes sum_{i,s} x_{X,t,i,s} = 1
                  for a specific (X, t) pair. Row ordering is X-major: row = X*T+t.
                  Column ordering matches the pruned variable space (virtual-node
                  reverse orientation removed), consistent with the Q matrices.
        b_time:   right-hand side for A_time — a vector of ones, shape (2*T,).
        A_graph:  stacked quadratic hard constraints for valid edge traversal,
                  shape (2*(T-1), 2*T*(2*V+1), 2*T*(2*V+1)). Each slice
                  A_graph[k] encodes x^T A_k x = 1, asserting that exactly one
                  valid edge is traversed at some transition t->t+1 for some
                  haplotype X. Valid transitions are: graph edges, any->(V,0),
                  and (V,0)->any (end node connects bidirectionally to all nodes).
                  Both matrix dimensions use the pruned variable space.
        b_graph:  right-hand side — a vector of ones, shape (2*(T-1),).
        offsets:  dict with keys 'time', 'graph', 'weight' — the constant energy
                  terms absorbed into each component.
        T:        number of time steps per path.
        V:        number of graph nodes (excluding the virtual end node).
    """
    nodes = list(graph.nodes)
    V = int(len(nodes) / 2)
    total_weight = int(sum(dict(graph.nodes.data("weight")).values()) / 2)
    T = int((total_weight + 1)*1.1 / 2)

    # Indices of the unused virtual-node reverse-orientation variables (V, sigma=1).
    # Shared by _finalise (Q matrices) and the A-matrix pruning below.
    del_idx = [np.ravel_multi_index((X, t, V, 1), dims=(2, T, V+1, 2))
               for X in range(2) for t in range(T)]

    def _finalise(Q_raw: np.ndarray) -> np.ndarray:
        """Reshape, symmetrise, and prune unused virtual-node orientation."""
        Q = Q_raw.reshape((2 * T * (V + 1) * 2, 2 * T * (V + 1) * 2))
        Q = 0.5 * (Q + Q.T)
        Q = np.delete(Q, del_idx, 0)
        Q = np.delete(Q, del_idx, 1)
        return Q

    # ------------------------------------------------------------------ #
    # Time constraint: one node active per haplotype per time step         #
    # Derives from: sum_{X,t} (sum_{i,s} x_{X,t,i,s} - 1)^2              #
    # ------------------------------------------------------------------ #
    Q_time_raw = np.zeros((2, T, V + 1, 2, 2, T, V + 1, 2))
    local = np.ones((V + 1, 2, V + 1, 2))
    for i, sigma in product(range(V + 1), range(2)):
        local[i, sigma, i, sigma] = -1
    for X, t in product(range(2), range(T)):
        Q_time_raw[X, t, :, :, X, t, :, :] += local
    offset_time = 2 * T  # one constant per (X, t) from expanding the square
    
    # ------------------------------------------------------------------ #
    # Linear equality form of the time constraint: Ax = b                 #
    # A[X, t, X', t', i, s] = 1 iff X'==X and t'==t (else 0)            #
    # Reshaped: A has shape (2*T, 2*T*(V+1)*2), b is a vector of ones    #
    # ------------------------------------------------------------------ #
    A_time_linear = np.zeros((2, T, 2, T, V + 1, 2))
    for X, t in product(range(2), range(T)):
        A_time_linear[X, t, X, t, :, :] = 1
    A_time = A_time_linear.reshape(2 * T, 2 * T * (V + 1) * 2)
    A_time = np.delete(A_time, del_idx, axis=1)
    b_time = np.ones(2 * T)

    # ------------------------------------------------------------------ #
    # Graph constraint: consecutive steps traverse a valid edge            #
    # ------------------------------------------------------------------ #
    Q_graph_raw = np.zeros((2, T, V + 1, 2, 2, T, V + 1, 2))
    local = np.zeros((V + 1, 2, V + 1, 2))
    for node1, node2 in graph.edges:
        i, sigma = nodes.index(node1) // 2, nodes.index(node1) % 2
        j, tau   = nodes.index(node2) // 2, nodes.index(node2) % 2
        local[i, sigma, j, tau] = -1
    local[:, :, V, 0] = -1        # any node may transition to the end node
    local[V, 0, :, :] = -0.8      # reduced penalty for leaving end node
    for X, t in product(range(2), range(T - 1)):
        Q_graph_raw[X, t, :, :, X, t + 1, :, :] += local
    offset_graph = 2 * (T - 1)    # one constant per (X, t) transition

    # ------------------------------------------------------------------ #
    # Quadratic hard graph constraint: x^T A_{X,t} x = 1                 #
    # For each (X, t), asserts exactly one valid edge is traversed at     #
    # transition t -> t+1. "end" node (V,0) connects to/from all nodes.  #
    # Stacked: shape (2, T-1, 2, T, V+1, 2, 2, T, V+1, 2)               #
    # ------------------------------------------------------------------ #
    valid_transitions = np.zeros((V + 1, 2, V + 1, 2))
    for node1, node2 in graph.edges:
        i, sigma = nodes.index(node1) // 2, nodes.index(node1) % 2
        j, tau   = nodes.index(node2) // 2, nodes.index(node2) % 2
        valid_transitions[i, sigma, j, tau] = 1
    valid_transitions[:, :, V, 0] = 1   # any node -> end
    valid_transitions[V, 0, :, :] = 1   # end -> any node

    A_graph = np.zeros((2, T - 1, 2, T, V + 1, 2, 2, T, V + 1, 2))
    for X, t in product(range(2), range(T - 1)):
        A_graph[X, t, X, t, :, :, X, t + 1, :, :] = valid_transitions
    A_graph = A_graph.reshape(-1, 2*T*(V+1)*2, 2*T*(V+1)*2)
    A_graph = np.delete(A_graph, del_idx, axis=1)
    A_graph = np.delete(A_graph, del_idx, axis=2)
    b_graph = np.ones(2 * (T - 1))

    # ------------------------------------------------------------------ #
    # Weight constraint: visit counts match expected copy numbers          #
    # Derives from: sum_i (sum_{X,t,s} x_{X,t,i,s} - weight_i)^2         #
    # Diagnostic nodes are upweighted by ×5.                              #
    # ------------------------------------------------------------------ #
    weights = np.array([graph.nodes[nodes[2 * i]]["weight"] for i in range(V)])
    node_scalings = np.ones(V)
    for name in diagnostic_nodes:
        node_scalings[nodes.index(name + "_+") // 2] *= 5

    Q_weight_raw = np.zeros((2, T, V + 1, 2, 2, T, V + 1, 2))
    for i in range(V):
        local = np.ones((2, T, 2, 2, T, 2))
        for X, t, sigma in product(range(2), range(T), range(2)):
            local[X, t, sigma, X, t, sigma] -= 2 * weights[i]
        Q_weight_raw[:, :, i, :, :, :, i, :] += local * node_scalings[i]
    offset_weight = float(np.sum(weights ** 2 * node_scalings))

    return (
        _finalise(Q_time_raw),
        _finalise(Q_graph_raw),
        _finalise(Q_weight_raw),
        A_time,
        b_time,
        A_graph,
        b_graph,
        {"time": offset_time, "graph": offset_graph, "weight": offset_weight},
        T,
        V,
    )


def run(gfa_path: str, output_npz: str, output_json: str,
        coverage: float, diagnostic_nodes: list[str]) -> None:
    log.info("Building graph")
    graph = oriented_graph_with_copy_numbers(gfa_path, coverage)
    log.info("Building QUBO components")
    Q_time, Q_graph, Q_weight, A_time, b_time, A_graph, b_graph, offsets, T, V = build_qubo_components(graph, diagnostic_nodes)
    log.info("T: %d, V: %d", T, V)
    log.info("Offsets: %s", offsets)
    log.info("Q shape: %s, A_time shape: %s, A_graph shape: %s", Q_time.shape, A_time.shape, A_graph.shape)

    np.savez_compressed(
        output_npz,
        Q_time=Q_time, Q_graph=Q_graph, Q_weight=Q_weight,
        A_time=A_time, b_time=b_time,
        A_graph=A_graph, b_graph=b_graph,
    )
    log.info("Arrays saved to %s", output_npz)

    with open(output_json, "w") as fh:
        json.dump({"T": T, "V": V, "offsets": offsets,
                   "graph": nx.node_link_data(graph)}, fh)
    log.info("Metadata saved to %s", output_json)


def main() -> None:
    setup_logging()
    parser = argparse.ArgumentParser(
        description="Build unscaled QUBO component matrices for diploid path-finding."
    )
    parser.add_argument("gfa",         help="Input GFA file")
    parser.add_argument("output_npz",  help="Output arrays file (.npz)")
    parser.add_argument("output_json", help="Output metadata file (.json)")
    parser.add_argument("--coverage", type=float, required=True,
                        help="Per-haplotype sequencing coverage (for copy-number estimation)")
    parser.add_argument("--diagnostic-nodes", nargs="*", default=[],
                        help="Node names to upweight (×5) in the weight constraint")
    args = parser.parse_args()
    run(args.gfa, args.output_npz, args.output_json, args.coverage, args.diagnostic_nodes)


try:
    setup_logging(                                                     # type: ignore[name-defined]
        stdout_path=snakemake.log.stdout,                             # type: ignore[name-defined]
        stderr_path=snakemake.log.stderr,                             # type: ignore[name-defined]
    )
    run(                                                               # type: ignore[name-defined]
        snakemake.input[0],                                            # type: ignore[name-defined]
        snakemake.output[0],                                           # type: ignore[name-defined]
        snakemake.output[1],                                           # type: ignore[name-defined]
        snakemake.params.coverage,                                     # type: ignore[name-defined]
        snakemake.params.diagnostic_nodes,                             # type: ignore[name-defined]
    )
except NameError:
    main()
