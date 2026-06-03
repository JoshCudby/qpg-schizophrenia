import logging
import numpy as np
from itertools import product
import sys
import argparse
import networkx as nx
import gurobipy as gp
from gurobipy import GRB

from common.graph_utils import oriented_graph_with_copy_numbers
from common.logging_utils import setup_logging

log = logging.getLogger("pipeline")


def miqp_arc_from_graph(
    graph: nx.DiGraph,
    diagnostic_nodes: list[str],
    reentry_penalty: float = 25.0,
) -> tuple:
    """Build a Gurobi MIQP model for diploid path-finding using an arc-flow formulation.

    Unlike the QUBO formulation (which assigns one node per time step), this
    model assigns one arc (edge) per time step per walk. Flow conservation at
    interior steps ensures each walk traces a valid graph path. Visit counts
    are computed from departing arcs (first T-1 steps) and arriving arcs (last
    step), then the objective minimises the squared difference between visit
    counts and expected copy numbers.

    Variables:
        x[walk, transition, edge]: binary, one per (walk × step × edge).
        visit_counts[node]: integer, total times each node is visited across
            both walks — the quantity compared against copy-number targets.

    Reentry penalty: transitions from the virtual END node back into the graph
    are penalised to discourage fragmented multi-contig paths unless necessary.
    Diagnostic nodes are upweighted 5× in the objective.

    Returns:
        model: configured gp.Model ready to be written or solved.
        offset: constant term in the coverage objective (sum of w_i^2 * scale_i).
        T: number of time steps per walk.
        V: number of graph nodes (excluding the virtual END node).
    """
    nodes = list(graph.nodes)
    V = int(len(nodes) / 2)
    total_weight = int(sum(dict(graph.nodes.data('weight')).values()) / 2)
    T = int((total_weight + 1) / 2)
    END = 2 * V
    N = 2 * V + 1

    # --- Build edge list ---
    edge_set = set()
    for src, dst in graph.edges:
        edge_set.add((nodes.index(src), nodes.index(dst)))
    for k in range(N):
        edge_set.add((k, END))
        edge_set.add((END, k))

    edges = sorted(edge_set)
    E = len(edges)

    B_out = np.zeros((N, E))
    B_in  = np.zeros((N, E))
    for e_idx, (src, dst) in enumerate(edges):
        B_out[src, e_idx] = 1
        B_in[dst,  e_idx] = 1

    # END → non-END edge indices (reentry transitions)
    reentry_idx = [e for e, (src, dst) in enumerate(edges)
                   if src == END and dst != END]

    model = gp.Model()

    x = model.addMVar(shape=(2, T - 1, E), vtype=GRB.BINARY, name="x")

    # Exactly one edge per (walk, transition)
    for X, t in product(range(2), range(T - 1)):
        model.addConstr(x[X, t, :].sum() == 1)

    # Flow conservation at interior steps
    for X in range(2):
        for t in range(1, T - 1):
            model.addConstr(B_in @ x[X, t - 1, :] == B_out @ x[X, t, :])

    # --- Visit counts ---
    weights = np.array([graph.nodes[nodes[2 * i]]["weight"] for i in range(V)])
    node_scalings = np.ones(V, dtype=float)
    for node_name in diagnostic_nodes:
        node_scalings[nodes.index(node_name + '_+') // 2] *= 5

    visit_counts = model.addMVar(shape=V, vtype=GRB.INTEGER, lb=0, ub=2 * T, name="visits")

    for i in range(V):
        dep_idx = [e for e, (src, _) in enumerate(edges) if src in (2 * i, 2 * i + 1)]
        arr_idx = [e for e, (_, dst) in enumerate(edges) if dst in (2 * i, 2 * i + 1)]

        dep_count = x[:, :,     dep_idx].sum() if dep_idx else 0
        arr_count = x[:, T - 2, arr_idx].sum() if arr_idx else 0

        model.addConstr(visit_counts[i] == dep_count + arr_count)

    # --- Objective ---
    # Quadratic term: coverage error
    offset = float(np.dot(node_scalings, weights ** 2))
    model.setMObjective(
        np.diag(node_scalings),
        -2 * node_scalings * weights,
        offset,
        xQ_L=visit_counts,
        xQ_R=visit_counts,
        xc=visit_counts,
        sense=GRB.MINIMIZE,
    )

    # Linear term: penalise END → non-END reentry transitions
    # model.update() flushes setMObjective before we modify Obj attributes,
    # preventing the lazy-update mechanism from dropping one of the two writes.
    if reentry_penalty > 0.0 and reentry_idx:
        model.update()
        x[:, :, reentry_idx].setAttr(
            GRB.Attr.Obj,
            np.full((2, T - 1, len(reentry_idx)), reentry_penalty),
        )

    return model, offset, T, V



def run(gfa_path: str, output_lp: str,
        coverage: float, diagnostic_nodes: list[str]) -> None:
    """Build and save the MIQP from a GFA graph."""
    log.info("Building graph")
    oriented_graph = oriented_graph_with_copy_numbers(gfa_path, coverage)
    log.info("Building MIQP data")
    model, offset, T, V = miqp_arc_from_graph(oriented_graph, diagnostic_nodes)

    log.info("Offset: %s, T: %d, V: %d", offset, T, V)
    log.info("Saving Gurobi model to %s", output_lp)
    model.write(output_lp)


def main():
    """Build a diploid MIQP formulation from a GFA pangenome graph."""
    setup_logging()
    parser = argparse.ArgumentParser(
        description="Construct a MIQP for diploid path-finding from a GFA graph."
    )
    parser.add_argument("gfa",        help="Input GFA file")
    parser.add_argument("output_lp",  help="Output Gurobi model file (.lp)")
    parser.add_argument("--coverage", type=float, required=True,
                        help="Mean sequencing coverage (used for copy-number estimation)")
    parser.add_argument("--diagnostic-nodes", nargs="*", default=[],
                        help="Node names whose visit-count penalty should be upweighted")
    args = parser.parse_args()
    run(args.gfa, args.output_pkl, args.output_lp, args.coverage, args.diagnostic_nodes)



try:
    setup_logging(                                                    # type: ignore[name-defined]
        stdout_path=snakemake.log.stdout,                            # type: ignore[name-defined]
        stderr_path=snakemake.log.stderr,                            # type: ignore[name-defined]
    )
    run(                                                              # type: ignore[name-defined]
        snakemake.input[0],                                          # type: ignore[name-defined]
        snakemake.output[0],                                         # type: ignore[name-defined]
        snakemake.params.coverage,                                   # type: ignore[name-defined]
        snakemake.params.diagnostic_nodes,                           # type: ignore[name-defined]
    )
except NameError:
    main()
