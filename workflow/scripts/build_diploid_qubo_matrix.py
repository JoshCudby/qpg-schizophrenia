import numpy as np
from itertools import product
import pickle
import sys
import gfapy
import networkx as nx


def estimate_copy_numbers(gfa: gfapy.Gfa) -> list[int]:
    """Estimate integer copy numbers for each segment from its SC sequence-coverage tag."""
    return [
        int(segment_line.get("SC") / snakemake.params.coverage + 0.65)
        for segment_line in gfa.segments
    ]


def oriented_graph_with_copy_numbers(filename: str) -> nx.DiGraph:
    """Read a GFA into a directed graph with positive and negative oriented nodes.

    Each undirected GFA segment becomes two directed nodes (<name>_+ and <name>_-),
    weighted by estimated copy number from the SC coverage tag. Each GFA edge
    becomes two directed edges (forward and reverse-complement traversal).
    """
    gfa = gfapy.Gfa.from_file(filename, vlevel=0)
    copy_numbers = estimate_copy_numbers(gfa)
    print([(gfa.segments[idx].name, copy_numbers[idx]) for idx in range(len(gfa.segments))])

    graph = nx.DiGraph()
    for index, segment_line in enumerate(gfa.segments):
        graph.add_node(f'{segment_line.name}_+', weight=copy_numbers[index], length=segment_line.LN)
        graph.add_node(f'{segment_line.name}_-', weight=copy_numbers[index], length=segment_line.LN)
    for edge_line in gfa.edges:
        src_seg = edge_line.sid1
        dst_seg = edge_line.sid2
        graph.add_edges_from([
            (f'{src_seg.name}_{src_seg.orient}', f'{dst_seg.name}_{dst_seg.orient}'),
        ])
        src_seg.invert()
        dst_seg.invert()
        graph.add_edges_from([
            (f'{dst_seg.name}_{dst_seg.orient}', f'{src_seg.name}_{src_seg.orient}'),
        ])
    return graph


def qubo_matrix_from_graph(graph: nx.DiGraph) -> tuple[np.ndarray, float, int, int]:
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
    print(nodes)
    for node_name in snakemake.params.diagnostic_nodes:
        print(f'Increasing weight on node {node_name}')
        node_scalings[nodes.index(node_name + '_+') // 2] *= 5

    for i in range(V):
        Q_weight_constraint = np.ones((2, T, 2, 2, T, 2))
        for X, t, sigma in product(range(2), range(T), range(2)):
            Q_weight_constraint[X, t, sigma, X, t, sigma] -= 2 * weights[i]
        Q[:, :, i, :, :, :, i, :] += Q_weight_constraint * weight_penalty * node_scalings[i]
    offset += weight_penalty * np.sum((weights ** 2 * node_scalings))

    Q = Q.reshape((2 * T * (V+1) * 2, 2 * T * (V+1) * 2))
    Q = 0.5 * (Q + Q.T)
    Q = np.delete(Q, [np.ravel_multi_index((t, V, 1), dims=(T, V+1, 2)) for t in range(T)], 0)
    Q = np.delete(Q, [np.ravel_multi_index((t, V, 1), dims=(T, V+1, 2)) for t in range(T)], 1)
    return Q, offset, T, V


sys.stdout = open(snakemake.log[0], "w")
sys.stderr = open(snakemake.log[1], "w")

filepath = snakemake.input[0]

print('Building graph')
oriented_graph = oriented_graph_with_copy_numbers(filepath)
print('Building QUBO data')
Q, offset, T, V = qubo_matrix_from_graph(oriented_graph)

print('Saving data')
to_save = {
    'Q': Q.tolist(),
    'offset': offset,
    'T': T,
    'V': V,
    'graph': oriented_graph
}
print(f'Offset: {offset}')
print(f'T: {T}, V: {V}')
with open(snakemake.output[0], 'wb') as file:
    pickle.dump(to_save, file)

print('Writing to MQLib format')

upper_triangular = np.triu(Q)
nonzero_indices  = np.nonzero(upper_triangular)
nonzero_count    = int(nonzero_indices[0].shape[0])

with open(snakemake.output[1], 'w') as f:
    f.write(f'{Q.shape[0]} {nonzero_count}\n')
    write_buffer = ''
    for i in range(len(nonzero_indices[0])):
        write_buffer += f'{nonzero_indices[0][i] + 1} {nonzero_indices[1][i] + 1} {-Q[nonzero_indices[0][i], nonzero_indices[1][i]]} \n'
        if i % 500 == 0:
            f.write(write_buffer)
            write_buffer = ''
    f.write(write_buffer)
