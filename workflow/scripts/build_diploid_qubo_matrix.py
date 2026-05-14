import numpy as np
from itertools import product
import pickle
import sys
import gfapy
import networkx as nx


# TODO: more robust copy number estimation?
def estimate_copy_numbers(gfa: gfapy.Gfa):
    "Convert the SC field from a gfa to copy number estimates"
    return [
        int(segment_line.get("SC") / snakemake.params.coverage + 0.65) 
        for segment_line in gfa.segments
    ]


def oriented_graph_with_copy_numbers(filename):
    """Reads a .gfa into an oriented graph, where each node has a positive and negative version.

    Args:
        filename (str): filepath to read.

    Returns:
        nx.Graph: corresponding oriented graph.
    """
    gfa = gfapy.Gfa.from_file(filename, vlevel=0)
    copy_numbers = estimate_copy_numbers(gfa)
    print([(gfa.segments[idx].name, copy_numbers[idx]) for idx in range(len(gfa.segments))])
    
    graph = nx.DiGraph()
    for index, segment_line in enumerate(gfa.segments):
        graph.add_node(f'{segment_line.name}_+', weight=copy_numbers[index], length=segment_line.LN)
        graph.add_node(f'{segment_line.name}_-', weight=copy_numbers[index], length=segment_line.LN)
    for edge_line in gfa.edges:
        v1 = edge_line.sid1
        v2 = edge_line.sid2
        graph.add_edges_from([
            (f'{v1.name}_{v1.orient}', f'{v2.name}_{v2.orient}'),
        ])
        v1.invert()
        v2.invert()
        graph.add_edges_from([
            (f'{v2.name}_{v2.orient}', f'{v1.name}_{v1.orient}'),
        ])
    return graph


def qubo_matrix_from_graph(graph: nx.DiGraph) -> tuple[np.ndarray, float, int, int]:
    """Constructs the QUBO matrix corresponding to a graph. Also returns the offset of the model, the max time and the number of nodes.

    Args:
        graph (nx.DiGraph): the node-weighted graph describing the problem.
        alpha (float, optional): the proportion of extra time allowed to paths over the maximum weight.

    Returns:
        tuple[np.ndarray, float, int, int]: qubo_matrix, offset, T_max, V
    """    
    nodes = list(graph.nodes)
    V = int(len(nodes) / 2)
    total_weight = int(sum(dict(graph.nodes.data('weight')).values()) / 2)
    
    # TODO: increase this by a small amount?
    T = int((total_weight+1) / 2)

    # Penalty Values
    # Chain of 1,2,2,2,2,...,2,1 nodes on, where each is a valid graph traversal to the next link in the chain
    # #Traversals = 2+(T-2)*4+2 for T+1 times, T true traversals
    # #TimeBreaks = T-1
    # Score = -lambda_g * 4*(T-1) + lambda_t * (T-1) + lambda_g * T > (T-1) * (lambda_t - 4*lambda_g)
    # So take lambda_t >= 4 lambda_g to ensure optimal solution
    lambda_t = 200
    lambda_g = 50
    lambda_w = 1

    Q = np.zeros((2, T, V+1, 2, 2, T, V+1, 2))
    offset = 0
    
    # One node at a time constraints
    Q_walk_prime = np.ones((V+1, 2, V+1, 2))
    for i, sigma in product(range(V+1), range(2)):
        Q_walk_prime[i, sigma, i, sigma] = -1
    Q_walk_prime *= lambda_t

    for X, t in product(range(2), range(T)):
        Q[X, t, :, :, X, t, :, :] += Q_walk_prime
    offset += 2 * T * lambda_t    
    
    # Traverse graph edges constraints
    Q_graph_prime = np.zeros((V+1, 2, V+1, 2))
    for (node1, node2) in graph.edges:
        node1idx = nodes.index(node1)
        i, sigma = node1idx // 2, node1idx % 2
        node2idx = nodes.index(node2)
        j, tau = node2idx // 2, node2idx % 2
        Q_graph_prime[i, sigma, j, tau] = -1
    Q_graph_prime[:, :, V, 0] = -1
    # Allow for multiple contigs by only having a small penalty for leaving the end node.
    Q_graph_prime[V, 0, :, :] = -0.5
    
    Q_graph_prime *= lambda_g

    for X, t in product(range(2), range(T - 1)):
        Q[X, t, :, :, X, t + 1, :, :] += Q_graph_prime
    offset += 2 * (T-1) * lambda_g
                
    # Number of visits constraints
    weights = np.array([graph.nodes[nodes[2 * i]]["weight"] for i in range(V)])
    # term_scalings = np.array([int(np.log2(graph.nodes[nodes[2 * i]]["length"]+1)) for i in range(V)])
    # term_scalings = term_scalings * V / np.sum(term_scalings) 
    term_scalings = np.array([1] * V)
    # Weight the diagnostic nodes more strongly
    print(nodes)
    for node_name in snakemake.params.diagnostic_nodes:
        print(f'Increasing weight on node {node_name}')
        term_scalings[nodes.index(node_name + '_+') // 2] *= 5
    
    for i in range(V):
        Q_weight_prime = np.ones((2, T, 2, 2, T, 2))
        for X, t, sigma in product(range(2), range(T), range(2)):
            Q_weight_prime[X, t, sigma, X, t, sigma] -= 2 * weights[i]
        Q[:, :, i, :, :, :, i, :] += Q_weight_prime * lambda_w * term_scalings[i]
    offset += lambda_w * np.sum((weights ** 2 * term_scalings))
        
    Q = Q.reshape((2 * T * (V+1) * 2, 2 * T * (V+1) * 2))
    Q = 0.5 * (Q + Q.T) 
    Q = np.delete(Q, [np.ravel_multi_index((t, V, 1), dims=(T, V+1, 2)) for t in range(T)], 0)
    Q = np.delete(Q, [np.ravel_multi_index((t, V, 1), dims=(T, V+1, 2)) for t in range(T)], 1)
    return Q, offset, T, V


sys.stdout = open(snakemake.log[0], "w")
sys.stderr = open(snakemake.log[1], "w")
print('Starting build_diploid_qubo_matrix.py')
sys.stderr.write('Starting build_diploid_qubo_matrix.py')

filepath = snakemake.input[0]

# copy_numbers = estimate_copy_numbers(filepath)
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

ut_qubo_matrix = np.triu(Q)
non_zero = np.nonzero(ut_qubo_matrix)
non_zero_count = int(non_zero[0].shape[0])

with open(snakemake.output[1], 'w') as f:
    f.write(f'{Q.shape[0]} {non_zero_count}\n')
    to_write = ''
    for i in range(len(non_zero[0])):
        to_write += f'{non_zero[0][i] + 1} {non_zero[1][i] + 1} {-Q[non_zero[0][i], non_zero[1][i]]} \n'
        if i % 500 == 0:
            f.write(to_write)
            to_write = ''

    f.write(to_write)
