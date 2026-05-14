import numpy as np
import pickle
import sys
import re

sys.stdout = open(snakemake.log[0], "w")
sys.stderr = open(snakemake.log[1], "w")
print('Starting parse_solution.py')

def sample_list_to_paths(sample_list: np.ndarray) -> list[list[tuple[int, str]]]:
    for idx in [t * (V + 1) * 2 + V * 2 + 1 for t in range(T)]:
        sample_list = np.insert(sample_list, idx, 0)
    sample_array = sample_list.reshape((2, T, V+1, 2))
    paths_raw = [sample_array[0, :, :, :], sample_array[1, :, :, :]]
    paths = []
    for path in paths_raw:
        nz = np.nonzero(path == 1)
        nodes = list(graph.nodes)
        paths.append([
            (
                int(nz[0][i]), 
                nodes[nz[1][i] * 2 + nz[2][i]] if nz[1][i] < V else 'end'
            )  for i in range(nz[0].shape[0])
        ])
    return paths


def parse_mqlib_solution(mqlib_output):
    with open(mqlib_output, 'r') as f:
        out = f.readlines()
    solution = out[3].split()
    solution = np.array([int(x) for x in solution])
    solution_energy = float(out[0].split(',')[3])
    energy = offset - solution_energy
    return sample_list_to_paths(solution), energy


def parse_gurobi_solution(gurobi_output):
    with open(gurobi_output, 'r') as f:
        out = f.readlines()
    solution = out[1].split()
    solution = np.array([int(x) for x in solution])
    obj_val = float(out[0])
    energy = offset + obj_val
    return sample_list_to_paths(solution), energy


def log_graph_breaks(paths):
    for idx, path in enumerate(paths):
        for i in range(len(path) - 1):
            if path[i+1][1] != 'end' and (path[i][1], path[i+1][1]) not in graph.edges:
                print(f'Graph step {(path[i][1], path[i+1][1])} in path {idx} at step {i} not in graph edges')


def log_paths(paths):
    col_w = max(len(node) for path in paths for _, node in path) + 8
    header = f"{'Path 0':<{col_w}}  Path 1"
    print(header)
    print('-' * len(header))
    for (t0, n0), (t1, n1) in zip(paths[0], paths[1]):
        left = f't={t0:>3}  {n0}'
        print(f'{left:<{col_w}}  t={t1:>3}  {n1}')


def log_visits(paths):
    node_dict = {node: 0 for node in list(graph.nodes)}
    node_dict['end'] = 0
    for path in paths:
        for step in path:
            node_dict[step[1]] += 1
    node_names = set(sorted([re.match(r'([a-zA-Z0-9]+)_[+-]', node).group(1) for node in list(graph.nodes)]))
    combined_node_dict = {node: node_dict[node + '_+'] + node_dict[node + '_-'] for node in node_names}
    print('Node &\tExpected &\tActual\\\\')
    for node in sorted(list(node_names)):
        print(f'{node} &\t{graph.nodes[node + "_+"]["weight"]} &\t{combined_node_dict[node]}\\\\')
    print(f'end &\t0 &\t {node_dict["end"]}')


with open(snakemake.input[0], 'rb') as f:
    data = pickle.load(f)
    
graph = data["graph"]
offset = data["offset"]
T = data["T"]
V = data["V"]
print(offset, T, V)

if snakemake.params[0] == "mqlib":
    paths, energy = parse_mqlib_solution(snakemake.input[1])
elif snakemake.params[0] == "gurobi":
    paths, energy = parse_gurobi_solution(snakemake.input[1])
else:
    raise Exception('Unknown solver')


with open(snakemake.output[0], 'w') as f:    
    for path in paths:
        for step in path:
            f.write(str(step) + ', ')
        f.write('\n')
        print(path)
    

print(f'Energy: {energy}\n')
log_paths(paths)   
log_graph_breaks(paths)
log_visits(paths)

        
        