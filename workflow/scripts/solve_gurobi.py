import gurobipy as gp
from gurobipy import GRB
import numpy as np
import sys
import pickle

sys.stdout = open(snakemake.log[0], "w")
sys.stderr = open(snakemake.log[1], "w")
print('Starting solve_gurobi.py')

def gurobi_sample_qubo(qubo_matrix: np.ndarray, offset: int, time_limit: int):
    with gp.Env() as env, gp.Model(env=env) as model:
        model_vars = model.addMVar(shape=qubo_matrix.shape[0], vtype=GRB.BINARY, name="x")
        model.setObjective(model_vars @ qubo_matrix @ model_vars, GRB.MINIMIZE)
        model.Params.BestObjStop = - offset
        model.addConstr(model_vars @ qubo_matrix @ model_vars >= - offset)
        model.Params.TimeLimit = time_limit
        model.Params.MIPFocus = 1
        model.Params.Cuts = 0
        model.optimize()
        with open(snakemake.output[0], 'w') as f:    
            f.write(f'{model.ObjVal}\n')
            f.write(' '.join([str(int(x)) for x in model_vars.X]) )
            
            
with open(snakemake.input[0], 'rb') as f:
    data = pickle.load(f)

Q = np.array(data['Q'])    
offset = data['offset']
T = data['T']
V = data['V']

print(f'Offset: {offset}')
print(f'T: {T}')
print(f'V: {V}')

gurobi_sample_qubo(Q, offset, time_limit=int(snakemake.params[0]))