import gurobipy as gp
from gurobipy import GRB
import numpy as np
import sys
import pickle

sys.stdout = open(snakemake.log[0], "w")
sys.stderr = open(snakemake.log[1], "w")


def solve_qubo(qubo_matrix: np.ndarray, offset: int, time_limit: int) -> None:
    """Solve a QUBO minimization problem using Gurobi and write the solution.

    The objective value reported is the raw Gurobi objective (before offset
    correction). Stops early when the best objective reaches -offset, which
    corresponds to the globally optimal QUBO energy of zero.

    Writes two lines to snakemake.output[0]: the objective value, then the
    space-separated binary solution vector.
    """
    with gp.Env() as env, gp.Model(env=env) as model:
        variables = model.addMVar(shape=qubo_matrix.shape[0], vtype=GRB.BINARY, name="x")
        model.setObjective(variables @ qubo_matrix @ variables, GRB.MINIMIZE)
        model.Params.BestObjStop = -offset
        model.Params.TimeLimit = time_limit
        model.Params.MIPFocus = 1
        model.optimize()
        with open(snakemake.output[0], 'w') as f:
            f.write(f'{model.ObjVal}\n')
            f.write(' '.join([str(int(x)) for x in variables.X]))


with open(snakemake.input[0], 'rb') as f:
    data = pickle.load(f)

Q = np.array(data['Q'])
offset = data['offset']
T = data['T']
V = data['V']

print(f'Offset: {offset}')
print(f'T: {T}')
print(f'V: {V}')

solve_qubo(Q, offset, time_limit=int(snakemake.params[0]))
