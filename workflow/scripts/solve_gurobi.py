import logging
import gurobipy as gp
from gurobipy import GRB
import numpy as np
import sys
import pickle
import argparse

from common.logging_utils import setup_logging

log = logging.getLogger("pipeline")


def solve_qubo(qubo_matrix: np.ndarray, offset: int, time_limit: int, output_path: str) -> None:
    """Solve a QUBO minimization problem using Gurobi and write the solution.

    The objective value reported is the raw Gurobi objective (before offset
    correction). Stops early when the best objective reaches -offset, which
    corresponds to the globally optimal QUBO energy of zero.

    Writes two lines to output_path: the objective value, then the
    space-separated binary solution vector.
    """
    with gp.Env() as env, gp.Model(env=env) as model:
        variables = model.addMVar(shape=qubo_matrix.shape[0], vtype=GRB.BINARY, name="x")
        model.setObjective(variables @ qubo_matrix @ variables, GRB.MINIMIZE)
        model.Params.BestObjStop = -offset
        model.Params.TimeLimit = time_limit
        model.Params.MIPFocus = 1
        model.optimize()
        with open(output_path, 'w') as f:
            f.write(f'{model.ObjVal}\n')
            f.write(' '.join([str(int(x)) for x in variables.X]))


def load_and_solve(qubo_pkl: str, output_path: str, time_limit: int) -> None:
    """Load a pickled QUBO and solve it, writing the solution to output_path."""
    with open(qubo_pkl, 'rb') as f:
        data = pickle.load(f)
    Q = np.array(data['Q'])
    offset = data['offset']
    T = data['T']
    V = data['V']
    log.info("Offset: %s", offset)
    log.info("T: %d, V: %d", T, V)
    solve_qubo(Q, offset, time_limit, output_path)


def main():
    """Solve a QUBO problem from a pickle file using Gurobi."""
    setup_logging()
    parser = argparse.ArgumentParser(
        description="Solve a QUBO minimization problem using Gurobi."
    )
    parser.add_argument("qubo", help="Pickled QUBO data file (.pkl)")
    parser.add_argument("output", help="Output solution file")
    parser.add_argument("--time-limit", type=int, default=60, metavar="SECONDS",
                        help="Solver time limit in seconds (default: 60)")
    args = parser.parse_args()
    load_and_solve(args.qubo, args.output, args.time_limit)


try:
    setup_logging(                                       # type: ignore[name-defined]
        stdout_path=snakemake.log.stdout,               # type: ignore[name-defined]
        stderr_path=snakemake.log.stderr,               # type: ignore[name-defined]
    )
    load_and_solve(                                      # type: ignore[name-defined]
        snakemake.input[0],                             # type: ignore[name-defined]
        snakemake.output[0],                            # type: ignore[name-defined]
        time_limit=int(snakemake.params[0]),            # type: ignore[name-defined]
    )
except NameError:
    main()
