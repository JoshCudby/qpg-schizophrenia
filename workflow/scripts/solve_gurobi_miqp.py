import gurobipy as gp
import sys
import argparse


def solve_miqp(miqp_path: str, time_limit: int, output_path: str) -> None:
    """Solve a QUBO minimization problem using Gurobi and write the solution.

    The objective value reported is the raw Gurobi objective (before offset
    correction). Stops early when the best objective reaches -offset, which
    corresponds to the globally optimal QUBO energy of zero.

    Writes two lines to output_path: the objective value, then the
    space-separated binary solution vector.
    """
    with gp.Env() as env:
        with gp.read(miqp_path, env=env) as model:
            model.Params.TimeLimit = time_limit
            model.Params.MIPFocus = 1
            model.Params.BestObjStop = 0
            model.optimize()

            if model.SolCount == 0:
                raise RuntimeError("Gurobi found no feasible solution within the time limit")

            with open(output_path, 'w') as f:
                f.write(f'{model.ObjVal}\n')
                f.write(' '.join([str(int(v.X)) for v in model.getVars()]))


def load_and_solve(miqp_path: str, output_path: str, time_limit: int) -> None:
    """Load a MIQP and solve it, writing the solution to output_path."""
    solve_miqp(miqp_path, time_limit, output_path)


def main():
    """Solve a MIQP problem from a LP file using Gurobi."""
    parser = argparse.ArgumentParser(
        description="Solve a QUBO minimization problem using Gurobi."
    )
    parser.add_argument("miqp", help="MIQP data file (.lp)")
    parser.add_argument("output", help="Output solution file")
    parser.add_argument("--time-limit", type=int, default=60, metavar="SECONDS",
                        help="Solver time limit in seconds (default: 60)")
    args = parser.parse_args()
    load_and_solve(args.miqp, args.output, args.time_limit)


try:
    sys.stdout = open(snakemake.log[0], "w")   # type: ignore[name-defined]
    sys.stderr = open(snakemake.log[1], "w")   # type: ignore[name-defined]
    load_and_solve(                             # type: ignore[name-defined]
        miqp_path=snakemake.input.lp,                    # type: ignore[name-defined]
        output_path=snakemake.output[0],                   # type: ignore[name-defined]
        time_limit=int(snakemake.params[0]),   # type: ignore[name-defined]
    )
except NameError:
    main()
