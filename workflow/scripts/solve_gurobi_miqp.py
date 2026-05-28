import gurobipy as gp
import sys
import argparse


def solve_miqp(miqp_path: str, time_limit: int, output_path: str) -> None:
    """Solve a MIQP minimization problem from an LP file using Gurobi.

    The objective is the coverage error (sum of squared visit-count deviations
    from expected copy numbers). Stops early when the best objective reaches 0,
    meaning all node visit counts exactly match their expected copy numbers.

    Variables are written in sorted order: x[walk, transition, edge] first, then
    visit_counts[node], so that parse_miqp_solution.py can reconstruct paths.

    Writes two lines to output_path: the objective value, then the
    space-separated rounded integer solution vector.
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
                def _var_sort_key(v):
                    name = v.VarName
                    if name.startswith('x['):
                        return (0,) + tuple(int(i) for i in name[2:-1].split(','))
                    if name.startswith('visits['):
                        return (1, int(name[7:-1]))
                    return (2,)
                vars_sorted = sorted(model.getVars(), key=_var_sort_key)
                f.write(' '.join([str(int(round(v.X))) for v in vars_sorted]))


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
