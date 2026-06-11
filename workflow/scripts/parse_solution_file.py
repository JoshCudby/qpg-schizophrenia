import logging
import argparse
import os
import numpy as np
import json
import networkx
from common.parse_utils import (sample_list_to_paths, log_graph_breaks, log_paths, log_visits)
from common.logging_utils import setup_logging

log = logging.getLogger("pipeline")
MAX_NUM_PATHS = 10


def run(solutions_npz: str, qubo_by_contig: dict[str, str], outdir: str) -> None:
    """Parse an external npz of QUBO solution matrices and write per-sample haplotype paths.

    Writes one paths file per (contig, solution_index) and one energy file per contig
    into outdir:
      {outdir}/{contig}_{sol_idx}_paths.txt
      {outdir}/{contig}_energy.txt
    """
    os.makedirs(outdir, exist_ok=True)
    solutions_data = np.load(solutions_npz)
    for contig in qubo_by_contig.keys():
        log.info("Contig: %s", contig)
        solutions = solutions_data[f'{contig}_states']
        energy = solutions_data[f'{contig}_energy']

        with open(qubo_by_contig[contig], 'r') as f:
            data = json.load(f)

        T      = data["T"]
        V      = data["V"]
        graph  = networkx.node_link_graph(data["graph"])
        all_paths = sample_list_to_paths(solutions, T, V, graph)

        for sol_idx, paths in enumerate(all_paths[:MAX_NUM_PATHS]):
            out_path = os.path.join(outdir, f"{contig}_{sol_idx}_paths.txt")
            with open(out_path, 'w') as f:
                for path in paths:
                    for step in path:
                        f.write(str(step) + ', ')
                    f.write('\n')
                    log.info("sol_idx=%d path: %s", sol_idx, path)
            log_paths(paths)
            log_graph_breaks(paths, graph)
            log_visits(paths, graph)

        energy_path = os.path.join(outdir, f"{contig}_energy.txt")
        with open(energy_path, 'w') as f:
            f.write(f"{energy}\n")
        log.info("Contig %s: %d solutions, energy=%s", contig, len(all_paths), energy)


def main():
    """Parse an external npz of QUBO solution matrices into haplotype traversal paths."""
    parser = argparse.ArgumentParser(
        description="Decode QUBO solution matrices from an npz file into haplotype paths."
    )
    parser.add_argument("solutions", help="npz file containing solution matrices (resources/best_states_<solver>.npz)")
    parser.add_argument("--qubo-data", nargs="+", required=True, metavar="CONTIG=PATH",
                        help="contig=json pairs, e.g. HG00673=HG00673/qubo_matrix/components.json")
    parser.add_argument("--outdir", required=True,
                        help="directory to write {contig}_{sol_idx}_paths.txt and {contig}_energy.txt")
    args = parser.parse_args()

    qubo_by_contig = {}
    for p in args.qubo_data:
        k, v = p.split("=", 1)
        qubo_by_contig[k] = v

    run(args.solutions, qubo_by_contig, args.outdir)


try:
    setup_logging(                                               # type: ignore[name-defined]
        stdout_path=snakemake.log.stdout,                       # type: ignore[name-defined]
        stderr_path=snakemake.log.stderr,                       # type: ignore[name-defined]
    )
    run(                                                         # type: ignore[name-defined]
        snakemake.input.solutions,                              # type: ignore[name-defined]
        snakemake.params.qubo_by_contig,                        # type: ignore[name-defined]
        snakemake.output.outdir,                                # type: ignore[name-defined]
    )
except NameError:
    main()
