import re

LARGE_MEM = 32000
LARGE_MEM_EXTRA_STRING = f"-G qpg -R 'select[mem>{LARGE_MEM}] rusage[mem={LARGE_MEM}]' -M {LARGE_MEM} -o /lustre/scratch127/qpg/schizophrenia/logs/%J.out -e /lustre/scratch127/qpg/schizophrenia/logs/%J.err"


def _parse_diagnostic_nodes(*diag_files):
    """Return a deduplicated list of node IDs from c4/herv diagnostic txt files."""
    seen = set()
    nodes = []
    for path in diag_files:
        with open(path) as fh:
            for line in fh:
                for match in re.finditer(r"nodes=\[([^\]]+)\]", line):
                    for raw in match.group(1).split(","):
                        n = raw.strip().strip("'\"")
                        if n and n not in seen:
                            seen.add(n)
                            nodes.append(n)
    return nodes


rule build_miqp:
    """Build a Gurobi LP-format MIQP model from the coverage-annotated GFA."""
    input:
        gfa="{truth_contig}/tagged/sorted.gfa",
        c4_diag="{truth_contig}/alfapang/c4_diagnostics.txt",
        herv_diag="{truth_contig}/alfapang/herv_diagnostics.txt",
    output:
        lp=protected("{truth_contig}/miqp/miqp_model.lp"),
    conda:
        "../envs/environment.yaml"
    log:
        stdout="logs/{truth_contig}/miqp/build_miqp_arc.log",
        stderr="logs/{truth_contig}/miqp/build_miqp_arc.err",
    params:
        coverage=config["haplotype_coverage"],
        diagnostic_nodes=lambda wildcards, input: _parse_diagnostic_nodes(
            input.c4_diag, input.herv_diag
        ),
    script:
        "../scripts/build_miqp_arc.py"


rule build_qubo_matrix:
    """Build the QUBO matrix (pickle) and MQLib text format from the coverage-annotated GFA."""
    input:
        gfa="{truth_contig}/tagged/sorted.gfa",
        c4_diag="{truth_contig}/alfapang/c4_diagnostics.txt",
        herv_diag="{truth_contig}/alfapang/herv_diagnostics.txt",
    output:
        pickle=protected("{truth_contig}/qubo_matrix/qubo_data.pkl"),
        mqlib=protected("{truth_contig}/qubo_matrix/mqlib_input.txt")
    conda:
        "../envs/environment.yaml"
    log:
        stdout="logs/{truth_contig}/qubo_matrix/qubo_matrix.log",
        stderr="logs/{truth_contig}/qubo_matrix/qubo_matrix.err"
    params:
        coverage=config["haplotype_coverage"],
        diagnostic_nodes=lambda wildcards, input: _parse_diagnostic_nodes(
            input.c4_diag, input.herv_diag
        ),
    script:
        "../scripts/build_diploid_qubo_matrix.py"


rule build_qubo_components:
    """Build unscaled QUBO component matrices (npz) and metadata (json) from the coverage-annotated GFA."""
    input:
        gfa="{truth_contig}/tagged/sorted.gfa",
        c4_diag="{truth_contig}/alfapang/c4_diagnostics.txt",
        herv_diag="{truth_contig}/alfapang/herv_diagnostics.txt",
    output:
        npz=protected("{truth_contig}/qubo_matrix/components.npz"),
        json=protected("{truth_contig}/qubo_matrix/components.json"),
    conda:
        "../envs/environment.yaml"
    log:
        stdout="logs/{truth_contig}/qubo_matrix/components.log",
        stderr="logs/{truth_contig}/qubo_matrix/components.err",
    params:
        coverage=config["haplotype_coverage"],
        diagnostic_nodes=lambda wildcards, input: _parse_diagnostic_nodes(
            input.c4_diag, input.herv_diag
        ),
    script:
        "../scripts/build_qubo_components.py"


# TODO: multithread several runs and collect best answer(s)?
rule solve_mqlib:
    """Run the MQLib QUBO heuristic solver (PALUBECKIS2004bMST2) at a given time limit."""
    input:
        "{truth_contig}/qubo_matrix/mqlib_input.txt"
    output:
        "{truth_contig}/mqlib/mqlib_solution.{time_limit}.txt"
    conda:
        "../envs/environment.yaml"
    log:
        "logs/{truth_contig}/mqlib/mqlib_{time_limit}.log"
    resources:
        mem_mb_per_cpu=LARGE_MEM,
        lsf_extra=LARGE_MEM_EXTRA_STRING
    shell:
        "MQLib -fQ {input} -h PALUBECKIS2004bMST2 -r {wildcards.time_limit} -ps > {output} 2> {log}"


# TODO: multithread several runs and collect best answer(s)?
rule solve_gurobi:
    """Run Gurobi on the QUBO binary optimisation problem at a given time limit."""
    input:
        "{truth_contig}/qubo_matrix/qubo_data.pkl"
    output:
        "{truth_contig}/gurobi/gurobi_solution.{time_limit}.txt"
    conda:
        "../envs/environment.yaml"
    log:
        stdout="logs/{truth_contig}/gurobi/gurobi_{time_limit}.log",
        stderr="logs/{truth_contig}/gurobi/gurobi_{time_limit}.err",
    params:
        time_limit=lambda wildcards: wildcards.time_limit
    resources:
        mem_mb_per_cpu=LARGE_MEM,
        lsf_extra=LARGE_MEM_EXTRA_STRING
    script:
        "../scripts/solve_gurobi.py"


rule solve_gurobi_miqp:
    """Run Gurobi on the MIQP arc-flow model at a given time limit."""
    input:
        lp="{truth_contig}/miqp/miqp_model.lp",
    output:
        "{truth_contig}/gurobi_miqp/gurobi_miqp_solution.{time_limit}.txt"
    conda:
        "../envs/environment.yaml"
    log:
        stdout="logs/{truth_contig}/gurobi_miqp/gurobi_miqp_{time_limit}.log",
        stderr="logs/{truth_contig}/gurobi_miqp/gurobi_miqp_{time_limit}.err",
    params:
        time_limit=lambda wildcards: wildcards.time_limit
    resources:
        mem_mb_per_cpu=LARGE_MEM,
        lsf_extra=LARGE_MEM_EXTRA_STRING
    script:
        "../scripts/solve_gurobi_miqp.py"


rule parse_solution:
    """
    Decode a QUBO binary solution vector (mqlib or gurobi) into haplotype
    traversal paths. Constrained to mqlib|gurobi to avoid clashing with
    parse_miqp_solution for the gurobi_miqp solver.
    solution_idx is always 0 for regular solver runs (one solution per run).
    time_limit is constrained to positive integers to avoid ambiguity with
    the stage_file_parsed/stage_file_energy rules which use time_limit=0.
    """
    wildcard_constraints:
        solver="mqlib|gurobi",
        time_limit="[1-9][0-9]*"
    input:
        "{truth_contig}/qubo_matrix/qubo_data.pkl",
        "{truth_contig}/{solver}/{solver}_solution.{time_limit}.txt"
    output:
        "{truth_contig}/{solver}/{solver}_parsed.{time_limit}.0.txt",
        "{truth_contig}/{solver}/{solver}_energy.{time_limit}.txt",
    conda:
        "../envs/environment.yaml"
    log:
        stdout="logs/{truth_contig}/{solver}/parse.{time_limit}.log",
        stderr="logs/{truth_contig}/{solver}/parse.{time_limit}.err"
    params:
        solver=lambda wildcards: wildcards.solver
    script:
        "../scripts/parse_solution.py"


checkpoint parse_solution_file:
    """
    Decode a file containing matrices of QUBO binary solution vectors, provided
    by an external source, into haplotype traversal paths for each sample.
    Writes {contig}_{sol_idx}_paths.txt and {contig}_energy.txt for each contig
    into the output directory. The number of solutions per contig is determined
    at runtime from the NPZ file.
    """
    input:
        solutions="resources/best_states_{solver}.npz",
        qubo_data=expand("{truth_contig}/qubo_matrix/components.json", truth_contig=config["truth_contigs"])
    output:
        outdir=directory("{solver}/file_parsed/")
    conda:
        "../envs/environment.yaml"
    log:
        stdout="logs/{solver}/parse_{solver}.file.log",
        stderr="logs/{solver}/parse_{solver}.file.err"
    params:
        truth_contigs=config["truth_contigs"],
        qubo_by_contig={tc: f"{tc}/qubo_matrix/components.json" for tc in config["truth_contigs"]}
    script:
        "../scripts/parse_solution_file.py"


rule stage_file_parsed:
    """
    Copy one solution's paths file from the checkpoint directory into the
    standard per-contig location (time_limit=0).
    """
    input:
        "{solver}/file_parsed/{truth_contig}_{solution_idx}_paths.txt"
    output:
        "{truth_contig}/{solver}/{solver}_parsed.0.{solution_idx}.txt"
    shell:
        "cp {input} {output}"


rule stage_file_energy:
    """
    Copy the shared energy file from the checkpoint directory into the standard
    per-contig location (time_limit=0; energy is identical across all solution indices).
    """
    input:
        "{solver}/file_parsed/{truth_contig}_energy.txt"
    output:
        "{truth_contig}/{solver}/{solver}_energy.0.txt"
    shell:
        "cp {input} {output}"


rule parse_miqp_solution:
    """
    Decode a Gurobi MIQP arc-flow solution into haplotype traversal paths.
    solution_idx is always 0 for regular solver runs (one solution per run).
    time_limit constrained to positive integers to avoid ambiguity with
    stage_file_energy (time_limit=0).
    """
    wildcard_constraints:
        time_limit="[1-9][0-9]*"
    input:
        "{truth_contig}/qubo_matrix/qubo_data.pkl",
        "{truth_contig}/gurobi_miqp/gurobi_miqp_solution.{time_limit}.txt"
    output:
        "{truth_contig}/gurobi_miqp/gurobi_miqp_parsed.{time_limit}.0.txt",
        "{truth_contig}/gurobi_miqp/gurobi_miqp_energy.{time_limit}.txt",
    conda:
        "../envs/environment.yaml"
    log:
        stdout="logs/{truth_contig}/gurobi_miqp/parse_miqp.{time_limit}.log",
        stderr="logs/{truth_contig}/gurobi_miqp/parse_miqp.{time_limit}.err"
    script:
        "../scripts/parse_miqp_solution.py"


rule paths_to_seqs:
    """
    Reconstruct FASTA sequences for both haplotypes from solved traversal paths.
    Output is two FASTA files (one per haplotype); 'end' steps split a path into
    separate contigs to support multi-contig assemblies.
    Both {time_limit} and {solution_idx} are embedded in the output filenames so
    every (solver, time_limit, solution_idx) combination produces unique files.
    """
    input:
        "{truth_contig}/tagged/sorted.gfa",
        "{truth_contig}/{solver}/{solver}_parsed.{time_limit}.{solution_idx}.txt",
    output:
        "{truth_contig}/{solver}/{solver}_seq.{time_limit}.{solution_idx}.0.fa",
        "{truth_contig}/{solver}/{solver}_seq.{time_limit}.{solution_idx}.1.fa"
    conda:
        "../envs/environment.yaml"
    log:
        stdout="logs/{truth_contig}/{solver}/paths2seqs.{time_limit}.{solution_idx}.log",
        stderr="logs/{truth_contig}/{solver}/paths2seqs.{time_limit}.{solution_idx}.err"
    params:
        sample_name=lambda wildcards: f"{wildcards.solver}.{wildcards.time_limit}.{wildcards.solution_idx}"
    script:
        "../scripts/paths2seqs.py"