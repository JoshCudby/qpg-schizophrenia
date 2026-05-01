rule build_qubo_matrix:
    input:
        "minigraph_cov/sorted.gfa"
    output:
        pickle="qubo_matrix/qubo_data.pkl",
        mqlib="qubo_matrix/mqlib_input.txt"
    conda:
        "envs/environment.yaml"
    log:
        stdout="logs/qubo_matrix/qubo_matrix.log",
        stder="logs/qubo_matrix/qubo_matrix.err"
    params:
        config["coverage"]
    script:
        "scripts/build_diploid_qubo_matrix.py"


# TODO: multithread several runs and collect best answer(s)?
rule solve_mqlib:
    input:
        "qubo_matrix/mqlib_input.txt"
    output:
        "mqlib/mqlib_solution.{time_limit}.txt"
    conda:
        "envs/environment.yaml"
    log:
        "logs/mqlib/mqlib_{time_limit}.log"
    shell:
        "MQLib -fQ {input} -h PALUBECKIS2004bMST2 -r {wildcards.time_limit} -ps > {output} 2> {log}"


rule parse_solution:
    input:
        "qubo_matrix/qubo_data.pkl",
        "{solver}/{solver}_solution.{time_limit}.txt"
    output:
        "{solver}/{solver}_parsed.{time_limit}.txt"
    conda:
        "envs/environment.yaml"
    log:
        stdout="logs/{solver}/parse.{time_limit}.log",
        stder="logs/{solver}/parse.{time_limit}.err"
    params:
        solver=lambda wildcards: wildcards.solver
    script:
        "scripts/parse_solution.py"


rule paths_to_seqs:
    input:
        "minigraph_cov/sorted.gfa",
        "{solver}/{solver}_parsed.{time_limit}.txt",
    output:
        "{solver}/{solver}_seq.{time_limit}.0.fa",
        "{solver}/{solver}_seq.{time_limit}.1.fa"
    conda:
        "envs/environment.yaml"
    log:
        stdout="logs/{solver}/paths2seqs.{time_limit}.log",
        stder="logs/{solver}/paths2seqs.{time_limit}.err"
    params:
        solver=lambda wildcards: wildcards.solver
    script:
        "scripts/paths2seqs.py"