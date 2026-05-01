rule consensus:
    input:
        seq="{solver}/{solver}_seq.{time_limit}.{number}.fa",
        fa="shred/truth.shred.fa"
    output:
        bam="{solver}/{solver}_seq.{time_limit}.{number}.bam",
        cons="{solver}/{solver}_cons.{time_limit}.{number}.fa"
    conda:
        "envs/environment.yaml"
    log:
        "logs/consensus/consensus.{solver}.{time_limit}.{number}.log"
    shell:
        "(minimap2 -x lr:hq -a {input.seq} {input.fa} | samtools sort -o {output.bam}; "
        "samtools consensus -C0 {output.bam} -o {output.cons}) 2> {log}"


rule bwa_index_truth:
    input:
        expand(
            "contigs/{truth_name}.{{truth_number}}.fa",
            truth_name=config["truth_contig"]
        ),
    output:
        expand(
            "bwa_index/{truth_name}.{{truth_number}}.fa",
            truth_name=config["truth_contig"]
        ),
    conda:
        "envs/environment.yaml"
    log:
        stdout=expand("logs/bwa_index/index.{truth_name}.{{truth_number}}.log", truth_name=config["truth_contig"]),
        stderr=expand("logs/bwa_index/index.{truth_name}.{{truth_number}}.err", truth_name=config["truth_contig"]),
    shell:
        "(mkdir -p bwa_index; cp {input} {output}; "
        "bwa index {output} > {log.stdout}) 2> {log.stderr}"    


rule bwa_index_candidate:
    input:
        "{solver}/{solver}_{type}.{time_limit}.{number}.fa",
    output:
        "bwa_index/{solver}/{solver}_{type}.{time_limit}.{number}.fa"
    conda:
        "envs/environment.yaml"
    log:
        stdout="logs/bwa_index/{solver}/{solver}_{type}.{time_limit}.{number}.log",
        stderr="logs/bwa_index/{solver}/{solver}_{type}.{time_limit}.{number}.log"
    shell:
        "(mkdir -p bwa_index; cp {input} {output}; "
        "bwa index {output} > {log.stdout}) 2> {log.stderr}"        



rule bwa_align:
    """
    Index candidate FASTA and align in both directions:
      qt: candidate aligned against truth  (measures truth coverage)
      tq: truth aligned against candidate  (measures candidate coverage)
    """
    input:
        truth=expand(
            "bwa_index/{truth_name}.{{truth_number}}.fa",
            truth_name=config["truth_contig"]
        ),
        candidate="bwa_index/{solver}/{solver}_{type}.{time_limit}.{number}.fa",
    output:
        qt=temp("bwa_align/{solver}_qt_{type}.{time_limit}.{number}.{truth_number}.sam"),
        tq=temp("bwa_align/{solver}_tq_{type}.{time_limit}.{number}.{truth_number}.sam"),
    conda:
        "envs/environment.yaml"
    log:
        "logs/bwa_align/{solver}_{type}.{time_limit}.{number}.{truth_number}.log",
    script:
        "scripts/bwa_align.sh"


rule stats:
    """
    Process both SAM files and produce combined evaluation statistics.
    """
    input:
        truth=expand(
            "contigs/{truth_name}.{{truth_number}}.fa",
            truth_name=config["truth_contig"]
        )[0],
        candidate="bwa_index/{solver}/{solver}_{type}.{time_limit}.{number}.fa",
        qt="bwa_align/{solver}_qt_{type}.{time_limit}.{number}.{truth_number}.sam",
        tq="bwa_align/{solver}_tq_{type}.{time_limit}.{number}.{truth_number}.sam",
    output:
        expand(
            "evaluate/{{solver}}_eval_{{type}}.{{time_limit}}.{{number}}.{truth_name}.{{truth_number}}.txt",
            truth_name=config["truth_contig"]
        ),
    conda:
        "envs/environment.yaml"
    log:
        stdout="logs/evaluate/stats.{solver}_{type}.{time_limit}.{number}.{truth_number}.log",
        stderr="logs/evaluate/stats.{solver}_{type}.{time_limit}.{number}.{truth_number}.err",
    script:
        "scripts/candidate_stats.py"


rule summarize_evaluations:
    input:
        lambda wildcards: expand(
            "evaluate/{solver}_eval_{type}.{time_limit}.{number}.{truth_name}.{truth_number}.txt",
            solver=wildcards.solver,
            type=wildcards.type,
            time_limit=config["mqlib_time_limits"],
            number=[0, 1],
            truth_name=config["truth_contig"],
            truth_number=[1, 2]
        )
    output:
        "evaluate/summary.{solver}_{type}.txt"
    shell:
        """
        for f in {input}; do
            echo "$f"
            cat "$f"
            echo
        done > {output}
        """