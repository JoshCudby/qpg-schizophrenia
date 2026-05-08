rule consensus:
    input:
        seq="{truth_contig}/{solver}/{solver}_seq.{time_limit}.{number}.fa",
        fa="{truth_contig}/shred/truth.shred.fa"
    output:
        bam="{truth_contig}/{solver}/{solver}_seq.{time_limit}.{number}.bam",
        cons="{truth_contig}/{solver}/{solver}_cons.{time_limit}.{number}.fa"
    conda:
        "../envs/environment.yaml"
    log:
        "logs/{truth_contig}/consensus/consensus.{solver}.{time_limit}.{number}.log"
    shell:
        "(minimap2 -x lr:hq -a {input.seq} {input.fa} | samtools sort -o {output.bam}; "
        "samtools consensus -C0 {output.bam} -o {output.cons}) 2> {log}"


def bwa_index_truth_input(wildcards):
    checkpoints.extract_contigs.get(**wildcards)
    return f"contigs/{wildcards.truth_contig}.{wildcards.truth_number}.fa"


rule bwa_index_truth:
    input:
        bwa_index_truth_input
    output:
        "{truth_contig}/bwa_index/{truth_contig}.{truth_number}.fa"
    conda:
        "../envs/environment.yaml"
    log:
        stdout="logs/{truth_contig}/bwa_index/index.{truth_contig}.{truth_number}.log",
        stderr="logs/{truth_contig}/bwa_index/index.{truth_contig}.{truth_number}.err"
    shell:
        "(cp {input} {output}; "
        "bwa index {output} > {log.stdout}) 2> {log.stderr}"    


rule bwa_index_candidate:
    input:
        "{truth_contig}/{solver}/{solver}_{type}.{time_limit}.{number}.fa",
    output:
        "{truth_contig}/bwa_index/{solver}/{solver}_{type}.{time_limit}.{number}.fa"
    conda:
        "../envs/environment.yaml"
    log:
        stdout="logs/{truth_contig}/bwa_index/{solver}/{solver}_{type}.{time_limit}.{number}.log",
        stderr="logs/{truth_contig}/bwa_index/{solver}/{solver}_{type}.{time_limit}.{number}.log"
    shell:
        "(cp {input} {output}; "
        "bwa index {output} > {log.stdout}) 2> {log.stderr}"        



rule bwa_align:
    """
    Index candidate FASTA and align in both directions:
      qt: candidate aligned against truth  (measures truth coverage)
      tq: truth aligned against candidate  (measures candidate coverage)
    """
    input:
        truth=    "{truth_contig}/bwa_index/{truth_contig}.{truth_number}.fa",
        candidate="{truth_contig}/bwa_index/{solver}/{solver}_{type}.{time_limit}.{number}.fa"
    output:
        qt=temp("{truth_contig}/bwa_align/{solver}_qt_{type}.{time_limit}.{number}.{truth_number}.sam"),
        tq=temp("{truth_contig}/bwa_align/{solver}_tq_{type}.{time_limit}.{number}.{truth_number}.sam"),
    conda:
        "../envs/environment.yaml"
    log:
        "logs/{truth_contig}/bwa_align/{solver}_{type}.{time_limit}.{number}.{truth_number}.log",
    script:
        "../scripts/bwa_align.sh"


rule stats:
    """
    Process both SAM files and produce combined evaluation statistics.
    """
    input:
        truth=    "{truth_contig}/bwa_index/{truth_contig}.{truth_number}.fa",
        candidate="{truth_contig}/bwa_index/{solver}/{solver}_{type}.{time_limit}.{number}.fa",
        qt="{truth_contig}/bwa_align/{solver}_qt_{type}.{time_limit}.{number}.{truth_number}.sam",
        tq="{truth_contig}/bwa_align/{solver}_tq_{type}.{time_limit}.{number}.{truth_number}.sam",
    output:
        "{truth_contig}/evaluate/{solver}_eval_{type}.{time_limit}.{number}.{truth_contig}.{truth_number}.txt"
    conda:
        "../envs/environment.yaml"
    log:
        stdout="logs/{truth_contig}/evaluate/stats.{solver}_{type}.{time_limit}.{number}.{truth_number}.log",
        stderr="logs/{truth_contig}/evaluate/stats.{solver}_{type}.{time_limit}.{number}.{truth_number}.err",
    script:
        "../scripts/candidate_stats.py"


rule classify_c4:
    """
    Classify the C4 A/B and L/S types.
    """
    input:
        truth=lambda wildcards: expand(
            "{truth_contig}/bwa_index/{truth_contig}.{truth_number}.fa",
            truth_contig=wildcards.truth_contig,
            truth_number=[1, 2]
        ),
        candidate=lambda wildcards: expand(
            "{truth_contig}/bwa_index/{solver}/{solver}_{type}.{time_limit}.{number}.fa",
            truth_contig=wildcards.truth_contig,
            solver=wildcards.solver,
            type=["seq", "cons"],
            time_limit=config["mqlib_time_limits"],
            number=[0,1]
        )
    output:
        "{truth_contig}/evaluate/classification.{solver}.txt"
    conda:
        "../envs/environment.yaml"
    log:
        stdout="logs/{truth_contig}/evaluate/classify.{solver}.log",
        stderr="logs/{truth_contig}/evaluate/classify.{solver}.err",
    script:
        "../scripts/classify_c4.py"


rule summarize_evaluations:
    input:
        lambda wildcards: expand(
            "{truth_contig}/evaluate/{solver}_eval_{type}.{time_limit}.{number}.{truth_contig}.{truth_number}.txt",
            truth_contig=wildcards.truth_contig,
            solver=wildcards.solver,
            type=wildcards.type,
            time_limit=config["mqlib_time_limits"],
            number=[0, 1],
            truth_number=[1, 2]
        )
    output:
        "{truth_contig}/evaluate/summary.{solver}_{type}.txt"
    shell:
        """
        for f in {input}; do
            echo "$f"
            cat "$f"
            echo
        done > {output}
        """