rule consensus:
    """
    Map shredded truth reads back to a candidate sequence and generate a consensus.
    Produces a BAM for inspection and a FASTA consensus alongside the raw seq output.
    """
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
    """Copy a truth contig FASTA to the bwa_index directory and run bwa index."""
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
    """Copy a candidate sequence FASTA to the bwa_index directory and run bwa index."""
    input:
        "{truth_contig}/{solver}/{solver}_{type}.{time_limit}.{number}.fa",
    output:
        "{truth_contig}/bwa_index/{solver}/{solver}_{type}.{time_limit}.{number}.fa"
    conda:
        "../envs/environment.yaml"
    log:
        stdout="logs/{truth_contig}/bwa_index/{solver}/{solver}_{type}.{time_limit}.{number}.log",
        stderr="logs/{truth_contig}/bwa_index/{solver}/{solver}_{type}.{time_limit}.{number}.err"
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


rule herv_align_truth:
    """
    Align the HERV-K(C4) reference against a truth contig with minimap2.
    Outputs a PAF file used by classify_c4 to locate HERV insertions.
    """
    input:
        fasta="{truth_contig}/bwa_index/{truth_contig}.{truth_number}.fa",
        herv="resources/herv_k_c4.fa"
    output:
        "{truth_contig}/herv_align/truth.{truth_number}.paf"
    threads: 4
    conda:
        "../envs/environment.yaml"
    log:
        "logs/{truth_contig}/herv_align/truth.{truth_number}.log"
    shell:
        "minimap2 -c -x asm10 -t {threads} {input.herv} {input.fasta} "
        "> {output} 2> {log}"


rule herv_align_candidate:
    """
    Align the HERV-K(C4) reference against a candidate contig with minimap2.
    Outputs a PAF file used by classify_c4 to locate HERV insertions.
    """
    input:
        fasta="{truth_contig}/bwa_index/{solver}/{solver}_{type}.{time_limit}.{number}.fa",
        herv="resources/herv_k_c4.fa"
    output:
        "{truth_contig}/herv_align/{solver}.{type}.{time_limit}.{number}.paf"
    threads: 4
    conda:
        "../envs/environment.yaml"
    log:
        "logs/{truth_contig}/herv_align/{solver}.{type}.{time_limit}.{number}.log"
    shell:
        "minimap2 -c -x asm10 -t {threads} {input.herv} {input.fasta} "
        "> {output} 2> {log}"


rule classify_c4:
    """
    Classify the C4 A/B and L/S types.
    HERV-K(C4) insertions are detected from minimap2 PAF alignments rather
    than k-mer probes, giving robust detection across the full ~6 kb body.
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
            time_limit=config["time_limits"],
            number=[0,1]
        ),
        truth_paf=lambda wildcards: expand(
            "{truth_contig}/herv_align/truth.{truth_number}.paf",
            truth_contig=wildcards.truth_contig,
            truth_number=[1, 2]
        ),
        candidate_paf=lambda wildcards: expand(
            "{truth_contig}/herv_align/{solver}.{type}.{time_limit}.{number}.paf",
            truth_contig=wildcards.truth_contig,
            solver=wildcards.solver,
            type=["seq", "cons"],
            time_limit=config["time_limits"],
            number=[0,1]
        )
    output:
        report(
            "{truth_contig}/evaluate/classification.{solver}.txt",
            caption="../report/classify_c4.rst",
            category="C4 Classification",
            subcategory="{truth_contig}",
        )
    conda:
        "../envs/environment.yaml"
    log:
        stdout="logs/{truth_contig}/evaluate/classify.{solver}.log",
        stderr="logs/{truth_contig}/evaluate/classify.{solver}.err",
    script:
        "../scripts/classify_c4.py"


rule summarize_evaluations:
    """
    Aggregate per-haplotype alignment stats and C4 classification across all
    time limits into a single summary report file for one solver/type pair.
    """
    input:
        evals=lambda wildcards: expand(
            "{truth_contig}/evaluate/{solver}_eval_{type}.{time_limit}.{number}.{truth_contig}.{truth_number}.txt",
            truth_contig=wildcards.truth_contig,
            solver=wildcards.solver,
            type=wildcards.type,
            time_limit=config["time_limits"],
            number=[0, 1],
            truth_number=[1, 2]
        ),
        classification="{truth_contig}/evaluate/classification.{solver}.txt",
        energy=lambda wildcards: expand(
            "{truth_contig}/{solver}/{solver}_energy.{time_limit}.txt",
            truth_contig=wildcards.truth_contig,
            solver=wildcards.solver,
            time_limit=config["time_limits"],
        ),
    output:
        report(
            "{truth_contig}/evaluate/summary.{solver}_{type}.txt",
            caption="../report/summarize.rst",
            category="Evaluation Summary",
            subcategory="{truth_contig}",
        )
    log:
        stdout="logs/{truth_contig}/evaluate/summarize.{solver}_{type}.log",
        stderr="logs/{truth_contig}/evaluate/summarize.{solver}_{type}.err",
    params:
        time_limits=config["time_limits"],
    script:
        "../scripts/summarize_evaluations.py"