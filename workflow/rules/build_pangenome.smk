import os
import re


rule download_chr6_fa:
    """
    Download GRCh38 chr6 FASTA from UCSC and decompress it.
    Produces the reference required by extract_herv_reference.
    """
    output:
        "resources/chr6.fa"
    log:
        "logs/download/chr6_fa.log"
    shell:
        """
        mkdir -p $(dirname {output})
        wget -q -O {output}.gz https://hgdownload.soe.ucsc.edu/goldenPath/hg38/chromosomes/chr6.fa.gz 2> {log}
        gunzip {output}.gz 2>> {log}
        """


rule download_chr6_c4_gfa:
    """
    Download the C4 pangenome graph GFA from the odgi test data repository.
    Produces the graph required by extract_contigs.
    """
    output:
        "resources/chr6.C4.gfa"
    log:
        "logs/download/chr6_c4_gfa.log"
    shell:
        """
        mkdir -p $(dirname {output})
        wget -q -O {output} https://raw.githubusercontent.com/pangenome/odgi/master/test/chr6.C4.gfa 2> {log}
        """


rule extract_herv_reference:
    """
    Extract the HERV-K(C4) body sequence from GRCh38 chr6 (C4AL insertion,
    chr6:31,985,101-31,991,058). The C4BL insertion is 100% identical so one
    reference covers both.
    """
    input:
        "resources/chr6.fa"
    output:
        "resources/herv_k_c4.fa"
    conda:
        "../envs/environment.yaml"
    log:
        "logs/herv_reference/extract.log"
    shell:
        "(samtools faidx {input} chr6:31985101-31991058 | "
        "sed '1s/.*/\\>HERV_K_C4/' > {output}) 2> {log}"


checkpoint extract_contigs:
    """
    Parse the C4 GFA and write one FASTA file per path into contigs/.
    Checkpoint so downstream rules can glob the per-sample files after this runs.
    """
    input:
        "resources/chr6.C4.gfa"
    output:
        directory("contigs/")
    conda:
        "../envs/environment.yaml"
    log:
        stdout="logs/contigs/extract.log",
        stderr="logs/contigs/extract.err"
    script:
        "../scripts/extract_contigs.py"


def aggregate_non_truth_input(wildcards):
    checkpoint_output = checkpoints.extract_contigs.get(**wildcards).output[0]
    i = glob_wildcards(os.path.join(checkpoint_output, "{i}.fa")).i
    pattern = f'^{wildcards.truth_contig}'
    filtered_inputs = filter(lambda contig_name: re.match(pattern, contig_name) is None, i)
    return expand("contigs/{i}.fa", i=filtered_inputs)


def aggregate_truth_input(wildcards):
    checkpoint_output = checkpoints.extract_contigs.get(**wildcards).output[0]
    i = glob_wildcards(os.path.join(checkpoint_output, "{i}.fa")).i
    pattern = f'^{wildcards.truth_contig}'
    filtered_inputs = filter(lambda contig_name: re.match(pattern, contig_name) is not None, i)
    return expand("contigs/{i}.fa", i=filtered_inputs)


rule aggregate_non_truth:
    """Concatenate all non-truth haplotype FASTA files for pangenome construction."""
    input:
        aggregate_non_truth_input
    output:
        "{truth_contig}/aggregate/non_truth.fa"
    conda:
        "../envs/environment.yaml"
    shell:
        "cat {input} > {output}; "


rule aggregate_truth:
    """Concatenate the held-out truth haplotype FASTA files for read simulation."""
    input:
        aggregate_truth_input
    output:
        "{truth_contig}/aggregate/truth.fa"
    conda:
        "../envs/environment.yaml"
    shell:
        "cat {input} > {output}; "


rule alfapang:
    """Build the initial pangenome graph from non-truth contigs using AlfaPang (k=95)."""
    input:
        "{truth_contig}/aggregate/non_truth.fa"
    output:
        "{truth_contig}/alfapang/alfapang.gfa"
    conda:
        "../envs/environment.yaml"
    log:
        stdout="logs/{truth_contig}/alfapang/alfapang.log",
        stderr="logs/{truth_contig}/alfapang/alfapang.err"
    params:
        kmer=95
    shell:
        "AlfaPang {input} {output} {params.kmer} > {log.stdout} 2> {log.stderr}"


rule simplify_alfapang:
    """
    Smooth and simplify the raw AlfaPang graph.

    Steps:
      1. smoothxg: smooth the graph.
      2. vg simplify: collapse low-complexity regions.
      3. graft_c4b_bubble.py: restore the C4B isotypic bubble (LSPVIH) that
         vg simplify collapses at the C4A/C4B boundary.
      4. odgi unchop: merge linear chain nodes.
    """
    input:
        gfa="{truth_contig}/alfapang/alfapang.gfa",
        non_truth_contigs=aggregate_non_truth_input
    output:
        smooth="{truth_contig}/alfapang/alfapang.smooth.gfa",
        simplify="{truth_contig}/alfapang/alfapang.simplify.gfa",
        grafted="{truth_contig}/alfapang/alfapang.simplify.grafted.gfa",
        nopaths="{truth_contig}/alfapang/alfapang.simplify.nopaths.gfa",
        og="{truth_contig}/alfapang/alfapang.final.og",
        final="{truth_contig}/alfapang/alfapang.final.gfa",
    conda:
        "../envs/environment.yaml"
    log:
        stdout="logs/{truth_contig}/alfapang/simplify.log",
        stderr="logs/{truth_contig}/alfapang/simplify.err"
    params:
        r=lambda wildcards: len(aggregate_non_truth_input(wildcards)),
        P=config["reference_short_name"],
        m=5,
        graft_script=os.path.join(workflow.basedir, "scripts", "graft_c4b_bubble.py"),
    shell:
        """
        smoothxg -g {input.gfa} -r {params.r} -V -o {output.smooth} -b {wildcards.truth_contig} > {log.stdout} 2> {log.stderr};
        (vg simplify -m {params.m} -P {params.P} {output.smooth} > {output.simplify};
        python {params.graft_script} {output.smooth} {output.simplify} {output.grafted} > {log.stdout};
        cat {output.grafted} | grep '^[H|S|L]' - > {output.nopaths};
        odgi unchop -i {output.nopaths} -o {output.og};
        odgi view -g -i {output.og} > {output.final}) 2>> {log.stderr}
        """


rule verify_c4_diagnostics:
    """
    Scan the final graph for C4A (PCPVLD) and C4B (LSPVIH/HLLR) AA motifs,
    including across node boundaries. Writes the containing node IDs for use
    as protected/upweighted nodes in the optimizer. Exits non-zero if any
    tier-1 motif is absent.
    """
    input:
        "{truth_contig}/alfapang/alfapang.final.gfa"
    output:
        report(
            "{truth_contig}/alfapang/c4_diagnostics.txt",
            caption="../report/c4_diagnostics.rst",
            category="QC",
            subcategory="{truth_contig}",
        )
    conda:
        "../envs/environment.yaml"
    log:
        stdout="logs/{truth_contig}/alfapang/c4_diagnostics.log",
        stderr="logs/{truth_contig}/alfapang/c4_diagnostics.err"
    params:
        reference=config["reference_short_name"]
    script:
        "../scripts/verify_c4_graph.py"


rule align_herv:
    """Align the HERV-K(C4) reference body sequence to the pangenome graph with minigraph."""
    input:
        gfa="{truth_contig}/alfapang/alfapang.final.gfa",
        herv="resources/herv_k_c4.fa"
    output:
        "{truth_contig}/alfapang/alfapang.final.herv.gaf"
    conda:
        "../envs/environment.yaml"
    log:
        "logs/{truth_contig}/alfapang/align_herv.log"
    shell:
        "minigraph {input.gfa} {input.herv} > {output} 2> {log};"


rule verify_herv_insertion:
    """
    Filter the HERV minigraph alignment by identity (≥75%). Writes the passing
    graph node IDs for use as upweighted nodes in the optimizer. Exits non-zero
    if no alignment passes.
    """
    input:
        gaf="{truth_contig}/alfapang/alfapang.final.herv.gaf"
    output:
        out=report(
            "{truth_contig}/alfapang/herv_diagnostics.txt",
            caption="../report/herv_diagnostics.rst",
            category="QC",
            subcategory="{truth_contig}",
        )
    conda:
        "../envs/environment.yaml"
    log:
        stdout="logs/{truth_contig}/alfapang/verify_herv_insertion.log",
        stderr="logs/{truth_contig}/alfapang/verify_herv_insertion.err"
    script:
        "../scripts/verify_herv_insertion.py"
