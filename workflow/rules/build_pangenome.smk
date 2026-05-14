import os
import re

checkpoint extract_contigs:
    input:
        config["chr6_c4_gfa"]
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
    input:
        aggregate_non_truth_input
    output:
        "{truth_contig}/aggregate/non_truth.fa"
    conda:
        "../envs/environment.yaml"
    shell:
        "cat {input} > {output}; "


rule aggregate_truth:
    input:
        aggregate_truth_input
    output:
        "{truth_contig}/aggregate/truth.fa"
    conda:
        "../envs/environment.yaml"
    shell:
        "cat {input} > {output}; "


# TODO: does this make temp files in the working directory?
rule alfapang:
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
        "logs/{truth_contig}/alfapang/c4_diagnostics.log",
        "logs/{truth_contig}/alfapang/c4_diagnostics.err"
    params:
        reference=config["reference_short_name"]
    script:
        "../scripts/verify_c4_graph.py"


rule shred_truth:
    input:
        "{truth_contig}/aggregate/truth.fa"
    output:
        "{truth_contig}/shred/truth.shred.fa"
    conda:
        "../envs/environment.yaml"
    log:
        stdout="logs/{truth_contig}/shred/shred.log",
        stder="logs/{truth_contig}/shred/shred.err"
    params:
        seed=1,
        length=300,
        err=0,
        depth=config["coverage"],
        kmer=14
    script:
        "../scripts/shred.py" 


rule minigraph_cov:
    input:
        fa="{truth_contig}/shred/truth.shred.fa",
        gfa="{truth_contig}/alfapang/alfapang.final.gfa",
        qc="{truth_contig}/alfapang/c4_diagnostics.txt"
    output:
        "{truth_contig}/minigraph_cov/mapped.mg"
    conda:
        "../envs/environment.yaml"
    log:
        log="logs/{truth_contig}/minigraph_cov/minigraph_cov.log",
        err="logs/{truth_contig}/minigraph_cov/minigraph_cov.err"
    shell:
        "minigraph -x sr --cov {input.gfa} {input.fa} > {output} 2> {log.err}"


rule tag_gfa:
    input:
        "{truth_contig}/minigraph_cov/mapped.mg"
    output:
        "{truth_contig}/minigraph_cov/tagged.gfa"
    conda:
        "../envs/environment.yaml"
    log:
        stdout="logs/{truth_contig}/minigraph_cov/tag_gfa.log",
        stderr="logs/{truth_contig}/minigraph_cov/tag_gfa.err"
    script:
        "../scripts/tag_gfa_mg.py" 


rule trim_edges:
    input:
        "{truth_contig}/minigraph_cov/tagged.gfa"
    output:
        "{truth_contig}/minigraph_cov/trimmed.gfa"
    conda:
        "../envs/environment.yaml"
    log:
        stdout="logs/{truth_contig}/minigraph_cov/trimmed.log",
        stderr="logs/{truth_contig}/minigraph_cov/trimmed.err"
    params:
        level=2,
        node_depth=3,
        edge_depth=1
    script:
        "../scripts/trim_edges.py"     


rule sort_gfa:
    input:
        "{truth_contig}/minigraph_cov/trimmed.gfa"
    output:
        "{truth_contig}/minigraph_cov/sorted.gfa"
    conda:
        "../envs/environment.yaml"
    log:
        "logs/{truth_contig}/minigraph_cov/sort.log"
    script:
        "../scripts/sort_gfa.sh"     
