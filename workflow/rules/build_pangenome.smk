import os
import re

checkpoint extract_contigs:
    input:
        config["chr6_c4_gfa"]
    output:
        directory("contigs/")
    conda:
        "envs/environment.yaml"
    log:
        stdout="logs/contigs/extract.log",
        stderr="logs/contigs/extract.err"
    script:
        "scripts/extract_contigs.py" 


def aggregate_non_truth_input(wildcards):
    checkpoint_output = checkpoints.extract_contigs.get(**wildcards).output[0]
    i = glob_wildcards(os.path.join(checkpoint_output, "{i}.fa")).i
    pattern = f'^{config["truth_contig"]}'
    filtered_inputs = filter(lambda contig_name: re.match(pattern, contig_name) is None, i)
    return expand("contigs/{i}.fa", i=filtered_inputs)


def aggregate_truth_input(wildcards):
    checkpoint_output = checkpoints.extract_contigs.get(**wildcards).output[0]
    i = glob_wildcards(os.path.join(checkpoint_output, "{i}.fa")).i
    pattern = f'^{config["truth_contig"]}'
    filtered_inputs = filter(lambda contig_name: re.match(pattern, contig_name) is not None, i)
    return expand("contigs/{i}.fa", i=filtered_inputs)


rule aggregate_non_truth:
    input:
        aggregate_non_truth_input
    output:
        "aggregate/aggregated.fa"
    conda:
        "envs/environment.yaml"
    shell:
        "cat {input} > {output}; "


rule aggregate_truth:
    input:
        aggregate_truth_input
    output:
        "aggregate/truth.fa"
    conda:
        "envs/environment.yaml"
    shell:
        "cat {input} > {output}; "


rule alfapang:
    input:
        "aggregate/aggregated.fa"
    output:
        "alfapang/alfapang.gfa"
    conda:
        "envs/environment.yaml"
    log:
        stdout="logs/alfapang/alfapang.log",
        stderr="logs/alfapang/alfapang.err"
    shell:
        "AlfaPang {input} {output} 95 > {log.stdout} 2> {log.stderr}"


rule simplify_alfapang:
    input:
        "alfapang/alfapang.gfa"
    output:
        smooth="alfapang/alfapang.smooth.gfa",
        simplify="alfapang/alfapang.simplify.gfa",
        nopaths="alfapang/alfapang.simplify.nopaths.gfa",
        og="alfapang/alfapang.final.og",
        final="alfapang/alfapang.final.gfa",
    conda:
        "envs/environment.yaml"
    log:
        stdout="logs/alfapang/simplify.log",
        stderr="logs/alfapang/simplify.err"
    params:
        m=5,
        r=50,
        P=config["reference_short_name"]
    shell:    
        "smoothxg -g {input} -r {params.r} -V -o {output.smooth} > {log.stdout} 2> {log.stderr}; "
        "(vg simplify -m {params.m} -P {params.P} {output.smooth} > {output.simplify}; "
        "cat {output.simplify} | grep '^[H|S|L]' - > {output.nopaths}; "
        "odgi unchop -i {output.nopaths} -o {output.og}; "
        "odgi view -g -i {output.og} > {output.final}) 2>> {log.stderr}"


rule shred_truth:
    input:
        "aggregate/truth.fa"
    output:
        "shred/truth.shred.fa"
    conda:
        "envs/environment.yaml"
    log:
        stdout="logs/shred/shred.log",
        stder="logs/shred/shred.err"
    params:
        seed=1,
        length=300,
        err=0,
        depth=config["coverage"],
        kmer=14
    script:
        "scripts/shred.py" 


rule minigraph_cov:
    input:
        fa="shred/truth.shred.fa",
        gfa="alfapang/alfapang.final.gfa"
    output:
        "minigraph_cov/mapped.mg"
    conda:
        "envs/environment.yaml"
    log:
        "logs/minigraph_cov/minigraph_cov.log"
    shell:
        "minigraph -x sr --cov {input.gfa} {input.fa} > {output} 2> {log}"


rule tag_gfa:
    input:
        "minigraph_cov/mapped.mg"
    output:
        "minigraph_cov/tagged.gfa"
    conda:
        "envs/environment.yaml"
    log:
        "logs/minigraph_cov/tag_gfa.log"
    script:
        "scripts/tag_gfa_mg.py" 


rule sort_gfa:
    input:
        "minigraph_cov/tagged.gfa"
    output:
        "minigraph_cov/sorted.gfa"
    conda:
        "envs/environment.yaml"
    log:
        "logs/minigraph_cov/sort.log"
    script:
        "scripts/sort_gfa.sh"     
