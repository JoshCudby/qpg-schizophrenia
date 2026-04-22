import os

# TODO: only fallback to this if one not provided?
# configfile: "./config.yaml"

REFERENCE = os.path.join(
    config["scratch"],
    config["datadir"],
    config["reference_dir"],
    config["reference_name"]
)
REFERENCE_DIR_WITH_HAPLOTYPE_NUMBERS = os.path.join(
    config["scratch"],
    config["datadir"],
    config["reference_dir_with_haplotype_numbers"]
)
LARGE_MEM = 8192
LARGE_MEM_EXTRA_STRING = f"-G qpg -R 'select[mem>{LARGE_MEM}] rusage[mem={LARGE_MEM}]' -M {LARGE_MEM} -o {config['logging']}/%J.out -e {config['logging']}/%J.err"

rule all:
    input:
        "alfapang/alfapang.final.gfa",
        "alfapang/alfapang.simplify.gfa",
        "bubblefinder/bubblefinder.snarls",


# TODO: do a (N-1) build: pangenome for each (N-1)-size subset of the haplotypes and try to recreate the other
rule alfapang:
    output:
        train="alfapang/train.txt",
        trainfa="alfapang/train.fa",
        out="alfapang/alfapang.gfa"
    conda:
        "environment.yaml"
    log:
        stdout="logs/alfapang/alfapang.log",
        stderr="logs/alfapang/alfapang.err"
    shell:
        "(ls -1 {REFERENCE_DIR_WITH_HAPLOTYPE_NUMBERS}/*.fa > {output.train}; "
        "cat `cat {output.train}` > {output.trainfa}) 2> {log.stderr}; "
        "AlfaPang {output.trainfa} {output.out} 95 > {log.stdout} 2> {log.stderr}"


rule clean_alfapang:
    input:
        "alfapang/alfapang.gfa"
    output:
        smooth="alfapang/alfapang.smooth.gfa",
        final="alfapang/alfapang.final.gfa",
    conda:
        "environment.yaml"
    log:
        "logs/alfapang/clean.log"
    shell:
        "(smoothxg -g {input} -r 50 -V -o {output.smooth}; "
        "gfaffix {output.smooth} -o {output.final}) 2> {log}"


rule simplify_alfapang:
    input:
        "alfapang/alfapang.gfa"
    output:
        final="alfapang/alfapang.simplify.gfa",
        og="alfapang/alfapang.simplify.og"
    conda:
        "environment.yaml"
    log:
        "logs/alfapang/simplify.log"
    params:
        m=5,
        P=config["reference_short_name"]
    shell:    
        "(vg simplify -m {params.m} -P {params.P} {input} > {output.final}; "
        "odgi unchop -i {output.final} -o {output.og}; "
        "odgi view -g -i {output.og} > {output.final};) 2> {log}"


rule bubblefinder_snarls:
    input:
        "alfapang/alfapang.simplify.gfa"
    output:
        "bubblefinder/bubblefinder.snarls"
    log:
        stdout="logs/bubblefinder/bubblefinder.log",
        stderr="logs/bubblefinder/bubblefinder.err"
    shell:
        "BubbleFinder snarls -g {input} -o {output} > {log.stdout} 2> {log.stderr}"


# TODO: find way to simulate short reads from a mosaic of the input haplotypes
# Or possible just shred a new genome?
# Try using NEAT package
