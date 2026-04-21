import os

# TODO: only fallback to this if one not provided?
# configfile: "./config.yaml"


REFERENCE = os.path.join(
    config["scratch"],
    config["datadir"],
    config["reference_dir"],
    config["reference_name"]
)
REFERENCE_DIR = os.path.join(
    config["scratch"],
    config["datadir"],
    config["reference_dir"]
)
LARGE_MEM = 8192
LARGE_MEM_EXTRA_STRING = f"-G qpg -R 'select[mem>{LARGE_MEM}] rusage[mem={LARGE_MEM}]' -M {LARGE_MEM} -o {config['logging']}/%J.out -e {config['logging']}/%J.err"

rule all:
    input:
        # "vg_giraffe/aligned.gaf",
        # "vg_snarls/snarls.pb",
        "minigraph/minigraph.gfa",
        "alfapang/alfapang.gfa"


# rule minigraph_cactus:
#     input:
#         seq=config["seqfile"],
#     output:
#         "minigraph_cactus/minigraph.vcf.gz"
#     conda:
#         "environment.yaml"
#     log:
#         "logs/minigraph_cactus/cactus.log"
#     params:
#         ref=config["reference_short_name"]
#     shell:
#         "cactus-pangenome ./js {input.seq} "
#         " --outDir minigraph_cactus --outName minigraph "
#         "--reference {params.ref} --vcf --giraffe --gfa --gbz --mapCores 1 2> {log}"


# # Supplanted by autoindex?
# rule vg_construct:
#     input:
#         vcf="minigraph_cactus/minigraph.vcf.gz",
#         ref=REFERENCE
#     output:
#         "vg_construct/graph.vg"
#     conda:
#         "environment.yaml"
#     log:
#         "logs/vg/construct.log"
#     shell:
#         "samtools faidx {input.ref}; touch {input.vcf}.tbi; vg construct -r {input.ref} -v {input.vcf} > {output} 2> {log}"


# # How to use this?
# rule vg_snarls:
#     input:
#         "vg_construct/graph.vg"
#     output:
#         "vg_snarls/snarls.pb"
#     conda:
#         "environment.yaml"
#     log:
#         "logs/vg/snarls.log"
#     shell:
#         "vg snarls {input} > {output} 2> {log}"


# rule vg_sim:
#     input:
#         "vg_construct/graph.vg"
#     output:
#         "vg_sim/reads.gam"
#     conda:
#         "environment.yaml"
#     log:
#         "logs/vg/sim.log"
#     params:
#         n=1000,
#         l=150
#     # TODO: the following only for demonstration
#     resources:
#         mem_mb_per_cpu=LARGE_MEM,
#         lsf_extra=LARGE_MEM_EXTRA_STRING
#     shell:
#         "vg sim -n {params.n} -l {params.l} -x {input} -a > {output} 2> {log}"


# rule minigraph_reindex:
#     input:
#         "minigraph_cactus/minigraph.vcf.gz",
#     output:
#         "minigraph_cactus/minigraph.vcf.bgz.gz"
#     conda:
#         "environment.yaml"
#     log:
#         "logs/minigraph/reindex.log",
#     shell:
#         "zcat {input} | bgzip -c > minigraph_cactus/minigraph.vcf.bgz.gz 2> {log}"


# rule vg_autoindex:
#     input:
#         vcf="minigraph_cactus/minigraph.vcf.bgz.gz",
#         ref=REFERENCE
#     output:
#         "vg_autoindex/graph.giraffe.gbz"
#     conda:
#         "environment.yaml"
#     log:
#         stdout="logs/vg/autoindex.log",
#         stderr="logs/vg/autoindex.err",
#     shell:
#         "vg autoindex --workflow giraffe -r {input.ref} -v {input.vcf} -p vg_autoindex/graph > {log.stdout} 2> {log.stderr}"


# rule vg_giraffe:
#     input:
#         gam="vg_sim/reads.gam",
#         graph="vg_autoindex/graph.giraffe.gbz"
#     output:
#         "vg_giraffe/aligned.gaf"
#     conda:
#         "environment.yaml"
#     log:
#         "logs/vg/giraffe.log"
#     shell:
#         "vg giraffe -Z {input.graph} -G {input.gam} -o gaf > {output} 2> {log}"


rule minigraph:
    input:
        seq=config["seqfile"],
    output:
        "minigraph/minigraph.gfa"
    conda:
        "environment.yaml"
    log:
        "logs/minigraph/minigraph.log"
    params:
        ref=config["reference_short_name"]
    shell:
        "minigraph -l 1000 -d 10000 -n 5,20 -cxggs $(ls -1 {REFERENCE_DIR}/*.fa | head -5) > minigraph/minigraph.gfa 2> {log}"


rule alfapang:
    input:
        seq=config["seqfile"],
    output:
        train="alfapang/train.txt",
        trainfa="alfapang/train.fa",
        out="alfapang/alfapang.gfa"
    conda:
        "environment.yaml"
    log:
        "logs/alfapang/alfapang.log"
    params:
        ref=config["reference_short_name"]
    shell:
        "(ls -1 {REFERENCE_DIR}/*.fa | head -5 > {output.train}; "
        "cat `cat {output.train}` > {output.trainfa}) 2> {log}; "
        "AlfaPang {output.trainfa} {output.out} 95 2> {log}"