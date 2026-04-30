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


rule minigraph_cactus:
    input:
        seq=config["seqfile"],
    output:
        "minigraph_cactus/minigraph.vcf.gz"
    conda:
        "environment.yaml"
    log:
        "logs/minigraph_cactus/cactus.log"
    params:
        ref=config["reference_short_name"]
    shell:
        "cactus-pangenome ./js {input.seq} "
        " --outDir minigraph_cactus --outName minigraph "
        "--reference {params.ref} --vcf --giraffe --gfa --gbz --mapCores 1 2> {log}"


# Supplanted by autoindex?
rule vg_construct:
    input:
        vcf="minigraph_cactus/minigraph.vcf.gz",
        ref=REFERENCE
    output:
        "vg_construct/graph.vg"
    conda:
        "environment.yaml"
    log:
        "logs/vg/construct.log"
    shell:
        "samtools faidx {input.ref}; touch {input.vcf}.tbi; vg construct -r {input.ref} -v {input.vcf} > {output} 2> {log}"


# How to use this?
rule vg_snarls:
    input:
        "vg_construct/graph.vg"
    output:
        "vg_snarls/snarls.pb"
    conda:
        "environment.yaml"
    log:
        "logs/vg/snarls.log"
    shell:
        "vg snarls {input} > {output} 2> {log}"


rule vg_sim:
    input:
        "vg_construct/graph.vg"
    output:
        "vg_sim/reads.gam"
    conda:
        "environment.yaml"
    log:
        "logs/vg/sim.log"
    params:
        n=1000,
        l=150
    # TODO: the following only for demonstration
    resources:
        mem_mb_per_cpu=LARGE_MEM,
        lsf_extra=LARGE_MEM_EXTRA_STRING
    shell:
        "vg sim -n {params.n} -l {params.l} -x {input} -a > {output} 2> {log}"


rule minigraph_reindex:
    input:
        "minigraph_cactus/minigraph.vcf.gz",
    output:
        "minigraph_cactus/minigraph.vcf.bgz.gz"
    conda:
        "environment.yaml"
    log:
        "logs/minigraph/reindex.log",
    shell:
        "zcat {input} | bgzip -c > minigraph_cactus/minigraph.vcf.bgz.gz 2> {log}"


rule vg_autoindex:
    input:
        vcf="minigraph_cactus/minigraph.vcf.bgz.gz",
        ref=REFERENCE
    output:
        "vg_autoindex/graph.giraffe.gbz"
    conda:
        "environment.yaml"
    log:
        stdout="logs/vg/autoindex.log",
        stderr="logs/vg/autoindex.err",
    shell:
        "vg autoindex --workflow giraffe -r {input.ref} -v {input.vcf} -p vg_autoindex/graph > {log.stdout} 2> {log.stderr}"


rule vg_giraffe:
    input:
        gam="vg_sim/reads.gam",
        graph="vg_autoindex/graph.giraffe.gbz"
    output:
        "vg_giraffe/aligned.gaf"
    conda:
        "environment.yaml"
    log:
        "logs/vg/giraffe.log"
    shell:
        "vg giraffe -Z {input.graph} -G {input.gam} -o gaf > {output} 2> {log}"


rule vg_convert:
    input:
        "alfapang/alfapang.simplify.gfa"    
    output:
        "vg_convert/graph.vg",
    conda:
        "environment.yaml"
    log:
        "logs/vg/convert.log"
    shell:
        "vg convert {input} > {output} 2> {log}"


rule vg_snarls:
    input:
        "vg_convert/graph.vg"
    output:
        "vg_snarls/snarl_stats.txt"
    conda:
        "environment.yaml"
    log:
        "logs/vg/snarls.log"
    shell:
        "vg stats --snarl-contents {input} > {output} 2> {log}"


rule vg_sim:
    input:
        "vg_convert/graph.vg"
    output:
        "vg_sim/reads.gam"
    conda:
        "environment.yaml"
    log:
        "logs/vg/sim.log"
    params:
        n=10000,
        l=150
    shell:
        "vg sim -n {params.n} -l {params.l} -x {input} -a > {output} 2> {log}"


rule clean_alfapang:
    input:
        "alfapang/alfapang.gfa"
    output:
        smooth="alfapang/alfapang.smooth.gfa",
        final="alfapang/alfapang.final.gfa",
    conda:
        "envs/environment.yaml"
    log:
        "logs/alfapang/clean.log"
    shell:
        "(smoothxg -g {input} -r 50 -V -o {output.smooth}; "
        "gfaffix {output.smooth} -o {output.final}) 2> {log}"


# TODO: do a (N-1) build: pangenome for each (N-1)-size subset of the haplotypes and try to recreate the other
rule alfapang:
    output:
        train="alfapang/train.txt",
        trainfa="alfapang/train.fa",
        out="alfapang/alfapang.gfa"
    conda:
        "envs/environment.yaml"
    log:
        stdout="logs/alfapang/alfapang.log",
        stderr="logs/alfapang/alfapang.err"
    shell:
        "(ls -1 {REFERENCE_DIR_WITH_HAPLOTYPE_NUMBERS}/*.fa > {output.train}; "
        "cat `cat {output.train}` > {output.trainfa}) 2> {log.stderr}; "
        "AlfaPang {output.trainfa} {output.out} 95 > {log.stdout} 2>> {log.stderr}"


rule simplify_alfapang:
    input:
        "alfapang/alfapang.gfa"
    output:
        final="alfapang/alfapang.simplify.gfa",
        og="alfapang/alfapang.simplify.og"
    conda:
        "envs/environment.yaml"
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
    conda:
        "envs/environment.yaml"
    log:
        stdout="logs/bubblefinder/bubblefinder.log",
        stderr="logs/bubblefinder/bubblefinder.err"
    shell:
        "BubbleFinder snarls -g {input} -o {output} > {log.stdout} 2> {log.stderr}"

# The above prepares a new pangenome.
# TODO: the following are targeting the prebuilt C4 pangenome from the odgi repo.
# Pick an approach or unify.


rule neat:
    input:
        config=config["neat_config"],
        fasta="samtools/chr6.C4.fa",
    output:
        config="neat/neat_config.yml",
        fastq="neat/chr6.C4.fastq.gz",
        bam="neat/chr6.C4_golden.bam",  
        bami="neat/chr6.C4_golden.bam.bai",  
        vcf="neat/chr6.C4_golden.vcf.gz", 
        vcfi="neat/chr6.C4_golden.vcf.gz.tbi"
    conda:
        "/software/conda/users/jc59/neat/"
    params:
        prefix="chr6.C4",
        coverage=config["coverage"]
    log:
        stdout="logs/neat/neat.log",
        stderr="logs/neat/neat.err"
    shell:
        "(mkdir -p neat; "
        "sed -e 's+reference:.*+reference: {input.fasta}+g' -e 's+coverage:.*+coverage: {params.coverage}+g' {input.config} > {output.config}; "
        "neat --no-log read-simulator -c {output.config} -o neat -p {params.prefix} > {log.stdout}) 2> {log.stderr}"


rule chop_C4:
    input:
        config["chr6"]
    output:
        "samtools/chr6.C4.fa"
    conda:
        "envs/environment.yaml"
    log:
        "logs/samtools/faidx.log"
    shell:
        "(samtools faidx {input}; "
        "samtools faidx {input} chr6:31972046-32055647 > {output}) 2> {log}"


# TODO: vg simplify deletes path info...
rule simplify:
    input:
        config["chr6_c4_gfa"]
    output:
        v1="simplify/chr6.C4.simplify.v1.gfa",
        gfa="simplify/chr6.C4.simplify.gfa",
        og="simplify/chr6.C4.simplify.og"
    conda:
        "envs/environment.yaml"
    log:
        "logs/simplify/simplify.log"
    params:
        m=5,
        P=config["reference_short_name"].lower()
    shell:    
        "(vg simplify -k -m {params.m} -P {params.P} {input} > {output.v1}; "
        "odgi unchop -i {output.v1} -o {output.og}; "
        "odgi view -g -i {output.og} > {output.gfa};) 2> {log}"


rule minigraph_cov:
    input:
        fastq="neat/chr6.C4.fastq.gz",
        gfa="simplify/chr6.C4.simplify.gfa"
    output:
        "minigraph_cov/chr6.C4.mapped.mg"
    conda:
        "envs/environment.yaml"
    log:
        "logs/minigraph_cov/minigraph_cov.log"
    shell:
        "minigraph -x sr --cov {input.gfa} {input.fastq} > {output} 2> {log}"