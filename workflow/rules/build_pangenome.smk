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

        
def get_reads_input(wildcards):
    """Return reads for mapping, in priority order:
    1. Pipeline-downloaded reads (from download_read_data rule) if a cram_url is configured.
    2. Manually placed *.fastq.gz files in real_reads_dir/{truth_contig}/.
    3. Simulated shredded reads as fallback.
    """
    if wildcards.truth_contig in config.get("cram_urls", {}):
        return [
            f"{wildcards.truth_contig}/reads/{wildcards.truth_contig}_c4_R1.fastq.gz",
            f"{wildcards.truth_contig}/reads/{wildcards.truth_contig}_c4_R2.fastq.gz",
        ]
    return f"{wildcards.truth_contig}/shred/truth.shred.fa"


def get_tagged_gfa(wildcards):
    """Route to vg_cov/tagged.gfa for real reads, minigraph_cov/tagged.gfa for simulated."""
    if wildcards.truth_contig in config.get("cram_urls", {}):
        return f"{wildcards.truth_contig}/vg_cov/tagged.gfa"
    return f"{wildcards.truth_contig}/minigraph_cov/tagged.gfa"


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


rule download_read_data:
    """Stream C4 reads from a remote CRAM, realign against pangenome haplotypes,
    and keep paired reads where either mate maps to any non-truth contig."""
    input:
        non_truth="{truth_contig}/aggregate/non_truth.fa",
    output:
        r1="{truth_contig}/reads/{truth_contig}_c4_R1.fastq.gz",
        r2="{truth_contig}/reads/{truth_contig}_c4_R2.fastq.gz",
    params:
        cram_url=lambda wildcards: config["cram_urls"][wildcards.truth_contig],
        region=config["c4_region"],
        ref="resources/chr6.fa",
    conda:
        "../envs/environment.yaml"
    threads: 4
    log:
        "logs/{truth_contig}/reads/download_read_data.log"
    shell:
        """
        REF=$(realpath "{params.ref}")
        NON_TRUTH=$(realpath "{input.non_truth}")
        R1="$PWD/{output.r1}"
        R2="$PWD/{output.r2}"
        LOG="$PWD/{log}"
        TMPD=$(mktemp -d)
        trap "rm -rf $TMPD" EXIT

        # Step 1: decode CRAM with GRCh38 (required for CRAM format), extract C4 region
        samtools view -b -T "$REF" "{params.cram_url}" {params.region} 2>> "$LOG" \
          | samtools sort -n -@ {threads} 2>> "$LOG" \
          | samtools fastq \
              -1 "$TMPD/r1.fq" \
              -2 "$TMPD/r2.fq" \
              -0 /dev/null -s /dev/null 2>> "$LOG"

        # Step 2: realign against pangenome haplotypes; keep pairs where either mate maps
        minimap2 -a -x sr --secondary=no -t {threads} \
          "$NON_TRUTH" "$TMPD/r1.fq" "$TMPD/r2.fq" 2>> "$LOG" \
          | samtools sort -n -@ {threads} 2>> "$LOG" \
          | samtools fastq \
              -F 12 \
              -1 "$R1" \
              -2 "$R2" \
              -0 /dev/null -s /dev/null 2>> "$LOG"
        """


rule shred_truth:
    """Simulate 300 bp short reads at 30× coverage from the truth contigs (no errors, seed=1)."""
    input:
        "{truth_contig}/aggregate/truth.fa"
    output:
        "{truth_contig}/shred/truth.shred.fa"
    conda:
        "../envs/environment.yaml"
    log:
        stdout="logs/{truth_contig}/shred/shred.log",
        stderr="logs/{truth_contig}/shred/shred.err"
    params:
        seed=1,
        length=300,
        err=0,
        depth=config["haplotype_coverage"],
        kmer=14
    script:
        "../scripts/shred.py" 


rule minigraph_cov:
    """Map truth reads to the graph with minigraph --cov to obtain per-node depth (dc:f tags)."""
    input:
        fa=get_reads_input,
        gfa="{truth_contig}/alfapang/alfapang.final.gfa",
        qc="{truth_contig}/alfapang/c4_diagnostics.txt",
        herv="{truth_contig}/alfapang/herv_diagnostics.txt"
    output:
        "{truth_contig}/minigraph_cov/mapped.mg"
    params:
        reads_source=lambda wildcards: (
            "cram" if wildcards.truth_contig in config.get("cram_urls", {})
            else "shred"
        ),
    conda:
        "../envs/environment.yaml"
    log:
        stdout="logs/{truth_contig}/minigraph_cov/minigraph_cov.log",
        stderr="logs/{truth_contig}/minigraph_cov/minigraph_cov.err"
    shell:
        """
        echo "reads_source={params.reads_source} inputs={input.fa}" > {log.stdout}
        minigraph -x sr --cov {input.gfa} {input.fa} > {output} 2> {log.stderr}
        """


rule build_vg_index:
    """Build vg giraffe index from the final pangenome GFA."""
    input:
        gfa="{truth_contig}/alfapang/alfapang.final.gfa",
        qc="{truth_contig}/alfapang/c4_diagnostics.txt",
        herv="{truth_contig}/alfapang/herv_diagnostics.txt",
    output:
        gbz="{truth_contig}/vg_cov/idx.giraffe.gbz",
        min="{truth_contig}/vg_cov/idx.shortread.withzip.min",
        zip="{truth_contig}/vg_cov/idx.shortread.zipcodes",
    conda:
        "../envs/environment.yaml"
    log:
        stdout="logs/{truth_contig}/vg_cov/build_index.log",
        stderr="logs/{truth_contig}/vg_cov/build_index.err"
    shell:
        "vg autoindex --workflow giraffe -g {input.gfa} -p {wildcards.truth_contig}/vg_cov/idx"
        " > {log.stdout} 2> {log.stderr}"


rule vg_giraffe_cov:
    """Align real paired reads with vg giraffe; output GAF for downstream coverage tagging."""
    input:
        r1="{truth_contig}/reads/{truth_contig}_c4_R1.fastq.gz",
        r2="{truth_contig}/reads/{truth_contig}_c4_R2.fastq.gz",
        gbz="{truth_contig}/vg_cov/idx.giraffe.gbz",
        min="{truth_contig}/vg_cov/idx.shortread.withzip.min",
        zip="{truth_contig}/vg_cov/idx.shortread.zipcodes",
    output:
        "{truth_contig}/vg_cov/aligned.gaf"
    conda:
        "../envs/environment.yaml"
    threads: 4
    log:
        stdout="logs/{truth_contig}/vg_cov/giraffe.log",
        stderr="logs/{truth_contig}/vg_cov/giraffe.err"
    shell:
        "vg giraffe -Z {input.gbz} -m {input.min} -z {input.zip}"
        " -f {input.r1} -f {input.r2}"
        " -o gaf -t {threads}"
        " > {output} 2> {log.stderr}"


rule tag_gfa_vg:
    """Convert vg giraffe GAF alignments to a KC/SC/EC tagged GFA.

    Builds a sequence-based mapping from vg's internal 32-bp-chopped node IDs back
    to the original GFA node IDs, then aggregates read traversal depth per original node.
    SC:f is mean per-base depth (sum of aligned read lengths / node length).
    """
    input:
        gaf="{truth_contig}/vg_cov/aligned.gaf",
        gbz="{truth_contig}/vg_cov/idx.giraffe.gbz",
        gfa="{truth_contig}/alfapang/alfapang.final.gfa",
    output:
        "{truth_contig}/vg_cov/tagged.gfa"
    conda:
        "../envs/environment.yaml"
    log:
        stdout="logs/{truth_contig}/vg_cov/tag_gfa.log",
        stderr="logs/{truth_contig}/vg_cov/tag_gfa.err"
    script:
        "../scripts/tag_gfa_vg.py"


rule tag_gfa_minigraph:
    """Convert minigraph dc:f depth field to standard GFA KC/SC/EC coverage tags."""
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


def _parse_diagnostic_nodes(*diag_files):
    """Return a deduplicated list of node IDs from c4/herv diagnostic txt files."""
    seen = set()
    nodes = []
    for path in diag_files:
        with open(path) as fh:
            for line in fh:
                for match in re.finditer(r"nodes=\[([^\]]+)\]", line):
                    for raw in match.group(1).split(","):
                        n = raw.strip().strip("'\"")
                        if n and n not in seen:
                            seen.add(n)
                            nodes.append(n)
    return nodes


rule trim_edges:
    """
    Prune low-coverage edges (EC=0) and isolated nodes from the graph.
    Diagnostic nodes (C4/HERV) are protected from removal. Also merges
    resulting linear chains to reduce graph complexity.
    """
    input:
        gfa=get_tagged_gfa,
        c4_diag="{truth_contig}/alfapang/c4_diagnostics.txt",
        herv_diag="{truth_contig}/alfapang/herv_diagnostics.txt"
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
        edge_depth=1,
        diagnostic_nodes=lambda wildcards, input: _parse_diagnostic_nodes(
            input.c4_diag, input.herv_diag
        ),
    script:
        "../scripts/trim_edges.py"     


rule sort_gfa:
    """Sort GFA lines into canonical H/S/L/P order, with S and L lines sorted by node name."""
    input:
        "{truth_contig}/minigraph_cov/trimmed.gfa"
    output:
        protected("{truth_contig}/minigraph_cov/sorted.gfa")
    conda:
        "../envs/environment.yaml"
    log:
        "logs/{truth_contig}/minigraph_cov/sort.log"
    script:
        "../scripts/sort_gfa.sh"     
