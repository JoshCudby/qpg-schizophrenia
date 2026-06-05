import re


def get_reads_input(wildcards):
    """Return reads for mapping:
    - Pipeline-downloaded paired FASTQ if a cram_url is configured for this contig.
    - Simulated shredded reads as fallback.
    """
    if wildcards.truth_contig in config.get("cram_urls", {}):
        return [
            f"{wildcards.truth_contig}/reads/{wildcards.truth_contig}_c4_R1.fastq.gz",
            f"{wildcards.truth_contig}/reads/{wildcards.truth_contig}_c4_R2.fastq.gz",
        ]
    return f"{wildcards.truth_contig}/shred/truth.shred.fa"


def get_tagged_gfa(wildcards):
    """Route to vg/tagged.gfa for real reads, minigraph/tagged.gfa for simulated."""
    if wildcards.truth_contig in config.get("cram_urls", {}):
        return f"{wildcards.truth_contig}/vg/tagged.gfa"
    return f"{wildcards.truth_contig}/minigraph/tagged.gfa"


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


# ── Read acquisition ───────────────────────────────────────────────────────────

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
        rm "{params.cram_url}.crai" 

        # Step 2: realign against pangenome haplotypes; keep pairs where either mate maps
        minimap2 -a -x sr --secondary=no -t {threads} \
          "$NON_TRUTH" "$TMPD/r1.fq" "$TMPD/r2.fq" 2>> "$LOG" \
          | samtools sort -n -@ {threads} 2>> "$LOG" \
          | samtools fastq \
              -F 4 \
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


# ── minigraph coverage path ────────────────────────────────────────────────────

rule minigraph_cov:
    """Map truth reads to the graph with minigraph --cov to obtain per-node depth (dc:f tags)."""
    input:
        fa=get_reads_input,
        gfa="{truth_contig}/alfapang/alfapang.final.gfa",
        qc="{truth_contig}/alfapang/c4_diagnostics.txt",
        herv="{truth_contig}/alfapang/herv_diagnostics.txt"
    output:
        "{truth_contig}/minigraph/mapped.mg"
    params:
        reads_source=lambda wildcards: (
            "cram" if wildcards.truth_contig in config.get("cram_urls", {})
            else "shred"
        ),
    conda:
        "../envs/environment.yaml"
    log:
        stdout="logs/{truth_contig}/minigraph/minigraph_cov.log",
        stderr="logs/{truth_contig}/minigraph/minigraph_cov.err"
    shell:
        """
        echo "reads_source={params.reads_source} inputs={input.fa}" > {log.stdout}
        minigraph -x sr --cov {input.gfa} {input.fa} > {output} 2> {log.stderr}
        """


rule tag_gfa_minigraph:
    """Convert minigraph dc:f depth field to standard GFA KC/SC/EC coverage tags."""
    input:
        "{truth_contig}/minigraph/mapped.mg"
    output:
        "{truth_contig}/minigraph/tagged.gfa"
    conda:
        "../envs/environment.yaml"
    log:
        stdout="logs/{truth_contig}/minigraph/tag_gfa.log",
        stderr="logs/{truth_contig}/minigraph/tag_gfa.err"
    script:
        "../scripts/tag_gfa_mg.py"


# ── vg giraffe coverage path ───────────────────────────────────────────────────

rule build_vg_index:
    """Build vg giraffe index from the final pangenome GFA."""
    input:
        gfa="{truth_contig}/alfapang/alfapang.final.gfa",
        qc="{truth_contig}/alfapang/c4_diagnostics.txt",
        herv="{truth_contig}/alfapang/herv_diagnostics.txt",
    output:
        gbz="{truth_contig}/vg/idx.giraffe.gbz",
        min="{truth_contig}/vg/idx.shortread.withzip.min",
        zip="{truth_contig}/vg/idx.shortread.zipcodes",
    conda:
        "../envs/environment.yaml"
    log:
        stdout="logs/{truth_contig}/vg/build_index.log",
        stderr="logs/{truth_contig}/vg/build_index.err"
    shell:
        "vg autoindex --workflow giraffe -g {input.gfa} -p {wildcards.truth_contig}/vg/idx"
        " > {log.stdout} 2> {log.stderr}"


rule vg_giraffe_cov:
    """Align real paired reads with vg giraffe; output GAF for downstream coverage tagging."""
    input:
        r1="{truth_contig}/reads/{truth_contig}_c4_R1.fastq.gz",
        r2="{truth_contig}/reads/{truth_contig}_c4_R2.fastq.gz",
        gbz="{truth_contig}/vg/idx.giraffe.gbz",
        min="{truth_contig}/vg/idx.shortread.withzip.min",
        zip="{truth_contig}/vg/idx.shortread.zipcodes",
    output:
        "{truth_contig}/vg/aligned.gaf"
    conda:
        "../envs/environment.yaml"
    threads: 4
    log:
        stdout="logs/{truth_contig}/vg/giraffe.log",
        stderr="logs/{truth_contig}/vg/giraffe.err"
    shell:
        "vg giraffe -Z {input.gbz} -m {input.min} -z {input.zip}"
        " -f {input.r1} -f {input.r2}"
        " -o gaf -t {threads}"
        " > {output} 2> {log.stderr}"


rule tag_gfa_vg:
    """Convert vg giraffe GAF alignments to a KC/SC/EC tagged GFA.

    Builds a sequence-based mapping from vg's internal 32-bp-chopped node IDs back
    to the original GFA node IDs, then aggregates read traversal depth per original node.
    SC:f is mean per-base depth (sum of min(query_length, node_length) / node_length).
    """
    input:
        gaf="{truth_contig}/vg/aligned.gaf",
        gbz="{truth_contig}/vg/idx.giraffe.gbz",
        gfa="{truth_contig}/alfapang/alfapang.final.gfa",
    output:
        "{truth_contig}/vg/tagged.gfa"
    conda:
        "../envs/environment.yaml"
    log:
        stdout="logs/{truth_contig}/vg/tag_gfa.log",
        stderr="logs/{truth_contig}/vg/tag_gfa.err"
    script:
        "../scripts/tag_gfa_vg.py"


# ── Shared post-tagging steps ──────────────────────────────────────────────────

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
        "{truth_contig}/tagged/trimmed.gfa"
    conda:
        "../envs/environment.yaml"
    log:
        stdout="logs/{truth_contig}/tagged/trimmed.log",
        stderr="logs/{truth_contig}/tagged/trimmed.err"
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
        "{truth_contig}/tagged/trimmed.gfa"
    output:
        protected("{truth_contig}/tagged/sorted.gfa")
    conda:
        "../envs/environment.yaml"
    log:
        "logs/{truth_contig}/tagged/sort.log"
    script:
        "../scripts/sort_gfa.sh"
