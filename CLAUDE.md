# CLAUDE.md

This file provides guidance to Claude Code (claude.ai/code) when working with code in this repository.

## Project Overview

This is a **C4 gene diploid path reconstruction pipeline** for schizophrenia genetics research. The goal is to reconstruct haplotype-resolved sequences for the human complement component 4 (C4) gene using a pangenome graph approach combined with combinatorial optimization. The C4 gene is relevant to schizophrenia due to copy-number variation affecting synaptic pruning.

Data lives on shared Sanger cluster scratch: `/lustre/scratch127/qpg/schizophrenia/`

## Running the Pipeline

The pipeline is a Snakemake workflow. The main entry point is `workflow/Snakefile`. Config files are in `config/`; the active config is `config/config_odgi.yaml` (3 truth contigs: HG00673, HG00733, HG03453).

**Dry run (always do this first):**
```bash
snakemake --sdm conda --configfile ./config/config_odgi.yaml -n -p
```

**Local run (e.g. 16 cores):**
```bash
snakemake --sdm conda --configfile ./config/config_odgi.yaml -c 16 -d $SCHIZOPHRENIA/<DIR>/ -p
```

**LSF cluster run (uses `workflow/profiles/profile.yaml`):**

Best practice is to submit the Snakemake orchestration process itself as an LSF job, so it is not killed if the login session ends:
```bash
bsub -o log.txt -e log.err -M 8000 -R "select[mem>8000] rusage[mem=8000]" \
  "source /software/qpg/schizophrenia/schizophrenia_venv/bin/activate; \
   snakemake --sdm conda --configfile ./config/config_odgi.yaml \
   -c 16 -d <WORKING_DIRECTORY> -p --profile ./workflow/profiles/profile.yaml"
```
The orchestration job requests 8GB RAM. It submits up to 40 worker jobs via the profile, with 4GB RAM/CPU on the `qpg` queue. Memory-intensive solver jobs (QUBO/MIQP/Gurobi) request 32GB and override defaults via `lsf_extra`.

**Run a specific rule for one truth contig:**
```bash
snakemake --sdm conda --configfile ./config/config_odgi.yaml -c 4 HG00673/evaluate/summary.gurobi_miqp_seq.txt
```

**Generate HTML report:**
```bash
snakemake --report results/report.zip --configfile ./config/config_odgi.yaml
```

**Visualise DAG:**
```bash
snakemake --dag --configfile ./config/config_odgi.yaml | dot -Tsvg > results/dag.svg
```

## Pipeline Architecture

The workflow has three sequential stages, each in its own rules file:

### Stage 1 — Pangenome Construction (`rules/build_pangenome.smk`)

For each `truth_contig` wildcard (e.g. `HG00673`):

1. **`extract_contigs`** (checkpoint): Parses the C4 GFA (`chr6_c4_gfa` from config) into per-haplotype FASTA files under `contigs/`.
2. **`aggregate_non_truth` / `aggregate_truth`**: Splits contigs into two sets — all haplotypes _except_ the target truth contig (used to build the graph), and the truth haplotypes (used to simulate reads). This leaves the truth contig as a held-out ground truth.
3. **`alfapang`**: Builds the initial pangenome graph from non-truth contigs (k-mer=95).
4. **`simplify_alfapang`**: Smooths the graph with `smoothxg`, simplifies with `vg simplify`, then runs `graft_c4b_bubble.py` to restore C4B variant information that gets collapsed during simplification (see Known Constraints below), then `odgi unchop`.
5. **`verify_c4_diagnostics`** / **`verify_herv_insertion`**: QC checks that find C4A/C4B diagnostic amino-acid motifs and HERV-K(C4) insertion nodes in the graph. Outputs `c4_diagnostics.txt` and `herv_diagnostics.txt` listing the relevant graph node IDs — these feed into downstream rules that upweight those nodes in the optimizer.
6. **`shred_truth`**: Simulates 300bp short reads at 30× coverage from the truth contigs (no errors).
7. **`minigraph_cov` → `tag_gfa` → `trim_edges` → `sort_gfa`**: Maps shredded reads back to the graph to get per-node/edge coverage (`SC` tags), prunes low-coverage edges (protecting diagnostic nodes), and produces `sorted.gfa` — the final coverage-annotated graph fed to the optimizer.

### Stage 2 — Optimization (`rules/qubo.smk`)

Three solvers run in parallel from the same graph. The goal is to find two paths through the graph (one per haplotype) that best explain the observed read coverage.

**QUBO formulation** (`build_qubo_matrix` → `solve_mqlib` / `solve_gurobi`):
- `build_diploid_qubo_matrix.py` constructs a QUBO matrix encoding traversal penalties, graph structure, and copy-number constraints. Diagnostic nodes are upweighted.
- `solve_mqlib`: Uses MQLib with the PALUBECKIS2004bMST2 heuristic. Runs at time limits of 10/60/300/3600 seconds.
- `solve_gurobi`: Uses Gurobi's binary optimizer on the QUBO matrix. Stops early if objective reaches `-offset` (zero energy).

**MIQP formulation** (`build_miqp` → `solve_gurobi_miqp`):
- `build_miqp_arc.py` constructs an LP-format mixed-integer quadratic program.
- `solve_gurobi_miqp`: Gurobi solves the MIQP variant.

Both formulations require 32GB RAM and are submitted to LSF with `LARGE_MEM_EXTRA_STRING`.

`parse_solution` / `parse_miqp_solution`: Reads the binary solution vector and the QUBO data pickle to extract the two selected paths.

`paths_to_seqs`: Reconstructs two FASTA haplotype sequences from the solved paths and the GFA.

### Stage 3 — Evaluation (`rules/evaluation.smk`)

For each solver × time-limit combination:
- **BWA alignment**: bidirectional alignment between reconstructed sequences and truth contigs.
- **`candidate_stats.py`**: Computes coverage %, identity, indels, mismatches from SAM.
- **HERV alignment**: minimap2 aligns HERV-K(C4) reference to both candidate and truth.
- **`classify_c4.py`**: Classifies each sequence as C4A/C4B and L/S (long/short) using: (1) 6-frame amino-acid translation with motif matching (PCPVLD=C4A, LSPVIH/HLLR=C4B), (2) HERV PAF alignment for L/S detection.
- **`summarize_evaluations.py`**: Aggregates metrics across all truth contigs and time limits.

Final outputs per truth contig: `{truth_contig}/evaluate/summary.{solver}_{type}.txt` and `{truth_contig}/evaluate/classification.{solver}.txt`.

## Key Design Decisions & Known Constraints

**C4B diagnostic site collapse**: During `vg simplify`, the primary C4B isotypic motif (LSPVIH) is lost because it straddles a node boundary (nodes 654/655 in the pre-simplified graph) at the exact point where the two near-identical C4A/C4B gene copies collapse. HLLR (the C4B tier-2 fallback) survives because it sits away from the collapse boundary. `graft_c4b_bubble.py` was added to restore this bubble after simplification. This is why `classify_c4.py` has a two-tier fallback: LSPVIH first, HLLR if not found.

**Truth contig exclusion**: For each `truth_contig`, that contig's haplotypes are excluded from graph construction so the pipeline genuinely reconstructs an unseen sequence — not one already encoded in the graph.

**Diagnostic node upweighting**: Both QUBO and MIQP formulations receive the list of C4 and HERV diagnostic node IDs via `_parse_diagnostic_nodes()` (defined independently in both `qubo.smk` and `build_pangenome.smk`). These nodes get higher weight so the optimizer prefers paths that traverse them.

**int8 dtype caution**: There was a past bug where int8 dtypes in QUBO matrix construction caused incorrect symmetrisation (all-ones solution). If QUBO solutions look degenerate, check matrix dtypes.

## Shared Utilities

`workflow/scripts/common/graph_utils.py`: GFA→NetworkX conversion and copy-number estimation from `SC` tags. Used by multiple scripts.

`workflow/scripts/classify_c4.py`: The most complex script (~24KB). Performs 6-frame translation, multi-tier motif matching, and HERV PAF parsing. Handles strand-conflict suppression.

## Conda Environment

All rules use `workflow/envs/environment.yaml`. Key packages: `snakemake-minimal >=9.7.1`, `gurobi 13.0.1`, `gfapy 1.2.3`, `networkx 2.8`, `scipy 1.17.1`, `biopython 1.87`, `minimap2`, `bwa`, `samtools`, `pysam`. Channels: conda-forge, bioconda, gurobi.
