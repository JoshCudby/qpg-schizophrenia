# C4 Diploid Path Reconstruction

> **This pipeline reconstructs haplotype-resolved sequences for the human complement component 4 (C4) gene from (simulated) short-read sequencing data, using a pangenome graph and combinatorial optimisation. It is motivated by C4 copy-number variation as a genetic risk factor for schizophrenia."**

## Background

Schizophrenia risk is strongly associated with copy-number variation at the complement component 4 (C4) locus of the Major Histocompatibility Complex (MHC), and the structural complexity of this region makes conventional sequencing analysis intractable.

In particular, the C4 genes present as two near-identical paralogues - C4A and C4B.
These genes both occur in both short (S) and long (L) forms, depending on the absence or presence of a HERV sequence insertion.
Each haplotype can contain 0-5 copies of the genes, leading to complex structural variation.

This repo comprises a computational pipeline that reconstructs phased diploid haplotypes over the C4 locus directly from short-read sequencing data, using a pangenome reference graph.
K-mer counts derived from reads mapped to the pangenome are used to estimate per-node copy numbers.
We then employ a quadratic unconstrained binary optimisation (QUBO) formulation.
The solution to the QUBO encodes a pair of graph traversals corresponding to candidate haplotypes.

By resolving the full haplotypes, we can infer the statistics of C4(A/B)(L/S) present in the genome corresponding to the short reads.

## Requirements

### Software

| Tool | Version | Notes |
|------|---------|-------|
| Snakemake | ≥ 9.7.1 | Workflow orchestration |
| Conda / Mamba | — | Environment management |
| AlfaPang | — | Pangenome graph construction |
| smoothxg | — | Graph smoothing |
| vg | — | Graph simplification |
| odgi | — | Graph operations |
| minigraph | ≥ 2.28 | Read-to-graph mapping |
| Gurobi | 13.0.1 | Commercial MIQP/QUBO solver (licence required) |
| MQLib | — | Open-source QUBO heuristic solver |
| bwa | ~ 0.7.17 | BWA-MEM alignment |
| samtools | ≥ 1.19 | SAM/BAM processing |
| minimap2 | ≥ 2.28 | HERV alignment |

Python dependencies (managed via Conda) are listed in `workflow/envs/environment.yaml`.

### Data

The following reference files are expected on shared cluster storage (`/lustre/scratch127/qpg/schizophrenia`):

| Config key | Description |
|------------|-------------|
| `chr6` | GRCh38 chromosome 6 FASTA (for HERV reference extraction) |
| `chr6_c4_gfa` | C4-region pangenome GFA containing all input haplotype paths |

`/lustre/scratch127/qpg/schizophrenia/data/C4_odgi/chr6.C4.gfa` was downloaded from the `odgi` package's `test` directory.

`/lustre/scratch127/qpg/schizophrenia/data/GRCh38/chr6.fa` can be downloaded using
```
wget https://hgdownload.soe.ucsc.edu/goldenPath/hg38/chromosomes/chr6.fa.gz
gunzip chr6.fa.gz
```


### Compute

The pipeline is designed to run either locally or on an **LSF cluster** (Sanger `qpg` queue). Solver jobs (QUBO/MIQP) use up to 32 GB RAM to avoid any memory issues. See `workflow/profiles/profile.yaml` for default resource settings.

## Installation
On the Sanger cluster, a suitable python environment is already available at `/software/qpg/schizophrenia/schizophrenia_venv`.

```bash
git clone https://github.com/JoshCudby/schizophrenia
cd schizophrenia

# Create the python environment
python3 -mvenv <env-name>
source <env-name>/bin/activate
pip install -r requirements.txt
```


The following tools must be installed manually and added to `$PATH`:
- **MQLib** [install here](https://github.com/mqlib/mqlib)
- **AlfaPang** [install here](https://github.com/AdamCicherski/AlfaPang)

On the Sanger cluster these are available at `/software/qpg/schizophrenia/bin`.


## Licenses

A Gurobi license is required. A free one can be acquired: `https://www.gurobi.com/academics`. A Web License Service setup allows the license to be used across different machines. The API key should be stored in `gurobi.lic` in the default locations (`https://support.gurobi.com/hc/en-us/articles/360013417211-Where-do-I-place-the-Gurobi-license-file-gurobi-lic`) and then the Gurobi SDK automatically uses the config.

## Configuration

Edit `config/config_odgi.yaml` to set:

```yaml
truth_contigs: ["HG00673", "HG00733", "HG03453"]  # held-out haplotype sets
coverage: 30          # simulated read depth
time_limits: [10, 60, 300, 3600]  # solver time limits in seconds
```

Data paths (`chr6`, `chr6_c4_gfa`, `logging`) also live in the config file.

## Usage

**Dry run first (-n):**
```bash
snakemake --sdm conda --configfile config/config_odgi.yaml -n -p
```

**Local execution:**
```bash
snakemake --sdm conda --configfile config/config_odgi.yaml -c 16 -p -d <WORKING_DIRECTORY>
```
On the Sanger cluster, use a working directory on lustre e.g. `/lustre/scratch127/qpg/schizophrenia/<output_dir>`.

To override config (e.g. to do a quick test run with only short time limits), use the `--config` flag (e.g. `--config time_limits=10`).

**LSF cluster:**
```bash
bsub -o log.txt -e log.err -M 8000 -R "select[mem>8000] rusage[mem=8000]"  "source /software/qpg/schizophrenia/schizophrenia_venv/bin/activate; snakemake --sdm conda  --configfile ./config/config_odgi.yaml -c 16 -d <WORKING_DIRECTORY> -p --profile ./workflow/profiles/profile.yaml"
```

**Generate an HTML report:**
```bash
snakemake --report results/report.zip --configfile config/config_odgi.yaml
```

## Pipeline Overview

```
C4 GFA
  │
  ▼
extract_contigs ──────────────────────────────────┐
  │                                               │
  ▼ (non-truth haplotypes)                        ▼ (truth haplotypes)
alfapang → simplify → graft_c4b_bubble          shred_truth
  │                                               │
  ├── verify_c4_diagnostics                       │
  ├── verify_herv_insertion                       │
  │                                               │
  └─── minigraph_cov  ◄──────────────────────────-┘
         │ (coverage-annotated GFA)
         ▼
    trim_edges → sort_gfa
         │
         ├──► build_qubo_matrix ──► solve_mqlib      ──► parse_solution ──┐
         │                    └──► solve_gurobi      ──► parse_solution ──┤
         │                                                                ▼
         └──► build_miqp ──────► solve_gurobi_miqp ──► parse_miqp_sol  paths_to_seqs
                                                                           │
                                                              ┌────────────┴────────────┐
                                                              ▼                         ▼
                                                         seq (raw)               cons (consensus)
                                                              │                         │
                                                         bwa_align                  bwa_align
                                                              │                         │
                                                           stats                     stats
                                                              └──────────┬─────────────┘
                                                                    classify_c4
                                                                         │
                                                                 summarize_evaluations
```

### Stage 1 — Pangenome Construction

For each truth contig, all other haplotypes are assembled into a pangenome graph (AlfaPang, k=95), smoothed, simplified, and annotated with per-node read coverage. The C4B isotypic bubble (LSPVIH) is grafted back after simplification because it is destroyed at the C4A/C4B collapse boundary during `vg simplify`.

### Stage 2 — Diploid Optimisation

Two formulations solve the same problem — find two paths through the graph that best explain the observed coverage:

- **QUBO**: binary node-assignment variables; solved by MQLib (heuristic) and Gurobi.
- **MIQP**: (WIP) arc-flow variables with explicit flow-conservation constraints; solved by Gurobi.

C4 and HERV diagnostic nodes are upweighted 5× so the optimiser prefers paths that traverse them the appropriate number of times.

### Stage 3 — Evaluation

Reconstructed sequences are aligned bidirectionally against truth contigs. C4 isotype (A/B) and gene form (L/S) are assigned by 6-frame amino-acid translation and HERV insertion detection via minimap2 PAF.

## Outputs

For each `truth_contig` × `solver` × `time_limit` combination:

| File | Description |
|------|-------------|
| `{truth_contig}/evaluate/summary.{solver}_{type}.txt` | Per-haplotype alignment stats and C4 classification table across all time limits |
| `{truth_contig}/evaluate/classification.{solver}.txt` | Raw per-sequence C4AL/AS/BL/BS counts |
| `{truth_contig}/{solver}/{solver}_seq.{time_limit}.{0,1}.fa` | Reconstructed haplotype sequences |
| `{truth_contig}/{solver}/{solver}_cons.{time_limit}.{0,1}.fa` | Consensus sequences (shredded reads re-mapped) |

## Known Limitations

- **C4B primary motif (LSPVIH)** straddles the C4A/C4B simplification boundary in the graph. The `graft_c4b_bubble.py` step restores it, but in some edge cases only the tier-2 fallback motif (HLLR) is detectable. 
- Sometimes, more HERV insertions are identified than type A/B genes. This leads to an "orphaned" HERV that cannot be associated with a gene. 

