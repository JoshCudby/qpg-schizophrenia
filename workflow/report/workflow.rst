C4 Haplotype Phasing Pipeline
==============================

This pipeline phases **C4A/C4B haplotypes** in the MHC region using a QUBO
(Quadratic Unconstrained Binary Optimisation) formulation solved with MQLib
and Gurobi.

Steps
-----

1. **Pangenome construction** – extract sample contigs, build a variation graph
   with AlfaPang, and map shredded truth reads back with Minigraph to obtain
   per-node coverage.

2. **QUBO solving** – convert the coverage-tagged graph into a QUBO matrix and
   solve with two solvers (MQLib heuristic, Gurobi exact) at multiple time
   limits.

3. **Evaluation** – align phased sequences against truth haplotypes using BWA,
   compute alignment statistics, and classify C4 A/B and L/S isotypes.

Samples
-------

Truth contigs analysed: |truth_contigs|.

.. |truth_contigs| replace:: see ``config["truth_contigs"]``
