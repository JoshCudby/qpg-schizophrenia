# Lukasz Solution Evaluation Summary

## Alignment Metrics

The following tables describe the biological solution quality corresponding to the candidate solution output by Gurobi after 1 hour and those provided by Lukasz and his team.

The key metrics are Cov. and Used. These detail how much of the ground truth is present in the candidate sequence, and how much of the candidate is present in the ground truth, respectively. A perfect re-assembly achieves 100% in both metrics. A solution containing lots of unnecessary sequence would have a low Used score etc.
Another important metric is Ctg, the number of ``contigs'' or contiguous fragments of sequence returned by the solver. This is usually equivalent to 1 + the number of times the solution left the "end" node, which is penalised in the QUBO by a score of 10.


### Lukasz

Each assembly is aligned against its best-matching truth haplotype. For HG00733 the
solver assigned the haplotypes in reverse order, so assembly 0 is shown against HG00733.2
and assembly 1 against HG00733.1.

Energies HG00673 = 5, HG00733 = 10, HG03453 = 9.

| Sample | Asm | Ref | len-t | len-q | Cov. | Used | Ctg | Brk | Ind | Dif | %Id |
|--------|-----|-----|------:|------:|-----:|-----:|----:|----:|----:|----:|----:|
| HG00673 | 0 | HG00673.1 | 83,601 | 83,598 | 99.99% | 99.99% | 1 | 0 | 0 | 0 | 99.87% |
| | 1 | HG00673.2 | 77,233 | 80,625 | 99.81% | 94.30% | 1 | 1 | 3 | 0 | 99.40% |
| HG00733 | 0 | HG00733.2 | 50,866 | 57,531 | 99.76% | 86.37% | 1 | 2 | 4 | 0 | 99.52% |
| | 1 | HG00733.1 | 83,600 | 80,322 | 94.66% | 99.83% | 1 | 0 | 1 | 0 | 99.62% |
| HG03453 | 0 | HG03453.1 | 77,235 | 47,891 | 63.00% | 90.71% | 1 | 2 | 1 | 0 | 99.87% |
| | 1 | HG03453.2 | 50,866 | 80,199 | 91.26% | 54.64% | 1 | 1 | 1 | 0 | 99.93% |

### Gurobi (3,600 s)

Energies: HG00673 = 20, HG00733 = 30, HG03453 = 22. All samples use canonical haplotype ordering (assembly 0 → .1, assembly 1 → .2).

| Sample | Asm | Ref | len-t | len-q | Cov. | Used | Ctg | Brk | Ind | Dif | %Id |
|--------|-----|-----|------:|------:|-----:|-----:|----:|----:|----:|----:|----:|
| HG00673 | 0 | HG00673.1 | 83,601 | 96,071 | 88.18% | 76.73% | 1 | 0 | 3 | 0 | 99.42% |
| | 1 | HG00673.2 | 77,233 | 70,283 | 60.73% | 76.76% | 2 | 2 | 2 | 0 | 99.26% |
| HG00733 | 0 | HG00733.1 | 83,600 | 93,601 | 94.00% | 99.85% | 2 | 0 | 2 | 0 | 99.49% |
| | 1 | HG00733.2 | 50,866 | 55,745 | 100.00% | 91.25% | 2 | 0 | 0 | 0 | 99.95% |
| HG03453 | 0 | HG03453.1 | 77,235 | 74,240 | 76.52% | 96.57% | 1 | 1 | 2 | 0 | 99.34% |
| | 1 | HG03453.2 | 50,866 | 66,762 | 99.76% | 74.42% | 3 | 0 | 3 | 0 | 99.64% |

Columns: Cov. = fraction of reference covered; Used = fraction of query used; Ctg = contigs;
Brk = alignment breaks; Ind = indels; Dif = mismatches.

### Observations

**HG00673** — excellent reconstruction. Both assemblies align to their matching truth haplotypes
at near-perfect coverage (99.99% and 99.81%).

**HG00733** — haplotype assignment is inverted: assembly 0 corresponds to HG00733.2 and
assembly 1 to HG00733.1. Coverage against the matching haplotypes is good (99.76% and 94.66%);
the mismatch count of 1 on assembly 0 is notable.

**HG03453** — partial reconstruction. Assembly 1 covers HG03453.2 well (91.26%), but assembly 0
is substantially shorter than either truth haplotype (47,891 bp vs 77,235 / 50,866 bp) and
achieves only 63% coverage of HG03453.1.

Despite Lukasz's team achieving consistently lower energy values, only HG00673 shows marked biological solution quality improvement over Gurobi.
This is indicative of the current formulation not being expressive enough to capture the complex biology.
This will be one of the main targets of ongoing research.

---

## C4 Classification

Isoform counts summed across both assemblies. Truth values are also summed across both haplotypes.

| Sample | Source | C4AL | C4AS | C4BL | C4BS | Tot |
|--------|--------|-----:|-----:|-----:|-----:|----:|
| HG00673 | Truth | 2 | 1 | 1 | 0 | 4 |
| | Lukasz | 2 | 1 | 1 | 0 | 4 |
| HG00733 | Truth | 2 | 0 | 1 | 0 | 3 |
| | Lukasz | 3 | 0 | 0 | 0 | 3 |
| HG03453 | Truth | 2 | 0 | 0 | 1 | 3 |
| | Lukasz | 2 | 1 | 0 | 0 | 3 |

**HG00673** — classification is correct across all four isoform types.

**HG00733** — total copy number is correct (3) but the C4B long copy is missed: the solver
produces 3×C4AL instead of 2×C4AL + 1×C4BL. Both assemblies carry strand warnings, consistent
with the inverted haplotype assignment noted above.

**HG03453** — total copy number is correct (3) but the C4B short copy is missed and replaced
by a spurious C4AS call: 2×C4AL + 1×C4AS instead of 2×C4AL + 1×C4BS. Both assemblies
carry strand warnings.

---

## Summary

| Sample | Energy | Haplotype assignment | Copy number | C4 type correct |
|--------|-------:|----------------------|-------------|-----------------|
| HG00673 | 5 | Correct | 4 ✓ | Yes ✓ |
| HG00733 | 10 | Inverted | 3 ✓ | No — C4BL lost |
| HG03453 | 9 | Partial | 3 ✓ | No — C4BS→C4AS |

HG00673 is reconstructed correctly in both haplotype structure and C4 isoform content.
HG00733 and HG03453 recover the correct total copy number but fail to correctly assign
C4A vs C4B identity, and HG00733 additionally produces an inverted haplotype assignment.
