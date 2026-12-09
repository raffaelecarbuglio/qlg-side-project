# One local second refinement: one, five and nine cells

**Both local moves increase the magnitude of the same boundary ratio** at every sampled pair of cutoffs. The 5→9 percentage grows markedly when K goes from 1/2 to 1; we have no physical-cutoff plateau for nine cells here. These are deterministic finite sums, not Monte Carlo estimates.

## Setup

Ten fixed external spins j=1/2; γ=0.1; native default ρ=γ(j+1), HIGH accuracy, 200 maximum twice-spin, OpenBLAS with one BLAS thread and four OpenMP threads. Unit internal-edge measure, internal faces weighted by 2j+1, fixed common boundary factor 32. R is the all-1 amplitude divided by the all-0 amplitude in the previously calibrated cyclic boundary basis. This is the same boundary observable and parameter choice as in the [public-data comparison](fivecell-public-comparison.md); every row below compares all three levels at the **same** K and L. The one-cell value is independent of K.

The first center is 5, the second is 6. Starting from the external labels (4,3,2,1,0) in cyclic order, the native tuple for daughter t puts the new center first, followed by the four remaining parent labels in cyclic order starting at t+1. The first daughter (5,3,2,1,0) is selected and the same prescription used inside it. The coarse native reference uses vertex order (0,1,2,3,4), as in the calibrated calculation. All contractions use the canonical sorted boundary tetrahedron and face basis before applying the cyclic probes.

| K | L | R₁ | R₅ | R₉ | 1→5 magnitude change | 5→9 magnitude change |
|---:|---:|---:|---:|---:|---:|---:|
| 0.5 | 0 | -4.04145 | -5.07333 | -5.14637 | +25.53% | +1.44% |
| 0.5 | 1 | -4.02950 | -5.04982 | -5.13851 | +25.32% | +1.76% |
| 0.5 | 2 | -4.01540 | -5.03307 | -5.13297 | +25.34% | +1.98% |
| 0.5 | 4 | -4.00650 | -5.01646 | -5.12776 | +25.21% | +2.22% |
| 1 | 0 | -4.04145 | -4.53565 | -4.80856 | +12.23% | +6.02% |
| 1 | 1 | -4.02950 | -4.45787 | -4.75354 | +10.63% | +6.63% |
| 1 | 2 | -4.01540 | -4.41115 | -4.71858 | +9.86% | +6.97% |
| 1 | 4 | -4.00650 | -4.36794 | -4.68501 | +9.02% | +7.26% |

The [K = 3/2 follow-up](ninecell-k3-l4.md) extends the L = 4 comparison to a third internal cutoff.

## Checks and cost

- Keep all 32 external intertwiner coefficients. For the grouped sum, first sum over the ten new internal face spins and the internal intertwiners of the selected daughter, leaving its five tetrahedral indices open. Store this tensor once for each distinct ten-spin interface. The old internal faces get their weights exactly once in the outer sum.
- At K=1/2, also sum all 256 assignments with the nine native tensors contracted directly. Independently compute the orientation signs by multiplying epsilon matrices around each strand. The largest max-component discrepancy divided by the maximum absolute nine-cell coefficient, over all four L values, was 8.4e-17. Both implementations share native vertices and admissibility rules; this is a gluing check, not an independent EPRL backend.
- At K=1 the grouped sum includes all 391,217 joint assignments. It needs 43,591 distinct inner assignments across 81 interface-spin configurations. Changing the selected daughter by one cyclic position at L=2 changes R₉ by at most 6.2e-15 in absolute value at either K.
- The five-cell L=0, K=1/2 ratio reproduces the separate direct transcription of the published routing (−5.07332752). At K=1/2 and 1 we also checked the five-cell ratios against the public trial means at the same four auxiliary cutoffs.
- K=1, L=4 took 44.6 s in this local run, including 38.9 s for 1725 distinct native tensors. Timing depends on hardware and cache state; it is not a forecast for larger cutoffs or for 25 cells.

The 5→9 move refines only one daughter and breaks the symmetry among the original five cells. A smaller change per move would not in itself demonstrate convergence under uniform refinement. K controls the physical-spin cutoff, not refinement depth; L truncates auxiliary spins. Neither tail is bounded here.

[Full signed vectors, timings and rotated-child check](../benchmarks/results/ninecell-local-pilot.json). From the repository root with the usual native dependencies and a default-convention build:

```bash
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=4
python -m benchmarks.ninecell_local "$SL2CFOAM_LIBRARY" "$SL2CFOAM_TABLES" nine.json --two-k 1 2 --dl 0 1 2 4
python -m benchmarks.ninecell_local "$SL2CFOAM_LIBRARY" "$SL2CFOAM_TABLES" rotated.json --two-k 1 2 --dl 2 --child 1
```
