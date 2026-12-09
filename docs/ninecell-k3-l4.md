# Local refinement at K = 3/2 and L = 4

The 5→9 change in the magnitude of the cyclic boundary ratio is **+7.6692%**, versus **+7.2589%** at K = 1 (+0.4103 percentage points). These numbers compare the same local refinement, boundary probes, native build and auxiliary cutoff. K only changes the range of internal spins.

| K | R₁ | R₅ | R₉ | 1→5 change in magnitude | 5→9 change in magnitude |
|---:|---:|---:|---:|---:|---:|
| 0.5 | -4.0065034 | -5.0164621 | -5.1277554 | +25.2080% | +2.2186% |
| 1 | -4.0065034 | -4.3679391 | -4.6850052 | +9.0212% | +7.2589% |
| 1.5 | -4.0065034 | -4.3346870 | -4.6671236 | +8.1913% | +7.6692% |

R is the all-1 amplitude divided by the all-0 amplitude in the calibrated cyclic boundary basis. The second change is 100 × (|R₉|/|R₅| − 1). The external spins are all 1/2, γ = 0.1, and the second move subdivides just the first daughter. See the [pilot](ninecell-local-pilot.md) for basis, vertex conventions and signs. This calculation measures the response of one boundary observable to one more local move. Three internal cutoffs at fixed L do not determine the large-K behavior, and nine cells do not establish or exclude convergence under repeated refinement.

From K = 1 to 3/2, |R₅| changes by -0.76% and |R₉| by -0.38%, yet refining from five to nine cells still changes |R| by 7.67% at K = 3/2. For this observable, the distinction between changing the cutoff and changing the mesh is now visible at a second consecutive K. The five-to-nine effect grew by 0.41 percentage points in the latest cutoff step, compared with 5.04 in the preceding step; this suggests a smaller cutoff dependence over this interval, but provides no bound on the remaining tail.

## Verification and cost

- Deterministic sum of 56,738,207 admissible joint spin assignments. Reusing the 367 distinct interface tensors gives 2,567,296 inner terms and 7,919 outer assignments. All 367 saved block counts match a separate vectorized enumeration using the same admissibility rules.
- All 32 signed coefficients at each of the three levels are finite; their projections reproduce the reported channel ratios. The one-cell value is unchanged at all three K. At K = 1/2 the pilot also checked nine-cell gluing by direct summation. We did not repeat that separate direct sum at K = 3/2.
- An external check of the **five-cell** channel ratio at the same parameters: applying the [paired-trial analysis](../benchmarks/df_public_ratios.py) to the [public data](https://github.com/PietropaoloFrisoni/Monte_Carlo_spinfoams/tree/84b375f2a2e0d29b44dd8820953553624bb007a3) gives -4.327127 ± 0.010493 (one jackknife standard error); our value is -4.334687. This does not independently check the nine-cell amplitude or bound the L cutoff error.
- Wall time 394.8 s, of which 215.5 s in 25,497 native vertex evaluations. Four OpenMP threads, one OpenBLAS thread, no previously completed interface blocks.

[Full signed coefficients and both channels at each level](../benchmarks/results/ninecell-k3-l4.json). Reproduce from the repository root with the same default-convention ρ = γ(j+1) build as the pilot:

```bash
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=4
python -m benchmarks.ninecell_local "$SL2CFOAM_LIBRARY" "$SL2CFOAM_TABLES" nine.json --two-k 3 --dl 4 --checkpoints nine-blocks
```
