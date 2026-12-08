# One-to-five EPRL amplitude: final finite-cutoff comparison

**Result.** With every boundary spin fixed to 1/2, summing over the interior of five four-simplices gives nearly the same *relative* boundary coefficients as a single four-simplex at K=1 and 3/2. Their absolute magnitudes differ greatly, and the five-cell magnitude is still changing rapidly with K. The mismatch is smallest at K=1; it does not decrease monotonically.

## Comparison

The two [Levante L=8](../benchmarks/results/assembled-k3-dl8.json) and [L=12](../benchmarks/results/assembled-k3-dl12.json) reports are marked completed. Each includes the 32 signed coefficients in both local orderings, with 7,919 admissible internal spin assignments per ordering at K=3/2. We sum the recorded contributions with maximum internal spin at most K to reconstruct the lower cutoffs. The single-cell vector uses the same boundary basis and L, and has no internal faces. See [measure and conventions](fivecell-effective-amplitude.md).

For each row, let c and w be the one-cell and five-cell vectors. The single real factor Z = (c·w)/(c·c) minimizes the Euclidean length of w − Zc. The residual is 100 × ‖w − Zc‖₂/‖w‖₂. This is a global diagnostic in an orthonormal basis: it does not impose a new amplitude normalization or give a relative error for each coefficient. Each pair below is ascending / descending.

| K | L | Best factor Z (ascending / descending), in units of 10⁻²⁷ | Residual (ascending / descending) |
|---|---:|---:|---:|
| 1/2 | 8 | 0.7468 / 0.7347 | 6.177% / 6.156% |
| 1/2 | 12 | 0.7499 / 0.7471 | 6.126% / 6.125% |
| 1 | 8 | 2.9356 / 2.8547 | 0.169% / 0.149% |
| 1 | 12 | 2.9510 / 2.9150 | 0.129% / 0.126% |
| 3/2 | 8 | 5.1430 / 4.9421 | 0.467% / 0.489% |
| 3/2 | 12 | 5.1712 / 5.0663 | 0.496% / 0.503% |

## What changes with the cutoffs?

At L=12 the five-cell norm grows by factors 3.89–3.93 from K=1/2 to 1 and 1.74–1.75 from K=1 to 3/2. Across the latter step the Euclidean distance between unit-normalized five-cell vectors is 0.00625 in both orderings (0.00623–0.00628 at L=8). Thus the last shell still matters strongly for the magnitude, although it changes the pattern of coefficients little.

At K=3/2 the raw vector changes from L=8 to 12 by 1.184% ascending and 3.074% descending, measured by max|a−b|/max(max|a|,max|b|). The ordering difference in this metric decreases from 3.904% to 2.030%. Much of this variation is overall scale: the corresponding unit-vector distances across L are 0.000058 and 0.000182. For the one-to-five residual itself, the full spread across these L values and orderings is 0.036 percentage points. The approximately 0.5% residual survives these tested variations; the spread is not an error bound on the omitted infinite tail.

## Checks and stopping point

Both new reports record the same code revision, source hashes and conventions. Recombining all three shells recovers each directly reported K=3/2 vector to relative maximum-norm tolerance 10⁻¹². Reconstructing K=1 at L=12 agrees with the earlier Levante run to better than 2 × 10⁻¹⁶ in that metric; at L=8 it agrees with the earlier local run to better than 6 × 10⁻¹⁵. The nesting check verifies the shell analysis, not an independent evaluation of the native vertex integrals.

This completes the comparison at the specified finite cutoffs. It does not show convergence as K or L goes to infinity, a boundary-independent renormalization, or stability under a second subdivision. No additional cluster runs are needed for this report.

Reproduce from the repository root (Python standard library):

```bash
python3 benchmarks/analyze_fivecell_endpoint.py
```

[Permutation analysis and signed boundary-state test](fivecell-symmetry.md)
