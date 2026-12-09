# Does the second local refinement still change the boundary amplitudes at L = 8?

**Yes.** At fixed internal cutoff K = 3/2, the five-to-nine-cell change in the magnitude of the cyclic boundary ratio goes from 7.6692% to 7.8852% (+0.2160 percentage points). Fitting a single overall scale to all 32 coefficients leaves a relative residual of 6.6303% at L = 8.

| Auxiliary cutoff | R₁ | R₅ | R₉ | 1→5 | 5→9 | 5→9 residual after rescaling |
|---:|---:|---:|---:|---:|---:|---:|
| 4 (local) | −4.006503 | −4.334687 | −4.667124 | +8.1913% | +7.6692% | 6.6229% |
| 8 (Levante) | −4.001583 | −4.303011 | −4.642311 | +7.5327% | +7.8852% | 6.6303% |

R is the all-1 amplitude divided by the all-0 amplitude in the calibrated cyclic boundary basis. The change from a to b is 100 × (|Rᵦ/Rₐ| − 1). The residual is min over real c of ‖Wᵦ − cWₐ‖₂ / ‖Wᵦ‖₂, reported as a percentage in the common orthonormal boundary basis. Comparing L = 4 with L = 8 at fixed cell count gives residuals of 0.3253% for five cells and 0.2240% for nine cells. The change of direction under refinement is much larger than the observed change under this cutoff step. These comparisons do not give an error bound on either cutoff tail.

The second move subdivides just the first daughter. This tests a local change of triangulation with all ten external spins fixed to 1/2, γ = 0.1 and ρ = γ(j+1). The two moves do not constitute successive uniform refinements. A nonzero difference between these finite levels neither proves nor excludes convergence. See the [pilot](ninecell-local-pilot.md) and [L = 4 study](ninecell-k3-l4.md) for conventions.

## Checks and reproducibility

- [Levante output](../benchmarks/results/ninecell-k3-l8.json), archived unchanged. The invocation reports 29 reused blocks and 14,652 s (4 h 04 min); this excludes earlier work on those blocks. The two native library hashes differ. The cluster smoke test reproduced the small-cutoff signed vectors. The comparison cannot isolate build effects from L effects.
- A separate enumeration using pair-coupling ranges checks 7,919 outer assignments, 367 distinct interfaces, all 2,567,296 grouped inner terms and 56,738,207 joint assignments. We checked all L = 8 per-interface counts and reprojected all 32 signed entries at each level at both cutoffs. This is not a second direct evaluation of the nine-cell amplitude.
- For five cells at K = 3/2 and L = 8, the [public trial data](https://github.com/PietropaoloFrisoni/Monte_Carlo_spinfoams/tree/84b375f2a2e0d29b44dd8820953553624bb007a3) give −4.29503 ± 0.01021 (20 paired trials, jackknife standard error, [method](fivecell-public-comparison.md)). The computed −4.30301 differs by 0.78 standard errors. This check applies to five cells only.

From the repository root, run `python -m benchmarks.check_ninecell_cutoffs` to audit the saved vectors and counts using NumPy and SymPy. To reproduce the cluster calculation with the configured Levante environment, use [the Slurm job](../scripts/infn_ninecell.slurm).
