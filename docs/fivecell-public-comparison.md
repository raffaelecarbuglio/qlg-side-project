# Does the published five-cell ratio return to the one-cell value?

**At the sampled cutoffs, no.** For ten boundary spins 1/2, Immirzi parameter 0.1, face weight 2j+1 and auxiliary cutoff L=10, the ratio of the two published five-cell amplitudes at K=10 is −4.28107(996). Our one-cell calculation in the same cyclic boundary pairings gives −4.00069. The relative change of their magnitudes is **+7.008 ± 0.249 percentage points** (one Monte Carlo standard error only). This is one finite refinement step with fixed boundary spins.

## Inputs and definitions

- Public data: [Donà and Frisoni, Phys. Rev. D 107, 106008](https://arxiv.org/abs/2302.00072); [archive snapshot](https://github.com/PietropaoloFrisoni/Monte_Carlo_spinfoams/tree/84b375f2a2e0d29b44dd8820953553624bb007a3). We read both sets of raw cumulative CSV files, rather than extracting points from a figure. The notebook defaults to ib=0; the CSV archive includes both.
- Five-cell quantity: R = mean(A_ib=1)/mean(A_ib=0), with all five intertwiners equal within each channel. 20 trials, Nmc=100,000 per shell per trial; the authors' Julia source evaluates both channels from the same draws. Errors omit one entire trial at a time, keeping both channels and all K values paired. We use 19/20 times the sum of squared deviations of the leave-one-out estimates for the variance. The published per-amplitude std column is not used as a ratio error.
- One-cell quantity: compute the full 32 entries with sl2cfoam-next revision 052e4346028870bd76f69a3034e6cae8defb8f7f, HIGH accuracy (1), max twice-spin 200, then apply the [cyclic pairings](fivecell-homogeneous.md). The common boundary-face factor cancels. Comparing magnitudes avoids any ambiguity of a relative basis phase provided the same probes are used.
- We evaluated both the native default rho=gamma(j+1) and the paper's written rho=gamma j (Appendix A, Eqs. 26–27) on the single cell. The public driver points to a development build without a build manifest. The default build passed the independent five-cell normalization test below. Under the written convention the one-cell R at L=10 is −4.0000323, giving a +7.026% offset instead. This small sensitivity for the *one-cell reference* does not establish equivalence of the two theories.

## Results

| K at L=10 | R (five-cell) | paired standard error |
|---|---:|---:|
| 1/2 | −4.99365 | 0.01593 |
| 1 | −4.32965 | 0.01047 |
| 3/2 | −4.28858 | 0.01015 |
| 2 | −4.28259 | 0.00994 |
| 3 | −4.28138 | 0.00996 |
| 10 | −4.28107 | 0.00996 |

From K=3 to 10 the relative change in the five-cell ratio is −0.00716% ± 0.00296 percentage points (paired). The much smaller error on the change is expected: the same earlier shells appear in both totals. The closeness of these two numbers demonstrates a plateau on the measured window, not a bound for omitted K>10.

| L at K=10 | one-cell R (default) | five-cell R | offset in magnitude | MC SE (percentage points) |
|---|---:|---:|---:|---:|
| 8 | −4.00158 | −4.28795 | +7.156% | 0.251 |
| 9 | −4.00108 | −4.28410 | +7.074% | 0.250 |
| 10 | −4.00069 | −4.28107 | +7.008% | 0.249 |

## Independent check on conventions

We transcribed the public Julia driver's vertex ordering, its five 6j recouplings, internal phases and face weight into a small exact sum. We enumerated all 16 admissible internal-spin assignments at K=1/2 at L=0 and L=10 with the default native convention. The table compares our deterministic sum with the **original absolute CSV amplitudes** (no scale fit). Parentheses here give the paired-trial sample's marginal standard error of its mean.

| L | channel | exact enumeration | public mean ± SE |
|---|---:|---:|---:|
| 0 | 0 | 1.82844e−19 | (1.82982 ± 0.00497)e−19 |
| 0 | 1 | −9.27626e−19 | (−9.26616 ± 0.00735)e−19 |
| 10 | 0 | 3.42886e−18 | (3.43149 ± 0.00867)e−18 |
| 10 | 1 | −1.71526e−17 | (−1.71357 ± 0.00128)e−17 |

The largest absolute discrepancy is 1.4 standard errors. This checks both channel signs and relative normalization on the fine side, not every K or the historical build identity. At finite L, putting the external tetrahedron in a different native position need not produce the same result. For example, simply using our repository's ascending five-cell ordering and projecting afterwards gives R≈−3.97915 for K=1/2, L=0, gamma=0.1, versus −5.07333 from explicit cyclic routing. We therefore use the authors' actual routing for the independent check and their actual CSVs for the main result. This comparison with gamma=0.1 must not be joined to the earlier gamma=1.2 series as if it extended the same run.

## Reproduce

From the repository root, with the dependencies for the five-cell benchmarks installed:

```bash
git clone https://github.com/PietropaoloFrisoni/Monte_Carlo_spinfoams.git author-data
git -C author-data checkout 84b375f2a2e0d29b44dd8820953553624bb007a3
python benchmarks/df_public_ratios.py author-data
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=4
python -m benchmarks.df_onecell "$SL2CFOAM_LIBRARY" "$SL2CFOAM_TABLES" --dl 8 9
python -m benchmarks.df_onecell "$SL2CFOAM_LIBRARY" "$SL2CFOAM_TABLES" --dl 0 10 --control
```

The last command checks the two calibration cutoffs as well as computing the single cell. For the written rho convention use a separate gj build and omit --control (the all-half-spin coarse reference never needs zero physical spins). Tables used here: fastwigxj 3j/6j max-E 40/32, WIGXJPF 1.13, FASTWIGXJ 1.4.1, OpenBLAS 0.3.29. The scripts use temporary isolated booster directories. No new cluster campaign or fit in either cutoff is required.
