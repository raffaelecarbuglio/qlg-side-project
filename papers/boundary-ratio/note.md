# Boundary amplitudes under one-to-five refinement in the Lorentzian EPRL model

Research note · 9 December 2026

## Question

Replace one four-simplex by five, keeping its boundary fixed. Does the finer description multiply the amplitude of every boundary state by the same number? A single amplitude cannot answer this: any change in it can be fitted by a normalization. Two nonzero amplitudes can. If their ratio changes, no single normalization fits both.

## Measurement

All ten boundary triangles carry spin 1/2. At each of the five boundary tetrahedra the four spins can be coupled to a singlet in two ways, indexed by the intermediate spin 0 or 1. We compare the state in which all five indices are 1 to the state in which all five are 0, using the cyclic pairings of Donà and Frisoni [1]. Let R denote the signed amplitude of the first state divided by that of the second. Our observable is D = 100 (|R₅/R₁| − 1), where subscripts count four-simplices. D is a change in relative amplitudes, not a probability or a percentage change in the full boundary vector.

At γ = 0.1, with internal face weight 2j+1, internal-spin cutoff K = 10 and auxiliary cutoff L = 10, the five-cell data give R₅ = −4.28107 ± 0.00996. A one-cell computation in the same pairings gives R₁ = −4.00069. The relative change is D = +7.01% with a Monte Carlo standard error of 0.25 percentage points.

## Dependence on the two cutoffs

As K increases, the ratio approaches the coarse reference at first but levels off before reaching it. Between K = 3 and K = 10, its magnitude changes by −0.0072% ± 0.0030 percentage points at L = 10. The cumulative amplitudes share their lower-spin contributions; this is why the change can be measured more precisely than either endpoint. At fixed K = 10, the offsets at L = 8, 9 and 10 are +7.16%, +7.07% and +7.01%, respectively. Neither the observed plateau nor this short sequence bounds the omitted tails.

## Data, conventions and uncertainty

The five-cell samples are the published computations of Donà and Frisoni [1,2]. We use their 20 trials at 100,000 samples per shell. For each channel we first average the cumulative amplitudes over trials, then take their ratio. For each jackknife replicate we omit one whole trial across both channels and all K values. This preserves covariance between the numerator and denominator and between nested cutoffs. The quoted errors describe sampling only.

For the coarse reference we calculate all 32 boundary coefficients with sl2cfoam-next, then change to the cyclic pairings before taking the two readings [3]. Picking the first and last entries of the untransformed tensor would measure different states. One motivation for these probes is that they resolve both independent patterns allowed by full permutation symmetry of this half-spin boundary [3]; the proportionality test itself does not require the finite-cutoff amplitudes to be exactly symmetric.

As a check on signs and normalization we separately transcribed the authors’ five-cell routing and summed all 16 admissible internal-spin assignments at K = 1/2. At L = 0 and 10 all four absolute channel amplitudes agree with the public trial means within 1.4 marginal standard errors, without fitting a scale. This is a separate contraction using the same native vertex library, not an independent implementation of that library. The historical build is not fully specified. Using the alternative representation convention written in [1] changes the L = 10 coarse reference to −4.00003 and the offset to +7.03% [3].

## What this adds

Donà and Frisoni investigated whether the internal-spin sum is finite. They computed both boundary channels, and their Eq. (16) monitors convergence in the auxiliary cutoff. The comparison here uses their published data to ask a different question: once the bulk sum has nearly stopped changing, is its boundary dependence that of one vertex? For these two states at the sampled cutoffs, the answer is no.

Changes beyond an overall factor were studied analytically in a Riemannian holomorphic model by Banburski and colleagues [4]. Li and colleagues studied the same type of move in Lorentzian EPRL at large spin [5]. Neither is a measurement of this half-spin double ratio. The present result supplies a quantitative target for a coarse-graining calculation: one overall vertex factor misses a resolved difference between these states. Its origin is not identified. One move, one boundary-spin sector and finite cutoffs do not determine a continuum limit.

## Sources and reproducibility

[1] P. Donà and P. Frisoni, Summing bulk quantum numbers with Monte Carlo in spin foam theories, Phys. Rev. D 107, 106008 (2023). https://doi.org/10.1103/PhysRevD.107.106008

[2] Authors’ data and Julia driver, Monte_Carlo_spinfoams, revision 84b375f. https://github.com/PietropaoloFrisoni/Monte_Carlo_spinfoams/tree/84b375f2a2e0d29b44dd8820953553624bb007a3

[3] Numerical tables, calibration, basis derivation and reproduction commands, qlg-side-project, revision fe3482c. https://github.com/raffaelecarbuglio/qlg-side-project/blob/fe3482cbfaa59a33a64da11e2576f3517ca7e842/docs/fivecell-public-comparison.md

[4] A. Banburski, L.-Q. Chen, L. Freidel and J. Hnybida, Pachner moves in a 4D Riemannian holomorphic spin foam model, Phys. Rev. D 92, 124014 (2015). https://doi.org/10.1103/PhysRevD.92.124014

[5] H. Li et al., Properties of the 4D spinfoam quantum geometry: Results from next-to-leading order spinfoam large-j asymptotics of the 1–5 Pachner move, Phys. Rev. D 111, 086017 (2025). https://doi.org/10.1103/PhysRevD.111.086017
