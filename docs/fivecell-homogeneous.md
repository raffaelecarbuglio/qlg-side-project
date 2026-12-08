# Can two homogeneous readings resolve the five-cell boundary shape?

**Yes in the coupling scheme of Donà and Frisoni; no if we just take entries 0 and 31 of our archive.** Homogeneous means choosing the same intermediate spin on each tetrahedron. One must still specify which two legs are coupled first on each tetrahedron.

## Independent exact construction

Write [ab] for the antisymmetric two-spin tensor. A basis of four-leg singlets is A=[12][34]/2 and 2B−A with B=[13][24]/2. The third pairing is B−A. The two basis vectors are orthogonal with squared norms 1 and 3. Swapping the first two or last two legs acts by diag(−1,1); swapping the middle two sends A to B and hence acts by the rational matrix [[1,3],[1,−1]]/2 (columns are images). These give every change of pairing without evaluating Wigner symbols.

Apply the four adjacent swaps of simplex labels to the five factors, including the sign for reversing a directed spin-half edge. Solving the four invariance equations simultaneously over the rationals yields exactly two independent patterns. In orthonormal coordinates let P be the projector onto their span. For two unit probes, let Q have their transposes as rows. The Gram matrix G=QPQᵀ has rank equal to the number of observable symmetric directions. In archive order the probes 00000 and 11111 give G=diag(13/80,0): the second is orthogonal to the entire invariant plane.

## The paper uses a different set of pairings

[Donà and Frisoni, Eqs. (11), (22)–(23)](https://arxiv.org/pdf/2302.00072) specify the five vertices and the local 15j convention. Number the five factors in (11) cyclically from 0 to 4. At factor t the four external legs go to neighbors t+1,t+2,t+3,t+4 modulo 5. The intermediate spin pairs the first two against the last two. The script derives these neighbor orders from shared bulk faces, rather than assuming a drawing orientation. Swapping legs within a pair may change a probe's overall sign; it does not change the rank or the fractional change of a fine/coarse ratio.

With normalized local states and the phases in the script the Gram matrix is [[7,−3√3],[−3√3,21]]/128. Its determinant is **15/2048**. Thus any exactly invariant vector with these two readings y is recovered as P Qᵀ G⁻¹ y. The columns of this reconstruction matrix are the two exact patterns (printed by the script); their readings are (1,0) and (0,1). For example the archive entries 00000 and 00101 of the reconstructed vector are respectively −(y₀+3√3 y₁)/5 and (7y₀+√3 y₁)/5. Two readings cannot recover a general nonsymmetric vector; the other coefficients provide a test of symmetry itself.

## Check on existing EPRL data

Let R be the all-1 amplitude divided by the all-0 amplitude in the paper's pairings. Table: 100(R_five/R_one−1), taken on the **full** archived vectors after changing the local bases. Multiplying either probe by a fixed nonzero normalization leaves the double ratio unchanged.

| K | L=8 ascending / descending | L=12 ascending / descending |
|---|---:|---:|
| 1/2 | +15.55% / +15.37% | +15.35% / +15.30% |
| 1 | +0.37% / +0.30% | +0.29% / +0.27% |
| 3/2 | −0.98% / −1.04% | −1.05% / −1.07% |

Projecting both amplitudes first gives −1.061% / −1.074% in the final row at L=12. The double ratio and the previously measured ~0.5% vector residual have different normalizations. This table uses our dynamics and cutoffs; it is not a new measurement from the authors’ data. Their reported study used γ=0.1 and nominal Δl=10 and examined the magnitude as a function of the bulk cutoff. Establishing agreement in dynamics requires a matched coarse reference, parameters, conventions and uncertainty on the ratio. An uncertainty on a single amplitude is not an uncertainty on the ratio.

This rules out a claim that mixed entries are *necessary* to detect a rotation within this fully symmetric sector. It does not imply the old work reported the rotation, that the full EPRL vector has exact permutation symmetry at finite cutoff, or that the change survives cutoff removal.

Reproduce from the repository root with `python benchmarks/fivecell_homogeneous.py` (SymPy and NumPy). [Earlier symmetry audit](fivecell-symmetry.md).

[Follow-up: paired public trials and a matched one-cell reference](fivecell-public-comparison.md).
