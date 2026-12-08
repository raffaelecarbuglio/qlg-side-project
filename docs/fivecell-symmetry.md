# Which part of the one-to-five residual does permutation symmetry allow?

This audit analyzes the [completed finite-cutoff scan](fivecell-endpoint.md) without new simulations. It uses the two archived K=3/2 runs, the coarse vector at each L, and the cumulative physical-spin shells. All ten boundary triangle spins are 1/2.

## Relabelling the boundary

Five tetrahedra each have two orthonormal intertwiner states. For each permutation of the five simplex vertices, permute the tetrahedra, permute the four incident triangles at each tetrahedron and recouple the local basis by its magnetic-index overlaps. Omitting these overlaps would give a different representation. Reversing a directed half-spin edge contributes a minus sign from its antisymmetric invariant tensor; the product is the parity of the tetrahedron permutation for this complete boundary graph.

Averaging these 32 by 32 orthogonal matrices gives the projector P onto the fully symmetric subspace. As a dimension check, the traces for the identity, transpositions, double transpositions, 3-cycles, (3,2)-cycles, 4-cycles and 5-cycles are respectively 32, 0, 8, 2, 0, 0, 2. Weighting by the class sizes 1, 10, 15, 20, 20, 30, 24 and dividing by 120 gives **two invariant directions**. Even permutations alone leave four directions: two fully invariant and two changing sign under odd permutations. Thus the shape is not forced even by full symmetry. This is a decomposition in the specified edge convention, not an assumption that odd permutations must be exact dynamical symmetries at finite cutoff.

The code checks the representation composition law against generators, projector symmetry and idempotence; the archived half-spin BF control lies in the fully invariant plane to relative Euclidean precision better than 2e-15. All percentages below refer to vector norms, not to the relative error of individual entries.

## Where the residual lies

Let r = w − Zc, where c is the single-cell vector, w the five-cell vector, and Z the least-squares scale factor from the endpoint report. At K=3/2 the fraction ‖Pr‖²/‖r‖² is **99.939% ascending / 99.706% descending at L=12**, and **99.117% / 98.657% at L=8**. An explanation based only on leakage outside the symmetric plane therefore misses nearly all of the observed residual. This does not control cutoff effects *within* that plane.

The angle from Pc to Pw distinguishes a deviation in one direction from a deviation in the other. We orient the plane once by the projections of the canonical binary basis entries 00000 and 00101 (Gram–Schmidt in this order). Reversing this choice reverses all signs, not the crossing. Values in degrees, ascending / descending:

| K | L=8 | L=12 |
|---|---:|---:|
| 1/2 | −3.541 / −3.529 | −3.512 / −3.512 |
| 1 | −0.093 / −0.079 | −0.074 / −0.071 |
| 3/2 | +0.267 / +0.278 | +0.284 / +0.288 |

The new contributions with maximum internal spin exactly 1 and exactly 3/2 each point to the positive side of the coarse direction. For example, their separate ascending angles at L=12 are +1.099° and +0.760°. The negative first shell is partly cancelled; the cumulative vector passes the coarse direction. Three K values do not determine the subsequent trend.

## A boundary state chosen without fitting the fine amplitudes

In that plane choose a unit vector perpendicular to the projected L=12 one-cell amplitude, with orientation as above. Freeze this state for both L values. Its signed amplitude divided by the norm of the entire corresponding amplitude vector (times 100) is:

| K | L=8 ascending / descending | L=12 ascending / descending |
|---|---:|---:|
| 1/2 | −6.142 / −6.121 | −6.126 / −6.125 |
| 1 | −0.128 / −0.103 | −0.129 / −0.123 |
| 3/2 | +0.500 / +0.520 | +0.496 / +0.502 |

The coarse response is zero by construction at L=12 and +0.0348% at L=8. Any multiple of the L=12 coarse amplitude still gives zero on this state. These are signed amplitudes relative to a vector norm, not probabilities. This probe uses only the coarse result to define the state, but it is a retrospective analysis and the two frames share numerical ingredients.

## Interpretation and next question

At the sampled cutoffs the nearly common scale is not a group-theoretic identity. The sign reversal identifies cancellation as the reason for the especially close K=1 alignment. Systematic error in the invariant plane and the omitted physical and auxiliary tails remain open. No continuum extrapolation follows. For context, [Donà and Frisoni](https://arxiv.org/abs/2302.00072) studied the same diagram with equal boundary intertwiners; direct comparison requires matching the basis, measure and parameters.

A bounded follow-up, if pursued, is to evaluate the *same frozen probe* on only the next physical shell max(j)=2, and compare the accumulated response at the two auxiliary cutoffs. The prior hypothesis to test is whether the transverse contributions keep the same sign or turn back. Projecting the observable need not make computing the native tensors cheaper; estimate work before submission. A complementary test would change a boundary spin assignment to reduce the permutation symmetry and ask whether near-proportionality persists.

Reproduce with NumPy and SymPy from the repository root:

```bash
python benchmarks/fivecell_symmetry.py
```

[Exact follow-up: what the two homogeneous readings can distinguish](fivecell-homogeneous.md).
