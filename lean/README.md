# PolyaNeumannConfocal2D

Lean 4 (v4.36.0, no Mathlib) formalization of the structure of the proof that
the Neumann Polya conjecture holds for all 2D confocal elliptic annuli,
including the focal slit (inner boundary degenerating to the segment between the foci).

Zero sorry, zero admit, zero compiled-code evaluation, zero custom axioms.
`AxiomsCheck.lean` prints axioms for the main theorems: only `propext`,
`Classical.choice`, `Quot.sound` appear (some theorems need fewer).

## Proved versus hypothesis

Proved in Lean: the exact-rational gluing cover (kernel `decide`), the manifest
arithmetic, the confocal metric, Jacobian, area and Weyl identities, the Hermite
floor identity, the 1D Neumann count and sum-of-products bound, the
continuity and limit lemma for the slit, and outer-radius monotonicity.

Entering as typed hypotheses (not proved here): the integral calculus facts
(fundamental theorem of calculus for the angular and radial integrals, in the
`Calculus` structure) and the per-box numerical certificate bounds (`Good` on
every certified box). The master theorems are conditional on those certificate outputs.

## Modules

- `GridCover`: order-abstract grid covering with a kernel-checked decision.
- `BoxData`: certified boxes (thin staircase, outer bands, compact blocks, 13 final strips), scaled by 10^9.
- `GluingCover`: `grid_ok`, `glue_cover`, `master_gluing`.
- `Manifest`: certificate numbers as exact values (slab count 4,345,116,346; 14,377 leaves; 13 strips; minimum slack 5.968e-06; open-core area at most the total strip area).
- `EllipticCoordinates`: metric factor sinh^2 mu + sin^2 nu, orthogonality, Jacobian, area identity, Weyl term k^2 S / 8.
- `NeumannCounting`: Hermite floor, 1D count, sum-of-products lower bound.
- `FocalSlit`: continuity lemmas, limit lemma, slit multiplicity 4, outer monotonicity.
- `MasterAssembly`: `neumann_polya_all_confocal_annuli`, `slit_from_annuli`.

## Build

    lake build
    lake env lean AxiomsCheck.lean
    ulimit -s unlimited && lake env leanchecker PolyaNeumannConfocal2D.<Module>
