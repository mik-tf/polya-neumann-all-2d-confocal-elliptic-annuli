import PolyaNeumannConfocal2D.GluingCover
import PolyaNeumannConfocal2D.Manifest
import PolyaNeumannConfocal2D.FocalSlit
import PolyaNeumannConfocal2D.EllipticCoordinates

/-!
# Master theorem

Assembles the exact rational gluing with the counting and slit lemmas.

The certificate bound of each piece (thin staircase, outer bands, the two
compact block families, the thirteen final strips) is a hypothesis, namely the
output of the interval-arithmetic certificate on that piece.  Under those
hypotheses, `N_N ≥ W` holds at every `(μ₁, h)` with `μ₁ ≥ 0`, `h ≥ 0`, which
includes the focal slit `μ₁ = 0`, and the open-core area is at most the total area of the final strips.
-/

namespace PolyaNeumannConfocal2D

/-- The exact rationals as an ordered carrier, `ι n = n / 10^9`. -/
instance ratCarrier : OrdCarrier Rat where
  le := fun a b => a ≤ b
  le_trans := fun h1 h2 => Rat.le_trans h1 h2
  le_total := fun a b => Rat.le_total
  ι := fun n => (n : Rat) / 1000000000
  ι_mono := fun {a b} h => by
    have h' : (a : Rat) ≤ (b : Rat) := by exact_mod_cast h
    show (a : Rat) / 1000000000 ≤ (b : Rat) / 1000000000
    grind

/-- Certificate output on a point: `Wf` is the Weyl term, `NN` the Neumann count. -/
def Good (Wf : Rat → Rat → Rat) (NN : Rat → Rat → Nat) (m h : Rat) : Prop :=
  Wf m h ≤ (NN m h : Rat)

/-- **Master theorem (counting).**  If every certified piece satisfies
`W ≤ N_N`, then `W ≤ N_N` at every `(μ₁, h)` with `μ₁, h ≥ 0`. -/
theorem master_counting (Wf : Rat → Rat → Rat) (NN : Rat → Rat → Nat)
    (hThin : ∀ b ∈ thinStaircase, ∀ x y : Rat, b.Mem x y → Good Wf NN x y)
    (hOuter : ∀ b ∈ outerBands, ∀ x y : Rat, b.Mem x y → Good Wf NN x y)
    (hA : ∀ b ∈ compactBlocksA, ∀ x y : Rat, b.Mem x y → Good Wf NN x y)
    (hB : ∀ b ∈ compactBlocksB, ∀ x y : Rat, b.Mem x y → Good Wf NN x y)
    (hS : ∀ b ∈ finalStrips, ∀ x y : Rat, b.Mem x y → Good Wf NN x y)
    (m h : Rat) (hm : 0 ≤ m) (hh : 0 ≤ h) :
    Wf m h ≤ (NN m h : Rat) := by
  have z : (OrdCarrier.ι 0 : Rat) = 0 := by
    show ((0 : Nat) : Rat) / 1000000000 = 0
    grind
  have hm' : OrdCarrier.le (OrdCarrier.ι 0 : Rat) m := by
    show (OrdCarrier.ι 0 : Rat) ≤ m
    rw [z]; exact hm
  have hh' : OrdCarrier.le (OrdCarrier.ι 0 : Rat) h := by
    show (OrdCarrier.ι 0 : Rat) ≤ h
    rw [z]; exact hh
  exact master_gluing (Good Wf NN) hThin hOuter hA hB hS m h hm' hh'

/-- **Master theorem (Neumann Pólya, all 2D confocal elliptic annuli).**
Under the certificate hypotheses, `N_N - W ≥ 0` for every annulus
`Ω(μ₁, μ₁ + h)`, `μ₁ ≥ 0`, `h > 0` (the case `μ₁ = 0` being the focal slit),
and the open-core area is at most the total area of the final strips (no
open-core area remains uncovered). -/
theorem neumann_polya_all_confocal_annuli (Wf : Rat → Rat → Rat) (NN : Rat → Rat → Nat)
    (hThin : ∀ b ∈ thinStaircase, ∀ x y : Rat, b.Mem x y → Good Wf NN x y)
    (hOuter : ∀ b ∈ outerBands, ∀ x y : Rat, b.Mem x y → Good Wf NN x y)
    (hA : ∀ b ∈ compactBlocksA, ∀ x y : Rat, b.Mem x y → Good Wf NN x y)
    (hB : ∀ b ∈ compactBlocksB, ∀ x y : Rat, b.Mem x y → Good Wf NN x y)
    (hS : ∀ b ∈ finalStrips, ∀ x y : Rat, b.Mem x y → Good Wf NN x y) :
    (∀ m h : Rat, 0 ≤ m → 0 < h → Wf m h ≤ (NN m h : Rat)) ∧ Manifest.openCoreArea6 ≤ 2215875 := by
  refine ⟨fun m h hm hh => master_counting Wf NN hThin hOuter hA hB hS m h hm (Rat.le_of_lt hh), ?_⟩
  exact Manifest.core_covered

/-- **Slit by limit.**  The bound at the focal slit also follows from the bound
for `μ₁ > 0` via continuity of `W` and the slit count dominating nearby counts. -/
theorem slit_from_annuli (Wf : Rat → Rat → Rat) (NN : Rat → Rat → Nat) (h : Rat)
    (hcont : ContAt (fun m => Wf m h) 0) (δ : Rat) (hδ : 0 < δ)
    (hsmall : ∀ m : Rat, 0 < m → m < δ →
      Wf m h ≤ (NN m h : Rat) ∧ NN m h ≤ NN 0 h) :
    Wf 0 h ≤ (NN 0 h : Rat) :=
  slit_bound_of_limit (W := fun m => Wf m h) (N := fun m => NN m h) hcont δ hδ hsmall

end PolyaNeumannConfocal2D
