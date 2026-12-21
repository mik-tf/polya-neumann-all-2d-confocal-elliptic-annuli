import PolyaNeumannConfocal2D.BoxData

/-!
# Gluing: the certified regions cover the whole half-plane

The kernel-checked grid statement `grid_ok` (plain `decide +kernel`, no
compiled-code evaluation) says that every cell of the grid spanned by all box endpoints
lies inside a single certified box.  `cover_of_grid` then transfers this to
every point `(μ₁, h)` with `μ₁ ≥ 0`, `h ≥ 0` of any ordered carrier with a
monotone embedding of the naturals (in particular the exact rationals).
-/

namespace PolyaNeumannConfocal2D
open OrdCarrier

/-- Grid lines in the `μ₁` direction (all box endpoints, strictly increasing, after the origin). -/
def gridM : List Nat :=
  [75000000, 150000000, 250000000, 300000000, 350000000, 425000000, 500000000, 550000000, 650000000, 750000000, 812500000, 850000000, 875000000, 1000000000, 1100000000, 1200000000, 1350000000, 1500000000, 1900000000, 2300000000, 2400000000]

/-- Grid lines in the `h` direction (all box endpoints, strictly increasing, after the origin). -/
def gridH : List Nat :=
  [150000000, 150499999, 150500000, 164000000, 164999999, 165000000, 220000000, 224000000, 224999999, 225000000, 290000000, 294999999, 295000000, 307000000, 308000000, 375000000, 379999999, 380000000, 440000000, 444999999, 445000000, 560000000, 564999999, 565000000, 589000000, 590000000, 640000000, 649999999, 650000000, 699000000, 700000000, 750000000, 800000000, 1000000000, 1100000000, 1200000000, 1250000000, 1449000000, 1450000000, 1500000000, 1680000000, 2100000000, 2125000000, 2600000000, 2780000000, 2800000000, 2900000000, 3000000000, 3200000000, 3300000000, 3450000000, 3650000000, 3800000000, 3950000000, 4000000000, 4070000000, 4100000000, 4250000000, 4350000000, 4650000000, 4800000000, 4850000000, 5050000000, 5550000000, 6200000000]

instance (bs : List Box) (gm gh : List Nat) : Decidable (GridCovered bs gm gh) := by
  unfold GridCovered; infer_instance

/-- Exact covering check on all grid cells, by kernel evaluation. -/
theorem grid_ok : GridCovered allBoxes (0 :: gridM) (0 :: gridH) := by decide +kernel

/-- **Gluing theorem (geometry).**  Every point with `μ₁ ≥ 0`, `h ≥ 0` lies in a
certified box. -/
theorem glue_cover {α : Type} [OrdCarrier α] (x y : α)
    (hx : OrdCarrier.le (OrdCarrier.ι 0) x) (hy : OrdCarrier.le (OrdCarrier.ι 0) y) :
    ∃ b ∈ allBoxes, b.Mem x y :=
  cover_of_grid grid_ok x y hx hy

/-- **Master gluing theorem.**  If the counting bound `good μ₁ h` (meaning
`N_N ≥ W`) holds on every point of each certified family, then it holds
everywhere. -/
theorem master_gluing {α : Type} [OrdCarrier α] (good : α → α → Prop)
    (hThin : ∀ b ∈ thinStaircase, ∀ x y, b.Mem x y → good x y)
    (hOuter : ∀ b ∈ outerBands, ∀ x y, b.Mem x y → good x y)
    (hA : ∀ b ∈ compactBlocksA, ∀ x y, b.Mem x y → good x y)
    (hB : ∀ b ∈ compactBlocksB, ∀ x y, b.Mem x y → good x y)
    (hS : ∀ b ∈ finalStrips, ∀ x y, b.Mem x y → good x y)
    (x y : α) (hx : OrdCarrier.le (OrdCarrier.ι 0) x) (hy : OrdCarrier.le (OrdCarrier.ι 0) y) :
    good x y := by
  obtain ⟨b, hb, hm⟩ := glue_cover x y hx hy
  simp only [allBoxes, List.mem_append] at hb
  rcases hb with ((( hb | hb) | hb) | hb) | hb
  · exact hThin b hb x y hm
  · exact hOuter b hb x y hm
  · exact hA b hb x y hm
  · exact hB b hb x y hm
  · exact hS b hb x y hm

end PolyaNeumannConfocal2D
