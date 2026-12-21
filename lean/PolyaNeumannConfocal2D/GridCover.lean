/-!
# Order-abstract grid covering

A point of an ordered carrier `α` is located inside a finite grid of cells, and a
decidable check on natural-number endpoints (kernel `decide`, no compiled-code evaluation)
transfers to every point of `α`.  Endpoints are natural numbers `n` standing for
the value `ι n`, where `ι : Nat → α` is monotone.  An endpoint `none` stands for
`+∞`.

Nothing here is specific to the Neumann Pólya problem: this is the exact
combinatorial engine behind the gluing theorem.
-/

namespace PolyaNeumannConfocal2D

/-- Ordered carrier with a monotone embedding of the natural numbers. -/
class OrdCarrier (α : Type) where
  le : α → α → Prop
  le_trans : ∀ {a b c : α}, le a b → le b c → le a c
  le_total : ∀ a b : α, le a b ∨ le b a
  ι : Nat → α
  ι_mono : ∀ {a b : Nat}, a ≤ b → le (ι a) (ι b)

namespace OrdCarrier
variable {α : Type} [OrdCarrier α]

/-- `x ≤ hi` where `none` means `+∞`. -/
def LeHi (x : α) : Option Nat → Prop
  | none => True
  | some n => le x (ι n)

/-- Cell list of a grid: consecutive endpoints, last cell unbounded. -/
def cells : List Nat → List (Nat × Option Nat)
  | [] => []
  | [a] => [(a, none)]
  | a :: b :: t => (a, some b) :: cells (b :: t)

/-- One-dimensional location: a point above the first grid line lies in a cell. -/
theorem locate : ∀ (l : List Nat) (a : Nat) (x : α), le (ι a) x →
    ∃ c ∈ cells (a :: l), le (ι c.1) x ∧ LeHi x c.2
  | [], a, x, h => ⟨(a, none), by simp [cells], h, trivial⟩
  | b :: t, a, x, h => by
    rcases le_total x (ι b) with hx | hx
    · exact ⟨(a, some b), by simp [cells], h, hx⟩
    · obtain ⟨c, hc, h1, h2⟩ := locate t b x hx
      exact ⟨c, by simp [cells, hc], h1, h2⟩

/-- Upper-end comparison on endpoints: `hi ≤ hi'`. -/
def leHiB : Option Nat → Option Nat → Bool
  | _, none => true
  | none, some _ => false
  | some a, some b => decide (a ≤ b)

theorem LeHi_trans {x : α} {h h' : Option Nat} (hx : LeHi x h) (hh : leHiB h h' = true) :
    LeHi x h' := by
  cases h' with
  | none => trivial
  | some b =>
    cases h with
    | none => simp [leHiB] at hh
    | some a =>
      simp [leHiB] at hh
      exact le_trans hx (ι_mono hh)

/-- A closed box in the `(μ₁, h)` plane with natural-number endpoints and optional
infinite upper ends. -/
structure Box where
  m0 : Nat
  m1 : Option Nat
  h0 : Nat
  h1 : Option Nat
  deriving Repr, DecidableEq

/-- Point membership of a box. -/
def Box.Mem (b : Box) (x y : α) : Prop :=
  le (ι b.m0) x ∧ LeHi x b.m1 ∧ le (ι b.h0) y ∧ LeHi y b.h1

/-- Decidable check that a grid cell lies inside a box. -/
def Box.CoversCell (b : Box) (c1 c2 : Nat × Option Nat) : Bool :=
  decide (b.m0 ≤ c1.1) && leHiB c1.2 b.m1 && decide (b.h0 ≤ c2.1) && leHiB c2.2 b.h1

/-- The kernel-checked covering statement on a grid. -/
def GridCovered (bs : List Box) (gm gh : List Nat) : Prop :=
  ∀ c1 ∈ cells gm, ∀ c2 ∈ cells gh, ∃ b ∈ bs, b.CoversCell c1 c2 = true

theorem mem_of_covers {b : Box} {c1 c2 : Nat × Option Nat} {x y : α}
    (hc : b.CoversCell c1 c2 = true)
    (h1 : le (ι c1.1) x) (h2 : LeHi x c1.2) (h3 : le (ι c2.1) y) (h4 : LeHi y c2.2) :
    b.Mem x y := by
  simp only [Box.CoversCell, Bool.and_eq_true, decide_eq_true_eq] at hc
  obtain ⟨⟨⟨ha, hb⟩, hc'⟩, hd⟩ := hc
  exact ⟨le_trans (ι_mono ha) h1, LeHi_trans h2 hb, le_trans (ι_mono hc') h3, LeHi_trans h4 hd⟩

/-- Every point above the grid origin lies in some box, given the grid check. -/
theorem cover_of_grid {bs : List Box} {m0 : Nat} {gm : List Nat} {h0 : Nat} {gh : List Nat}
    (hg : GridCovered bs (m0 :: gm) (h0 :: gh)) (x y : α)
    (hx : le (ι m0) x) (hy : le (ι h0) y) : ∃ b ∈ bs, b.Mem x y := by
  obtain ⟨c1, hc1, a1, a2⟩ := locate gm m0 x hx
  obtain ⟨c2, hc2, b1, b2⟩ := locate gh h0 y hy
  obtain ⟨b, hb, hcov⟩ := hg c1 hc1 c2 hc2
  exact ⟨b, hb, mem_of_covers hcov a1 a2 b1 b2⟩

end OrdCarrier
end PolyaNeumannConfocal2D
