import PolyaNeumannConfocal2D.NeumannCounting
import PolyaNeumannConfocal2D.EllipticCoordinates

/-!
# The focal slit `μ₁ = 0` and outer-radius monotonicity

* `ContAt`: epsilon-delta continuity over the rationals, closed under the
  operations used (`2 μ`, difference, constant multiples).
* `S_continuous`, `W_continuous`: `S(μ₁) = sinh 2μ₂ - sinh 2μ₁` and
  `W = k² S / 8` are continuous at `μ₁ = 0` once `sinh` is.
* `slit_bound_of_limit`: a bound `W ≤ N` holding for small `μ₁ > 0`, together
  with `N(μ₁) ≤ N(0)` (the slit region contains the limit of the annuli in
  the counting sense), gives `W(0) ≤ N(0)`.
* `slit_faces`: the slit has two faces each contributing `2`, so `I(0) = 4`.
* `count_mono_outer`: the Neumann count is nondecreasing in `μ₂`, from the
  monotone Prüfer phase.
-/

namespace PolyaNeumannConfocal2D

/-- Absolute value on the rationals. -/
def qabs (x : Rat) : Rat := if x < 0 then -x else x

theorem qabs_lt_iff {x e : Rat} : qabs x < e ↔ -e < x ∧ x < e := by
  unfold qabs; split <;> grind

/-- Epsilon-delta continuity at a point. -/
def ContAt (f : Rat → Rat) (a : Rat) : Prop :=
  ∀ e : Rat, 0 < e → ∃ d : Rat, 0 < d ∧ ∀ x : Rat, qabs (x - a) < d → qabs (f x - f a) < e

theorem contAt_const (c a : Rat) : ContAt (fun _ => c) a := by
  intro e he
  refine ⟨1, by grind, fun x _ => ?_⟩
  rw [qabs_lt_iff]; grind

theorem contAt_id (a : Rat) : ContAt (fun x => x) a := by
  intro e he
  exact ⟨e, he, fun x hx => hx⟩

theorem contAt_sub {f g : Rat → Rat} {a : Rat} (hf : ContAt f a) (hg : ContAt g a) :
    ContAt (fun x => f x - g x) a := by
  intro e he
  obtain ⟨d1, h1, p1⟩ := hf (e / 2) (by grind)
  obtain ⟨d2, h2, p2⟩ := hg (e / 2) (by grind)
  refine ⟨if d1 < d2 then d1 else d2, by split <;> grind, fun x hx => ?_⟩
  have hx1 : qabs (x - a) < d1 := by
    have : (if d1 < d2 then d1 else d2) ≤ d1 := by split <;> grind
    unfold qabs at hx ⊢; split at hx <;> split <;> grind
  have hx2 : qabs (x - a) < d2 := by
    have : (if d1 < d2 then d1 else d2) ≤ d2 := by split <;> grind
    unfold qabs at hx ⊢; split at hx <;> split <;> grind
  have q1 := (qabs_lt_iff).1 (p1 x hx1)
  have q2 := (qabs_lt_iff).1 (p2 x hx2)
  rw [qabs_lt_iff]; grind

theorem contAt_comp_two_mul {f : Rat → Rat} {a : Rat} (hf : ContAt f (2 * a)) :
    ContAt (fun x => f (2 * x)) a := by
  intro e he
  obtain ⟨d, hd, p⟩ := hf e he
  refine ⟨d / 2, by grind, fun x hx => p (2 * x) ?_⟩
  have := (qabs_lt_iff).1 hx
  rw [qabs_lt_iff]; grind

theorem contAt_mul_const {f : Rat → Rat} {a : Rat} (c : Rat) (hc : 0 < c) (hf : ContAt f a) :
    ContAt (fun x => c * f x) a := by
  intro e he
  obtain ⟨d, hd, p⟩ := hf (e / c) (by
    have hi : 0 < c⁻¹ := Rat.inv_pos.2 hc
    have := Rat.mul_pos he hi
    grind)
  refine ⟨d, hd, fun x hx => ?_⟩
  have q := (qabs_lt_iff).1 (p x hx)
  have h1 : -(e / c) * c = -e := by
    grind
  have h2 : e / c * c = e := by grind
  rw [qabs_lt_iff]
  have := Rat.mul_lt_mul_of_pos_left q.1 hc
  have := Rat.mul_lt_mul_of_pos_left q.2 hc
  grind

/-- `μ₁ ↦ sinh 2μ₂ - sinh 2μ₁` is continuous at `0` when `sinh` is. -/
theorem S_continuous (sinh : Rat → Rat) (μ₂ : Rat) (h : ContAt sinh 0) :
    ContAt (fun μ₁ => sinh (2 * μ₂) - sinh (2 * μ₁)) 0 := by
  apply contAt_sub (contAt_const _ _)
  apply contAt_comp_two_mul
  have : (2 : Rat) * 0 = 0 := by grind
  rw [this]; exact h

/-- `W = k² S / 8` is continuous at `μ₁ = 0` for `k² > 0`. -/
theorem W_continuous (sinh : Rat → Rat) (μ₂ k2 : Rat) (hk : 0 < k2) (h : ContAt sinh 0) :
    ContAt (fun μ₁ => k2 * (sinh (2 * μ₂) - sinh (2 * μ₁)) / 8) 0 := by
  have := contAt_mul_const (k2 / 8) (by grind) (S_continuous sinh μ₂ h)
  intro e he
  obtain ⟨d, hd, p⟩ := this e he
  refine ⟨d, hd, fun x hx => ?_⟩
  have := p x hx
  have e1 : k2 / 8 * (sinh (2 * μ₂) - sinh (2 * x)) = k2 * (sinh (2 * μ₂) - sinh (2 * x)) / 8 := by
    grind
  have e2 : k2 / 8 * (sinh (2 * μ₂) - sinh (2 * 0)) = k2 * (sinh (2 * μ₂) - sinh (2 * 0)) / 8 := by
    grind
  simp only [e1, e2] at this
  exact this

/-- **Limit lemma for the slit.**  If `W(μ₁) ≤ N(μ₁) ≤ N(0)` for all small
`μ₁ > 0`, `W` is continuous at `0` and `N(0)` is an integer count, then
`W(0) ≤ N(0)`. -/
theorem slit_bound_of_limit {W : Rat → Rat} {N : Rat → Nat} (hW : ContAt W 0)
    (δ : Rat) (hδ : 0 < δ)
    (hsmall : ∀ m : Rat, 0 < m → m < δ → W m ≤ (N m : Rat) ∧ N m ≤ N 0) :
    W 0 ≤ (N 0 : Rat) := by
  by_cases hle : W 0 ≤ (N 0 : Rat)
  · exact hle
  have hlt' : (N 0 : Rat) < W 0 := by grind
  obtain ⟨d, hd, p⟩ := hW (W 0 - (N 0 : Rat)) (by grind)
  let m : Rat := (if d < δ then d else δ) / 2
  have hm0 : 0 < m := by
    show 0 < (if d < δ then d else δ) / 2
    split <;> grind
  have hmd : m < d := by
    show (if d < δ then d else δ) / 2 < d
    split <;> grind
  have hmδ : m < δ := by
    show (if d < δ then d else δ) / 2 < δ
    split <;> grind
  have hq : qabs (m - 0) < d := by
    rw [qabs_lt_iff]; grind
  have h1 := (qabs_lt_iff).1 (p m hq)
  obtain ⟨a1, a2⟩ := hsmall m hm0 hmδ
  have a2' : (N m : Rat) ≤ (N 0 : Rat) := by exact_mod_cast a2
  grind

/-- The slit has two faces; each carries the angular factor `2`, so `I(0) = 4`. -/
def slitFaces : Nat := 2
def slitFaceWeight : Nat := 2
def slitMultiplicity : Nat := slitFaces * slitFaceWeight

theorem slit_multiplicity : slitMultiplicity = 4 := by decide

/-- Radial counts at the slit are counted on both faces: the multiplicity list
of an angular class is scaled by `slitMultiplicity / 2` relative to a smooth
ring (`I = 2`), never decreasing a class. -/
theorem slit_double_counts (l : List (Nat × Nat)) :
    total (l.map fun q => (2 * q.1, q.2)) = 2 * total l := by
  induction l with
  | nil => simp [total]
  | cons q t ih =>
    simp only [total, List.map_cons, List.sum_cons] at ih ⊢
    have : 2 * q.1 * q.2 = 2 * (q.1 * q.2) := Nat.mul_assoc 2 q.1 q.2
    omega

/-- **Outer-radius monotonicity.**  A family of Prüfer phases, monotone in the
outer radius `μ₂`, gives a count nondecreasing in `μ₂`. -/
theorem count_mono_outer {p : Rat} (hp : 0 < p) (θ : Rat → Rat)
    (hθ : ∀ {a b : Rat}, a ≤ b → θ a ≤ θ b)
    {a b : Rat} (hab : a ≤ b) {M N : Nat} (hM : IsCount p (θ a) M) (hN : IsCount p (θ b) N) :
    M ≤ N :=
  isCount_mono hp (hθ hab) hM hN

/-- Monotone totals: the weighted sum over angular classes is nondecreasing in
`μ₂` when each class count is. -/
theorem total_mono_outer {s t : List (Nat × Nat)} (h : CountLE s t) : total s ≤ total t :=
  total_mono h

end PolyaNeumannConfocal2D
