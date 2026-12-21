/-!
# Neumann separation and the counting lower bound

Core counting facts behind the certificate, over the exact rationals.

* `hermite_floor`: the Hermite identity `⌊x⌋ + ⌊x + 1/2⌋ = ⌊2x⌋`.
* `IsCount`: one-dimensional Neumann counting.  The Neumann eigenvalues of
  `-u'' = k² u` on an interval whose Prüfer phase at frequency `k` is `θ` are
  indexed by the integers `j ≥ 0` with `j π ≤ θ`; with period `p = π` the count
  is `⌊θ/p⌋ + 1`.  We prove uniqueness, the closed form, monotonicity in `θ`
  and the lower bound `θ/p < N`.
* `total`, `total_mono`, `weyl_le_count`: the sum-of-products bound
  `N_N ≥ Σ_a m_a r_a` over angular classes, with the radial counts replaced by
  certified lower bounds, and the resulting `W ≤ N_N`.
-/

namespace PolyaNeumannConfocal2D

/-! ### Hermite floor identity -/

/-- `n` is the integer part of `x`. -/
def IsFloor (x : Rat) (n : Int) : Prop := (n : Rat) ≤ x ∧ x < (n : Rat) + 1

theorem isFloor_unique {x : Rat} {m n : Int} (hm : IsFloor x m) (hn : IsFloor x n) : m = n := by
  obtain ⟨a1, a2⟩ := hm
  obtain ⟨b1, b2⟩ := hn
  have h1 : (m : Rat) < ((n + 1 : Int) : Rat) := by push_cast; grind
  have h2 : (n : Rat) < ((m + 1 : Int) : Rat) := by push_cast; grind
  have h1' : m < n + 1 := by exact_mod_cast h1
  have h2' : n < m + 1 := by exact_mod_cast h2
  omega

/-- **Hermite identity.**  If `a = ⌊x⌋` and `b = ⌊x + 1/2⌋` then `a + b = ⌊2x⌋`. -/
theorem hermite_floor {x : Rat} {a b : Int} (ha : IsFloor x a) (hb : IsFloor (x + 1 / 2) b) :
    IsFloor (2 * x) (a + b) := by
  obtain ⟨a1, a2⟩ := ha
  obtain ⟨b1, b2⟩ := hb
  by_cases h : x < (a : Rat) + 1 / 2
  · have hb' : b = a := by
      have e1 : (a : Rat) ≤ x + 1 / 2 := by grind
      have e2 : x + 1 / 2 < (a : Rat) + 1 := by grind
      exact isFloor_unique ⟨b1, b2⟩ ⟨e1, e2⟩
    subst hb'
    unfold IsFloor
    push_cast
    constructor <;> grind
  · have hb' : b = a + 1 := by
      have e1 : ((a + 1 : Int) : Rat) ≤ x + 1 / 2 := by push_cast; grind
      have e2 : x + 1 / 2 < ((a + 1 : Int) : Rat) + 1 := by push_cast; grind
      exact isFloor_unique ⟨b1, b2⟩ ⟨e1, e2⟩
    subst hb'
    unfold IsFloor
    push_cast
    constructor <;> grind

/-! ### One-dimensional Neumann counting -/

/-- `N` is the number of indices `j ≥ 0` with `j * p ≤ θ`. -/
def IsCount (p θ : Rat) (N : Nat) : Prop :=
  (∀ j : Nat, j < N → (j : Rat) * p ≤ θ) ∧ (∀ j : Nat, N ≤ j → θ < (j : Rat) * p)

theorem isCount_unique {p θ : Rat} {M N : Nat} (hM : IsCount p θ M) (hN : IsCount p θ N) :
    M = N := by
  rcases Nat.lt_trichotomy M N with h | h | h
  · have := hM.2 M (Nat.le_refl M)
    have := hN.1 M h
    grind
  · exact h
  · have := hN.2 N (Nat.le_refl N)
    have := hM.1 N h
    grind

/-- **Monotonicity of the 1D count in the phase.** -/
theorem isCount_mono {p θ θ' : Rat} {M N : Nat} (hp : 0 < p) (hθ : θ ≤ θ')
    (hM : IsCount p θ M) (hN : IsCount p θ' N) : M ≤ N := by
  rcases Nat.lt_or_ge N M with h' | h'
  · have h1 := hM.1 N h'
    have h2 := hN.2 N (Nat.le_refl N)
    grind
  · exact h'

/-- **Lower bound.**  The count exceeds `θ / p`: `θ < N * p`. -/
theorem isCount_lower {p θ : Rat} {N : Nat} (h : IsCount p θ N) : θ < (N : Rat) * p :=
  h.2 N (Nat.le_refl N)

/-- The count of the 1D Neumann problem is `⌊θ/p⌋ + 1` for `θ ≥ 0`, `p > 0`. -/
theorem isCount_floor {p θ : Rat} {N : Nat} (hp : 0 < p) (hθ : 0 ≤ θ) (h : IsCount p θ N)
    {n : Int} (hn : IsFloor (θ / p) n) : (N : Int) = n + 1 := by
  obtain ⟨n1, n2⟩ := hn
  have hq : θ / p * p = θ := by grind
  have hN : N ≠ 0 := by
    intro h0
    subst h0
    have := h.2 0 (Nat.le_refl 0)
    grind
  obtain ⟨K, rfl⟩ : ∃ K, N = K + 1 := ⟨N - 1, by omega⟩
  have a1 := h.1 K (Nat.lt_succ_self K)
  have a2 := h.2 (K + 1) (Nat.le_refl _)
  have a2' : θ < ((K : Rat) + 1) * p := by
    have : ((K + 1 : Nat) : Rat) = (K : Rat) + 1 := by push_cast; grind
    rw [this] at a2; exact a2
  have d1 : (K : Rat) ≤ θ / p := by
    by_cases c : θ / p < (K : Rat)
    · have := Rat.mul_lt_mul_of_pos_right c hp
      grind
    · grind
  have d2 : θ / p < (K : Rat) + 1 := by
    by_cases c : θ / p < (K : Rat) + 1
    · exact c
    · have c' : (K : Rat) + 1 ≤ θ / p := by grind
      have := Rat.mul_le_mul_of_nonneg_right c' (Rat.le_of_lt hp)
      grind
  have e1 : n < (K : Int) + 1 := by
    have : (n : Rat) < (((K : Int) + 1 : Int) : Rat) := by push_cast; grind
    exact_mod_cast this
  have e2 : (K : Int) < n + 1 := by
    have : ((K : Int) : Rat) < ((n + 1 : Int) : Rat) := by push_cast; grind
    exact_mod_cast this
  omega

/-! ### Prüfer phase data -/

/-- Prüfer data of one radial or angular problem: a monotone phase `θ`; the
eigenvalues `≤ λ` are exactly the integer multiples `j * p ≤ θ λ`.  The
hypotheses are the certificate outputs. -/
structure Pruefer where
  p : Rat
  p_pos : 0 < p
  θ : Rat → Rat
  mono : ∀ {a b : Rat}, a ≤ b → θ a ≤ θ b

/-- The count of eigenvalues at spectral parameter `t`. -/
def Pruefer.Counts (P : Pruefer) (t : Rat) (N : Nat) : Prop := IsCount P.p (P.θ t) N

theorem Pruefer.counts_mono (P : Pruefer) {s t : Rat} {M N : Nat} (hst : s ≤ t)
    (hM : P.Counts s M) (hN : P.Counts t N) : M ≤ N :=
  isCount_mono P.p_pos (P.mono hst) hM hN

/-! ### Sum-of-products bound -/

/-- Weighted total over angular classes: pairs `(multiplicity, radial count)`. -/
def total (l : List (Nat × Nat)) : Nat := (l.map fun q => q.1 * q.2).sum

/-- Componentwise comparison of count lists with equal multiplicities. -/
def CountLE : List (Nat × Nat) → List (Nat × Nat) → Prop
  | [], [] => True
  | (m, c) :: s, (m', r) :: t => m = m' ∧ c ≤ r ∧ CountLE s t
  | _, _ => False

theorem total_mono : ∀ {s t : List (Nat × Nat)}, CountLE s t → total s ≤ total t
  | [], [], _ => Nat.le_refl _
  | (m, c) :: s, (m', r) :: t, h => by
    obtain ⟨h1, h2, h3⟩ := h
    subst h1
    have := total_mono h3
    simp only [total, List.map_cons, List.sum_cons] at this ⊢
    have := Nat.mul_le_mul_left m h2
    omega
  | [], _ :: _, h => h.elim
  | _ :: _, [], h => h.elim

/-- Eigenpairs `(a, j)` with `j < R a` for `a < A`. -/
def pairs (R : Nat → Nat) (A : Nat) : List (Nat × Nat) :=
  (List.range A).flatMap fun a => (List.range (R a)).map fun j => (a, j)

theorem pairs_length (R : Nat → Nat) (A : Nat) :
    (pairs R A).length = ((List.range A).map R).sum := by
  simp [pairs, List.length_flatMap]

/-- **Counting lower bound.**  If the certified lower counts `c_a` dominate the
Weyl term, and the true radial counts dominate `c_a`, then `W ≤ N_N`. -/
theorem weyl_le_count {W : Rat} {s t : List (Nat × Nat)} (hst : CountLE s t)
    (hW : W ≤ (total s : Rat)) : W ≤ (total t : Rat) := by
  have : total s ≤ total t := total_mono hst
  have : (total s : Rat) ≤ (total t : Rat) := by exact_mod_cast this
  exact Rat.le_trans hW this

end PolyaNeumannConfocal2D
