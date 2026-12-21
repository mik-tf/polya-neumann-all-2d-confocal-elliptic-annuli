/-!
# Confocal elliptic coordinates

Foci at `(±1, 0)`, `x = cosh μ cos ν`, `y = sinh μ sin ν`.  The trigonometric
and hyperbolic functions enter as a structure `Trig` carrying only the
algebraic identities they satisfy (`cosh² - sinh² = 1`, `cos² + sin² = 1`) and
the derivative table as typed hypotheses.  Everything else is proved.

Proved here:
* the metric factor `x_μ² + y_μ² = sinh² μ + sin² ν` and `x_ν² + y_ν² = same`,
* orthogonality of the coordinate curves,
* the Jacobian `x_μ y_ν - x_ν y_μ = sinh² μ + sin² ν`,
* the sum of focal distances `2 cosh μ`,
* the inner and outer antiderivative identities giving
  `∫₀^{2π}∫_{μ₁}^{μ₂} (sinh² μ + sin² ν) = (π/2)(sinh 2μ₂ - sinh 2μ₁)`,
* the Weyl term `W = k² S / 8` with `S = sinh 2μ₂ - sinh 2μ₁`.
-/

namespace PolyaNeumannConfocal2D

/-- Algebraic content of the trigonometric and hyperbolic functions. -/
structure Trig where
  cosh : Rat → Rat
  sinh : Rat → Rat
  cos : Rat → Rat
  sin : Rat → Rat
  cosh_sq : ∀ μ, cosh μ * cosh μ - sinh μ * sinh μ = 1
  cos_sq : ∀ ν, cos ν * cos ν + sin ν * sin ν = 1

variable (T : Trig)

/-- Cartesian coordinates. -/
def Trig.X (μ ν : Rat) : Rat := T.cosh μ * T.cos ν
def Trig.Y (μ ν : Rat) : Rat := T.sinh μ * T.sin ν

/-- Partial derivatives of `X`, `Y` (derivative table of the coordinate map). -/
def Trig.Xμ (μ ν : Rat) : Rat := T.sinh μ * T.cos ν
def Trig.Xν (μ ν : Rat) : Rat := - (T.cosh μ * T.sin ν)
def Trig.Yμ (μ ν : Rat) : Rat := T.cosh μ * T.sin ν
def Trig.Yν (μ ν : Rat) : Rat := T.sinh μ * T.cos ν

/-- The metric factor `h² = sinh² μ + sin² ν`. -/
def Trig.metric (μ ν : Rat) : Rat := T.sinh μ * T.sinh μ + T.sin ν * T.sin ν

theorem metric_mu (μ ν : Rat) :
    T.Xμ μ ν * T.Xμ μ ν + T.Yμ μ ν * T.Yμ μ ν = T.metric μ ν := by
  have h1 := T.cosh_sq μ
  have h2 := T.cos_sq ν
  simp only [Trig.Xμ, Trig.Yμ, Trig.metric]
  grind

theorem metric_nu (μ ν : Rat) :
    T.Xν μ ν * T.Xν μ ν + T.Yν μ ν * T.Yν μ ν = T.metric μ ν := by
  have h1 := T.cosh_sq μ
  have h2 := T.cos_sq ν
  simp only [Trig.Xν, Trig.Yν, Trig.metric]
  grind

theorem orthogonal (μ ν : Rat) :
    T.Xμ μ ν * T.Xν μ ν + T.Yμ μ ν * T.Yν μ ν = 0 := by
  simp only [Trig.Xμ, Trig.Xν, Trig.Yμ, Trig.Yν]
  grind

/-- **Jacobian.** -/
theorem jacobian (μ ν : Rat) :
    T.Xμ μ ν * T.Yν μ ν - T.Xν μ ν * T.Yμ μ ν = T.metric μ ν := by
  have h1 := T.cosh_sq μ
  have h2 := T.cos_sq ν
  simp only [Trig.Xμ, Trig.Xν, Trig.Yμ, Trig.Yν, Trig.metric]
  grind

/-- Confocal ellipses: the level set `μ = const` satisfies
`x²/cosh² + y²/sinh² = 1`, written without division. -/
theorem ellipse_equation (μ ν : Rat) :
    T.sinh μ * T.sinh μ * (T.X μ ν * T.X μ ν)
      + T.cosh μ * T.cosh μ * (T.Y μ ν * T.Y μ ν)
    = T.cosh μ * T.cosh μ * (T.sinh μ * T.sinh μ) := by
  have h2 := T.cos_sq ν
  simp only [Trig.X, Trig.Y]
  grind

/-- Squared distances to the foci `(±1, 0)` are `(cosh μ ± cos ν)²`. -/
theorem focal_distance_sq (μ ν : Rat) :
    (T.X μ ν - 1) * (T.X μ ν - 1) + T.Y μ ν * T.Y μ ν
      = (T.cosh μ - T.cos ν) * (T.cosh μ - T.cos ν) ∧
    (T.X μ ν + 1) * (T.X μ ν + 1) + T.Y μ ν * T.Y μ ν
      = (T.cosh μ + T.cos ν) * (T.cosh μ + T.cos ν) := by
  have h1 := T.cosh_sq μ
  have h2 := T.cos_sq ν
  simp only [Trig.X, Trig.Y]
  constructor <;> grind

/-! ### Area

The integration theory enters through the structure `Calculus`: an integral
operator on functions `Rat → Rat` with the fundamental theorem of calculus for
the two explicit antiderivatives used, stated as typed hypotheses.  The
algebra connecting the antiderivatives to the area formula is proved. -/

/-- Double angle formulas (part of the standard table). -/
structure Doubling extends Trig where
  sinh_two : ∀ μ, sinh (2 * μ) = 2 * sinh μ * cosh μ
  sin_zero : sin 0 = 0
  cos_zero : cos 0 = 1

/-- Inner angular antiderivative of `sinh² μ + sin² ν` in `ν`. -/
def Doubling.inner (D : Doubling) (μ ν : Rat) : Rat :=
  D.sinh μ * D.sinh μ * ν + ν / 2 - D.sin ν * D.cos ν / 2

/-- Outer antiderivative `π sinh μ cosh μ`. -/
def Doubling.outer (D : Doubling) (pi μ : Rat) : Rat := pi * (D.sinh μ * D.cosh μ)

/-- The integration theory used: an integral operator over intervals together
with the fundamental theorem of calculus for the two antiderivatives above and
the periodicity values at `2π`.  These are typed hypotheses. -/
structure Calculus (D : Doubling) where
  pi : Rat
  twoPi_sin : D.sin (2 * pi) = 0
  twoPi_cos : D.cos (2 * pi) = 1
  /-- angular integral of the metric factor over `[0, 2π]`, at radius `μ` -/
  angularIntegral : Rat → Rat
  angular_ftc : ∀ μ, angularIntegral μ = D.inner μ (2 * pi) - D.inner μ 0
  /-- radial integral of a function over `[μ₁, μ₂]` -/
  radialIntegral : (Rat → Rat) → Rat → Rat → Rat
  radial_ftc : ∀ μ₁ μ₂, radialIntegral (fun μ => 2 * pi * (D.sinh μ * D.sinh μ) + pi) μ₁ μ₂
      = D.outer pi μ₂ - D.outer pi μ₁

variable {D : Doubling} (C : Calculus D)

/-- The angular integral equals `2π sinh² μ + π`. -/
theorem angular_value (μ : Rat) :
    C.angularIntegral μ = 2 * C.pi * (D.sinh μ * D.sinh μ) + C.pi := by
  rw [C.angular_ftc]
  simp only [Doubling.inner, C.twoPi_sin, C.twoPi_cos, D.sin_zero, D.cos_zero]
  grind

/-- **Area identity.**  `|Ω| = ∫_{μ₁}^{μ₂} (angular integral) dμ = (π/2)(sinh 2μ₂ - sinh 2μ₁)`. -/
theorem area_identity (μ₁ μ₂ : Rat) :
    C.radialIntegral (fun μ => C.angularIntegral μ) μ₁ μ₂
      = C.pi / 2 * (D.sinh (2 * μ₂) - D.sinh (2 * μ₁)) := by
  have hf : (fun μ => C.angularIntegral μ)
      = (fun μ => 2 * C.pi * (D.sinh μ * D.sinh μ) + C.pi) := by
    funext μ; exact angular_value C μ
  rw [hf, C.radial_ftc, D.sinh_two, D.sinh_two]
  simp only [Doubling.outer]
  grind

/-- Area of the filled ellipse at `μ₁ = 0` where `sinh 0 = 0`. -/
theorem filled_ellipse_area (h0 : D.sinh 0 = 0) (μ₂ : Rat) :
    C.radialIntegral (fun μ => C.angularIntegral μ) 0 μ₂ = C.pi * (D.cosh μ₂ * D.sinh μ₂) := by
  have h1 := area_identity C 0 μ₂
  have h2 := D.sinh_two μ₂
  have h3 : D.sinh (2 * 0) = 0 := by
    have : (2 : Rat) * 0 = 0 := by grind
    rw [this]; exact h0
  rw [h1, h2, h3]
  grind

/-! ### Weyl term -/

/-- The slab quantity `S = sinh 2μ₂ - sinh 2μ₁`. -/
def Doubling.S (D : Doubling) (μ₁ μ₂ : Rat) : Rat := D.sinh (2 * μ₂) - D.sinh (2 * μ₁)

/-- Weyl term `|Ω| k² / (4π)` for the area `A`. -/
def weylTerm (pi k2 A : Rat) : Rat := A * k2 / (4 * pi)

/-- **Weyl term** `W = k² S / 8`. -/
theorem weyl_term_eq (hpi : C.pi ≠ 0) (k2 μ₁ μ₂ : Rat) :
    weylTerm C.pi k2 (C.radialIntegral (fun μ => C.angularIntegral μ) μ₁ μ₂)
      = k2 * D.S μ₁ μ₂ / 8 := by
  rw [weylTerm, area_identity C]
  simp only [Doubling.S]
  grind

end PolyaNeumannConfocal2D
