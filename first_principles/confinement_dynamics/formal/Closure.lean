/-! Algebraic core of the confinement-dynamics package, over any linearly ordered field.
Lean 4.23.0 core only; no Mathlib, no axioms added, no sorry. These are the pointwise and
finite-dimensional steps.  The integration, compactness and limit arguments are proved on paper. -/
namespace WCT.Closure
open Lean.Grind
set_option linter.unusedSectionVars false
variable {α : Type} [Field α] [LE α] [LT α] [LinearOrder α] [OrderedRing α]

theorem sq_nonneg (x : α) : 0 ≤ x * x := by
  have h : 0 ≤ x ∨ x ≤ 0 := (LinearOrder.le_total 0 x)
  cases h with
  | inl h => exact OrderedRing.mul_nonneg h h
  | inr h => exact OrderedRing.mul_nonneg_of_nonpos_of_nonpos h h

/-- Completing the square: the curvature density with coefficient `c = 1 + A/(1+ρ)` and `r² = ρ`. -/
theorem curvature_square (c y r : α) : c * (c * (y * y) - 2 * (r * y)) + r * r = (c * y - r) * (c * y - r) := by
  grind

theorem curvature_lower (c y r : α) : -(r * r) ≤ c * (c * (y * y) - 2 * (r * y)) := by
  have h := sq_nonneg (c * y - r); have e := curvature_square c y r; grind

/-- Saturation: with `s² = 2A/b`, i.e. `b s² = 2A`, the per-mass energy in `t = 1+ρ+A` is minimal at `t = s`. -/
theorem saturation_square (A b t s : α) (h : b * (s * s) = 2 * A) :
    2 * A + b * (t * t) - 2 * (b * (s * t)) = b * ((t - s) * (t - s)) := by grind

theorem saturation_lower (A b t s : α) (hb : 0 ≤ b) (h : b * (s * s) = 2 * A) :
    2 * (b * (s * t)) ≤ 2 * A + b * (t * t) := by
  have k := OrderedRing.mul_nonneg hb (sq_nonneg (t - s)); have e := saturation_square A b t s h; grind

/-- Cleared-denominator form of `ε(ρ) − ε(0)`, times `2(1+A)(1+ρ+A)`. -/
theorem excess_identity (A b x : α) :
    b * x * ((1 + A) * (1 + x + A)) - 2 * (A * x) = x * (b * ((1 + A) * (1 + A)) - 2 * A) + b * (1 + A) * (x * x) := by grind

/-- No confinement above threshold: if `b(1+A)² ≥ 2A` every positive density costs energy relative to vanishing. -/
theorem no_binding (A b x : α) (hA : 0 ≤ A) (hb : 0 < b) (hx : 0 < x) (h : 2 * A ≤ b * ((1 + A) * (1 + A))) :
    2 * (A * x) < b * x * ((1 + A) * (1 + x + A)) := by
  have h1 : 0 < 1 + A := by have := OrderedRing.zero_lt_one (R := α); grind
  have p := OrderedRing.mul_nonneg (Preorder.le_of_lt hx) (show 0 ≤ b * ((1 + A) * (1 + A)) - 2 * A by grind)
  have q := OrderedRing.mul_pos (OrderedRing.mul_pos hb h1) (OrderedRing.mul_pos hx hx)
  have e := excess_identity A b x; grind

/-- Loop gap: `λ₁ − λ₀ ≤ 4K + C` and `λ₀ = K + C + T` (kinetic, curvature, torsion parts) give `λ₁ ≤ 5λ₀ − 3C − 4T`. -/
theorem loop_gap (l0 l1 K C T : α) (e : l0 = K + C + T) (h : l1 - l0 ≤ 4 * K + C) :
    l1 ≤ 5 * l0 - 3 * C - 4 * T := by grind

/-- Two distinct simple poles of `1/P`, `P = c(z−x)(z−y)`: residues have opposite sign and cancel. -/
theorem residues_cancel (c x y : α) (hc : c ≠ 0) (h : x ≠ y) : 1 / (c * (x - y)) + 1 / (c * (y - x)) = 0 := by
  have h' : x - y ≠ 0 := by grind
  have h'' : y - x ≠ 0 := by grind
  grind

end WCT.Closure
#print axioms WCT.Closure.sq_nonneg
#print axioms WCT.Closure.curvature_square
#print axioms WCT.Closure.curvature_lower
#print axioms WCT.Closure.saturation_square
#print axioms WCT.Closure.saturation_lower
#print axioms WCT.Closure.excess_identity
#print axioms WCT.Closure.no_binding
#print axioms WCT.Closure.loop_gap
#print axioms WCT.Closure.residues_cancel
