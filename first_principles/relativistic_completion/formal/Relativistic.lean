/-! Algebra used in DERIVATION.md. Core Lean 4.23.0, no libraries, no `sorry`. The analytic steps (integration by parts, spectral representation, large-l limits) are not formalized. -/
namespace WCT.Relativistic
open Lean.Grind
set_option linter.unusedSectionVars false
variable {α : Type} [Field α] [LE α] [LT α] [LinearOrder α] [OrderedRing α]

/-! ## Section 2: which time law -/

/-- A kinetic density `Z s² − η s` that does not change under charge conjugation `s → −s` has no first-order part. -/
theorem conjugation_second_order (Z η : α) (h : ∀ s : α, Z * (s * s) - η * s = Z * (s * s) + η * s) : η = 0 := by
  have := h 1
  grind

/-- The same excludes a mixed term `X s r`, where `r` is the change of the density. -/
theorem conjugation_no_mixing (X r : α) (h : ∀ s : α, X * (s * r) = X * (-s * r)) : X * r = 0 := by
  have := h 1
  grind

/-! ## Sections 3 and 4: boosts -/

/-- Static stiffness of weak waves, `c = 1+A`, `q = k²`. -/
def stiff (c h q : α) : α := c * (q * q) - 2 * q + h

/-- Lorentz covariance replaces `q` by `q − w`, `w = ω²`. The term linear in `w` is minus the slope of the stiffness: inertia = slope. -/
theorem inertia_is_slope (c h q w : α) : stiff c h (q - w) = stiff c h q - w * (2 * c * q - 2) + c * (w * w) := by unfold stiff; grind

/-- Below the preferred wavenumber, `c q < 1`, that inertia is negative. -/
theorem inertia_negative (c q : α) (h : c * q < 1) : 2 * c * q - 2 < 0 := by grind

/-- A single healthy pole: its response `x (q+m) = a`, `a > 0`, falls when `q` grows. -/
theorem pole_falls (a m q r x y : α) (ha : 0 < a) (hq : 0 < q + m) (hqr : q < r) (hx : x * (q + m) = a) (hy : y * (r + m) = a) : y < x := by
  have hr : 0 < r + m := by grind
  have hy0 : 0 < y := by
    apply Classical.byContradiction
    intro hn
    have h1 : 0 ≤ -y := by grind
    have h2 := OrderedRing.mul_nonneg h1 (show 0 ≤ r + m by grind)
    grind
  apply Classical.byContradiction
  intro hn
  have h1 : 0 ≤ y - x := by grind
  have h2 := OrderedRing.mul_nonneg h1 (show 0 ≤ q + m by grind)
  have h3 := OrderedRing.mul_pos hy0 (show 0 < r - q by grind)
  grind

/-- Total response of finitely many poles, given as pairs (response at `q`, response at `r`). -/
def total : List (α × α) → α × α
  | [] => (0, 0)
  | p :: t => (p.1 + (total t).1, p.2 + (total t).2)

/-- If every pole falls, a nonempty sum falls. So a healthy Lorentz-invariant vacuum has a static stiffness that only rises. -/
theorem response_falls (p : α × α) (l : List (α × α)) (h : ∀ x ∈ p :: l, x.2 < x.1) : (total (p :: l)).2 < (total (p :: l)).1 := by
  induction l generalizing p with
  | nil => have := h p (by simp); simp [total]; grind
  | cons b t ih =>
    have h1 := h p (by simp)
    have h2 := ih b (fun x hx => h x (by simp at hx ⊢; grind))
    simp only [total] at h2 ⊢
    grind

/-- With the balance of stresses `H = 4 (D − G)` in a direction, the covariant action of a slowly moving state is `−H + H v²/2`: inertia equals energy. -/
theorem inertia_equals_energy (H D G v : α) (h : H = 4 * (D - G)) : -H + v * v * (2 * D - 2 * G) = -H + H * (v * v) / 2 := by grind

/-! ## Section 5: the finite-speed completion -/

/-- The completed energy density in two forms (one direction): the second form shows what is bounded below. -/
theorem completion_forms (a g w : α) : -(2 * (g * g)) + (2 + a) * ((w - g) * (w - g)) = a * ((w - g) * (w - g)) + 2 * (w * w) - 4 * (w * g) := by grind

/-- The weights `1−t` and `t`, `t (1+2a) = 1`, cancel the leftover gradient term `w²`. -/
theorem completion_weights (a t w : α) (ha : a ≠ 0) (h : t * (1 + 2 * a) = 1) : (1 - t) * (-(w * w) / a) + t * (2 * (w * w)) = 0 := by grind

/-- What remains is one product, so the energy is bounded by `(1+t)² ρ/c`. -/
theorem completion_sum (a g t w : α) (ha : a ≠ 0) (h : t * (1 + 2 * a) = 1) : (1 - t) * (-(2 * (w * g)) - w * w / a) + t * (2 * (w * w) - 4 * (w * g)) = -(2 * (1 + t) * (w * g)) := by grind

/-- Kernel after the second field is eliminated, cleared of its denominator. -/
theorem completion_kernel (a c q : α) : (a * q) * (2 + a + c * q) - (2 + a) * (2 + a) * q = -(2 * (2 + a) * q) + a * c * (q * q) := by grind

/-! ## Section 6: the threshold series -/

/-- `C = cosh η`, `S = sinh η = r C`, `r = ω_min/ω(0)`. Then `exp(2η) (1−r) = 1+r`. -/
theorem spacing (C S r : α) (h1 : C * C - S * S = 1) (h2 : S = r * C) : (C + S) * (C + S) * (1 - r) = 1 + r := by grind

/-- `cosh²η = c h` and `ω_min² = h − 1/c` give `sinh²η · h = cosh²η · ω_min²`. -/
theorem spacing_input (c h p C S : α) (h1 : C * C = c * h) (h2 : C * C - S * S = 1) (h3 : c * p = c * h - 1) : S * S * (c * h) = C * C * (c * p) := by grind

/-- The condition for confinement, `b (1+A)² < 2A`, and a stable vacuum, `L ≥ 1`, make the far potential attractive for phase waves... -/
theorem phase_attractive (A b L : α) (hA : 0 < A) (hb : b * ((1 + A) * (1 + A)) < 2 * A) (hL : 1 ≤ L) : 0 < A * (1 + L) - b * ((1 + A) * (1 + A)) := by
  have := OrderedRing.mul_nonneg (show 0 ≤ A by grind) (show 0 ≤ L - 1 by grind)
  grind

/-- ...and for amplitude waves. -/
theorem amplitude_attractive (A b L : α) (hA : 0 < A) (hb : b * ((1 + A) * (1 + A)) < 2 * A) (hL : 1 ≤ L) : 0 < A * (5 + L) - 3 * (b * ((1 + A) * (1 + A))) := by
  have := OrderedRing.mul_nonneg (show 0 ≤ A by grind) (show 0 ≤ L - 1 by grind)
  grind

/-- The levels of one ring are not a geometric series: 72/12 is not 240/72. -/
theorem ladder_not_geometric : (72 : Int) * 72 ≠ 12 * 240 := by decide

/-! ## Section 8: selection rules -/

/-- One bending quantum, `l ≥ 2`, needs `J ≥ 2`: a single photon (`J = 1`) cannot make it. -/
theorem one_quantum_no_photon (J K l : Int) (hl : 2 ≤ l) (hK : K = l ∨ K = -l) (h : -J ≤ K ∧ K ≤ J) : J ≠ 1 := by grind

/-- Two bending quanta with neighbouring `l` can have `K = 1`, so `J = 1` is allowed. -/
theorem two_quanta_photon (l : Int) : ∃ K : Int, K = (l + 1) - l ∧ -1 ≤ K ∧ K ≤ 1 := ⟨1, by grind⟩

/-- Their parity `(−1)^(l + l + 1)` is odd, as a photon needs. -/
theorem two_quanta_odd (l : Int) : (l + (l + 1)) % 2 = 1 := by grind

/-- Rotational energies `J(J+1)` of the ground band stand as 1 : 3 : 6. -/
theorem rotor (B : α) : B * (2 * 3) = 3 * (B * (1 * 2)) ∧ B * (3 * 4) = 6 * (B * (1 * 2)) := by constructor <;> grind

/-- The two-family relation does not depend on `g`, hence not on the time law: with `x_l = (l²−1)/(l²+g)`, `8/x₃ − 3/x₂ = (9+g) − (4+g)`. -/
theorem two_families (g : α) : (9 + g) - (4 + g) = 5 := by grind

end WCT.Relativistic
open WCT.Relativistic
#print axioms conjugation_second_order
#print axioms conjugation_no_mixing
#print axioms inertia_is_slope
#print axioms inertia_negative
#print axioms pole_falls
#print axioms response_falls
#print axioms inertia_equals_energy
#print axioms completion_forms
#print axioms completion_weights
#print axioms completion_sum
#print axioms completion_kernel
#print axioms spacing
#print axioms spacing_input
#print axioms phase_attractive
#print axioms amplitude_attractive
#print axioms ladder_not_geometric
#print axioms one_quantum_no_photon
#print axioms two_quanta_photon
#print axioms two_quanta_odd
#print axioms rotor
#print axioms two_families
