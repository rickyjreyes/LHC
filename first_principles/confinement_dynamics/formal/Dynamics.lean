/-! Algebra used in DYNAMICS.md. Core Lean 4.23.0, no libraries. -/
namespace WCT.Dynamics
open Lean.Grind
set_option linter.unusedSectionVars false
variable {α : Type} [Field α] [LE α] [LT α] [LinearOrder α] [OrderedRing α]

/-- Out-of-plane levels of a resting ring, up to a common factor. -/
def rest (l : α) : α := l * l * (l * l - 1)

/-- Frequencies of a turning ring, up to a common factor. -/
def turn (l : α) : α := l * (l * l - 1)

/-- Every step of the resting ladder: `λ(l+1) · l(l−1) = λ(l) · (l+1)(l+2)`. -/
theorem rest_step (l : α) : rest (l + 1) * (l * (l - 1)) = rest l * ((l + 1) * (l + 2)) := by unfold rest; grind

/-- Every step of the turning ladder: `ω(l+1) · (l−1) = ω(l) · (l+2)`. -/
theorem turn_step (l : α) : turn (l + 1) * (l - 1) = turn l * (l + 2) := by unfold turn; grind

/-- First pair at rest: a factor 6 in the level. -/
theorem rest_first : rest (3 : α) = 6 * rest 2 := by unfold rest; grind

/-- First pair when turning: a factor 4 in the frequency. -/
theorem turn_first : turn (3 : α) = 4 * turn 2 := by unfold turn; grind

/-- With `ν = −m₀²`, an energy density bounded below by `−e ρ` and `m₀² ≥ e` leaves the empty state lowest. -/
theorem vacuum_lowest (f e m ρ : α) (h : -(e * ρ) ≤ f) (hm : e ≤ m) (hr : 0 ≤ ρ) : 0 ≤ f + m * ρ := by
  have := OrderedRing.mul_nonneg (show (0 : α) ≤ m - e by grind) hr
  grind

/-- The stiffness against stretching is one square, so the motion with `q a = l c` (phase spacing kept) costs no tension. -/
theorem stretch_free (e q l a c : α) (h : q * a = l * c) : e * ((q * a - l * c) * (q * a - l * c)) = 0 := by
  rw [h]; grind

end WCT.Dynamics
#print axioms WCT.Dynamics.rest_step
#print axioms WCT.Dynamics.turn_step
#print axioms WCT.Dynamics.rest_first
#print axioms WCT.Dynamics.turn_first
#print axioms WCT.Dynamics.vacuum_lowest
#print axioms WCT.Dynamics.stretch_free
