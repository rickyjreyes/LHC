# Does Wave Confinement Theory already contain the dynamics that confine a wave?

**Yes, for shape and stability. Not for a physical mass or frequency.** The energy functional already in the theory confines a wave without any added term, chooses a size,
and keeps some wound states stable. What it lacks can be stated exactly: **a law for time, in a medium, whose static energy is this functional.** Until that exists, no particle mass or LHC frequency follows.

My earlier study said that the theory has no preferred size and that no loop is stable. **That was wrong for the full theory.** It holds only for the reduced spectral operator.

Everything below uses the closure functional from *Geometry of Resonance* ([eq. L1](https://github.com/rickyjreyes/geometry_of_resonance/blob/main/docs/cross_paper/LOCALIZATION_AND_DOMAIN_SELECTION.md)):

F = a₄‖Δψ‖² − a₂‖∇ψ‖² + (β/2)‖ψ‖₄⁴ + κᵣ∫|Δψ|²/(|ψ|²+δᵣ²), at fixed ‖ψ‖² = M.

No term, potential, length or particle property was added. Proofs are in [DERIVATION.md](DERIVATION.md).

## The six questions

| | Question | Answer | Basis |
|---|---|---|---|
| 1 | Equation that selects the geometry | **Yes, on one condition:** κᵣa₂² > 2β(a₄δᵣ²+κᵣ)². The loop equation is what the field equation requires to have a solution on a bent tube | condition and existence proved; loop equation is an expansion, confirmed to 0.5% |
| 2 | Intrinsic length | **Yes as a ratio, no as a number.** Sizes come out in units of 1/k_s = √(2a₄/a₂). The theory does not fix a₂/a₄ | proved |
| 3 | Curvature and torsion | **Yes.** Curvature is uniform, κ = 2π/nλ₀, and torsion is zero. Torsion needs an internally twisted tube and a twist moment above √3·B/R | derived; stability formulas proved |
| 4 | Stable vector mode | **Partly.** Stable states with one unit of angular momentum and a divergence-free toroidal current exist. Their coupling to light is not derived | current proved; stability numerical |
| 5 | Rule for winding numbers | **Partly.** There is a minimum norm for one turn and a minimum winding for thin rings. Nothing picks one n | numerical |
| 6 | Collective spectrum | **Computed, but not physical yet.** It is not log-periodic, and it does not predict the CMS or LHCb frequencies | numerical, with an assumed time law |

## 1. Confinement

![Confinement](figures/fig1_confinement.png)

Where the wave is dense, curvature costs less. If this gain beats the repulsion β, a large enough wave stays together. The condition is exact in any number of dimensions. All 20 test cases fall on the correct side of it.

A confined minimum exists in up to three dimensions once the wave is bound. The source paper lists this step as open. The proof is mine and has not been reviewed.

## 2. Size and shape

![Length per turn](figures/fig2_length.png)

**The scale degeneracy disappears.** The reduced operator falls as 1/length² for ever. The full energy has a minimum at a definite length per turn, so a loop with n turns has radius R ≈ nλ₀/2π.

**The bending cost was predicted from the straight tube, then checked on closed rings.** Predicted 673.8, found 670.8. For a second set of coefficients, predicted 885.4, found 886.4.

## 3. Stability

![Stability](figures/fig3_stability.png)

Results for A = κᵣ/a₄δᵣ² = 4 and b = 4βδᵣ²a₄/a₂² = 0.1. These values are examples, not fits. Lengths are in 1/k_s and norm in δᵣ²/k_s³.

| State | Result |
|---|---|
| One turn, compact | unstable at norm 600 to 1000, **stable at 1100 to 1700**; at 2400 a longer shape is stable instead |
| Two turns | unwinds at norm 1200, **stable at 8000** |
| Thin rings, n = 10, 12, 14, 20 | **stable** |
| Thin ring, n = 8 | not settled; the value is within the grid error |
| Thin rings at A = 1, n = 10, 14, 20 | **unstable**, they buckle in their plane |

- **Stable means a local minimum.** At the same norm, an open column without winding has lower energy than the n = 12 ring (−0.313 against −0.296 per unit norm). Winding is not protected absolutely, and small states lose it.
- **Three-dimensional test.** Random waves were added to the n = 1, 2 and 12 states with no symmetry imposed. All three relaxed back with their winding intact. The two codes agree to 0.1% in energy.
- **A rough estimate failed.** The simple bending formula puts the minimum winding near 20. The full calculation puts it between 8 and 10. I use the full calculation.

## 4. Rest energy: where the theory agrees with itself and where it does not

![Rest energy](figures/fig4_rest_energy.png)

**Agreement for one turn.** The rest-energy paper requires the phase to advance at the rate √(κ²+τ²). The compact one-turn state satisfies this exactly on every flow line. Both forms of the mass law then give the same value, about 0.28 ħk_s/c over the stable range.

**Conflict for more turns.** The two forms differ by the factor n. The field energy itself grows in proportion to n. The theory does not say which one is the rest energy.

**The norm is continuous.** Even the one-turn value changes smoothly with M (0.276 to 0.288). No rule makes it discrete.

## 5. What is missing

> **The time part of the action, for a medium in which the static energy is F.**

**Why it cannot be derived from F.** F contains no time derivatives, and the existing papers use three different time laws with it: a dissipative flow, a Schrödinger flow and a wave equation.

**Why the simplest repair is excluded.** For any relativistic vacuum without ghosts or unstable modes, the static energy of weak waves rises steadily with wavenumber. F has its minimum at a nonzero wavenumber. So the wavelength of the theory cannot come from empty relativistic space. It needs a
medium: a finite density, or dynamics for the preferred time direction uᵘ that the rest-energy paper already assumes.

This one law would settle which quantity is the rest energy, what the conserved norm is and whether it is quantized, how the current couples to light, and the frequencies of the modes. The length 1/k_s and the two ratios A and b would still need an independent source.

## 6. The mass ratio of 2

It is **not a theorem**. For a loop with constant weight I can prove a weaker limit, √5 ≈ 2.236. No loop tried has exceeded 2, and I have no proof that none can. All three pairs tested earlier (9.3, 16.8 and 207) lie above √5 as well, so that result no longer rests on
the unproved number.

## Relation to CMS and LHCb

- **No physical prediction was made, frozen or tested.** The coefficients are not known, so any number would be a fit.
- **No new data were opened.** The B → K\* mismatch is untouched and remains open, as you asked.
- **All earlier failures stand.** The frozen files, the five LHCb failures, V1 to V4 and the CMS results are unchanged.

## Limits

- The stability results are numerical, for two sets of coefficients, and not a survey.
- The loop equation is an expansion for thin tubes. I have not proved error bounds.
- The current belongs to a scalar field with orbital angular momentum. Whether it is electromagnetic is a postulate of the theory, not a result.
- The vibration spectrum assumes iψₜ = δF/δψ\*, which the theory does not establish.
- The commutator inequality behind √5 is a known kind of result, applied here to loops.

## Verification

| | |
|---|---|
| `python check.py` | regenerates 10 calculations and tests every claim above, about one minute. Receipt: [CHECK.md](CHECK.md) |
| `symbolic.py` | 14 identities by computer algebra |
| `formal/Closure.lean` | nine theorems accepted by Lean 4.23.0 without gaps. They cover the algebra of the energy bound, the confinement condition, the √5 step and the ghost argument. The analysis (existence, compactness) is proved on paper only |
