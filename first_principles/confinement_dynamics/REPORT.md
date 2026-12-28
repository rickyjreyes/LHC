# Does Wave Confinement Theory already contain the dynamics that confine a wave?

**Yes, for shape, stability and the ratios between vibrations. Not yet for a physical mass, a particle or an LHC frequency.** The energy functional already in the theory confines a wave without any added term, chooses a size,
and keeps some wound states stable. With a time law that is also already in the theory, it gives the vibrations of a ring and the numbers that the scale–winding equation needs.

**Two corrections to my earlier work.**
- I said the time part of the action was missing. It is not. The papers contain two energy-conserving time laws. What is missing is a reason to choose one of them.
- Before that, I said the theory has no preferred size and no stable loop. That holds only for the reduced spectral operator, not for the full theory.

Everything below uses the closure functional from *Geometry of Resonance* ([eq. L1](https://github.com/rickyjreyes/geometry_of_resonance/blob/main/docs/cross_paper/LOCALIZATION_AND_DOMAIN_SELECTION.md)):

F = a₄‖Δψ‖² − a₂‖∇ψ‖² + (β/2)‖ψ‖₄⁴ + κᵣ∫|Δψ|²/(|ψ|²+δᵣ²), at fixed ‖ψ‖² = M.

No term, potential, length or particle property was added. Proofs are in [DERIVATION.md](DERIVATION.md) (shape and stability) and [DYNAMICS.md](DYNAMICS.md) (motion). A manuscript section is in [MANUSCRIPT_SECTION.md](MANUSCRIPT_SECTION.md).

## The six questions

| | Question | Answer | Basis |
|---|---|---|---|
| 1 | Equation that selects the geometry | **Yes, on one condition:** κᵣa₂² > 2β(a₄δᵣ²+κᵣ)². The loop equation is what the field equation requires to have a solution on a bent tube | condition and existence proved; loop equation is an expansion, confirmed to 0.5% |
| 2 | Intrinsic length | **Yes as a ratio, no as a number.** Sizes come out in units of 1/k_s = √(2a₄/a₂). The theory does not fix a₂/a₄ | proved |
| 3 | Curvature and torsion | **Yes.** Curvature is uniform, κ = 2π/nλ₀, and torsion is zero at rest. Vibrations with two or more waves out of the plane create torsion | derived; stability formulas proved |
| 4 | Stable vector mode | **Partly.** Stable states with one unit of angular momentum and a divergence-free toroidal current exist. Their coupling to light is not derived | current proved; stability numerical |
| 5 | Rule for winding numbers | **Partly.** The action sets a smallest number of turns that can rest: 8 or 9 in the examples. Nothing picks one n | numerical |
| 6 | Collective spectrum | **Yes, in ratios.** Three families, predicted from the straight tube and confirmed on closed rings. They are not log-periodic | derived for thin rings; the time law is assumed at large amplitude |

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
| Thin ring, n = 8 | **just unstable**; left open before, settled on a finer grid. With slightly less norm it is stable |
| Thin rings at A = 1, n = 10, 14, 20 | **unstable**, they buckle in their plane |

- **Stable means a local minimum.** At the same norm, an open column without winding has lower energy than the n = 12 ring (−0.313 against −0.296 per unit norm). Winding is not protected absolutely, and small states lose it.
- **Three-dimensional test.** Random waves were added to the n = 1, 2 and 12 states with no symmetry imposed. All three relaxed back with their winding intact. The two codes agree to 0.1% in energy.
- **A rough estimate failed.** The simple bending formula puts the minimum winding near 20. The full calculation puts it at 8 or 9. I use the full calculation.

## 4. Rest energy: where the theory agrees with itself and where it does not

![Rest energy](figures/fig4_rest_energy.png)

**Agreement for one turn.** The rest-energy paper requires the phase to advance at the rate √(κ²+τ²). The compact one-turn state satisfies this exactly on every flow line. Both forms of the mass law then give the same value, about 0.28 ħk_s/c over the stable range.

**Conflict for more turns.** The two forms differ by the factor n. The field energy itself grows in proportion to n. With the second-order time law the conserved energy is the field energy, so neither short form is the rest energy of a ring with many turns.

**The norm is continuous.** Even the one-turn value changes smoothly with M (0.276 to 0.288). For a ring at rest the action fixes the norm through one constant, m₀². No rule makes it discrete.

## 5. Motion

![Ring spectrum](figures/fig5_ring_spectrum.png)

**The time law.** *Geometry of Resonance* (eq. 504) gives a second-order law for weak waves, and the weak-wave part of the energy matches it exactly. I assume it also holds for strong waves. A first-order law is documented as well, so both are computed.

**What follows, with nothing adjusted:**
- **Rings rest.** At a given shape the lowest state has no charge and no angular momentum, but keeps its circulating current. Its energy is positive.
- **Three families of vibration:** bending out of the plane, bending in the plane, and motion along the ring. The constants of a straight tube predict them. Large rings agree to 0.1% for the lowest modes and 1.4% at worst.
- **A separate 3D run** with no symmetry gives two of these frequencies within 0.1%.
- **Polarization is derived.** The mix of directions in each mode follows from the tube. The manuscript's factor 2/3 is replaced by a computed number, 4.24 in the main example and 3 to 17 in others.

## 6. The scale–winding equation

![Inputs](figures/fig6_scale_winding_inputs.png)

**What the rings supply.** The exponent is ½. One family, bending out of the plane, has ratios that contain no constant. For a thin ring at rest its first two levels have the ratio **6**, which gives **k = 4π/ln 6 = 7.013** in ln m. This is a new derivation, not the circular-loop assignment that failed.

**This is close to the CMS value 7.026, and it is not evidence.**
- I knew the CMS value beforehand. Its error is 0.19.
- Eight numbers of this kind lie between 4 and 17. A match this close happens by chance about one time in four.
- A turning ring gives 4.53 instead, and rings with few turns give up to 8.9.
- These vibrations carry at least two units of angular momentum. A single muon pair carries at most one at leading order, so it should not show them.
- The levels are not evenly spaced in ln m, and nothing here produces a wave in an event rate.

**The LHCb slope is not determined.** It is a ratio of two winding rates, not a frequency. One ring gives exactly 1. Two different stable rings give 0.79 to 1.26, so 1.228 is allowed but not selected.

**Relations that could be measured:** the ladder 1 : √6 : √20 : √50, a link between four frequencies (8/x₃ − 3/x₂ = 5), and energy squared that grows in proportion to angular momentum for spinning rings. Definitions are in [DYNAMICS.md](DYNAMICS.md), Section 9. None has been compared with data, because no set
of particles is known to be such a ring.

## 7. What is still open

- **Which time law holds.** The papers support both and derive neither from the other.
- **Relativity.** A ring is 2.4 to 2.8 times harder to accelerate in its plane than along its axis. A particle must be equally hard in every direction. This fits the earlier result that the wavelength of the theory needs a medium, not empty relativistic space.
- **Scale.** 1/k_s, A, b and m₀² are inputs. No length or energy in physical units follows.
- **Winding.** Only a smallest n is set.
- **Light and event rates.** The coupling to photons is not derived, and no map leads from ring levels to a measured spectrum.

**So physical closure is not claimed, and no particle is assigned.**

## 8. The mass ratio of 2

It is **not a theorem**. For a loop with constant weight I can prove a weaker limit, √5 ≈ 2.236. No loop tried has exceeded 2, and I have no proof that none can. All three pairs tested earlier (9.3, 16.8 and 207) lie above √5 as well, so that result no longer rests on
the unproved number.

## Relation to CMS and LHCb

- **No physical prediction was frozen or tested.** The parameter-free relations above need a set of particles that are known to be ring vibrations, and there is none.
- **No new data were opened.** The B → K\* mismatch is untouched and remains open, as you asked.
- **All earlier failures stand.** The frozen files, the five LHCb failures, V1 to V4 and the CMS results are unchanged.

## Limits

- The stability results are numerical, for two sets of coefficients, and not a survey.
- The loop equation is an expansion for thin tubes. I have not proved error bounds.
- The current belongs to a scalar field with orbital angular momentum. Whether it is electromagnetic is a postulate of the theory, not a result.
- The spectra assume one of the two documented time laws at large amplitude. The theory does not establish either there.
- The commutator inequality behind √5 is a known kind of result, applied here to loops.

## Verification

| | |
|---|---|
| `python check.py` | regenerates 18 calculations and tests every claim above, about one minute. Receipt: [CHECK.md](CHECK.md) |
| `symbolic.py`, `dynamics_symbolic.py` | 14 and 16 identities by computer algebra |
| `formal/` | fifteen theorems accepted by Lean 4.23.0 without gaps. They cover the algebra of the energy bound, the confinement condition, the √5 step, the ghost argument and the ring ladders. The analysis (existence, compactness) is proved on paper only |
