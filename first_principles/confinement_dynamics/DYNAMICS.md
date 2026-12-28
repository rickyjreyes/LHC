# From confined shapes to spectra: the dynamics of closed rings

Continues [DERIVATION.md](DERIVATION.md); theorem numbers and units carry on from there. Labels: **[P]** proved here; **[S]** computer algebra (`dynamics_symbolic.py`); **[L]** Lean (`formal/Dynamics.lean`);
**[F]** formal expansion for thin rings, confirmed numerically, no error bound; **[N]** numerical; **[A]** physical assumption. Numbers use A = 4, b = 0.1, m = 998 unless stated. They are examples, not fits.

## 1. The time laws already in the corpus

The earlier version of this study said that the time part of the action was missing. **That was too strong.** Two conservative laws are written down, and both contain the static part used here.

| Law | Source | Form | Status with the closure energy F |
|---|---|---|---|
| dissipative | *Phase–Flux Field* eqs 8–9; closure functional, [eq. L1](https://github.com/rickyjreyes/geometry_of_resonance/blob/main/docs/cross_paper/LOCALIZATION_AND_DOMAIN_SELECTION.md) | ψ_t = −δF/δψ\* | finds the shapes; no frequencies |
| **first order** | [independent Hamiltonian model](https://github.com/rickyjreyes/geometry_of_resonance/blob/main/docs/foundational_recovery/INDEPENDENT_HAMILTONIAN_STATUS.md) | iψ_t = δF/δψ\* | norm M is conserved; the source leaves the physical clock open |
| **second order** | *Geometry of Resonance*, App. Y.1, eq. (504); coefficients [mapped here](https://github.com/rickyjreyes/geometry_of_resonance/blob/main/docs/cross_paper/CORRECTED_ACTION_TO_EFT_KERNEL.md) | L = ½\|ψ_t\|² − ½c²ψ\*(Δ+k\*²)²ψ − ½m₀²\|ψ\|² | charge Q is conserved; used below |
| second order | *Scale–Winding Geometry* manuscript, parent equation (11) | [c⁻²∂ₜ² − Δ + H_γ]u = 0 | H_γ is postulated there; derived here |

For weak waves F has the density (1+A)k⁴ − 2k² per unit norm. With a constant m₀² this equals (1+A)(k² − 1/(1+A))² + m₀² − 1/(1+A) **[S]**. That is eq. (504) with k\*² = k_s²/(1+A). The corpus therefore already fixes the second-order law for weak waves.

> **Assumption [A1].** The same law holds at finite amplitude, with F as the static energy:
> L = ∫ |ψ_t|² − F[ψ] − m₀²|ψ|²  (time scaled so the first coefficient is 1).  (7)

This picks a preferred frame, as eq. (504) does and as Theorem 8 requires. It adds one constant, m₀². Results are given for the first-order law as well, so nothing below hides the choice.

## 2. Rings at rest and rings that turn

Let ψ = U e^{i(nφ − Ωt)}.

**Theorem 10 [P].** This solves the second-order law exactly when δF/δψ\* = νψ with **ν = Ω² − m₀²**. Then Q = 2ΩM, J = nQ and E = F + m₀²M + Q²/4M. At a given shape the energy is least at Q = 0.

So the static shapes of DERIVATION.md are the rest states, and the multiplier ν is no longer free: at rest **m₀² = −ν**. The norm, which was an input before, now follows from the action.

**Theorem 11 [P, L].** If m₀² ≥ 1 − √(2Ab) + b(1+A)/2, every field has E ≥ 0, and only the empty state has E = 0. Weak waves then have the gap m₀² − 1/(1+A) > 0 and positive energy, so there are no ghosts.
*Proof.* Theorem 1 gives F ≥ ε_s M. The bound is −ε_s, which exceeds 1/(1+A) whenever waves can be confined. ∎

**Theorem 12 [P].** Let H be the second variation of F − νM.
(a) At rest, the squared frequencies are the eigenvalues of H, so the ring is linearly stable, up to drift along its symmetries, exactly when H has no negative eigenvalue.
(b) If H > 0 apart from symmetry modes, then all frequencies are real for a turning ring and for the first-order law too.
*Proof.* (a) ψ_tt = −Hψ to first order. (b) In a sector e^{i(n±l)φ} the equations are ω²x + 2Ωω Sx = Hx and ωSx = Hx, with S = diag(1, −1). The first gives a real quadratic in ω with discriminant 4Ω²⟨x,Sx⟩² + 4⟨x,x⟩⟨x,Hx⟩ > 0. The second is similar to the symmetric matrix H^{-1/2}SH^{-1/2}. ∎

**Allowed range [N].** Together, Theorem 11 and pinching of the tube leave a window: 0.3556 ≤ m₀² < 0.375, or m between 940 and 1250. Inside it thin rings have positive energy, 53 to 75 per turn.

## 3. The loop action with time

Put the tube of DERIVATION.md Section 4 on a moving curve Γ(s,t) with norm μ and phase θ. To second order in velocities **[F]**:

S = ∫dt ∮ds { N|Γ_t^⊥|² + μ(θ_t − qT·Γ_t)² − e(μ,q) − m₀²μ − ½Bκ² },  N = ∫(∂_XU)² d²x.  (8)

N is the sideways gradient of the tube. The first-order law has −μ(θ_t − qT·Γ_t) in place of the two kinetic terms. **Every constant (μ, q, e, B, N) is computed from the straight tube.** Nothing is adjusted.

Expand about the balanced circle. The norm follows the motion without delay, which replaces e_qq by e_s = e_qq − e_μq²/e_μμ. Define

**g = μq²/N** (gradient along the loop against gradient across it),  c² = e_s/2μ.

**Result [S, F].** For large R the squared frequencies at rest are

| Family | ω² | first allowed |
|---|---|---|
| bending out of the plane | B l²(l²−1) / 2N R⁴ | l = 2 |
| bending in the plane | B l²(l²−1)² / 2N(l²+g) R⁴ | l = 2 |
| along the ring | c²(l²+g) / R² | l = 0 |

l = 1 of both bending families is a tilt or a shift and costs nothing. For the first-order law, and for a ring that turns with fixed Ω, both bending families become **ω = ω₀ l(l²−1)/R³** with ω₀ = B/2μq (first-order) or B/4Ωμq (turning).

**Check against the full field [N].** Closed rings of 28, 40 and 56 turns, extrapolated to thin rings:

| l | out of plane, ω²R⁴ | in plane, ω²R⁴ | along the ring, ω²R² | first-order law, ωR³ |
|---|---|---|---|---|
| | tube / rings | tube / rings | tube / rings | tube / out / in |
| 0 | | | 5.196 / 5.195 | |
| 2 | 344.1 / 343.7 | 125.2 / 125.3 | 10.10 / 10.09 | 22.81 / 22.78 / 22.70 |
| 3 | 2064 / 2063 | 1247 / 1243 | 16.22 / 16.20 | 91.2 / 91.2 / 90.2 |
| 4 | 6881 / 6866 | 5099 / 5064 | 24.79 / 24.76 | 228.1 / 228.0 / 224.3 |
| 5 | 17204 / 17102 | 14119 / 13932 | 35.81 / 35.76 | |

**Check in real time [N].** A separate 3D program with no symmetry was started from a ten-turn ring bent slightly in modes 2 and 3 and left to run. It gave ω = 0.03760 and 0.07787. The predicted values are 0.03763 and 0.07793. All ten turns survived.

## 4. The seven links

| Link | Result | Basis |
|---|---|---|
| 1. Confinement | κᵣa₂² > 2β(a₄δᵣ²+κᵣ)² | [P, L], Theorem 2 |
| 2. Equilibrium geometry | e − μe_μ − qe_q = 0 fixes the length per turn λ₀; m₀² fixes the norm; R = nλ₀/2π | [F, N] |
| 3. Curvature and torsion | at rest κ = 1/R and τ = 0. An out-of-plane mode twists the ring by l(l²−1)z/R², so l = 2 is the first mode with torsion | [S] |
| 4. Polarization | derived, not chosen. Along the ring: weight l²/(l²+g) along the tangent and g/(l²+g) along the normal. In-plane bending: the reverse. Out of plane: all binormal | [S] |
| 5. Phase winding | n is kept by small motions. J = nQ; a ring at rest has no charge and no angular momentum but a persistent toroidal current | [P] |
| 6. Stable eigenmodes | table in Section 5 | [N] |
| 7. Spectral scales | ω ∝ 1/R² (bending) and 1/R (along the ring), in units set by k_s | [F, N] |

**The manuscript's operator.** It postulates H_γ = −∂ₛ² + ⅔(κ²+τ²) for equal polarization. The field gives the same form for one family only, motion along the ring: **c²(−∂ₛ² + gκ²)**. The number g is not ⅔. It is 4.24 here and lies between 3.0 and 17.1
in 24 other tubes. Bending modes follow a fourth-order operator that the manuscript does not contain.

## 5. Stable modes

| State | At rest, second-order law | Turning, or first-order law |
|---|---|---|
| thin rings, m₀² = 0.3625 | n = 9 to 28 stable; 8 buckles in its plane; none found at 7 | stable wherever H > 0 (Theorem 12) |
| thin rings, m₀² = 0.358 | n = 8 to 16 stable; 7 buckles; none found at 6 | same |
| n = 8, m = 998 (open before) | **just unstable**: ω² = −4.6 × 10⁻⁶ on three grids, −4.3 × 10⁻⁶ in a larger box | not covered by the theorem |
| A = 1, m = 620 | n = 20 buckles, n = 40 and 60 stable | same |
| one turn, M = 1100 to 1700 | stable, but only at m₀² = 0.265 to 0.296, where the empty state is not the absolute minimum | beside a stable vacuum it must turn, Ω ≥ 0.24 to 0.30; it cannot break up into free waves |
| two turns, M = 8000 | same, at m₀² = 0.319 | same, Ω ≥ 0.19 |

**A rule for winding, but only a lower limit.** The action constant m₀² sets the smallest number of turns that can rest. Every larger n is allowed as well.

Stable means a local minimum with the winding kept. Existence of rest states with free norm is numerical. It is not covered by Theorem 4, which holds at fixed norm.

## 6. What the rings supply to the scale–winding equation

The equation k = 2πn_w/|β ln(λ₂/λ₁)| needs an exponent, a pair and an integer.

* **Exponent.** The levels are λ = ω², and an excitation energy is ħω. So **β = ½** at rest, as the manuscript assumes. **[P, given A1]**
* **Pair.** Out-of-plane bending is the only family whose ratios contain no constant. Its first pair is l = 2, 3 with **λ₂/λ₁ = 6**. Extrapolated rings give 6.003.
* **Integer.** n_w = 1 is the lowest choice. The dynamics does not derive it. **[A2]**

| Case | k in ln m | k in ln q² |
|---|---|---|
| thin ring at rest, l = 2, 3 | 4π/ln 6 = **7.013** | 3.507 |
| thin turning ring, l = 2, 3 | 2π/ln 4 = 4.532 | 2.266 |
| ring at rest, 9 to 28 turns | 8.86 to 7.34 | 4.43 to 3.67 |
| along the ring, first pairs | 59, 28, 27; depends on g | |

This is a new derivation, not the circular-loop assignment that failed. There the levels were those of H_γ on a circle, and the ratio was √(5/2) in mass.

**Why 7.013 is not evidence, although CMS recorded 7.026.**
* The CMS files give 7.24 ± 0.19, so they cannot single out 7.013.
* I count eight values between 4 and 17 that need no parameter. One of them falls within 0.19 of a random number in that range 21% of the time, and as close as 7.013 is to 7.24, 24% of the time.
* I knew the CMS value before deriving this.
* The equation gives a frequency for one pair. The ring levels are not a geometric series: the ratios are 6, 10/3, 5/2. Nothing here produces an oscillation in an event rate.
* ħω is the energy of a vibration, not the mass of the ring. Reading it as a dimuon mass needs a transition that releases exactly ħω.

## 7. Selection rule, and what it says about dimuons

**Proposition 13 [P].** A ring e^{inφ} is unchanged by a rotation combined with a phase change, so K = J_z − nQ is conserved. A quantum of mode l has K = ±l. In a ring without charge its angular momentum is therefore **at least l**.

Bending starts at l = 2. A muon pair from a single photon or Z, or from the usual b → sμμ operators, carries angular momentum 0 or 1. **So the √6 pair cannot be produced or read out by one dimuon at leading order.**
The modes this does not exclude are l = 0 and l = 1 along the ring. Their ratio, (1+g)/g, depends on the coefficients. This counts against using 7.013 for CMS or LHCb dimuon spectra.

## 8. The LHCb slope

The recorded slope 1.2283 compares two sets of winding indices, lower sideband against signal window. It is a ratio of two frequencies, not a frequency.

* With the same pair of modes, one ring gives slope **exactly 1**, and so do two rings related by a change of size alone. **[P]**
* Two different rings give the ratio of their k. Over the stable rings at m₀² = 0.3625 it ranges from **0.79 to 1.26**. **[N]**

So 1.228 is allowed and not selected. The dynamics does not determine it, and the sideband contains no signal particle to supply a second ring. The earlier finding stands that the slope is unstable (1.003 to 1.228) under changes of the analysis.

The transferred LHCb frequency 3.513 already failed. The value 3.507 cannot be told apart from it, so it inherits that failure. I did not run the test again.

## 9. Relations that could be measured

These contain no free constant, for thin rings. None has been compared with data, because no set of particles is known to be such a ring.

1. **Bending ladder at rest:** ω₂ : ω₃ : ω₄ : ω₅ = 1 : √6 : √20 : √50. Turning: 1 : 4 : 10 : 20.
2. **Two families, four frequencies:** with x_l = (in-plane ω_l/out-of-plane ω_l)², **8/x₃ − 3/x₂ = 5** [S]. Rings extrapolate to 5.02 [N]. At 28 turns the relation is still off by 6%.
3. **Bending against inertia:** ω_l² = 2l²(l²−1)E_b/(M_z R²), where E_b is the bending energy and M_z the inertia along the axis [S].
4. **Spinning rings:** the least energy at angular momentum J obeys E² = αJ + const, with α from the tube [S]. At m₀² = 0.38, where rings must turn, rings of 20 and 28 turns give 33.5 and the tube gives 33.3 [N]. Straight lines of this kind are known for hadrons, but any spinning closed string gives them, so this is no test of the theory.
5. **Angular momentum:** a vibration with l waves needs J ≥ l.

## 10. What is still open

**Completed mathematics.** Theorems 1 to 12, Propositions 9 and 13, the loop action (8), its three spectra, the polarization weights, and the numbers in Section 6.

**Unresolved physics. No particle is assigned.**
* **[A1]**, the second-order law at finite amplitude, is a choice. The first-order law gives different ratios. The corpus supports both and derives neither from the other.
* **Rings are not relativistic particles.** The inertia in the plane is 2.4 to 2.8 times that along the axis, so no single c gives E = Mc². A Lorentz-invariant medium is missing, in line with Theorem 8.
* k_s, A, b and m₀² remain inputs. No physical length or energy follows.
* Nothing selects one n, only a smallest one. Whether a real ring rests or turns is not determined.
* No map leads from ring levels to an event rate, and the coupling to photons is not derived.
