# From the field energy to the loop: complete derivation

Labels: **[P]** proved here; **[S]** identity checked by computer algebra (`symbolic.py`); **[L]** algebraic step checked in Lean
(`formal/Closure.lean`); **[F]** formal expansion, confirmed numerically but not proved with error bounds; **[N]** numerical; **[A]** physical assumption.
No measured particle property is used anywhere.

## 0. What the existing theory supplies

| Source | Supplies | Limits |
|---|---|---|
| *Phase–Flux Field*, eqs 8–9, doi 10.5281/zenodo.17578766 | field equation ∂ₜA = (r − aΔ − bΔ²)A − β\|A\|²A; energy; wavenumber k\* = √(a/2b); energy only falls | repulsive, so it makes patterns and not localized objects |
| Closure functional, [eq. L1](https://github.com/rickyjreyes/geometry_of_resonance/blob/main/docs/cross_paper/LOCALIZATION_AND_DOMAIN_SELECTION.md) | finite wavenumber **and** curvature feedback κᵣ\|Δψ\|²/(\|ψ\|²+δᵣ²) at fixed norm; bounded below; finite size for every fixed shape | left open: binding and compactness in infinite space, stability |
| *Emergence of Effective Mass*, App. B.4 and C, doi 10.5281/zenodo.17459463 | an action for a loop with bending and twist, winding constraint, rod equations | length is imposed (inextensible), so shape is selected and size is not |
| *Rest Energy from Density-Weighted Loop Curvature*, eq. 3.1, doi 10.5281/zenodo.20533537 | locking functional ∮w(∂ₛφ − σ)², σ = √(κ²+τ²); a unit timelike field uᵘ | loop, weight and size are given, not solved for |
| *Filament reduction*, doi 10.5281/zenodo.22706338 | coordinates along a filament, q = χ′ − ℓΩ, twist holonomy, thin-shell ratio η² = 1/2 | scale-free; says itself that stability is an open spectral question |
| *Geometry of Resonance*, §30–31 and eqs 153–158, doi 10.5281/zenodo.15644222 | U(1) covariant derivative; analogy between curvature and Maxwell fields | the analogy is postulated, not derived from the action |
| Covariant action S004, [corrected closure notes](https://github.com/rickyjreyes/geometry_of_resonance) | relativistic action with squared curvature terms | no finite wavenumber around zero field; ghosts for the finite-wavenumber sign |

The closure functional is the only one with a wavelength, a confining feedback and a lower bound together. It is the starting point.

## 1. The functional

F[ψ] = a₄‖Δψ‖² − a₂‖∇ψ‖² + (β/2)‖ψ‖₄⁴ + κᵣ∫|Δψ|²/(|ψ|²+δᵣ²),  ‖ψ‖² = M, all coefficients positive.

Set k_s² = a₂/2a₄, lengths in 1/k_s, ψ in δᵣ, energy density in a₄δᵣ²k_s⁴. Then

F = ∫ (1 + A/(1+ρ))|Δψ|² − 2|∇ψ|² + (b/2)ρ²,  ρ = |ψ|²,  **A = κᵣ/a₄δᵣ²,  b = 4βδᵣ²a₄/a₂².**

Field equation, with multiplier ν for the norm and P = (1 + A/(1+ρ))Δψ:

ΔP + 2Δψ − A|Δψ|²ψ/(1+ρ)² + bρψ = νψ.  (1)

## 2. The theory confines, and the condition is exact

**Theorem 1 [P, L].** Let ε(ρ) = −(1+ρ)/(1+ρ+A) + bρ/2. In every dimension, F[ψ] ≥ ∫ρ ε(ρ) ≥ M min ε.

*Proof.* ‖∇ψ‖² = −Re∫ψ\*Δψ ≤ ∫√ρ|Δψ|. With c = 1 + A/(1+ρ) and y = |Δψ|, c y² − 2√ρ y ≥ −ρ/c. Integrate. ∎

ε is strictly convex, with slope b/2 − A/(1+A)² at ρ = 0. If the slope is negative the minimum is at ρ_s = √(2A/b) − 1 − A, where
k² = 1 − √(Ab/2) and ε_s = −1 + √(2Ab) − b(1+A)/2 [S]. A plane wave of that density and wavenumber attains it. Spreading a wave to zero density gives ε(0) = −1/(1+A).

**Theorem 2 [P, L].** If κᵣa₂² ≤ 2β(a₄δᵣ²+κᵣ)², every nonzero field in ℝᵈ has F > ε(0)M, while spreading approaches ε(0)M. There is no confined ground state at any norm.
If **κᵣa₂² > 2β(a₄δᵣ²+κᵣ)²**, then inf F/M → ε_s < ε(0) as M → ∞, so large enough norms are bound.

*Proof.* First part: Theorem 1 with ε(ρ) > ε(0) for ρ > 0. Second part: cut a plane wave of density ρ_s to a ball of radius R. The boundary costs O(R^{d−1}) against volume R^d. ∎

**Theorem 3 [P], d ≤ 3.** If inf F < ε(0)M at norm M, a minimizer exists for some norm M₁ ≤ M.

*Proof.* F ≥ ½‖Δψ‖² − CM, so a minimizing sequence is bounded in H². *No vanishing:* if the norm in every unit ball tends to 0, the uniform Hölder bound of H²
gives sup|ψ_j| → 0. Then the quartic term and ∫|Δψ_j|²ρ/(1+ρ) vanish and F ≥ ε(0)M − o(1), a contradiction. So after translation ψ_j ⇀ φ ≠ 0. *Splitting:* let r_j = ψ_j − φ, which tends to 0
uniformly on balls. Cross terms with Δr_j vanish because weight × Δφ converges strongly. Inside a ball the remaining term (1+A/(1+ρ_j))|Δr_j|² is not negative and ∇r_j → 0, so it can be dropped. Outside a large ball
the weight at ψ_j differs from that at r_j by at most C sup_{|x|>R}|φ|. Hence with a cut-off, I(M) ≥ F[φ] + I(M − M₁) ≥ I(M₁) + I(M − M₁), where I is the infimum. Placing compactly supported fields far apart gives the opposite
inequality, so F[φ] = I(M₁). ∎

The source lists this step as open and notes that a bound state must beat ε(0)M, not zero. The proof gives existence for some M₁ ≤ M, not for every M. It has not been reviewed by anyone else.

**Theorem 4 [P], d = 3.** If the condition of Theorem 2 holds, then for every integer n equation (1) has a localized solution U(r,z)e^{inφ} with winding n and angular momentum exactly n per unit norm.

*Proof.* Repeat Theorem 3 among fields U(r,z)e^{inφ}. A concentration point cannot escape to large r, since rotation would make about r copies of a fixed norm. It can move in z, which is a symmetry. The centrifugal
cost of a large column with ψ ∝ e^{ikz+inφ} grows only like the logarithm of its width per unit height, so large norms are bound. By the principle of symmetric criticality the minimizer solves (1) in full. ∎

## 3. The current is solenoidal

**Theorem 5 [P].** Every solution of (1) has ∇·J = 0 with J = Im(ψ\*∇P − P∇ψ\* + 2ψ\*∇ψ).

*Proof.* Multiply (1) by ψ\* and take the imaginary part. The A, b and ν terms are real. Also ψ\*ΔP − PΔψ\* = ∇·(ψ\*∇P − P∇ψ\*), and PΔψ\* = (1+A/(1+ρ))|Δψ|² is real. ∎

For U real, |ψ|²∇φ = (n/r)U²e_φ is also divergence-free. The field therefore carries a **toroidal, tangential vector current** without being given one. Its curl is poloidal. This derives the statement that the flow
follows the tangent. Calling the normal and binormal directions electric and magnetic remains a postulate **[A]**.

## 4. The effective action of the loop

Around a circle of radius 1/κ, with X pointing to the centre and local phase rate q [S]:

Δ → Δ₂ − q² − κ(∂_X + 2q²X) − κ²(X∂_X + 3q²X²) + …,  measure (1 − κX) d²x ds.  (2)

Expand ψ = [U₀ + κU₁ + …]e^{iχ}. U₀ is the straight tube with norm μ per length and energy e(μ,q) per length.

**First order: the geometry equation comes from the field equation.** U₁ solves H U₁ = −S, where H is the second variation of the tube and S the curvature source. H annihilates the sideways shift ∂_XU₀, so
a solution needs ⟨∂_XU₀, S⟩ = 0. Moving the tube sideways and rescaling its length shows that this is

e − μe_μ − q e_q = 0,  (3)

the condition that the ring has no net tension. Varying the length gives the same equation. The overlap measured on the grid falls as h²: −0.0041, −0.0018, −0.0010 at h = 0.30, 0.20, 0.15 **[N]**.

**Second order.** E = ∮[e(μ,q) + ½B κ²]ds, with B = 2(direct terms of (2) + ½⟨S,U₁⟩) **[F]**. Nothing in B is chosen. With winding constraint and norm constraint the action of the loop is

**S[μ,χ,Γ] = ∮[ e(μ,q) + ½B(μ,q)κ² ] ds − ν(∮μ ds − M),  q = χ′ − ℓΩ,  ∮χ′ds = 2πn.**  (4)

Its variations are coupled:

* density: e_μ + ½B_μκ² = ν
* phase: J = e_q + ½B_qκ² is constant along the loop
* shape, with T = e − μν − qJ and twist moment G = ℓJ (B constant):
 Bκ″ + ½Bκ³ − Bκτ² − Tκ + Gκτ = 0,  2Bκ′τ + Bκτ′ − Gκ′ = 0.  (5)

These are the rod equations of *Emergence of Effective Mass*, App. C, with two changes. The tension is not a free multiplier, and the length is an unknown that (3) fixes.

**Length.** For n turns with norm m = M/n each, put L = nλ. Then

E_n = n G(λ) + 2π²B/(nλ) + …,  G(λ) = λ e(m/λ, 2π/λ).  (6)

G has an interior minimum λ₀, so **R ≈ nλ₀/2π** and E_n/n = G₀ + C/n² + …, C = 2π²B/λ₀.

| A, b, m | λ₀k_s | B | C from the tube | C from closed rings [N] |
|---|---|---|---|---|
| 4, 0.1, 998 | 11.166 | 381.2 | **673.8** | **670.8** |
| 1, 0.1, 509 | 8.382 | 376.0 | **885.4** | **886.4** |

**Scale degeneracy.** For the reduced operator −∂ₛ² + κ² + τ², stretching the loop by s multiplies every level by s⁻². There is no stationary size. In F the terms a₂ and a₄ scale differently and G has a minimum.
The degeneracy is an artefact of dropping the rest of the energy.

**Curvature and torsion.** For ℓ = 0 the torsion enters (4) only at higher order, so (5) gives τ = 0 and a circle, κ = 2π/nλ₀. A nonzero torsion needs an internally twisted tube (ℓ ≠ 0) with |ℓJ|R/B > √3 (Section 5).

## 5. Stability

**Theorem 6 [P, S].** For E = ∮f(κ)ds and the circle in balance, f = κf′, the second variation in mode l is

in plane: πf″(l²−1)²/2R³,  out of plane: πf′l²(l²−1)/2R².

*Proof.* The second variation is quadratic in u, u′, u″ with constant coefficients, so on cos lθ it is a quadratic polynomial in l². Three values fix it, and l = 1 to 5 were computed. ∎

The circle is stable exactly when f″ > 0 and f′ > 0. l = 1 is translation and tilt. With a twist moment G and f = ½Bκ² + ½Bκ₀², mode l buckles at |G|R/B = √(l²−1), first at √3, the classical twisted-ring value.

Bending also moves norm and phase along the loop. Eliminating them gives f″ = B − (3/2)Dκ², D = ∇Bᵀ(∇²e)⁻¹∇B, so **small rings can buckle in their plane and large ones should not** [F]. The out-of-plane mode agrees with the full calculation at n = 20 (1.4 against
1.6 × 10⁻⁴) and is half of it at n = 14. The in-plane threshold is predicted at n ≈ 20 and found between 8 and 10, because the expansion is no longer small there. The report uses the full second variation of F instead.

**Straight tube [N].** At the balance point (3) every mode tested (l = 0 to 3, thirteen wavelengths) is stable at A = 4, m = 998 and 1150 and at A = 1, m = 509 and 620. At A = 4, m = 900 it pinches. At m = 1317 and A = 1, m = 733 the shift mode is −1.5 × 10⁻⁴
and −4 × 10⁻⁵, within grid error of zero.

**Closed rings and compact states [N].** Results are in the [report](REPORT.md). The test is the second variation of F in each sector e^{i(n±l)φ} and, separately, relaxation in an unconstrained 3D box after random waves are added.

## 6. A proved bound on the first ratio of one loop

**Theorem 7 [P, S, L].** For −∂ₛ² + κ² + τ² on a smooth closed space curve with constant weight,

λ₁ ≤ 5λ₀ − 3⟨κ²⟩ − 4⟨τ²⟩ < 5λ₀,

averages in the ground state. With mass ∝ √λ the first ratio is **below √5 ≈ 2.236**.

*Proof.* Let x_a be the coordinates of the curve and φ₀ the ground state. Expanding x_aφ₀ in eigenfunctions gives Σ_{k≥1}|⟨φ_k,[H,x_a]φ₀⟩|²/(λ_k−λ₀) = ∫x_a′²φ₀², and the k = 0 term is zero. Sum over a: the right side is 1, and
Σ‖[H,x_a]φ₀‖² = ∫(κ²φ₀² + 4φ₀′²), since |x′| = 1 and x′·x″ = 0. So λ₁ − λ₀ ≤ ∫(4φ₀′² + κ²φ₀²). Insert λ₀ = ∫(φ₀′² + (κ²+τ²)φ₀²). ∎

This is a known type of commutator inequality for Schrödinger operators, applied here. It is an equality for the circle. **The value 2 remains a numerical observation**: no loop tried exceeded it, and no proof is known to me.

## 7. Why F cannot be the rest energy of a relativistic particle as it stands

F has no time in it. To give a rest mass it must be the energy at rest of a relativistic theory.

**Theorem 8 [P, S].** Let K(k²) be the static quadratic energy of waves around a Lorentz-invariant vacuum.
(i) If it comes from one field with a local action φ\*P(k²−ω²)φ, P a real polynomial, and all modes are stable and of positive energy, then K is linear in k².
(ii) More generally, for any number of fields, local or not, whose static response is an unsubtracted sum 1/K(k²) = ∫dρ(m²)/(k²+m²) with ρ ≥ 0, K is strictly increasing.
In both cases K has no minimum at a nonzero wavenumber.

*Proof.* (i) Healthy modes need simple real zeros of P with P′ of one sign at all of them. Between neighbouring simple zeros P′ changes sign, so there is only one. (ii) Each term falls with k². ∎

The closure functional has K = (1+A)k⁴ − 2k² for weak waves, with its minimum at k² = 1/(1+A). Hence **the finite wavelength of WCT cannot belong to a healthy Lorentz-invariant vacuum.** It needs a medium: a state of finite density or a preferred time direction.
The fixed norm M and the unit timelike field uᵘ in the rest-energy paper both point that way, but no equation gives either of them dynamics.

**Proposition 9 [P].** The coefficient sets (a₄, a₂, β, κᵣ, δᵣ) with the same A and b but any k_s > 0 are all allowed. They give the same dimensionless results. So F contains a length, a₂ and a₄ fix it, and no argument from F alone can give its value.

## 8. The rest-energy rules do not agree with F

In a state U(r,z)e^{inφ} the flow lines are circles with phase rate n/r and curvature 1/r, so ⟨∂ₛφ⟩ = n⟨√(κ²+τ²)⟩ exactly **[P]**.

* **n = 1: the locking condition ∂ₛφ = √(κ²+τ²) holds exactly on every flow line.** The compact one-turn state solves the field equation and satisfies the locking rule at the same time, and both forms of the mass law agree on it.
* **n > 1: locking fails by the factor n.** The thin rings that are stable (n ≥ 10 in the example) are not locked states.

For large n the readings separate:

| Reading | n dependence |
|---|---|
| field energy F | ∝ n |
| m = (ħ/c)⟨∂ₛφ⟩ | tends to the constant ħq₀/c |
| m = (ħ/c)⟨√(κ²+τ²)⟩ | ∝ 1/n |

A time law must decide between them.

## 9. What is missing, stated exactly

> **The time part of the action, for a medium in which the static energy is F.**

It cannot be derived from F, because F has no time derivatives and many time laws share the same F: the corpus itself uses a dissipative flow, a Schrödinger flow and a wave equation. Theorem 8 rules out the simplest completion. It would supply four things
that are open now: which quantity is the rest energy (Section 8); the conserved charge that is M, and a quantum rule for its size; the coupling of the current J to light; and the frequencies of ring modes. The length 1/k_s and the numbers A and b would still
be needed as input or from a deeper theory.
