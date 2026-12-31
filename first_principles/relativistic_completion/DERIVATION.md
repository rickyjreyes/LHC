# From the WCT field equations to what a detector could see

Labels: **[P]** proved here or in a cited theorem, **[L]** algebra also checked in Lean ([formal/Relativistic.lean](formal/Relativistic.lean)), **[D]** derived as a leading-order or large-l expansion, no error bound, **[N]** numerical, **[A]** assumption.
Computer algebra repeats the formulas in [symbolic.py](symbolic.py). Results and failures are in [REPORT.md](REPORT.md).

## 1. Starting point

The energy is the closure functional of *Geometry of Resonance*, eq. (L1), in the units of [../confinement_dynamics](../confinement_dynamics/DYNAMICS.md): length 1/k_s with k_s² = a₂/2a₄, amplitude δᵣ, ρ = |ψ|².

F[ψ] = ∫ [ c(ρ)|Δψ|² − 2|∇ψ|² + bρ²/2 ],  c(ρ) = 1 + A/(1+ρ),  A = κᵣ/a₄δᵣ²,  b = 4βδᵣ²a₄/a₂². (1)

Write h = m₀², c₀ = c(0) = 1+A, q = k², q₀ = k₀² = 1/(1+A). A weak wave in the vacuum has the stiffness

**D(q) = h − 2q + (1+A)q².** (2)

Its minimum lies at q₀, on a whole sphere of wavevectors. This finite wavelength is what confines waves in WCT (Theorems 1 to 4 of the earlier derivation). Examples use A = 4, b = 0.1. These are examples and not fits.

Already established and used here: the comparison of the two time laws, the function Z(ρ), the rotating frame and the stress identity in the author's [strong_wave](../confinement_dynamics/strong_wave/DERIVATION.md) and [strong](../confinement_dynamics/strong/STRONG_WAVE_TEMPORAL_CLOSURE.md) studies, and Theorems 1 to 13 in [../confinement_dynamics](../confinement_dynamics/DYNAMICS.md).

## 2. Which time law

The corpus contains two laws:

* Law S, first order: iψ_t = δF/δψ\*. Action density −Im(ψ\*ψ_t) − F, up to sign convention.
* Law W, second order: ψ_tt = −δF/δψ\* − hψ. Action density |ψ_t|² − F − hρ.

**2.1 One comes from the other, but not for a ring at rest [P].** Put ψ = e^(−iΩt)u. Then |ψ_t|² = |u_t|² − 2Ω Im(u\*u_t) + Ω²ρ. If u changes slowly, |u_t| ≪ Ω|u|, the first term can be dropped and law W becomes law S for u, with time measured in units of 2Ω. The correction is of relative order (frequency of u)/2Ω. A resting ring has Ω = 0. No such limit exists there, and the two laws are then different theories.

**2.2 All local kinetic terms.** Take every term with at most two time derivatives and no further space derivatives that is invariant under a constant phase. Let j = Im(ψ\*ψ_t). Since |ψ_t|² = (ρ_t²/4 + j²)/ρ, the general form is

T = Z(ρ)|ψ_t|² + Y(ρ)ρ_t² + X(ρ)ρ_t j + η(ρ) j + (total derivatives). (3)

**Theorem 1 [P, L].** *F does not change under conjugation C: ψ → ψ\*. If the whole action has this symmetry, then X = η = 0. The law is second order.*
*Proof.* ρ and ρ_t are even and j is odd. An even T therefore has no term with one factor j. The constant-over-ρ case of η is the time derivative of the phase and gives no equation of motion. ∎

Law S violates C. It has one sign of charge only, so no antiparticle. It still has a time reversal, combined with conjugation, so T-symmetry does not exclude it.

**Theorem 2, nonuniqueness [P].** *Every Z > 0 and Y ≥ 0 with Z(0) = 1 gives a conserved, positive kinetic energy, the same weak-wave law, the same resting states with the same energies, and the same verdict on which of them are energy minima. Different Z or Y give different vibration frequencies.*
*Proof.* Resting states are the stationary points of F + hM, which contains neither Z nor Y. In the quadratic action around ψ = 0, Z enters only through Z(0) and Yρ_t² is of fourth order. Around a resting state ψ₀ the quadratic kinetic form is Z(ρ₀)|χ_t|² + 4Y(ρ₀)(Re ψ₀\*χ_t)², so the frequencies change. ∎

So the axioms (energy functional, phase symmetry, weak-wave law, energy conservation) do not select a law. This extends the author's result for Z.

**Smallest extra principle.** For the *order* of the law: symmetry between particle and antiparticle. A finite signal speed also needs second order, but it needs a changed energy as well (Section 5). For the *functions* Z and Y: one measured time-dependent quantity at finite density, or exact Lorentz symmetry. Section 3 shows that the second is not available.

**2.3 Results that do not depend on the choice.** For all laws of Theorem 1: the ratios 1:√6:√20:√50 and the relation 8/x₃ − 3/x₂ = 5 of thin resting rings, because every thin ring sees one constant value of N and g; and the spacing of the threshold levels (Section 6). The spacing holds for law S as well. The number of threshold series is two for second order and one for first order. That number would tell the laws apart.

## 3. Why a Lorentz-invariant vacuum is not possible

**Theorem 3 [P, L for finite sums].** *Take a Poincaré-invariant vacuum, states of positive norm and energy, and a scalar field whose static response has the usual spectral form without contact terms, G(q) = ∫dσ(μ²)/(q+μ²), σ ≥ 0. Then the stiffness 1/G is increasing and concave in q. The WCT stiffness (2) falls for q < q₀ and is convex. No such theory has it, for any A ≥ 0 and any h.*
*Proof.* Each term 1/(q+μ²) falls with q, so G falls and 1/G rises. By the Cauchy–Schwarz inequality G G″ ≥ 2G′² holds, so (1/G)″ = (2G′² − GG″)/G³ ≤ 0. But D′(q) = 2(1+A)q − 2 < 0 below q₀, and D″ > 0. ∎

This sharpens Theorem 8 of the earlier study: both the sign of the slope and the sign of the curvature are wrong.

**The same obstruction in the action [P, L].** Lorentz symmetry replaces q by q − ω². The term linear in ω² is ω²D′(q). *Inertia equals the slope of the stiffness.* Below q₀ it is negative, which is a ghost.

**The same obstruction in the stress tensor [P].** For a plane wave of law W, momentum density is 2ωk a² and energy flux is 2ωk a² D′(q). Lorentz symmetry requires them to be equal (c = 1), so D′ = 1. In WCT D′ = 0 at q₀.

**What exactly is excluded.** Three properties: (i) a vacuum that prefers a finite wavelength, (ii) positive norm and energy, (iii) Lorentz invariance of the vacuum. Any two are possible, all three are not:

| Kept | Theory | Lost |
|---|---|---|
| (i), (ii) | WCT as written, or its finite-speed form in Section 5 | rest frame of a medium |
| (i), (iii) | covariant parent, Section 4 | ghosts, growing waves |
| (ii), (iii) | ordinary relativistic scalar | the term −a₂\|∇ψ\|² and with it WCT confinement |

The theorem does not say that relativistic fields cannot form lumps. It says that they cannot do it through the WCT mechanism (2).

## 4. The covariant parent and the inertia of a ring

Replace ∇ by ∂_μ and Δ by □ = Δ − ∂_t² (c = 1):

L = −c(ρ)|□ψ|² + 2(|∇ψ|² − |ψ_t|²) − bρ²/2 − hρ. (4)

**Theorem 4 [P, L].** *Every resting state of (1) with zero charge solves (4) exactly. Boosted, it has energy γH and momentum γHv, with H = F + hM. Its inertia is H in every direction.*
*Proof.* For fields without time dependence the equations coincide, and L integrates to −H. L is a scalar, so a boosted solution has the action −H∫√(1−v²)dt. Energy and momentum follow.
As a direct check, insert u(x − vt) and expand: the action is −H + vᵢvⱼ(2D_ij − 2G_ij) with D_ij = Re∫c Δu\* ∂ᵢ∂ⱼu and G_ij = Re∫∂ᵢu\*∂ⱼu. A linear deformation x → (1+ε)x of a stationary state must not change H to first order. That gives Hδ_ij = 4(D_ij − G_ij), so the action is −H + Hv²/2. ∎

**What this says about the anisotropy.** Law W gives the inertia 2G_ij, which differs by 2.39 to 2.68 between directions [N]. The covariant action gives H in each direction, to 1 part in 10⁴ for 9, 12, 16 and 20 turns [N]. So the anisotropy does not come from a missing deformation mode or a wrong mass formula. **It comes from the kinetic term, which belongs to a preferred frame.** Averaging over directions does not repair it: the average divided by H runs from 3.3 to 4.3 over the same rings, so no single c gives E = Mc² [N].

**Why (4) is not the answer [P].** Its vacuum has ω² = q − q₀(1 ± is) with s² = (1+A)h − 1. The two roots are complex for every stable vacuum of (1). Waves grow; at h = 0.3625 and q = q₀ the rate is 0.30. The Euclidean correlator changes sign, so no positive norm exists in the usual quantization. Whether a consistent quantum theory with such complex pairs exists (as proposed for Lee–Wick models) is an open question that I do not use.

**One consequence for mass.** Under any exact Lorentz symmetry the rest mass is the total field energy H/c². The short forms of the density-weighted rest energy, which differ by the factor n for a ring of n turns, cannot then both be the total mass. They agree with each other for one turn. Which part of H they describe is open.

## 5. A healthy completion with finite signal speed

This keeps confinement and positive energy and gives up the Lorentz-invariant vacuum. Introduce a vector field w that follows ∇ψ, with one new constant α:

E_α = −2|∇ψ|² + (2+α)|w − ∇ψ|² + c(ρ)|∇·w|² + bρ²/2,  kinetic term |ψ_t|² + κ|w_t|². (5)

* **It returns to F [P].** Minimizing over w gives F_ε = −2|∇ψ|² + ⟨Δψ, (1/c − εΔ)⁻¹Δψ⟩ + bρ²/2 with ε = 1/(2+α). F_ε grows with α and tends to F. The first correction is −ε∫|∇(cΔψ)|². The vacuum stiffness becomes D_ε = h − 2q + (1+A)q²/(1+ε(1+A)q). [L for the kernel]
* **Energy is bounded below [P, L].** With t = 1/(1+2α), E_α ≥ ∫[bρ²/2 − (1+t)²ρ/c(ρ)].
 *Proof.* With g = ∇ψ and X = w − g, the first two terms of (5) equal αX² + 2w² − 4w·g, and also −2w·g − 2w·X + αX² ≥ −2w·g − w²/α. Take t of the first and 1−t of the second. The w² terms cancel and −2(1+t)w·g is left. Integrate by parts and complete the square with c|∇·w|². ∎
 The bound is within 0.002 of the exact one for a vacuum at ε = 0.05. The vacuum is lowest if h ≥ max over ρ of (1+t)²/c − bρ/2 = λ − √(2λAb) + b(1+A)/2, λ = (1+t)².
* **Signals have a top speed [P].** The highest derivatives are ψ_tt − αΔψ and κw_tt − ∇(c∇·w). The speeds are √α and √(c/κ). With κ ≥ (1+A)/α no signal exceeds √α. In a simulation less than 10⁻⁵ of a pulse gets ahead of this limit, and the amount falls as the grid is refined. The original law puts 7% there at the same time [N]. (The part of w without divergence does not propagate. A term τ|∇×w|² gives it a finite speed and makes the system strictly hyperbolic.)
* **Rings survive [N].** At ε = 0.01, 0.02 and 0.05 the 9-turn ring stays confined.

**In covariant form.** Let a medium with four-velocity u^μ define the space directions, h^μν = g^μν + u^μu^ν. Replace ∇ by h^μν∂_ν and ∂_t by u^μ∂_μ in (5). If u^μ is itself a field, for instance the normalized gradient of the phase of a superfluid, then the action is Lorentz invariant and only its ground state is not. The equations remain local and causal as long as √α is below the speed of light. At quadratic order the medium's own waves do not mix with ψ around ψ = 0. This is the known setting of spontaneously broken boosts ([Alberte and Nicolis](https://arxiv.org/abs/2001.06024)).

**What it does not repair.** The inertia of rings stays anisotropic, 2.46 to 2.75 [N]. A ring is then an excitation of a medium, not a relativistic particle. If light is the top speed, ε cannot be zero, and (1) holds only as the slow limit.

*Status.* The completion is an extension with new constants (α, κ, the medium). I do not claim that it is unique or that nature has it. It shows that the obstruction of Section 3 is about Lorentz invariance and not about causality or stability.

## 6. A recurrence that the equations do contain

**6.1 Statement [D, N].** *Let U be a localized neutral resting state of (1), smooth and decaying with the exponential tail of its linear equation, and let b < 2A/(1+A)², the condition for confinement. Then infinitely many excitations are bound to it just below the threshold ω₀² = h − 1/(1+A) of free waves. Their distances δ_l = ω₀² − ω_l² fall geometrically:*

**δ_l/δ_{l+1} → e^(2η)(1+1/l)³,  cosh²η = (1+A)h,  or  tanh η = ω₀/ω(0),** (6)

*where ω(0)² = h is the squared frequency of a uniform weak wave.* The spacing depends only on the vacuum. It does not depend on the shape of the state, on b, or on the time law.

**6.2 Derivation.** Around U the excitations obey (D + W)χ = ω²χ with W localized. Near the sphere |k| = k₀ the vacuum operator is ω₀² + a(k−k₀)², a = 4k₀²(1+A) = 4. For each angular momentum l the resolvent is therefore dominated by one function, f_l = k₀√(2/π) j_l(k₀r):

(D − ω²)⁻¹ = (π/√(aδ)) |f_l⟩⟨f_l| + G′.

This is a one-dimensional problem in every partial wave, so any attraction binds. That such vacua bind infinitely many states is known for kinetic energies that vanish on a sphere ([Hainzl and Seiringer](https://arxiv.org/abs/0808.3737)). The exact condition for a level is

√δ = −(π/√a)⟨f_l, W(1 + G′W)⁻¹f_l⟩. (7)

At large l the centrifugal barrier keeps f_l out of the core, so only the tail of W matters. The tail of U is a solution of D(−Δ)U = 0, with the root z = (1+is)/(1+A) and decay rate κ, 2κ² = |z| − Re z. W is proportional to |U|² ∝ e^(−2κr)/r². Averaged over the fast phase, on the sphere, it is −ρ̄ g with

* phase waves: g = A k₀⁴(1+Λ) − b,
* amplitude waves: g = A k₀⁴(5+Λ) − 3b,  Λ = (1+A)h ≥ 1. (8)

Both are positive under the condition for confinement [P, L]. The overlap is ∫j_l(k₀r)²e^(−2κr)dr ∝ l^(−3/2)e^(−ηl), cosh η = 1 + 2κ²/k₀² = 1 + (|z| − Re z)/q₀. With the root above this is √((1+A)h). Squaring √δ gives (6).

**6.3 Other laws.** A term Z′(0) or Y(0) adds to W a multiple of the density. The spacing stays and the strengths change: g + ω₀²Z′(0) for phase waves and g + ω₀²(Z′(0)+4Y(0)) for amplitude waves. For law S the two kinds of wave mix, one combination binds, and g is the mean of the two values (8). For the completed energy of Section 5, cosh η = 1 + (|z| − Re z)/q₀ still holds with the roots of D_ε, and tanh η = ω₀/ω(0) does not.

**6.4 Rings.** A ring mixes the partial waves of one sector (body angular momentum K, mirror sign σ). Every second l occurs, so neighbours in a series are spaced by e^(4η). The density of a ring of n turns vanishes like sin^(2n)θ on its axis, which delays the asymptotic regime to l ≫ n. My first formula left this out, and its frozen test failed.

**6.5 What a detector would see [D].** The levels lie at m_l = m_T − ħδ_l/2ω₀ below the threshold mass m_T. The recurrence is periodic in ln(m_T − m), with frequency π/η, and not in ln m. The distances shrink by a factor 3 to 40 per step in the rings computed. A resolution that is a fraction R of ω₀ separates about 1 + ln(δ₁/2ω₀²R)/ln r levels, where r is the ratio of neighbours.
Above threshold the same series modulates the rate in ln(m − m_T). For a source without structure of its own the relative size is about 2πX/sinh(πX), X = 2π/ln r. At h = 0.3625 that is 2×10⁻⁴ for r = e^(2η), and about 5% for one ring sector with r = e^(4η). It is confined to distances of about 10⁻³ω₀ and less, far inside any detector resolution.

## 7. Scale, winding, decay, and the ladder of one ring

**7.1 Scale [P].** Rescaling length, time and action changes a₂, a₄, κᵣ, β, m₀² and δᵣ and leaves every dimensionless result unchanged. ħ and c fix two of the three. One length, k_s, is left over. Vacuum stability, confinement and quantization restrict only A, b and h. **No equation in the corpus fixes k_s.** One measured length or mass is needed, and it is then an input.

**7.2 Which windings [N, with P where stated].** For given A, b, h the norm of a resting ring is fixed by its winding. So its rest energy takes separate values, one for each n, about 64 to 69 units per turn from 9 to 20 turns. This is quantization by winding at fixed couplings. The couplings themselves are continuous. In the example every n tested from 9 to 28 rests, and 7 and 8 do not.
* *Shape.* Among thin closed loops of given length only the circle minimizes the bending energy: ∮κ²ds ≥ (∮|κ|ds)²/L ≥ 4π²/L (Cauchy–Schwarz, Fenchel), with equality only for the circle [P]. Knots and other thin shapes are not stable minima at leading order. Compact one- and two-turn states exist, but only at couplings for which the vacuum is not the lowest state, unless they rotate.
* *Angular momentum.* A state of charge Q (in units of ħ) has body angular momentum K = nQ along its axis, so J ≥ n|Q|. Quantizing the rotation of a symmetric top gives E = E₀ + Q²/4M + [J(J+1) − n²Q²]/2I. In the neutral case n does not limit J.
* *Selection.* Nothing found here picks one n. Formation would need a rate, and the time law at finite density is not known (Section 2).

**7.3 Decay [N].** The empty vacuum has lower energy, so a neutral ring is metastable. Following the ring at fixed winding to smaller norm gives a path over a barrier. Its height is 0.48% of the rest energy for 9 turns and 5.2% for 20. The Euclidean action of the path is 85, 565, 1577 and 2987 for 9, 12, 16 and 20 turns. Both numbers are upper bounds, because another path may be easier. The actions are in units of the free action scale. A lifetime needs that scale and a prefactor, and neither is known.

**7.4 No recurrence in mass from one ring [D].** Out of the plane, ω_l² ∝ l²(l²−1). The function Σω_l^(−s) then has only real poles, at s = (1−2j)/2, because ω_l is l² times a power series in 1/l². A smooth level density periodic in ln ω would need complex poles. The same holds for m_l = M + ħω_l and for the other two families. The ratio of neighbours falls from √6 towards 1. So one ratio √6 does not generate a repeating spectrum, and **4π/ln 6 is not a frequency in ln m of the spectrum of a ring**. More generally (1) contains a length, so it has no discrete scale invariance.

## 8. Quantum numbers and light

**8.1 The current [P, A].** If ψ carries charge e and derivatives are made gauge covariant (an assumption, WCT does not derive it), the variation of (1) gives

J = −2e Im[P\*∇ψ − ψ∇P\* + 2ψ\*∇ψ],  P = c(ρ)Δψ,  charge density −2e Im(ψ\*ψ_t).

It is conserved by law W with any real potential. Under ψ → ψ\* it changes sign, as it must for a photon.

**8.2 States of a neutral ring.** The ring ψ = U(r,z)e^(inφ) has ψ(−x) = (−1)ⁿψ(x), and ψ\* is ψ turned by half a turn about an axis in its plane. Quantizing the rotation gives the band **0⁺⁺, 1⁺⁻, 2⁺⁺, 3⁺⁻** with energies above the first in the ratio 1 : 3 : 6. One quantum of a mode l with mirror sign σ has P = (−1)^l σ, both signs of C for l ≥ 1, and J ≥ l. `quantum.py` checks the signs on a grid and lists the states.

**8.3 Selection rules [P within 8.1, L].** One photon makes only 1⁻⁻.

| Excitation | Lowest states | One photon (muon pair) | Two photons or two gluons |
|---|---|---|---|
| ring turning | 0⁺⁺, 1⁺⁻, 2⁺⁺ | no | 0⁺⁺, 2⁺⁺ |
| out of plane, l = 2 | 2⁻⁺, 2⁻⁻ | no | 2⁻⁺ |
| out of plane, l = 3 | 3⁺⁺, 3⁺⁻ | no | 3⁺⁺ |
| in plane, l = 2 | 2⁺⁺, 2⁺⁻ | no | 2⁺⁺ |
| charge wave along the ring, l = 1; phase wave odd in z, l = 0 | 1⁻⁻ and others | yes | some |
| two bending waves, l = 2 and 3, or both l = 2 | 1⁻⁻ and others | yes, at second order | some |

So the earlier no-go for the √6 pair in single muon pairs stands. The accessible alternatives are the two-photon channels (2⁻⁺ at ω₂, 3⁺⁺ at √6 ω₂) and, in muon pairs, the sums ω_l + ω_{l+1}, in the ratio 1 : 2.0066 : 3.3464.

**8.4 Rates.** Each rate contains e, k_s, and for production a form factor at momentum m that a smooth extended field suppresses strongly. Radiative transitions follow the usual dipole form Γ = (4/3)αω³|d|², with d the overlap of the phase wave with the ring. None of these has a value without the scale and charge. I give no cross section or branching fraction.

## 9. The full chain, link by link

| Link | Status |
|---|---|
| Field energy → confined states | proved in part, numerical |
| Confined states → vibrations | ratios derived. Absolute values need Z, Y and k_s |
| Vibrations → J, P, C | derived |
| J, P, C → allowed channels | derived if ψ carries charge minimally |
| Channels → amplitudes | **unresolved:** charge, form factor, production |
| Amplitudes → event distribution | **unresolved:** depends on all of the above and on the background |

**The LHCb slope.** The number 1.2283 is the ratio of the best-fitting frequencies in two mass regions. For one ring the ratio of two winding rates is exactly 1. For two different stable rings it lies between 0.79 and 1.26. Smooth simulated spectra without any wave give such slopes too, with a central 68% range of 0.96 to 1.66 for one common background ([earlier study](../MANUSCRIPT_SECTION.md)). It is therefore an analysis-dependent statistic and not a frequency or a coupling. I assign no particle to the sideband.

## 10. What five sigma would take

Counts in bins of x = ln m are compared with a smooth background times 1 + a cos(kx + φ). The background is a polynomial of free coefficients times a known shape. The gain q in χ² from the two wave terms is distributed as χ² with two degrees of freedom at fixed k. With a real wave,

⟨q⟩ = 2 + N a²(1−R²)/2, (9)

where R² is the part of the wave that the polynomial can imitate. Five sigma needs q = 30.1 at a fixed k and 37.1 if k is scanned from 2 to 20 (calibrated with 6000 simulated spectra and the Gross–Vitells extension). Hence N = 2(q−2)/a²(1−R²).

Equation (9) assumes that the true background belongs to the fitted family. If its shape is wrong by 1%, the same procedure reports a false five sigma in 71% of samples of a million events, and in all samples of three million. **More events do not help unless the background is known to better than the size of the wave.**
