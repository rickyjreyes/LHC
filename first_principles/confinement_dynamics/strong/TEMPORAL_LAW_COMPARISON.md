# Two Hamiltonian completions

See the [selection audit](selection/README.md) for the directed test correcting the phase pencil sign below, the common-coefficient Mass comparison and the limits of the carrier test.

Use periodic smooth fields or sufficient decay for integration by parts. Follow [DYNAMICS §1](../DYNAMICS.md) and [the action audit](https://github.com/rickyjreyes/geometry_of_resonance/tree/335458a284c237eb99e7706cd106018a963001b6/docs/a6_foundation). P09 Eq. 8 supplies the static energy. The independent Hamiltonian model supplies a symplectic convention and Geometry of Resonance Y.1 Eq. 504 supplies a quadratic wave kernel. Extending either kinetic term unchanged to large fields is an assumption. For example a positive factor 1+αρ multiplying wave kinetic energy (α positive) preserves static equilibria, phase symmetry and linear vacuum dispersion but changes finite-density inertia.

Write ρ=|u|², c=1+A/(1+ρ), M=∫ρ,
H=∫[c|Δu|²−2|∇u|²+bρ²/2+hρ].
Varying the conjugate field and integrating twice gives
G=Δ(cΔu)+2Δu+(c′|Δu|²+bρ+h)u.
Writing u=x+iy gives real gradient 2G in complex notation.

* Phase law L=∫σ(y x_t−x y_t)−H. Momenta (σy,−σx) impose two second-class constraints with bracket −2σ. EL gives iσu_t=G, one canonical pair, Hamiltonian H. For phase rotation by negative angle and active translation the generators are σM and σ Im∫ū∇u. A constant h adds only a global phase.
* Wave law L=∫τ|u_t|²−H. Momenta 2τ(x_t,y_t) are independent, two canonical pairs. EL gives τu_tt=−G. Legendre transform gives H+τ∫|u_t|². The generators are −2τ Im∫ūu_t and −2τ Re∫ū_t∇u. These follow by contracting momenta with −iu and −∇u. Conservation follows by invariance. Energy follows by pairing G with u_t. There is no acceleration momentum on either branch.

Assume σ,τ>0. For q=|k|² and D=(1+A)q²−2q+h, vacuum frequencies are D/σ (conjugate opposite) and ±√(D/τ). Differentiate to obtain signed radial group velocities 4|k|[(1+A)q−1]/σ and ±2|k|[(1+A)q−1]/√(τD) for D positive. Both are unbounded without cutoff. A strict finite signal cone would require another theory.

For u=exp(−iΩt)(U+v), require G(U)=λU with λ=σΩ or τΩ² respectively. Write K=DG(U)−λ. Explicitly, s=2Re(Ūv), P=ΔU,
Kv=Δ(cΔv+c′sP)+2Δv+(c′|P|²+bρ+h−λ)v+
[(c″|P|²+b)s+2c′Re(P̄Δv)]U.
For real two-component modes exp(st) (reuse s as growth rate) the pencils are K−σJs and K+τs²−2τΩJs with J multiplication by i. Leading spatial symbol c|k|⁴ is positive. Positive K modulo removed symmetries yields a conserved positive quadratic form by skewness of J. Indefinite K needs the full pencil. A neutral wave negative eigenvalue gives exponential growth.

No nonsingular local change preserving Cauchy data can halve phase-space dimension. At a fast positive carrier Ω the wave envelope formally reduces to first order with σ=2τΩ and H shifted by −τΩ²M if envelope acceleration is negligible compared with 2Ω times envelope velocity. This discards a branch and needs prepared data and time-scale separation. It fails at neutrality. An independently imposed conserved M for arbitrary initial data excludes unrestricted waves since M′=2Re∫ūu_t can be arbitrary. Independently specified initial velocities instead exclude the phase law. Neither physical premise follows from static minimization.
