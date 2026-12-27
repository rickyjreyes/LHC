# Finite-amplitude dynamics and the mass test

Conventions follow Richard J. Reyes, *Scale–Winding Geometry of Physical Spectra: Curvature–Torsion Confinement and Predictive Spectral Scaling*, equations 11, 18 and 26, and the dimensionless A6 convention in ../DYNAMICS.md. All integration by parts assumes sufficiently regular decay or periodic data. The stress identity uses localized whole-space states. The kinetic alternatives below test identifiability and carry no claim of physical selection.

## Source audit and scope

* Geometry of Resonance, Appendix Y.1, Eq. 504 and [the corrected lower-pole reduction](https://github.com/rickyjreyes/geometry_of_resonance/blob/main/docs/cross_paper/CORRECTED_ACTION_TO_EFT_KERNEL.md) fix a quadratic kernel around a specified background. [The full quotient action](https://github.com/rickyjreyes/geometry_of_resonance/blob/main/docs/cross_paper/QUADRATIC_ACTION_AND_DISPERSION.md) contains a fourth-time-derivative sector. For a nonzero background its two simple real quadratic poles have opposite residues. The regulated lower-pole expansion applies below the heavy pole and away from pole collision. Extrapolation through that pole has no stability justification. Adding epsilon times (rho-rho0)^3 to its potential preserves value, stationarity and quadratic data at rho0 and changes the nonlinear vertex. Even a stable vacuum dispersion leaves this freedom.
* [P09 and its projected gradient flow](https://github.com/rickyjreyes/geometry_of_resonance/blob/main/docs/cross_paper/LOCALIZATION_AND_DOMAIN_SELECTION.md) specify A6. Projection fixes norm and dissipates energy. The gradient flow is useful for shape selection. It does not predict real-time oscillations.
* [The independent first-order Hamiltonian](https://github.com/rickyjreyes/geometry_of_resonance/blob/main/docs/foundational_recovery/INDEPENDENT_HAMILTONIAN_STATUS.md) has H8=||(Delta+kstar²)u||²-beta int rho²/2+gamma int rho³/3. Its nonlinear vertices differ from A6. The shared symbol H in i u_t=H_bar does not identify the functionals.
* The [sector-energy calculation](https://github.com/rickyjreyes/geometry_of_resonance/blob/main/docs/cross_paper/SECTOR_ENERGY_AND_WINDING.md), [conditional geometric mass theorem](https://github.com/rickyjreyes/geometry_of_resonance/blob/main/docs/foundational/GEOMETRIC_MASS_CLOSURE.md), [mass 35daea6](https://github.com/rickyjreyes/mass/blob/35daea6fac2f800635f74935099c15afe7afd4ce/validation/scale_winding_mass/physical_closure/DERIVATION.md), [CMS 9ef338a](https://github.com/rickyjreyes/wct-cms/blob/9ef338a029b960aaf328519a107ae997d1536de7/docs/CMS_SPECTRUM_DERIVATION_2026-12-26.md) and LHC 73c87cf supply the other premises. The audit concerns these accessible formulations. Unavailable or unpublished alternatives are outside its scope.

## 1. Exact relationship and its limit

Write rho=|u|², M=int rho and
    H=int [a(rho)|Delta u|²-2|grad u|²+V(rho)],
    a=1+A/(1+rho), V=m2 rho+b rho²/2.
The variational derivative is
    G=Delta(a Delta u)+2 Delta u+(a' |Delta u|²+V')u.
Consider the conservative interpolation
    L=int [Z(rho)|u_t|²-eta Im(conj(u) u_t)]-H.
Varying conjugate u gives exactly, without a weak-wave approximation,
    Z u_tt+Z' conj(u) u_t²-i eta u_t+G=0.
The nonlinear term comes from Z_t u_t-Z' u |u_t|². The complex momentum conjugate to conj(u) is Z u_t-i eta u/2. For positive Z the Legendre map is invertible. The Hamiltonian is H plus the integral of the squared shifted momentum divided by Z. The exact energy, charge and momentum are
    E=H+int Z|u_t|²,
    Q=int [eta rho-2 Z Im(conj(u) u_t)],
    P_i=int [eta Im(conj(u) partial_i u)-2 Z Re(conj(u_t) partial_i u)].
They follow by time translation, global phase and spatial translation. Substitution of the equation into dE/dt cancels the Z' terms and the imaginary Berry contribution. For the phase equation u=f exp(i theta), charge density is rho(eta-2Z theta_t). Section 5 gives its local flux. At Z=0, eta nonzero, momentum is a constraint, M is conserved and there is only one complex initial field. At Z>0 independent velocity data are required. Consequently the initial-value problems cannot be related by an invertible point transformation of the same field alone.

For constant Z=chi substitute u=exp(-i w t) v. The transformed coefficients are exactly
    eta_eff=eta+2 chi w,
    H_eff=H-(chi w²+eta w) M.
Thus the linear time derivative can be removed at chi>0 by a rotating phase and a quadratic shift. The second derivative survives. On a prepared slow branch with ||chi v_tt|| much smaller than ||eta_eff v_t||, dropping it gives i eta_eff v_t=delta H_eff/delta v*. For a linear residual eigenvalue e the slow root is 2e/(eta_eff+sqrt(eta_eff²+4 chi e)) for eta_eff>0. The other root is separated by approximately eta_eff/chi. This also holds exactly for the frequency equation of a constant-density carrier with e evaluated on that carrier. The first-order error satisfies e-eta_eff x=chi x². A nonlinear solution needs slow data and control of fast-branch excitation. There is no general time-uniform reduction proved here. A6 retains its derivative nonlinearity under this transformation. The independent cubic-quintic Hamiltonian would require separate matching. A large amplitude alone selects neither limit.

## 2. A constructive nonuniqueness proof

Set eta=0 and Z=1+d rho, d>=0. Changing d costs no static energy or vacuum quadratic coefficient. The positive kinetic metric leaves the count of negative directions at a neutral resting field invariant. For u=sqrt(rho) exp(i(k.x-Omega t)), direct substitution gives
    (1+2d rho) Omega² = [1+A/(1+rho)²] |k|⁴ - 2 |k|² + m2 + b rho.
At fixed nonzero frequency and density, d=0 and d=1 cannot agree. Their ratios depend on density, precluding a common clock rescaling. A compact charged-sector measurement or an independent nonlinear kinetic vertex could separate them. For this one-parameter family a single independent carrier frequency at known nonzero density and known units suffices to recover d. In an arbitrary Z family measuring the whole carrier curve fixes (rho Z)' and regularity at zero removes the integration constant. Neither input follows from the static variational equation.

Vacuum dispersion is Omega²=(1+A)k⁴-2k²+m2. The frozen branch has gap squared .1625. Linear vacuum stability and positive energy do not enforce relativistic causality. At large k the positive frequency grows as k² and group speed grows without bound. The uncut linear propagator cos(t sqrt(P(k))) grows faster than exponential type along complex k rays with k² imaginary, excluding compact support at positive time by the Fourier growth bound for compactly supported distributions. The first-order quartic propagator has the analogous problem. A finite cutoff is an effective-model restriction and does not establish a relativistic ultraviolet completion.

For every angular block at a neutral ring the generalized eigenproblem is L_l y=omega² Z y, where L_l is the static half-Hessian. Congruence by Z^(-1/2) preserves its inertia on a grid, including the nullity. The same sign argument holds for quadratic forms when the multiplication map is bounded and invertible on the form domain. The high-l positive bound of the parent persists divided by sup Z. The minimum Rayleigh quotient on a strictly positive block falls strictly when the minimizing mode overlaps positive density. This proves the direction of the frozen ring prediction and explains why the earlier signs cannot select d. Turning solutions require a new gyroscopic analysis.

## 3. Inertia and stress

At rest and eta=0 define G_ij=Re int partial_i u* partial_j u. The profile translated by X(t) gives
    I_ij=2 Re int Z partial_i u* partial_j u.
On a stationary isolated branch shape relaxation starts at order velocity squared and does not change this coefficient. For a circle the plane value is int Z(U_r²+n²U²/r²) and the axis value 2 int Z U_z². For Z=1+d rho these are affine in d. The diagnostic uses int rho Re(u* partial_ii u)=-3 int rho (partial_i U)²-int rho² (partial_i theta)² by parts. Positive d cannot erase anisotropy when both the intercept and the slope of the plane-minus-axis difference are positive.

There is an additional exact constraint independent of kinetic choice. Try u((1+epsilon S)x) for any real symmetric matrix S at a free-norm static stationary point. The Jacobian contributes -tr(S)H, the Laplacian changes by 2 S_ij partial_ij u, and the gradient term contributes -4 S_ij G_ij. Consequently
    H delta_ij = 4 Re int a (Delta u)* partial_ij u - 4 G_ij.
This is the integrated spatial stress identity. Its trace is the free-norm virial. Spatial stress balance is compatible with unequal translational inertia. The exact condition for equivalence at low velocity, with velocity unit v_s, is
    2 Re int Z partial_i u* partial_j u = (v_s²/c²) H delta_ij.
An isolated rest solution of a boost-invariant parent with energy-momentum transforming as a four-vector would satisfy this by differentiating P=gamma E_rest v/c². The finite-wavelength vacuum dispersion here does not supply that boost symmetry.

For temporal charge with constant Z=1 and eta=0 the fixed-Q Routhian of mass PR 34 gives I_Q=2G+4 Omega² I_first on matched momentum sectors. Both anisotropies have the same sign for the two verified profiles. With variable Z the phase inertia is int Z rho and the momentum source uses Im int Z u* grad u. One cannot reuse the numerical constant-Z response for that case. In general minimizing a quadratic shape cost K with linear velocity source S adds S^T K^(-1) S on the constrained, nonsingular complement. A coupled vector or solenoidal sector would have to supply this Hessian, coupling and its own bare translation tensor. For an axial solution the missing correction must satisfy Delta I_axis-Delta I_plane=I_plane-I_axis and give the required trace. A purely internal rotation of a multiplet with kinetic metric proportional to the identity leaves the summed gradient tensor unchanged. Identical coaxial copies add the same anisotropy. A spherical profile or a single coherent configuration invariant under rotations permuting and reversing the axes enforces a scalar tensor. Three orthogonal uncoupled copies illustrate the tensor sum algebraically, but have independent position and orientation zero modes, so there is no derived bound triad. Global orientation is degenerate by rotational symmetry. The existing radial examples have zero phase current. No orientation average or change of spectral readout supplies the missing dynamics.

## 4. Bending term, normalization and dimensional ledger

Use the relaxed tube minimum K0 and stiffness B0 from mass PR 34. Under the smooth thin-ring expansion its stationary displacement is O(n^-2) and the first derivative of the leading energy vanishes. Thus
    H_n=n K0+2 pi² B0/(n ell0)+O(n^-3),
    H_n-n K0=pi B0 mu_n+O(n^-3), mu_n=<1/r>_rho.
This holds for both neutral kinetic choices because Z drops out of H. On a circle it is directly B/2 times the integral of curvature squared. On a general filament the energy involves int kappa² ds and any independently derived twist terms. The equality with pi B times a mean of sqrt(kappa²+tau²) does not extend by geometry alone. Subtracting n occupied turns is state dependent. A vacuum subtraction common to isolated states cannot remove that term. The previous positive excess and negative subtracted inertia exclude interpreting this particular difference as a free positive particle mass. At positive K0 the total energy and curvature have opposite asymptotic ordering.

Dimensional ledger in 3D, with field unit delta and dimensionless Z normalized at zero:
    k_s²=a2/(2a4), A=kr/(a4 delta²), b=4 beta_F delta² a4/a2²,
    E_s=a4 delta² k_s, B_phys=E_s B0/k_s,
    t_s²=chi_phys/(a4 k_s⁴) (wave), t_s=eta_phys/(a4 k_s⁴) (first order),
    v_s=1/(k_s t_s), S_s=E_s t_s, m2=m2_phys/(a4 k_s⁴).
The example parameters are dimensionless. P09 supplies their symbolic relations. Eq. 504 fixes the quadratic kernel conditional on a background. No independent SI coefficient for a2/a4, action scale or kinetic time unit emerged in the audited sources. Under x'=a x, delta'=a^(-3/2)delta, keep a4 fixed and scale (a2,kr,beta_F,m2_phys,chi_phys,eta_phys) by a to powers (-2,-3,-1,-4,-2,-3). Then k_s'=k_s/a, t_s'=a t_s, E_s'=a^-4 E_s. Multiplying all energy and kinetic coefficients by a further a³ leaves S_s and v_s invariant while changing k_s. Thus even fixing both a charge quantum and a speed cannot determine the absolute length. Multiplying the whole classical action by an arbitrary positive scalar changes B_phys while preserving the field equation.

A useful dimensionless condition is pi B_phys/(hbar c)=pi B0(S_s/hbar)(v_s/c). If a nonzero physical phase charge S_s Q=j hbar were independently established, the coefficient test becomes Q=pi B0 j v_s/c. On neutral rings Q=0 and J_z=n Q. Spatial winding supplies no such nonzero charge. Neither that charge relation nor pi B_phys=hbar c is forced. The full curvature-mass equation further requires E_s H=hbar c k_s mu and the inertia condition in section 3. These fail together on the tested branch regardless of a single global normalization.

## 5. Electromagnetic observable

For the stated action the local phase density above satisfies partial_t q+div j=0 with
    j = -2 Im[u* grad(a Delta u) - (grad u*) a Delta u + 2 u* grad u].
Take the divergence and use the real a and V' to obtain -2 Im(u* G). The equation supplies the cancelling time derivative. This global symmetry admits a conditional minimal gauging D_mu=partial_mu+i e A_mu, replacing Delta by D_i D_i. At zero potential variation of the matter action gives -e(q,j) with this convention, up to boundary terms. The global theory also admits e=0. Gauge-invariant interactions such as rho F_mu_nu F^mu_nu change photon response without changing zero-field scalar dynamics. Specifying the physical gauge sector, electric charge and matrix elements is independent input.

A nonzero one-photon amplitude requires a nonvanishing transverse current matrix element with the appropriate angular momentum, parity and charge conjugation. A neutral spin-one vector channel can create a pair via a single virtual photon. The archived l=2,3 modes cannot each be directly annihilated from the vacuum by that vector current under the earlier spin assignment. Multipole transitions to a remaining ring can produce endpoints set by energy differences, contingent on allowed matrix elements and population. For the resting thin out-of-plane branch lambda_l proportional to l²(l²-1), positive modes start at 2,3, giving a squared-frequency ratio 6. A gap-energy observable has beta=1/2 and a squared-gap observable beta=1. For one phase turn the former gives 4 pi/ln 6. The first two allowed mathematical modes need not be the first two detected transitions. For a collective density there is no selection of one logarithmic winding or unique pair without strengths and populations. The manuscript phase relation
    k=2 pi n_log / |beta ln(lambda_2/lambda_1)|
is conditional on those choices. LHCb's sideband slope requires two independently modeled populations. The earlier CMS background controls, failed transfer rules and LHCb instability are unchanged. No new detector fit or particle assignment follows.
