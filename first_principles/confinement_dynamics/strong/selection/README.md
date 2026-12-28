# Does A6 select its own clock?

Richard J. Reyes, WCT research series. Additive audit of LHC #14 at 3065605f961775ef4a795104b32563924c90a9a9. The fixed-coefficient exclusion below is a retrospective calculation. No empirical data, fitted clocks or new freeze.

| Gate | Verdict | Scope |
|---|---|---|
| L1 exact dynamics | PROVED | Smooth solutions of the two specified actions, including the real pencils. No assertion of existence for arbitrary data. |
| L2 matched profiles | OPEN | NUMERICALLY VERIFIED multiplier comparison on archived grids. Missing fields prevent independent ring evolution and convergence. |
| L3 continuum correspondence | CONDITIONAL | Energy implications require domain, coercivity and flow hypotheses. Mass-to-continuum transfer remains open. |
| L4 physical selection | NOT IDENTIFIABLE | Uniqueness from the common inputs is REFUTED below. |
| L5 physical coefficients | NOT IDENTIFIABLE | Dimensionless combinations and conditional tensors only. |
| L6 observable | CONDITIONAL | Discriminates restricted kinetic and constitutive classes. Specificity against arbitrary conventional density-dependent theories is REFUTED. |
| L7 experiment | NOT IDENTIFIABLE | No independent realization or readout. No experimental protocol activated. |
| L8 physical closure | OPEN | Requires L2–L7. |

## Source and convention ledger

* [Geometry #63](https://github.com/rickyjreyes/geometry_of_resonance/tree/335458a284c237eb99e7706cd106018a963001b6/docs/a6_foundation) and its [22-paper, 48-source ledger](https://github.com/rickyjreyes/geometry_of_resonance/blob/335458a284c237eb99e7706cd106018a963001b6/audit/cross_paper/SOURCE_LEDGER.json) supply the chronology. Scope is the indexed corpus and linked derivations, without independent reauthentication of each historical paper. Reyes P02 (10.5281/zenodo.17578766) supplies dissipative phase–flux selection, P04 (10.5281/zenodo.22706338) a filament frame, P08 (10.5281/zenodo.20533537) weighted loop locking, P09 (8) the exact static energy and projected descent. None provides a unique real-time kinetic term for that energy. P01 (10.5281/zenodo.15644222) Y.1 (504) supplies a **quadratic** wave model. The independent Hamiltonian construction has different nonlinear terms. Keep the scoped S004 obstruction, its 136 audited roots and arbitrary-background Sobolev ill-posedness result separate. No transformation or proof changes.
* Reyes, *Scale–Winding Geometry of Physical Spectra: Curvature–Torsion Confinement and Predictive Spectral Scaling*, (11), Theorem 2 and (18) concern a specified parent, dilation and conditional readout. The revised *WCT Spectral Scale Invariance* §8 (58) explicitly assumes finite-amplitude wave kinetics. Preserve [tube and ring equations](../../DYNAMICS.md), [strong-wave corrections](../../strong_wave/DERIVATION.md), collective families, polarization, bending, finite winding and frozen endpoints. The tension-free transverse ratio $\sqrt6$ is generic.
* [Mass #34](https://github.com/rickyjreyes/mass/tree/f967cbef78cf7de60ec007281905148f828e387c/validation/scale_winding_mass) supplies the frozen geometry, inertia and grid receipts. Keep 36/36 geometric and 12/12 action endpoints within their original gates, including all misses elsewhere. [CMS #20](https://github.com/rickyjreyes/wct-cms/pull/20) at 5853cfc778185368e87414f2a682af89ee0d9fda retains threshold and kinematic explanations and failed assignments. All prior LHCb failures stand.
* [wct-sympy](https://github.com/rickyjreyes/wct-sympy) distinguishes symbolic certificates from physical conclusions. [check.py](check.py) is standalone. For [wct-lean](https://github.com/rickyjreyes/wct-lean) the separate obligations are real square-root existence iff $\lambda\ge0$ for $\tau>0$, the polynomial two-by-two determinants below, the rational curvature identity after clearing positive denominators and the Schur inertia decomposition for an invertible shifted symmetric matrix. Registry coverage implies no proof of these PDEs. No Lean build or external repository edits claimed.

### Units

Use $\psi=\delta u$, $x=k_s x_{\rm phys}$, $t=t_{\rm phys}/T$, $k_s^2=a_2/(2a_4)$, $L=1/k_s$, $D_*=a_4 k_s^4$, $\delta>0$. In three dimensions $E_*=\delta^2D_*L^3$, $S_*=E_*T$. Physical energy density has coefficients $a_4+k_r/(\delta^2+|\psi|^2)$ on $|\Delta\psi|^2$, $-a_2$ on $|\nabla\psi|^2$, $\beta_F/2$ on $|\psi|^4$ and $h_{\rm phys}$ on $|\psi|^2$.

| Quantity | Convention |
|---|---|
| $A,b,h$ | $k_r/(a_4\delta^2),\ \beta_F\delta^2/D_*,\ h_{\rm phys}/D_*$. Here $h=m_2$ or $m_0^2$. Mass JSON h is **mesh spacing**. |
| $\sigma,\tau$ | $\eta/(D_*T),\ \chi/(D_*T^2)$ for the physical kinetic densities below, with no extra half. A common half on an entire action leaves equations unchanged but halves generators. |
| $q,\nu,\lambda$ | $q=|k|^2$ here, unlike tube axial wavenumber. $G_F(U)=\nu U$, $\lambda=\nu+h$. |
| $M,E,\omega,P,Q,J_{\rm ang}$ | Multipliers $\delta^2L^3,E_*,1/T,S_*/L,S_*,S_*$ respectively. |
| translation, mixed, rotation inertia | Multiply by $E_*T^2/L^2,E_*T^2/L,E_*T^2$ respectively. Bending rigidity has unit $E_*L$. |

The scales are conditional. In particular $\pi B_{\rm phys}=\hbar c_{\rm light}$ is an additional relation. Neither topological winding nor the bending subtraction fixes it.

## Actions and local conservation

Assume smooth periodic fields or decay through the necessary derivatives and finite moments for rotations. Use Euclidean rotations only where the domain allows them. On finite walls fix both field and normal derivative or impose Navier data $u=\Delta u=0$ with variations respecting the boundary. Account for wall forces. A projected Fourier flow need not have these local currents.

With $A,b>0$, $\rho=|u|^2$, $c=1+A/(1+\rho)$, write
$$
H=F+hM=\int[c|\Delta u|^2-2|\nabla u|^2+b\rho^2/2+h\rho],\quad M=\int\rho .
$$
Twice integrating the Laplacian term gives $\delta H=2\langle G,v\rangle$ with real pairing $\langle a,b\rangle=\Re\int\bar a b$ and
$$
G=\Delta(c\Delta u)+2\Delta u+(c'|\Delta u|^2+b\rho+h)u .
$$
The shell $q_0=1/(1+A)$ and strict criterion $b<2A/(1+A)^2$ for beating dilution at some norm are unchanged by a constant energy shift per norm. Neither selects time.

Take $u=x+iy$, $Jv=iv$, positive kinetic constants. Subtract H from the integral of either kinetic density.

1. $\sigma(y\dot x-x\dot y)$ gives momenta $(\sigma y,-\sigma x)$, constraint bracket $-2\sigma$, reduced symplectic form $2\sigma\,dx\wedge dy$ per point. Canonical pair $(x,2\sigma y)$ up to a boundary term. Legendre energy H and $\sigma Ju_t=G$.
2. $\tau|u_t|^2$ gives two pairs $(x,2\tau\dot x),(y,2\tau\dot y)$, energy $H+\int |p|^2/(4\tau)$ and $\tau u_{tt}=-G$. Formal energy data are $H^2$ and $H^2\times L^2$ respectively, with weak symplectic structures where needed.

For a real two-vector field X write $\mathcal L$ for the full density, $p=\partial_{\dot X}\mathcal L$, $B=-2c\Delta X$, $C_i=4\partial_iX-\partial_iB$. Integrating the spatial variation twice gives the on-shell identity $\delta\mathcal L=\partial_t(p\cdot v)+\partial_i(C_i\cdot v+B\cdot\partial_i v)$. If $\delta\mathcal L=\partial_\mu f^\mu$, the local density and flux are
$$
j^0=p\cdot v-f^0,\qquad j^i=C_i\cdot v+B\cdot\partial_i v-f^i.
$$
Energy uses $v=\dot X,f^0=\mathcal L$. Phase uses $v=-JX,f=0$. Active translations and rotations use $v=-\xi\cdot\nabla X,f^i=-\xi_i\mathcal L$ for constant or infinitesimal rotation fields $\xi$. Other components vanish. Thus $Q=\sigma M$ or $-2\tau\Im\int\bar u u_t$, and $P_i=\sigma\Im\int\bar u\partial_i u$ or $-2\tau\langle u_t,\partial_i u\rangle$. Replace $\partial_i$ by $(x\times\nabla)_i$ for angular momentum. $J_z=nQ$ on pure winding. Wave $M'=2\langle u,u_t\rangle$ is freely variable.

## Linearization and charge

For $e^{-i\Omega t}U$, $\lambda=\sigma\Omega$ or $\tau\Omega^2$. Thus every wave relative equilibrium gives a phase relative equilibrium, with the same spatial profile. The converse at fixed h requires $\lambda\ge0$. At zero both are stationary. The frequency magnitude need not agree. With $P=\Delta U$, $a=2\Re(\bar Uv)$ the real Hessian of $H-\lambda M$ is $2K$ where
$$
Kv=\Delta(c\Delta v+c'aP)+2\Delta v+(c'|P|^2+b\rho+h-\lambda)v+
 [(c''|P|^2+b)a+2c'\Re(\bar P\Delta v)]U .
$$
Differentiating equivariance gives kernel vectors $iU,\partial_iU,(x\times\nabla)_iU$ when admissible. Remove dependencies (axial rotation equals $niU$) and distinguish generalized drift from exponential growth. A time derivative of a turning profile repeats phase. For growth s, substituting $\partial_t-\Omega J$ gives
$$
K-\sigma Js,\qquad K+\tau s^2 I-2\tau\Omega Js .
$$
In a frame also rotating at velocity $\omega$ about a fixed axis, replace $\partial_t$ in the original equations by $\partial_t-D$, $D=\Omega J+\omega\partial_\phi$. Wave terms become $\tau(s^2-2Ds+D^2)$ added to DG, phase terms $-\sigma J(s-D)$ added to DG. Recompute the background equation. This corrects the earlier plus sign on the phase pencil in TEMPORAL_LAW_COMPARISON. The phase RHS in probe.py already uses $-iG$ in unit time. These signs correspond to active rotation.

For phase, test K on $\langle U,v\rangle=0$ modulo symmetries. For waves minimize velocity energy at fixed Q by projecting onto $-iU$. The reduced potential $H+Q^2/(4\tau M)$ has half-Hessian
$$
K_Q=K+(4\tau\Omega^2/M)U\otimes_{\mathbb R} U .
$$
This follows from $\delta M=2\langle U,v\rangle$. The remaining velocity square is positive. At neutrality the amplitude direction remains, giving the necessary energetic test $b\int\rho^2-2A\int\rho|\Delta U|^2/(1+\rho)^3\ge0$ along $\sqrt t U$ at $t=1$. A negative neutral eigenvalue $\kappa$ gives growth $\sqrt{-\kappa/\tau}$. Indefiniteness alone does not settle either gyroscopic problem. Coercivity modulo symmetries on the invariant level plus a conserving well-posed flow and local modulation yields orbital control by Taylor expansion. A cutoff Galerkin minimum with an energy gap has the corresponding finite-dimensional result. No uncut well-posedness, spectral convergence, or transfer from Geometry's first-crossing minimizing sets to arbitrary rings follows.

### Inertia

Index $D_a$ over translations and rotations above. Set $T_a=D_aU$, $p_a=\langle JU,T_a\rangle$, $C_{ab}=\langle T_a,T_b\rangle$. For rigid velocity v, wave kinetic energy is $\tau(M\Omega^2+2\Omega v^Tp+v^TCv)$. Eliminate $\Omega$ at fixed $Q=2\tau(M\Omega+v^Tp)$ by subtracting $Q\Omega$. The result is
$$
-H-Q^2/(4\tau M)+(Q/M)v^Tp+\tau v^T(C-pp^T/M)v .
$$
Thus rigid fixed-charge inertia is twice the last matrix coefficient. Axial rotation has zero independent inertia at fixed charge for pure winding. Phase gives only a linear term $\sigma v^Tp$. For relaxed response differentiate the stationary functional in v. With projected gradient $g_a$ of $\sigma p_a$ at fixed M or $Qp_a/M$ at fixed Q, add $\langle g_a,(2K_{\rm level})^{-1}g_b\rangle$ to the bare tensor on an invertible symmetry slice. This assumes a differentiable moving family, compatible constraints and no residual zero modes. Use the corresponding constrained K or $K_Q$. For zero momentum and common response sector this reproduces Mass's $2\tau C+(2\tau\Omega/\sigma)^2 I_{\rm phase}$ when the inverse agrees there. The archived anisotropy and opposite 23/17 geometric (0.74875) and total-energy (1.32919) ordering survive. No scalar rest mass follows.

## Matched rings and missing dependencies

[Inventory](inventory.csv) is computed by [inventory.py](inventory.py) from 32 original JSON files. Run python inventory.py /path/to/mass at the pinned commit and compare stdout to inventory.csv. The calculation uses $A=4$ (separate $A=1$ control), $b=.1$, the **same** $h=.3627705683884937$ from the free-norm extension for both laws and all rows. This is a retrospective comparison, not a measured coefficient. Unit $\sigma=\tau=1$ is optional for the signs. The neutral rows solve the free-norm target, so their tiny residual offsets are not turning frequencies. Other rows use both multiplier signs subject to the original stationarity gates. Grid differences and residuals are diagnostics, not rigorous error bounds.

* Free norm 17 and 23 pass Mass's full static discrete gate. For 13 the coarse even translation level $-3.218\,10^{-7}$ misses the $2\,10^{-7}$ band, while the fine grid passes. Preserve unresolved.
* All three m1100 states and M18000 at 12,15,16,17 allow both rotations. M18000 at 12 has a negative sector 2. The window 17 has small positive offsets .000810 and .000558 and is particularly sensitive to grid and h. It differs from the free-norm 17.
* M18000 at 19 and 20, m925 at 16 and 20, and the A1 control exclude wave rotation at this h. The m925 12 stationarity miss is unresolved. Negative-sector columns list angular offsets, with plus signs separating indices. A dash means no reported negative outside tolerance.
* **19 is the informative split.** M18000 at 19 passes both constrained static grids, yet $\nu+h=-.00753103301,-.00770982266$. A phase relative equilibrium has a negative signed frequency. A real wave frequency would require $h\ge.3704803911$ on the fine grid (rounded). Increasing the common intercept can remove this exclusion, but changes the original neutral branch. No phase orbital stability or universal winding cutoff is inferred.
* Checks include angular coverage, archived tail positivity and both parities on free-norm rows. For fixed norm the reported real zero-sector Schur scalar $a^T(K+\epsilon I)^{-1}a$ for normalized U is positive at $\epsilon=.0002$ on every grid. Splitting into the tangent and its shifted-form orthogonal complement spanned by $(K+\epsilon I)^{-1}a$ restores the omitted direction with no extra negative count at **that shift**. This does not resolve the band around zero.

For $U=f(r,z)e^{in\phi}$ real f, use modes $e^{in\phi}(x e^{il\phi}+\bar y e^{-il\phi})$, treating $l=0$ as real and imaginary parts once. The two Laplacians are $L_{n\pm l}=\partial_r^2+r^{-1}\partial_r+\partial_z^2-(n\pm l)^2/r^2$ with regularity $O(r^{|n\pm l|})$ at the axis, weight r and both axial parities for a reflection-symmetric state. Insert these in K above, with J represented by diag$(i,-i)$ on the paired coefficients. Radial and axial dependence remain coupled. Longitudinal ring modulation has offset l and both normal displacements are included in x,y. Retain the full real amplitude block, phase and shifts, and the translation and tilt sectors at 1. Do not infer a dynamical eigenvalue directly from a constrained negative count.

For $V=L_nf$, $C=c'fV$, $e=c''f^2 V^2+bf^2$, $a_*=c-2C^2/e\ge1$ (zero quotient at $e=0$), $v_0=h-\lambda+c'V^2+bf^2$, the Mass square completion bounds K for $l\ge |n|$, $t>1$ by
$$
\inf_{r,z}\{(2t-2)(l-|n|)^2/r^2+v_0-t^2/a_*\}.
$$
Indeed minimizing $e(x+y)^2+2C(x+y)(L_+x+L_-y)$ loses at most $2C^2/e$ of each squared Laplacian. Complete the remaining square with $t/\sqrt{a_*}$ and use the centrifugal form. A positive bound controls both pencils by quadratic energy on that block. The CSV checks receipt consistency, without recomputing the infimum. The bound deteriorates as the box grows.

The pinned change list supplies summary arrays of sectors, no sampled f and quadrature bundle for these states. No corrected narrow-band or disconnected-island receipts for 943 per turn, including 25–30 or 32–34, are attached. Require the exact fields, mesh and wall stencil, normalization, coefficient and multiplier, residuals, parity and source hashes at each grid and enlarged domain. On receipt track all low eigenbranches by overlap including crossings, refine continuous tube sideband intervals jointly with the coefficient near shallow minima, and certify exclusions only with variation bounds or interval enclosures. Compare each discrete ring pencil separately. Require mesh, domain, angular and eigensolver refinement with symmetry residuals and perturbed full-field time histories at decreasing kick and step. No interpolation across islands, survey rerun or substitute profile.

## What selects the time derivative?

**Underdetermination theorem.** Static A6, Euclidean and phase symmetries, conserved energy and momentum, reversible dynamics and common spatial dilation data do not imply a unique real-time law. The two actions above witness existence as formal laws (or finite-mode ODEs). They have different free Cauchy data per complex mode, so an invertible regular equivalence preserving arbitrary initial data is impossible. Conjugation with time reversal works for both, ordinary velocity reversal also works for the wave. Conservation of a phase current alone does not prescribe its density. An independent requirement of conserved M for all data excludes unrestricted waves. Independently preparable velocities exclude phase dynamics. Neither follows from a constrained variational problem.

For $D=(1+A)q^2-2q+h$ vacuum dispersion is $D/\sigma$ for the complex phase field and $\pm\sqrt{D/\tau}$ for waves, imaginary for negative D. Group speeds along k are $4|k|[(1+A)q-1]/\sigma$ and $\pm2|k|[(1+A)q-1]/\sqrt{\tau D}$ for positive D. Both are unbounded without cutoff. A band restriction gives no strict signal cone. Neither polynomial is an exact Lorentz-invariant vacuum mass shell. A low-energy preferred frame or a causal completion would need independent specification.

If Y.1's full two-pole weak kernel is imposed on the **same physical field**, it selects wave kinetics over a pure phase equation at quadratic order. Dropping envelope acceleration near positive $\Omega$ recovers $\sigma=2\tau\Omega$ with the intercept shifted by $-\tau\Omega^2$, only for slow prepared data. Even exact weak matching leaves $\tau Z(\rho)|u_t|^2$ with $Z=1+\alpha\rho$, $\alpha\ge0$, indistinguishable statically and in vacuum. On a carrier $\tau\Omega^2(Z+\rho Z')=d$. This family changes the finite-density clock without changing the weak one. The manuscript's common $\lambda_\gamma\mapsto a^{-2}\lambda_\gamma$ cancels in eigenvalue ratios for either readout exponent. It cannot fix a kinetic vertex. Neither a measured inertia nor an independently normalized external source is supplied.

A minimal ideal probe **between the two constant laws** is a calibrated additive force F from $-2\langle F,u\rangle$ in H. At vacuum the transfer denominators are $D-\sigma\omega$ and $D-\tau\omega^2$ for the same complex quadrature convention. A short impulse integrates to $\Delta u=-i\int Fdt/\sigma$ or $\Delta u=0,\ \Delta u_t=\int Fdt/\tau$. The source bandwidth, actual conjugate variable and readout must be known. A derivative coupling or unresolved second pole invalidates the comparison. To identify a general Z requires the density dependence, since integrating $(\rho Z)'$ then fixes regular Z. A single vacuum measurement cannot do so.

## Joint carrier and polarization test

For $u=\sqrt r\,e^{i(k\cdot x-\Omega t)}$ the energy per volume is $V=r[c(r)q^2-2q+h]+br^2/2$. Thus
$$
d=V'=(1+A/(1+r)^2)q^2-2q+h+br,\quad d''=6Aq^2/(1+r)^4 .
$$
Set $Q_\pm=|k\pm p|^2$ for an arbitrary perturbation direction. In the conjugate pair basis, define
$$
B(z)=cz^2-2z+h+br+c'rq^2-d,\quad
R(z,w)=r[b+c''rq^2+c'q(z+w)] .
$$
The K matrix has diagonal $B(Q_\pm)+R(Q_\pm,Q_\pm)$ and symmetric off-diagonal $R(Q_+,Q_-)$. These follow by inserting $\Delta U=-qU$ into the real derivative. Add the corresponding time diagonal from each pencil. All frequencies are roots of the resulting two-by-two determinant at $s=-i\omega$. The polarization ratio $y/x=-P_{11}/P_{12}$ for pencil P fixes density and phase through $x+y,(x-y)/i$ up to common scale. At decoupling use the nullspace directly. This includes current asymmetry and transverse p.

At zero offset the real block is diag$(2rd',0)$. The phase determinant is $\sigma^2s^2$ (a density change shifts the phase rate). The wave determinant is $\tau s^2(\tau s^2+2rd'+4\tau\Omega^2)$. A fixed-charge kick gives a radial pole with tangential perturbation $\dot y=2\Omega x$ in real coordinates. Therefore for intensity $I=\gamma r$, $\gamma>0$, and positive turning frequency,
$$
\boxed{\omega_{\rm rad}^2/\Omega^2=4+4\,d\log\Omega/d\log I}.
$$
Negative right side means growth. At $A=4,b=.1,h=1,q=r=1$, $\Omega^2=1.1/\tau$, $\omega_{\rm rad}^2=2.6/\tau$, ratio $26/11$. The pure phase law has no such uniform radial pole. This relation tests kinetic structure even for other V.

To constrain stiffness too, use signed carrier frequency $Y=\Omega$ for phase or $Y=\Omega^2$ for waves. For either correct assignment Y is quadratic in q at fixed I. On a nondegenerate interval squaring a phase quadratic produces a quartic, and the square root of the wave quadratic cannot itself be quadratic with nonzero curvature. Test at five distinct squared wavenumbers with a common clock. Two nonconstant quadratics with nonzero leading terms cannot satisfy that squaring relation at all five points by the degree-four root bound. At fixed nonzero q additionally require
$$
Y_{II}/q^2>0,\qquad \partial_q(Y_{II}/q^2)=0,\qquad
4Y_{II}Y_{IIII}=5Y_{III}^2 .
$$
Equivalently $(Y_{II}/q^2)^{-1/4}$ is affine increasing in I. These eliminate multiplicative clock, field and energy units. The derivative tests require a common linear intensity calibration, known zero for q and no unmodeled offsets in the frequency used for squaring. Constant stiffness with arbitrary local potential gives q-independent density curvature and fails the multi-q condition. A conventional saturating dispersive medium with the same c, potential, kinetics and coupling gives **exactly the same response**, including polarization and nonlinear harmonics. Equality of actions implies equality of every deterministic input-output trajectory wherever unique. No such experiment alone identifies WCT against that class.

**Validity and stop rule.** The exact controlled model is a uniform periodic complex field, with calibrated k, intensity proportional to norm density, coherent two-quadrature readout and independent small charge-preserving kicks for waves. Current is included exactly. For curved tubes, changing intensity changes the transverse solution. For example even a reduced energy $V(r,a)$ minimized over shape a has relaxed curvature $V_{rr}-V_{ra}V_{aa}^{-1}V_{ar}$ when the shape block is positive. Finite bending and deformation need not preserve either identity. Damping, nonlinear detection, parasitic branches and finite-band kicks have no independent error budget here. A measured mismatch outside independently propagated calibration, truncation and statistical bounds would reject the corresponding ideal model. An absent pole counts only with verified excitation and detection sensitivity. No error tolerance is inferable from the synthetic spread.

A resonator would require known mechanical or electromagnetic mode coordinates, kinetic metric, nonlinear gradient energy and source overlaps. Optical envelope propagation in distance does not establish physical time dynamics, and a programmed emulator supplies its own law. No such independent coefficient and coupling map was established. No collider vertex, transition rates or detector distribution follow. **NOT IDENTIFIABLE.** No unseen data accessed, no experimental freeze and no search for matches.

## Independent controls

Run python check.py with NumPy, SciPy and SymPy. [Output](check.txt) includes nine algebraic checks, projected differences of the full nonlinear gradient on six periodic grids and a directed sign control. At fixed period the Fourier harmonics are already resolved, so the small residuals test implementation, not an asymptotic convergence order. Enlarging the domain includes fractional offsets. The nonlinear tests evolve the exact invariant carrier, not any missing ring. Halving maximum step and reducing the kick from .001 to .00001 recover $\sqrt{2.6}$ and, for $h=.45,r=3,q=1$, $\sqrt{.15}$ in unit time. The latter has $d=0,2rd'=-.15$, a negative neutral wave direction with constant phase-law amplitude. These tests give neither a full stable spectrum for the example nor independent human review.
