# Nonlinear test on the same current-carrying field

For u=z(t) exp(ikx), q=k², the exact full equation preserves the single carrier. Put r=|z|². The potential per volume is V=r[c(r)q²−2q+h]+br²/2. Its derivative d=(1+A/(1+r)²)q²−2q+h+br gives iσz′=dz or τz″=−dz. The phase branch preserves r exactly at every amplitude with frequency d/σ. The wave branch admits uniform rotation for d≥0 with Ω²=d/τ. At fixed charge density j the radial potential is V+j²/(4τr). A positive minimum gives nonlinear radial stability by energy trapping. For zero charge and real z, a nonzero stationary amplitude a has d(a²)=0 and stiffness 2a²d′(a²). If negative it is a saddle. At A=4,b=.1,h=.45,q=1,a=√3 the stiffness is −3/20 despite positive global energy margin. With τ=1 the growing rate is √.15. This is exact on a torus and does not imply that a localized ring is unstable.

At a stable real equilibrium let f(z)=zd(z²)/τ, w²=f′(a)>0. Taylor expansion in displacement ε cos(wt) gives second-order mean −f″ε²/(4w²) and second harmonic f″ε²/(12w²). Removing the resonant cosine at third order gives frequency
w+[f‴/(16w)−5f″²/(48w³)]ε²+O(ε³).
This expansion fails near zero stiffness. For large oscillations between simple turning points use the exact period 2√τ∫dz/√(E−V(z²)) between the roots. Crossing z=0 requires at least V(0) and access through all intervening barriers. A spatial winding on a fixed loop cannot change continuously without a node. This carrier truncation cannot describe reconnection.

## New numerical question

Can a finite longitudinal modulation distinguish the two clocks when both have zero carrier frequency? Run python probe.py with Python 3, NumPy and SymPy. See receipt.txt. The code checks four exact radial identities and uses Fourier collocation with a projected force and RK4 to t=1, σ=τ=1. Initial data exp(ix)(√3+ε cos x) with zero wave velocity have no k=3 component. The solver retains the nonlinear reciprocal term. Spatial quadrature aliases its infinite Fourier tail. The finite system conserves the sampled Hamiltonian and phase generator in continuous time by discrete variation.

At ε=.3, K=4, dt=.0005 mean density moves from 3.045 to 3.0658543 for waves and stays within 4e−10 for phase. Peak absolute energy errors fall from 1.52e−13 to 8.88e−15 and 4.05e−6 to 1.37e−7 respectively on halving dt. Second sideband magnitudes .004075 and .002194 drop to .001029 and .000566 at half kick, consistent with quadratic coupling. K=5 with finer step gives .004075 and .002203. Avoid precision beyond this spread. Doubling the period and nodes repeats the same initial pattern, checking embedding but leaving new subharmonics unseeded. This short longitudinal test gives no long-time or 3D ring guarantee.

## Existence boundary

For fixed Fourier cutoff on a torus, the vector fields are smooth finite-dimensional maps. Phase mass or wave energy with positive margin bounds the state globally, giving global uniqueness by continuation. On a conserved constraint surface a strict minimum modulo compact symmetries is orbitally stable by the energy gap on a small surrounding compact shell. In free space see the first-crossing compactness argument in Geometry PR 63 for selected norms. No general uncut quasilinear strong-solution theorem or nonlinear orbital stability of the Mass rings follows here.

Mass #34 at f967cbef78cf7de60ec007281905148f828e387c retains the discrete criteria and the unresolved n=13 case. Treat later reported n=25–30 and 33 windows at norm per turn 943 as provisional. Sampling p=Lq_parallel/n can skip narrow unstable bands. Curvature shifts the eigenvalues as well. A continuous p minimum, finite-ring pencil, domain and mesh refinement are separate checks. Reported missed dips near β=1 preclude extrapolating a global floor from that map.
