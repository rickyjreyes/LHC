# Strong-wave closure decision

**The available equations permit inequivalent strong-wave dynamics.** A rotating-frame expansion connects the orders of the time derivatives. The specific Hamiltonians in the corpus still need nonlinear matching. This study proves underdetermination for the static A6 and Eq. 504 data, and derives a conditional effective action. It leaves the physical mass and detector gates open.

[Derivation and source ledger](DERIVATION.md) | [Frozen protocol](FREEZE.md) | [Manuscript](SECTION.tex)

The freeze at 1a4c04b77cde8020d5513ae24aa151c90f2829c8 preceded evaluation. The baseline is LHC 73c87cf, mass 35daea6 and wct-cms 9ef338a. Earlier protocols, auxiliary failures, the 36/36 geometric ratio and 12/12 full-action endpoints remain unchanged. The test varies Z=1+d rho, d=0 or 1. Both examples are mathematical witnesses. No physical target was evaluated.

## Frozen outcomes

* Three periodic resolutions, two densities and two kinetic choices give 12 plane carriers and 12 perturbed nonlinear field runs. Maximum plane relative error 1.57e-11, perturbed energy/charge relative drift below 1.7e-13, carrier differences below 5e-16 and alternate integration differences below 3.1e-11. At rho=4, squared frequencies are .335 and .0372222. The predicted frequencies differ by a factor of three. The larger periodic cube repeats an identical pattern, a consistency check with no independent isolated-boundary information. Time interval 0 through 1 is a short evolution. These runs do not establish long-time nonlinear stability.
* An additional post-evaluation implementation in canonical variables with dense trigonometric differentiation and adaptive integration reproduced the four coarse-grid perturbed carrier coefficients within 5.7e-11. Both implementations solve the same physical equations.
* The first-order residual-frequency approximation errs by 0.2494% and 0.9902% against the exact uniform solutions. These are analytic comparisons.
* Angular modes 2 and 3, odd parity, resting ten-turn ring. Fine-grid frequencies change from .0376284 to .0256354 and .0779310 to .0531978 respectively. The largest grid/domain change is .044%. Independent generalized sparse eigenvalue solves agree to within 1e-7 relative. Same static profile, different dynamics.
* At the mass PR's separate m2=.3627705683884937, positive congruence transfers all angular signs for n=17 and 23 on both grids. The receipt check covers 486 sector blocks plus the existing high-angular bound. This is a theorem applied to prior computations. No new all-sector solves or new stable rings are claimed. The n=13 coarse-grid discrepancy remains unresolved.

## Additional diagnostics and failures

The independent spatial-stress identity was checked after the primary run on the same ten-turn state. At h=.5, 4(D_i-G_i)/H is 1.000001 axially and 1.000057 in plane. Nevertheless I_axis=1433.62+1688.32 d and I_plane=3509.68+6594.70 d. The difference stays positive throughout d>=0. Directional inertia therefore persists even though integrated stresses balance. This is a numerical conclusion for this profile, with the exact affine dependence proved in the derivation.

The strong-wave action, gauge coefficient, population selection and dimensional parameters remain underdetermined. The bending contribution retains the prior coefficient condition. No physical equality with total mass, isolated positive bending inertia, unique CMS recurrence or LHCb slope was established. An independently normalized nonlinear kinetic vertex or finite-density time response can distinguish the competing models. Exact static spectra alone cannot.

## Reproduction

From this directory with Python, NumPy and SciPy installed, run the following in a scratch checkout. The two ring scripts import the unchanged LHC solver one directory up.

    OPENBLAS_NUM_THREADS=1 python waves.py > waves.json
    OPENBLAS_NUM_THREADS=1 python rings.py > rings.json
    OPENBLAS_NUM_THREADS=1 python independent.py
    OPENBLAS_NUM_THREADS=1 python stress.py > stress.json
    python check.py
    lean Strong.lean

Pass the directory containing the pinned mass results as an optional argument to check.py to repeat the sector inventory check. See checks.txt, independent.txt and lean.txt. Five algebraic lemmas compiled with Lean 4.37.0-rc1 and standard axioms. Variational arguments, continuum regularity assumptions, and numerical convergence are outside those lemmas.
