# Evidence and provenance

## Claims

Kinds: **proved** (on paper, algebra in Lean where marked L), **derived** (expansion without error bound), **numerical**, **simulated**, **external** (published data), **assumed**.

| Claim | Kind | Where | Checked by |
|---|---|---|---|
| First-order law is the slow limit of the second-order law in a rotating frame | proved | Derivation 2.1 | `symbolic.py` |
| Conjugation symmetry forces second order | proved, L | 2.2, Theorem 1 | Lean |
| Resting states do not fix the law of motion | proved | 2.2, Theorem 2. Extends the author's result in `strong_wave/` | paper |
| Finite-wavelength vacuum, positive norm and Lorentz invariance exclude each other | proved, L for finite sums | 3, Theorem 3 | Lean |
| Covariant inertia equals rest energy | proved, L; numerical to 0.01% | 4, Theorem 4 | Lean, `decay.py inertia` |
| Covariant parent has growing waves | proved | 4 | `symbolic.py` |
| Completion returns to F, is bounded below, has a top speed | proved, L for the algebra | 5 | Lean, `symbolic.py`, `medium.py front_1..3` |
| Rings survive in the completion and keep unequal inertia | numerical | 5 | `medium.py ring_1..3` |
| Geometric threshold series with tanh η = ω₀/ω(0) | derived, numerical to 0.1% | 6 | `threshold.py` |
| The series for rings of 1 and 2 turns | numerical, not blind | 6.4 | `shell_box.py` |
| The series for thin rings | open | Report 6 | `shell_box.py nine_1p nine_2p` |
| No absolute length | proved | 7.1 | paper |
| Only the circle is stable among thin loops | proved at leading order | 7.2 | paper |
| Decay barriers and actions | numerical upper bounds | 7.3 | `decay.py` |
| No log-periodic mass spectrum from one ring | derived | 7.4 | `symbolic.py` |
| Spin, parity, conjugation of ring states | derived | 8.2 | `quantum.py` |
| Photon selection rules | proved if ψ is minimally charged (assumed) | 8.3 | Lean, `quantum.py` |
| Events needed for 5σ, effect of a wrong background | simulated | 10 | `search.py` |
| Quarkonium and glueballs are not the turning band | external | Report 6 | `identify.py` |

## Order of events (UTC, 31 December 2026)

1. Derivations, and a first check of the threshold formula on lumps with the plain law.
2. 03:25:57, commit `a6538c46`: predictions, rules and code frozen.
3. N1 to N4 run. N3 failed. The missing axis factor was found.
4. 03:30:14, commit `7e0172f8`: results of N1 to N4 and the rules for N5 frozen.
5. N5 run in the frozen boxes: failed or not computable. Run again in larger boxes.
6. PDG and lattice tables opened. T1 and T2 evaluated.
7. Decay paths, inertia of four rings, simulated searches, Lean, figures.

Commit times come from the machine that made them. The push to GitHub followed each commit.

## What I knew beforehand

* The CMS value 7.0258, the LHCb value 3.5129 and the slope 1.2283. None is used as an input.
* Rough masses of quarkonium and glueballs, so T1 and T2 could only exclude.
* All earlier failures and results in this repository.

## Changes after a freeze

| What | Why |
|---|---|
| N5 repeated with larger boxes, grid 0.6 or 0.65 in place of 0.5, and cut-offs up to 34 | the frozen boxes held 86% (one turn) and 94% (two turns) of the largest wave, and some cut-offs needed by the recipe were missing |
| `check.py` recalculates rings with another sparse solver | speed; also tests that the result does not depend on it |

The frozen files are unchanged. `check.py` compares their hashes and the commits.

## Repositories

| Repository | State | Used for |
|---|---|---|
| [LHC](https://github.com/rickyjreyes/LHC) | `9f73d27` | starting point: all three earlier studies, `strong/`, `strong_wave/` |
| [LHC PR 16](https://github.com/rickyjreyes/LHC/pull/16) | open | transfer, covariance and eligibility audit; not repeated |
| [geometry_of_resonance](https://github.com/rickyjreyes/geometry_of_resonance) | `9c7664f`, PR 63 at `4fe255f` | the functional, its scope, foundations of the energy |
| [math](https://github.com/rickyjreyes/math) | `e280ef3` | corpus audit |
| [wct-lean](https://github.com/rickyjreyes/wct-lean) | `a1e3ab5` | corpus audit |
| [wct-cms](https://github.com/rickyjreyes/wct-cms) | `3746267` | published protocol and sample size only; no spectrum was read |
| Scale–Winding Geometry manuscript | SHA-256 `3ba611c9…0f00400` | operator and mass forms; file not included |

## External sources

| Source | Used for |
|---|---|
| Particle Data Group, edition 2026, [python package pdg 2026.0](https://pypi.org/project/pdg/), CC BY 4.0 | masses in T1 |
| Athenodorou and Teper, [arXiv:2007.06422](https://arxiv.org/abs/2007.06422) | glueball masses in T2 |
| Hainzl and Seiringer, [arXiv:0808.3737](https://arxiv.org/abs/0808.3737) | infinite binding when the kinetic energy vanishes on a sphere |
| Alberte and Nicolis, [arXiv:2001.06024](https://arxiv.org/abs/2001.06024) | spontaneously broken boosts |

## Untouched

The frozen CMS and LHCb protocols, the failed transfers, the reserved ATLAS and GWTC samples, and every file of the earlier studies.
