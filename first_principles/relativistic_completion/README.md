# Relativistic completion and collider signal

Can the equations of Wave Confinement Theory be carried from the field to a measurable collider signal? **Not yet. Three inputs are missing, and one step is impossible as the theory stands.** Start with [REPORT.md](REPORT.md).

| Requested | Where |
|---|---|
| Complete derivation | [DERIVATION.md](DERIVATION.md) |
| Strong-wave dynamics | Report 1, Derivation 2 |
| Relativistic completion and obstruction theorem | Report 2, Derivation 3 to 5 |
| Mass and winding selection | Report 3, Derivation 7 |
| Interactions and selection rules | Report 4, Derivation 8 |
| Spectral recurrence | Report 5, Derivation 6 and 7.4 |
| Prediction registry | [predictions.json](predictions.json), [PROTOCOL.md](PROTOCOL.md), [ADDENDUM.md](ADDENDUM.md), all frozen |
| Statistical validation | Report 6 and 8, `search.py` |
| Lean proofs | [formal/Relativistic.lean](formal/Relativistic.lean) |
| Manuscript | [MANUSCRIPT.tex](MANUSCRIPT.tex), [MANUSCRIPT.pdf](MANUSCRIPT.pdf) |
| Verification | `check.py`, receipt [CHECK.md](CHECK.md) |
| Evidence and provenance | [LEDGER.md](LEDGER.md) |

## Figures

PNG and PDF in `figures/`, drawn by `draw.py` from `results/`. All show computed quantities. Nothing is artistic.

| Figure | Shows | Kind of evidence |
|---|---|---|
| 1 Time laws | both laws for weak waves; bound levels under three laws | left exact, right numerical |
| 2 Relativity | stiffness, inertia by direction, spread of a pulse | left proved (the relativistic line is an example), others numerical |
| 3 Winding | four computed rings, their decay paths and tunnelling bounds | numerical |
| 4 Selection rules | states of a ring and the channels that can make them | derived, assuming that ψ carries charge. The spacing of the turning band is not to scale |
| 5 Recurrence | ring vibrations, threshold levels of lumps and rings | left derived, others numerical |
| 6 Tests | every frozen test, and simulated searches | left mixed, right simulated |

## Run

```bash
pip install numpy scipy sympy matplotlib mpmath
```

```bash
LEAN=/path/to/lean python check.py
```

| Script | Purpose |
|---|---|
| `threshold.py`, `shell.py`, `shell_box.py` | levels below threshold, for lumps and rings |
| `medium.py` | theory with a top signal speed; inertia; pulse test |
| `decay.py` | decay paths and inertia of four rings |
| `quantum.py` | spin, parity and charge conjugation |
| `identify.py` | tests T1 and T2 |
| `search.py` | simulated searches |
| `symbolic.py` | computer algebra |
| `predict.py` | writes the frozen predictions |

No CMS or LHCb data are needed or read.
