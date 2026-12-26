# Confinement dynamics

Does the existing energy functional of Wave Confinement Theory select stable confined shapes? **Yes, on an exact condition. It does not fix a physical mass or frequency.** Start with [REPORT.md](REPORT.md).

| File | Content |
|---|---|
| [REPORT.md](REPORT.md) | answers, results, limits |
| [DERIVATION.md](DERIVATION.md) | proofs and expansions, each labelled proved, numerical or assumed |
| [CHECK.md](CHECK.md) | receipt |
| `closure.py` | the functional in 3D, in a winding sector and on a straight tube |
| `study.py` | every calculation; `python study.py list` names them, `python study.py NAME` runs one |
| `symbolic.py`, `formal/Closure.lean` | computer algebra and Lean proofs |
| `draw.py`, `figures/` | four figures, PNG and PDF |

```bash
pip install numpy scipy sympy matplotlib
```

```bash
LEAN=/path/to/lean python check.py
```

Most calculations take under 30 seconds. The longest, `box_ring`, takes about 4 minutes. The check needs no CMS or LHCb data.
