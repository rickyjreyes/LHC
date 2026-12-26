# Confinement dynamics

Does Wave Confinement Theory select stable confined shapes, and do their vibrations feed the scale–winding equation? **Yes to both, for ratios. No physical mass, particle or LHC frequency follows yet.** Start with [REPORT.md](REPORT.md).

| File | Content |
|---|---|
| [REPORT.md](REPORT.md) | answers, results, limits |
| [DERIVATION.md](DERIVATION.md) | shape and stability: proofs and expansions, each labelled proved, numerical or assumed |
| [DYNAMICS.md](DYNAMICS.md) | motion: time laws, loop action, spectra, polarization, stable modes, scale–winding inputs |
| [MANUSCRIPT_SECTION.md](MANUSCRIPT_SECTION.md) | section ready for the manuscript |
| [CHECK.md](CHECK.md) | receipt |
| `closure.py` | the functional in 3D, in a winding sector and on a straight tube |
| `loop.py`, `dynamics.py` | large rings on a high-order grid, their vibrations, 3D time evolution; `python dynamics.py list` |
| `study.py` | the shape and stability calculations; `python study.py list` names them, `python study.py NAME` runs one |
| `symbolic.py`, `dynamics_symbolic.py`, `formal/` | computer algebra and Lean proofs |
| `draw.py`, `figures/` | six figures, PNG and PDF |

```bash
pip install numpy scipy sympy matplotlib
```

```bash
LEAN=/path/to/lean python check.py
```

Most calculations take under 30 seconds. The longest, `box_ring`, takes about 4 minutes. The check needs no CMS or LHCb data.
