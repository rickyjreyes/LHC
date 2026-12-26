# Collective spectral geometry and particle physics

Second study, after reading the full manuscript *Scale–Winding Geometry of Physical Spectra*. Start with [REPORT.md](REPORT.md).

| File | Content |
|---|---|
| [REPORT.md](REPORT.md) | results, including what failed |
| [DERIVATION.md](DERIVATION.md) | what the manuscript fixes and the missing derivation, frozen |
| [PROTOCOL.md](PROTOCOL.md) | predictions and criteria, frozen before the data were read |
| [CHECK.md](CHECK.md) | receipt of the regeneration |

| Script | Purpose |
|---|---|
| `loops.py` | levels of many closed loops, weights, collective peaks |
| `response.py`, `resonances.py` | how rates answer a resonance; LHCb's published resonances |
| `retrospective.py` | refit of rates opened earlier |
| `sqrt6.py` | the √6 candidate in the CMS spectra |
| `quarkonium.py` | level ratios from potentials of 1980 |
| `validate.py` | the frozen tests: `prepare`, `power`, `open`, `results` |
| `after.py` | looks taken after opening; they decide nothing |
| `draw.py` | figures |

```bash
export ATLAS_CMS=/path/to/wct-cms
python check.py        # about 40 seconds
```

`response.py` and the `prepare`, `power` and `open` steps need flavio 2.8.0; `open` also needs the PDG package `particle` 1.1.2. Their output is stored, so `check.py` does not
need either.
