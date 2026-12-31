# First-principles study of the LHCb relations

Do k = 3.5129 and the slope 1.2283 follow from density-weighted geometric rest energy, without fitting them? **Not with a circular loop and winding as angular momentum**, the two hypotheses tested here. Start with [REPORT.md](REPORT.md).

The second study drops both hypotheses and works from the full manuscript: [collective_geometry](collective_geometry/README.md). The third derives the confinement dynamics from the theory's energy functional, then the vibrations of the confined rings and what they supply to the scale–winding equation: [confinement_dynamics](confinement_dynamics/README.md). The fourth asks for the law of motion, relativity, particle couplings and a collider signal: [relativistic_completion](relativistic_completion/README.md).

| File | Content |
|---|---|
| [REPORT.md](REPORT.md) | results, statistics, negative findings, cross-domain table |
| [DERIVATION.md](DERIVATION.md) | from the operator to the observable, frozen |
| [PROTOCOL.md](PROTOCOL.md) | predictions and criteria, frozen before the tests |
| [EVIDENCE.md](EVIDENCE.md) | every archived LHCb analysis: fitted, transferred, derived or frozen |
| [MANUSCRIPT_SECTION.md](MANUSCRIPT_SECTION.md) | text for a paper |
| [CHECK.md](CHECK.md) | receipt of the regeneration |
| `figures/` | three figures, PNG and PDF |

## Run

The CMS inputs come from a clone of `wct-cms`, as described in [../visualizations](../visualizations/README.md).

```bash
export ATLAS_CMS=/path/to/wct-cms
python check.py        # about 15 seconds
```

| Script | Purpose |
|---|---|
| `geometry.py` | predictions; reads no spectrum |
| `opened.py` | tests P1 to P3 and the slope simulation (5 minutes) |
| `published.py` | tests P4 and P5; `sm` and `open` need flavio 2.8.0 |
| `after.py` | look at the other decay channels, after the tests |
| `replay.py` | original archive stages 20 to 22 in a temporary copy (needs pandas) |
| `figures.py` | figures |

Published rates in `data/published.csv` were taken from flavio's measurement database; the last column names each paper.
