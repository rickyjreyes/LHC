# Protocol, frozen before the tests

**Question.** Do the LHCb numbers k = 3.512912912912913 and a = 1.22828736 follow from the density-weighted rest-energy operator without being fitted?

## What was already known when this was written

* All archived CMS and LHCb results, the PDG masses of the vector states, and the earlier failures listed in the NIST repository.
* The rerun of the slope pipeline, on data and on about 120 smooth toy spectra. The slope part of this study is therefore a reconstruction, not a test.
* The published branching fractions had **not** been read in this study. Only their bin edges were listed. The experiments published them years ago, so they are new to this analysis but not to the world.
* P1 to P3 use spectra that were opened before. Their statistics at these values had not been computed here.

## Predictions

`geometry.py` makes them without reading a spectrum; they are stored in `predictions.json`. The derivation is in [DERIVATION.md](DERIVATION.md). In short:

1. The rest energy of the dimuon state is its invariant mass, so q² = ħ²c²λ. The exponent is β = 1 for q² and 1/2 for the mass.
2. A dimuon from one virtual photon or Z has angular momentum 1. Loop modes with |m| ≤ 1 remain, which is one pair, m = 0 and 1, with λ ratio 5/2.
3. With n = 1: **k = 6.857 in ln q²** (LHCb) and **k = 13.714 in ln m** (CMS).
4. A state of mass M has a partner at 1.581 M or M / 1.581.
5. Regions of the same q² selection share one geometry, so the slope between them is 1.

The ratio √(3/2) as a pair of polarisations of one loop gives k = 15.496 and 30.992. It is reported as a second candidate and decides nothing, because the number was known before this route to it was written.

## Tests

| | Data | Statistic | Passes if |
|---|---|---|---|
| P1 | CMS, four files, archived degree-7 residuals | amplitude and phase from three files predict the fourth, k = 13.714 | p < 0.01 against noise, and above 95% of all k from 3.1 to 40 |
| P2 | LHCb signal window, degree-6 background | likelihood gain, k = 6.857, free phase | p < 0.01, above 95% of all k, and signal fraction p < 0.05 |
| P3 | CMS, four files, predicted partner lines | sum of local excesses in a ±1.5% window | p < 0.01 against random positions |
| P4 | Published dB/dq², K* modes | gain over the Standard Model shape, k = 6.857, free phase | p < 0.01 |
| P5 | Published dB/dq², K* modes | archived LHCb wave, phase 2.0071, amplitude ≥ 0 | p < 0.01 and amplitude within two errors of 0.18 |

* **The geometric derivation is supported** only if P1, P2 and P4 pass with Holm correction over the five tests.
* **The recorded wave is a property of the decay** only if P5 passes.
* All other quantities are descriptive: the CMS phase, the recorded k with a free phase, other decay channels, a linear tilt, a shift of C9, background degrees 4 to 8, and sidebands.
* P5 finds a wave of amplitude 0.18 in 98% of synthetic data sets with 8% errors, and P4 has a false-alarm rate near its nominal value (`published.py test`).

## Rules

* No predicted value, phase, window or threshold changes after this commit. Repairs of code errors are listed in the report.
* The ATLAS holdout, the GWTC-7 predictions and all archived files stay untouched.
* Published bins of 1.1 to 6 GeV² and similar wide bins are left out, because they repeat narrower ones.
* Standard Model rates come from flavio 2.8.0 with a covariance from 80 draws of its inputs. Every data set has one free scale.
