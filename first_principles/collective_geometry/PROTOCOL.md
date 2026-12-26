# Protocol, fixed before the data were read

Follows the molecular test of the manuscript: fix the rule and the predictions, record their hashes, open the data once, and compare
with exchanged predictions. Hashes are in [FREEZE.sha256](FREEZE.sha256). The first study's frozen files are untouched.

## What was already known

- Opened before: the eight sets of branching fractions in `../data/published.csv`, the CMS and LHCb spectra, and all results of the first study.
- Not read here: LHCb F_H in B⁺ → K⁺μμ (2014); rates of B⁰ → K⁰μμ from LHCb (2014) and CDF (2012), of B⁺ → K⁺μμ and B_s → φμμ from CDF
  (2012). Only names and bin edges were listed. The CDF B_s file was loaded once earlier without displaying its values.
- Not blind in the full sense: it is general knowledge that LHCb found F_H compatible with the Standard Model and that these rates lie
  below it. The masses in V3 and V4 are well known. V3 is a test over time: the potentials were published around 1980, and each
  pair contains a state found later. V4 is a consistency check, not a prediction.

## Tests

| | Question | Prediction | Decision |
|---|---|---|---|
| **V1a** | Is the excess at the ψ(4160) a spin-0 source? | F_H = 0.42 in 17–18 GeV² if scalar, 0.006 if vector | Scalar rejected if p < 0.01. Vector rejected if p < 0.01. Otherwise undecided |
| **V1b** | Is the archived LHCb wave a spin-0 source? | F_H up to 0.34, following the wave, if scalar | Same |
| **V2** | Do LHCb's published resonances, with nothing adjusted, describe the unread rates better than a smooth rate? | Bin ratios in `predictions.json`, solution "− −" | Supported if the χ² is lower and p < 0.05 under the smooth rate |
| **V3** | Do 1980 potentials predict the level ratios of quarkonia found later? | ln ratios of 8 pairs from 3 potentials | Passes if exchange p < 0.01, at least 6 of 8 lie in the band (range of the three ± 10%), and the typical error is below half that of one common ratio |
| **V4** | Which known pairs can be the first two levels of one equal-weight loop? | Mass ratio below 2 | Each pair at 2 or above excludes the one-loop reading for that pair |

For V1 the strength g is fitted to all 17 bins: g = 1 for a scalar source, 0 for a vector. For V1b the smooth part is assumed to be the vector part. For
V2 each data set has one free scale. V3 also reports the stricter exchange among the three 2S/1S pairs, whose smallest
possible p is 1/6. The four p-values (V1a, V1b, V2, V3) are corrected together with Holm's method.

V1 tests the manuscript's field as written. V2 and V3 test conventional physics through the collective law. **None of them tests a
mass ratio predicted by the confinement theory, because there is none yet** ([DERIVATION.md](DERIVATION.md), section 3).

## Power, from simulated data with assumed errors

| Test | If true | Chance to decide |
|---|---|---|
| V1a | vector | 98% to reject the scalar |
| V1a | scalar | 98% to reject the vector |
| V1b | either | over 99% |
| V2 | resonances | 74% |

Assumed errors: 0.10 on F_H per bin; 15% on LHCb rates and 20–35% on CDF rates.

## Order

1. Commit and push these files. 2. `python validate.py open`, once. 3. Commit the result, whatever it is.
