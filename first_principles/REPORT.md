# Do the LHCb spectral relations follow from geometric confinement?

**Not under the two hypotheses tested here.** This study assumes that the loop is a circle and that winding is angular momentum about its axis. With them the operator gives definite frequencies, and they are not the recorded ones. None of the five frozen tests passed. The published decay rates show no trace of the archived LHCb wave. The slope 1.228 lies inside the range that the same search returns for spectra without a wave.

**Scope.** The five failures count against these two hypotheses, which are mine and not part of the general framework. They are not a failure of density-weighted rest energy as such. P5 and the slope controls do not use the circle: they concern the archived wave and the search itself.

**Update.** The full manuscript has since been read. The question of what its framework allows without a circle, and a fit that includes the ψ(4160), are in [collective_geometry/REPORT.md](collective_geometry/REPORT.md). Whether the theory's energy functional selects a loop is in [confinement_dynamics/REPORT.md](confinement_dynamics/REPORT.md). No result below has changed.

## Order of work

1. Predictions, protocol, code and Standard Model rates were committed as `0a3926924e130dc9bd04e03cde4fc34969bac2b4`. The SHA256 of [PROTOCOL.md](PROTOCOL.md) is `068f65c3de904d3d4f7b42a32d023d2661a1b38ab4f4c216e7565b3dcb9153dc`; all others are in [FREEZE.sha256](FREEZE.sha256).
2. The published branching fractions were read once, after that push. The CMS and LHCb spectra had been opened years or months before, so tests P1 to P3 are retrospective.
3. No frozen file changed afterwards.

## Predictions against records

| Quantity | Operator | Recorded | |
|---|---|---|---|
| Exponent, ln q² and ln m | 1 and 1/2 | 1 and 1/2 | agrees, by q² = m² |
| k in ln q² (LHCb) | 6.857 | 3.513 | factor 1.95 |
| k in ln m (CMS) | 13.714 | 7.026 | factor 1.95 |
| Slope between regions | 1 | 1.228 ± 0.36 | does not decide |
| Next charmonium state (GeV) | 4.90 | 3.69 | fails |

The uncertainty 0.36 is the bootstrap value from the author's paper. With it, a slope of 1 and a slope of √(3/2) are equally allowed.

## Frozen tests

| | Result | p | Holm-corrected | Second condition | Verdict |
|---|---|---|---|---|---|
| P1 CMS at k = 13.714 | gain 19.4 | 0.0005 | 0.0025 | better than 41% of all k, 95% needed | **fails** |
| P2 LHCb at k = 6.857 | gain 0.36, amplitude 0.008 | 0.84 | 1 | better than 1% of all k | **fails** |
| P3 partner lines, CMS | combined −1.2σ over 9 lines | 0.88 | 1 | | **fails** |
| P4 published rates, k = 6.857 | amplitude 0.07 | 0.71 | 1 | | **fails** |
| P5 published rates, archived wave | amplitude 0.006 ± 0.061, 0.18 expected | 0.46 | 1 | 2.9 errors below 0.18 | **fails** |

P1 has a small p-value against pure noise because the residuals of the polynomial background are not noise at any frequency. Most frequencies do better.

**Power.** A wave of 10% at the predicted frequencies would have been found in all simulated CMS and LHCb spectra. For P5 the protocol quoted 98%, assuming errors of 8% per bin. The real errors are larger, and the real figure is **75%**. The 95% upper limit on the amplitude is 0.11.

![Predicted and recorded frequencies](figures/fig2_predicted_frequencies.png)

## What the published rates decide

They are corrected for efficiency and background by the experiments, which the archived candidate counts are not. The Standard Model rates carry form-factor uncertainties and one free scale per data set.

* **B → K\* μμ**, 27 bins from LHCb, CMS and CDF: the Standard Model shape describes them (χ² 29.1 for 23 degrees of freedom). Adding the archived wave at its archived size makes χ² worse by 8.4.
* The published LHCb events may overlap the archived candidates. With CMS and CDF alone the amplitude is −0.064 ± 0.087, also 2.8 errors below 0.18. The result does not depend on LHCb.
* **Other channels** (B⁺ → K⁺, Bₛ → φ, Λ_b → Λ), 48 bins, not part of the decision: the smooth Standard Model shape fails (χ² 128.5 for 44). Here a wave does improve the fit: p = 4 × 10⁻⁵ at the predicted k, and p = 5 × 10⁻⁴ for the archived wave. I do not read this as support:
  * the misfit is concentrated above 14 GeV², where LHCb and CMS see the same peak in B⁺ → K⁺ μμ near 17.5 GeV². This is the mass of the known resonance ψ(4160), which the smooth calculation leaves out;
  * below 8 GeV² the gain at the predicted k has p = 0.06, and at the recorded k p = 0.49;
  * about 21% of all other frequencies fit these bins better than the predicted one.

  A fit that includes the resonances has since been done: the gain drops to p = 0.15 to 0.36 ([collective_geometry/REPORT.md](collective_geometry/REPORT.md)).
* A linear tilt or a shift of the coefficient C9 improves the K\* fit with one parameter each (p = 0.06 both), more than either wave does.

![Published rates](figures/fig3_published_rates.png)

## The slope

The pipeline was rerun exactly: a = 1.2282873602.

* The amplitude limit of 0.1 is active for 91% of the wells in the signal window and for all wells in the lower sideband. Their heights and phases are set by the limit.
* Smooth spectra without a wave have wells of similar height. The scan of the noise-free smooth case correlates with the data at 0.80 (lower sideband), 0.74 (signal) and 0.94 (upper sideband).
* 1,000 simulated spectra without a wave, 250 for each background degree, give these slopes:

| Background degree | median | central 68% | as well aligned as the data |
|---|---|---|---|
| 5 | 1.00 | 0.71 to 1.27 | 34% |
| 6 | 1.31 | 0.96 to 1.66 | 40% |
| 7 | 1.23 | 0.99 to 1.62 | 46% |
| 8 | 1.14 | 0.85 to 1.62 | 36% |

* With a degree-4 background, 60 simulated spectra gave slopes up to 1.08 (95th percentile), below the recorded one. Degree 4 describes the counts less well.
* The archive's p = 0.0059 compares with randomly placed wells. Against spectra that pass through the same search, alignment this good is common.
* Other settings on the same data give 1.003, 1.041 and 1.482.

![Slope without a wave](figures/fig1_slope_without_a_wave.png)

## √(3/2)

It does arise from the operator, as the ratio of the lowest energies of a mode polarised in the plane of a loop and of the average over directions. That is an energy ratio. As a frequency it gives 15.50 in ln q², not 3.51, and it implies nothing for the slope. It was also found with the answer known. The operator has 718 distinct energy ratios among 43 low modes, and 96% of all numbers between 1 and 2 lie as close to one of them as 1.2283 lies to √(3/2).

## √6, a closer candidate from the Koide paper

This section was written after the tests. Zenodo became readable only then.

*Koide Triangulation* (doi 10.5281/zenodo.22698838) lists √6 as the norm of the balanced Koide state. As a mass ratio it gives k = 7.0134 in ln m and 3.5067 in ln q², which is **0.18% from the recorded values**. Of all the ratios considered here it is the only one that close.

* The paper itself says that the map is missing: nothing derives why this norm should act as a dilation of the mass. It calls the match hypothesis-generating. This study found no derivation either.
* The paper is dated after the CMS frequency was published, and it offers eight such ratios. A random ratio between 1 and 6 lies this close to one of them in 1.3% of cases. But the best frequency of single CMS files runs from 6.56 to 7.41. At that precision the figure is 43%.
* The published K\* rates contain no wave at this frequency: amplitude 0.012, p = 0.98.

A frozen test at exactly k = 7.0134 on new data would be a fair test of this idea.

## An earlier paper on the same decay

*Curvature-Induced Log-Periodic Modulation of C9* (doi 10.5281/zenodo.19705254) fits k ≈ 9.2 in ln q² to digitised points of the angular observable P5′. That is a third frequency for one decay, next to 3.51 and 6.86. Its parameters are fitted, as the paper states. The K\* rates give p = 0.25 at k = 9.2.

## Changing geometry, collective spectra

* An ellipse can be tuned to ψ(2S)/J/ψ. It then puts the next two states at 5.90 and 7.16 GeV; they are at 4.04 and 4.42. A quark potential with parameters published in 1980 gives 4.11 and 4.47. The same comparison fails for the Υ states.
* The collective sum over all modes needs constant ratios between neighbouring levels to give one frequency. Levels of one loop grow like m², so no single k follows from it.

## Cross-domain comparison

| Relation | Status |
|---|---|
| Factor 2/3, dilation law, k = 2πn/∣β ln(λ₂/λ₁)∣ | **derived** |
| k(q²) = k(m)/2 | **derived**, kinematics |
| Molecules: ω/B and the isotopologue mass rule | **supported**, explained by ordinary quantum mechanics |
| CMS k = 7.026 | recurs in four files for a degree-7 background; origin **open** |
| LHCb k = 3.513 | transferred; exact transfer **failed**; not in the published rates |
| LHCb slope 1.228 | not distinguished from the search procedure |
| NIST, fixed k = 4π/ln(3/2) = 30.99 | **failed**, p = 0.29 in the NIST study |
| Operator applied to electron orbits | **failed** in the NIST study, 2 of 20 frozen checks |
| CMS k and √6 | numerical match to 0.18%, map **not derived** |
| GWTC k = 9.7 | fitted, then passed a prospective test on 67 GWTC-6 events (p = 0.0084, from the author's paper, not checked here); **frozen** for GWTC-7 |
| One rule that gives k in every domain from its geometry | **conjecture**; no geometry has been specified for any of them |

## Limits

* The manuscript *Scale–Winding Geometry of Physical Spectra* was not available when this study was made. It has been read since. It assigns no loop, modes or polarization to a muon pair, so it neither confirms nor replaces the two hypotheses used here.
* Six other papers were read after the tests (bijection, rest energy, filament reduction, Koide triangulation, C9, GWTC). Apart from the C9 paper, whose map is phenomenological, none assigns a geometry to a muon pair.
* The circle and "winding equals angular momentum" are additional hypotheses of this study. Another choice gives other numbers.
* Events, simulation and detector response were not available. Resolution and efficiency enter only through the published rates.
* The Standard Model rates leave out the broad charmonium resonances.
