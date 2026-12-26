# Does the collective geometry of the manuscript give testable particle predictions?

**Not yet for masses or frequencies.** The manuscript does not select a confinement state for any particle, and the missing step can be
named exactly. It does give two statements that need no chosen loop. Both were tested, and both limit how the theory can be applied to particles.

**The strong signal in the other decay channels is explained.** It comes from the ψ(4160) and its neighbours, not from a wave.

This follows the first study ([../REPORT.md](../REPORT.md)). Its five failures stand. They belong to two hypotheses I added there, a
circular loop and winding as angular momentum, and not to density-weighted rest energy in general.

| | Finding | Kind |
|---|---|---|
| p = 4 × 10⁻⁵ in the other channels | drops to p = 0.15 to 0.36 once LHCb's published resonances are included | already opened data |
| Spin-0 source for the structure in B⁺ → K⁺μμ | **rejected**, p = 3 × 10⁻⁵ | frozen, held-out data |
| Same resonances in rates not read before | **not supported**, p = 0.43, too little power | frozen, held-out data |
| Quarkonium ratios from potentials of 1980 | **misses its pass mark**: 5 pairs in the band, 6 needed. Exchange p = 0.001 | frozen, known masses |
| First mass ratio on one loop | below 2 for every loop tried, equal weights | numerical, not proven. Proved since: below √5 ≈ 2.236 |
| √6 as a CMS mass ratio | the data cannot tell it from its neighbours | already opened data |

## The missing derivation

**Correction.** This section describes the spectral operator of the manuscript taken alone. The theory's full energy functional does select a size and does have stable wound states. See [../confinement_dynamics/REPORT.md](../confinement_dynamics/REPORT.md), which also
restates what is missing. No test result here changes.

[DERIVATION.md](DERIVATION.md) goes through curvature, torsion, polarization, several modes and collective phase. Each can move the
predicted frequency over a wide range, and none selects a value. The gap is this:

> **a dynamical equation for the loop that contains a scale, for a field that carries spin 1.**

The operator alone has no preferred size, so by itself it makes no loop stable and singles none out. Its external field is a real scalar, and a scalar cannot
couple to a virtual photon. The weights, widths, mode choice and polarization should follow once this is supplied. I introduced
no assumption in its place.

![What any loop allows](figures/fig2_any_loop.png)

## The ψ(4160) model

The amplitude formula, strengths and phases are LHCb's own (arXiv:1612.06764 and 1307.7595). Nothing was fitted except one scale per data set.

| 48 bins, four data sets | χ² (44 degrees of freedom) | Gain of a wave at k = 6.857 | Gain at k = 3.513 |
|---|---|---|---|
| Smooth prediction | 128.5 | 20.3, p = 4 × 10⁻⁵ | 13.0, p = 0.0015 |
| With the published resonances | 58.5 to 61.2 | 2.0 to 3.8, p = 0.15 to 0.36 | 0.9 to 1.6, p = 0.45 to 0.63 |
| J/ψ and ψ(2S) only | 129.8 | 11.5 | 11.1 |
| ψ(4160) alone, 2013 values | 71.0 | 9.8, p = 0.007 | 6.0, p = 0.05 |

The ranges cover the four sign choices LHCb could not separate.

- **Not circular.** The parameters come from LHCb B⁺ → K⁺ events. Without that set (CMS B⁺, B_s, Λ_b; 28 degrees of freedom) χ² still falls from 73.5 to
  about 33, and the gain at 6.857 falls from 8.5 to under 1.
- **Control.** Shifting the resonances in ln q² gives the best fit within 0.01 of their true position.
- **The fit is not perfect.** p is 0.04 to 0.07, and the data want the pattern about 1.4 times as strong (1.41 ± 0.22 without LHCb B⁺).
- **B → K\* does not show it.** The strength there is −0.11 ± 0.38, and χ² rises from 29.1 to 33.0. Using one amplitude for all decays is an
  approximation, and it fails here by 2.9 errors. K\* has several polarizations with their own phases. I have not modelled them.

![The resonances and the wave](figures/fig1_resonances.png)

## Held-out tests

Protocol, predictions and code were pushed as `ccf300d4fce1dfe9076b7c46042da669716b210b`. Protocol SHA256:
`ae831e123dd735297226a7be4a081849bb8d50f7b0168998b23015cd335120f0`. The data were opened once afterwards, and the raw result was committed as
`28fc60bbecb585070f1115605d79d197ac18fba5` before any interpretation.

| | Result | p | Holm | Verdict by the protocol |
|---|---|---|---|---|
| **V1a** ψ(4160) excess is a scalar | strength 0.30 ± 0.17; scalar means 1 | 3 × 10⁻⁵ | 9 × 10⁻⁵ | **scalar rejected** |
| **V1b** archived wave is a scalar | strength 0.15 ± 0.06 | below 10⁻⁶ | below 10⁻⁶ | **scalar rejected** |
| **V2** resonances in unread rates | χ² 23.3, smooth 21.8 | 0.43 | 0.43 | **not supported** |
| **V3** 1980 potentials | typical error 11%; 62% for one common ratio | 0.0014 | 0.003 | **fails**, 5 of the required 6 in the band |
| **V4** first two levels of one loop | π 9.3, e to μ 207, μ to τ 16.8 | | | excluded for these pairs |

- **V1.** A scalar would put 42% of the muon pairs near 17.5 GeV² in a flat angular distribution. LHCb measured 9 ± 8%. V1a rests on that one bin, as expected
  for a narrow excess.
- **V1b also crosses the line set for rejecting a vector** (p = 0.0098). This is an artefact I did not foresee. The database lists midpoints of
  intervals that cannot go below zero, so values are biased upwards. With that included, p is 0.11. The bias favours the scalar, so
  its rejection holds.
- **V2 was weaker than planned.** I assumed 15% errors for LHCb; they are 29%. The real power is 49%, not 74%. The fitted strength is
  0.07 ± 0.59, which excludes neither 0 nor 1.
- **V3.** The PDG package lacks B_c(2S) and η_b(2S), so 6 of 8 pairs could be tested. h_c/η_c falls outside because the
  potentials ignore spin forces. With the two missing masses from their discovery papers it would be 7 of 8, but I added those afterwards. The verdict
  stays *fails*. The stricter exchange among 2S/1S pairs has no force with so few pairs.
- **V4** uses well-known masses. ρ, ω, φ, K\*, J/ψ, Υ, η_c, N, Δ and Λ stay below 2, so the bound says nothing against them. K, η_b and B_c could not be tested.

![Held-out tests](figures/fig3_held_out.png)

## √6

- **Precision.** The recorded CMS residuals give k = 7.24, with an error of 0.19 from the scatter of the four files. √6 (7.013) and the recorded value
  (7.026) differ by 0.012. Separating them at three errors needs about 2,000 times the data.
- **Background.** If the background is refitted together with the wave, the best k is 7.33 for degree 5 and below 5 for degrees 6 to 8. The frequency
  depends on the background model.
- **Partners.** If masses were linked by √6, a feature at m should have a partner at 2.449 m in another file. The match is broad, from 2.16 to 2.84, and peaks at 2.26.
  A wave alone gives nearly the same: for k = 7.24 the match runs from 2.06 to 2.75.
- **Meaning.** In the manuscript √6 is the length of a vector of √m values. It is not a mass ratio unless a further derivation makes it one.

So √6 is one of several numbers that fit, and the data neither support nor exclude it.

## Mass and squared mass

ln m² = 2 ln m turns k into k/2 for any list of numbers. In the CMS counts the two fits have the same likelihood exactly. This is a change of
coordinate and no evidence of a shared recurrence. The two tests that could have shown one, transfer of phase and sign and transfer to published rates, both failed.

## What the molecular test teaches here

The molecular predictions worked because an independent equation fixed the levels first. Here that role is played by the quark potential and by
LHCb's resonance parameters. Both describe particle spectra through the collective law S(k) = Σ wⱼ exp(ikℓⱼ), with no new physics in
it. The confinement theory has no such equation yet. When it has one, a fair test is ready: predict ψ(2S)/J/ψ and Υ(2S)/Υ
without using either, and compare with exchanged predictions.

## Limits

- The potential, the resonance sum and the Standard Model rates are conventional physics. Their success is no support for the confinement theory, and their failure is no evidence against it.
- The bound of 2 needs equal frame weights. For a circle it is lost below α = 1/3.
- flavio's rate already contains a smooth charm contribution, so part of the resonance effect may be counted twice.
- The LHCb slope of 1.228 was not touched. The controls in the first study show that the search returns such slopes without a wave.
