# Captions

Every wave is $A\cos(kx-\varphi)$ in a logarithmic coordinate, added to residuals in units of $\sqrt{B}$. "File" means the first 100,000 entries of one CMS Run 2 data file. No figure shows a global discovery significance.

## 1. Two muon-pair spectra, and what a smooth background leaves behind

![Figure 1](figures/fig1_spectra_and_residuals.png)

**Left.** All 139,710 opposite-sign CMS muon pairs from 2 to 120 GeV, one grain each, at their true $\ln m$ and in archived file order. The J/ψ, ψ(2S), Υ and Z windows (blue) are excluded, which leaves 74,966 pairs. The floor ribbons are $(N-B)/\sqrt B$ after a degree-7 fit, averaged over neighbouring bins, with H1 at the back and G2 in front. Where the data fall below the fit, the ribbon sinks under the glass plane. The gold line is the frozen wave.

**Right.** The 14,962 LHCb B⁰→K*⁰μμ signal-window candidates. Only binned counts are archived, so positions inside a bin are random. The three ribbons use a degree-6 fit.

**Bottom.** The G2 residual after three equally treated background refits. The concentrations on the upright sheet are observed. The floor waves exist only relative to a chosen background, and a degree-12 polynomial or a 16-term spline removes most of them. The largest residuals sit at the shoulders of the excluded Z window.

## 2. A wave in log mass repeats by equal ratios

![Figure 2](figures/fig2_log_phase_geometry.png)

Radius is mass or q², and angle is $kx$. One turn multiplies CMS mass by 2.4456 and LHCb q² by 5.981, so all crests of one wave lie on one ray. Because $q^2=m^2$, the LHCb frequency is half the CMS one by algebra. It is not a second measurement.

The CMS crests are at 2.37, 5.79, 14.2, 34.6 and 84.7 GeV, and the last falls inside the excluded Z window. With the CMS phase carried over (red), the LHCb fit returns zero amplitude. With a free phase and a degree-6 background, the LHCb crests fall at dimuon masses of 0.75 and 1.84 GeV, away from the CMS ones.

The data cover 4.58, 2.93 and 2.67 turns, none of them whole. The dashed violet bar is conceptual: the WCT equations reviewed in [EVIDENCE.md](EVIDENCE.md#wct-constraints) supply no turn count.

## 3. How the CMS wave was frozen, one freedom at a time

![Figure 3](figures/fig3_frozen_harmonic_validation.png)

Distance from the axis is amplitude and direction is phase.

1. H1 selected $k=7.0258$ from 1,000 frequencies, after an earlier scan had stopped at its boundary.
2. H2 (same run period) and G1 (other run period) kept $k$ and left phase and amplitude free.
3. The mean of those two phases was frozen before G2, where only a positive amplitude remained: $A=0.971$, $\Delta\chi^2=126.28$.

All scores assume the degree-7 background. In a free scan H2, G1 and G2 each prefer another frequency (6.56, 7.41 and 7.33) with a higher score. The historical G2 value is 126.2832399542 and the audit rerun gives 126.275001. PR 18 traced the gap to CPU instruction selection.

**Bottom right.** LHCb separately, at fixed frequency. The best phase rotates with the polynomial degree of the background, and at degree 6 the two run periods differ by 51°. The frozen CMS phase (red) gets zero amplitude, $p=1$. The two experiments are not combined.

## 4. A flexible background can absorb the wave

![Figure 4](figures/fig4_background_identifiability.png)

**Blades.** Tilt is the angle between the frozen wave and the space of shapes that the background can imitate. Its squared sine is the share of information $I=s^\top(\mathbb 1-XX^+)s$ that survives: 73% at degree 7, 22% at degree 12, and 0.8% for a 16-term spline.

**Glass profiles.** Misfit in standard errors for each trial amplitude. Red beads mark zero amplitude. These are first-order results, and the amplitudes above degree 13 are unstable.

**Heaps.** Amplitudes recovered from 12,000 simulated spectra. If the true background is a degree-7 polynomial, no trial in 1,000 reaches the observed 0.971. For the three flexible backgrounds 673, 811 and 393 in 1,000 do, with no extra wave added. Those three were fitted to G2 and may already contain a wave-like shape.

**Left.** All 52 audited backgrounds. The models that fit G2 best leave a score near zero.

The historical score therefore holds only if the background is as stiff as assumed. This neither confirms nor excludes a real wave.

## 5. The LHCb transfer is not identifiable: sidebands respond like the signal

![Figure 5](figures/fig5_lhcb_controls_and_failed_transfer.png)

Counts, divided by a degree-6 smooth curve, are wound around a cylinder in $\ln q^2$. The gaps in each coil are the charmonium vetoes, and distant beads are sparsely filled bins. A wave at the frozen frequency pushes every turn to the same side.

The signal window leans (amplitude 0.18), and so do the lower and upper B-mass sidebands (0.28 and 0.14) in nearly the same direction. The signal fraction of all candidates shows almost nothing (0.028, $T=1.41$, $p=0.49$).

The largest response is the control, lower against upper sideband, which contains no signal ($T=116.8$). The signal comparison moves from $T=0.001$ to 28.7 when the background goes from degree 4 to 8. PR 12 therefore reports `TRANSFER_NOT_IDENTIFIABLE`, and the high scores here are not confirmations.

**Bottom right.** The number of turns on the retained range runs from 2.51 to 2.76 as the vetoes change.

## 6. What stands between the residual and a physical origin

![Figure 6](figures/fig6_physical_origin_constraints.png)

The layers share one mass axis. From the back: reconstructed Drell-Yan and multijet simulation, shapes only (teal); simulated generator-to-detector migration, with pairs that moved more than 8 bins in red; the G2 counts and their smooth fit; and the residual. The violet lattice is **conceptual**. It repeats the frozen wave to stand for a WCT mechanism, and no published equation connects it to the layers behind.

**CMS panel.** A wave shared by all files and a detector distortion of the same shape add, so the data fix only their sum, 0.897 ± 0.042. A distortion of 9.02% could replace the whole G2 wave.

**LHCb panel.** The signal wave implied by the same data depends on the signal purity and on how the background changes between sideband and window. Neither is measured here, and the three purities are assumed.

An independent test must pick one point on each of these lines. That takes calibrated trigger and muon efficiencies, absolute background rates, and a measured sideband transfer.
