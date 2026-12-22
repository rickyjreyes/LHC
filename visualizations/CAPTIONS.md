# Captions

Every wave is $A\cos(kx-\varphi)$ in a logarithmic coordinate. CMS residuals are in units of $\sqrt{B}$. "File" means the first 100,000 entries of one CMS Run 2 data file. No figure shows a global discovery significance.

## 1. Fold the spectrum by one ratio and a wave appears. It needs a stiff background

![Figure 1](figures/fig1_spectra_and_residuals.png)

**Left.** The strip holds all 139,710 opposite-sign CMS muon pairs from 2 to 120 GeV. The 74,966 pairs outside the J/ψ, ψ(2S), Υ and Z windows continue as threads. The axis is cut every factor 2.4456 and the pieces are stacked. Gold threads fall within a quarter turn of the frozen crest, blue threads in the other half. The crest half holds 44,428 pairs where the degree-7 background expects 41,717.

**Right.** The 14,962 LHCb signal-window candidates, folded the same way with the phase carried over from CMS. The predicted crest half holds 7,189 where the degree-6 background expects 7,387, so the prediction fails.

**Bottom.** What is left after the fold. The part of the CMS remainder that follows the frozen wave is 12.5% with a degree-7 background, and about 1% or less in size with a degree-12 polynomial or a 16-term spline. The frequency was chosen on one of these four files, so some excess at the crest is built in.

## 2. A wave in log mass is a spiral: one turn, one multiplication

![Figure 2](figures/fig2_log_phase_geometry.png)

Angle is $kx$ and radius is the square root of mass. One turn multiplies CMS mass by 2.4456 and LHCb q² by 5.981. Because $q^2=m^2$, the LHCb frequency is half the CMS one by algebra. It is not a second measurement.

Each filament is one event, and its length is the local density over the smooth background. On CMS the crests lie on one ray, at 2.37, 5.79, 14.2, 34.6 and 84.7 GeV. The last falls inside the excluded Z window. On LHCb the carried-over phase (orange) gets zero amplitude, and the best free phase points elsewhere.

**Turn by turn.** A log-periodic wave of constant relative size would give every turn the same amplitude. The CMS turns give 7%, 4%, 7%, 11% and 44%. The last turn surrounds the Z window. These are descriptive fits made for this figure, about phases already chosen on the same data.

The data cover 4.58, 2.93 and 2.67 turns, none of them whole.

## 3. A logarithm turns equal ratios into equal steps, and lets a wave be frozen

![Figure 3](figures/fig3_frozen_harmonic_validation.png)

**Top.** All 38,917 pairs of file G2 as rays, reflected by $\ln m$. Crests that spread out in mass become an even ladder. The columns show the counts with the degree-7 background, the frozen wave, and the residual. The largest residuals sit beside the excluded Z window.

**Bottom left.** H1 selected $k=7.0258$ from 1,000 frequencies, after an earlier scan had stopped at its boundary. H2 and G1 kept $k$ and left phase and amplitude free. The mean of their two phases was frozen before G2, where only a positive amplitude remained: $A=0.971$, $\Delta\chi^2=126.28$. In a free scan H2, G1 and G2 each prefer another frequency (6.56, 7.41 and 7.33) with a higher score.

**Bottom middle.** The four CMS phases agree, given the same degree-7 background. The historical G2 value is 126.2832399542 and the audit rerun gives 126.275001. PR 18 traced the gap to CPU instruction selection.

**Bottom right.** LHCb separately, at fixed frequency. The best phase rotates with the degree of the background, and at degree 6 the two run groups differ by 51°. The frozen CMS phase gets zero amplitude, $p=1$. The two experiments are not combined.

## 4. The data never change. What counts as background does

![Figure 4](figures/fig4_background_identifiability.png)

**Landscape.** The free-phase score of file G2 at every frequency after the background is refitted with polynomials of degree 5 to 20. From degree 7 to 8 the best score up to $k=40$ falls from 182 to 55. These are first-order refits. The degree-7 curtain differs from the scan in figure 3 because here the background and the wave are fitted together.

**Left.** Share of the information $I=s^\top(\mathbb 1-XX^+)s$ about the frozen wave that survives: 73% at degree 7, 22% at degree 12, and 0.8% for a 16-term spline.

**Middle.** All 52 audited backgrounds. The models that fit G2 best leave a score near zero.

**Right.** Amplitudes recovered from 12,000 simulated spectra. If the true background is a degree-7 polynomial, no trial in 1,000 reaches the observed 0.971. For the three flexible backgrounds 673, 811 and 393 in 1,000 do, with no wave added. Those three were fitted to G2 and may already contain a wave-like shape.

The historical score therefore holds only if the background is as stiff as assumed. This neither confirms nor excludes a real wave.

## 5. The sidebands lean like the signal, so the transfer cannot be identified

![Figure 5](figures/fig5_lhcb_controls_and_failed_transfer.png)

Counts, divided by a degree-6 smooth curve, are wound around a cylinder in $\ln q^2$. The dashed helix is the smooth background. A wave at the frozen frequency pushes every turn to the same side, and the floor shows all turns stacked.

The signal window leans (amplitude 0.18), and so do the lower and upper B-mass sidebands (0.28 and 0.14) in nearly the same direction. The signal fraction of all candidates shows almost nothing (0.028, $T=1.41$, $p=0.49$).

The largest response is the control, lower against upper sideband, which contains no signal ($T=116.8$). The signal comparison moves from $T=0.001$ to 28.7 when the background goes from degree 4 to 8. PR 12 therefore reports `TRANSFER_NOT_IDENTIFIABLE`, and the high scores here are not confirmations.

**Bottom right.** The number of turns on the retained range runs from 2.51 to 2.76 as the vetoes change.

## 6. Between a residual and a physical origin stand the detector and the background

![Figure 6](figures/fig6_physical_origin_constraints.png)

**Threads.** 4,097 simulated muon pairs from true mass to measured mass. Smearing of this size keeps 98.7% of a wave, so it neither creates nor hides one.

**Shapes.** Reconstructed Drell-Yan and multijet simulation above, G2 counts below. Every sample has its own scale, because matched cross sections and heavy-flavour rates are missing.

**CMS panel.** A wave shared by all files and a detector distortion of the same shape add, so the data fix only their sum, 0.897 ± 0.042. A distortion of 9.02% could replace the whole G2 wave.

**LHCb panel.** The signal wave implied by the same data depends on the signal purity and on how the background changes between sideband and window. Neither is measured here, and the three purities are assumed.

**Bottom.** The G2 residual with the frozen wave. The dashed part is an extrapolation to masses that were not analysed or examined, with crests at 207 and 506 GeV. It is a possible test, not a result. The violet box is **hypothetical**: the reviewed WCT equations supply no length, boundary phase or mode number.
