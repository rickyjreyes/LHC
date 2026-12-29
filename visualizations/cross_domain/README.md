# Four spectra, one law, no common cause yet: six figures

Six rendered figures on the log-periodic structure reported in CMS muon pairs, LHCb rare decays, Fe II lines (NIST) and black-hole mergers (GWTC). They add no search and no new significance claim. Every surface, curve and height is measured data, an archived statistic, or a formula. Only light, material and camera are artistic. No generated imagery is used.

**In short**

* CMS repeats: 12 of 12 new files show the frozen wave at 8.6–12.1σ. That holds only over the original degree-7 background. More flexible backgrounds absorb it.
* LHCb and CMS rare decays: the 3.94σ result disappears (gain 3.2, p = 0.20) once LHCb's own published resonances are included.
* Mergers: the frozen wave passed one new test, GWTC-6, at p = 0.0084 (about 2.4σ).
* Fe II: no smooth random list in 20 million reaches the observed score, but 5.6% of clustered lists do.
* The frequencies and ratios differ. The law k = 2πn / ln R is exact, holds for any two scales, and does not say which ratio nature uses.

|Figure|What it shows|
|---|---|
|[![1](figures/fig1_cms_recurrence.png)](figures/fig1_cms_recurrence.png)|**1. CMS recurrence.** Sixteen files as sixteen slabs. In front, the 12 new files again with backgrounds of degree 8 to 16|
|[![2](figures/fig2_lhcb_resonances.png)](figures/fig2_lhcb_resonances.png)|**2. LHCb and the resonances.** A wave is an even helix. The resonances coil only at their own masses|
|[![3](figures/fig3_four_shells.png)](figures/fig3_four_shells.png)|**3. Four ratios.** Each spectrum wound into a shell that grows by its own ratio per turn|
|[![4](figures/fig4_geometry_to_scale.png)](figures/fig4_geometry_to_scale.png)|**4. Geometry to scale.** Two knots, their potential, their lowest mode, and the ratio that survives any change of size|
|[![5](figures/fig5_nulls.png)](figures/fig5_nulls.png)|**5. Alternative nulls.** The observed score as one plane through 13 distributions made without a wave|
|[![6](figures/fig6_one_law.png)](figures/fig6_one_law.png)|**6. One law.** The surface k = 2πn / ln R, the measured frequencies as level lines, and the candidate ratios as rings|

Each figure is a PNG 3840 pixels wide and a PDF with vector type over the rendered image. The scene in figure 4 was rendered at 3840 pixels, the other five at 3072 and enlarged.

## What is established, observed and open

|Status|Content|
|---|---|
|Mathematics, checked here|k = 2πn / ln R. H = −∂²/∂s² + ⅔(κ² + τ²) on a closed curve, E = ħc√λ, and λ → λ/a² when the curve is scaled by a. Lowest √λ of the (2,3) and (3,4) torus knots at length 2π: 2.365736 and 3.042501, so k₁ = 24.973855|
|Observed, conditional on a background or null|CMS k = 7.0258, mergers k = 9.70, Fe II k = 31.33|
|Frozen predictions|CMS to 12 new CMS files: passed over the degree-7 background. Mergers to GWTC-6: passed. CMS to LHCb: zero amplitude. Fe II at √(3/2), k = 30.99: failed, p = 0.29. GWTC-7: frozen, no result yet|
|Proposed|That a physical state is one of these curves. No rule assigning a curve to a particle, atom or merger has been derived. √6 and 2η were matched after the frequencies were known|

Passing a mathematical check says nothing about whether the physical assignment is right.

## Notes on each figure

**1.** Height is (count − background) / √background, smoothed with a Gaussian of 3 bins, clipped at 6.2 for display. Back to front: H1, H2, G1, G2, then H00–H05 and G00–G05, then the mean of the 12 new files at degrees 8, 9, 10, 11, 12, 14 and 16. Gaps are the mass windows the analysis leaves out, so part of the last crest, 85 GeV, falls in the Z window. The bars give the mean fitted amplitude in the same units. In wct-cms, a control without any mass structure reproduces the residual, which points to thresholds and kinematics seen through a rigid background.

**2.** The coral curve is the complex contribution of ψ(3770), ψ(4040), ψ(4160) and ψ(4415), from LHCb's published amplitudes and phases (solution "−−"). J/ψ and ψ(2S) are left out of the 3D curve because they are far larger and their region is vetoed. The lower left curve includes all states. Points are 48 bins from four channels, while the coral line is for B⁺ → K⁺μμ. The published 3.94σ is the one-sided value of the recorded p = 4×10⁻⁵ for a frequency of 6.857 chosen after a look at earlier data. 21% of scanned frequencies do better, as the right panel shows. The other published solutions give gains of 2.0–3.8 and p = 0.15–0.36.

**3.** Shell growth per turn is exp(2π/k), and neighbouring turns touch. Ribs are observed / expected − 1, stretched for each shell to its own 95th percentile. The merger ribs are also down-weighted where few events are expected, so the shells cannot be compared in rib size. LHCb is drawn at k = 3.513 in ln q², which is the CMS frequency restated for a squared mass, not a frequency found in LHCb.

**4.** Tube colour is √(κ² + τ²). The orange peaks are torsion (τ up to 16.0 and 9.8, with κ at its smallest). The glow has radius rising linearly with the squared lowest mode. Bars are Frenet normals. The central coil is one cycle of k ln E between the two energies. It is an illustration of the formula, not a third curve in the theory.

**5.** The horizontal axis is the wave score divided by the observed one, cut off below −2 and above 2. Heights are scaled to each curtain's peak. The two LHCb curtains (20,000 toys each) were made for this figure. The three "structured" merger curtains were resampled with 100,000 catalogs, giving 3.3%, 0.30% and 0.31%. The figure prints the archived values, 3.2%, 0.30% and 0.44%, from 10,000 catalogs. For Fe II, the clustered model is the one that passes all 33 adequacy checks. The smooth one passes 5 of 33.

**6.** All rings assume one winding, n = 1. √(3/2) was frozen and failed. √(5/2) and the quark-pair spacing were computed without the CMS frequency and missed it.

## Sources

The exact PDF of *Scale–Winding Geometry of Physical Spectra* is not in the four repositories, so it was not read. The equations are taken as the repositories restate them, and from the companion *WCT: Spectral Scale Invariance from Elementary Particles to the Cosmos* (Zenodo record 25682647). Please compare figure 4 with the manuscript before using it there.

|Repository|Commit|
|---|---|
|LHC|`9f73d273e91c8fca0d9b1fb3e554bddb027982d7`|
|wct-cms|`5853cfc778185368e87414f2a682af89ee0d9fda` ([PR 20](https://github.com/rickyjreyes/wct-cms/pull/20)), `43397710bcc4bdda034d08c40dbbd8f7dde46eaf` ([PR 18](https://github.com/rickyjreyes/wct-cms/pull/18))|
|NIST|`502e3ea29d0d52e343e840cdbadf97958c2d8a4f`|
|GWTC|`9b6581ee5ddc3674f77bfa692941c5b0159ec586`|

`data.py` recomputes 38 archived numbers from these commits and records whether each agrees. All 38 do, see [derived/receipts.json](derived/receipts.json). Counts for two Fe II nulls differ by 1 and 11 because the archived histogram has bins of 0.25.

## Regenerate

```bash
export CROSS_CMS=/path/to/wct-cms CROSS_NIST=/path/to/nist CROSS_GWTC=/path/to/gwtc
python3 data.py                       # numbers, about 10 s
for i in 1 2 3 4 5 6; do blender-python scenes.py $i .8 64; done   # figure 4 at scale 1; 5–20 min each on 4 cores
python3 compose.py                    # type and panels
```

`blender-python` is any Python 3.11 with `bpy` 4.5. The other scripts need [requirements.txt](requirements.txt).
