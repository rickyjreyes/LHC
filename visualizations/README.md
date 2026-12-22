# Log-periodic structure in CMS and LHCb muon pairs: six figures

These figures show what the archived analyses in this repository and in [wct-cms](https://github.com/rickyjreyes/wct-cms) found, including what failed. They add no new search and no new significance.

**In short.** A wave in log mass repeats across four CMS files if the background is a degree-7 polynomial. More flexible backgrounds that fit better absorb it. The same frequency does not transfer to LHCb: the frozen prediction gets zero amplitude, and sidebands without signal respond as strongly as the signal. The data do not settle whether the CMS wave is physical.

|Figure|Shows|
|---|---|
|[![1](figures/fig1_spectra_and_residuals.png)](figures/fig1_spectra_and_residuals.png)|**1. Spectra and residuals.** Every pair, the excluded windows, and the residual that a smooth fit leaves|
|[![2](figures/fig2_log_phase_geometry.png)](figures/fig2_log_phase_geometry.png)|**2. Log phase geometry.** Equal ratios as turns of a spiral, and why no turn count is whole|
|[![3](figures/fig3_frozen_harmonic_validation.png)](figures/fig3_frozen_harmonic_validation.png)|**3. Freezing the wave.** Frequency, then phase, then only an amplitude; the LHCb phase shown apart|
|[![4](figures/fig4_background_identifiability.png)](figures/fig4_background_identifiability.png)|**4. Background identifiability.** The wave sinks into the background space as it gains freedom|
|[![5](figures/fig5_lhcb_controls_and_failed_transfer.png)](figures/fig5_lhcb_controls_and_failed_transfer.png)|**5. LHCb controls.** Signal, sidebands, vetoes and the control that responds most|
|[![6](figures/fig6_physical_origin_constraints.png)](figures/fig6_physical_origin_constraints.png)|**6. Physical origin.** Simulation, detector, fit and the constraints still missing|

Each figure is a 3840 × 2400 PNG, a PDF and an SVG in [figures/](figures). Text, axes and 2D panels are vector in the PDF and SVG. The 3D plate behind them is a rendered image in all three formats.

* [CAPTIONS.md](CAPTIONS.md): scientific captions
* [EVIDENCE.md](EVIDENCE.md): what is measured, conditional, a negative control, or hypothetical
* [PROVENANCE.md](PROVENANCE.md): commits, checksums, equations, frozen parameters, statistical references
* [CHECK.md](CHECK.md): regenerated numbers against archived ones
* [derived/](derived): the plotted numbers as CSV

## Regenerate

Run everything from this folder. The 3D step needs Python 3.13, because Blender's Python package requires it. The other steps also run without Blender.

```bash
pip install -r requirements.txt
```

Inputs are read from pinned commits. This repository supplies the LHCb files. The CMS files come from a local wct-cms clone if `ATLAS_CMS` points to one, and otherwise from GitHub. The LHC pull-request commits must be fetched or are downloaded the same way.

Check every number (seconds):

```bash
python check.py
```

Rewrite the CSV tables:

```bash
python derive.py
```

Redraw the labels, axes and 2D panels over the stored 3D plates (about a minute):

```bash
python compose.py
```

Render the 3D plates again (about 45 minutes on 4 cores), or one at a time with `python render.py 3`:

```bash
python render.py
```

Rebuild the 3D geometry without rendering and compare it with the stored plates:

```bash
python render.py --anchors
```

A new render can differ from the stored plate in single pixels, because the path tracer and denoiser depend on the processor. The geometry and all numbers do not.

## Files

|Path|Role|
|---|---|
|[atlas/inputs.py](atlas/inputs.py)|Reads pinned files and refuses a changed checksum|
|[atlas/science.py](atlas/science.py)|Every plotted number|
|[atlas/scenes.py](atlas/scenes.py), [atlas/studio.py](atlas/studio.py)|3D geometry, materials, light|
|[render.py](render.py), [compose.py](compose.py)|3D plates, then the vector layer|
|[derive.py](derive.py), [check.py](check.py)|Tables and the regeneration check|
|[plates/](plates)|Rendered plates and the page positions of labelled points|
