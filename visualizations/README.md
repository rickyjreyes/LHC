# Log-periodic structure in CMS and LHCb muon pairs: six figures

These figures show what the archived analyses in this repository and in [wct-cms](https://github.com/rickyjreyes/wct-cms) found, including what failed. They add no new search and no new significance.

**In short.** A wave in log mass repeats across four CMS files if the background is a degree-7 polynomial. More flexible backgrounds that fit better absorb it. The same frequency does not transfer to LHCb: the frozen prediction gets zero amplitude, and sidebands without signal respond as strongly as the signal. The data do not settle whether the CMS wave is physical.

|Figure|Shows|
|---|---|
|[![1](figures/fig1_spectra_and_residuals.png)](figures/fig1_spectra_and_residuals.png)|**1. The fold.** Every event as a thread, stacked by the frozen ratio. CMS rises at the crest, LHCb does not|
|[![2](figures/fig2_log_phase_geometry.png)](figures/fig2_log_phase_geometry.png)|**2. The spiral.** Equal ratios as turns, how unequal the turns are, and why no turn count is whole|
|[![3](figures/fig3_frozen_harmonic_validation.png)](figures/fig3_frozen_harmonic_validation.png)|**3. Freezing the wave.** The logarithm, the four CMS scans, and the CMS and LHCb phases|
|[![4](figures/fig4_background_identifiability.png)](figures/fig4_background_identifiability.png)|**4. The background.** The score collapses as the background gains freedom|
|[![5](figures/fig5_lhcb_controls_and_failed_transfer.png)](figures/fig5_lhcb_controls_and_failed_transfer.png)|**5. LHCb controls.** Signal, sidebands, vetoes and the control that responds most|
|[![6](figures/fig6_physical_origin_constraints.png)](figures/fig6_physical_origin_constraints.png)|**6. Physical origin.** Simulation, detector, and what an independent test must settle|

Each figure is a PNG 3840 pixels wide, a PDF and an SVG in [figures/](figures). Text, axes and curves are vector in the PDF and SVG. The threads behind them are an embedded image.

* [CAPTIONS.md](CAPTIONS.md): scientific captions
* [EVIDENCE.md](EVIDENCE.md): what is measured, conditional, a negative control, or hypothetical
* [PROVENANCE.md](PROVENANCE.md): commits, checksums, equations, frozen parameters, statistical references
* [CHECK.md](CHECK.md): regenerated numbers against archived ones
* [derived/](derived): the plotted numbers as CSV

## Regenerate

Run everything from this folder. Tested with Python 3.13.

```bash
pip install -r requirements.txt
```

Inputs are read from pinned commits. This repository supplies the LHCb files. The CMS files come from a local wct-cms clone if `ATLAS_CMS` points to one, and otherwise from GitHub. The LHC pull-request commits must be fetched or are downloaded the same way.

Draw all six figures (about a minute), or one at a time with `python draw.py 3`:

```bash
python draw.py
```

Check every number against the archived results:

```bash
python check.py
```

Draw again and compare the pixels with the stored figures:

```bash
python draw.py --verify
```

Rewrite the CSV tables:

```bash
python derive.py
```

## Files

|Path|Role|
|---|---|
|[atlas/inputs.py](atlas/inputs.py)|Reads pinned files and refuses a changed checksum|
|[atlas/science.py](atlas/science.py)|Every plotted number|
|[atlas/figures.py](atlas/figures.py)|The six layouts|
|[atlas/light.py](atlas/light.py), [atlas/page.py](atlas/page.py), [atlas/palette.py](atlas/palette.py)|Threads of light, type and file formats, colours|
|[draw.py](draw.py), [derive.py](derive.py), [check.py](check.py)|Figures, tables and the regeneration check|
