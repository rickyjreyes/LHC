# Regeneration check

178 of 178 checks pass. Written by `python check.py`.

Sources are the keys of [inputs.lock.json](inputs.lock.json), which gives repository, commit, path and SHA256.

## Frozen constants

|Check|Regenerated|Archived|Tolerance|Source|Result|
|---|---:|---:|---:|---|---|
|CMS frequency|7.025825826|7.025825826|0|g2_record|pass|
|CMS phase|-0.2313916853|-0.2313916853|0|g2_record|pass|
|historical G2 score|126.28324|126.28324|5e-11|g2_record|pass|
|LHCb frequency is half the CMS one|3.512912913|3.512912913|1e-15|algebra, q² = m²|pass|
|transferred LHCb phase|0.1889538223|0.1889538223|0|lhcb_locked|pass|
|CMS repeat ratio|2.445619519|2.445619519|1e-12|exp(2π/k)|pass|
|LHCb repeat ratio is the CMS one squared|5.981054833|5.981054833|1e-12|algebra|pass|

## CMS spectra and fits

|Check|Regenerated|Archived|Tolerance|Source|Result|
|---|---:|---:|---:|---|---|
|H1: pairs drawn on the sheet, largest bin difference|0|0|0|H1_spectrum|pass|
|H1: score at the frozen frequency|75.7611713|75.7611713|1e-08|H1_summary|pass|
|H1: amplitude|0.7542569184|0.7542569184|1e-10|H1_summary|pass|
|H1: phase|-0.1889573634|-0.1889573634|1e-10|H1_summary|pass|
|H2: pairs drawn on the sheet, largest bin difference|0|0|0|H2_spectrum|pass|
|H2: score at the frozen frequency|118.9411968|118.9411968|1e-08|H2_summary|pass|
|H2: amplitude|0.9368149217|0.9368149217|1e-10|H2_summary|pass|
|H2: phase|-0.3060043141|-0.3060043141|1e-10|H2_summary|pass|
|G1: pairs drawn on the sheet, largest bin difference|0|0|0|G1_spectrum|pass|
|G1: score at the frozen frequency|115.8807442|115.8807442|1e-08|G1_summary|pass|
|G1: amplitude|0.9348331978|0.9348331978|1e-10|G1_summary|pass|
|G1: phase|-0.1568030274|-0.1568030274|1e-10|G1_summary|pass|
|G2: pairs drawn on the sheet, largest bin difference|0|0|0|G2_spectrum|pass|
|G2: score at the frozen frequency|129.0210089|129.0210089|1e-08|G2_summary|pass|
|G2: amplitude|0.9901844674|0.9901844674|1e-10|G2_summary|pass|
|G2: phase|-0.0937183207|-0.0937183207|1e-10|G2_summary|pass|
|H1 scan, largest difference over 1,000 frequencies|2.371436381e-13|0|1e-09|h1_scan|pass|
|H1 scan, frequency of the maximum|7.025825826|7.025825826|0|h1_scan|pass|
|G2 locked amplitude, audit rerun|0.9708301027|0.9708301027|1e-10|g2_locked|pass|
|G2 locked score, audit rerun|126.2750007|126.2750007|1e-08|g2_locked|pass|
|G2 locked score, against the historical record|126.2750007|126.28324|0.0083|g2_record; known replay difference|pass|
|H1: frequency of its own best score|7.025825826|7.025825826|0|H1_summary|pass|
|H1: its own best score|75.7611713|75.7611713|1e-08|H1_summary|pass|
|H2: frequency of its own best score|6.563963964|6.563963964|0|H2_summary|pass|
|H2: its own best score|128.5604205|128.5604205|1e-08|H2_summary|pass|
|G1: frequency of its own best score|7.410710711|7.410710711|0|G1_summary|pass|
|G1: its own best score|144.1265874|144.1265874|1e-08|G1_summary|pass|
|G2: frequency of its own best score|7.333733734|7.333733734|0|G2_summary|pass|
|G2: its own best score|155.3995105|155.3995105|1e-08|G2_summary|pass|
|threads in the four files|139710|139710|0|masses against spectra|pass|
|folded halves add up to the retained pairs|74966|74966|0|spectra|pass|
|retained pairs|74966|74966|0|spectra|pass|
|folding keeps the expected total|75274.76526|75274.76526|1e-06|spectra|pass|
|bin width in ln m|0.01169812732|0.01169812732|1e-12|G2_spectrum|pass|

## Background identifiability

|Check|Regenerated|Archived|Tolerance|Source|Result|
|---|---:|---:|---:|---|---|
|D7: information left|0.7282406131|0.7282406131|1e-08|pr18_projection|pass|
|D7: amplitude|0.9248222313|0.9248222313|1e-06|pr18_projection|pass|
|D7: standard error|0.1012388251|0.1012388251|1e-06|pr18_projection|pass|
|D12: information left|0.2166469236|0.2166469236|1e-08|pr18_projection|pass|
|D12: amplitude|-0.5383881317|-0.5383881317|1e-06|pr18_projection|pass|
|D12: standard error|0.1856129533|0.1856129533|1e-06|pr18_projection|pass|
|S16: information left|0.008205234375|0.008205234375|1e-08|pr18_projection|pass|
|S16: amplitude|1.921156058|1.921156058|1e-06|pr18_projection|pass|
|S16: standard error|0.9537598778|0.9537598778|1e-06|pr18_projection|pass|
|pseudo-spectra drawn|12000|12000|0|pr18_blind|pass|
|cheb_d7, injected 0: mean amplitude of the evaluation half|-0.002042800286|-0.002042800286|1e-10|pr18_recovery|pass|
|cheb_d7, injected 0.5: mean amplitude of the evaluation half|0.4349110001|0.4349110001|1e-10|pr18_recovery|pass|
|cheb_d7, injected 1: mean amplitude of the evaluation half|0.8591633517|0.8591633517|1e-10|pr18_recovery|pass|
|spline_s1, injected 0: mean amplitude of the evaluation half|1.012065138|1.012065138|1e-10|pr18_recovery|pass|
|spline_s1, injected 0.5: mean amplitude of the evaluation half|1.410902153|1.410902153|1e-10|pr18_recovery|pass|
|spline_s1, injected 1: mean amplitude of the evaluation half|1.845017644|1.845017644|1e-10|pr18_recovery|pass|
|pois_poly12, injected 0: mean amplitude of the evaluation half|1.041585147|1.041585147|1e-10|pr18_recovery|pass|
|pois_poly12, injected 0.5: mean amplitude of the evaluation half|1.458153046|1.458153046|1e-10|pr18_recovery|pass|
|pois_poly12, injected 1: mean amplitude of the evaluation half|1.8873912|1.8873912|1e-10|pr18_recovery|pass|
|pspline_16_0.1, injected 0: mean amplitude of the evaluation half|0.9529553013|0.9529553013|1e-10|pr18_recovery|pass|
|pspline_16_0.1, injected 0.5: mean amplitude of the evaluation half|1.367646396|1.367646396|1e-10|pr18_recovery|pass|
|pspline_16_0.1, injected 1: mean amplitude of the evaluation half|1.782116851|1.782116851|1e-10|pr18_recovery|pass|
|cheb_d7: trials at or above the observed amplitude|0|0|0|pr18_tails|pass|
|spline_s1: trials at or above the observed amplitude|673|673|0|pr18_tails|pass|
|pois_poly12: trials at or above the observed amplitude|811|811|0|pr18_tails|pass|
|pspline_16_0.1: trials at or above the observed amplitude|393|393|0|pr18_tails|pass|
|background models drawn|52|52|0|cms_backgrounds|pass|
|degree-7 row equals the audit rerun|126.2750007|126.2750007|0.001|cms_backgrounds|pass|

## LHCb fits, controls and vetoes

|Check|Regenerated|Archived|Tolerance|Source|Result|
|---|---:|---:|---:|---|---|
|retained q² bins|216|216|0|lhcb_bins|pass|
|window: candidates|14962|14962|0|lhcb_bins|pass|
|lower: candidates|27660|27660|0|lhcb_bins|pass|
|upper: candidates|24774|24774|0|lhcb_bins|pass|
|degree 4, window: amplitude|0.1623273788|0.1623273788|1e-05|pr13_diagnostics|pass|
|degree 4, window: phase|-2.85705036|-2.85705036|1e-05|pr13_diagnostics|pass|
|degree 4, window: T|130.8885224|130.8885224|0.0001|pr13_diagnostics|pass|
|degree 4, lower: amplitude|0.2692383001|0.2692383001|1e-05|pr13_diagnostics|pass|
|degree 4, lower: phase|-2.694418052|-2.694418052|1e-05|pr13_diagnostics|pass|
|degree 4, lower: T|643.7501348|643.7501348|0.0001|pr13_diagnostics|pass|
|degree 4, upper: amplitude|0.10576889|0.10576889|1e-05|pr13_diagnostics|pass|
|degree 4, upper: phase|3.019734847|3.019734847|1e-05|pr13_diagnostics|pass|
|degree 4, upper: T|85.10874905|85.10874905|0.0001|pr13_diagnostics|pass|
|degree 4, window_vs_pool: amplitude|0.0005671928168|0.0005671928168|1e-05|pr13_diagnostics|pass|
|degree 4, window_vs_pool: phase|0.4333966756|0.4333966756|1e-05|pr13_diagnostics|pass|
|degree 4, window_vs_pool: T|0.00126151173|0.00126151173|0.0001|pr13_diagnostics|pass|
|degree 4, lower_vs_upper: amplitude|0.2446884473|0.2446884473|1e-05|pr13_diagnostics|pass|
|degree 4, lower_vs_upper: phase|-2.450639795|-2.450639795|1e-05|pr13_diagnostics|pass|
|degree 4, lower_vs_upper: T|252.4786384|252.4786384|0.0001|pr13_diagnostics|pass|
|degree 6, window: amplitude|0.1816626922|0.1816626922|1e-05|pr13_diagnostics|pass|
|degree 6, window: phase|2.00712388|2.00712388|1e-05|pr13_diagnostics|pass|
|degree 6, window: T|116.9553112|116.9553112|0.0001|pr13_diagnostics|pass|
|degree 6, lower: amplitude|0.2795544365|0.2795544365|1e-05|pr13_diagnostics|pass|
|degree 6, lower: phase|2.125914024|2.125914024|1e-05|pr13_diagnostics|pass|
|degree 6, lower: T|518.7362801|518.7362801|0.0001|pr13_diagnostics|pass|
|degree 6, upper: amplitude|0.1356387589|0.1356387589|1e-05|pr13_diagnostics|pass|
|degree 6, upper: phase|1.81248571|1.81248571|1e-05|pr13_diagnostics|pass|
|degree 6, upper: T|93.75888867|93.75888867|0.0001|pr13_diagnostics|pass|
|degree 6, window_vs_pool: amplitude|0.02778952339|0.02778952339|1e-05|pr13_diagnostics|pass|
|degree 6, window_vs_pool: phase|1.252858631|1.252858631|1e-05|pr13_diagnostics|pass|
|degree 6, window_vs_pool: T|1.414778124|1.414778124|0.0001|pr13_diagnostics|pass|
|degree 6, lower_vs_upper: amplitude|0.1920489403|0.1920489403|1e-05|pr13_diagnostics|pass|
|degree 6, lower_vs_upper: phase|2.248002668|2.248002668|1e-05|pr13_diagnostics|pass|
|degree 6, lower_vs_upper: T|116.7921501|116.7921501|0.0001|pr13_diagnostics|pass|
|degree 8, window: amplitude|0.08935441578|0.08935441578|1e-05|pr13_diagnostics|pass|
|degree 8, window: phase|-0.1852254162|-0.1852254161|1e-05|pr13_diagnostics|pass|
|degree 8, window: T|8.340926182|8.340926182|0.0001|pr13_diagnostics|pass|
|degree 8, lower: amplitude|0.1176164416|0.1176164416|1e-05|pr13_diagnostics|pass|
|degree 8, lower: phase|0.3715857584|0.3715857584|1e-05|pr13_diagnostics|pass|
|degree 8, lower: T|21.0335281|21.0335281|0.0001|pr13_diagnostics|pass|
|degree 8, upper: amplitude|0.1808893714|0.1808893714|1e-05|pr13_diagnostics|pass|
|degree 8, upper: phase|1.434677636|1.434677636|1e-05|pr13_diagnostics|pass|
|degree 8, upper: T|19.25681102|19.25681102|0.0001|pr13_diagnostics|pass|
|degree 8, window_vs_pool: amplitude|0.2757139966|0.2757139966|1e-05|pr13_diagnostics|pass|
|degree 8, window_vs_pool: phase|-1.222038883|-1.222038883|1e-05|pr13_diagnostics|pass|
|degree 8, window_vs_pool: T|28.65391972|28.65391972|0.0001|pr13_diagnostics|pass|
|degree 8, lower_vs_upper: amplitude|0.2961173244|0.2961173244|1e-05|pr13_diagnostics|pass|
|degree 8, lower_vs_upper: phase|-1.031909354|-1.031909354|1e-05|pr13_diagnostics|pass|
|degree 8, lower_vs_upper: T|34.54570899|34.54570899|0.0001|pr13_diagnostics|pass|
|PR 12 pooled4: T|0.00126151173|0.00126151173|0.0001|pr12_results|pass|
|PR 12 pooled4: p from its count of exceedances|0.99930007|0.99930007|1e-12|pr12_results|pass|
|PR 12 pooled6: T|1.414778124|1.414778124|0.0001|pr12_results|pass|
|PR 12 pooled6: p from its count of exceedances|0.4925507449|0.4925507449|1e-12|pr12_results|pass|
|PR 12 pooled8: T|28.65391972|28.65391972|0.0001|pr12_results|pass|
|PR 12 pooled8: p from its count of exceedances|9.9990001e-05|9.9990001e-05|1e-12|pr12_results|pass|
|PR 12 low6: T|60.38443495|60.38443495|0.0001|pr12_results|pass|
|PR 12 low6: p from its count of exceedances|9.9990001e-05|9.9990001e-05|1e-12|pr12_results|pass|
|PR 12 high6: T|9.50040141|9.50040141|0.0001|pr12_results|pass|
|PR 12 high6: p from its count of exceedances|0.009699030097|0.009699030097|1e-12|pr12_results|pass|
|PR 12 control6: T|116.7921501|116.7921501|0.0001|pr12_results|pass|
|PR 12 control6: p from its count of exceedances|9.9990001e-05|9.9990001e-05|1e-12|pr12_results|pass|
|tight: retained length in ln q²|4.931918185|4.931918185|1e-09|lhcb_veto|pass|
|baseline_wide: retained length in ln q²|4.780150336|4.780150336|1e-09|lhcb_veto|pass|
|wider: retained length in ln q²|4.633862912|4.633862912|1e-09|lhcb_veto|pass|
|very_wide: retained length in ln q²|4.48488402|4.48488402|1e-09|lhcb_veto|pass|
|shift_low: retained length in ln q²|4.770941397|4.770941397|1e-09|lhcb_veto|pass|
|shift_high: retained length in ln q²|4.788998948|4.788998948|1e-09|lhcb_veto|pass|
|transfer with frequency, phase and sign fixed: amplitude|0|0|0|lhcb_locked|pass|

## Detector and origin

|Check|Regenerated|Archived|Tolerance|Source|Result|
|---|---:|---:|---:|---|---|
|joint CMS amplitude|0.8969410313|0.897|0.0005|pr19_joint|pass|
|its conditional error|0.04233646903|0.042|0.0005|pr19_joint|pass|
|smallest distortion that replaces the G2 wave|0.09024875249|0.09024875249|1e-08|pr19_bounds|pass|
|a free shared detector error leaves the wave unidentified||||pr19_joint|pass|
|wave kept after simulated smearing (this package)|0.9871203572|0.987|0.0005|pr19_migration|pass|

## Published files

|Check|Regenerated|Archived|Tolerance|Source|Result|
|---|---:|---:|---:|---|---|
|derived/fig1_cms_residuals.csv regenerates|||||pass|
|derived/fig1_lhcb_residuals.csv regenerates|||||pass|
|derived/fig1_background_freedom.csv regenerates|||||pass|
|derived/fig1_cms_fold.csv regenerates|||||pass|
|derived/fig1_halves.csv regenerates|||||pass|
|derived/fig2_crests.csv regenerates|||||pass|
|derived/fig2_fig5_turns.csv regenerates|||||pass|
|derived/fig2_turns.csv regenerates|||||pass|
|derived/fig3_scans.csv regenerates|||||pass|
|derived/fig3_h1_scan.csv regenerates|||||pass|
|derived/fig3_chain.csv regenerates|||||pass|
|derived/fig3_lhcb_phase_by_degree.csv regenerates|||||pass|
|derived/fig4_projection.csv regenerates|||||pass|
|derived/fig4_landscape.csv regenerates|||||pass|
|derived/fig4_backgrounds.csv regenerates|||||pass|
|derived/fig4_trials.csv regenerates|||||pass|
|derived/fig5_fits.csv regenerates|||||pass|
|derived/fig5_beads.csv regenerates|||||pass|
|derived/fig5_tests.csv regenerates|||||pass|
|derived/fig6_joint.csv regenerates|||||pass|
|derived/fig6_crests_outside_range.csv regenerates|||||pass|
|derived/fig6_mixture.csv regenerates|||||pass|
|fig1_spectra_and_residuals.png is 3840 × 2856|||||pass|
|fig1_spectra_and_residuals: SVG and PDF hold the same light layer, upright and full page|||||pass|
|fig2_log_phase_geometry.png is 3840 × 3072|||||pass|
|fig2_log_phase_geometry: SVG and PDF hold the same light layer, upright and full page|||||pass|
|fig3_frozen_harmonic_validation.png is 3840 × 3288|||||pass|
|fig3_frozen_harmonic_validation: SVG and PDF hold the same light layer, upright and full page|||||pass|
|fig4_background_identifiability.png is 3840 × 3288|||||pass|
|fig4_background_identifiability: SVG and PDF hold the same light layer, upright and full page|||||pass|
|fig5_lhcb_controls_and_failed_transfer.png is 3840 × 3072|||||pass|
|fig5_lhcb_controls_and_failed_transfer: SVG and PDF hold the same light layer, upright and full page|||||pass|
|fig6_physical_origin_constraints.png is 3840 × 3444|||||pass|
|fig6_physical_origin_constraints: SVG and PDF hold the same light layer, upright and full page|||||pass|

## Frozen repository content

|Check|Regenerated|Archived|Tolerance|Source|Result|
|---|---:|---:|---:|---|---|
|nothing outside visualizations/ and first_principles/ differs from LHC 5fc36d6||||git diff|pass|
|all 39 pinned inputs match their SHA256||||inputs.lock.json|pass|
