# Provenance

## Sources

|Source|Commit|State on 22 December 2026|
|---|---|---|
|[LHC main](https://github.com/rickyjreyes/LHC/tree/5fc36d638e0ba1b03e236d6a11547b29966bbe8b)|`5fc36d638e0ba1b03e236d6a11547b29966bbe8b`|merged|
|[LHC PR 12](https://github.com/rickyjreyes/LHC/pull/12), frozen-frequency transfer|`40070003a8cd1a5fc7689cf96bf47b0c3ec39938`|open, `TRANSFER_NOT_IDENTIFIABLE`|
|[LHC PR 13](https://github.com/rickyjreyes/LHC/pull/13), phase discrimination|`c7399efc64dd6e322ac984b6bdfe911dcd5f96bd`|open, `SIGNAL_NOT_IDENTIFIABLE`|
|[wct-cms main](https://github.com/rickyjreyes/wct-cms/tree/3746267c1b380d698a6667b6e52c210b313573cd)|`3746267c1b380d698a6667b6e52c210b313573cd`|merged|
|[wct-cms PR 18](https://github.com/rickyjreyes/wct-cms/pull/18), identifiability|`43397710bcc4bdda034d08c40dbbd8f7dde46eaf`|open, `NON_IDENTIFIABLE`|
|[wct-cms PR 19](https://github.com/rickyjreyes/wct-cms/pull/19), detector bound|`8cd4b48b7789133529f4537dbcda0986d91f6017`|open, `INSUFFICIENT_EXPERIMENTAL_DATA`|

PRs 13 and 19 were not named in the brief. They hold the phase diagnostics used in figure 5 and the detector simulation used in figure 6. All files are read at these commits and refused if their SHA256 changes. Nothing is written to either analysis.

## Frozen parameters

|Quantity|Value|Origin|
|---|---|---|
|$k_{CMS}$, coordinate $x=\ln(m_{\mu\mu}/1\,\mathrm{GeV})$|7.025825825825827|Selected on H1|
|$\varphi$, G2 lock|−0.2313916852932179|Circular mean of the H2 and G1 phases|
|$k_{LHCb}$, coordinate $\ell=\ln(q^2/1\,\mathrm{GeV}^2)$|3.512912912912913|$k_{CMS}/2$|
|$\psi$, carried-over LHCb phase|+0.1889538223|H1 phase, stage 31 convention $A\cos(k\ell+\psi)$|
|G2 $\Delta\chi^2$|126.2832399542|Historical record|
|$\lambda_{CMS}=e^{2\pi/k}$|2.4456195193|Computed|
|$\lambda_{LHCb}=\lambda_{CMS}^2$|5.9810548330|Computed|

**Two rounding notes.** The brief gives $\lambda_{LHCb}\approx5.984$. The frozen $k$ gives 5.981, which the figures use. Exact halving of $k_{CMS}$ ends in …9135 instead of …913, a difference of $5\times10^{-16}$.

## Equations

|Figure|Quantity|
|---|---|
|1|Position in a turn: $(kx-\varphi)/2\pi$ modulo 1. Expected counts are the archived degree-7 backgrounds of the four files, split over the folded bins by overlap. LHCb uses a Poisson fit with $\log\mu$ a Chebyshev polynomial of degree 6|
|1, lower panel|$z-QQ^\top z$, where $Q$ spans $\sqrt B$ times the named basis and $z$ is the archived residual of each file, folded and divided by the expected counts|
|2|Radius $\propto\sqrt m$, angle $kx$, crests at $x_n=(2\pi n+\varphi)/k$. Turn amplitude: weighted fit of $N/B-1=c+g\cos(kx-\varphi)$ inside one turn|
|3|$r=c+a\cos kx+b\sin kx$, amplitude $\sqrt{a^2+b^2}$, phase $\mathrm{atan2}(b,a)$. G2: $r=c+A\cos(kx-\varphi)$, $A\ge0$|
|4|$I=s^\top(\mathbb 1-XX^+)s$. Landscape: squared length of the refitted residual along both quadratures after these are projected off the background space|
|5|Spectra: $\log\mu=\text{smooth}+a\cos k\ell+b\sin k\ell$. Contrasts: the same with $\mathrm{logit}\,p$, binomial given the bin total. $T=2\Delta\log L$, $\psi=\mathrm{atan2}(-b,a)$, turns $n=k\Delta\ell_A/2\pi$|
|6|CMS: $A+e=0.8969\pm0.0423$. LHCb, first order: $a_W=f a_S+(1-f)(a_B+\delta)$. Crests beyond the data: $m_n=e^{(2\pi n+\varphi)/k}$|

The folds, the turn amplitudes, the landscape and the crests beyond 120 GeV were computed for these figures from archived residuals and frozen constants. They are not in either analysis repository.

## Statistical references

|Number|Meaning|Source|
|---|---|---|
|1.33 × 10⁻²⁹|Analytic G2 tail for one positive amplitude, **given the degree-7 background**|`g2_record`|
|0/1,000 and 0/500|G2 permutations and parametric refits, same condition|`g2_record`|
|0, 673, 811 and 393 of 1,000|Trials reaching the G2 amplitude for four background generators|`pr18_tails`|
|0.49255|LHCb signal against both sidebands, degree 6, 10,000 refits|`pr12_results`|
|1|LHCb with CMS frequency, phase and sign fixed|`lhcb_locked`|
|9.02%|Smallest uniform distortion that replaces the G2 wave|`pr19_bounds`|
|98.7%|Wave amplitude kept by simulated smearing. Computed here at bin precision from the PR 19 migration table|`pr19_migration`|

## Choices made for display only

* Brightness counts threads, then follows a film-like curve, so dense regions tend to ivory. Read numbers from the axes, not from brightness.
* LHCb events have a random position inside their bin, because only binned counts are archived. The seed is fixed.
* Departures from the smooth background are drawn 1.5 times larger in figure 2 and 1.7 times larger in figure 5.
* Figure 2 filaments use a Gaussian average with a width of 3 bins (CMS) or 5 bins (LHCb), and figure 5 filaments 4 bins. No average crosses an excluded window.
* Figure 5 draws 15,000 filaments per cylinder, in proportion to the counts.
* Figure 6 heights use the square root. Negative simulation weights that remain after a 7-bin average are drawn as zero.
* The typeface is [Inter](https://github.com/rsms/inter) 4.1, unmodified, under its [licence](assets/inter/OFL.txt).

## Inputs

|Key|Commit|File|SHA256|
|---|---|---|---|
|`lhcb_bins`|LHC `5fc36d6`|[sideband_subtracted_bins.csv](https://github.com/rickyjreyes/LHC/blob/5fc36d638e0ba1b03e236d6a11547b29966bbe8b/lhcb_wct_analysis_kit/outputs_sideband_subtracted/sideband_subtracted_bins.csv)|`2ed909dbf20864783ad7c1f7ff3c6b9fd28e8ca50583a5a8a073bb7a9d719e2d`|
|`lhcb_summary`|LHC `5fc36d6`|[sideband_subtracted_summary.json](https://github.com/rickyjreyes/LHC/blob/5fc36d638e0ba1b03e236d6a11547b29966bbe8b/lhcb_wct_analysis_kit/outputs_sideband_subtracted/sideband_subtracted_summary.json)|`f52edc64e08e3754a40b8ebe0c5b63e366fdb446890a7546a767e4544d0a5086`|
|`lhcb_veto`|LHC `5fc36d6`|[veto_covariance_scan_summary.csv](https://github.com/rickyjreyes/LHC/blob/5fc36d638e0ba1b03e236d6a11547b29966bbe8b/lhcb_wct_analysis_kit/outputs_wct_veto_covariance/veto_covariance_scan_summary.csv)|`37efbced4a1741f88d2ab9aed0e13747e2525e10de74313cba7c5361417159f2`|
|`lhcb_locked`|LHC `5fc36d6`|[CMS_TO_LHCB_FIXED_FREQUENCY_RESULT_2026-08-31.md](https://github.com/rickyjreyes/LHC/blob/5fc36d638e0ba1b03e236d6a11547b29966bbe8b/lhcb_wct_analysis_kit/CMS_TO_LHCB_FIXED_FREQUENCY_RESULT_2026-08-31.md)|`e0b11e68bd3678c6cba54f9b55556f1633d0ffee74fae57653e81256fafa11af`|
|`lhcb_crossrun`|LHC `5fc36d6`|[CMS_FIXED_K_CROSSRUN_BACKGROUND_RESULT_2026-08-31.md](https://github.com/rickyjreyes/LHC/blob/5fc36d638e0ba1b03e236d6a11547b29966bbe8b/lhcb_wct_analysis_kit/CMS_FIXED_K_CROSSRUN_BACKGROUND_RESULT_2026-08-31.md)|`08923587a75b28e99eb762940e914e95fc5838fd7248334546cf0c6bd5c78762`|
|`pr12_results`|LHC `4007000`|[results.json](https://github.com/rickyjreyes/LHC/blob/40070003a8cd1a5fc7689cf96bf47b0c3ec39938/transfer/results.json)|`a8ee8df5f2b571e54d00102fbb1308906a15c48fa28f471e1fccdc79bc2b226a`|
|`pr12_readme`|LHC `4007000`|[README.md](https://github.com/rickyjreyes/LHC/blob/40070003a8cd1a5fc7689cf96bf47b0c3ec39938/transfer/README.md)|`ff7565571d64b35f320cdbefe6c51104eebe5efc59a9bbd010c6829031b78fef`|
|`pr13_diagnostics`|LHC `c7399ef`|[diagnostics.json](https://github.com/rickyjreyes/LHC/blob/c7399efc64dd6e322ac984b6bdfe911dcd5f96bd/transfer/discrimination/diagnostics.json)|`4a5ad76f03e6318188884256eccc9fad81be6bfd96d9cb9be9a1d8e7636c22f9`|
|`g2_record`|wct-cms `3746267`|[CMS_RUN2016G_FILE2_PHASE_LOCK_RESULT_2026-08-31.json](https://github.com/rickyjreyes/wct-cms/blob/3746267c1b380d698a6667b6e52c210b313573cd/docs/CMS_RUN2016G_FILE2_PHASE_LOCK_RESULT_2026-08-31.json)|`5ba08e6a2d22af9a6ef42a07afb44c37a560bdf58f6e88e67b279a39c8740a4a`|
|`cms_readme`|wct-cms `3746267`|[README.md](https://github.com/rickyjreyes/wct-cms/blob/3746267c1b380d698a6667b6e52c210b313573cd/README.md)|`0983d63d38da4aa8c43afbc8e36ad2ab2783f366c0236b583d4f0ebdc9f74676`|
|`h1_scan`|wct-cms `3746267`|[omega_scan.csv](https://github.com/rickyjreyes/wct-cms/blob/3746267c1b380d698a6667b6e52c210b313573cd/audit/2026-09-06/baseline/H1/omega_scan.csv)|`ca8098c7765385e3d718b227e2c080299fd2fdae9d4167cdccfa65a4fef1be7e`|
|`g2_locked`|wct-cms `3746267`|[summary.json](https://github.com/rickyjreyes/wct-cms/blob/3746267c1b380d698a6667b6e52c210b313573cd/audit/2026-09-06/baseline/G2_locked/summary.json)|`59d0c52677a640dbf076a06249a2967fb80cf364cf9e70ca830cf495e4db655e`|
|`cms_backgrounds`|wct-cms `3746267`|[backgrounds.csv](https://github.com/rickyjreyes/wct-cms/blob/3746267c1b380d698a6667b6e52c210b313573cd/audit/2026-09-06/attacks/backgrounds.csv)|`4e8d3eddc17310dc7a9e3738ad5de80048012d8cffb2706155ac9c19b8ed9329`|
|`cms_windows`|wct-cms `3746267`|[binning_windows.csv](https://github.com/rickyjreyes/wct-cms/blob/3746267c1b380d698a6667b6e52c210b313573cd/audit/2026-09-06/attacks/binning_windows.csv)|`ef5d139744807a85980823dbc15ea7801cda45dafa22ac5a5428569435e023ba`|
|`cms_certificate`|wct-cms `3746267`|[summary.json](https://github.com/rickyjreyes/wct-cms/blob/3746267c1b380d698a6667b6e52c210b313573cd/audit/2026-09-06/certificate/summary.json)|`9554b73953367941448b14490909a6544652c01ab1372d6fa8e1efbef913ca80`|
|`pr18_projection`|wct-cms `4339771`|[projection.csv](https://github.com/rickyjreyes/wct-cms/blob/43397710bcc4bdda034d08c40dbbd8f7dde46eaf/experiments/identifiability/projection.csv)|`5253fd9bc29b46d924d068aeeed8e2defe61afe5a3043f47179907d46242f961`|
|`pr18_scores`|wct-cms `4339771`|[scores.csv](https://github.com/rickyjreyes/wct-cms/blob/43397710bcc4bdda034d08c40dbbd8f7dde46eaf/experiments/identifiability/scores.csv)|`1b3e4ce6f27aff0514088fdc4c65c1005a5c237bcf746e3074c15ec3b2e10d25`|
|`pr18_blind`|wct-cms `4339771`|[blind.csv](https://github.com/rickyjreyes/wct-cms/blob/43397710bcc4bdda034d08c40dbbd8f7dde46eaf/experiments/identifiability/blind.csv)|`c87771577507fc3b6b09e7d7e7d9d9c722770ac8084d9496684c61e3584463e0`|
|`pr18_truth`|wct-cms `4339771`|[truth.csv](https://github.com/rickyjreyes/wct-cms/blob/43397710bcc4bdda034d08c40dbbd8f7dde46eaf/experiments/identifiability/truth.csv)|`f1627e9bc439092da925acecf33468c076fa3f87d99ba3aec526f0c336f5534b`|
|`pr18_tails`|wct-cms `4339771`|[tails.csv](https://github.com/rickyjreyes/wct-cms/blob/43397710bcc4bdda034d08c40dbbd8f7dde46eaf/experiments/identifiability/tails.csv)|`6a24751c0f546c907e32a63e17ca18d7b157287494881e3e92cf67c8626bc2ca`|
|`pr18_recovery`|wct-cms `4339771`|[recovery.csv](https://github.com/rickyjreyes/wct-cms/blob/43397710bcc4bdda034d08c40dbbd8f7dde46eaf/experiments/identifiability/recovery.csv)|`87f6357224dcc5b76a0a18dd5f4e60d4c6a74436632e52bce08add9796cf25ed`|
|`pr19_templates`|wct-cms `8cd4b48`|[templates.csv](https://github.com/rickyjreyes/wct-cms/blob/8cd4b48b7789133529f4537dbcda0986d91f6017/experiments/detector/templates.csv)|`ccff55bdb12f7781a015f90b50a7f774a8b1f46a4ff1e4df429e59a85cae75e2`|
|`pr19_migration`|wct-cms `8cd4b48`|[migration.csv](https://github.com/rickyjreyes/wct-cms/blob/8cd4b48b7789133529f4537dbcda0986d91f6017/experiments/detector/migration.csv)|`fba1fbb756efe3eaaf6a322d267bee11f2a96f82b89fee1ca60d0aa9689f3148`|
|`pr19_components`|wct-cms `8cd4b48`|[components.csv](https://github.com/rickyjreyes/wct-cms/blob/8cd4b48b7789133529f4537dbcda0986d91f6017/experiments/detector/components.csv)|`b8844fbfad881bb2e31554e6177c0a2d7471d869d0bc0bdb72bbe94512a258b4`|
|`pr19_bounds`|wct-cms `8cd4b48`|[bounds.csv](https://github.com/rickyjreyes/wct-cms/blob/8cd4b48b7789133529f4537dbcda0986d91f6017/experiments/detector/bounds.csv)|`319200928fa7dd324275aead16cbc2ab78a750a0e5598b24759edaf631d62057`|
|`pr19_joint`|wct-cms `8cd4b48`|[joint.csv](https://github.com/rickyjreyes/wct-cms/blob/8cd4b48b7789133529f4537dbcda0986d91f6017/experiments/detector/joint.csv)|`73773fe009963cfa5fc1c82c783771a92a828e0aae277d71b80e3cf1d12c2f57`|
|`pr19_trigger`|wct-cms `8cd4b48`|[trigger.csv](https://github.com/rickyjreyes/wct-cms/blob/8cd4b48b7789133529f4537dbcda0986d91f6017/experiments/detector/trigger.csv)|`d45f6a579a942a67c4a6ee8404746a1b74d2fc476161b7ba88e8bb79382b24bb`|
|`H1_spectrum`|wct-cms `3746267`|[spectrum.csv](https://github.com/rickyjreyes/wct-cms/blob/3746267c1b380d698a6667b6e52c210b313573cd/audit/2026-09-06/baseline/H1/spectrum.csv)|`ed30a030c3dedd0eaee5e669910a2aa37aaf596c797033002e62c9a4c3dc57ec`|
|`H1_summary`|wct-cms `3746267`|[summary.json](https://github.com/rickyjreyes/wct-cms/blob/3746267c1b380d698a6667b6e52c210b313573cd/audit/2026-09-06/baseline/H1/summary.json)|`931f1af0a9e2f2cae18a89bea84673a63df8622fad8b992b5618d7f29c5de9a6`|
|`H1_masses`|wct-cms `3746267`|[H1_masses.npz](https://github.com/rickyjreyes/wct-cms/blob/3746267c1b380d698a6667b6e52c210b313573cd/audit/2026-09-06/baseline/H1_masses.npz)|`3a8a8ae0750d42d23cc5aeb25e237c732ecbe441e3a55c10b3be778acc5dce5d`|
|`H2_spectrum`|wct-cms `3746267`|[spectrum.csv](https://github.com/rickyjreyes/wct-cms/blob/3746267c1b380d698a6667b6e52c210b313573cd/audit/2026-09-06/baseline/H2/spectrum.csv)|`7e43c0ddac6c6b92f9e74244ef7ac466d09054642601f9c0434420be5241eff4`|
|`H2_summary`|wct-cms `3746267`|[summary.json](https://github.com/rickyjreyes/wct-cms/blob/3746267c1b380d698a6667b6e52c210b313573cd/audit/2026-09-06/baseline/H2/summary.json)|`32f2ecc65fa1ef938e64617ab85b1fc00094f25d4baffc5192833a72a3ad5030`|
|`H2_masses`|wct-cms `3746267`|[H2_masses.npz](https://github.com/rickyjreyes/wct-cms/blob/3746267c1b380d698a6667b6e52c210b313573cd/audit/2026-09-06/baseline/H2_masses.npz)|`b34bc683a543e814a73fea08ae085686c2c6831a3ba44bf42f94e0c849c347ba`|
|`G1_spectrum`|wct-cms `3746267`|[spectrum.csv](https://github.com/rickyjreyes/wct-cms/blob/3746267c1b380d698a6667b6e52c210b313573cd/audit/2026-09-06/baseline/G1/spectrum.csv)|`69ab71851973fba95691c88418d802bde85763c5c91282a12f22594e2225b634`|
|`G1_summary`|wct-cms `3746267`|[summary.json](https://github.com/rickyjreyes/wct-cms/blob/3746267c1b380d698a6667b6e52c210b313573cd/audit/2026-09-06/baseline/G1/summary.json)|`789925f2e31947cc6fc2756fbe9f6f72da1e2ceb1c29df74b1693f161c27bc40`|
|`G1_masses`|wct-cms `3746267`|[G1_masses.npz](https://github.com/rickyjreyes/wct-cms/blob/3746267c1b380d698a6667b6e52c210b313573cd/audit/2026-09-06/baseline/G1_masses.npz)|`c76feb9f1e83c1d6a932aa954cb0b971a057566ca57f945c1428563185ad23c8`|
|`G2_spectrum`|wct-cms `3746267`|[spectrum.csv](https://github.com/rickyjreyes/wct-cms/blob/3746267c1b380d698a6667b6e52c210b313573cd/audit/2026-09-06/baseline/G2/spectrum.csv)|`f551a3ddf1f17143759b0c0fc5021dd8b64e754a99bad5c34be1ab4c017c8820`|
|`G2_summary`|wct-cms `3746267`|[summary.json](https://github.com/rickyjreyes/wct-cms/blob/3746267c1b380d698a6667b6e52c210b313573cd/audit/2026-09-06/baseline/G2/summary.json)|`64c32d8dae26537689dcbe59fa8ab920f3cc9efdaa9f93da7cb3bb7c1b9c0a99`|
|`G2_masses`|wct-cms `3746267`|[G2_masses.npz](https://github.com/rickyjreyes/wct-cms/blob/3746267c1b380d698a6667b6e52c210b313573cd/audit/2026-09-06/baseline/G2_masses.npz)|`a77729b7b848349d6ccc826bdeda74be0626fba6e149ee5993e54973b09f727a`|
