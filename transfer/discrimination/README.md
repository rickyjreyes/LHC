# Fixed-frequency discrimination | SIGNAL_NOT_IDENTIFIABLE

**No independent prospective validation.** The archived window has a strong harmonic under some smooth models. Both sidebands share much of it. A physical component can survive the negative control, but a smooth fitted generator can also reproduce the large contrast. No numerical significance in this directory measures a WCT discovery.

## Scope and chain of custody

Stacked on [PR 12](https://github.com/rickyjreyes/LHC/pull/12) at 40070003, LHC base 5fc36d63. [Earlier chronology](../README.md) and [independent protocol](../PROTOCOL.md) remain in force. All work here is retrospective. No new data were opened. The independent protocol requires new disjoint events with custody records, corrections, covariance and independent SM models. Do not reuse these choices as prospective.

CMS discovery [afa87907](https://github.com/rickyjreyes/wct-cms/commit/afa87907) fixed ω=7.025825825825827 after discovery scanning. LHC freeze 0dd9c84c. For u=ln(q²/GeV²) always k=3.512912912912913. No scan. Stage 31 locked positive prediction failed (T=0, p=1). Stage 32 post-unblinding free phase fit hit a coefficient bound. Historical [run comparison](../../lhcb_wct_analysis_kit/CMS_FIXED_K_CROSSRUN_BACKGROUND_RESULT_2026-08-31.md) gives A/B phases 1.913/1.908 at degree 5 and 1.208/0.316 at degree 6. These numbers are quoted, not recomputed or combined. Run group labels do not certify independent detector conditions.

Input is the hash-checked stage 28 CSV in ../run.py. 216 full log bins, 14962 window, 27660 low and 24774 high candidates. B windows in MeV are 5230–5330, 5000–5180 and 5380–5600 at fixed Kπ selection. Active q² in GeV² is 0.1–8, 11–12.5 and 14.5–19. Counts are not efficiency corrected. Six Request 48 ROOT URLs and manifest from [DOWNLOAD.md](../../DOWNLOAD.md) returned HTTP 302, manifest redirect to CERN authentication. The six EOS HTTPS alternatives returned 503. No local xrdcp or verified indexed mirror. The repository file_heterogeneity.csv flags event data unavailable. File flow counts do not give binned run spectra. No usable matched independent polarity, detector, Kπ, decay-mode, purity or per-run spectra found. No raw reconstruction or event-level overlap check was possible. Multiple candidates may violate Poisson independence. Sidebands need not be pure background.

## Harmonic coordinates and phase

For independent count means use log μ = Dβ + Hc, D the degree-d Chebyshev columns on the observed log range scaled to [−1,1], H=(cos ku,sin ku). Complex coefficient c₁−ic₂ gives A=|c| and ψ=atan2(−c₂,c₁) in A cos(ku+ψ). Pairwise contrasts use log odds conditional on the pair total. A log-count amplitude and a log-odds amplitude are distinct. Pooling is done before fitting. The control is low versus high, not a verified pure-background spectrum.

![Phase and amplitude](phase.svg)

Radius is log amplitude, arcs are approximate pointwise 95% phase intervals. Dashed line marks the historical +0.1889538223 reference. The control radius uses log odds. Degree 6 estimates follow.

|Series|A|ψ rad|Approximate phase interval|
|---|---:|---:|---:|
|Window|.182|2.007|1.814–2.219|
|Lower|.280|2.126|2.023–2.231|
|Upper|.136|1.812|1.611–2.037|
|Pooled|.164|2.099|1.971–2.229|
|Lower vs upper|.192|2.248|2.031–2.489|
|Window vs pooled|.028|1.253|−.958–3.628 unwrapped|

Window minus pooled phase is −.092 rad (−5.28°, interval −18.4° to +9.2°), cosine agreement .996, two-coordinate equality Wald p=.580. Degree 4 gives +.019 rad and degree 8 gives −1.799 rad. This is agreement of fitted directions conditional on the chosen baseline, not independent replication. The weak contrast has no reliable direction. Window versus lower and upper contrasts point at −.990 and +2.314 radians, nearly opposite. Thus the absolute harmonics mostly reinforce while opposite contrasts partly cancel. At standardized low-side fractions 0, .5 and 1 the degree-6 contrast amplitudes are .060, .030 and .174. These weighted sensitivity scores have no independent likelihood interpretation.

For F=[D,H], coefficient influence is the final two rows of (FᵀVF)⁻¹Fᵀ, with V=diag(μ) or diag(np(1−p)). Multiply by δy or δy−pδn. 6000 shared Gaussian multiplier draws perturb each original count with variance equal to its observed count. Reusing perturbations for every overlapping series gives covariance of wrapped phase errors and paired coefficient differences. Intervals are quantiles of local wrapped errors added to the estimate modulo 2π. A95 gives percentile dispersion of the norm and is biased near zero. Use the two-dimensional test for detection. All are conditional approximations, particularly fragile for weak directions and bad fits.

## Why the polynomial results diverge

At the null let Q span √V D and R=(I−QQᵀ)√V H. Efficient information is J=RᵀR by Schur complement. For unit direction v the fractional local information absorbed is 1−||Rv||²/||√V Hv||². This is loss of squared detection sensitivity, not bias in a simultaneously fitted amplitude. Reported extrema use 360 phase directions at the same k. The score is U=RᵀV⁻¹ᐟ²(y−μ₀), giving local estimate J⁻¹U and quadratic statistic UᵀJ⁻¹U. Refitting D changes both U and J.

|Degree|Window/pool T|PR12 bootstrap p|Information lost|Weighted condition|Score (cos,sin)|
|---|---:|---:|---:|---:|---:|
|4|.00126|.99930|14–47%|7.51|(2.0,−1.0)|
|6|1.41478|.49255|49–63%|10.12|(10.0,−50.3)|
|8|28.65392|.00010|88–94%|12.77|(85.2,79.8)|

No rank collapse. The quartile contributions cancel at degree 4. At degree 8 the final quarter contributes (55.5,53.8), while the other quarters reinforce it. Small remaining information magnifies fitted amplitude. Under uniform weighting, degree 8 loss is 76–92% without gaps and 77–93% with gaps. Veto geometry alone cannot explain this. Deleting one bin at a time leaves degree-8 amplitude .227–.300. The main result is not attributable to one bin.

**Smooth counterexample.** Fit a degree-12 smooth logit without an explicit harmonic to the same totals and substitute its expected counts. Testing those means with degree 8 gives T=28.23. Degree 10 as generator gives 30.67. A flexible smoother could also absorb a real signal. This is an observational ambiguity, not an independently calibrated background probability. See stress.json for every generator and every single-bin deletion.

At degree 4 the first and second halves in ordered log bins give contrast T=1.21 and 17.41, with phases −2.98 and .84. Restricting to q² below 8 gives T=1.39. Trimming three grid steps inside all edges gives T=1.33. Short spans increase polynomial overlap. These subsets share data with the full analysis.

![Information loss and phase profiles](sensitivity.svg)

## Simultaneous extended count likelihood

For each bin let L,U,W be independent conditionally Poisson. With independent smooth log rates dⱼ=Dβⱼ and harmonics hⱼ=Hcⱼ,

    μL = exp(dL + hL),   μU = exp(dU + hU)
    μW = exp(dW) [ f exp(hS) + (1−f) exp((hL+hU)/2) ]
    ℓ = Σ [ y log μ − μ ] + constant.

Smooth normalization, relative transfer, acceptance and efficiency enter only through their summed log terms, since they cannot be separated here. The midpoint log transfer and constant pre-modulation signal fraction f are explicit assumptions. Stage 28 α=ΣW/Σ(L+U) forces zero total subtracted yield and cannot estimate f. Values .2,.5,.8 are stress points, not measurements.

H0 sets all harmonics to zero. H1 fits both side harmonics and sets hS=0. H2 fits only hS. H3 fits all three. H4 adds the same harmonic to all three observed log rates, equivalent to a common instrumental factor but not diagnostic of its cause. Smooth coefficients are profiled in every fit. Only nested comparisons receive likelihood-ratio tails. AIC omits the same factorial constant throughout. Profile curves fix signal phase and minimize over amplitude [0,2] and all other parameters at f=.5. This scans nuisance phase only. The largest fitted profile amplitude was below .33. diagnostics.json also gives fixed-vector slices.

|Degree, f=.5|H0 deviance|H1|H2|H3|H4|H3 residual df|
|---|---:|---:|---:|---:|---:|---:|
|4|3683|2847|3550|2824|2981|627|
|6|1992|1282|1872|1262|1348|621|
|8|1093|1050|1083|1041|1062|615|

Even the expanded models fit poorly. At degree 6, H1→H3 T changes from .57 to 19.50 to 68.52 as assumed purity increases. This is not an observed purity trend. At .5 the nominal local p=.0000583 (3.85σ), adjusted .00834 (2.39σ). At .2 it is .753. Neither justifies a physical significance claim.

**Identifiability bound.** If an unknown log transfer δ is added to the background in W, then to first order the window constrains only f cS+(1−f)(cB+cδ). Any ΔcS can be canceled by −fΔcS/(1−f) in transfer. With unrestricted positive transfer the exact solution is exp(δ)=[μW exp(−dW)−f exp(hS)]/[(1−f) exp(hB)] wherever the numerator is positive. Unknown efficiency can similarly multiply the entire bracket. Neither counts nor sideband phase alone bound these freedoms. A calibrated mass fit, transfer covariance, efficiency map and independent control mode are required. The restricted model scores depend on excluding these alternatives.

## Simulations and statistical interpretation

24,000 synthetic experiments, 2000 per scenario, reused across degrees. Preserve each observed total N and simulate W~Bin(N,q), L~Bin(N−W,z), U=N−W−L. Baseline logit for W is −1.25+.25t for scaled log mass t. Add log[(exp(s)+exp(bW))/(exp(bL)+exp(bU))], with logit z=bL−bU. Equal baseline signal and background contributions in W. bW=bL except the shared-with-split case. These are constructed tests of identifiability, not empirical detector calibrations.

|Generator|Degree 6 contrast rejection at nominal .05|
|---|---:|
|Smooth null|5.00%|
|Signal .20 only|99.85%|
|Background .20 only|99.75%|
|Equal .20 harmonics|4.10%|
|Quarter-turn difference|100% observed|
|Common detector response|5.70%|
|Localized veto-edge excess|35.15%|
|Top-hat averaged additive cosine|99.95%|
|Omitted degree-8 trend|100% observed|

A differential response can arise from background alone. Shared modulation disappears from the contrast. In the constructed shared-with-split scenario, s=bW=.20 cos(ku), side logs differ from this by ±.12 cos(ku+π/2). A genuine injected signal coexists with Tcontrol≥116.79215 and Tcontrast≤1.414779 in **786/2000** degree-6 trials. This is an existence demonstration under one chosen configuration, not the probability of a physical signal given these data.

The binning case uses sinc(kΔu/2) attenuation for a uniform top hat. Edge excess decays exponentially from veto boundaries. See simulate.py for exact generators and simulations.json for phase and amplitude bias relative to the expected-count projected coefficient, control rejection and 95% joint Wald coverage. Coverage concerns the observable contrast, not the latent signal. Null coverage at degree 6 is .950. Maximum binomial MC standard error .0112. Zero observed failures only bounds the failure rate (one-sided 95% upper limit about .0015).

diagnostics.json reports singular values, information, Pearson checks, phase covariance in analysis.names order, coefficient covariance and model comparisons. T uses twice log likelihood gain or the indicated Wald statistic. Nominal chi-square tails and one-sided Z=Φ⁻¹(1−p) are diagnostics only, with null entries at numerical endpoints. Bonferroni covers 143 reported tests including dependent comparisons. It cannot repair misspecified means, historical selection or uncounted exploratory choices. The degree-8 contrast nominal asymptotic p=6.0e−7 differs from the resolution-limited 0/10000 bootstrap (add-one .000100). Neither measures physical evidence. No combination with CMS or other WCT results.

## WCT scope

Richard J. Reyes, [CMS manuscript](https://github.com/rickyjreyes/wct-cms/blob/3746267c/WCT_CMS_Cross_Period_Replication_2026-08-28.tex), [Zenodo 22257067](https://zenodo.org/records/22257067). The cited WCT curvature Θ=−∇²ψ/(ψ+ε exp(−α|ψ|²)) and schematic energy ∫(|∇ψ|²+|Θ|²) constrain field configurations. No map to a detector-specific weak decay rate follows from those expressions alone. The [wct-pde](https://github.com/rickyjreyes/wct-pde) README (blob prefix 3052e8cc) discusses evolution and phase alignment. [wct-lean](https://github.com/rickyjreyes/wct-lean) README (d7da3a93) records conditional locking and phase obstructions. This scope review supplies no independent channel response or amplitude bound.

For mass M₀ and squared mass S₀ reference scales, ln(m/M₀)=[ln(q²/S₀)+ln(S₀/M₀²)]/2. Thus CMS cos(ωx−φ) becomes cos(ku+ψ) with k=ω/2, ψ=k ln(S₀/M₀²)−φ. At matching GeV scales the sign conversion gives +.1889538223. Jacobians cancel for matched fractional residuals of the same observable. Different processes can have arbitrary complex response and separate boundary phases. Closure kL+Δψ=2πn fixes k only given length, boundary shift and winding. The vetoed active length 4.78015 gives 2.67257 turns, with no independent closure requirement. Frequency universality, phase coherence, amplitude transfer and signal discrimination remain assumptions.

## Reproduction

From transfer/discrimination using NumPy 2.3.5, SciPy 1.17.0 and Matplotlib 3.10.8, use fresh processes to reset seed 20261222.

    export OPENBLAS_NUM_THREADS=1
    python analysis.py
    python profiles.py
    python simulate.py
    python stress.py
    python plots.py
    python -m unittest -v
    (cd .. && python -m unittest -v)

The scripts require the parent PR and original CSV. No network, ROOT files or external covariance are required for these retrospective diagnostics.

## Follow-up on background transfer

Run `OPENBLAS_NUM_THREADS=1 python interpolation.py` from this directory. This retrospective sensitivity analysis replaces the fixed log harmonic midpoint with t hL+(1−t) hU for 0≤t≤1. It profiles t separately under H1 and H3 using 21 evenly spaced weights followed by bounded refinement around each model's lowest grid point. All smooth coefficients and allowed quadratures are refitted. Frequency remains fixed. The resulting T is twice the difference of minimized negative log likelihoods. [Full numerical output](interpolation.json) includes the grid in ascending t order.

|Degree|Assumed fraction|Midpoint T|Profiled T|H1 weight|H3 weight|
|---|---:|---:|---:|---:|---:|
|4|.2|.907|3.542|.602|1|
|4|.5|22.856|4.797|1|1|
|4|.8|77.290|56.246|1|1|
|6|.2|.566|5.708|.626|1|
|6|.5|19.500|4.880|1|1|
|6|.8|68.524|52.963|1|1|
|8|.2|19.446|21.152|1|0|
|8|.5|8.382|10.622|1|0|
|8|.8|7.422|6.658|1|0|

Relaxing the midpoint changes the evidence in both directions. An endpoint selects a single side's log harmonic for the window background. Neither the endpoint nor the assumed fraction is an independent calibration. Boundary fits and baseline lack of fit make ordinary chi-square calibration unreliable. No extra p-values or discovery significance are assigned. Earlier multiplicity accounting refers only to the original family. Classification remains SIGNAL_NOT_IDENTIFIABLE.
