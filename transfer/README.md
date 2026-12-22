# CMS to LHCb | TRANSFER_NOT_IDENTIFIABLE

The independent endpoint has no eligible observations. This classification concerns physical transfer. For the independent endpoint alone the status is insufficient data. The archived sample fails the historical locked prediction and admits mutually incompatible background interpretations. No joint significance.

## Coordinate identity

Use natural units, positive mass m, s = q² = m² for the same dimuon four-vector, reference mass M and reference squared mass S. With x = ln(m/M), u = ln(s/S),

    x = (u + ln(S/M²))/2
    A cos(ωx − φ) = A cos(ku + ψ)
    k = ω/2,  ψ = k ln(S/M²) − φ  (mod 2π).

All logarithm arguments and both frequencies are dimensionless. For another S' add k ln(S'/S) to ψ. Changing units together with reference quantities changes nothing. M = 1 GeV and S = 1 GeV² give ψ = +0.1889538223 rad for the discovery convention. The decimal half of 7.025825825825827 is 3.5129129129129135. We use the requested 3.512912912912913 throughout, including controls. The mass period multiplies m by exp(2π/ω), and s by its square. A density per s acquires dm/ds = 1/(2√s), while dx/du = 1/2. Fractional modulation survives this Jacobian only if the baseline transforms with it. A bin average must integrate the modulated baseline, especially for wide bins.

Write a cos(ku)+b sin(ku) with a=A cos ψ, b=−A sin ψ. Amplitude is the norm and ψ=atan2(−b,a) if nonzero. A sign change is phase plus π. Testing both quadratures counts two parameters and avoids identifying phase under zero amplitude.

Richard J. Reyes, [CMS paper record](https://zenodo.org/records/22257067), [repository manuscript](https://github.com/rickyjreyes/wct-cms/blob/3746267c/WCT_CMS_Cross_Period_Replication_2026-08-28.tex) explicitly leaves numerical frequency selection open. Winding closure gives kL=2πn for a periodic domain, hence equal n implies inverse-length scaling, not universal k. On Request 48 the summed active log length ln(80)+ln(12.5/11)+ln(19/14.5)=4.780150336 gives 2.67257 turns. Vetoes do not impose periodic boundary conditions. Neither the integer branches 10/15/20 nor the separate cross-region slope 1.22828736 fixes this frequency or phase.

Inclusive pp dimuons and exclusive weak decay have different amplitudes, form factors, interference and selection. Even if both contain a common latent harmonic, an unspecified complex response per channel can rotate, suppress or reverse it. For positive observed density ε(s)B(s)[1+A cos(ku+ψ)] and |A|<1 the bracket can be absorbed exactly into an unconstrained efficiency or baseline. Independent bounds on those functions are essential. No physical phase, sign or nonzero minimum amplitude was derived. This obstruction does not disprove a phenomenological common-frequency hypothesis.

## Provenance and failed predictions

Audit snapshots [LHC](https://github.com/rickyjreyes/LHC/tree/5fc36d63) and [wct-cms](https://github.com/rickyjreyes/wct-cms/tree/3746267c). Dates below use commit offsets. Repository ordering cannot certify private inspection or publication priority.

* June 22 LHC 5b7bb95b and 2d520a1e already document charm, sideband and statistical work. See also stages 25, 28–30, the hadronic mimicry kit and existing cross-region outputs. Veto-window covariance describes moving domains, not a measured rate covariance.
* August 28 CMS [afa87907](https://github.com/rickyjreyes/wct-cms/commit/afa87907) at 11:10 PDT records the Run2016H discovery scan, file 127C2975-1B1C-A046-AABF-62B77E757A86, 100000 entries, 21930 in-range masses, 350 log bins from 2 to 120 GeV, four excluded windows, degree-7 robust Chebyshev fit. Grid point 51 (zero based) of 1000 from 3.1 to 80. Discovery Δχ² 75.7616 is selected. The freeze already gives the half-frequency. G protocol 2de48dc1 follows. CMS src/cms_wct/signature.py uses atan2(b,a). Later G2 lock uses −0.2313916853, not the discovery phase.
* August 31 LHC 33999af4 then [0dd9c84c](https://github.com/rickyjreyes/LHC/commit/0dd9c84c) at 12:17 PDT freeze stage 31. Request 48 is an ntupling request, six files in [DOWNLOAD.md](../DOWNLOAD.md), groups 00382466/00382467. Both inspected. Stage 31 used B mass 5230–5330 and Kπ 795.9–995.9 MeV, 60 bins, charm vetoes and fixed observed KDE at 1.5 Scott bandwidth. Locked positive fit A=0, q=0, 10000/10000 exceed, p=1. Failed prediction, not a confidence exclusion.
* Free-phase code a7f0d42a at 14:30 precedes combined record [0336d943](https://github.com/rickyjreyes/LHC/commit/0336d943) at 15:14. The record explicitly says already unblinded. Stage 32 score 398.5285, 0/10000, fitted phase −1.97573 differs by −124° and Poisson coefficients hit a safety bound. Stages 33–35 remain exploratory. Degree 5 to 6 changes cross-run phase separation from 0.293° to 51.103°. Deep plan c3dc4df3 and result 5fc36d63 give paired q=51.7731, 0/10000. These are historical reports, not raw-data reproductions.
* September CMS adversarial audit in README reports 359–442/1000 smooth-null exceedances for H2/G1. October detector work does not convert discovery selection into a theory prediction. Shared model choices, data reuse and absent calibrated joint null preclude adding sigma or multiplying tails.

## Data eligibility and covariance

* [LHCb 1606.04731](https://arxiv.org/abs/1606.04731) matches the channel. Account for S-wave subtraction, relative efficiencies and normalization. Section on systematics treats common sources between S-wave fraction and rate as correlated. This does not specify a complete across-bin covariance.
* [2003.04831](https://arxiv.org/abs/2003.04831) and [1512.04442](https://arxiv.org/abs/1512.04442) concern angular fits. Angular parameter correlations within a bin cannot be substituted for correlations between differential rates. [1403.8044](https://arxiv.org/abs/1403.8044) includes other B modes and [2105.14007](https://arxiv.org/abs/2105.14007) includes Bs to phi with efficiency model dependence. No channel substitution or pooling of overlapping bins. Prior personal inspection unknown for these publications. All predate this protocol.
* No verified matched full experimental matrix, independent correlated SM input pair or disjoint unseen release was established. The published comparisons motivate lattice and light-cone sum rule form factors, with charm and Wilson coefficient nuisance propagation. Require common input draws across bins, normalization, acceptance, trigger, resolution and migration uncertainties. Use V=Vexp+Vth−Cov(y,μ)−Cov(μ,y). Do not diagonalize missing correlations or count a profiled nuisance twice. The CERN manifest and six HTTPS file HEAD requests returned 302 (manifest to CERN login), EOS HTTPS first file 503 and xrdcp absent. The archive lacks event identifiers for duplicate checks. Raw recovery would not restore blindness.

For each independently supplied model use run.gls(y,edges,nodes,weights,cov) after external custody checks in [PROTOCOL.md](PROTOCOL.md). Whiten residual and integrated columns by inverse Cholesky. Project out SM and SM times log coordinate. The squared projection on the remaining orthonormal harmonic span is Δχ², central χ²₂ for fixed Gaussian covariance under the null. Under injection the noncentrality is the squared projected whitened shift. Returned power(A,phase) uses that distribution. Taking the larger p requires rejection under both models. This is conditional on adequate Gaussian errors, fixed templates and a valid model in the set. No physical endpoint power or significance can be quoted yet.

## Retrospective results

Stage 28 archive, 216 of 218 bins fully inside the veto mask, 14962 signal-window and 52434 sideband candidates. For independent Poisson window counts condition on their sum n per bin. Then signal count is binomial with logit equal to log rate ratio. Conditional variance np(1−p) and cross-bin independence follow only under that sampling assumption. This avoids a fitted subtraction factor. Shared candidates, correlated detector effects and sideband composition are not covered. Center evaluation uses fine Δln s=ln(190)/240. T=2 times maximized log likelihood improvement. Refitted parametric bootstrap results follow, 10000 per row.

| Comparison | T | exceedances | add-one p |
|---|---:|---:|---:|
| pooled degree 6 |1.415|4925|0.49255|
| pooled degree 4 |0.00126|9993|0.99930|
| pooled degree 8 |28.654|0|0.000100|
| low only |60.384|0|0.000100|
| high only |9.500|96|0.00970|
| low vs high control |116.792|0|0.000100|

![Control contrasts](controls.svg)

The pooled log odds coefficients are (0.00869, −0.02640). Monte Carlo SE of the main tail is about 0.005. Zero hits implies a one-sided 95% binomial upper bound near 0.00030, not a zero probability. The negative control responds more strongly than any signal comparison. These dependent checks cannot select a preferred significance. A high score can arise without isolating a decay signal.

![Conditional power](power.svg)

At log odds amplitude 0.1, phase-ordered power is 0.998, 0.991, 0.997, 0.994. At 0.3 all four are 1000/1000. See results.json for recovered mean quadratures versus (A cos ψ, −A sin ψ). This tests sensitivity within the fitted null family only. It does not calibrate generator misspecification or translate CMS amplitude to a branching fraction.

## Reproduction

Protocol commit a082b15c precedes new scores. Existing results and archive were already visible. From this directory with NumPy 2.3.5 and SciPy 1.17.0 run

    python -m unittest -v
    OPENBLAS_NUM_THREADS=1 python run.py
    python figures.py

The input hash normalizes exterior whitespace and final newline. Seed 20261221. Two local runs gave results.json SHA256 a8ee8df5f2b571e54d00102fbb1308906a15c48fa28f471e1fccdc79bc2b226a. Last digits may vary with numerical libraries. Unit tests use dimensionless algebra fixtures only for GLS. No experimental matrix was imputed.
