# Locked plan • December 21, 2026

Single k = 3.512912912912913 for ln(q²/GeV²). No optimization, sign restriction or fixed phase. Two fitted quadratures, one upper-tail test at 0.05.

## Independent endpoint

Only the first newly released, documented unseen, event-disjoint LHCb neutral B to K*(892) dimuon differential branching fraction after this commit is eligible. Require custody log, trigger and efficiency corrections, migration treatment, disjoint bins wholly inside [0.1,8], [11,12.5], [14.5,19] GeV², at least eight bins, ordered positive definite total covariance including systematics and independent SM prediction with correlated theory errors (or documented joint residual covariance). Require two independently computed SM curves (lattice plus light-cone form factors with and without explicit nonlocal charm modeling), both archived with inputs and hashes before opening measurements. Missing inputs or rank loss stop inference. No substitution.

GLS on measured minus SM with normalization and linear log tilt profiled in both fits. Use SM-weighted bin integrals for tilt, cosine and sine. Fixed known Gaussian residual covariance. Improvement in chi-square has two degrees of freedom under this model. Require max p across both nulls <= .05 for conditional support. No amplitude floor follows from the hypothesis, hence no exclusion from nonsignificance. Report power by phase. No CMS combination.

## Already opened diagnostic

Use entire archived outputs_sideband_subtracted/sideband_subtracted_bins.csv inside the same intervals (full bins only). Condition signal-window counts on signal plus combined sideband counts. Binomial logistic null with degree 6 Chebyshev in log coordinate, versus adding both center quadratures. Refit each bootstrap, 10000 draws per null, add-one likelihood ratio tail. Repeat degrees 4 and 8 and degree 6 against low and high separately. Test low versus high as negative control. Inject log odds amplitudes .1 and .3 at phases 0, pi/2, pi, 3pi/2 with 1000 draws each under pooled degree 6. Report recovery and rejection using calibrated 5% tail. These checks can never establish independent support.
