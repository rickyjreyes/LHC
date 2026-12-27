# B. Conditional dynamical closure

Scope is the specified conservative completions with cutoff, exact invariant carriers and conditional thin-ring reductions. The physical time law and full continuum nonlinear ring stability remain open. The parent action fixes neither a unique kinetic normalization nor all nonlinear coefficients.

Read TEMPORAL_LAW_COMPARISON.md for conventions, DYNAMICAL_COEFFICIENT_REGION.md for bounds, NONLINEAR_STABILITY_REPORT.md for the exact instability and solver, PHYSICAL_ENERGY_AND_INERTIA.md for mass limitations and DISTINCTIVE_SPECTRAL_PREDICTIONS.md for discriminators. The accompanying TeX is a standalone section.

Baseline LHC 896dc5d6a7d83aa2157039d3fc5004aec5c53d76, Geometry PR 63, Mass PR 34 and [CMS PR 20](https://github.com/rickyjreyes/wct-cms/pull/20). Retain the parent 1.4% large-ring and 0.1% tested 3D agreements, g about 4.24 in its principal example and conditional squared ratio 6 as reported. These receipts were not rerun. No change to frozen protocols. This supplement uses the cited derivations and reports. It does not certify the entire archive or later unpublished stability scans.

Run python probe.py and compare receipt.txt to numerical tolerance. Eight symbolic checks cover carrier differentiation, stiffness, rational example, response curvature, polarization inversion, sector root and resonant coefficient. Lean targets include these identities over reals with positive denominators, the Young bound via a completed square, and equality of the two diagonal inertias iff L=N. No new Lean verification. Functional differentiation, compactness and nonlinear continuation require independent analytic review.
