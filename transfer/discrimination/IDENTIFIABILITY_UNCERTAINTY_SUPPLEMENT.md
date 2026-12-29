# LHCb harmonic identifiability and coordinate covariance: mathematical supplement

**Status: exact linear-model identities and conditional limitations only.** Builds on [PR #12](https://github.com/rickyjreyes/LHC/pull/12) and [PR #13](https://github.com/rickyjreyes/LHC/pull/13). No new LHCb, CMS or ATLAS observations were opened; no frozen frequencies, phases, masks, scores, protocols or negative verdicts have changed.

## 1. Coordinate transformation and uncertainty

For the **same** dimuon four-vector let \(s=m^2\), \(x=\ln(m/M)\), and \(u=\ln(s/S)\) with dimensionful reference scales \(M>0, S>0\). Define \(C=\ln(S/M^2)\), so \(x=(u+C)/2\). A harmonic
\[
A\cos(\omega x-\phi)=A\cos(ku+\psi)
\]
transforms exactly by \(k=\omega/2\), \(\psi=\omega C/2-\phi\; (\mathrm{mod}\;2\pi)\). When the historical CMS and LHCb dimensionless reference scales match, \(C=0\) and \(k=3.5129129129\) for the frozen CMS \(\omega=7.0258258258\).

For a local covariance matrix \(\Sigma_{\omega,\phi}\), and **fixed** reference scales, the local covariance after transformation is exactly
\[
\Sigma_{k,\psi}=J\Sigma_{\omega,\phi}J^\top,\quad
J=\begin{pmatrix}1/2&0\\ C/2&-1\end{pmatrix}.
\]
Use circular phase methods if the interval crosses the \(2\pi\) cut or if amplitude is weak. The Jacobian transforms **coordinate descriptions of the same observable**, not physical amplitudes, detector responses, or channel phases for different processes.

## 2. Efficient information after profiling a smooth baseline

In an existing fixed-frequency local Gaussian or GLM quadratic approximation, let \(D\) be the baseline design, \(H=(\cos(ku),\sin(ku))\) the two-column harmonic design and \(W\) the positive-definite information weights. The efficient information for the two harmonic coefficients after profiling baseline nuisance parameters is the Schur complement
\[
J_H=H^\top WH-H^\top WD(D^\top WD)^{-1}D^\top WH.
\]
If \(D^\top WD\) is singular, replace its inverse by a justified generalized inverse only after explicitly checking the identifiable nuisance span. For \(W^{1/2}D\)'s orthogonal projector \(P_D\), the same matrix is
\[
J_H=(W^{1/2}H)^\top(I-P_D)(W^{1/2}H).
\]
Thus \(J_H\) is positive semidefinite and a harmonic direction in the baseline span has **zero** efficient information. Near-overlap produces large variance and unstable phase even if the raw harmonic column is nonzero.

PR #13 already documents dramatic model dependence: efficient information lost to the smooth polynomial baseline ranges 14–47% at degree 4, 49–63% at degree 6, and 88–94% at degree 8 in the reported window/pool analysis. Those are published retrospective diagnostic values from that branch, **not new measurements**. Strong scores under a particular baseline do not establish identifiability under an unrestricted background.

## 3. Transfer and acceptance nonidentifiability

In the existing window-plus-sidebands model, suppose to first order the observed window harmonic coefficient is \(c_W=f c_S+(1-f)c_B+c_\delta\), where \(f\in(0,1)\) is an assumed signal fraction, \(c_S\) the target harmonic, \(c_B\) a background response and \(c_\delta\) unknown differential transfer/efficiency modulation. Then every perturbation \(\Delta c_S\) can be canceled by \(\Delta c_\delta=-f\Delta c_S\). No covariance matrix of the observed window alone can bound \(c_S\) while \(c_\delta\) remains unconstrained. The prior simultaneous likelihood report derives the analogous exact positive-transfer representation.

A finite uncertainty region for a physical signal **requires independent** calibration or constraints on transfer, efficiency, purity, covariance and detector response. Weakly identified model directions should be reported as **unbounded/conditional**, not assigned a finite Gaussian error bar.

## 4. Concrete remaining work and stop conditions

1. Audit the rank, smallest singular value and nuisance-projected harmonic information for the **existing** degree, veto and bin choices; compare with prior PR #13 receipts.
2. Propagate available documented covariance of measured backgrounds/efficiencies, **without** fabricating missing experimental covariance.
3. Where necessary, report identified sets over independently defensible ranges of nuisance effects, not fitted single-point uncertainty.
4. Carry out synthetic fixed-model bias and coverage checks. These establish mathematical behavior under the *assumed* model only.
5. Retain the existing failed CMS-to-LHCb transfer and `SIGNAL_NOT_IDENTIFIABLE` verdict unless genuinely independent information changes the inference.

`coordinate_information_check.py` checks the coordinate Jacobian and the Schur complement in synthetic dimensionless examples only. No claim of recovered experimental identifiability or independent validation is made.
