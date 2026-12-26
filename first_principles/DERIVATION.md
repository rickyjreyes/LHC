# From the operator to an LHCb observable

Class of each step: **[I]** identity, **[D]** derived under a stated condition, **[A]** assumption added here, **[O]** open.

The operator, the energies and the scale relations are taken from the author's framework. The manuscript *Scale–Winding Geometry of Physical Spectra* itself was not in any repository available here. Its equations were taken from the request and from the NIST study that restates them (branch `claude/atomic-configuration-selection`, commit `b36fd55`).

## 1. Operator and exponent

$$H_\gamma=-\partial_s^2+\tfrac23(\kappa^2+\tau^2),\qquad E_{0,j}=\hbar c\sqrt{\lambda_j},\qquad H_{\gamma_a}U_a=a^{-2}U_aH_\gamma .$$

The factor 2/3 is an average. For a field $u(s)\,e(s)$ along the tangent, normal or binormal, $|e'|^2$ is $\kappa^2$, $\kappa^2+\tau^2$ and $\tau^2$. The mean is $\frac23(\kappa^2+\tau^2)$. **[I]**

At LHCb the observable is $q^2=m_{\mu\mu}^2c^2$, the squared rest energy of the muon pair. If that state has $E_0=\hbar c\sqrt\lambda$, then **[D]**

$$q^2\propto\lambda\quad(\beta=1),\qquad m_{\mu\mu}\propto\lambda^{1/2}\quad(\beta=\tfrac12).$$

**CMS to LHCb.** The factor two between the frequencies follows from $q^2=m^2$ for the same muon pair: $x'=x^2$, so $k'=k/2$. This is kinematics **[I]**. It says how one spectrum looks in two coordinates. It does not say that the inclusive CMS spectrum and the decay $B^0\to K^{*0}\mu^+\mu^-$ contain the same wave. That is a separate assumption **[A]**, and the archived transfer test rejected it with phase and sign fixed.

It also follows that **k = 3.5129 was never measured at LHCb**. It is half the CMS value.

## 2. Which modes

On a circle of radius R a mode with winding m has $\lambda_mR^2=m^2+\frac23$. **[D]**

In the decay the muon pair comes from one virtual photon or Z and has angular momentum 1. A mode with winding m carries m units about the loop axis, so $|m|\le1$ **[A: winding is angular momentum about the axis]**. One pair is left:

$$\frac{\lambda_1}{\lambda_0}=\frac{5/3}{2/3}=\frac52,\qquad \frac{M_1}{M_0}=\sqrt{5/2}=1.5811 .$$

The circle **[A]** is the only closed loop without a free shape. An ellipse can reach every mass ratio between 1 and 1.58, so with a free shape nothing is predicted for the first pair.

## 3. Frequency

$$k_n=\frac{2\pi n}{|\beta\ln(\lambda_2/\lambda_1)|}\ \Rightarrow\ k_{q^2}=6.857\,n,\qquad k_m=13.714\,n .$$

The recorded value needs a λ ratio of $e^{2\pi/3.5129}=5.981$, or n = 0.512. No allowed pair has that ratio.

**Near miss.** n = 1/2 gives 3.4286, which is 2.4% below 3.5129. Half-integer winding needs a field that changes sign around the loop. Then the modes themselves have half-integer m and the pair is not (0, 1). The combination is not consistent and was noticed after the comparison, so it is not a prediction.

A single pair of states does not make a wave train either. The relation is a phase condition on two groups **[I]**. A recurrence over 2.9 turns needs a ladder of states with constant ratio. The eigenvalues of one loop grow like m², so they are no such ladder **[D]**.

## 4. Slope between regions

The regions are windows of the B mass with the same q² selection. If they share a geometry up to size, the dilation law leaves every k unchanged, and the slope is 1 **[D]**. A slope of 1.228 would need two different shapes with $\ln(\lambda_2/\lambda_1)$ in the ratio 1.228. The framework names no such shapes **[O]**.

The slope connects fitted frequencies. $\sqrt{3/2}$ is an energy ratio. Reading one as the other is a change of quantity, not a coordinate map.

## 5. Where √(3/2) can come from

On one planar loop, a field in the plane of the loop has weight 1 and the average over directions has weight 2/3. Their lowest eigenvalues have the ratio 3/2 and the energies the ratio $\sqrt{3/2}$ **[D]**. So the number does arise from the operator. Three things limit it:

* The average is not a state. It is a mean over three polarisations with weights 1, 1 and 0.
* As an energy ratio it gives k = 15.50 in ln q², not 3.51, and says nothing about a slope of frequencies.
* It was found after the target was known. Ratios of small eigenvalues of this operator are dense, so close matches are common (`predictions.json`, `coincidences`).

## 6. Spectral shape

A complete prediction needs positions, widths and weights. The operator gives positions relative to one known mass. It contains no coupling, so it gives no widths, no rates and no interference with the short-distance amplitude **[O]**. The Standard Model gives all of these for the decay. A comparison of full distributions is therefore possible only for the wave form $\mathrm{SM}(q^2)\,[1+A\cos(k\ln q^2+\varphi)]$ with free amplitude, and for lines at predicted places.
