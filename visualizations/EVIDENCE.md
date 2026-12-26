# What each visual element is

Colour carries status in every figure. Nothing changes status between figures.

| |Status|Meaning|
|---|---|---|
|![](assets/key/measured.svg)|Measured|Counts, or quantities computed directly from them|
|![](assets/key/background.svg)|Assumption|A fitted smooth background|
|![](assets/key/wave.svg)|Conditional finding|A fixed-frequency wave, valid only for the stated background|
|![](assets/key/trough.svg)|Conditional finding|Trough half of that wave, or density below the smooth background|
|![](assets/key/control.svg)|Control or failed transfer|Negative controls, sidebands and the rejected LHCb prediction|
|![](assets/key/simulation.svg)|Simulation|Generated events or pseudo-spectra|
|![](assets/key/hypothetical.svg)|Hypothetical|Conceptual drawing without data|

Threads in figures 1 and 3 are gold or blue by their phase alone. Filaments in figures 2 and 5 are gold or blue by the smoothed density. In figure 4 the blue curtains are refits with other backgrounds. In figure 6 the dashed gold wave is an extrapolation, not a result.

## Empirical results

|Result|Figure|Source|
|---|---|---|
|139,710 CMS pairs in range, 74,966 retained|1|audit arrays|
|14,962 signal-window, 27,660 lower and 24,774 upper sideband LHCb candidates in 216 bins|1, 5|stage 28|
|Concentrations at J/ψ, ψ(2S), Υ and Z, all excluded from the fits|1|audit arrays|

## Conditional statistical findings

|Finding|Condition|Figure|
|---|---|---|
|H1 Δχ² 75.76 at the selected frequency|Best of 1,000 frequencies, degree-7 background|3|
|H2 118.9 and G1 115.9 at that frequency|Degree-7 background, free phase|3|
|CMS crest half 44,428 pairs against 41,717 expected|Degree-7 background, four files added, one of which chose the frequency|1|
|G2 126.2832399542, positive amplitude 0.971|Degree-7 background, phase from H2 and G1|3, 4|
|Coherent LHCb amplitudes 0.18, 0.28 and 0.14|Degree-6 background, free phase, already unblinded|5|

These scores come from different data, phases and models. They are never added or multiplied.

## Negative results and controls

|Result|Figure|
|---|---|
|LHCb with CMS frequency, phase and sign fixed: amplitude 0, $p=1$|2, 3|
|LHCb crest half 7,189 candidates against 7,387 expected|1|
|CMS turns are unequal: 7%, 4%, 7%, 11%, and 44% around the excluded Z window|2|
|Best free G2 score falls from 182 to 55 between background degrees 7 and 8, first order|4|
|LHCb signal against both sidebands: $p=0.49255$ at degree 6, 0.99930 at degree 4, 0.0001 at degree 8|5|
|Lower against upper sideband, no signal: $T=116.79$, larger than every signal comparison|5|
|LHCb phase rotates with background degree and differs by 51° between run periods at degree 6|3|
|Smooth backgrounds without an added wave reach the G2 amplitude in 673, 811 and 393 of 1,000 trials|4|
|Better-fitting backgrounds leave a G2 score near zero|4|
|H2, G1 and G2 each prefer another frequency when it is free|3|
|No whole number of turns on any support|2, 5|

One archived result is not drawn. With the same degree-7 model, the locked G2 score falls from 126.3 on 2–120 GeV to 56.6 on 3–120 GeV and 2.4 on 2–70 GeV. A shorter range also carries fewer oscillations, so the audit does not count this as a refutation on its own.

## Explanations still open

|Explanation|State|What would settle it|
|---|---|---|
|Smooth continuum misfit (Drell-Yan, heavy flavour, resonance tails)|Sufficient by itself|Absolute rates with covariance, measured heavy-flavour and fake rates|
|Trigger, acceptance or muon efficiency|A 9.02% distortion suffices for G2|Tag-and-probe efficiencies against mass, down to low $p_T$|
|Mass resolution|Too small to create the wave; simulated smearing keeps 98.7% of one|Calibration in data|
|LHCb charm and sideband composition|Sidebands already respond|Purity and a measured sideband-to-window transfer|
|WCT mechanism|No derived frequency, phase, sign or size|See below|

## WCT constraints

A resonance condition that predicts a frequency has the form $kL+\Delta\psi=2\pi n$. It needs three independent inputs.

|Input|In the reviewed WCT equations|What the data give|
|---|---|---|
|Length $L$ in log mass|Not derived|Only the analysis range: 4.094 (CMS), 4.780 (LHCb retained)|
|Boundary phase $\Delta\psi$|Not derived|Fitted phases that depend on the background|
|Mode number $n$|Not derived|4.58 and 2.67 turns, not whole|

The review covered the CMS manuscript and README, the LHC repository documents, and the reviews inside PRs 12, 18 and 19. The CMS manuscript says explicitly that it does not derive the frequency from its field equation $\Theta=-\nabla^2\psi/(\psi+\varepsilon e^{-\alpha|\psi|^2})$ or its energy. It cites an April 2026 preprint that proposed a term $A\cos[\omega\ln(q^2/\Lambda^2)+\phi]$ in the coefficient $C_9$. That is a prediction of log-periodic structure as a class. The manuscript quotes no value for $\omega$, $\Lambda$, $\phi$ or $A$ from it, and does not identify the CMS residual with $C_9$. The preprint itself was not reviewed here.

The ends of a mass range or veto are analysis choices, not physical boundaries. Setting $L$ to them and rounding $n$ would create a constraint that the theory does not contain, so no figure does this.

## What is genuinely prospective

The G2 score was a frozen prediction for a new file. It was still made with the same detector, selection and background model as the files that produced it. No result in this package is an independent-detector confirmation. The LHCb transfer tried another experiment, and it failed.
