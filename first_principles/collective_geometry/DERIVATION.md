# What the manuscript fixes for particle spectra, and what is missing

Source: R. J. Reyes, *Scale–Winding Geometry of Physical Spectra*, revised 25 December 2026, 21 pages, read in full
(SHA256 `3ba611c9fdcaa3f01497ebfdc8e407686f89f59d59756998e4a958cac0f00400`; the file is not in this repository).
Written before the tests in [PROTOCOL.md](PROTOCOL.md) were opened.

The first study ([../DERIVATION.md](../DERIVATION.md)) added two hypotheses of its own: the loop is a circle, and winding is
angular momentum. Its five failures belong to those hypotheses. This document asks what is left when both are dropped.

## 1. What is fixed

The internal operator is H = −∂ₛ² + α κ² + β τ² on a closed loop, with α = w_T + w_N and β = w_N + w_B. Equal frame weights
give α = β = 2/3. Rest energies are E = ħc √λ.

| Statement | Status |
|---|---|
| E² is the density-weighted average of the internal terms (Eqs. 17, 18) | Exact. On a test loop: level 0.72583, density-weighted sum 0.72583, average without the density 0.83 |
| A common change of size leaves every mass ratio unchanged (Corollary 3) | Exact |
| One compact loop has no infinite geometric ladder of levels (Theorem 4) | Exact |
| **With equal weights, the first mass ratio on one loop stays below 2** | Numerical, no proof here. The search reached λ₁/λ₀ = 3.96 and never 4 |

The last line is new and does not depend on the shape. The limit is one straight stretch with the rest of the loop tightly
curled, which acts as a box with levels 1, 4, 9. Among 321 random curves with torsion the largest level ratio was 3.8.

For one cycle between the first two levels it means k > 9.06 in ln m, and k > 4.53 in ln m². The recorded CMS value 7.026 and
LHCb value 3.513 need a mass ratio of 2.446. They cannot be the first pair of any single equal-weight loop.

## 2. What curvature, torsion, polarization and several modes change

- **Curvature.** Uneven bending moves the first level ratio anywhere from just above 1 to just below 4. The circle gives 2.5.
- **Torsion.** It acts as a second positive potential. It widens the choice and selects nothing.
- **Polarization.** It matters most. For a circle the first level ratio is (1 + α)/α: 2 at α = 1, 2.5 at α = 2/3, 4 at α = 1/3, and
  without limit as α goes to 0. The bound above therefore holds only once the weights are known.
- **Several modes.** The eight lowest circle levels make 28 pairs. One of them lies within 1% of a random k between 2 and 12 in
  21% of cases, and within 3% in 56%. A match found by choosing the pair afterwards is not evidence.
- **Collective phase.** For S(k) = Σ wⱼ exp(ikℓⱼ), the levels of one circle give a main peak between k = 6.4 and 11.5
  depending only on the weights. The weights must come from physics.

## 3. The missing derivation

The manuscript says so itself (§1, §3): no equation is given for the loop, and its polarization is not selected. For particles, five
separate items are missing.

1. **An equation that selects the loop.** The energy of every mode falls as 1/size, so the present action has no preferred size and
   no stationary shape. A term that sets a scale is needed. Its form changes the mass map: adding a constant tension σ gives
   M = 2(cⱼħcσ)^½ with cⱼ = L√λⱼ, so mass goes as λ^¼ instead of λ^½ and every predicted k doubles.
2. **Spin.** The external field u(t,x) is a real scalar, so its quanta have spin 0. A scalar cannot turn into a virtual photon: the
   amplitude must be proportional to pᵘ, and current conservation then gives p²c = 0. The dimuon resonances in question have
   spin 1. A vector field and its coupling to the electromagnetic current are needed.
3. **Weights and widths.** The free theory gives neither production strengths wⱼ nor decay widths.
4. **Mode choice.** Which levels are the observed states, and the cycle number n between them.
5. **Polarization.** α and β from a measured or derived polarization.

The precise gap is items 1 and 2 together: **a dynamical equation for the loop with a scale in it, for a field that carries spin 1.** Items 3 to
5 should follow from its solutions and couplings. Until then no confinement state is selected and no particle mass ratio is predicted. I
have not filled the gap with a guess.

## 4. What can be tested now

**The collective law with known levels.** S(k) needs positions, weights and shapes. For muon pairs these are measured
independently: the vector mesons, their masses, widths, branching fractions and phases. This is the particle version of the
molecular test. It is conventional physics written in the manuscript's language, and it says what a resonance must look like as a
"frequency".

**The literal scalar.** If structure in B → K μμ came from quanta of the scalar field as written, those muon pairs would be flat in
the decay angle. The published quantity F_H measures exactly that flat share. A vector source gives almost zero.

**The ratio bound**, as a statement about which known pairs can sit on one loop.

**Common size.** If related systems were one loop in different sizes, their level ratios would be equal.

## 5. √6

- In the manuscript √6 is the length of a vector whose components are √m (Table 5 calls its use as a mass ratio a hypothesis). A
  ratio of √m-lengths equal to √6 corresponds to a mass ratio of 6, not √6.
- Read as a mass ratio √6, the level ratio is 6. That is above 4, so it cannot be the first pair of one equal-weight loop.
- Read as a mass ratio 6, k is 3.507 in ln m, and 7.013 is its second harmonic.

## 6. Mass and squared mass

ln m² = 2 ln m, so any pattern with frequency k in ln m has frequency k/2 in ln m². This is true of every list of numbers, including random
ones, and carries no information about the source. Evidence for a shared recurrence needs something the identity does not supply: the
same phase, sign or amplitude in independent data. Two tests asked for that and both failed: stage 31 of the LHCb analysis (CMS phase and sign,
amplitude 0) and P5 of the first study (archived LHCb wave in published rates).
