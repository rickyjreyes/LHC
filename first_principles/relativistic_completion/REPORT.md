# Does Wave Confinement Theory lead to a collider signal?

**Not at present, and 5σ is not reached.** The existing equations leave three things open that a prediction needs: the law of motion at high density, an absolute length, and the strength of the coupling to light. I found no way to derive them from what the papers contain, and I did not fill them in.

**What is new:**

* **Lorentz symmetry excludes the WCT vacuum.** This is a theorem. It explains why a ring is 2.4 times harder to push sideways than along its axis.
* **The ring gets one inertia in all directions, equal to its rest energy, if the action is made covariant.** That action has unstable waves, so it is not a solution.
* **A stable version with a top signal speed exists.** It needs a medium, and it keeps the unequal inertia.
* **The equations do contain a geometric recurrence.** It lies in the levels just below the threshold where waves escape, not in ln m, and it is too fine for a detector.
* **The √6 pair can appear in two-photon channels,** though not in single muon pairs.

Proofs are in [DERIVATION.md](DERIVATION.md), sources in [LEDGER.md](LEDGER.md). No collider data were opened.

## The ten gates

| | Gate | Status | Why |
|---|---|---|---|
| G1 | Strong-wave dynamics | `UNDERDETERMINED` | Proved: many laws share every resting state. Particle–antiparticle symmetry fixes second order, but two functions of the density stay free |
| G2 | Relativistic consistency | `OBSTRUCTED` | Proved: a finite-wavelength vacuum, positive energy and Lorentz symmetry cannot hold together |
| G3 | Mass and scale | `UNDERDETERMINED` | Proved: no equation fixes the length 1/k_s |
| G4 | Winding and excitations | `UNDERDETERMINED` | The windings that can rest follow (every one tested from 9 to 28 in the example, not 7 or 8). None is singled out |
| G5 | Coupling to particles | `CONDITIONAL` | Selection rules follow if ψ carries electric charge. The charge and the rates do not follow |
| G6 | Recurrence | `OBSTRUCTED` | A ring gives no log-periodic mass spectrum. The threshold series is real but not visible |
| G7 | Independent predictions | `CONDITIONAL` | Frozen in advance. They apply only to an object known to be a WCT ring |
| G8 | Test on unseen data | `UNDERDETERMINED` | No dataset is eligible, so none was opened. Two checks on published masses exclude quarkonium and glueballs |
| G9 | Signal against backgrounds | `CONDITIONAL` | Simulated only. The method works if the background is known better than the wave is large |
| G10 | Significance | `UNDERDETERMINED` | No signal model, so no σ value is given |

Gates 7 to 10 depend on gates 1 to 5. None of them is complete.

## 1. The law of motion

![Time laws](figures/fig1_time_laws.png)

The first-order law is the slow limit of the second-order law for a wave that turns quickly. A ring at rest does not turn, so there the two are different theories.

**The smallest extra principle** is symmetry between particle and antiparticle. The energy has it and the first-order law breaks it. It fixes the order of the law. It does not fix how inertia depends on density.

Several results do not need the choice: 1 : √6 : √20 : √50, 8/x₃ − 3/x₂ = 5, and the spacing of the threshold levels.

## 2. Relativity

![Relativity](figures/fig2_relativity.png)

**Why it fails.** In a relativistic theory with positive energy, the stiffness of the vacuum can only rise with wavenumber. WCT confinement needs it to fall first. This follows from the quadratic part of the energy, for any strength of the feedback.

**The unequal inertia comes from the preferred frame.** It is not a missing vibration or a wrong mass formula. In the covariant action all four rings tested have inertia equal to rest energy within 0.01%.

**What can be kept.** With one extra field the theory gets a top signal speed, positive energy and stable rings, and returns to the original energy in a proven limit. It lives in a medium. Its rings are not relativistic particles.

## 3. Mass, winding and lifetime

![Winding](figures/fig3_winding.png)

* **Mass.** For fixed couplings each winding has one rest energy, about 64 to 69 units per turn. The couplings are continuous, and the unit is unknown.
* **Which mass formula.** Under Lorentz symmetry the mass is the total field energy. The curvature form of the density-weighted rest energy cannot also be the total for a ring of many turns.
* **Shape.** Among thin loops only the circle is stable.
* **Lifetime.** Rings can decay. The barrier found is 0.5% of the rest energy for 9 turns and 5% for 20. These are upper bounds. No lifetime follows without the unit of action.

## 4. Light and particles

![Selection rules](figures/fig4_selection.png)

The no-go for single muon pairs stands. The two waves of the √6 pair can form from two photons or two gluons, as 2⁻⁺ and 3⁺⁺. In muon pairs the first bending signal would be two waves at once, at 1 : 2.007 : 3.346.

No cross section, width or branching fraction is given. Each needs the charge and the scale.

## 5. Recurrence

![Recurrence](figures/fig5_recurrence.png)

**In mass: no.** The ratio of neighbouring vibrations falls from √6 towards 1. The match of 4π/ln 6 = 7.013 with the CMS value 7.026 is not explained by any repeating spectrum, and it was found after the CMS value was known.

**Below threshold: yes.** A confined state binds infinitely many excitations. Their distances to the threshold shrink by a constant factor that depends only on the vacuum: tanh η = lowest wave frequency / uniform wave frequency, factor e^(2η). For three lumps the formula agrees within 0.1%. To separate two of these levels in a 9-turn ring, the
resolution must be 10⁻⁴ of the excitation energy.

I found no earlier statement of this closed form. Infinite binding in such vacua is known. A specialist should check the novelty.

## 6. Frozen tests, passed and failed

![Tests](figures/fig6_tests.png)

Rules and numbers were committed first ([a6538c4](https://github.com/rickyjreyes/LHC/commit/a6538c46f01577f890a4ecce0782f3f6d7f63dfa) and [7e0172f](https://github.com/rickyjreyes/LHC/commit/7e0172f84ecfe9f99c7aee5d39bce41320bc3e77)). N1 to N5 test my formulas against the full equations. They are not evidence for a particle.

| Test | Required | Found | Result |
|---|---|---|---|
| N1 spacing under three other time laws | 2.916 ± 1% | 2.915 | **passed** |
| N1 strengths under those laws | five values ± 2% | within 0.001% | **passed** |
| N2 spacing with a top signal speed | 3.139 and 3.011 ± 1% | 3.138 and 3.010 | **passed** |
| N3 series of a 9-turn ring | 25.5 ± 10% | 34 to 42 | **failed** |
| N4 ring with a top signal speed | stays confined | yes, inertia ratio 2.46 to 2.75 | **passed** |
| N5 improved ring formula, as frozen | within 3% | 26% off for one turn, not computable for two and nine | **failed** |
| N5 in larger boxes | within 3% | 1.1%, 1.4%, 0.9% (one and two turns) | agrees, not blind |
| T1 charmonium, bottomonium | ratio 3 ± 20% | 1.28, 1.32, 1.32 | **failed** |
| T2 glueballs from lattice QCD | ratio 3 ± 20% and order | 0.56, wrong order | **failed** |

* **N3** left out that a ring has no wave on its axis. I found this after the failure.
* **N5** put that right, but the boxes I had frozen cut off up to 14% of the wave. I ran it again in boxes that hold it, with formula and tolerance unchanged. The second run came after I had seen the first.
* **Nine turns stay open.** The larger box gives 1.2%, but the values are still rising. A later extrapolation gives more than 28. I do not count it.
* **T1 and T2** used masses whose rough values I knew. They could only exclude, and they did: none of these families is the turning band of a WCT ring.

## 7. Which data could test this

A system must be identified as a ring by its quantum numbers and not by the ratio under test, and it must not have been used before.

| System | Eligible | Reason |
|---|---|---|
| CMS muon pairs, 2016 archive | no | already used; one photon cannot make a bending wave |
| LHCb B → K\*μμ archive | no | already used; five frozen transfers failed; no map |
| Reserved CMS, LHCb, ATLAS and GWTC samples | no | no signal model yet. They stay closed |
| Charmonium and bottomonium P states, glueballs | no | excluded by T1 and T2 |
| Resonances in two photons or two J/ψ | not yet | right channel, but no family is identified as a ring. I did not compare them |

The ladder and the relation 8/x₃ − 3/x₂ = 5 belong to any thin loop with tension in balance and bending stiffness. A match would support a loop, not WCT alone. The threshold spacing and the number of series are more specific.

**The LHCb slope 1.2283** depends on the analysis. One ring gives exactly 1, pairs of rings 0.79 to 1.26, and spectra without any wave 0.96 to 1.66. It is not a frequency, and I assign no particle to the sideband.

## 8. What 5σ would take

| | One-sided p | Gain needed, fixed frequency | Gain needed after a scan |
|---|---|---|---|
| 3σ | 1.350 × 10⁻³ | 13.2 | 19.6 |
| 4σ | 3.167 × 10⁻⁵ | 20.7 | 27.4 |
| 5σ | 2.867 × 10⁻⁷ | 30.1 | 37.1 |
| 6σ | 9.866 × 10⁻¹⁰ | 41.5 | 48.8 |

The scan covers k = 2 to 20. The gain is the improvement in χ² for a free wave.

* **Events.** A 1% wave needs 0.9 million events over 2 to 120 GeV, or 21 million over 1 to 4.4 GeV, where the background can imitate most of the wave. The requirement grows as 1/size².
* **Archived samples.** With 21,930 events, the size of the CMS discovery sample, only a wave above 6.5% could reach 5σ after a scan. This assumes a correct background shape and ignores the excluded mass windows.
* **Background.** If the assumed shape is wrong by 1%, 71% of simulated samples of a million events show a false 5σ, with no wave present. **The background must be known better than the wave is large. More events alone make this worse.**
* **Luminosity.** It cannot be stated without a cross section.

No historical Δχ² is reinterpreted or combined here.

## 9. What would close the gaps

1. **A time-dependent measurement or principle at high density** that fixes the two functions in the law of motion.
2. **A decision on relativity.** Accept a medium, or replace the term −a₂‖∇ψ‖² that causes the conflict. The second would be a different theory of confinement.
3. **One length** from outside, used as an input.
4. **The charge of ψ** and a production rate.

After that, the first test I would run is a search for a 2⁻⁺ and a 3⁺⁺ state in a two-photon channel with excitation energies in the ratio √6, near the finite-size value of the ring computed.

## Limits

* All numbers are for A = 4, b = 0.1. The theorems hold in general.
* Theorem 3 assumes a scalar field with the usual spectral form and no contact terms.
* The threshold formula is a large-l expansion. I have no error bound.
* The analysis steps are proved on paper. Lean covers the algebra. No one has reviewed the proofs.
* The statistics are simulated and leave out detector effects, trigger and the shape of real resonances.

## Verification

`python check.py` recalculates 26 results and tests every number above, in about a minute. Receipt: [CHECK.md](CHECK.md). Lean 4.23.0 accepts 21 theorems without gaps. Computer algebra confirms 22 formulas.
