"""Writes predictions.json from formulas alone. No data are read. Frozen before the blind calculations and before any outside table was opened."""
import json
from pathlib import Path

import numpy as np

from quantum import ladder
from threshold import A, B, Kernel, tail

HERE = Path(__file__).parent


def main():
    nu = -.2629592280                                    # lump of norm 300, solved before the freeze with the plain second-order law
    K = Kernel(nu)
    gy, gx = tail(K)
    ring = Kernel(-.3625)
    L = ladder()
    return dict(
        status="Written before the calculations N1-N4 were run and before the tables for T1 and T2 were opened. Physical predictions P1-P8 are conditional on a state being identified as a WCT ring; none is.",
        blind_calculations=dict(
            N1=dict(what="Lump of norm 300, other time laws: the spacing ratio at large l does not depend on the time law, the strength does.", ratio=float(np.exp(2 * K.eta)), tolerance_ratio=.01,
                    strength_against_plain_phase_wave=dict(Z1_phase=((gy + K.E0) / gy) ** 2, Z1_amplitude=((gx + K.E0) / gy) ** 2, Y1_phase=1., Y1_amplitude=((gx + K.E0) / gy) ** 2, first_order_single=((gx + gy) / 2 / gy) ** 2),
                    tolerance_strength=.02, number_of_series=dict(second_order=2, first_order=1)),
            N2=dict(what="Finite-speed completion, eps = 0.05 and 0.02, norm 300: a localized lump exists and its spacing ratio follows cosh(eta) = 1 + (|z|-Re z)/q0 with z, q0 from the completed kernel; at eps = 0.05 the relation tanh(eta) = w_min/w(0) fails by more than 1%.", tolerance_ratio=.01),
            N3=dict(what="Ring of 9 turns, nu = -0.3625, on-shell operator in a sector of fixed K and sigma: every second l occurs, so successive levels of one series are spaced by exp(4 eta). Test: second difference of ln det over cut-off l, corrected by the l^(-3/2) factor of each strength, at cut-offs 24 and above.",
                    ratio=float(np.exp(4 * ring.eta)), tolerance_ratio=.10, sectors=["K=1 sigma=+", "K=0 sigma=-"]),
            N4=dict(what="Ring of 9 turns at nu = -0.3625 in the finite-speed completion, eps = 0.01, 0.02, 0.05: it stays confined (edge density below 1e-4 of the peak), and plane/axis inertia stays between 2 and 3.")),
        physical=dict(
            P1=dict(relation="w2:w3:w4:w5 = 1:sqrt6:sqrt20:sqrt50, bending out of the plane, thin ring at rest", values=L["single"][:4], holds_for="every time law with conjugation symmetry"),
            P2=dict(relation="8/x3 - 3/x2 = 5, x_l = (in-plane/out-of-plane frequency)^2, thin ring at rest", value=5, holds_for="every time law with conjugation symmetry"),
            P3=dict(relation="levels just below the threshold M + w_min: distances fall by exp(2 eta) per unit l, times (l/(l+1))^3, with tanh(eta) = w_min/w(0)", holds_for="neutral states, closure functional; every time law"),
            P4=dict(relation="two such series if the time law is second order, one if it is first order"),
            P5=dict(relation="ground band of a neutral ring: 0++, 1+-, 2++, 3+-, energies above the first in the ratio 1:3:6", values=L["rotor"][1:4]),
            P6=dict(relation="the sqrt 6 pair is 2-(+-) and 3+(+-): never in one dimuon through a single photon; the C = + members couple to two photons or two gluons"),
            P7=dict(relation="first 1-- states with two bending quanta lie at w_l + w_(l+1): 1 : 2.0066 : 3.3464; ratio of the first two spacings", value=L["pair_spacing"]),
            P8=dict(relation="no modulation periodic in ln m from the levels of one ring")),
        eligibility=["The candidate states are identified as one neutral ring and its excitations by quantum numbers, not by the ratio under test.", "The data were not used to choose A, b, m0^2, the pair, or any relation above.",
                     "At least one more measured quantity than free constants.", "Reserved CMS, LHCb, ATLAS and GWTC samples stay closed unless the first three hold."],
        acceptance="A relation passes when the measured value agrees within three combined standard errors, the finite-size correction (order 1/R^2, taken from the ring calculation) included. A failure counts against the identification, and it is reported.",
        identification_checks=dict(
            note="Outcome roughly known to the author beforehand from general knowledge. These can exclude an identification. They cannot support one.",
            T1=dict(source="Particle Data Group database, python package pdg", states="chi_c0(1P), h_c(1P), chi_c2(1P); chi_b0(1P), h_b(1P), chi_b2(1P); chi_b0(2P), h_b(2P), chi_b2(2P)", rule="(m(2++)-m(0++))/(m(1+-)-m(0++)) = 3 within 20%"),
            T2=dict(source="Athenodorou and Teper, arXiv:2007.06422, continuum SU(3) glueball masses", rule="0++ < 1+- < 2++ < 3+-, and the same ratio 3 within 20%")))


if __name__ == "__main__":
    (HERE / "predictions.json").write_text(json.dumps(main(), indent=1) + "\n")
