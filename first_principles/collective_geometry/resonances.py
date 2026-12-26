"""The measured vector resonances as a contribution to B -> X mu mu.

Amplitude formula: LHCb, arXiv:1612.06764, Eqs. (3)-(6) and (13). Branching fractions and phases:
its Table 3, and Table 1 of arXiv:1307.7595 for the fit that first saw the psi(4160). The strength
eta of each resonance follows from its branching fraction. No number here is fitted to a wave.
"""
import json
import sys
from functools import lru_cache
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
import published as P                                            # noqa: E402  frozen module, read only

RESPONSE = json.loads((HERE / "data/response.json").read_text())
JPSI = 9.95e-4 * 5.96e-2                                         # BF(B+ -> J/psi K+) x BF(J/psi -> mu mu)
#        mass, width [GeV]
STATE = {"rho": (.77526, .1491), "omega": (.78266, .00868), "phi": (1.01946, .00425), "J/psi": (3.09690, 9.26e-5),
         "psi(2S)": (3.68610, 2.94e-4), "psi(3770)": (3.77313, .0272), "psi(4040)": (4.039, .080),
         "psi(4160)": (4.191, .070), "psi(4415)": (4.421, .062)}
# (branching fraction, its error, phase, its error), for the four sign choices of the J/psi and psi(2S) phases
_S = "rho omega phi J/psi psi(2S) psi(3770) psi(4040) psi(4160) psi(4415)".split()
_B = [[1.71e-10, .25e-10], [4.93e-10, .59e-10], [2.53e-9, .26e-9], [JPSI, 0]]
_T = {
    "--": (_B + [[4.64e-6, .2e-6], [1.38e-9, .54e-9], [4.17e-10, 2.72e-10], [2.61e-9, .84e-9], [6.04e-10, 3.93e-10]],
           [-.35, .26, .47, -1.66, -1.93, -2.13, -2.52, -1.90, -2.52], [.54, .39, .39, .05, .10, .42, .66, .64, .36]),
    "-+": (_B + [[4.69e-6, .2e-6], [1.67e-9, .61e-9], [4.25e-10, 2.83e-10], [2.67e-9, .85e-9], [7.10e-10, 4.48e-10]],
           [-.30, .30, .51, -1.50, 2.08, -2.89, -2.69, -2.13, -2.43], [.54, .38, .37, .05, .11, .19, .52, .33, .43]),
    "+-": (_B + [[4.63e-6, .2e-6], [1.39e-9, .54e-9], [4.05e-10, 2.76e-10], [2.62e-9, .82e-9], [6.13e-10, 3.98e-10]],
           [-.26, .35, .58, 1.47, -2.21, -2.40, -2.64, -2.11, -2.42], [.54, .39, .38, .05, .11, .39, .50, .38, .46]),
    "++": (_B + [[4.68e-6, .2e-6], [1.68e-9, .61e-9], [4.30e-10, 2.86e-10], [2.68e-9, .81e-9], [7.12e-10, 4.94e-10]],
           [-.22, .38, .62, 1.63, 1.80, -2.95, -2.75, -2.28, -2.31], [.54, .38, .37, .05, .10, .14, .48, .24, .48]),
}
SOLUTIONS = {k: {s: (*b, p, e) for s, b, p, e in zip(_S, *v)} for k, v in _T.items()}
FIRST = {"psi(4160)": (3.9e-9, .65e-9, -1.7, .3)}                # 2013 fit, mass 4.191, width 0.065


def _p(q2):
    return np.sqrt(np.maximum(q2 / 4 - .1056584 ** 2, 0) + 0j)


def line(name, q2, shift=0.0):
    """Breit-Wigner amplitude, equal to i at the peak. The psi(3770) opens at 2 m_D (Flatte)."""
    m, w = STATE[name]
    m = m * np.exp(shift / 2)                                    # shift: displacement in ln q2, for controls
    q2 = np.asarray(q2, float)
    run = _p(q2) * m / (_p(m * m) * np.sqrt(q2))
    if name == "psi(3770)":
        d = 1.86484
        g = run * (3e-4 + .027 * np.sqrt(1 - 4 * d * d / q2 + 0j) / np.sqrt(1 - 4 * d * d / m ** 2 + 0j))
    else:
        g = run * w
    return m * w / (m * m - q2 - 1j * m * g)


def _response(decay):
    r = RESPONSE[decay]
    return [np.array(r[k]) for k in ("q2", "sm", "a", "b", "c")]


@lru_cache(None)
def _unit(name, shift=0.0):
    """Branching fraction into K+ mu mu for eta = 1: the c term of the rate, integrated over the resonance."""
    q, s, _, _, c = _response("B+->Kmumu")
    m, w = STATE[name]
    m2 = m * m * np.exp(shift)
    lo, hi = .045, q[-1]
    t = np.linspace(np.arctan((lo - m2) / (m * w)), np.arctan((hi - m2) / (m * w)), 20001)
    x = np.clip(m2 + m * w * np.tan(t), lo, hi)                  # dense where the peak is
    f = np.interp(x, q, s * c) * np.abs(line(name, x, shift)) ** 2
    return float(np.sum((f[1:] + f[:-1]) / 2 * np.diff(x)))


def c9(q2, par, shift=0.0, only=None):
    """Shift of C9 at q2 from a set of resonances {name: (BF, error, phase, error)}."""
    out = np.zeros(np.shape(q2), complex)
    for n, (bf, _, ph, _) in par.items():
        if only is None or n in only:
            out += np.sqrt(max(bf, 0) / _unit(n)) * np.exp(1j * ph) * line(n, q2, shift)
    return out


def ratio(decay, edges, par, shift=0.0, only=None, density=None):
    """Bin averages of rate/SM. The same C9 shift is used in every decay (naive factorization)."""
    q, s, a, b, c = _response(decay)
    out = []
    for lo, hi in edges:
        x = np.linspace(max(lo, .05), min(hi, q[-1]), 241)
        d = c9(x, par, shift, only)
        w = np.interp(x, q, s)
        r = 1 + np.interp(x, q, a) * d.real + np.interp(x, q, b) * d.imag + np.interp(x, q, c) * np.abs(d) ** 2
        out.append(np.sum(w * r) / np.sum(w))
    return np.array(out)


def all_bins(par, **kw):
    t, _ = P.theory()
    return np.concatenate([ratio(P.SETS[n][1], e, par, **kw) for n, e in t["edges"].items()])


def spread(par, n=60, seed=3, **kw):
    """Covariance of the bin predictions from the published errors, taken as independent."""
    rng = np.random.default_rng(seed)
    o = []
    for _ in range(n):
        o.append(all_bins({k: (abs(rng.normal(b, e)), 0, rng.normal(p, f), 0) for k, (b, e, p, f) in par.items()}, **kw))
    return np.cov(np.array(o).T)


if __name__ == "__main__":
    for k, v in SOLUTIONS.items():
        print(k, {n: round(float(np.sqrt(b[0] / _unit(n))), 3) for n, b in v.items()})
    e = [(15, 16), (16, 17), (17, 18), (18, 19), (19, 20), (20, 21), (21, 22)]
    for k, v in SOLUTIONS.items():
        print(k, ratio("B+->Kmumu", e, v).round(3))
    print("2013, psi(4160) alone", ratio("B+->Kmumu", e, FIRST).round(3))
