"""Predictions of the density-weighted rest-energy operator. Reads no spectrum.

    H = -d2/ds2 + w (kappa^2 + tau^2),  E = hbar c sqrt(lambda)

w = 2/3 is the average over the three frame directions; w = j(j+1)/3 for spin j.
Run `python geometry.py` to write predictions.json.
"""
import hashlib
import json
from itertools import product
from pathlib import Path

import numpy as np
from scipy.linalg import eigvalsh
from scipy.optimize import brentq

HERE = Path(__file__).resolve().parent
# Recorded values. Compared with predictions, never used to make one.
K_CMS, K_LHCB, PHASE_LHCB, SLOPE = 7.025825825825827, 3.512912912912913, 0.1889538223, 1.22828736
# Vector states, GeV, PDG. External inputs.
MASS = {"rho": 0.77526, "omega": 0.78266, "phi": 1.019461, "J/psi": 3.0969, "psi(2S)": 3.6861,
        "Y(1S)": 9.4604, "Y(2S)": 10.0234, "Y(3S)": 10.3551}
RADIAL = {"charmonium": [3.0969, 3.6861, 4.040, 4.415], "bottomonium": [9.4604, 10.0234, 10.3551, 10.5794]}


def circle(m, w=2 / 3):
    """Eigenvalue times R^2 on a circle with winding m."""
    return m * m + w


def k_of(ratio, beta, n=1):
    """k = 2 pi n / |beta ln(lambda2/lambda1)|."""
    return 2 * np.pi * n / abs(beta * np.log(ratio))


def ellipse(b, w=2 / 3, points=4096, modes=60, keep=8):
    """Lowest eigenvalues on an ellipse with semi-axes 1 and b."""
    t = np.linspace(0, 2 * np.pi, 200001)
    v = np.hypot(np.sin(t), b * np.cos(t))
    s = np.r_[0, np.cumsum((v[1:] + v[:-1]) / 2 * np.diff(t))]
    u = np.interp(np.arange(points) * s[-1] / points, s, t)
    V = w * (b / np.hypot(np.sin(u), b * np.cos(u)) ** 3) ** 2
    F = np.fft.fft(V) / points
    m = np.arange(-modes, modes + 1)
    H = F[(m[:, None] - m) % points] + np.diag((2 * np.pi * m / s[-1]) ** 2)
    return eigvalsh((H + H.conj().T) / 2)[:keep]


def cornell(quark, kappa=0.52, a=2.34, r_max=30.0, n=3000):
    """S-wave levels of V = -kappa/r + r/a^2, parameters published in 1980 by
    Eichten et al. from J/psi and psi(2S). Excitations above the ground state."""
    h = r_max / (n + 1)
    r = h * np.arange(1, n + 1)
    from scipy.linalg import eigh_tridiagonal
    e = eigh_tridiagonal(2 / (quark * h * h) - kappa / r + r / a ** 2,
                         np.full(n - 1, -1 / (quark * h * h)), select="i", select_range=(0, 3))[0]
    return e - e[0]


def coincidences():
    """How easily do small-number ratios of this operator hit a given number?"""
    lam = sorted({round(m * m + w, 9) for m, w in product(
        (0, .5, 1, 1.5, 2, 2.5, 3, 4), (0, .25, 1 / 3, .5, 2 / 3, 1)) if m * m + w > 0})
    q = np.unique(np.round([np.sqrt(b / a) for a in lam for b in lam if b > a], 9))

    def cover(tol, lo, hi):
        x = np.exp(np.linspace(np.log(lo), np.log(hi), 4001))
        return float(np.mean([np.abs(np.log(v / q)).min() < tol for v in x]))
    d = abs(np.log(SLOPE / np.sqrt(1.5)))
    e = np.exp(np.pi / K_LHCB)                       # energy ratio that would give K_LHCB
    return dict(eigenvalues=len(lam), ratios=len(q), distance_of_slope=d,
                chance_of_slope_match=cover(d, 1, 2), energy_ratio_needed_for_k=e,
                nearest_ratio=float(q[np.abs(np.log(e / q)).argmin()]),
                chance_of_k_match=cover(np.abs(np.log(e / q)).min(), 1, 4))


def predictions():
    pair = circle(1) / circle(0)                     # the only two modes with |m| <= 1
    out = dict(
        exponent=dict(q2=1.0, mass=0.5),
        pair=dict(modes=[0, 1], lambda_ratio=pair, mass_ratio=np.sqrt(pair)),
        k=dict(lhcb_q2=k_of(pair, 1), cms_mass=k_of(pair, 0.5)),
        polarisation_pair=dict(lambda_ratio=1.5, mass_ratio=np.sqrt(1.5),
                               lhcb_q2=k_of(1.5, 1), cms_mass=k_of(1.5, 0.5)),
        slope_between_regions=1.0)
    g = np.sqrt(pair)
    out["lines_gev"] = {f"{a} as m={i}": MASS[a] * (g if i == 0 else 1 / g) for a in MASS for i in (0, 1)}
    rad = {}
    for name, m in RADIAL.items():
        first = m[1] / m[0]
        b = brentq(lambda b: np.sqrt(np.divide(*ellipse(b)[1::-1])) - first, 0.12, 0.999)
        lam = ellipse(b)
        rad[name] = dict(measured=m, circle=[m[0] * np.sqrt(circle(j) / circle(0)) for j in range(4)],
                         ellipse_axis=b, ellipse=list(m[0] * np.sqrt(lam[:4] / lam[0])),
                         cornell=list(m[0] + cornell(dict(charmonium=1.84, bottomonium=5.18)[name])))
    out["vector_states"] = rad
    out["coincidences"] = coincidences()
    return out


if __name__ == "__main__":
    p = predictions()
    (HERE / "predictions.json").write_text(json.dumps(p, indent=1) + "\n")
    print(json.dumps(p, indent=1))
    print("sha256", hashlib.sha256((HERE / "predictions.json").read_bytes()).hexdigest())
