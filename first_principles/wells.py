"""Stage 19 to 21 of the archive, rerun from the archived bin counts.

Same bins, KDE baseline, bounded Poisson fit, peak finder and triplet rule as
19_koide_well.py and 21_cross_region_scaling_phase_test.py. Only the source of
the counts differs: sideband_subtracted_bins.csv instead of the ROOT files.
"""
import csv
import math
from itertools import combinations
from pathlib import Path

import numpy as np
from scipy.optimize import minimize
from scipy.signal import find_peaks
from scipy.stats import gaussian_kde

ROOT = Path(__file__).resolve().parents[1]
KIT = ROOT / "lhcb_wct_analysis_kit"
ACTIVE = ((0.1, 8.0), (11.0, 12.5), (14.5, 19.0))
LENGTH = sum(math.log(b / a) for a, b in ACTIVE)
K1, A_MAX = 7.61054, 0.10
KS = np.linspace(6.0, 32.0, 1301)
REGIONS = dict(signal="N_signal", low="N_Blow", high="N_Bhigh")


def counts():
    rows = list(csv.DictReader(open(KIT / "outputs_sideband_subtracted/sideband_subtracted_bins.csv")))
    ell = np.array([float(r["ell"]) for r in rows])
    return ell, {k: np.array([float(r[c]) for r in rows]) for k, c in REGIONS.items()}


def kde(ell, y):
    d = np.maximum(gaussian_kde(np.repeat(ell, y.astype(int)))(ell), 1e-12)
    return np.maximum(d / d.sum() * y.sum(), 1e-9)


def scan(ell, y, base=None, ks=KS, bound=A_MAX):
    """Deviance gain of a wave at each k over the intercept + K1 model."""
    B = kde(ell, y) if base is None else base

    def fit(X, start):
        def f(b):
            m = B * np.exp(np.clip(X @ b, -20, 20))
            return np.sum(m - y * np.log(m)), X.T @ (m - y)
        lim = [(None, None)] + [(-bound, bound)] * (X.shape[1] - 1) if bound else None
        r = minimize(f, start, jac=True, method="L-BFGS-B", bounds=lim,
                     options=dict(maxiter=2000, ftol=1e-12, gtol=1e-8))
        return r.x, 2 * r.fun
    X0 = np.c_[np.ones(len(ell)), np.cos(K1 * ell), np.sin(K1 * ell)]
    b0, d0 = fit(X0, np.zeros(3))
    gain, ab = np.zeros(len(ks)), np.zeros((len(ks), 2))
    b = np.r_[b0, 0, 0]
    for i, k in enumerate(ks):
        b, d = fit(np.c_[X0, np.cos(k * ell), np.sin(k * ell)], b)
        gain[i], ab[i] = d0 - d, b[3:]
    return gain, ab


def wells(gain, ks=KS, top=12):
    p, _ = find_peaks(gain, prominence=1.0, distance=max(1, round(0.75 / (ks[1] - ks[0]))))
    return p[np.argsort(-gain[p])][:top]


def triplet(n, gain):
    """The archive's choice: smallest distance from ratios 2/3 and 4/3."""
    best = None
    order = np.argsort(n)
    for c in combinations(order, 3):
        a, b, d = n[list(c)]
        err = math.hypot(a / b - 2 / 3, d / (2 * b) - 2 / 3)
        key = (err, np.linalg.norm([a - 10, b - 15, d - 20]), -gain[list(c)].mean())
        if best is None or key < best[0]:
            best = (key, np.array([a, b, d]))
    return best[1] if best else None


def slope(x, y):
    a = x @ y / (x @ x)
    return a, math.sqrt(np.mean((y - a * x) ** 2))


def run(ell, low, signal, top=12, ks=KS, bound=A_MAX):
    t = []
    for y in (low, signal):
        g, ab = scan(ell, y, ks=ks, bound=bound)
        p = wells(g, ks, top)
        t.append(triplet(ks[p] * LENGTH / (2 * math.pi), g[p]) if len(p) > 2 else None)
    if t[0] is None or t[1] is None:
        return None
    return (*slope(*t), *t)


def smooth(ell, y, degree=6):
    """Poisson fit, log mean = Chebyshev polynomial. No wave of any kind."""
    u = 2 * (ell - ell.min()) / np.ptp(ell) - 1
    D = np.polynomial.chebyshev.chebvander(u, degree)
    b = np.linalg.lstsq(D, np.log(y + 0.5), rcond=None)[0]
    for _ in range(100):
        m = np.exp(D @ b)
        step = np.linalg.solve(D.T @ (m[:, None] * D), D.T @ (y - m))
        b = b + step
        if np.abs(step).max() < 1e-11:
            return np.exp(D @ b)
    raise RuntimeError("no convergence")
