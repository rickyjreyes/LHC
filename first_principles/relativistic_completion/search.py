"""What a five-sigma result would take, on synthetic data only (DERIVATION.md, Section 10). No collider data are read.

Counts in bins of x = ln m follow a smooth background times 1 + a cos(kx + phase). The fit has a free polynomial background and a free cosine and sine.
    q(k) = improvement of the weighted fit from the two wave terms: chi^2 with 2 degrees of freedom at fixed k, E q = 2 + N a^2 (1-R^2)/2
R^2 is the part of the wave that the polynomial absorbs. The scan over k is calibrated with toys and extended by the Gross-Vitells formula.
Also: how many lines of the threshold series a detector could separate.
python search.py   writes results/search.json   (about 20 s)"""
import json
from pathlib import Path

import numpy as np
from scipy.stats import chi2, norm

HERE = Path(__file__).parent
SIGMAS = {s: float(norm.sf(s)) for s in (3, 4, 5, 6)}
KS = np.linspace(2, 20, 181)


class Fit:
    def __init__(s, lo, hi, degree, bins=300, shape=None):
        s.x = np.linspace(np.log(lo), np.log(hi), bins + 1)
        s.x = (s.x[1:] + s.x[:-1]) / 2
        t = 2 * (s.x - s.x[0]) / (s.x[-1] - s.x[0]) - 1
        s.t, s.L = t, s.x[-1] - s.x[0]
        b = np.exp(-1.6 * t - .5 * t ** 2 if shape is None else shape(t))                # falling smooth spectrum
        s.b = b / b.sum()
        s.w = np.sqrt(s.b)
        P = np.linalg.qr(np.polynomial.chebyshev.chebvander(t, degree) * s.w[:, None])[0]
        s.P = P
        s.Q = []
        s.keep = []
        for k in KS:
            H = np.c_[np.cos(k * s.x), np.sin(k * s.x)] * s.w[:, None]
            R = H - P @ (P.T @ H)
            s.keep.append(float((R ** 2).sum() / (H ** 2).sum()))
            s.Q.append(np.linalg.qr(R)[0])
        s.Q = np.array(s.Q)

    def scan(s, y):
        """y: toys x bins, normalized residuals (n - N b)/sqrt(N b)."""
        c = np.einsum("kbi,tb->kti", s.Q, y)
        return (c ** 2).sum(-1)

    def toys(s, N, n, a=0., k=None, phase=0., rng=None, extra=None):
        mu = N * s.b * (1 + (a * np.cos(k * s.x + phase) if a else 0)) * (1 + (extra(s.t) if extra else 0))
        return (rng.poisson(mu, (n, len(mu))) - N * s.b) / np.sqrt(N * s.b)


def events(a, keep, u):
    """Events for an expected q equal to u."""
    return 2 * (u - 2) / (a * a * keep)


def scan_tail(q, u0=4.):
    """Expected number of upcrossings of u0 per scan, for the Gross-Vitells extension."""
    up = ((q[:-1] < u0) & (q[1:] >= u0)).sum(0).mean()
    return lambda u: chi2.sf(u, 2) + up * np.sqrt(u / u0) * np.exp(-(u - u0) / 2), float(up)


def solve(f, p, lo=5., hi=80.):
    for _ in range(80):
        m = (lo + hi) / 2
        lo, hi = (m, hi) if f(m) > p else (lo, m)
    return m


def lines(name):
    """Distances below threshold in units of the quantum energy w0: d/(2 E0). Lines that can be separated at resolution s: neighbours at least 2 s apart, the last 2 s from the threshold."""
    o = json.loads((HERE / "results" / f"threshold_{name}.json").read_text())
    d = sorted((x["distance"] for r in o["levels"] for x in r), reverse=True) if "levels" in o else sorted((x * x for x in o["strengths"] if x > 0), reverse=True)
    d = [float(x / 2 / o["E0"]) for x in d if x < o["E0"]]
    need = [min([d[j] / 2] + [(d[i] - d[i + 1]) / 2 for i in range(j)]) for j in range(4)]
    return dict(distances=d[:6], resolution_for=dict(zip(("one", "two", "three", "four"), need)))


def main():
    rng = np.random.default_rng(20261231)
    out = dict(one_sided_p=SIGMAS, setup=dict(k_range=[2, 20], bins=300))
    f = Fit(2, 120, 7)
    null = f.scan(f.toys(1e6, 6000, rng=rng))
    tail, up = scan_tail(null)
    m = null.max(0)
    grid = [8., 10., 12., 14., 16.]
    out["calibration"] = dict(toys=6000, upcrossings=up, local={str(u): [float((null[50] > u).mean()), float(chi2.sf(u, 2))] for u in (4., 6., 9.)},
                              scan={str(u): [float((m > u).mean()), float(tail(u))] for u in grid},
                              threshold={str(s): dict(local=float(chi2.isf(p, 2)), scanned=solve(tail, p)) for s, p in SIGMAS.items()})
    ks = dict(P=7.013, CMS=7.026)
    rows = []
    for rng_name, lo, hi in (("2 to 120 GeV", 2, 120), ("1 to 4.4 GeV", 1.0, 4.4)):
        for deg in (3, 5, 7, 9):
            g = Fit(lo, hi, deg)
            keep = float(np.interp(ks["P"], KS, g.keep))
            for a in (.003, .01, .03, .1):
                rows.append(dict(range=rng_name, degree=deg, amplitude=a, kept=keep, local5=events(a, keep, out["calibration"]["threshold"]["5"]["local"]), scanned5=events(a, keep, out["calibration"]["threshold"]["5"]["scanned"])))
    out["events_for_five_sigma"] = rows
    a, N = .02, 1.5e5
    keep = float(np.interp(7.013, KS, f.keep))
    inj = f.scan(f.toys(N, 2000, a, 7.013, .7, rng))
    best = KS[inj.argmax(0)]
    out["injection"] = dict(amplitude=a, events=N, expected_q=2 + N * a * a * keep / 2, mean_q=float(inj[np.abs(KS - 7.013).argmin()].mean()), k_mean=float(best.mean()), k_spread=float(best.std()),
                            five_sigma_local=float((inj[np.abs(KS - 7.013).argmin()] > out["calibration"]["threshold"]["5"]["local"]).mean()))
    wrong = lambda t: .01 * np.cos(9 * np.arccos(np.clip(t, -1, 1)))                                        # a 1% shape outside the fitted family, no wave
    out["wrong_background"] = [dict(events=n, size=.01, false_five_sigma=float((f.scan(f.toys(n, 1000, rng=rng, extra=wrong)).max(0) > out["calibration"]["threshold"]["5"]["scanned"]).mean())) for n in (1e5, 1e6, 3e6, 1e7)]
    out["lines"] = {n: lines(n) for n in ("one_1p_box", "one_0m_box", "two_1p_box", "nine_1p_box")}
    return out


if __name__ == "__main__":
    o = main()
    (HERE / "results" / "search.json").write_text(json.dumps(o, indent=1) + "\n")
    for k in ("calibration", "injection", "wrong_background", "lines"):
        print(k, json.dumps(o[k]))
    for r in o["events_for_five_sigma"]:
        if r["amplitude"] == .01:
            print({k: (float("%.3g" % v) if isinstance(v, float) else v) for k, v in r.items()})
