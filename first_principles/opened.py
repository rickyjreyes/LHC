"""Frozen tests on spectra that were opened before (P1 to P3), and the slope.

    python opened.py            writes results/opened.json
"""
import json
import sys
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np
from scipy.stats import chi2, norm

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "visualizations"))
from atlas import inputs, science as S  # noqa: E402  read-only, pinned by SHA256

import geometry as G  # noqa: E402
import wells as W  # noqa: E402

FILES = ("H1", "H2", "G1", "G2")
GRID = np.linspace(3.1, 40, 739)
PRED = json.loads((HERE / "predictions.json").read_text())


def cms(k, x, r):
    """Learn amplitude and phase on three files, score the fourth. Sum of four."""
    total = 0
    for f in FILES:
        c = s = 0
        X = np.concatenate([np.exp(1j * k * x[g]) for g in FILES if g != f])
        y = np.concatenate([r[g] - r[g].mean() for g in FILES if g != f])
        D = np.c_[X.real, X.imag]
        c, s = np.linalg.lstsq(D - D.mean(0), y, rcond=None)[0]
        t = c * np.cos(k * x[f]) + s * np.sin(k * x[f])
        z = r[f] - r[f].mean()
        t = t - t.mean()
        total += z @ z - (z - t) @ (z - t)
    return total


def p1():
    x, r = {}, {}
    for f in FILES:
        d = S.spectrum(f)
        x[f], r[f] = d["x"][d["keep"]], d["r"][d["keep"]]
    curve = np.array([cms(k, x, r) for k in GRID])
    rng = np.random.default_rng(1)
    out = {}
    for name, k in dict(geometric=PRED["k"]["cms_mass"], polarisation=PRED["polarisation_pair"]["cms_mass"],
                        recorded=G.K_CMS).items():
        got = cms(k, x, r)
        null = [cms(k, x, {f: rng.standard_normal(len(r[f])) for f in FILES}) for _ in range(2000)]
        # injection: relative amplitude 0.10 at this k, random phase, unit noise
        rec = []
        for _ in range(300):
            ph = rng.uniform(0, 2 * np.pi)
            y = {}
            for f in FILES:
                d = S.spectrum(f)
                y[f] = rng.standard_normal(len(x[f])) + 0.10 * np.sqrt(d["b"][d["keep"]]) * np.cos(k * x[f] - ph)
            rec.append(cms(k, x, y))
        cut = np.quantile(null, 0.99)
        out[name] = dict(k=k, gain=got, p_noise=(1 + np.sum(np.array(null) >= got)) / 2001,
                         percentile_of_all_k=float(np.mean(curve < got)),
                         power_at_amplitude_0p10=float(np.mean(np.array(rec) > cut)))
    out["best_k"] = float(GRID[curve.argmax()])
    out["curve"] = curve.tolist()
    return out


def wave_fit(x, y, k, d=6, n=None):
    """Poisson counts (or binomial, if n is given) with a wave of fixed k."""
    D = S.design(x, d)
    F = np.c_[D, np.cos(k * x), np.sin(k * x)]

    def run(M):
        def f(b):
            if n is None:
                m = np.exp(M @ b)
                return M.T @ (y - m), M.T @ (m[:, None] * M)
            p = 1 / (1 + np.exp(-M @ b))
            return M.T @ (y - n * p), M.T @ ((n * p * (1 - p))[:, None] * M)
        b0 = np.linalg.lstsq(M, np.log(y + .5), rcond=None)[0] if n is None else np.zeros(M.shape[1])
        b = S._newton(M, f, b0)
        e = M @ b
        return b, np.sum(y * e - (np.exp(e) if n is None else n * np.logaddexp(0, e)))
    b, l1 = run(F)
    _, l0 = run(D)
    return 2 * (l1 - l0), float(np.hypot(*b[-2:])), float(np.arctan2(-b[-1], b[-2]))


def p2():
    L = S.lhcb()
    x, sig, side = L["x"], L["window"], L["lower"] + L["upper"]
    curve = {r: [wave_fit(x, L[r], k)[0] for k in GRID] for r in ("window", "lower", "upper")}
    out = {}
    m = np.exp(S.design(x, 6) @ np.linalg.lstsq(S.design(x, 6), np.log(W.smooth(x, sig, 6)), rcond=None)[0])
    rng = np.random.default_rng(2)
    for name, k in dict(geometric=PRED["k"]["lhcb_q2"], polarisation=PRED["polarisation_pair"]["lhcb_q2"],
                        recorded=G.K_LHCB).items():
        T, A, psi = wave_fit(x, sig, k)
        Tc, Ac, _ = wave_fit(x, sig, k, n=sig + side)
        rec = [wave_fit(x, rng.poisson(m * np.exp(.10 * np.cos(k * x + rng.uniform(0, 6.283)))).astype(float), k)[0]
               for _ in range(200)]
        out[name] = dict(k=k, T=T, amplitude=A, phase=psi, p=float(chi2.sf(T, 2)),
                         percentile_of_all_k=float(np.mean(np.array(curve["window"]) < T)),
                         sidebands={r: wave_fit(x, L[r], k)[:2] for r in ("lower", "upper")},
                         signal_fraction=dict(T=Tc, amplitude=Ac, p=float(chi2.sf(Tc, 2))),
                         by_degree={d: wave_fit(x, sig, k, d)[:2] for d in range(4, 9)},
                         power_at_amplitude_0p10=float(np.mean(np.array(rec) > chi2.isf(.01, 2))))
    out["curve"] = {r: np.array(v).tolist() for r, v in curve.items()}
    return out


def line(m, at, half=0.015):
    """Counts in a window against the mean of two neighbours on the log axis."""
    u = np.log(m / at)
    n = np.sum(np.abs(u) < half)
    left, right = np.sum((u > -3 * half) & (u < -half)), np.sum((u > half) & (u < 3 * half))
    b = (left + right) / 2
    return n, b, (n - b) / np.sqrt(b + (left + right) / 4)


def p3():
    keep = []
    for name, at in PRED["lines_gev"].items():
        lo, hi = at * np.exp(-.045), at * np.exp(.045)
        if lo > 2 and hi < 120 and not any(lo < b and hi > a for a, b in S.CMS_MASKS):
            keep.append((name, at))
    M = np.concatenate([inputs.masses(f) for f in FILES])
    rows = [dict(name=a, gev=b, zip=None, **dict(zip(("n", "expected", "z"), map(float, line(M, b))))) for a, b in keep]
    for r in rows:
        r.pop("zip")
    stat = sum(r["z"] for r in rows) / np.sqrt(len(rows))
    rng = np.random.default_rng(3)
    pos = [v for v in np.exp(rng.uniform(np.log(2.1), np.log(40), 6000))
           if not any(v * np.exp(-.045) < b and v * np.exp(.045) > a for a, b in S.CMS_MASKS)]
    z = np.array([line(M, v)[2] for v in pos])
    null = np.array([rng.choice(z, len(rows)).sum() / np.sqrt(len(rows)) for _ in range(5000)])
    return dict(lines=rows, stouffer=float(stat), p_random_positions=float((1 + np.sum(null >= stat)) / 5001),
                p_gaussian=float(norm.sf(stat)), sd_of_random_z=float(z.std()))


def _toy(a):
    d, s = a
    ell, c = W.counts()
    rng = np.random.default_rng([d, s])
    o = W.run(ell, *[rng.poisson(W.smooth(ell, c[k], d)).astype(float) for k in ("low", "signal")])
    return [d, *(o[:2] if o else (np.nan, np.nan))]


def slope(n=250):
    ell, c = W.counts()
    curves, bounds, corr = {}, {}, {}
    for r in c:
        g, ab = W.scan(ell, c[r])
        s, _ = W.scan(ell, np.round(W.smooth(ell, c[r])))
        p = W.wells(g)
        curves[r] = dict(data=g.tolist(), smooth=s.tolist())
        bounds[r] = float(np.isclose(np.abs(ab[p]), W.A_MAX, atol=1e-4).any(1).mean())
        corr[r] = float(np.corrcoef(g, s)[0, 1])
    free = {}
    for name, kw in dict(top_6=dict(top=6), top_8=dict(top=8), top_10=dict(top=10), top_12=dict(top=12),
                         top_15=dict(top=15), bound_0p05=dict(bound=.05), bound_0p2=dict(bound=.2),
                         no_bound=dict(bound=None)).items():
        o = W.run(ell, c["low"], c["signal"], **kw)
        free[name] = [float(v) for v in o[:2]] if o else None
    with ProcessPoolExecutor(4) as ex:
        t = np.array(list(ex.map(_toy, [(d, s) for d in (5, 6, 7, 8) for s in range(n)], chunksize=10)))
    a, rm = W.run(ell, c["low"], c["signal"])[:2]
    toys = {}
    for d in (5, 6, 7, 8):
        v = t[t[:, 0] == d]
        toys[d] = dict(slope_quantiles_5_16_50_84_95=np.nanpercentile(v[:, 1], [5, 16, 50, 84, 95]).tolist(),
                       as_well_aligned=float(np.nanmean(v[:, 2] <= rm)),
                       both_slope_above_1p2_and_aligned=float(np.nanmean((v[:, 2] <= rm) & (v[:, 1] >= 1.2))),
                       slopes=v[:, 1].tolist())
    return dict(slope=float(a), rmse=float(rm), wells_at_bound=bounds, curve_correlation_with_smooth=corr,
                settings=free, toys=toys, curves=curves, ks=W.KS.tolist())


if __name__ == "__main__":
    jobs = dict(P1=p1, P2=p2, P3=p3, slope=slope)
    (HERE / "results").mkdir(exist_ok=True)
    for j in sys.argv[1:] or jobs:
        (HERE / f"results/{j}.json").write_text(json.dumps(jobs[j](), indent=1) + "\n")
        print(j, "done")
