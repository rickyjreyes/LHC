"""The sqrt(6) candidate in the opened CMS dimuon spectra, tested as a claim about the data.

    ATLAS_CMS=... python sqrt6.py       writes results/sqrt6.json. Data are read only.

Retrospective: 7.0258 was found in these spectra. Three questions: can the data tell 2 pi/ln sqrt(6) from its
neighbours, does the best frequency depend on the background model, and do features at m have
partners at q m for q = sqrt(6) more than for other q.
"""
import json
import sys
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE.parent), str(HERE.parents[1] / "visualizations")]
from atlas import science as S                                  # noqa: E402

FILES = ("H1", "H2", "G1", "G2")
KS = np.arange(3.0, 9.51, .05)
ROOT6 = 2 * np.pi / np.log(6 ** .5)
RECORDED = 7.025820


def data():
    out = {}
    for f in FILES:
        d = S.spectrum(f)
        out[f] = (d["x"][d["keep"]], d["n"][d["keep"]], d["r"][d["keep"]])
    return out


def poisson(D, y, b0=None):
    def f(b):
        m = np.exp(D @ b)
        return D.T @ (y - m), D.T @ (m[:, None] * D)
    b = S._newton(D, f, np.linalg.lstsq(D, np.log(y + .5), rcond=None)[0] if b0 is None else b0)
    m = np.exp(D @ b)
    return b, float(2 * np.sum(y * (D @ b) - m)), m


def curve(job):
    """Likelihood gain of a wave with free size and phase in one file, for each k, at one background degree."""
    name, d = job
    x, y, _ = data()[name]
    D = S.design(x, d)
    _, l0, m = poisson(D, y)
    over = float(np.sum((y - m) ** 2 / m) / (len(y) - D.shape[1]))
    g = [poisson(np.c_[D, np.cos(k * x), np.sin(k * x)], y)[1] - l0 for k in KS]
    return name, d, over, g


def peak(g):
    i = int(np.clip(np.argmax(g), 1, len(KS) - 2))
    a, b, c = g[i - 1], g[i], g[i + 1]
    h = KS[1] - KS[0]
    curv = (a - 2 * b + c) / h ** 2
    return float(KS[i] + h * (a - c) / (2 * (a - 2 * b + c))), float(np.sqrt(-2 / curv)) if curv < 0 else None


def partners():
    """Product of residuals at m in one file and at q m in another, summed over all pairs of different files."""
    d = data()
    lnq = np.linspace(.15, 1.9, 351)
    z = {}
    for f, (x, _, r) in d.items():
        z[f] = (x, r - r.mean())

    def corr(z):
        out = np.zeros(len(lnq))
        for i, u in enumerate(lnq):
            n = s = 0
            for f in FILES:
                for g in FILES:
                    if f == g:
                        continue
                    x, a = z[f]
                    X, b = z[g]
                    j = np.searchsorted(X, x + u)
                    ok = (j > 0) & (j < len(X))
                    ok[ok] &= (X[j[ok]] - X[j[ok] - 1]) < .02                          # not across a removed window
                    w = np.where(X[j[ok]] - x[ok] - u < x[ok] + u - X[j[ok] - 1], j[ok], j[ok] - 1)
                    s += np.sum(a[ok] * b[w])
                    n += ok.sum()
            out[i] = s / np.sqrt(n)
        return out
    return lnq, corr(z)


if __name__ == "__main__":
    jobs = [(f, d) for d in (5, 6, 7, 8) for f in FILES]
    with ProcessPoolExecutor(4) as ex:
        res = list(ex.map(curve, jobs))
    out = dict(k=KS.tolist(), root6=ROOT6, recorded=RECORDED, difference=RECORDED - ROOT6, degree={})
    for d in (5, 6, 7, 8):
        rows = {f: (o, np.array(g)) for f, e, o, g in res if e == d}
        each = {f: peak(g / o)[0] for f, (o, g) in rows.items()}
        total = sum(g / o for o, g in rows.values())
        k, e = peak(total)
        i = np.interp([ROOT6, RECORDED], KS, total)
        v = np.array(list(each.values()))
        out["degree"][d] = dict(best_k=k, error=e, each=each, scatter_error=float(v.std(ddof=1) / 2), curve=total.tolist(),
                                gain_root6=float(i[0]), gain_recorded=float(i[1]), gain_best=float(total.max()),
                                overdispersion={f: o for f, (o, _) in rows.items()})
        print(d, "best k %.3f +- %.3f" % (k, e or 0), {f: round(v, 2) for f, v in each.items()},
              "scatter error %.3f" % out["degree"][d]["scatter_error"], "gain at root6, recorded, best:",
              i.round(2), round(total.max(), 2))
    # the residuals of the recorded analysis, with its own background
    each, total = {}, 0
    for f, (x, _, r) in data().items():
        D = np.ones((len(x), 1))
        s0 = np.sum((r - r.mean()) ** 2)
        g = []
        for k in KS:
            A = np.c_[D, np.cos(k * x), np.sin(k * x)]
            g.append(s0 - np.sum((r - A @ np.linalg.lstsq(A, r, rcond=None)[0]) ** 2))
        g = np.array(g) / (s0 / (len(r) - 1))
        each[f], total = peak(g)[0], total + g
    k, e = peak(total)
    sc = float(np.std(list(each.values()), ddof=1) / 2)
    i = np.interp([ROOT6, RECORDED], KS, total)
    need = {n: float((3 * v / (RECORDED - ROOT6)) ** 2) for n, v in dict(fit=e, scatter=sc).items()}
    out["recorded_residuals"] = dict(best_k=k, error=e, each=each, scatter_error=sc, curve=total.tolist(), gain_root6=float(i[0]),
                                     gain_recorded=float(i[1]), gain_best=float(total.max()), data_needed_for_3_errors=need)
    print("recorded residuals: best k %.3f +- %.3f, scatter error %.3f" % (k, e, sc), {f: round(v, 2) for f, v in each.items()},
          "gain root6, recorded, best", i.round(2), round(total.max(), 2), "times the data for 3 errors:", need)
    x, y, _ = data()["H1"]
    D = S.design(x, 6)
    g1 = poisson(np.c_[D, np.cos(RECORDED * x), np.sin(RECORDED * x)], y)[1]
    g2 = poisson(np.c_[D, np.cos(RECORDED / 2 * 2 * x), np.sin(RECORDED / 2 * (2 * x))], y)[1]
    out["mass_and_mass_squared"] = dict(difference_in_likelihood=g1 - g2)
    lnq, c = partners()
    out["partners"] = dict(lnq=lnq.tolist(), score=c.tolist())
    for q in (6 ** .5, 6, 3, 2, 1.5):
        v = np.interp(np.log(q), lnq, c)
        print("partner score at q=%.3f: %.2f, larger at %.0f%% of other q" % (q, v, 100 * np.mean(c > v)))
        out["partners"][f"q={q:.4f}"] = dict(score=float(v), fraction_larger=float(np.mean(c > v)))
    near = (lnq > .7) & (lnq < 1.15)
    j = np.flatnonzero(near)[np.argmax(c[near])]
    wide = np.exp(lnq[near & (c > c[j] / 2)][[0, -1]])
    out["partners"].update(local_peak_q=float(np.exp(lnq[j])), local_peak_score=float(c[j]), half_height_q=wide.tolist())
    print("peak near sqrt6: q = %.3f, score %.1f, half height %s" % (np.exp(lnq[j]), c[j], wide.round(2)))
    print("best q", np.exp(lnq[c.argmax()]).round(3), c.max().round(2))
    print(out["mass_and_mass_squared"])
    (HERE / "results").mkdir(exist_ok=True)
    (HERE / "results/sqrt6.json").write_text(json.dumps(out) + "\n")
