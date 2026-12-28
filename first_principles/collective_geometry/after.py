"""Looks taken after the frozen tests were opened. They decide nothing.

    python after.py             writes results/after.json
"""
import json

import numpy as np

import resonances as R
import retrospective as Q
import validate as V
from resonances import HERE, P

raw, pred, res = (json.loads((HERE / f).read_text()) for f in ("data/validation.json", "predictions.json", "results/validation.json"))
rng = np.random.default_rng(11)


def bounded():
    """F_H cannot be negative and the file lists midpoints of 68% intervals. Simulate that for a pure vector source."""
    f, y = pred["FH"], np.array(raw["FH"]["value"])
    C = np.array(raw["FH"]["cov"])
    e, f0 = np.sqrt(np.diag(C)), np.array(f["vector"])
    out = {}
    g = {n: [] for n in ("bump", "wave")}
    for _ in range(4000):
        z = f0 + e * rng.standard_normal(len(e))
        lo, hi = np.maximum(z - e, 0), np.maximum(z + e, .3 * e)
        t = V.test_fh((lo + hi) / 2, C, f)
        for n in g:
            g[n].append(t[n]["g"])
    for n in g:
        got = V.test_fh(y, C, f)[n]
        out[n] = dict(measured=got["g"], expected_for_vector=float(np.mean(g[n])), p_vector=float(np.mean(np.array(g[n]) >= got["g"])))
        d = []
        for i in range(len(y)):
            k = np.delete(np.arange(len(y)), i)
            h = {a: np.array(b)[k] if a != "bump_strength" and a != "bins" else b for a, b in f.items()}
            d.append(V.test_fh(y[k], C[np.ix_(k, k)], h)[n]["p_scalar"])
        out[n]["largest_p_scalar_without_one_bin"] = float(max(d))
    half = dict(f, scalar_share_wave=(np.array(f["scalar_share_wave"]) * .093 / .1817).tolist())
    out["wave at the smaller amplitude 0.093"] = V.test_fh(y, C, half)["wave"]
    return out


def rates():
    q = pred["rates"]
    s, y = np.array(q["sm"]), np.array(res["V2"]["ratio"])
    n = [len(v) for v in q["sets"].values()]
    E = np.zeros((len(y), len(y)))
    idx = V.index(q["sets"])
    for i, k in zip(idx, V.RATE):
        E[np.ix_(i, i)] = np.array(raw[k]["cov"]) / np.outer(s[i], s[i])
    T = np.array(q["theory_cov"]) * .49
    L, one, shape = np.linalg.cholesky(E + T), np.ones(len(y)), np.array(q["resonances"])
    scale = np.concatenate([np.full(m, b) for m, b in zip(n, res["V2"]["scales"])])
    U = E + T + np.array(q["resonances_cov"]) * .49
    gain = lambda z: V.chi(z, E + T, one, idx)[0] - V.chi(z, U, shape, idx)[0]
    r = np.array([gain(scale * shape / shape.mean() + L @ rng.standard_normal(len(y))) for _ in range(3000)])
    per = {k: V.chi(y[i], (E + T)[np.ix_(i, i)], one[i], [np.arange(len(i))])[0] - V.chi(y[i], U[np.ix_(i, i)], shape[i], [np.arange(len(i))])[0]
           for k, i in zip(V.RATE, idx)}
    # one free strength of the resonance pattern: 0 smooth, 1 as published
    N = np.zeros((len(y), len(idx) + 1))
    for j, i in enumerate(idx):
        N[i, j] = 1
        N[i, -1] = res["V2"]["scales"][j] * (shape[i] - 1)
    C = np.linalg.inv(E + T)
    cov = np.linalg.inv(N.T @ C @ N)
    b = cov @ N.T @ C @ y
    return dict(power_with_real_errors=float(np.mean(r > res["V2"]["critical_gain_5_percent"])),
                chance_of_gain_this_low_if_resonances=float(np.mean(r <= res["V2"]["gain_resonances"])), gain_per_set=per,
                strength=float(b[-1]), strength_error=float(np.sqrt(cov[-1, -1])), relative_errors=[float(np.mean(np.sqrt(np.diag(E))[i] / y[i])) for i in idx])


def strength_opened():
    """The same free strength in the data opened earlier."""
    t, ix, y, C0 = Q.data()
    shape = R.all_bins(R.SOLUTIONS["--"])
    out = {}
    for g, names in {"LHCb B+": ["LHCb B+ K+"], "CMS B+": ["CMS B+ K+"], "Bs": ["LHCb Bs phi"], "Lambda_b": ["LHCb Lb L"],
                     "K*": [n for n in P.SETS if P.SETS[n][2] == "K*"], "CMS B+, Bs, Lambda_b": ["CMS B+ K+", "LHCb Bs phi", "LHCb Lb L"]}.items():
        keep = np.concatenate([np.arange(ix[n].start, ix[n].stop) for n in names])
        N = np.zeros((len(y), len(names)))
        for j, n in enumerate(names):
            N[ix[n], j] = 1
        b, _, _ = P.fit(y, C0, N, keep)
        for _ in range(8):                                       # scale and strength together
            X = np.c_[N, (N @ b[:len(names)]) * (shape - 1)]
            b, W, _ = P.fit(y, C0, X, keep)
        out[g] = [float(b[-1]), float(np.sqrt(W[-1, -1]))]
    return out


def quarkonium():
    """V3 with the two states the PDG package lacks, from CMS arXiv:1902.00571 and Belle arXiv:1205.6351."""
    M = {int(k): v[1] for k, v in raw["mass"].items()}
    M[100541], M[100551] = 6871.0, 9999.0
    r = V.test_quarkonium({p: float(np.log(M[a] / M[b])) for p, (a, b) in V.PDG.items()}, pred["quarkonium"])
    return r


if __name__ == "__main__":
    out = dict(FH=bounded(), rates=rates(), strength_opened=strength_opened(), quarkonium=quarkonium())
    (HERE / "results/after.json").write_text(json.dumps(out, indent=1) + "\n")
    print(json.dumps(dict(out, quarkonium={k: v for k, v in out["quarkonium"].items()}), indent=1))
