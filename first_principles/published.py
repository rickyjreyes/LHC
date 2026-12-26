"""Frozen tests on published branching fractions (P4, P5). Needs flavio.

    python published.py sm      Standard Model rates. Reads no measurement.
    python published.py test    the same code on simulated measurements
    python published.py open    reads the measurements once, writes results
"""
import csv
import json
import sys
from pathlib import Path

import numpy as np
from scipy.stats import chi2, norm

import geometry as G

HERE = Path(__file__).resolve().parent
PRED = json.loads((HERE / "predictions.json").read_text())
SETS = {  # name: (flavio measurement, decay, group)
    "LHCb B0 K*0": ("LHCb B0->K*mumu BR 2016", "B0->K*mumu", "K*"),
    "LHCb B+ K*+": ("LHCb B+->K*mumu BR 2014", "B+->K*mumu", "K*"),
    "CMS B0 K*0": ("CMS B->K*mumu 2013 combined with 2015 BR", "B0->K*mumu", "K*"),
    "CDF B0 K*0": ("CDF B0->K*mumu BR 2012", "B0->K*mumu", "K*"),
    "LHCb B+ K+": ("LHCb B+->Kmumu BR 2014", "B+->Kmumu", "other"),
    "CMS B+ K+": ("CMS B+->Kmumu BR 2024", "B+->Kmumu", "other"),
    "LHCb Bs phi": ("LHCb Bs->phimumu BR 2021", "Bs->phimumu", "other"),
    "LHCb Lb L": ("LHCb Lambdab->Lambdamumu 2015 BR", "Lambdab->Lambdamumu", "other"),
}
WIDE = {(1.1, 6), (1, 6), (0, 4.3), (15, 19), (15, 22), (15, 20)}   # overlap narrower bins
ARCHIVE = dict(k=G.K_LHCB, phase=2.007123879504929, amplitude=0.18166269221099066)  # PR 13, signal window, degree 6
DRAWS = 80


def bins(name):
    import flavio
    m = flavio.Measurement[SETS[name][0]]
    obs = sorted((p for p in m.all_parameters if "dBR/dq2" in p[0] and tuple(p[1:]) not in WIDE),
                 key=lambda p: p[1])
    return m, obs


def _rates(job):
    """Binned rates and fine curves for one draw of the theory inputs."""
    import flavio
    names, draw, c9 = job
    wc = flavio.WilsonCoefficients()
    if c9:
        wc.set_initial({"C9_bsmumu": c9}, 4.8)
    par = flavio.default_parameters
    p = par.get_central_all() if draw is None else None
    if draw is not None:
        np.random.seed(draw)
        p = {k: v[0] if np.ndim(v) else v for k, v in par.get_random_all().items()}
    out = []
    for n in names:
        for o in bins(n)[1]:
            f = flavio.classes.Observable[o[0]].prediction_par(p, wc, q2min=max(o[1], .045), q2max=o[2])
            out.append(f)
    return np.array(out, float)


def _density(job):
    import flavio
    decay, q = job
    return [flavio.sm_prediction(f"dBR/dq2({decay})", q2=v) for v in q]


def sm():
    from concurrent.futures import ProcessPoolExecutor
    names = list(SETS)
    edges = {n: [list(map(float, o[1:])) for o in bins(n)[1]] for n in names}
    q = np.exp(np.linspace(np.log(.05), np.log(22.8), 240))
    decays = sorted({v[1] for v in SETS.values()})
    top = {"B0->K*mumu": 19.2, "B+->K*mumu": 19.2, "Bs->phimumu": 18.8, "Lambdab->Lambdamumu": 20.2}
    with ProcessPoolExecutor(4) as ex:
        base = ex.submit(_rates, (names, None, 0))
        np9 = ex.submit(_rates, (names, None, -1.0))
        dens = list(ex.map(_density, [(d, q[q < top.get(d, 22.8)]) for d in decays]))
        draws = np.array(list(ex.map(_rates, [(names, 100 + i, 0) for i in range(DRAWS)])))
        base, np9 = base.result(), np9.result()
    out = dict(edges=edges, sm=base.tolist(), c9_minus_1=np9.tolist(), draws=(draws / base).tolist(), q2=q.tolist(),
               density={d: list(map(float, v)) for d, v in zip(decays, dens)})
    (HERE / "data").mkdir(exist_ok=True)
    (HERE / "data/standard_model.json").write_text(json.dumps(out) + "\n")


def theory():
    t = json.loads((HERE / "data/standard_model.json").read_text())
    i, ix = 0, {}
    for n, e in t["edges"].items():
        ix[n] = slice(i, i + len(e))
        i += len(e)
    return t, ix


def wave(t, k):
    """Bin averages of cos and sin(k ln q2), weighted with the SM rate."""
    q = np.array(t["q2"])
    out = []
    for n, e in t["edges"].items():
        d = np.array(t["density"][SETS[n][1]])
        x = q[:len(d)]
        for lo, hi in e:
            g = np.exp(np.linspace(np.log(max(lo, x[0])), np.log(min(hi, x[-1])), 200))
            w = np.interp(np.log(g), np.log(x), d) * g
            out.append([np.sum(w * np.cos(k * np.log(g))) / w.sum(), np.sum(w * np.sin(k * np.log(g))) / w.sum()])
    return np.array(out)


def fit(y, cov, X, keep):
    """Generalised least squares."""
    C = np.linalg.inv(cov[np.ix_(keep, keep)])
    A = X[keep]
    V = np.linalg.inv(A.T @ C @ A)
    b = V @ A.T @ C @ y[keep]
    r = y[keep] - A @ b
    return b, V, float(r @ C @ r)


def analyse(y, cov, group):
    """y = measured / SM. One free scale per data set."""
    t, ix = theory()
    names = [n for n in SETS if group == "all" or SETS[n][2] == group]
    keep = np.concatenate([np.arange(ix[n].start, ix[n].stop) for n in names])
    N = np.zeros((len(y), len(names)))
    for j, n in enumerate(names):
        N[ix[n], j] = 1
    b0, _, c0 = fit(y, cov, N, keep)
    base = N @ b0                                    # waves multiply the fitted scale
    out = dict(bins=len(keep), chi2_scale_only=c0, p_scale_only=float(chi2.sf(c0, len(keep) - len(names))),
               scales=dict(zip(names, b0)))

    def add(name, cols, one_sided=False):
        X = np.c_[N, base[:, None] * cols]
        b, V, c = fit(y, cov, X, keep)
        j = len(names)
        r = dict(gain=c0 - c, values=b[j:].tolist(), errors=np.sqrt(np.diag(V))[j:].tolist())
        if cols.shape[1] == 2:
            r.update(amplitude=float(np.hypot(*b[j:])), phase=float(np.arctan2(-b[j + 1], b[j])),
                     p=float(chi2.sf(c0 - c, 2)))
        else:
            z = b[j] / np.sqrt(V[j, j])
            r["p"] = float(norm.sf(z) if one_sided else 2 * norm.sf(abs(z)))
        out[name] = r
    W = wave(t, G.K_LHCB)

    def fixed(ph):
        return (W[:, 0] * np.cos(ph) - W[:, 1] * np.sin(ph))[:, None]
    add("archived_wave", fixed(ARCHIVE["phase"]), True)
    add("cms_phase", fixed(G.PHASE_LHCB), True)
    add("recorded_k_free_phase", W)
    add("geometric", wave(t, PRED["k"]["lhcb_q2"]))
    mid = np.concatenate([[np.log(np.sqrt(max(lo, .05) * hi)) for lo, hi in e] for e in t["edges"].values()])
    add("tilt", mid[:, None] / 2)
    add("C9", (np.array(t["c9_minus_1"]) / np.array(t["sm"]) - 1)[:, None])
    ks = np.linspace(1.5, 12, 211)
    curve = []
    for k in ks:
        X = np.c_[N, base[:, None] * wave(t, k)]
        curve.append(c0 - fit(y, cov, X, keep)[2])
    out["scan"] = dict(k=ks.tolist(), gain=curve)
    out["geometric"]["percentile_of_all_k"] = float(np.mean(np.array(curve) < out["geometric"]["gain"]))
    return out


def theory_cov():
    t, _ = theory()
    return np.cov(np.array(t["draws"]).T)


def test():
    """Synthetic measurements with 8% errors. Checks bias, false alarms, power."""
    t, ix = theory()
    n = len(t["sm"])
    T = theory_cov()
    cov = T + np.diag(np.full(n, .08 ** 2))
    L = np.linalg.cholesky(cov)
    rng = np.random.default_rng(5)
    for A in (0, .18):
        W = wave(t, G.K_LHCB)
        s = 1 + A * (W[:, 0] * np.cos(ARCHIVE["phase"]) - W[:, 1] * np.sin(ARCHIVE["phase"]))
        o = [analyse(s + L @ rng.standard_normal(n), cov, "K*") for _ in range(60)]
        v = np.array([r["archived_wave"]["values"][0] for r in o])
        print("injected", A, "mean", v.mean().round(3), "sd", v.std().round(3), "error",
              round(o[0]["archived_wave"]["errors"][0], 3), "p<0.01:", np.mean([r["archived_wave"]["p"] < .01 for r in o]),
              "geometric p<0.01:", np.mean([r["geometric"]["p"] < .01 for r in o]))


def open_data():
    t, ix = theory()
    y, blocks, rows = [], [], []
    for n in SETS:
        m, obs = bins(n)
        c, e = _covariance(m, obs)
        for o, v, s in zip(obs, c, np.sqrt(np.diag(e))):
            rows.append([n, SETS[n][1], o[1], o[2], v, s, m.inspire])
        y.append(c)
        blocks.append(e)
    with open(HERE / "data/published.csv", "w", newline="") as f:
        w = csv.writer(f, lineterminator="\n")
        w.writerow(["set", "decay", "q2_low", "q2_high", "dBR_dq2", "error", "inspire"])
        w.writerows(rows)
    n = len(t["sm"])
    E = np.zeros((n, n))
    for s, e in zip(ix.values(), blocks):
        E[s, s] = e
    np.savetxt(HERE / "data/published_covariance.csv", E, delimiter=",", fmt="%.6e")
    results()


def _covariance(m, obs):
    """Central values and covariance from 20,000 draws of flavio's likelihood."""
    np.random.seed(7)
    d = m.get_random_all(size=20000)
    X = np.array([d[o] for o in obs], float)
    return np.array([m.get_central(o) for o in obs], float), np.atleast_2d(np.cov(X))


def results():
    t, _ = theory()
    s = np.array(t["sm"])
    y = np.array([float(r["dBR_dq2"]) for r in csv.DictReader(open(HERE / "data/published.csv"))]) / s
    E = np.loadtxt(HERE / "data/published_covariance.csv", delimiter=",") / np.outer(s, s)
    out = {g: analyse(y, E + theory_cov(), g) for g in ("K*", "other", "all")}
    out["LHCb K* only"] = {n: None for n in ()}
    out["ratio_to_sm"] = y.tolist()
    out["ratio_error"] = np.sqrt(np.diag(E)).tolist()
    (HERE / "results").mkdir(exist_ok=True)
    out.pop("LHCb K* only")
    (HERE / "results/published.json").write_text(json.dumps(out, indent=1) + "\n")


if __name__ == "__main__":
    dict(sm=sm, test=test, open=open_data, results=results)[sys.argv[1]]()
