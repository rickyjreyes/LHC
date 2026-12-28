"""Frozen tests on data not opened before (V1, V2), and on known masses (V3, V4). See PROTOCOL.md.

    python validate.py prepare  Standard Model rates and predictions. Reads no measurement. Needs flavio.
    python validate.py power    the same code on simulated measurements
    python validate.py open     reads the measurements once, writes data/validation.json and results/validation.json
"""
import json
import sys
from itertools import permutations
from pathlib import Path

import numpy as np
from scipy.stats import norm

import resonances as R
from resonances import HERE, P

FH = "LHCb B+->Kmumu FH 2014"
RATE = {"LHCb B0 K0": ("LHCb B0->Kmumu BR 2014", "B0->Kmumu"), "CDF B+ K+": ("CDF B+>Kmumu 2012", "B+->Kmumu"),
        "CDF B0 K0": ("CDF B0->Kmumu 2012", "B0->Kmumu"), "CDF Bs phi": ("CDF Bs->phimumu 2012", "Bs->phimumu")}
SKIP = {(1.1, 6), (1, 6), (0, 4.3), (15, 22), (15, 19)}           # bins that overlap narrower ones
MAIN = "--"                                                      # resonance solution used for the predictions
ASSUMED = {"FH": .10, "LHCb B0 K0": .15, "CDF B+ K+": .20, "CDF B0 K0": .35, "CDF Bs phi": .30}   # for power only
PDG = dict(zip(  # V3 and V4: names in the PDG table
    ["Bc(2S)/Bc", "eta_c(2S)/eta_c", "eta_b(2S)/eta_b", "h_b(1P)/eta_b", "h_b(2P)/h_b(1P)", "chi_b1(3P)/chi_b1(1P)",
     "h_c(1P)/eta_c", "Upsilon2(1D)/Upsilon"],
    [(100541, 541), (100441, 441), (100551, 551), (10553, 551), (110553, 10553), (220553, 20553),
     (10443, 441), (20555, 553)]))
RADIAL = {"pi": (100211, 211), "K": (100321, 321), "rho": (100113, 113), "omega": (100223, 223), "phi": (100333, 333),
          "K*": (100323, 323), "J/psi": (100443, 443), "Upsilon": (100553, 553), "eta_c": (100441, 441), "eta_b": (100551, 551),
          "Bc": (100541, 541), "N": (12212, 2212), "Delta": (32224, 2224), "Lambda": (23122, 3122),
          "electron to muon": (13, 11), "muon to tau": (15, 13)}


def _bins(name, part):
    import flavio
    m = flavio.Measurement[name]
    return m, sorted((p for p in m.all_parameters if part in p[0] and tuple(p[1:]) not in SKIP), key=lambda p: p[1])


def _sm(job):
    import flavio
    draw, bins = job
    par = flavio.default_parameters
    if draw is None:
        p = par.get_central_all()
    else:
        np.random.seed(draw)
        p = {k: v[0] if np.ndim(v) else v for k, v in par.get_random_all().items()}
    wc = flavio.WilsonCoefficients()
    return [flavio.classes.Observable[o].prediction_par(p, wc, q2min=max(a, .045), q2max=min(b, 22.8 if "phi" not in o else 18.8))
            for o, a, b in bins]


def scalar_fractions(edges):
    """Share of the B+ rate that is scalar if (S1) the excess at the psi(4160), (S2) the archived wave, is a scalar."""
    t, ix = P.theory()
    import retrospective as Q
    _, _, y, V = Q.data()
    keep = np.arange(ix["LHCb B+ K+"].start, ix["LHCb B+ K+"].stop)
    q, s = np.array(R.RESPONSE["B+->Kmumu"]["q2"]), np.array(R.RESPONSE["B+->Kmumu"]["sm"])
    m, w = R.STATE["psi(4160)"]

    def bump(lo, hi):
        x = np.linspace(max(lo, .05), min(hi, q[-1]), 401)
        return float(np.mean(m * m * w * w / ((m * m - x) ** 2 + m * m * w * w)) / np.interp(x, q, s).mean() * s[len(s) // 2])
    X = np.zeros((len(y), 2))
    X[keep, 0] = 1
    X[keep, 1] = [bump(*e) for e in t["edges"]["LHCb B+ K+"]]
    b, C, _ = P.fit(y, V, X, keep)
    add = b[1] * np.array([bump(*e) for e in edges])
    s1 = add / (b[0] + add)
    t2 = dict(t, edges={"LHCb B+ K+": edges})
    W = P.wave(t2, P.ARCHIVE["k"])
    a, ph = P.ARCHIVE["amplitude"], P.ARCHIVE["phase"]
    c = W[:, 0] * np.cos(ph) - W[:, 1] * np.sin(ph)
    return s1, a * (1 + c) / (1 + a * c), [float(b[1]), float(np.sqrt(C[1, 1]))]


def prepare():
    from concurrent.futures import ProcessPoolExecutor
    fh = _bins(FH, "FH")[1]
    fh = [[o, float(a), float(b)] for o, a, b in fh]
    sets = {n: [[o, float(a), float(b)] for o, a, b in _bins(m, "dBR/dq2")[1]] for n, (m, _) in RATE.items()}
    flat = [b for v in sets.values() for b in v]
    with ProcessPoolExecutor(4) as ex:
        fsm = ex.submit(_sm, (None, fh))
        rows = np.array(list(ex.map(_sm, [(None, flat)] + [(500 + i, flat) for i in range(60)])))
    edges = [b[1:] for b in fh]
    s1, s2, strength = scalar_fractions(edges)
    f0 = np.array(fsm.result())
    par = R.SOLUTIONS[MAIN]
    res = np.concatenate([R.ratio(RATE[n][1], [b[1:] for b in v], par) for n, v in sets.items()])
    rng = np.random.default_rng(4)
    dr = []
    for _ in range(60):
        q = {k: (abs(rng.normal(b, e)), 0, rng.normal(p, f), 0) for k, (b, e, p, f) in par.items()}
        dr.append(np.concatenate([R.ratio(RATE[n][1], [b[1:] for b in v], q) for n, v in sets.items()]))
    t, _ = P.theory()
    dens = {d: R.RESPONSE[d] for d in {v[1] for v in RATE.values()}}
    wave = []
    for n, v in sets.items():
        d = dens[RATE[n][1]]
        W = P.wave(dict(q2=d["q2"], edges={"LHCb B+ K+": [b[1:] for b in v]}, density={"B+->Kmumu": d["sm"]}), P.ARCHIVE["k"])
        wave += list(1 + P.ARCHIVE["amplitude"] * (W[:, 0] * np.cos(P.ARCHIVE["phase"]) - W[:, 1] * np.sin(P.ARCHIVE["phase"])))
    out = dict(FH=dict(bins=fh, vector=f0.tolist(), scalar_share_bump=s1.tolist(), scalar_share_wave=s2.tolist(), bump_strength=strength),
               rates=dict(sets=sets, sm=rows[0].tolist(), theory_cov=np.cov((rows[1:] / rows[0]).T).tolist(), resonances=res.tolist(),
                          resonances_cov=np.cov(np.array(dr).T).tolist(), archived_wave=wave),
               quarkonium=json.loads((HERE / "data/quarkonium.json").read_text())["ln_ratio"])
    (HERE / "predictions.json").write_text(json.dumps(out, indent=1) + "\n")
    for (o, a, b), v, x, z in zip(fh, f0, s1, s2):
        print(f"F_H {a:5.2f}-{b:5.2f}  vector {v:.3f}  scalar bump {x + (1 - x) * v:.3f}  scalar wave {z + (1 - z) * v:.3f}")
    i = 0
    for n, v in sets.items():
        for b in v:
            print(n, b[1:], "resonances %.3f  wave %.3f" % (res[i], wave[i]))
            i += 1


def test_fh(y, V, pred):
    """g = 0 for a vector, 1 for a scalar source, from F_H = F_SM + g f (1 - F_SM)."""
    f0 = np.array(pred["vector"])
    out = {}
    for name in ("bump", "wave"):
        x = np.array(pred["scalar_share_" + name]) * (1 - f0)
        C = np.linalg.inv(V)
        e = (x @ C @ x) ** -.5
        g = (x @ C @ (y - f0)) * e * e
        out[name] = dict(g=float(g), error=float(e), p_scalar=float(norm.cdf((g - 1) / e)), p_vector=float(norm.sf(g / e)))
    return out


def chi(y, V, shape, idx):
    N = np.zeros((len(y), len(idx)))
    for j, i in enumerate(idx):
        N[i, j] = shape[i]
    C = np.linalg.inv(V)
    b = np.linalg.solve(N.T @ C @ N, N.T @ C @ y)
    r = y - N @ b
    return float(r @ C @ r), b.tolist()


def index(sets):
    i, out = 0, []
    for v in sets.values():
        out.append(np.arange(i, i + len(v)))
        i += len(v)
    return out


def test_rates(y, E, pred, n=4000):
    """Gain of the resonance shape over the smooth one, with its probability under the smooth one."""
    idx = index(pred["sets"])
    m = len(y)
    one = np.ones(m)
    res, wav = np.array(pred["resonances"]), np.array(pred["archived_wave"])
    T = np.array(pred["theory_cov"])
    V = E + T * .7 ** 2
    U = V + np.array(pred["resonances_cov"]) * .7 ** 2
    stat = lambda z: chi(z, V, one, idx)[0] - chi(z, U, res, idx)[0]
    c0, b0 = chi(y, V, one, idx)
    base = sum(b0[j] * np.isin(np.arange(m), i) for j, i in enumerate(idx))
    L = np.linalg.cholesky(V)
    rng = np.random.default_rng(9)
    got = stat(y)
    null = np.array([stat(base + L @ rng.standard_normal(m)) for _ in range(n)])
    return dict(gain_resonances=got, p=float((1 + np.sum(null >= got)) / (n + 1)), chi2_smooth=c0, chi2_resonances=chi(y, U, res, idx)[0],
                chi2_archived_wave=chi(y, V, wav, idx)[0], bins=m, scales=b0, critical_gain_5_percent=float(np.quantile(null, .95)))


def test_quarkonium(obs, pred):
    """obs: {pair: ln mass ratio}. Predictions against exchanged predictions, and against one common ratio."""
    names = [p for p in PDG if p in obs]
    M = np.array([[pred[v][p] for p in names] for v in pred])
    mid, lo, hi = M.mean(0), M.min(0) * .9, M.max(0) * 1.1
    y = np.array([obs[p] for p in names])
    err = lambda x: float(np.sum(np.log(y / x) ** 2))
    all_ = [err(mid[list(q)]) for q in permutations(range(len(names)))]
    same = [i for i, p in enumerate(names) if p in ("Bc(2S)/Bc", "eta_c(2S)/eta_c", "eta_b(2S)/eta_b")]
    s = lambda q: float(np.sum(np.log(y[same] / mid[list(q)]) ** 2))
    strict = [s(q) for q in permutations(same)]
    common = np.exp(np.log(y).mean())
    return dict(pairs={p: dict(measured=float(a), predicted=float(b), low=float(c), high=float(d), inside=bool(c < a < d), k=float(2 * np.pi / a))
                       for p, a, b, c, d in zip(names, y, mid, lo, hi)},
                inside=int(np.sum((y > lo) & (y < hi))), typical_error=float(np.sqrt(err(mid) / len(y))),
                p_exchange=float(np.mean(np.array(all_) <= err(mid) + 1e-12)), p_exchange_2S=float(np.mean(np.array(strict) <= s(same) + 1e-12)),
                typical_error_common_ratio=float(np.sqrt(err(common) / len(y))))


def power():
    pred = json.loads((HERE / "predictions.json").read_text())
    rng = np.random.default_rng(2)
    f = pred["FH"]
    f0 = np.array(f["vector"])
    V = np.eye(len(f0)) * ASSUMED["FH"] ** 2
    out = {}
    for name in ("bump", "wave"):
        x = np.array(f["scalar_share_" + name])
        for truth, mean in dict(vector=f0, scalar=f0 + x * (1 - f0)).items():
            r = [test_fh(mean + ASSUMED["FH"] * rng.standard_normal(len(f0)), V, f)[name] for _ in range(1000)]
            out[f"V1 {name}, truth {truth}"] = dict(reject_scalar=float(np.mean([a["p_scalar"] < .01 for a in r])),
                                                    reject_vector=float(np.mean([a["p_vector"] < .01 for a in r])), error=r[0]["error"])
    q = pred["rates"]
    e = np.concatenate([np.full(len(v), ASSUMED[n]) for n, v in q["sets"].items()]) * .7
    L = np.linalg.cholesky(np.diag(e ** 2) + np.array(q["theory_cov"]) * .49)
    for truth, shape in dict(smooth=np.ones(len(e)), resonances=np.array(q["resonances"])).items():
        p = [test_rates(.7 * shape + L @ rng.standard_normal(len(e)), np.diag(e ** 2), q, 300)["p"] for _ in range(150)]
        out[f"V2 truth {truth}"] = dict(p_below_0p05=float(np.mean(np.array(p) < .05)))
    for k, v in out.items():
        print(k, v)
    (HERE / "results").mkdir(exist_ok=True)
    (HERE / "results/power.json").write_text(json.dumps(out, indent=1) + "\n")


def open_data():
    from particle import Particle
    pred = json.loads((HERE / "predictions.json").read_text())
    raw = {}
    m, obs = _bins(FH, "FH")
    assert [[o, float(a), float(b)] for o, a, b in obs] == pred["FH"]["bins"]
    y, V = P._covariance(m, obs)
    raw["FH"] = dict(value=y.tolist(), cov=V.tolist())
    ys, Es = [], []
    for n, (name, _) in RATE.items():
        m, obs = _bins(name, "dBR/dq2")
        assert [[o, float(a), float(b)] for o, a, b in obs] == pred["rates"]["sets"][n]
        a, b = P._covariance(m, obs)
        raw[n] = dict(value=a.tolist(), cov=b.tolist())
        ys.append(a)
        Es.append(b)
    mass = {}
    for i in {i for v in list(PDG.values()) + list(RADIAL.values()) for i in v}:
        try:
            q = Particle.from_pdgid(i)
            mass[str(i)] = [q.name, q.mass, q.mass_upper]
        except Exception as e:                                   # a missing state is reported, not replaced
            mass[str(i)] = [f"missing: {type(e).__name__}", None, None]
    raw["mass"] = mass
    (HERE / "data/validation.json").write_text(json.dumps(raw, indent=1) + "\n")
    results()


def results():
    raw, pred = (json.loads((HERE / f).read_text()) for f in ("data/validation.json", "predictions.json"))
    out = dict(V1=test_fh(np.array(raw["FH"]["value"]), np.array(raw["FH"]["cov"]), pred["FH"]))
    s = np.array(pred["rates"]["sm"])
    y = np.concatenate([raw[n]["value"] for n in RATE]) / s
    E = np.zeros((len(y), len(y)))
    for i, n in zip(index(pred["rates"]["sets"]), RATE):
        E[np.ix_(i, i)] = raw[n]["cov"]
    out["V2"] = dict(test_rates(y, E / np.outer(s, s), pred["rates"]), ratio=y.tolist(), error=np.sqrt(np.diag(E) / s ** 2).tolist())
    M = {int(k): v[1] for k, v in raw["mass"].items()}
    out["V3"] = test_quarkonium({p: float(np.log(M[a] / M[b])) for p, (a, b) in PDG.items() if M[a] and M[b]}, pred["quarkonium"])
    r = {n: M[a] / M[b] for n, (a, b) in RADIAL.items() if M[a] and M[b]}
    out["V4"] = dict(ratio=r, at_or_above_2=[n for n, v in r.items() if v >= 2], missing=[n for n in RADIAL if n not in r])
    ps = {"V1 bump scalar": out["V1"]["bump"]["p_scalar"], "V1 wave scalar": out["V1"]["wave"]["p_scalar"], "V2": out["V2"]["p"],
          "V3": out["V3"]["p_exchange"]}
    run = 0
    out["holm"] = {}
    for j, (k, p) in enumerate(sorted(ps.items(), key=lambda v: v[1])):
        run = max(run, min(1, (len(ps) - j) * p))
        out["holm"][k] = run
    (HERE / "results").mkdir(exist_ok=True)
    (HERE / "results/validation.json").write_text(json.dumps(out, indent=1) + "\n")
    print(json.dumps(out, indent=1))


if __name__ == "__main__":
    dict(prepare=prepare, power=power, open=open_data, results=results)[sys.argv[1]]()
