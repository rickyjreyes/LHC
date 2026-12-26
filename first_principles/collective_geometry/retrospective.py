"""Already opened branching fractions, refitted with the measured resonances included.

    python retrospective.py     writes results/retrospective.json

Retrospective: the data, the 4e-5 wave and the excess near 17.5 GeV2 were known beforehand, and the
resonance parameters come from the same LHCb B+ -> K+ mu mu events. Only CMS, Bs and Lambda_b are separate.
"""
import csv
import json
from concurrent.futures import ProcessPoolExecutor

import numpy as np
from scipy.stats import chi2, norm

import resonances as R
from resonances import HERE, P

OPEN = HERE.parent
K_OTHER, K_SLOPE = P.PRED["k"]["lhcb_q2"], P.G.K_LHCB
K = np.linspace(1.5, 12, 211)


def data():
    t, ix = P.theory()
    s = np.array(t["sm"])
    y = np.array([float(r["dBR_dq2"]) for r in csv.DictReader(open(OPEN / "data/published.csv"))]) / s
    E = np.loadtxt(OPEN / "data/published_covariance.csv", delimiter=",") / np.outer(s, s)
    return t, ix, y, E + P.theory_cov()


def study(names, shape, extra=None):
    """Scale per set times `shape`, then a wave of free phase at each k on top of it."""
    t, ix, y, V = data()
    if extra is not None:
        V = V + extra
    keep = np.concatenate([np.arange(ix[n].start, ix[n].stop) for n in names])
    N = np.zeros((len(y), len(names)))
    for j, n in enumerate(names):
        N[ix[n], j] = shape[ix[n]]
    b, _, c0 = P.fit(y, V, N, keep)
    base = N @ b

    def gain(k):
        return c0 - P.fit(y, V, np.c_[N, base[:, None] * P.wave(t, k)], keep)[2]
    w = P.wave(t, K_SLOPE)
    ph = P.ARCHIVE["phase"]
    col = (w[:, 0] * np.cos(ph) - w[:, 1] * np.sin(ph))[:, None]
    B, C, c1 = P.fit(y, V, np.c_[N, base[:, None] * col], keep)
    a, e = B[-1], np.sqrt(C[-1, -1])
    dof = len(keep) - N.shape[1]
    g = {str(k): gain(k) for k in (K_OTHER, K_SLOPE)}
    curve = np.array([gain(k) for k in K])
    return dict(chi2=c0, dof=dof, p=float(chi2.sf(c0, dof)), scales=dict(zip(names, b[:len(names)].tolist())),
                wave={k: dict(gain=v, p=float(chi2.sf(v, 2)), beaten_by=float(np.mean(curve > v))) for k, v in g.items()},
                archived=dict(amplitude=float(a), error=float(e), p=float(norm.sf(a / e))), curve=curve.tolist())


ABOVE = ("psi(3770)", "psi(4040)", "psi(4160)", "psi(4415)")


def shapes():
    one = np.ones(len(data()[2]))
    s = {"smooth": (one, None)}
    for k, par in R.SOLUTIONS.items():
        s["resonances " + k] = (R.all_bins(par), R.spread(par))
    par = R.SOLUTIONS["--"]
    s["above 3.75 GeV only"] = (R.all_bins(par, only=ABOVE), R.spread(par, only=ABOVE))
    s["J/psi and psi(2S) only"] = (R.all_bins(par, only=("J/psi", "psi(2S)")), R.spread(par, only=("J/psi", "psi(2S)")))
    s["psi(4160) alone, 2013"] = (R.all_bins(R.FIRST), R.spread(R.FIRST))
    return s


def predicted_curve(names, shape, scales):
    """Wave gain at each k that the resonances alone would produce, without noise, against the smooth fit."""
    t, ix, _, V = data()
    keep = np.concatenate([np.arange(ix[n].start, ix[n].stop) for n in names])
    N = np.zeros((len(shape), len(names)))
    for j, n in enumerate(names):
        N[ix[n], j] = 1
    y = shape * (N @ np.array([scales[n] for n in names]))
    b, _, c0 = P.fit(y, V, N, keep)
    return np.array([c0 - P.fit(y, V, np.c_[N, (N @ b)[:, None] * P.wave(t, k)], keep)[2] for k in K])


def displaced(d):
    """Controls: the pattern above 3.75 GeV moved by d in ln q2."""
    other = [n for n in P.SETS if P.SETS[n][2] == "other"]
    s = R.all_bins(R.SOLUTIONS["--"], shift=d, only=ABOVE)
    out = [float(d)]
    t, ix, y, V = data()
    for names in (other, other[1:]):
        keep = np.concatenate([np.arange(ix[n].start, ix[n].stop) for n in names])
        N = np.zeros((len(y), len(names)))
        for j, n in enumerate(names):
            N[ix[n], j] = s[ix[n]]
        out.append(P.fit(y, V, N, keep)[2])
    return out


def job(a):
    g, names, s, shape, cov = a
    return f"{g} | {s}", study(names, shape, None if cov is None else cov * .65 ** 2)


if __name__ == "__main__":
    other = [n for n in P.SETS if P.SETS[n][2] == "other"]
    groups = {"other": other, "without LHCb B+ K+": other[1:], "K*": [n for n in P.SETS if P.SETS[n][2] == "K*"],
              "LHCb B+ K+": other[:1]}
    sh = shapes()
    with ProcessPoolExecutor(4) as ex:
        out = dict(ex.map(job, [(g, n, s, *v) for g, n in groups.items() for s, v in sh.items()]))
        ctl = list(ex.map(displaced, np.linspace(-.24, .16, 41)))
    for k, r in out.items():
        w = r["wave"]
        a, b = w[str(K_OTHER)], w[str(K_SLOPE)]
        print(f"{k:45s} chi2 {r['chi2']:6.1f}/{r['dof']} p {r['p']:.1e} | k=6.86 gain {a['gain']:5.1f} p {a['p']:.1e} | k=3.51 gain "
              f"{b['gain']:5.1f} p {b['p']:.1e} | archived {r['archived']['amplitude']:+.3f}+-{r['archived']['error']:.3f}")
    out["displaced"] = ctl
    print("displaced control: best shift, with / without LHCb B+:", [round(min(ctl, key=lambda c: c[i])[0], 3) for i in (1, 2)])
    s = sh["resonances --"][0]
    pred = predicted_curve(other, s, out["other | resonances --"]["scales"])
    seen = np.array(out["other | smooth"]["curve"])
    out["gain_curve"] = dict(k=K.tolist(), predicted=pred.tolist(), observed=seen.tolist(), correlation=float(np.corrcoef(pred, seen)[0, 1]))
    print("gain curve against k: correlation of resonance prediction and data %.3f" % out["gain_curve"]["correlation"])
    (HERE / "results").mkdir(exist_ok=True)
    (HERE / "results/retrospective.json").write_text(json.dumps(out, indent=1) + "\n")
