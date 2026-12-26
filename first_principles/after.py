"""Look at the other decay channels after the frozen tests. Decides nothing.

    python after.py             writes results/after.json
"""
import csv
import json

import numpy as np
from scipy.stats import chi2

import geometry as G
import published as P


def koide():
    """The eight ratios of the Koide paper against the recorded CMS frequency."""
    fam = np.log([1.5 ** .5, 2 ** .5, 1.5, 3 ** .5, 2, 6 ** .5, 3, 6])
    u = np.linspace(0, np.log(6), 20001)
    near = np.abs(u[:, None] - fam).min(1)
    peaks = 2 * np.pi / np.array([6.56, 7.41])        # best k of single CMS files, lowest and highest
    tol = dict(exact_distance=float(abs(2 * np.pi / G.K_CMS - np.log(6) / 2)), spread_of_files=float(-np.diff(peaks)[0] / 2))
    return dict(k_mass=4 * np.pi / np.log(6), k_q2=2 * np.pi / np.log(6), ratio_range_of_files=np.exp(peaks).tolist(),
                chance={k: float(np.mean(near < v)) for k, v in tol.items()}, tolerance=tol)


def main():
    t, ix = P.theory()
    s = np.array(t["sm"])
    rows = list(csv.DictReader(open(P.HERE / "data/published.csv")))
    y = np.array([float(r["dBR_dq2"]) for r in rows]) / s
    lo, hi = (np.array([float(r[c]) for r in rows]) for c in ("q2_low", "q2_high"))
    cov = np.loadtxt(P.HERE / "data/published_covariance.csv", delimiter=",") / np.outer(s, s) + P.theory_cov()
    ks = np.linspace(1.5, 12, 211)
    kg = P.PRED["k"]["lhcb_q2"]

    def gain(names, k, use):
        keep = np.concatenate([np.arange(ix[n].start, ix[n].stop) for n in names])
        keep = keep[use[keep]]
        N = np.zeros((len(y), len(names)))
        for j, n in enumerate(names):
            N[ix[n], j] = 1
        b, _, c0 = P.fit(y, cov, N, keep)
        b2, V, c = P.fit(y, cov, np.c_[N, (N @ b)[:, None] * P.wave(t, k)], keep)
        c_, s_ = b2[-2:]
        return dict(bins=len(keep), chi2=c0, dof=len(keep) - len(names), gain=c0 - c, p=float(chi2.sf(c0 - c, 2)),
                    amplitude=float(np.hypot(c_, s_)), phase=float(np.arctan2(-s_, c_)))
    every = np.ones(len(y), bool)
    low = hi <= 8
    others = [n for n in P.SETS if P.SETS[n][2] == "other"]
    out = {}
    for label, use in dict(all_bins=every, below_8=low, above_14=lo >= 14).items():
        for k_name, k in dict(geometric=kg, recorded=G.K_LHCB).items():
            for n in [[m] for m in others] + [others, others[:2], others[:3]]:
                if np.sum(np.concatenate([use[ix[m]] for m in n])) < len(n) + 3:
                    continue
                r = gain(n, k, use)
                r["percentile_of_all_k"] = float(np.mean([gain(n, q, use)["gain"] < r["gain"] for q in ks[::3]]))
                out[f"{label} | {k_name} | {' + '.join(n)}"] = r
    # The archived wave without LHCb, whose published events may overlap the archive.
    names = ["CMS B0 K*0", "CDF B0 K*0"]
    keep = np.concatenate([np.arange(ix[n].start, ix[n].stop) for n in names])
    N = np.zeros((len(y), 2))
    for j, n in enumerate(names):
        N[ix[n], j] = 1
    W, a = P.wave(t, G.K_LHCB), P.ARCHIVE["phase"]
    b, _, _ = P.fit(y, cov, N, keep)
    w = W[:, 0] * np.cos(a) - W[:, 1] * np.sin(a)
    b, V, _ = P.fit(y, cov, np.c_[N, (N @ b) * w], keep)
    out_no_lhcb = [float(b[2]), float(np.sqrt(V[2, 2]))]
    print("archived wave, CMS and CDF only:", out_no_lhcb)
    print(koide())
    k_star = [n for n in P.SETS if P.SETS[n][2] == "K*"]
    for name, k in dict(sqrt6=2 * np.pi / np.log(6), c9_paper=9.2).items():
        out[f"all_bins | {name} | K*"] = dict(gain(k_star, k, every), k=k, percentile_of_all_k=float(
            np.mean([gain(k_star, q, every)["gain"] < gain(k_star, k, every)["gain"] for q in ks[::3]])))
        print(name, out[f"all_bins | {name} | K*"])
    pulls = {n: ((y[ix[n]] / np.median(y[ix[n]]) - 1) / np.sqrt(np.diag(cov))[ix[n]]).round(2).tolist() for n in others}
    (P.HERE / "results/after.json").write_text(json.dumps(dict(fits=out, sqrt6=koide(), archived_wave_without_lhcb=out_no_lhcb, pulls=pulls), indent=1) + "\n")
    for k, v in out.items():
        print(f"{k:62s} chi2 {v['chi2']:6.1f}/{v['dof']:2d} gain {v['gain']:6.1f} p {v['p']:.1e} A {v['amplitude']:.2f} phase {v['phase']:+.2f} pct {v['percentile_of_all_k']:.2f}")
    for n in others:
        print(n, [(rows[i]["q2_low"], round(y[i], 2)) for i in range(ix[n].start, ix[n].stop)])


if __name__ == "__main__":
    main()
