"""Every number drawn in the six figures, computed from pinned commits and checked against the archived results.

    python data.py            writes derived/fig*.npz and derived/receipts.json

Clones are read with `git archive <commit>`, so local edits have no effect. Set CROSS_CMS, CROSS_NIST and
CROSS_GWTC to the clones (the pull-request commits must have been fetched). Nothing outside this folder is written.
"""
import csv
import io
import json
import math
import os
import subprocess
import sys
import tarfile
from pathlib import Path

import numpy as np
from scipy.stats import chi2, norm

HERE = Path(__file__).resolve().parent
OUT, CACHE = HERE / "derived", HERE / ".cache"
UP = HERE.parents[2]
REPOS = {  # name: (clone, commit, paths)
    "lhc": (os.environ.get("CROSS_LHC", HERE.parents[1]), "9f73d273e91c8fca0d9b1fb3e554bddb027982d7",
            ["first_principles", "lhcb_wct_analysis_kit/outputs_sideband_subtracted"]),
    "cms": (os.environ.get("CROSS_CMS", UP / "wct-cms"), "5853cfc778185368e87414f2a682af89ee0d9fda",       # PR 20
            ["src", "experiments", "audit/2026-09-06/baseline", "audit/2026-12-26-geometry", "configs"]),
    "cms18": (os.environ.get("CROSS_CMS", UP / "wct-cms"), "43397710bcc4bdda034d08c40dbbd8f7dde46eaf",     # PR 18
              ["experiments/identifiability"]),
    "nist": (os.environ.get("CROSS_NIST", UP / "NIST"), "502e3ea29d0d52e343e840cdbadf97958c2d8a4f",
             ["data/Fe_lines.csv", "scripts", "outputs/fe_ion2_160", "validation/extreme_tail_20m/artifacts"]),
    "gwtc": (os.environ.get("CROSS_GWTC", UP / "GWTC"), "9b6581ee5ddc3674f77bfa692941c5b0159ec586",
             ["scripts", "tables", "validation"]),
}
CHECKS = []


def fetch(name):
    clone, commit, paths = REPOS[name]
    to = CACHE / f"{name}-{commit[:12]}"
    if not to.exists():
        tar = subprocess.run(["git", "-C", str(clone), "archive", commit, *paths], capture_output=True, check=True).stdout
        tarfile.open(fileobj=io.BytesIO(tar)).extractall(to, filter="data")
    return to


def same(what, mine, archived, tol):
    ok = bool(abs(mine - archived) <= tol)
    CHECKS.append(dict(quantity=what, computed=float(mine), archived=float(archived), tolerance=tol, agrees=ok))
    print("ok  " if ok else "FAIL", what, mine, archived)


def smooth(v, keep, s):
    """Gaussian average in bins, never across an excluded window"""
    out = np.full(len(v), np.nan)
    edge = np.flatnonzero(np.diff(np.r_[0, keep.astype(int), 0]))
    for i, j in zip(edge[::2], edge[1::2]):
        u = np.arange(i, j)
        w = np.exp(-0.5 * ((u[:, None] - u) / s) ** 2)
        out[i:j] = w @ v[i:j] / w.sum(1)
    return out


def fig1():
    """CMS: residual of 16 files against ln m, then the 12 new files again under looser backgrounds"""
    root = fetch("cms")
    sys.path.insert(0, str(root / "experiments/wct_geometry"))
    import spectra as S
    A = root / "audit/2026-12-26-geometry"
    old = {l: S.histogram(S.masses(l)) for l in ("H1", "H2", "G1", "G2")}
    centers = old["H1"][0]
    new = [f"{p}{i:02d}" for p in "HG" for i in range(6)]
    counts = {**{l: v[1] for l, v in old.items()}, **{l: np.load(A / f"prospective/first/{l}.npz")["all_os"] for l in new}}
    x = np.log(centers)
    P1 = json.loads((A / "prospective/result.json").read_text())["P1"]["files"]

    def full(c, d):
        lx, r, B, keep = S.residual(centers, c.astype(float), d)
        g = np.cos(S.OMEGA * lx - S.PHASE)
        X = np.c_[g, np.ones(len(g))]
        C = np.linalg.inv(X.T @ X)
        a = C @ X.T @ r
        o = np.full(len(x), np.nan)
        o[keep] = r
        return o, keep, a[0], a[0] / math.sqrt(C[0, 0])
    rows, z, amp = [], [], []
    keep_all = np.ones(len(x), bool)
    for l, c in counts.items():
        r, keep, a, s = full(c, 7)
        rows.append(r), z.append(s), amp.append(a)
        keep_all &= keep
        if l in P1:
            same(f"CMS {l} z at the frozen frequency and phase", s, P1[l]["z"], 1e-6)
    degrees = np.array([7, 8, 9, 10, 11, 12, 14, 16])
    loose, lamp = [], []
    for d in degrees:
        f = [full(counts[l], int(d)) for l in new]
        loose.append(np.mean([v[0] for v in f], 0))
        lamp.append(np.mean([v[2] for v in f]))
    sm = np.array([smooth(np.nan_to_num(r), keep_all, 3) for r in rows])
    sl = np.array([smooth(np.nan_to_num(r), keep_all, 3) for r in loose])
    n = np.arange(-3, 8)
    crests = np.exp((2 * np.pi * n + S.PHASE) / S.OMEGA)
    np.savez(OUT / "fig1.npz", x=x, keep=keep_all, labels=np.array(list(counts)), rows=sm, z=z, amplitude=amp, degrees=degrees, loose=sl,
             loose_amplitude=lamp, crests=crests[(crests > 2) & (crests < 120)], omega=S.OMEGA, phase=S.PHASE)
    print("loose amplitudes", dict(zip(degrees.tolist(), np.round(lamp, 3))), "z", np.round(z, 2))


def fig2():
    """LHCb and CMS rates: a uniform wave against the published resonances"""
    root = fetch("lhc") / "first_principles"
    sys.path[:0] = [str(root / "collective_geometry"), str(root)]
    import resonances as R
    import retrospective as Q
    P = R.P
    arch = json.loads((root / "collective_geometry/results/retrospective.json").read_text())
    after = json.loads((root / "results/after.json").read_text())["fits"]
    other = [n for n in P.SETS if P.SETS[n][2] == "other"]
    t, ix, y, V = Q.data()
    keep = np.concatenate([np.arange(ix[n].start, ix[n].stop) for n in other])
    par = R.SOLUTIONS["--"]
    k0 = Q.K_OTHER
    one, res = np.ones(len(y)), R.all_bins(par)
    extra = R.spread(par) * .65 ** 2
    N = np.zeros((len(y), 4))
    for j, n in enumerate(other):
        N[ix[n], j] = 1
    K = np.linspace(1.5, 12, 211)
    W = {k: P.wave(t, k) for k in [k0, *K]}

    def gain(shape, cov, y, ks):
        b, _, c0 = P.fit(y, cov, N * shape[:, None], keep)
        base = N @ b * shape
        return c0, np.array([c0 - P.fit(y, cov, np.c_[N * shape[:, None], base[:, None] * W[k]], keep)[2] for k in ks])
    c0, g0 = gain(one, V, y, [k0])
    c1, g1 = gain(res, V + extra, y, [k0])
    key = "all_bins | geometric | " + " + ".join(other)
    same("LHCb+CMS other channels, chi2 of the smooth prediction", c0, after[key]["chi2"], 1e-6)
    same("LHCb+CMS other channels, gain of the wave", g0[0], after[key]["gain"], 1e-6)
    same("chi2 with the published resonances", c1, arch["other | resonances --"]["chi2"], 1e-6)
    same("gain of the wave with the resonances", g1[0], arch["other | resonances --"]["wave"][str(k0)]["gain"], 1e-6)
    same("one-sided sigma of the recorded p = 4e-5", norm.isf(4e-5), 3.94, .01)
    # The two shapes in the complex plane along ln q2.
    q = np.exp(np.unique(np.r_[np.linspace(math.log(.1), math.log(22), 1500), np.linspace(math.log(13), math.log(22), 1500)]))
    broad = R.c9(q, par, only=Q.ABOVE)
    all_ = R.c9(q, par)
    qq, s, a, b, c = R._response("B+->Kmumu")

    def rate(d):
        return 1 + np.interp(q, qq, a) * d.real + np.interp(q, qq, b) * d.imag + np.interp(q, qq, c) * abs(d) ** 2
    b0, _, _ = P.fit(y, V, N, keep)
    b1, _, _ = P.fit(y, V + extra, N * res[:, None], keep)
    rows = [(i, j) for j, n in enumerate(other) for i in range(ix[n].start, ix[n].stop)]
    edges = np.array([e for n in other for e in t["edges"][n]])
    j = np.array([r[1] for r in rows])
    i = np.array([r[0] for r in rows])
    # Alternative null for figure 5: spectra that contain the resonances and no wave, analysed with the smooth prediction.
    rng = np.random.default_rng(20261229)
    M = 20000
    C = np.linalg.inv(V[np.ix_(keep, keep)])
    L = np.linalg.cholesky(V[np.ix_(keep, keep)])

    def toys(shape, scale):
        """The fitted scale multiplies the wave, as in the analysis, so the wave columns are rebuilt for every toy."""
        mu = (N @ scale * shape)[keep]
        T = mu + rng.standard_normal((M, len(keep))) @ L.T
        n0, w0 = N[keep], W[k0][keep]
        G0 = np.linalg.solve(n0.T @ C @ n0, n0.T @ C)
        r0 = T - (T @ G0.T) @ n0.T
        base = (T @ G0.T) @ n0.T
        Z = base[:, :, None] * w0
        Z = Z - np.einsum("ij,mjk->mik", n0 @ G0, Z)
        H = np.einsum("mik,ij,mjl->mkl", Z, C, Z)
        u = np.einsum("mik,ij,mj->mk", Z, C, r0)
        return np.einsum("mk,mk->m", u, np.linalg.solve(H, u[..., None])[..., 0])
    flat, full = toys(one, b0), toys(res, b1)
    print("toys: smooth", np.mean(flat >= g0[0]), "resonances", np.mean(full >= g0[0]), "median", np.median(full))
    np.savez(OUT / "fig2.npz", q2=q, broad=broad, everything=all_, rate=rate(all_), k=K, gain_smooth=gain(one, V, y, K)[1], gain_resonances=gain(res, V + extra, y, K)[1],
             gain_predicted=np.array(arch["gain_curve"]["predicted"]), k0=k0, wave_amplitude=after[key]["amplitude"], wave_phase=after[key]["phase"],
             edges=edges, ratio=y[i] / b0[j], error=np.sqrt(np.diag(V))[i] / b0[j], ratio_resonances=y[i] / b1[j], error_resonances=np.sqrt(np.diag(V))[i] / b1[j],
             set=j, sets=np.array(other), gain=g0[0], gain_after=g1[0], chi2=[c0, c1], p=[chi2.sf(g0[0], 2), chi2.sf(g1[0], 2)], toys_smooth=flat, toys_resonances=full,
             states=np.array([R.STATE[s][0] ** 2 for s in Q.ABOVE]))


def feii():
    root = fetch("nist")
    sys.path.insert(0, str(root / "scripts"))
    import nist_wct_log_spectral_scan_FIXED as F
    from scipy.ndimage import gaussian_filter1d
    lines = F.clean_lines(F.read_nist_csv(root / "data/Fe_lines.csv"), 2)
    return root, F, lines, gaussian_filter1d


def fig3():
    """Observed over expected density along the logarithm of each observable"""
    out = {}
    root, F, lines, _ = feii()
    b = np.genfromtxt(next((root / "outputs/fe_ion2_160").glob("*binned*.csv")), delimiter=",", names=True)
    print("Fe II columns", b.dtype.names)
    s = json.loads(next((root / "outputs/fe_ion2_160").glob("*summary*.json")).read_text())
    out["fe_summary"] = json.dumps(s)[:4000]
    ell = b["ell"]
    y = b[[n for n in b.dtype.names if n in ("counts", "count", "n_lines", "y")][0]]
    mu = b[[n for n in b.dtype.names if n in ("mu0", "null_mu", "baseline")][-1]]
    same("Fe II lines", y.sum(), 9447, 0)
    k = 31.3265306122449
    X = np.c_[np.ones(len(ell)), np.cos(k * ell), np.sin(k * ell)]
    f = F.fit_poisson_loglinear(y, mu, X)
    beta = f[0] if isinstance(f, tuple) else f["beta"]
    out.update(fe_x=ell, fe_ratio=np.exp(gauss(np.log((y + .5) / (mu + .5)), 1.2)), fe_k=k, fe_phase=math.atan2(beta[2], beta[1]), fe_amp=math.hypot(*beta[1:3]))
    # GWTC: 344 events against the frozen training KDE, both smoothed alike
    ev, v4, centres = gw_events()
    h, kk = v4["kde_bandwidth_frozen_from_v3"], 9.7
    x = np.linspace(math.log(1.186), math.log(101), 400)
    w = .10
    obs = np.exp(-.5 * ((x[:, None] - ev) / w) ** 2).sum(1) / (w * math.sqrt(2 * math.pi)) / len(ev)
    hw = math.hypot(h, w)
    exp_ = np.exp(-.5 * ((x[:, None] - centres) / hw) ** 2).sum(1) / (hw * math.sqrt(2 * math.pi)) / len(centres)
    out.update(gw_x=x, gw_ratio=obs / exp_, gw_expected=exp_ * len(ev), gw_k=kk, gw_phase=v4["fixed_mode"]["phase_atan2_b_a"], gw_events=ev)
    # CMS: 16 files added, degree-7 background of each
    d = fetch("cms")
    sys.path.insert(0, str(d / "experiments/wct_geometry"))
    import spectra as S
    A = d / "audit/2026-12-26-geometry"
    hs = [S.histogram(S.masses(l))[1] for l in ("H1", "H2", "G1", "G2")] + [np.load(A / f"prospective/first/{p}{i:02d}.npz")["all_os"] for p in "HG" for i in range(6)]
    c = S.histogram(S.masses("H1"))[0]
    B, K = 0, np.ones(len(c), bool)
    for v in hs:
        _, _, bb, kp = S.residual(c, v.astype(float), 7)
        B, K = B + bb, K & kp
    out.update(cms_x=np.log(c), cms_ratio=1 + smooth(sum(hs) / B - 1, K, 3), cms_keep=K, cms_k=S.OMEGA, cms_phase=S.PHASE, cms_pairs=sum(int(v.sum()) for v in hs))
    # LHCb: signal window, degree-6 Poisson polynomial on the retained bins (as in ../atlas)
    t = np.genfromtxt(fetch("lhc") / "lhcb_wct_analysis_kit/outputs_sideband_subtracted/sideband_subtracted_bins.csv", delimiter=",", names=True)
    lx, n = t["ell"], t["N_signal"]
    half = math.log(190) / 480
    lo, hi = np.exp(lx - half), np.exp(lx + half)
    keep = np.logical_or.reduce([(lo >= a - 1e-9) & (hi <= b + 1e-9) for a, b in ((.1, 8), (11, 12.5), (14.5, 19))])
    u = lx[keep]
    D = np.polynomial.chebyshev.chebvander(2 * (u - u.min()) / np.ptp(u) - 1, 6)
    beta = np.linalg.lstsq(D, np.log(n[keep] + .5), rcond=None)[0]
    for _ in range(60):
        m = np.exp(D @ beta)
        beta = beta + np.linalg.solve(D.T @ (m[:, None] * D), D.T @ (n[keep] - m))
    same("LHCb signal-window candidates in retained bins", n[keep].sum(), 14962, 0)
    edge = np.flatnonzero(np.diff(u) > 3 * half)
    parts = np.split(np.arange(len(u)), edge + 1)
    r = n[keep] / np.exp(D @ beta)
    r = np.concatenate([gauss(r[p], 3) for p in parts])
    out.update(lhcb_x=u, lhcb_ratio=r, lhcb_k=S.OMEGA / 2, lhcb_phase=S.PHASE, lhcb_range=[math.log(.1), math.log(19)])
    np.savez(OUT / "fig3.npz", **out)


def gauss(v, s):
    return smooth(np.asarray(v, float), np.ones(len(v), bool), s)


def gw_events():
    import pandas as pd
    g = fetch("gwtc")
    v4 = json.loads((g / "tables/gwtc_v4_frozen_structured_null.json").read_text())
    man = pd.read_csv(g / "tables/gwtc_holdout_manifest.csv")
    hist = pd.read_csv(g / "tables/gwtc_events_clean.csv")
    names = man.loc[man.split == "holdout", "event_name"]
    five = hist[hist.is_primary_entry & hist.commonName.isin(names) & (hist.M_chirp > 0)]
    v3 = json.loads((g / "tables/gwtc_v3_frozen_unbinned_kde_mode.json").read_text())
    key = [k for k, v in v3.items() if isinstance(v, list) and len(v) == 173]
    centres = np.array(v3[key[0]], float)
    six = json.loads((g / "validation/GWTC6_20261217/results/gwtc6_included_events.json").read_text())
    x6 = np.log(six["M_chirp"])
    m = v4["fixed_mode"]
    T = 2 * np.sum(m["a_cos"] * np.cos(9.7 * x6) + m["b_sin"] * np.sin(9.7 * x6) - math.log(m["normalizer_Z"]))
    r = json.loads((g / "validation/GWTC6_20261217/results/VERDICT.json").read_text())
    same("GWTC-6 statistic of the frozen wave, 67 events", T, 5.501922928, 1e-6)
    same("GWTC events in the frozen inputs", len(centres) + len(five) + len(x6), 344, 0)
    return np.r_[centres, np.log(five.M_chirp), x6], v4, centres


def fig4():
    """Closed curves, frame potential and lowest modes; the construction of the paper, sections 3, 4 and 10"""
    def curve(p, q, N=2048):
        t = np.arange(N) * 2 * np.pi / N
        r = 2 + .5 * np.cos(q * t)
        X = np.c_[r * np.cos(p * t), r * np.sin(p * t), .5 * np.sin(q * t)]
        f = np.fft.fft(X, axis=0)
        w = 1j * np.fft.fftfreq(N, 1 / N)[:, None]
        d1, d2, d3 = (np.fft.ifft(f * w ** j, axis=0).real for j in (1, 2, 3))
        v = np.linalg.norm(d1, axis=1)
        L = v.mean() * 2 * np.pi
        s = 2 * np.pi / L
        X, d1, d2, d3, v = X * s, d1 * s, d2 * s, d3 * s, v * s
        cr = np.cross(d1, d2)
        kap = np.linalg.norm(cr, axis=1) / v ** 3
        tau = np.sum(cr * d3, 1) / np.sum(cr ** 2, 1)
        h = v * 2 * np.pi / N
        V = 2 / 3 * (kap ** 2 + tau ** 2)
        A = np.zeros((N, N))
        i = np.arange(N)
        g = 2 / (h + np.roll(h, -1))
        j = (i + 1) % N
        A[i, i] += g + V * h
        A[j, j] += g
        A[i, j] -= g
        A[j, i] -= g
        m = 1 / np.sqrt(h)
        from scipy.linalg import eigh
        lam, U = eigh(A * m[:, None] * m, subset_by_index=[0, 2])
        T = d1 / v[:, None]
        Bn = cr / np.linalg.norm(cr, axis=1)[:, None]
        U = U * m[:, None]
        return dict(X=X, kappa=kap, tau=tau, T=T, N=np.cross(Bn, T), B=Bn, V=V, gap=np.sqrt(lam), R0=U[:, 0] * np.sign(U[:, 0].sum()), h=h)
    a, b = curve(2, 3), curve(3, 4)
    same("(2,3) knot lowest gap", a["gap"][0], 2.365736, 2e-6)
    same("(3,4) knot lowest gap", b["gap"][0], 3.042501, 2e-6)
    k = 2 * np.pi / math.log(b["gap"][0] / a["gap"][0])
    same("one-cycle frequency of the pair", k, 24.973855, 2e-5)
    w = a["R0"] ** 2 * a["h"]
    w /= w.sum()
    np.savez(OUT / "fig4.npz", k=k, **{f"a_{n}": v for n, v in a.items()}, **{f"b_{n}": v for n, v in b.items()})
    for c in (a, b):
        print("gap", c["gap"], "sigma", np.sqrt(1.5 * c["V"]).min(), np.sqrt(1.5 * c["V"]).max(), "R0^2 range", (c["R0"] ** 2).min(), (c["R0"] ** 2).max())


def fig5():
    """Null distributions of each analysis, divided by its own observed statistic"""
    out = {}
    A = fetch("nist") / "validation/extreme_tail_20m/artifacts"
    p = np.genfromtxt(A / "primary_null_histogram.csv", delimiter=",", names=True)
    obs = 315.7276606037285
    sig = {(r["null"], r["bins"], r["quantity"]): (int(r["exceedances"]), int(r["trials"])) for r in csv.DictReader(open(A / "significance_by_null.csv"))}
    hist = {"poisson": (p["deltaD_lo"], p["deltaD_hi"], p["count_160"], "frozen_poisson")}
    for n, f in (("completeness", "complete_L0.05_s0.3"), ("cox", "lgcp")):
        z = np.load(A / f"alt/{f}_hist.npz")
        hist[n] = (z["edges"][:-1], z["edges"][1:], z["hist"][1], f)
    for n, (lo, hi, c, f) in hist.items():
        e, N = sig[f, "160", "scan"]
        same(f"Fe II {n} trials", c.sum(), N, 0)
        same(f"Fe II {n} exceedances", c[lo >= obs].sum(), e, 60)
        out[f"fe_{n}_x"], out[f"fe_{n}_n"], out[f"fe_{n}_f"] = (lo + hi) / 2 / obs, c, [e, N]
    d = fetch("cms18") / "experiments/identifiability"
    key = np.loadtxt(d / "truth.csv", skiprows=1).astype(int)
    amp = np.genfromtxt(d / "blind.csv", delimiter=",", names=True)["historical"]
    ob = .9708301026508951
    for j, (f, e) in enumerate((("cheb_d7", 0), ("spline_s1", 673), ("pois_poly12", 811), ("pspline_16_0.1", 393))):
        v = amp[key == 3 * j]                              # three injected sizes per background, the first is zero
        same(f"CMS G2 {f} exceedances", (v >= ob).sum(), e, 0)
        out[f"cms_{f}"] = v / ob
    r = json.loads((fetch("cms") / "audit/2026-12-26-geometry/prospective/result.json").read_text())
    out["cms_files"] = np.array([v["amplitude"] for v in r["P1"]["files"].values()]) / ob
    z = np.load(OUT / "fig2.npz")
    out["lhcb_smooth"], out["lhcb_resonances"] = z["toys_smooth"] / z["gain"], z["toys_resonances"] / z["gain"]
    g = fetch("gwtc")
    sys.path.insert(0, str(g / "scripts"))
    from gwtc_structured_null import StructuredNullParams, structured_fixed_statistic_null
    v4 = json.loads((g / "tables/gwtc_v4_frozen_structured_null.json").read_text())
    kde = np.load(g / "validation/GWTC6_20261217/results/supplementary_GWTC-6.0.primary_null.npy")
    T = 5.501922928
    same("GWTC-6 frozen-KDE exceedances", (kde >= T).sum(), 83, 0)
    out["gw_kde"] = kde / T
    rng = np.random.default_rng(20261229)
    m = v4["fixed_mode"]
    from gwtc_structured_null import observed_density_on_grid
    for sc, e in zip(v4["structured_null_scenarios"], (315, 29, 43)):
        q = StructuredNullParams.from_dict(sc["params"])
        grid = np.geomspace(q.z_min, q.z_max * (1 - 1e-12), 4096)
        f = observed_density_on_grid(grid, q)
        c = np.r_[0, np.cumsum((f[1:] + f[:-1]) / 2 * np.diff(grid))]
        x = np.log(np.interp(rng.random((100000, 67)), c / c[-1], grid))
        s = 2 * (m["a_cos"] * np.cos(9.7 * x) + m["b_sin"] * np.sin(9.7 * x)).sum(1) - 2 * 67 * math.log(m["normalizer_Z"])
        same(f"GWTC-6 structured null gamma {q.selection_gamma}, rate", (s >= T).mean(), e / 10000, 4 * math.sqrt(e) / 10000)
        out[f"gw_gamma{q.selection_gamma}"] = s / T
    np.savez_compressed(OUT / "fig5.npz", **out)


if __name__ == "__main__":
    OUT.mkdir(exist_ok=True)
    for f in (fig1, fig2, fig3, fig4, fig5):
        print("==", f.__name__)
        f()
    (OUT / "receipts.json").write_text(json.dumps(dict(commits={k: v[1] for k, v in REPOS.items()}, checks=CHECKS), indent=1) + "\n")
    bad = [c["quantity"] for c in CHECKS if not c["agrees"]]
    print(f"{len(CHECKS) - len(bad)} of {len(CHECKS)} numbers agree with the archive", bad)
