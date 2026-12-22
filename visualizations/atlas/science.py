"""Every number drawn in the atlas. No rendering and no parameter search.

The frozen constants are inputs. Fits made here repeat archived linear or
convex fits at fixed frequency so that curves can be drawn, and check.py
compares them with the archived values.
"""
import re

import numpy as np
from scipy.interpolate import BSpline
from scipy.special import expit

from . import inputs

OMEGA = 7.025825825825827            # CMS, coordinate ln(m / 1 GeV)
PHI = -0.2313916852932179            # CMS G2 lock, A cos(OMEGA x - PHI)
K = 3.512912912912913                # LHCb, coordinate ln(q2 / 1 GeV2)
PSI = 0.1889538223                   # transferred phase, A cos(K l + PSI)
DCHI2_G2 = 126.2832399542            # historical G2 record
LAMBDA_CMS = np.exp(2 * np.pi / OMEGA)
LAMBDA_LHCB = np.exp(2 * np.pi / K)

FILES = ("H1", "H2", "G1", "G2")
CMS_RANGE = (2.0, 120.0)
CMS_MASKS = ((2.9, 3.3), (3.55, 3.85), (8.5, 11.5), (80.0, 100.0))
LHCB_RANGE = (0.1, 19.0)
LHCB_ACTIVE = ((0.1, 8.0), (11.0, 12.5), (14.5, 19.0))
FAMILIES = ("cheb_d7", "spline_s1", "pois_poly12", "pspline_16_0.1")


def wrap(a):
    return np.angle(np.exp(1j * np.asarray(a)))


# ---------------------------------------------------------------- CMS

def spectrum(label):
    d = inputs.table(label + "_spectrum")
    return dict(m=d["mass_center"], lo=d["mass_low"], hi=d["mass_high"],
                x=np.log(d["mass_center"]), n=d["count"], b=d["background"],
                r=d["residual"], keep=d["analysis_mask"] > 0)


def segments(keep):
    """Index ranges of contiguous retained bins."""
    edge = np.flatnonzero(np.diff(np.r_[0, keep.astype(int), 0]))
    return list(zip(edge[::2], edge[1::2]))


def smooth(v, keep, sigma):
    """Gaussian average in bin index. Never averages across an excluded window."""
    out = np.full(len(v), np.nan)
    for i, j in segments(keep):
        u = np.arange(i, j)
        w = np.exp(-0.5 * ((u[:, None] - u) / sigma) ** 2)
        out[i:j] = w @ v[i:j] / w.sum(1)
    return out


def locked(x, r, w=OMEGA, phi=PHI):
    """Historical statistic. Intercept plus a positive amplitude."""
    t = np.cos(w * x - phi)
    v = t - t.mean()
    a = v @ r / (v @ v)
    return dict(A=a, dchi2=max(a, 0) ** 2 * (v @ v), se=(v @ v) ** -0.5,
                c0=r.mean() - a * t.mean())


def quadratures(x, r, w=OMEGA):
    """c + a cos(wx) + b sin(wx). Phase is atan2(b, a)."""
    X = np.column_stack([np.ones(len(x)), np.cos(w * x), np.sin(w * x)])
    beta = np.linalg.lstsq(X, r, rcond=None)[0]
    d = np.sum((r - r.mean()) ** 2) - np.sum((r - X @ beta) ** 2)
    return dict(c=beta[0], a=beta[1], b=beta[2], A=np.hypot(*beta[1:]),
                phase=np.arctan2(beta[2], beta[1]), dchi2=d,
                cov=np.linalg.inv(X.T @ X)[1:, 1:])


def h1_scan():
    """Archived 1,000-point H1 scan with both quadratures recovered."""
    s = spectrum("H1")
    x, r = s["x"][s["keep"]], s["r"][s["keep"]]
    old = inputs.table("h1_scan")
    fit = [quadratures(x, r, w) for w in old["omega"]]
    return dict(omega=old["omega"], archived=old["delta_chi2"],
                a=np.array([f["a"] for f in fit]), b=np.array([f["b"] for f in fit]),
                dchi2=np.array([f["dchi2"] for f in fit]))


def crests(w, offset, lo, hi):
    """Coordinates in [lo, hi] at which w ln(v) + offset is a multiple of 2 pi."""
    n = np.arange(-20, 21)
    v = np.exp((2 * np.pi * n - offset) / w)
    return v[(v >= lo) & (v <= hi)]


def projection():
    """Local information left for the locked template, PR 18 convention.

    G2 scale fixed at the archived degree-7 background, white Pearson noise,
    nuisance = intercept and sqrt(B) times a continuum basis. The information
    sT (I - X X+) s relative to intercept-only equals sin^2 of the angle
    between the centred template and the nuisance space.
    """
    s = spectrum("G2")
    k = s["keep"]
    x, b, z = s["x"][k], s["b"][k], s["r"][k]
    t = np.cos(OMEGA * x - PHI)
    base = np.sum((t - t.mean()) ** 2)
    u = (x - x.min()) / np.ptp(x)
    out = []

    def add(family, size, basis):
        X = np.column_stack([np.ones(len(t)), np.sqrt(b)[:, None] * basis])
        q, sv, _ = np.linalg.svd(X, full_matrices=False)
        q = q[:, sv > 1e-10 * sv[0]]
        rest = t - q @ (q.T @ t)
        info = rest @ rest
        out.append(dict(family=family, size=size, rank=q.shape[1], info=info,
                        fraction=info / base, angle=np.degrees(np.arcsin(np.sqrt(info / base))),
                        A=rest @ z / info, se=info ** -0.5))

    for d in range(21):
        add("polynomial", d, np.polynomial.chebyshev.chebvander(2 * u - 1, d))
    for n in range(4, 25):
        inner = np.arange(1, n - 3) / (n - 3)
        knots = np.r_[[0.0] * 4, inner, [1.0] * 4]
        add("spline", n, BSpline.design_matrix(u, knots, 3).toarray())
    return out


def trials():
    """PR 18: 12,000 blinded pseudo-spectra. Fitted historical amplitude by group."""
    keys = [(f, a) for f in FAMILIES for a in (0, 0.5, 1)]
    key = inputs.table("pr18_truth")["key"]
    amp = inputs.table("pr18_blind")["historical"]
    return {k: amp[key == i] for i, k in enumerate(keys)}


def background_scores(label="G2"):
    """September audit. Locked score of every one of 52 background models."""
    return [dict(model=r["model"], A=float(r["amplitude"]), q=float(r["q"]),
                 deviance=float(r["deviance"]))
            for r in inputs.rows("cms_backgrounds") if r["label"] == label]


def window_scores():
    """September audit. Degree-7 locked score when the mass window is changed."""
    want = ("log_350_shift0.0", "window_3_120", "window_2.5_110", "window_2_70",
            "window_4_70", "window_12_70", "window_2_30")
    out = {}
    for r in inputs.rows("cms_windows"):
        if r["model"] == "cheb_d7" and r["variant"] in want:
            out[r["label"], r["variant"]] = (float(r["locked_signed_amplitude"]),
                                             float(r["locked_delta_chi2"]))
    return out


def share():
    """Fraction of the G2 template projection carried by each mass region."""
    s = spectrum("G2")
    k = s["keep"]
    t = np.cos(OMEGA * s["x"][k] - PHI)
    v = t - t.mean()
    c = v * s["r"][k]
    m = s["m"][k]
    return dict(below60=c[m < 60].sum() / c.sum(),
                shoulder=c[(m >= 60) & (m < 80)].sum() / c.sum(),
                above100=c[m > 100].sum() / c.sum())


# ---------------------------------------------------------------- LHCb

def design(x, d):
    return np.polynomial.chebyshev.chebvander(2 * (x - x.min()) / np.ptp(x) - 1, d)


def harmonics(x):
    return np.column_stack([np.cos(K * x), np.sin(K * x)])


def lhcb():
    """Stage 28 counts. 216 bins lie completely inside the retained intervals."""
    d = inputs.table("lhcb_bins")
    x = d["ell"]
    h = np.log(LHCB_RANGE[1] / LHCB_RANGE[0]) / 480
    lo, hi = np.exp(x - h), np.exp(x + h)
    keep = np.logical_or.reduce([(lo >= a - 1e-10) & (hi <= b + 1e-10)
                                 for a, b in LHCB_ACTIVE])
    return dict(x=x[keep], half=h, window=d["N_signal"][keep], lower=d["N_Blow"][keep],
                upper=d["N_Bhigh"][keep], all_x=x)


def _newton(D, grad_info, b):
    for _ in range(80):
        g, H = grad_info(b)
        step = np.linalg.solve(H, g)
        b = b + step
        if np.abs(step).max() < 1e-10:
            return b
    raise RuntimeError("no convergence")


def rate_fit(x, y, d):
    """Poisson counts, log mean = smooth + a cos(K x) + b sin(K x)."""
    def run(F):
        def f(b):
            m = np.exp(F @ b)
            return F.T @ (y - m), F.T @ (m[:, None] * F)
        b = _newton(F, f, np.linalg.lstsq(F, np.log(y + 0.5), rcond=None)[0])
        eta = F @ b
        return b, np.sum(y * eta - np.exp(eta))
    D = design(x, d)
    full, l1 = run(np.c_[D, harmonics(x)])
    null, l0 = run(D)
    return _result(D, full, null, l1 - l0, y / np.exp(D @ full[:-2]), y)


def odds_fit(x, y, n, d):
    """Binomial counts conditional on n, logit = smooth + harmonic."""
    def run(F):
        def f(b):
            p = expit(F @ b)
            return F.T @ (y - n * p), F.T @ ((n * p * (1 - p))[:, None] * F)
        b = _newton(F, f, np.zeros(F.shape[1]))
        eta = F @ b
        return b, np.sum(y * eta - n * np.logaddexp(0, eta))
    D = design(x, d)
    full, l1 = run(np.c_[D, harmonics(x)])
    null, l0 = run(D)
    p = expit(D @ full[:-2])
    # Continuity-corrected odds keep the two empty bins finite.
    odds = (y + 0.5) / (n - y + 0.5) / (p / (1 - p))
    return _result(D, full, null, l1 - l0, odds, y * (n - y) / n)


def _result(D, full, null, gain, ratio, weight):
    a, b = full[-2:]
    return dict(a=a, b=b, A=np.hypot(a, b), psi=np.arctan2(-b, a), T=2 * gain,
                ratio=ratio, weight=weight, smooth=D @ full[:-2], null=D @ null)


def coils(d=6):
    """Five fits at frozen K: three count spectra and two contrasts."""
    s = lhcb()
    x, w, l, u = s["x"], s["window"], s["lower"], s["upper"]
    return dict(window=rate_fit(x, w, d), lower=rate_fit(x, l, d), upper=rate_fit(x, u, d),
                window_vs_pool=odds_fit(x, w, w + l + u, d),
                lower_vs_upper=odds_fit(x, l, l + u, d))


def pearson(label, d=6):
    """LHCb count residual against a harmonic-free degree-d log-rate fit."""
    s = lhcb()
    y = s[label]
    m = np.exp(rate_fit(s["x"], y, d)["null"])
    return (y - m) / np.sqrt(m)


def crossrun():
    """Stage 34 table: phase of each run group against background degree."""
    out = []
    for row in re.findall(r"^\| (\d) \|(.+)\|$", inputs.text("lhcb_crossrun"), re.M):
        # The header contains literal bars, the data rows do not.
        c = [v.strip() for v in row[1].split("|")]
        out.append(dict(degree=int(row[0]), A=float(c[0]), B=float(c[1]),
                        difference=float(c[2].split()[0]), q_joint=float(c[5])))
    return out


def vetoes():
    """Stage 25 veto variations. Winding of the frozen K on each support."""
    out = {}
    for r in inputs.rows("lhcb_veto"):
        if r["region"] == "signal_B_signal_Kst":
            iv = [[float(v) for v in p.split(",")]
                  for p in re.findall(r"\[([\d., ]+)\]", r["active_intervals"])]
            L = sum(np.log(b / a) for a, b in iv)
            out[r["veto_label"]] = dict(intervals=iv, length=float(r["delta_ell_A"]),
                                        recomputed=L, n=K * L / (2 * np.pi))
    return out


# ---------------------------------------------------------------- detector

def templates():
    """PR 19 reconstructed-simulation spectra on the CMS bins, by record."""
    out = {}
    for r in inputs.rows("pr19_templates"):
        v = out.setdefault((r["record"], r["selection"]), np.zeros(350))
        i = int(r["bin"])
        if 0 <= i < 350:
            v[i] += float(r["sumw"])
    return out


def migration():
    """PR 19 generator-to-reconstruction bin pairs inside the mass range."""
    m = np.array([[int(r[c]) for c in ("record", "gen_bin", "reco_bin", "count")]
                  for r in inputs.rows("pr19_migration")])
    return m[(m[:, 1] >= 0) & (m[:, 1] < 350) & (m[:, 2] >= 0) & (m[:, 2] < 350)]


def resolution_factor():
    """Harmonic amplitude kept after the simulated mass migration.

    Mean of cos(OMEGA (x_reco - x_gen)) over matched pairs, at bin precision.
    """
    m = migration()
    dx = np.log(60) / 350
    return np.average(np.cos(OMEGA * dx * (m[:, 2] - m[:, 1])), weights=m[:, 3])


def joint():
    return {r["model"]: (r["A"], r["conditional_SE"]) for r in inputs.rows("pr19_joint")}


def leftover(family, size, label="G2"):
    """Residual after the background is refitted locally with more freedom.

    Same first-order convention as projection(): the archived degree-7 residual
    minus its projection on the nuisance space of the named model.
    """
    s = spectrum(label)
    k = s["keep"]
    x, b, z = s["x"][k], s["b"][k], s["r"][k]
    u = (x - x.min()) / np.ptp(x)
    if family == "polynomial":
        basis = np.polynomial.chebyshev.chebvander(2 * u - 1, size)
    else:
        knots = np.r_[[0.0] * 4, np.arange(1, size - 3) / (size - 3), [1.0] * 4]
        basis = BSpline.design_matrix(u, knots, 3).toarray()
    q, sv, _ = np.linalg.svd(np.sqrt(b)[:, None] * basis, full_matrices=False)
    q = q[:, sv > 1e-10 * sv[0]]
    return z - q @ (q.T @ z)


def pr12():
    """PR 12 likelihood ratios. Label, T, p and the simulated 5% critical value."""
    d = inputs.obj("pr12_results")
    names = (("control6", "lower vs upper, degree 6", "red"), ("low6", "signal vs lower, degree 6", "brass"),
             ("pooled8", "signal vs both, degree 8", "brass"), ("high6", "signal vs upper, degree 6", "brass"),
             ("pooled6", "signal vs both, degree 6", "brass"), ("pooled4", "signal vs both, degree 4", "brass"))
    return [(s, d[k]["T"], d[k]["p"], d[k]["critical"], c) for k, s, c in names]


def mixture(f, change):
    """PR 13 degeneracy, first order in the wave: a_window = f a_S + (1-f)(a_B + change).

    Returns the cosine coefficient of a signal wave for an assumed purity f and
    an assumed sideband-to-window change of the background wave.
    """
    s = lhcb()
    aw = rate_fit(s["x"], s["window"], 6)["a"]
    ab = rate_fit(s["x"], s["lower"] + s["upper"], 6)["a"]
    return (aw - (1 - f) * (ab + change)) / f


def own_best():
    """Archived best frequency of each CMS file when its own scan is free."""
    return {f: (d["omega"], d["delta_chi2"]) for f in FILES
            for d in [inputs.obj(f + "_summary")["best_scan"]]}


# ---------------------------------------------------------------- folds

TAU = 2 * np.pi


def fold(phase):
    """Position inside one turn, 0 to 1, with the crest at one half."""
    return (np.asarray(phase) / TAU + 0.5) % 1


def fold_bins(phase, half, value, n):
    """Sum binned values over n phase bins, splitting each source bin by overlap."""
    sub = 64
    off = (np.arange(sub) + 0.5) / sub * 2 - 1
    p = fold(phase[:, None] + half * off)
    return np.bincount((p * n).astype(int).ravel() % n, np.repeat(value / sub, sub), n)


def cms_all():
    """The four files added. Each keeps its own archived background."""
    s = [spectrum(f) for f in FILES]
    k = s[0]["keep"]
    assert all((d["keep"] == k).all() for d in s)
    n, b = sum(d["n"] for d in s), sum(d["b"] for d in s)
    root = sum(np.sqrt(d["b"]) for d in s)
    return dict(m=s[0]["m"], x=s[0]["x"], keep=k, n=n, b=b, half=np.log(60) / 700,
                wave=joint_amplitude() * root / b)


def joint_amplitude():
    return float(joint()["known_OS"][0])


def excess(family, size):
    """Four-file counts minus the refitted background, retained bins only."""
    return sum(leftover(family, size, f) * np.sqrt(spectrum(f)["b"][spectrum(f)["keep"]]) for f in FILES)


def halves():
    """Counts within a quarter turn of the predicted crest, and in the other half."""
    a = cms_all()
    k = a["keep"]
    c = np.cos(OMEGA * a["x"] - PHI) > 0
    s = lhcb()
    m = np.exp(rate_fit(s["x"], s["window"], 6)["null"])
    d = np.cos(K * s["x"] + PSI) > 0
    return dict(cms=[(a["n"][k & q].sum(), a["b"][k & q].sum()) for q in (c, ~c)],
                lhcb=[(s["window"][q].sum(), m[q].sum()) for q in (d, ~d)])


def turns_cms():
    """In-phase relative amplitude of each turn of the frozen wave, four files added.

    Weighted fit of N/B - 1 = c + g cos(OMEGA x - PHI) inside one turn.
    """
    a = cms_all()
    th = OMEGA * a["x"] - PHI
    return _turns(th, a["keep"], a["n"], a["b"])


def turns_lhcb():
    """The same for the signal window, about its own degree-6 phase."""
    s = lhcb()
    f = rate_fit(s["x"], s["window"], 6)
    return _turns(K * s["x"] + f["psi"], np.ones(len(s["x"]), bool), s["window"], np.exp(f["null"]))


def _turns(th, keep, n, b):
    t = np.floor(th / TAU + 0.5).astype(int)
    out = []
    for i in np.unique(t[keep]):
        m = keep & (t == i)
        X = np.sqrt(b[m])[:, None] * np.column_stack([np.ones(m.sum()), np.cos(th[m])])
        cov = np.linalg.inv(X.T @ X)
        g = cov @ X.T @ ((n - b) / np.sqrt(b))[m]
        out.append(dict(turn=int(i), g=g[1], se=np.sqrt(cov[1, 1]), bins=int(m.sum())))
    return out


def scan(label):
    """Free-phase score of one file on the archived frequency grid."""
    s = spectrum(label)
    x, r = s["x"][s["keep"]], s["r"][s["keep"]]
    w = inputs.table("h1_scan")["omega"]
    return w, np.array([quadratures(x, r, v)["dchi2"] for v in w])


def landscape(sizes, family="polynomial", label="G2"):
    """Free-phase score at every frequency after the background is refitted.

    First order, PR 18 convention: both quadratures are projected off the
    nuisance space before the residual is fitted.
    """
    s = spectrum(label)
    k = s["keep"]
    x, b, z = s["x"][k], s["b"][k], s["r"][k]
    w = inputs.table("h1_scan")["omega"]
    w = w[w <= 40]
    out = []
    for d in sizes:
        v = np.polynomial.chebyshev.chebvander(2 * (x - x.min()) / np.ptp(x) - 1, d)
        q = np.linalg.qr(np.column_stack([np.ones(len(x)), np.sqrt(b)[:, None] * v]))[0]
        rest = z - q @ (q.T @ z)
        gain = []
        for f in w:
            t = np.column_stack([np.cos(f * x), np.sin(f * x)])
            t = np.linalg.qr(t - q @ (q.T @ t))[0]
            gain.append(np.sum((t.T @ rest) ** 2))
        out.append(gain)
    return w, np.array(out)
