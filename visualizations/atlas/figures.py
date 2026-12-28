"""The six figures. Every number comes from science.py."""
import numpy as np
from matplotlib.collections import LineCollection
from matplotlib.patches import Ellipse, FancyArrowPatch

from . import inputs
from . import science as S
from .palette import HEX as C

TAU = S.TAU
SEED = 20261222


def retained_pairs():
    """Masses of all pairs in range, and whether each is outside the excluded windows."""
    m = np.concatenate([inputs.masses(f) for f in S.FILES])
    m = m[(m >= 2) & (m <= 120)]
    s = S.cms_all()
    i = np.clip(np.searchsorted(s["x"] + s["half"], np.log(m)), 0, 349)
    return m, s["keep"][i]


def window_candidates():
    """Signal-window candidates in ln q2. Only counts are archived, so each is
    placed at random inside its bin."""
    s = S.lhcb()
    rng = np.random.default_rng(SEED)
    n = s["window"].astype(int)
    return np.repeat(s["x"], n) + rng.uniform(-s["half"], s["half"], n.sum())


def ease(u):
    """Thread shape: leaves the strip and enters the fold vertically."""
    u = np.clip(u, 0, 1)
    return u ** 3 * (10 - 15 * u + 6 * u * u)


def pct(ax, y):
    ax.set_yticks(y, [f"{v:+d}%".replace("-", "−") if v else "0" for v in y])


# ---------------------------------------------------------------- 1

def fig1(p):
    p.title("Fold the spectrum by one ratio and a wave appears. It needs a stiff background",
            "Every thread is one muon pair. The mass axis is cut every factor λ = exp(2π/k) and the pieces are laid on top of one another.")
    L = p.light
    top, base, feet = 9.6, 9.0, 5.2
    cx, cw, lx, lw = 0.95, 9.35, 11.15, 4.0
    m, kept = retained_pairs()
    x = np.log(m)
    ell = window_candidates()
    a = S.cms_all()

    def loom(coord, phase, x0, w, lo, hi, light, strip, seen=None):
        at = x0 + w * (coord - lo) / (hi - lo)
        L.threads("ivory", lambda y: at, top, base, light * strip)
        s = slice(None) if seen is None else seen
        to, fr = x0 + w * S.fold(phase[s]), at[s]
        gold = np.cos(phase[s]) > 0
        for c, q in (("gold", gold), ("blue", ~gold)):
            f, t = fr[q], to[q]
            L.threads(c, lambda y: f + (t - f) * ease((base - y) / (base - feet - 0.55)), base, feet, light)
            for i in range(8):                    # fade behind the dots
                L.threads(c, lambda y: t, feet - i * 0.09, feet - (i + 1) * 0.09, light * (0.93 - 0.09 * i))
            L.threads(c, lambda y: t, feet - 0.72, 2.95, light * 0.25)

    loom(x, S.OMEGA * x - S.PHI, cx, cw, np.log(2), np.log(120), 0.02, 1.3, kept)
    loom(ell, S.K * ell + S.PSI, lx, lw, np.log(0.1), np.log(19), 0.04, 1.6)

    def axis(x0, w, lo, hi, ticks, cuts, name):
        f = lambda v: x0 + w * np.log(v / lo) / np.log(hi / lo)
        for t in ticks:
            p.text(f(t), top + 0.2, f"{t:g}", 10.5, "muted", ha="center")
        for c in cuts:
            p.line([f(c)] * 2, [base, top + 0.12], "gold", 1.6)
        p.text(x0, top + 0.52, name, 10.6, "muted")
        return f

    # The axis is cut at the troughs of the predicted wave.
    f = axis(cx, cw, 2, 120, (2, 5, 10, 20, 50, 120), S.crests(S.OMEGA, -S.PHI + np.pi, 2, 120),
             "Dimuon mass (GeV), logarithmic. Gold marks: where the axis is cut")
    axis(lx, lw, 0.1, 19, (0.1, 1, 10), S.crests(S.K, S.PSI + np.pi, 0.1, 19), "q² (GeV²), logarithmic")
    p.text(cx, top + 0.86, "CMS, four files: 139,710 pairs, 74,966 outside the resonances", 13.6, weight="semibold")
    p.text(lx, top + 0.86, "LHCb signal window: 14,962", 13.6, weight="semibold")
    for (lo, hi), s in zip(S.CMS_MASKS, ("J/ψ", "ψ(2S)", "Υ", "Z")):
        p.rect(f(lo), base - 0.07, f(hi) - f(lo), 0.05, fc=C["ivory"], lw=0)
        p.text((f(lo) + f(hi)) / 2, base - 0.27, s, 10.2, ha="center", halo=3)

    # Dots: the fold as counts, from zero.
    floor = 2.95
    def dots(x0, w, obs, exp, each, across, pitch):
        n = len(obs)
        xs, ys, cs = [], [], []
        for i, v in enumerate(obs):
            c = "#f6e9c6" if abs((i + 0.5) / n - 0.5) < 0.25 else "#aebbd8"
            for j in range(int(round(v / each))):
                xs.append(x0 + w * (i + (j % across + 0.5) / across) / n)
                ys.append(floor + 0.05 + pitch * (j // across))
                cs.append(c)
        p.ax.scatter(xs, ys, s=(pitch * 72 * 0.62) ** 2, c=cs, lw=0, zorder=3)
        g = x0 + w * (np.arange(n) + 0.5) / n
        return g, lambda v: floor + 0.02 + pitch * v / each / across

    n = 72
    obs = np.histogram(S.fold(S.OMEGA * x[kept] - S.PHI), n, (0, 1))[0]
    k = a["keep"]
    th = S.OMEGA * a["x"][k] - S.PHI
    exp = S.fold_bins(th, S.OMEGA * a["half"], a["b"][k], n)
    wave = S.fold_bins(th, S.OMEGA * a["half"], (a["b"] * (1 + a["wave"] * np.cos(S.OMEGA * a["x"] - S.PHI)))[k], n)
    g, h = dots(cx, cw, obs, exp, 20, 2, 0.0655)
    p.line(g, h(wave), "gold", 3, halo=3, zorder=5)
    p.line(g, h(exp), "ink", 2, halo=2, dashes=(4, 2.4), zorder=6)

    d = S.lhcb()
    nl = 40
    fit = S.rate_fit(d["x"], d["window"], 6)
    B = np.exp(fit["null"])
    tl = S.K * d["x"] + S.PSI
    lobs = S.fold_bins(tl, S.K * d["half"], d["window"], nl)
    lexp = S.fold_bins(tl, S.K * d["half"], B, nl)
    g2, h2 = dots(lx, lw, np.histogram(S.fold(S.K * ell + S.PSI), nl, (0, 1))[0], lexp, 10, 1, 0.0455)
    p.line(g2, h2(lexp), "ink", 2, halo=2, dashes=(4, 2.4), zorder=6)

    H = S.halves()
    for x0, w, (one, two), s in ((cx, cw, H["cms"], "half a step around the frozen crest: {:,.0f} pairs, {:,.0f} expected"),
                                 (lx, lw, H["lhcb"], "predicted crest: {:,.0f} seen, {:,.0f} expected")):
        p.bracket(x0 + w / 4, x0 + 3 * w / 4, floor - 0.17)
        p.text(x0 + w / 2, floor - 0.42, s.format(*one), 11.6, weight="medium", ha="center")

    # What is left, in percent, under three backgrounds.
    y0, hh = 1.22, 0.86
    q = p.panel(cx, y0, cw, hh)
    e = exp
    for fam, size, col, lwid, z in (("polynomial", 7, "gold", 2.6, 3), ("polynomial", 12, "grey", 2.2, 4), ("spline", 16, "ink", 2.2, 5)):
        v = 100 * S.fold_bins(th, S.OMEGA * a["half"], S.excess(fam, size), n) / e
        w3 = np.exp(-0.5 * (np.arange(-6, 7) / 2) ** 2)
        v = np.convolve(np.r_[v[-6:], v, v[:6]], w3 / w3.sum(), "valid")
        q.plot((np.arange(n) + 0.5) / n, v, color=C[col], lw=lwid, zorder=z)
    q.axhline(0, color=C["faint"], lw=0.8)
    q.set(xlim=(0, 1), ylim=(-17, 25), xticks=(0.25, 0.5, 0.75), xticklabels=("−¼", "frozen crest", "+¼"))
    pct(q, (-10, 0, 10, 20))
    p.text(cx + 0.15, y0 + hh + 0.06, "What is left", 11.6, weight="semibold")
    for s, col, at in (("degree-7 background", "gold", 1.35), ("degree 12", "grey", 3.55), ("16-term spline", "ink", 4.95)):
        p.line([cx + at, cx + at + 0.25], [y0 + hh + 0.11] * 2, col, 2.4)
        p.text(cx + at + 0.33, y0 + hh + 0.06, s, 10.6, "muted")
    q = p.panel(lx, y0, lw, hh)
    v = 100 * (lobs / lexp - 1)
    w3 = np.exp(-0.5 * (np.arange(-4, 5) / 1.2) ** 2)
    v = np.convolve(np.r_[v[-4:], v, v[:4]], w3 / w3.sum(), "valid")
    u = np.linspace(0, 1, 200)
    q.plot((np.arange(nl) + 0.5) / nl, v, color=C["ivory"], lw=2.2)
    q.axhline(0, color=C["faint"], lw=0.8)
    q.axvline(0.5, color=C["orange"], lw=1.6, dashes=(4, 2.4))
    q.set(xlim=(0, 1), ylim=(-17, 25), xticks=(0.25, 0.5, 0.75), xticklabels=("−¼", "predicted crest", "+¼"))
    pct(q, (-10, 0, 10, 20))
    p.text(lx + 0.15, y0 + hh + 0.06, "Nothing rises at the predicted crest", 11.6, weight="semibold")
    p.legend(("observed", "wave", "trough", "smooth", "failed"), y=0.52,
             below="One dot: 20 CMS pairs or 10 LHCb candidates, counted from zero. Steps in the dashed line come from the excluded windows. LHCb positions inside a bin are random, because only counts are archived.")


# ---------------------------------------------------------------- 2

def nautilus(p, cx, cy, scale, x, phase, count, delta, model, w, gain, turn0, light):
    """Log spiral. Angle is the phase, radius grows by a fixed factor per turn.

    Each event is one filament. Its length is the local density over the smooth
    background, with the departure from 1 multiplied by gain.
    """
    grow = np.log(S.LAMBDA_CMS) / 2 / TAU         # radius is the square root of the mass
    rho = lambda t: scale * np.exp(grow * t)
    rng = np.random.default_rng(SEED)
    half = (phase[1] - phase[0]) / 2
    t = np.repeat(phase, count.astype(int)) + rng.uniform(-half, half, int(count.sum()))
    d = np.repeat(delta, count.astype(int))
    r0 = rho(t)
    r1 = r0 * (1 + 0.33 * (1 + gain * d))
    ang = t + turn0
    X = cx + np.column_stack([r0, r1]) * np.cos(ang)[:, None]
    Y = cy + np.column_stack([r0, r1]) * np.sin(ang)[:, None]
    # Equal light per event: outer filaments are longer, so they are drawn fainter.
    for c, q in (("gold", d > 0), ("blue", d <= 0)):
        p.light.strokes(c, X[q], Y[q], light * (r0[q] / (scale * 6)) ** 0.6)
    return rho, turn0


def fig2(p):
    p.title("A wave in log mass is a spiral: one turn, one multiplication",
            "Every filament is one event. Angle is the phase of the wave, radius grows with mass, so a true repeat lands on the same ray, enlarged.")
    a = S.cms_all()
    k = a["keep"]
    th = S.OMEGA * a["x"] - S.PHI
    rel = S.smooth((a["n"] - a["b"]) / a["b"], k, 3)
    gain = 1.5
    cx, cy, sc = 4.75, 7.55, 0.25
    up = np.radians(72)
    rho, _ = nautilus(p, cx, cy, sc, a["x"], th[k], a["n"][k], rel[k], None, S.OMEGA, gain, up, 0.085)

    def curve(rho, cx, cy, t, d, turn0):
        r = rho(t) * (1 + 0.33 * (1 + gain * d))
        return cx + r * np.cos(t + turn0), cy + r * np.sin(t + turn0)

    for i, j in S.segments(k):
        t = np.linspace(th[i] - S.OMEGA * a["half"], th[j - 1] + S.OMEGA * a["half"], 400)
        amp = np.interp(t, th, a["wave"])
        p.line(*curve(rho, cx, cy, t, amp * np.cos(t), up), "gold", 2.2, halo=2.4, zorder=4)
    # Crest ray.
    c = S.crests(S.OMEGA, -S.PHI, 2, 120)
    tc = S.OMEGA * np.log(c) - S.PHI
    end = rho(tc[-1]) * 1.42
    p.line([cx, cx + end * np.cos(up)], [cy, cy + end * np.sin(up)], "gold", 1.1, zorder=5)
    for m, t in zip(c, tc):
        r = rho(t)
        p.ax.plot(cx + r * np.cos(up), cy + r * np.sin(up), "o", ms=6, color=C["gold"], mec=C["page"], mew=1.2, zorder=6)
    for m, t in zip(c[1:], tc[1:]):
        r = rho(t) * 1.0
        p.text(cx + r * np.cos(up) + 0.13, cy + r * np.sin(up) - 0.05, f"{m:.3g}", 10.8 if t > 12 else 9.6, halo=3.5, zorder=7, weight="medium", ha="left")
    p.text(cx + end * np.cos(up) + 0.1, cy + end * np.sin(up) + 0.05, "crests of the\nfrozen wave, GeV", 10.8, "muted")
    p.head(0.6, p.h - 1.62, "CMS, 74,966 pairs", "one turn = mass × 2.4456")

    s = S.lhcb()
    f = S.rate_fit(s["x"], s["window"], 6)
    B = np.exp(f["null"])
    tl = S.K * s["x"] + S.PSI
    full = np.isin(np.round(s["all_x"], 9), np.round(s["x"], 9))
    v = np.full(len(s["all_x"]), 0.0)
    v[full] = (s["window"] - B) / B
    w = np.full(len(s["all_x"]), 0.0)
    w[full] = B
    num, den = S.smooth(v * w, full, 5), S.smooth(w, full, 5)
    dl = (num / den)[full]
    lx, ly, ls = 12.15, 7.45, 0.86
    rl, _ = nautilus(p, lx, ly, ls, s["x"], tl, s["window"], dl, None, S.K, gain, up, 0.30)
    own = f["psi"] - S.PSI
    for i, j in S.segments(full):
        t = np.linspace(S.K * (s["all_x"][i] - s["half"]) + S.PSI, S.K * (s["all_x"][j - 1] + s["half"]) + S.PSI, 400)
        p.line(*curve(rl, lx, ly, t, np.exp(f["A"] * np.cos(t + own)) - 1, up), "gold", 2, halo=2.4, zorder=4)
    e = rl(tl.max()) * 1.42
    p.line([lx, lx + e * np.cos(up)], [ly, ly + e * np.sin(up)], "orange", 1.8, dashes=(4, 2.4), zorder=5)
    p.text(lx + e * np.cos(up) + 0.08, ly + e * np.sin(up) + 0.05, "phase carried over\nfrom CMS: amplitude 0", 10.8, "orange")
    e *= 0.92
    b = up - own
    p.line([lx, lx + e * np.cos(b)], [ly, ly + e * np.sin(b)], "gold", 1.1, zorder=5)
    p.text(lx + e * np.cos(b) + 0.08, ly + e * np.sin(b) - 0.05, "its own\nbest phase", 10.8, "muted", ha="left")
    p.head(9.45, p.h - 1.62, "LHCb, 14,962 candidates", "one turn = q² × 5.981. The same as mass × 2.4456 by algebra (q² = m²)")

    # Turn by turn.
    y = 3.15
    p.head(0.6, 4.5, "Lay the turns side by side and all should match. The last CMS turn, around the Z, is far stronger",
           "Left, CMS about the frozen phase. Right, LHCb about its own fitted phase. Band: density over the smooth background, departures × 1.5. Numbers: in-phase amplitude ± 1 s.e.")
    tc = S.turns_cms()
    tw = 1.55
    def strip(x0, turn, th, keep, d, half, tail):
        m = keep & (np.floor(th / TAU + 0.5) == turn["turn"])
        for i, j in S.segments(m):
            q = np.r_[th[i] - half, th[i:j], th[j - 1] + half] / TAU + 0.5 - turn["turn"]
            v = 0.24 * (1 + gain * np.r_[d[i], d[i:j], d[j - 1]])
            p.ax.fill_between(x0 + tw * np.clip(q, 0, 1), y - v, y + v, color=C["ivory"], alpha=0.8, lw=0, zorder=2)
        u = np.linspace(0, 1, 100)
        g = 0.24 * (1 + gain * turn["g"] * np.cos(TAU * (u - 0.5)))
        for sgn in (-1, 1):
            p.line(x0 + tw * u, y + sgn * g, "gold", 1.8, halo=1.8, zorder=3)
        p.text(x0 + tw / 2, y - 0.75, f"{100 * turn['g']:+.0f}% ± {100 * turn['se']:.0f}%", 11, weight="semibold", ha="center")
        p.text(x0 + tw / 2, y + 0.58, tail, 10.2, "muted", ha="center")
    rel0 = np.nan_to_num(rel)
    x0 = 0.6
    for n, t in enumerate(tc):
        lo, hi = (max(2, np.exp((TAU * (t["turn"] - 0.5) + S.PHI) / S.OMEGA)), min(120, np.exp((TAU * (t["turn"] + 0.5) + S.PHI) / S.OMEGA)))
        strip(x0 + n * (tw + 0.05), t, th, k, rel0, S.OMEGA * a["half"], f"{lo:.3g} to {hi:.3g} GeV")
    ta = S.K * s["all_x"] + f["psi"]
    da = np.zeros(len(ta))
    da[full] = dl
    x0 = 8.85
    for n, t in enumerate(S.turns_lhcb()):
        lo, hi = (max(0.1, np.exp((TAU * (t["turn"] - 0.5) - f["psi"]) / S.K)), min(19, np.exp((TAU * (t["turn"] + 0.5) - f["psi"]) / S.K)))
        strip(x0 + n * (tw + 0.05), t, ta, full, da, S.K * s["half"], f"{lo:.2g} to {hi:.2g} GeV²")

    # Crests against crests, turns against whole numbers.
    q = p.panel(1.75, 1.12, 6.9, 0.72)
    p.head(0.6, 2.02, "LHCb crests do not sit on the CMS crests")
    rows = ((c, "gold", "CMS"), (np.sqrt(S.crests(S.K, f["psi"], 0.1, 19)), "ivory", "LHCb"))
    for i, (v, col, nm) in enumerate(rows):
        q.axhline(-i, color=C["hair"], lw=5)
        q.plot(v, [-i] * len(v), "o", ms=9, color=C[col], clip_on=False)
        for z in v:
            q.text(z * 1.1, -i, f"{z:.3g}", fontsize=10.2, color=C["muted"], va="center")
        q.text(0.27, -i, nm, fontsize=10.8, color=C["ink"], ha="right", va="center")
    q.set(xscale="log", xlim=(0.3, 125), ylim=(-1.6, 0.6), yticks=())
    q.set_xticks((0.3, 1, 3, 10, 30, 100), ("0.3", "1", "3", "10", "30", "100"))
    q.minorticks_off()
    q.spines["left"].set_visible(False)
    p.text(8.75, 0.93, "GeV", 10.5, "muted")
    q = p.panel(11.75, 1.12, 3.1, 0.72)
    p.head(9.45, 2.02, "No data range holds a whole number of turns")
    V = S.vetoes()
    tn = (("CMS range", S.OMEGA * np.log(60) / TAU, "gold"), ("LHCb range", S.K * np.log(190) / TAU, "ivory"),
          ("LHCb, vetoes cut", V["baseline_wide"]["n"], "ivory"))
    for i, (nm, v, col) in enumerate(tn):
        q.plot([0, v], [-i, -i], color=C[col], lw=5, solid_capstyle="butt")
        q.text(v + 0.1, -i, f"{v:.2f}", fontsize=10.4, color=C["ink"], va="center")
        q.text(-0.12, -i, nm, fontsize=10.6, color=C["muted"], ha="right", va="center")
    for v in range(1, 6):
        q.axvline(v, color=C["faint"], lw=0.8, zorder=0)
    q.set(xlim=(0, 5.2), ylim=(-2.6, 0.6), yticks=(), xticks=range(6))
    p.legend(("observed", "wave", "below", "failed"), y=0.5,
             below="Filaments: gold where the smoothed density is above the smooth background, blue below. Gaps: excluded windows. Radius: square root of mass, so inner turns stay visible. Four CMS files added.")


# ---------------------------------------------------------------- 3

def fig3(p):
    p.title("A logarithm turns equal ratios into equal steps, and lets a wave be frozen",
            "Every pair in CMS file G2 is a ray: up from its mass, reflected by the curve ln m. Uneven gold crests become an even ladder.")
    s = S.spectrum("G2")
    k = s["keep"]
    m = inputs.masses("G2")
    m = m[(m >= 2) & (m <= 120)]
    x = np.log(m)
    kept = k[np.clip(np.searchsorted(s["x"] + np.log(60) / 700, x), 0, 349)]
    x0, x1, y0, y1 = 0.95, 7.05, 7.45, 11.65
    X = lambda v: x0 + (x1 - 0.45 - x0) * (np.asarray(v) - 2) / 118
    Y = lambda v: y0 + (y1 - y0) * (np.asarray(v) - np.log(2)) / np.log(60)
    gold = np.cos(S.OMEGA * x - S.PHI) > 0
    for c, q, w in (("gold", kept & gold, 0.05), ("blue", kept & ~gold, 0.05), ("grey", ~kept, 0.007)):
        a, b = X(m[q]), Y(x[q])
        p.light.strokes(c, np.column_stack([a, a]), np.column_stack([np.full(len(a), y0 - 0.1), b]), w)
        p.light.strokes(c, np.column_stack([a, np.full(len(a), x1)]), np.column_stack([b, b]), w)
    t = np.linspace(2, 120, 400)
    p.line(X(t), Y(np.log(t)), "#ffffff", 3, halo=2, zorder=5)
    p.text(2.35, 11.0, "ln m", 15)
    cr = S.crests(S.OMEGA, -S.PHI, 2, 120)
    for c in cr:
        p.line([X(c)] * 2, [y0 - 0.1, y0 - 0.26], "gold", 2.2)
    for v in (20, 40, 60, 80, 100, 120):
        p.text(X(v), y0 - 0.47, f"{v}", 10.5, "muted", ha="center")
    p.text(x0, y0 - 0.77, "dimuon mass (GeV), linear scale. Gold ticks: crests of the frozen wave. Grey: excluded windows", 10.6, "muted")

    # Ladder columns.
    for c in cr:
        y = Y(np.log(c))
        p.rect(x1, y - (y1 - y0) / (np.log(60) * S.OMEGA) * np.pi / 2, 15.4 - x1, (y1 - y0) / (np.log(60) * S.OMEGA) * np.pi, fc=C["gold"], alpha=0.10, lw=0)
        p.text(15.4, y, f"{c:.3g}", 10.8, "muted", ha="right", va="center")
    p.text(15.4, y1 + 0.18, "crest, GeV", 10.6, "muted", ha="right")
    yy = Y(s["x"])
    dy = (y1 - y0) / 350
    lg = lambda v: 2.0 * np.log(np.maximum(v, 10) / 10) / np.log(200)
    c0 = 7.3
    p.ax.barh(yy, np.where(k, lg(s["n"]), 0), dy * 1.02, c0, color=C["ivory"], lw=0, zorder=2)
    p.ax.barh(yy, np.where(k, 0, lg(np.minimum(s["n"], 2000))), dy * 1.02, c0, color=C["grey"], alpha=0.35, lw=0, zorder=2)
    for i, j in S.segments(k):
        p.line(c0 + lg(s["b"][i:j]), yy[i:j], "ink", 1.8, halo=2, dashes=(4, 2.4), zorder=4)
    c1 = 10.75
    q = S.locked(s["x"][k], s["r"][k])
    u = np.linspace(np.log(2), np.log(120), 800)
    wv = 0.2 * q["A"] * np.cos(S.OMEGA * u - S.PHI)
    p.line([c1] * 2, [y0, y1], "faint", 0.8)
    p.ax.fill_betweenx(Y(u), c1, c1 + wv, color=C["gold"], alpha=0.3, lw=0)
    p.line(c1 + wv, Y(u), "gold", 2.4)
    c2 = 12.75
    p.line([c2] * 2, [y0, y1], "faint", 0.8)
    r = S.smooth(s["r"], k, 1.2)
    p.ax.barh(yy, np.where(k, 0.2 * np.nan_to_num(r), 0), dy * 1.02, c2, color=C["ivory"], lw=0, zorder=2)
    for cx, a, b in ((c0, "Observed pairs", "log scale"), (c1 - 0.55, "Frozen wave", "amplitude 0.971σ"), (c2 - 0.65, "What a degree-7", "background leaves")):
        p.text(cx, y1 + 0.43, a, 11.4, weight="semibold")
        p.text(cx, y1 + 0.18, b, 11.4 if "back" in b else 10.6, "ink" if "back" in b else "muted", weight="semibold" if "back" in b else "regular")
    for cx in (c1, c2):
        p.line([cx, cx + 0.4], [y0 - 0.2] * 2, "muted", 1)
        p.text(cx + 0.2, y0 - 0.45, "2σ", 10.4, "muted", ha="center")

    # The four scans.
    p.head(0.6, 5.85, "One frequency chosen, then carried through three files", "Free-phase score Δχ² at every frequency, degree-7 background. Gold: the frozen k")
    a0, a1 = 1.55, 7.6
    fx = lambda w: a0 + (a1 - a0) * (w - 3.1) / (40 - 3.1)
    info = dict(H1="chosen here, best of 1,000", H2="same run period", G1="other run period", G2="frequency and phase frozen")
    best = S.own_best()
    for i, f in enumerate(S.FILES):
        w, d = S.scan(f)
        g = w <= 40
        yb = 4.25 - i * 0.9
        h = d[g] / 155.4 * 0.95
        p.ax.fill_between(fx(w[g]), yb, yb + h, color=C["ivory"] if f == "G2" else C["grey"], alpha=0.92 if f == "G2" else 0.75, lw=0, zorder=3 + i)
        p.line(fx(w[g]), yb + h, "page", 1.2, zorder=3 + i)
        p.line([a0, a1], [yb, yb], "faint", 0.7, zorder=3 + i)
        p.text(a0 - 0.15, yb + 0.1, f, 12, weight="semibold", ha="right")
        p.text(a1, yb + 0.42, info[f], 10.6, "muted", ha="right", halo=3, zorder=9)
        p.text(a1, yb + 0.16, f"own peak k = {best[f][0]:.2f}", 10.6, "ink", ha="right", halo=3, zorder=9)
    p.line([fx(S.OMEGA)] * 2, [1.5, 5.25], "gold", 2, zorder=8)
    p.text(fx(S.OMEGA) + 0.1, 5.05, "k = 7.0258", 11, weight="medium", halo=3, zorder=9)
    for v in (5, 10, 20, 30, 40):
        p.line([fx(v)] * 2, [1.55, 1.48], "faint", 0.9)
        p.text(fx(v), 1.27, f"{v}", 10.5, "muted", ha="center")
    p.text((a0 + a1) / 2, 1.0, "log-frequency k", 10.8, "muted", ha="center")

    # Phase dials.
    def dial(cx, cy, R, rings):
        for r in rings:
            p.ax.add_patch(Ellipse((cx, cy), 2 * r * R, 2 * r * R, fc="none", ec=C["hair"], lw=1.1))
        p.line([cx - R, cx + R], [cy, cy], "hair", 1)
        p.line([cx, cx], [cy - R, cy + R], "hair", 1)
    cx, cy, R = 9.95, 3.1, 1.35
    p.head(8.35, 5.85, "CMS phases agree", "Arrow: amplitude and phase, degree 7.\nUp: frozen phase. Ellipse: 1 s.e.")
    dial(cx, cy, R, (0.5, 1))
    for i, f in enumerate(S.FILES):
        d = S.spectrum(f)
        z = S.quadratures(d["x"][d["keep"]], d["r"][d["keep"]])
        rot = np.array([[np.cos(np.pi / 2 - S.PHI), -np.sin(np.pi / 2 - S.PHI)], [np.sin(np.pi / 2 - S.PHI), np.cos(np.pi / 2 - S.PHI)]])
        v = rot @ [z["a"], z["b"]]
        ev, vec = np.linalg.eigh(rot @ z["cov"] @ rot.T)
        p.ax.add_patch(Ellipse((cx + R * v[0], cy + R * v[1]), *(2 * R * np.sqrt(ev)), angle=np.degrees(np.arctan2(vec[1, 0], vec[0, 0])),
                               fc=C["ivory"], alpha=0.16, lw=0))
        p.ax.add_patch(FancyArrowPatch((cx, cy), (cx + R * v[0], cy + R * v[1]), arrowstyle="-|>", mutation_scale=13, shrinkA=0, shrinkB=0,
                                       color=C["ivory"] if f == "G2" else "#a9adba", lw=2, zorder=4))
        lab = dict(H1=(-0.55, 0.62), H2=(0.42, 1.12), G1=(-0.62, 1.12), G2=(-0.5, 1.33))[f]
        lab = dict(H1=(0.45, 0.72), H2=(0.5, 1.1), G1=(-0.52, 1.02), G2=(-0.52, 1.24))[f]
        p.line([cx + R * v[0], cx + R * lab[0] * 0.92], [cy + R * v[1], cy + R * lab[1]], "faint", 0.8)
        p.text(cx + R * lab[0], cy + R * lab[1], f, 10.8, ha="left" if lab[0] > 0 else "right", va="center", weight="medium")
    p.line([cx, cx], [cy, cy + R * 1.18], "gold", 1.4, zorder=3)
    p.text(cx + 0.06, cy - R * 0.5 - 0.17, "0.5", 9.6, "faint")
    p.text(cx + 0.06, cy - R - 0.17, "1 σ", 9.6, "faint")
    p.text(8.35, 1.2, "G2 at the frozen phase: Δχ² = 126.28", 11, weight="medium")
    p.text(8.35, 0.96, "audit rerun 126.275001, record 126.2832399542", 9.8, "muted")

    cx = 13.7
    p.head(12.1, 5.85, "LHCb phases do not", "Distance out: background degree, 2 to 6.\nUp: phase predicted from CMS.")
    dial(cx, cy, R, (0.2, 0.4, 0.6, 0.8, 1))
    rows = S.crossrun()
    for key, mk, col in (("A", "o", "ivory"), ("B", "s", "grey")):
        rr = np.array([(d["degree"] - 1) / 5 for d in rows])
        an = np.pi / 2 - np.array([d[key] for d in rows]) + S.PSI
        p.line(cx + R * rr * np.cos(an), cy + R * rr * np.sin(an), col, 1.1, alpha=0.7)
        p.ax.plot(cx + R * rr * np.cos(an), cy + R * rr * np.sin(an), mk, ms=6.5, color=C[col], mec=C["page"], mew=1, zorder=5)
    p.line([cx, cx], [cy, cy + R * 1.12], "orange", 2, dashes=(4, 2.4), zorder=4)
    p.ax.plot([12.2, 13.6], [1.26, 1.26], "o", ms=0)
    p.ax.plot(12.17, 1.25, "o", ms=6.5, color=C["ivory"])
    p.text(12.3, 1.2, "run group A", 10.6, "muted")
    p.ax.plot(13.62, 1.25, "s", ms=6.5, color=C["grey"])
    p.text(13.75, 1.2, "run group B", 10.6, "muted")
    p.text(12.1, 0.96, "Fixed CMS phase: amplitude 0, p = 1", 9.8, "muted")
    p.legend(("observed", "wave", "trough", "smooth", "failed"), y=0.45)


# ---------------------------------------------------------------- 4

def fig4(p):
    p.title("The data never change. What counts as background does",
            "Each curtain is the same G2 residual after one background is refitted. Height: score of a wave at every frequency. Back: stiff. Front: flexible.")
    sizes = list(range(20, 4, -1))
    w, Z = S.landscape(sizes)
    x0, x1, y0 = 1.0, 11.6, 6.75
    sx, sy = 0.2, 0.2
    hz = 2.6 / Z.max()
    f = lambda v: x0 + (x1 - x0) * (v - 3.1) / (40 - 3.1)
    fine = np.linspace(3.1, 40, 2600)
    for i, d in reversed(list(enumerate(sizes))):
        dx, yb = i * sx, y0 + i * sy
        z = np.interp(fine, w, Z[i]) * hz
        top = yb + z
        # Curtains in front hide those behind.
        near = np.max([np.interp(f(fine) + dx, f(fine) + j * sx, y0 + j * sy + np.interp(fine, w, Z[j]) * hz, left=-9, right=-9)
                       for j in range(i)] + [np.full(len(fine), -9.0)], 0)
        lo = np.maximum(yb, near)
        q = top > lo
        c = "gold" if d == 7 else "blue"
        p.light.strokes(c, np.repeat((f(fine) + dx)[q, None], 2, 1), np.column_stack([lo, top])[q], 0.42 if d == 7 else 0.2 + 0.3 * (20 - d) / 15)
        v = np.where(q, top, np.nan)
        p.line(f(fine) + dx, v, "gold" if d == 7 else "ivory", 2.4 if d == 7 else 0.9, alpha=1 if d == 7 else 0.75, zorder=3)
        if d in (5, 7, 12, 20):
            p.text(x1 + dx + 0.12, yb - 0.04, {7: "degree 7 (historical)"}.get(d, f"degree {d}"), 10.8, "ink" if d in (7, 12) else "muted")
    n = len(sizes) - 1
    a = np.interp(S.OMEGA, fine, fine)
    line = [(f(a) + i * sx, y0 + i * sy) for i in range(n + 1)]
    p.line(*zip(*line), "gold", 1.2, dashes=(5, 3), zorder=6)
    p.text(f(a), y0 - 0.55, "frozen k = 7.0258", 10.8, "ink", ha="center", weight="medium")
    p.line([f(a)] * 2, [y0 - 0.36, y0], "gold", 1.4)
    for v in (10, 20, 30, 40):
        p.text(f(v), y0 - 0.28, f"{v}", 10.5, "muted", ha="center")
    p.text(f(30), y0 - 0.55, "log-frequency k", 10.8, "muted", ha="center")
    i7 = sizes.index(7)
    p.text(8.3, 11.75, "From degree 7 to degree 8 the best score", 11.6)
    p.text(8.3, 11.45, f"at any k up to 40 falls from {Z[i7].max():.0f} to {Z[i7 - 1].max():.0f}", 11.6)
    p.text(8.3, 11.13, "first-order refits of the archived residual, phase free", 10.2, "muted")

    # Information left.
    P = S.projection()
    q = p.panel(1.25, 1.55, 3.75, 3.3)
    p.head(0.6, 5.5, "How much of the wave is left to test", "Share of the information, sᵀ(1 − XX⁺)s, by background")
    for fam, col, mk in (("polynomial", "gold", "o"), ("spline", "ivory", "s")):
        v = [(r["size"], 100 * r["fraction"]) for r in P if r["family"] == fam]
        q.plot(*zip(*v), "-", color=C[col], lw=1.4, alpha=0.6)
        q.plot(*zip(*v), mk, color=C[col], ms=5.5, mec=C["page"], mew=0.8)
    g = {(r["family"], r["size"]): 100 * r["fraction"] for r in P}
    for key, at, s in ((("polynomial", 7), (8.6, 88), "degree 7: 73%"), (("polynomial", 12), (13.4, 40), "degree 12: 22%"), (("spline", 16), (14.6, 17), "16-term spline: 0.8%")):
        q.annotate(s, (key[1], g[key]), at, fontsize=10.6, color=C["ink"], arrowprops=dict(arrowstyle="-", color=C["muted"], lw=0.8, shrinkB=4), va="center")
    q.set(xlim=(-0.5, 24.5), ylim=(0, 104), yticks=(0, 50, 100), yticklabels=("0", "50%", "100%"), xlabel="polynomial degree, or spline terms")
    q.plot(13.2, 101, "o", color=C["gold"], ms=5.5, clip_on=False), q.text(13.9, 101, "polynomial", fontsize=10.4, color=C["muted"], va="center")
    q.plot(19.4, 101, "s", color=C["ivory"], ms=5.5, clip_on=False), q.text(20.1, 101, "spline", fontsize=10.4, color=C["muted"], va="center")

    # All audited backgrounds.
    q = p.panel(6.1, 1.55, 3.3, 3.3)
    p.head(5.55, 5.5, "Better fits leave less wave", "All 52 audited backgrounds of the G2 counts")
    B = S.background_scores()
    q.plot([b["deviance"] for b in B], [b["q"] for b in B], "o", color=C["ivory"], ms=6, mec=C["page"], mew=0.8)
    for nm, at, s in (("cheb_d7", (190, 185), "degree 7,\n126.28"), ("cheb_d12", (78, 60), "degree 12")):
        b = next(b for b in B if b["model"] == nm)
        q.plot(b["deviance"], b["q"], "o", color=C["gold"], ms=8, mec=C["page"], mew=1)
        q.annotate(s, (b["deviance"], b["q"]), at, fontsize=10.6, color=C["ink"], arrowprops=dict(arrowstyle="-", color=C["muted"], lw=0.8, shrinkB=5), va="center", linespacing=1.4)
    q.set(xscale="log", xlim=(65, 8500), ylim=(-8, 345), yticks=(0, 100, 200, 300), xlabel="misfit of the background (deviance)")
    q.set_xticks((100, 300, 1000, 3000), ("100", "300", "1,000", "3,000"))
    q.minorticks_off()
    p.text(6.2, 4.95, "Δχ² of the frozen wave", 10.4, "muted")

    # Pseudo-spectra as dots.
    p.head(10.0, 5.5, "Spectra with no added wave can look like G2", "12,000 simulated spectra, one dot per 10. Fitted amplitude.")
    T = S.trials()
    gx = lambda v: 11.55 + (15.35 - 11.55) * (np.asarray(v) + 0.45) / 2.75
    lab = dict(cheb_d7=("degree 7", "0"), spline_s1=("smooth spline", "673"), pois_poly12=("degree 12", "811"))
    lab["pspline_16_0.1"] = ("16-knot spline", "393")
    step = 0.0475
    for i, fam in enumerate(S.FAMILIES):
        yb = 4.1 - i * 0.84
        p.line([11.55, 15.35], [yb - 0.02] * 2, "hair", 1)
        for amp in (1, 0.5, 0):
            v = T[fam, amp]
            nb = int(round(2.75 / 0.0344))
            h, e = np.histogram(v, nb, (-0.45, 2.3))
            xs, ys = [], []
            for c, u in zip(h, (e[1:] + e[:-1]) / 2):
                for j in range(int(round(c / 10))):
                    xs.append(gx(u)), ys.append(yb + 0.03 + j * step)
            p.ax.scatter(xs, ys, s=5.2, lw=0, color=C["aqua"] if amp == 0 else C["grey"], alpha=1 if amp == 0 else 0.55, zorder=3 if amp == 0 else 2)
        p.text(11.4, yb + 0.22, lab[fam][0], 10.8, ha="right")
        p.text(11.4, yb - 0.02, f"{lab[fam][1]} in 1,000", 10.4, "muted", ha="right")
    p.line([gx(0.971)] * 2, [1.55, 4.72], "gold", 1.8, zorder=6)
    p.text(gx(0.971) + 0.08, 4.72, "G2: 0.971", 10.8, weight="medium", halo=3, zorder=7)
    for v in (0, 0.5, 1, 1.5, 2):
        p.text(gx(v), 1.27, f"{v:g}", 10.5, "muted", ha="center")
    p.text(11.4, 1.27, "true background,\nshare reaching G2", 10, "muted", ha="right", va="center", linespacing=1.35)
    p.text((11.55 + 15.35) / 2, 1.0, "aqua: no wave added. Grey: 0.5 and 1 added", 10.4, "muted", ha="center")
    p.legend(("observed", "wave", "simulation"), y=0.52,
             below="Curtains: gold is the historical degree-7 background, blue the other degrees. The three flexible simulated backgrounds were themselves fitted to G2, so they may already hold a wave-like shape: an ambiguity, not evidence of absence.")


# ---------------------------------------------------------------- 5

def fig5(p):
    p.title("The sidebands lean like the signal, so the transfer cannot be identified",
            "LHCb counts as filaments around a cylinder, one turn per period of the frozen frequency. A wave pushes every turn to the same side.")
    s = S.lhcb()
    co = S.coils(6)
    lo, hi = np.log(0.1), np.log(19)
    y0, y1, R, tilt, gain = 6.3, 10.2, 0.7, 0.38, 1.7
    turn = 2.0                                    # puts the common phase on the right
    Y = lambda l: y0 + (y1 - y0) * (l - lo) / (hi - lo)
    rng = np.random.default_rng(SEED)
    spec = (("lower", 2.05, "Lower B-mass sideband", "gold"), ("window", 4.75, "Signal window", "gold"),
            ("upper", 7.45, "Upper B-mass sideband", "gold"), ("window_vs_pool", 10.75, "Signal ÷ everything", "gold"),
            ("lower_vs_upper", 13.75, "Lower ÷ upper sideband", "orange"))
    full = np.isin(np.round(s["all_x"], 9), np.round(s["x"], 9))
    for key, cx, name, col in spec:
        c = co[key]
        ratio, w = c["ratio"], c["weight"]
        base = w / ratio if key in ("window", "lower", "upper") else w
        def grid(v):
            g = np.zeros(len(full))
            g[full] = v
            return g
        d = (S.smooth(grid(ratio * base), full, 4) / S.smooth(grid(base), full, 4))[full] - 1
        n = np.round(w * 15000 / w.sum()).astype(int)
        l = np.repeat(s["x"], n) + rng.uniform(-s["half"], s["half"], n.sum())
        dd = np.repeat(d, n)
        b = S.K * l + turn
        P = lambda r, b, l: (cx + R * r * np.cos(b), Y(l) + tilt * R * r * np.sin(b))
        r1 = 1 + gain * dd
        a0, a1 = P(np.full(len(l), 0.12), b, l), P(r1, b, l)
        front = 0.10 * (1 - 0.45 * np.sin(b))
        for cc, q in ((col, dd > 0), ("blue", dd <= 0)):
            for lo_, hi_ in ((0, 0.5), (0.5, 1.01)):
                m = q & ((np.sin(b) + 1) / 2 >= lo_) & ((np.sin(b) + 1) / 2 < hi_)
                p.light.strokes(cc, np.column_stack([a0[0], a1[0]])[m], np.column_stack([a0[1], a1[1]])[m], front[m])
        # Smooth background: the unit helix. Fitted wave: the leaning one.
        for i, j in S.segments(full):
            u = np.linspace(s["all_x"][i] - s["half"], s["all_x"][j - 1] + s["half"], 500)
            bb = S.K * u + turn
            p.line(*P(np.ones(500), bb, u), "ink", 0.9, alpha=0.65, dashes=(4, 2.4), zorder=3)
            p.line(*P(1 + gain * (np.exp(c["A"] * np.cos(S.K * u + c["psi"])) - 1), bb, u), col, 2, halo=1.6, zorder=4)
        p.line([cx, cx], [5.05, y1 + 0.25], "faint", 0.8, zorder=1)
        # Floor: all turns stacked.
        fy = 5.05
        nb = 32
        ph = S.K * s["x"] + turn
        num = S.fold_bins(ph, S.K * s["half"], ratio * base, nb)
        den = S.fold_bins(ph, S.K * s["half"], base, nb)
        ker = np.exp(-0.5 * (np.arange(-6, 7) / 2) ** 2)
        sm = lambda v: np.convolve(np.r_[v[-6:], v, v[:6]], ker, "valid")
        fl = sm(num) / sm(den)
        bb = (np.arange(nb + 1) + 0.5) / nb * TAU - np.pi
        rr = 1 + gain * (np.r_[fl, fl[0]] - 1)
        th = np.linspace(0, TAU, 300)
        spl = np.interp(np.linspace(0, nb, 300), np.arange(nb + 1), rr)
        bs = np.interp(np.linspace(0, nb, 300), np.arange(nb + 1), bb)
        p.ax.fill(cx + R * spl * np.cos(bs), fy + tilt * R * spl * np.sin(bs), color=C["ivory"], alpha=0.10, lw=0)
        p.line(cx + R * np.cos(th), fy + tilt * R * np.sin(th), "ink", 1, alpha=0.7, dashes=(4, 2.4))
        p.line(cx + R * spl * np.cos(bs), fy + tilt * R * spl * np.sin(bs), "ivory", 2, zorder=4)
        g = 1 + gain * (np.exp(c["A"] * np.cos(th - turn + c["psi"])) - 1)
        p.line(cx + R * g * np.cos(th), fy + tilt * R * g * np.sin(th), col, 2, zorder=5)
        # Predicted direction.
        q = turn - S.PSI
        p.line([cx, cx + 1.35 * R * np.cos(q)], [fy, fy + tilt * 1.35 * R * np.sin(q)], "orange", 1.3, dashes=(3, 2), zorder=6)
        p.text(cx, y1 + 0.92, name, 12.6, weight="semibold", ha="center")
        amp = c["A"]
        p.text(cx, y1 + 0.64, f"amplitude {amp:.3f}" if amp < 0.1 else f"amplitude {amp:.2f}", 11, "muted", ha="center")
    p.text(0.72, y1 + 0.1, "19", 10.5, "muted", ha="right")
    for v in (0.1, 1, 10):
        p.text(0.72, Y(np.log(v)) - 0.05, f"{v:g}", 10.5, "muted", ha="right")
    p.text(0.6, y1 + 0.42, "q² (GeV²)", 10.4, "muted")
    p.bracket(1.1, 8.4, 4.42)
    p.text(4.75, 4.12, "counts over a degree-6 smooth curve: all three lean the same way", 11.6, ha="center", weight="medium")
    p.bracket(9.85, 14.75, 4.42)
    p.text(12.3, 4.12, "fractions: the signal is flat, the control is not", 11.6, ha="center", weight="medium")
    p.text(0.6, 5.0, "all turns\nstacked", 10.4, "muted", va="center")

    # Tests.
    q = p.panel(3.15, 1.5, 4.5, 1.65)
    p.head(0.6, 3.55, "The control without signal responds most")
    rows = S.pr12()
    for i, (nm, T, pv, crit, c) in enumerate(rows):
        col = C["orange"] if c == "red" else C["gold"]
        q.plot([1e-3, max(T, 1e-3)], [-i, -i], color=col, lw=1.6, alpha=0.8)
        q.plot(max(T, 1e-3), -i, "o", color=col, ms=7, clip_on=False)
        q.text(6e-4, -i, nm, fontsize=10.8, color=C["ink"], ha="right", va="center")
        q.text(700, -i, "p = 0.0001" if pv < 1.5e-4 else f"p = {pv:.2g}" if pv < 0.1 else f"p = {pv:.2f}" if pv < 0.995 else "p = 1.00", fontsize=10.6, color=C["muted"], va="center")
    q.axvline(5.99, color=C["muted"], lw=1, dashes=(4, 2.4))
    q.text(5.99, 0.72, "5% level", fontsize=10.2, color=C["muted"], ha="center")
    q.set(xscale="log", xlim=(1e-3, 500), ylim=(-5.6, 0.6), yticks=())
    q.set_xticks((1e-3, 0.1, 10), ("0.001", "0.1", "10"))
    q.minorticks_off()
    q.spines["left"].set_visible(False)
    p.text(5.4, 0.98, "likelihood ratio T, log scale", 10.6, "muted", ha="center")

    q = p.panel(10.95, 1.5, 1.75, 1.65)
    p.head(9.55, 3.55, "Vetoes set the turn count")
    V = S.vetoes()
    names = dict(tight="narrow vetoes", signal_box_low="shifted down", signal_box_high="shifted up")
    vv = sorted(V.items(), key=lambda t: -t[1]["n"])
    for i, (k, v) in enumerate(vv):
        q.plot([2.45, v["n"]], [-i, -i], color=C["ivory"], lw=1.4, alpha=0.7)
        q.plot(v["n"], -i, "o", color=C["ivory"], ms=6.5)
        q.text(v["n"] + 0.035, -i, f"{v['n']:.2f}", fontsize=10.4, color=C["ink"], va="center")
        q.text(2.43, -i, VETO.get(k, k), fontsize=10.6, color=C["muted"], ha="right", va="center")
    q.axvline(3, color=C["faint"], lw=1)
    q.set(xlim=(2.45, 3.02), ylim=(-len(vv) + 0.4, 0.6), yticks=(), xticks=(2.5, 3), xticklabels=("2.5", "3 turns"))
    q.spines["left"].set_visible(False)
    p.head(13.35, 3.55, "PR 12 verdict")
    p.text(13.35, 3.3, "transfer not\nidentifiable", 12.4, "orange", weight="semibold", va="top")
    p.text(13.35, 2.6, "The signal test moves\nfrom p = 1.00 to 0.0001\nwhen the background goes\nfrom degree 4 to 8.", 10.6, "muted", va="top")
    p.legend(("observed", "wave", "below", "smooth", "failed"), y=0.55,
             below="Distances from the unit helix × 1.7. Gaps: charmonium vetoes. Orange dashes on the floor: crest predicted from CMS. Filaments are scaled to 15,000 per cylinder. These data were unblinded before the test.")


VETO = dict(tight="narrow", baseline_wide="baseline", wider="wide", very_wide="widest", shift_low="shifted down", shift_high="shifted up")


# ---------------------------------------------------------------- 6

def fig6(p):
    p.title("Between a residual and a physical origin stand the detector and the background",
            "Top: 4,097 simulated muon pairs, each a thread from its true mass to its measured mass. Below: what CMS recorded, and what an independent test must settle.")
    x0, x1 = 0.95, 9.95
    X = lambda v: x0 + (x1 - x0) * np.log(np.asarray(v) / 2) / np.log(60)
    rng = np.random.default_rng(SEED)
    m = S.migration()
    g, r = (np.repeat(m[:, i], m[:, 3]) + rng.uniform(0, 1, m[:, 3].sum()) for i in (1, 2))
    a, b = x0 + (x1 - x0) * g / 350, x0 + (x1 - x0) * r / 350
    top, bot = 12.0, 10.6
    far = np.abs(np.repeat(m[:, 2] - m[:, 1], m[:, 3])) > 8
    p.light.threads("aqua", lambda y: a, top + 0.4, top, 0.42)
    p.light.threads("aqua", lambda y: b, bot, bot - 0.4, 0.42)
    for q, w in ((~far, 0.34), (far, 0.6)):
        p.light.threads("aqua", lambda y: a[q] + (b - a)[q] * ease((top - y) / (top - bot)), top, bot, w)
    p.head(x0, 12.95, "Simulated smearing keeps 98.7% of a wave", None)
    p.text(x0, top + 0.5, "true mass", 10.6, "muted")
    p.text(x1, top + 0.5, f"{int(far.sum())} of 4,097 move by more than 8 bins", 10.6, "muted", ha="right")
    p.text(x0, bot - 0.62, "measured mass, simulated", 10.6, "muted")

    # Simulated shapes above, recorded counts below the axis.
    T = S.templates()
    s = S.spectrum("G2")
    mid = 8.35
    ker = np.ones(7) / 7
    xb = x0 + (x1 - x0) * (np.arange(350) + 0.5) / 350
    p.head(x0, 9.5, "Shapes only: simulated Drell-Yan and multijet above, recorded G2 pairs below", None)
    # Sample normalisations are not matched, so each record has its own scale.
    for rec, al in (("63174", 0.35), ("35631", 0.5), ("35669", 0.6)):
        v = np.maximum(np.convolve(T[rec, "OS"], ker, "same"), 0)
        p.ax.fill_between(xb, mid + 0.02, mid + 0.02 + 0.85 * np.sqrt(v / v.max()), color=C["aqua"], alpha=al, lw=0)
    k = s["keep"]
    h = np.minimum(0.72 * np.sqrt(s["n"] / s["n"][k].max()), 0.85)
    p.ax.fill_between(xb, mid - 0.02, mid - 0.02 - h, color=C["grey"], alpha=0.45, lw=0)
    p.ax.fill_between(xb, mid - 0.02, mid - 0.02 - np.where(k, h, 0), color=C["ivory"], alpha=0.9, lw=0, step=None)
    for i, j in S.segments(k):
        p.line(xb[i:j], mid - 0.02 - 0.72 * np.sqrt(s["b"][i:j] / s["n"][k].max()), "page", 1.6, dashes=(4, 2.4), zorder=5)
    p.text(x0, 7.16, "Each sample has its own scale: matched cross sections and heavy-flavour rates are missing. Grey: excluded windows, cut off.", 10.4, "muted")

    # Two degeneracies.
    q = p.panel(11.75, 9.95, 3.6, 2.55)
    p.head(11.1, 12.95, "CMS: wave or detector?")
    A, se = (float(v) for v in S.joint()["known_OS"])
    e = np.linspace(-0.2, 1.2, 50)
    q.fill_between(e, A - e - 1.96 * se, A - e + 1.96 * se, color=C["gold"], alpha=0.35, lw=0)
    q.plot(e, A - e, color=C["gold"], lw=2.4)
    for e0, t, at in ((0, "perfect detector", (0.12, 1.02)), (A, "no wave at all", (0.42, -0.1))):
        q.plot(e0, A - e0, "o", ms=8, color=C["ivory"], mec=C["page"], mew=1.2, zorder=5)
        q.text(*at, t, fontsize=10.8, color=C["ink"])
    q.axhline(0, color=C["faint"], lw=0.8), q.axvline(0, color=C["faint"], lw=0.8)
    q.set(xlim=(-0.2, 1.15), ylim=(-0.25, 1.2), xticks=(0, 0.5, 1), yticks=(0, 0.5, 1), xlabel="shared detector distortion, same shape", ylabel="true wave amplitude")
    p.text(11.1, 9.2, "Every point on the band fits all four files.\nA 9.02% distortion could replace the G2 wave.", 10.6, "muted", va="top")
    q = p.panel(11.75, 5.45, 3.6, 2.3)
    p.head(11.1, 8.05, "LHCb: signal or background?")
    d = np.linspace(-0.35, 0.6, 50)
    for f, col, at, ha in ((0.2, 0.45, (0.24, -1.22), "right"), (0.5, 0.7, (0.58, -1.0), "right"), (0.8, 1, (0.58, 0.1), "right")):
        q.plot(d, S.mixture(f, d), color=C["gold"], alpha=col, lw=2.4)
        q.text(*at, f"{int(f * 100)}% signal", fontsize=10.8, color=C["ink"], ha=ha)
    q.axhline(0, color=C["faint"], lw=0.8), q.axvline(0, color=C["faint"], lw=0.8)
    q.set(xlim=(-0.35, 0.6), ylim=(-1.4, 1.4), yticks=(-1, 0, 1), xticks=(-0.3, 0, 0.3, 0.6), xlabel="background change, sideband to window", ylabel="signal wave")
    q.set_yticks((-1, 0, 1), ("−1", "0", "1"))
    q.set_xticks((-0.3, 0, 0.3, 0.6), ("−0.3", "0", "0.3", "0.6"))
    p.text(11.1, 4.68, "Same data. The three purities are assumed, not measured.", 10.4, "muted")

    # What would settle it.
    p.head(x0, 6.45, "What an independent test must settle")
    rows = (("Smooth continuum", "a flexible one is enough by itself", "absolute rates with covariance"),
            ("Trigger and muon efficiency", "9.02% distortion is enough", "efficiencies measured in data"),
            ("LHCb sidebands", "already respond like the signal", "purity and sideband transfer"),
            ("A second detector", "LHCb transfer failed", "a frozen k, phase and sign, new data"))
    for x, h in zip((x0, 3.95, 7.0), ("open question", "known so far", "needed")):
        p.text(x, 6.08, h, 10.4, "muted")
    for i, row in enumerate(rows):
        y = 5.7 - i * 0.37
        p.line([x0, x1], [y + 0.25] * 2, "hair", 0.9)
        for x, t, c in zip((x0, 3.95, 7.0), row, ("ink", "muted", "ink")):
            p.text(x, y, t, 11, c)

    # The wave inside and beyond the data.
    yb, amp = 3.05, 0.27
    Z = lambda v: 0.95 + (15.4 - 0.95) * np.log(np.asarray(v) / 2) / np.log(300)
    p.head(0.95, 4.05, "What is known, and what would test it")
    rs = S.smooth(s["r"], k, 4)
    for i, j in S.segments(k):
        p.ax.fill_between(Z(s["m"][i:j]), yb - 0.62, yb + amp * np.clip(rs[i:j], -2, 2.6), color=C["ivory"], alpha=0.85, lw=0)
    u = np.linspace(np.log(2), np.log(120), 600)
    p.line(Z(np.exp(u)), yb + amp * 0.971 * np.cos(S.OMEGA * u - S.PHI), "gold", 2.4, halo=2, zorder=5)
    u = np.linspace(np.log(120), np.log(600), 300)
    p.line(Z(np.exp(u)), yb + amp * 0.971 * np.cos(S.OMEGA * u - S.PHI), "gold", 2.2, dashes=(3, 2), zorder=5)
    p.line([Z(120)] * 2, [yb - 0.62, yb + 0.95], "muted", 1, dashes=(4, 2.4))
    p.line([0.95, 15.4], [yb - 0.62] * 2, "faint", 0.9)
    for c in S.crests(S.OMEGA, -S.PHI, 120, 600):
        p.rect(Z(c) - 0.05, yb - 0.62, 0.1, 0.9, fc=C["gold"], alpha=0.28, lw=0)
        p.text(Z(c), yb + 0.42, f"{c:.0f}", 10.8, "muted", ha="center")
    p.text(15.4, 4.05, "Outside the analysed range, not examined: do crests fall here?", 11.4, weight="medium", ha="right")
    for v in (2, 5, 10, 20, 50, 120, 200, 600):
        p.text(Z(v), yb - 0.87, f"{v}", 10.5, "muted", ha="center")
    p.text(15.4, yb - 1.12, "dimuon mass (GeV)", 10.4, "muted", ha="right")

    p.rect(0.95, 1.0, 14.45, 0.78, fc="none", ec=C["violet"], lw=1.3, ls=(0, (4, 2.4)))
    p.rect(0.95, 1.0, 0.36, 0.78, fc="none", ec=C["violet"], lw=1, hatch="//////")
    p.text(1.52, 1.48, "Hypothesis (WCT): a resonance rule kL + Δψ = 2πn would predict k. The reviewed equations derive no length L, no boundary phase Δψ and no mode number n.", 10.7)
    p.text(1.52, 1.18, "The analysis range spans 4.58 turns, a number set by where the range is cut. No figure here shows a mechanism.", 10.7)
    p.legend(("observed", "wave", "smooth", "simulation", "hypothesis"), y=0.6,
             below="Threads and simulated shapes: open pull request 19 of wct-cms. Residual band: 4-bin average of G2 over the degree-7 background, cut off at 2.6σ beside the Z. Dashed wave: extrapolation, not a result.")
