"""Type, axes and data strips over the rendered scenes. Every number is read from derived/*.npz or listed in README.md.

    python3 compose.py [figure ...] [--preview]
"""
import json
import logging
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
from matplotlib import font_manager  # noqa: E402
from matplotlib.patheffects import withStroke  # noqa: E402
from PIL import Image, ImageFilter  # noqa: E402

HERE = Path(__file__).resolve().parent
PREVIEW = "--preview" in sys.argv
W, RH, PX = 16.0, 12.0, 240                                  # inches: page width, height of the render; pixels per inch
for f in sorted((HERE.parent / "assets/inter").glob("*.ttf")):
    font_manager.fontManager.addfont(f)
logging.getLogger("matplotlib.font_manager").setLevel(logging.ERROR)
PAGE = "#04060c"
INK, MUTED, FAINT = "#f2ece0", "#a9b0c2", "#6d768d"
FE, CMS, LHCB, GW, HYP = "#7ea6ff", "#f7b955", "#ff7d63", "#3fdcb8", "#b39cff"
plt.rcParams.update({"font.family": ["Inter", "DejaVu Sans"], "text.color": INK, "axes.edgecolor": FAINT, "axes.labelcolor": MUTED, "xtick.color": FAINT, "ytick.color": FAINT,
                     "xtick.labelcolor": MUTED, "ytick.labelcolor": MUTED, "axes.facecolor": "none", "axes.spines.top": False, "axes.spines.right": False, "pdf.fonttype": 3,
                     "xtick.labelsize": 11, "ytick.labelsize": 11, "axes.labelsize": 11.5, "axes.linewidth": .8})
D = {n: np.load(HERE / f"derived/fig{n}.npz") for n in (1, 2, 3, 4, 5)}


class Page:
    def __init__(self, n, name, title, sub, band=0., up=0., top=0.):
        """band: extra height under the render; up: how far the render is moved up; top: extra height above it"""
        src = HERE / (".cache/preview" if PREVIEW else ".cache/render")
        self.n, self.name, self.h, self.y0 = n, name, RH + band + top - up, band
        self.a = json.loads((src / f"fig{n}.json").read_text())
        px = 100 if PREVIEW else PX
        im = Image.open(src / f"fig{n}.png").convert("RGB").resize((round(W * px), round(RH * px)), Image.LANCZOS)
        v = np.asarray(im, float) / 255
        wide = np.asarray(im.filter(ImageFilter.GaussianBlur(px * .10)), float) / 255
        glow = np.asarray(im.filter(ImageFilter.GaussianBlur(px * .035)), float) / 255
        v = 1 - (1 - np.clip(v * 1.03, 0, 1)) * (1 - .10 * wide ** 1.5) * (1 - .10 * glow ** 2)
        p = np.array([int(PAGE[i:i + 2], 16) / 255 for i in (1, 3, 5)])
        y, x = np.linspace(1, 0, v.shape[0])[:, None], np.linspace(0, 1, v.shape[1])[None]
        s = lambda t: np.clip(t, 0, 1) ** 2 * (3 - 2 * np.clip(t, 0, 1))                 # noqa: E731
        edge = (s(y / .09) * s((1 - y) / .03) * s(x / .02) * s((1 - x) / .02))[..., None]
        v = p + (1 - p) * v * edge                           # the page colour is the black of the render
        self.fig = plt.figure(figsize=(W, self.h), facecolor=PAGE)
        b = self.fig.add_axes([0, band / self.h, 1, RH / self.h], zorder=0)
        b.imshow(np.clip(v, 0, 1), aspect="auto", interpolation="none")
        b.axis("off")
        self.ax = self.fig.add_axes([0, 0, 1, 1], zorder=3)
        self.ax.set(xlim=(0, W), ylim=(0, self.h))
        self.ax.axis("off")
        self.text(.62, self.h - .82, title, 27, weight="semibold")
        self.text(.62, self.h - 1.22, sub, 14, MUTED, va="top", linespacing=1.42)

    def at(self, k):
        return self.a[k][0] * W, self.y0 + self.a[k][1] * RH

    def text(self, x, y, s, size=12, c=INK, weight="regular", ha="left", va="baseline", halo=2.6, **k):
        k.setdefault("linespacing", 1.4)
        return self.ax.text(x, y, s, fontsize=size, color=c, fontweight=weight, ha=ha, va=va, path_effects=[withStroke(linewidth=halo, foreground=PAGE)], **k)

    def note(self, x, y, head, body, c=INK, size=12.5, ha="left", to=None, gap=.27):
        """Heading, one or two lines below it, and an optional leader to a point"""
        if to is not None:
            self.ax.plot([x if ha == "left" else x, to[0]], [y + (.24 if to[1] > y else -.12 - gap * (1 + body.count("\n"))), to[1]], color=c, lw=.9, alpha=.75, solid_capstyle="round")
        self.text(x, y, head, size + 1, c, "semibold", ha)
        if body:
            self.text(x, y - .12, body, size - .7, MUTED, ha=ha, va="top")

    def key(self, items, y=.42, x=.62):
        """Status key: filled = measured, ring = exact mathematics, dashed ring = proposed"""
        r = self.fig.canvas.get_renderer()
        for kind, s in items:
            st = dict(measured=dict(marker="o", mfc=INK, mec=INK), derived=dict(marker="D", mfc="none", mec=INK), conditional=dict(marker="o", mfc="none", mec=CMS), proposed=dict(marker="s", mfc="none", mec=HYP))[kind]
            self.ax.plot([x + .07], [y + .055], ms=7.5, mew=1.6, ls="", **st)
            a = self.text(x + .24, y, kind.capitalize() + ". ", 11, INK, "semibold")
            x1 = a.get_window_extent(r).x1 / self.fig.dpi
            b = self.text(x1 + .05, y, s, 11, MUTED)
            x = b.get_window_extent(r).x1 / self.fig.dpi + .42
        assert x - .42 < W - .3, f"key of figure {self.n} is too wide: {x:.1f}"

    def axes(self, x, y, w, h, **k):
        a = self.fig.add_axes([x / W, y / self.h, w / W, h / self.h], zorder=4)
        a.set(**k)
        return a

    def save(self):
        out = HERE / (".cache/preview" if PREVIEW else "figures")
        out.mkdir(exist_ok=True)
        self.fig.savefig(out / f"{self.name}.png", dpi=100 if PREVIEW else PX, facecolor=PAGE)
        if not PREVIEW:
            im = Image.open(out / f"{self.name}.png").convert("RGB")
            im.save(out / f"{self.name}.png", optimize=True)
            self.fig.savefig(out / f"{self.name}.pdf", dpi=PX, facecolor=PAGE)
        plt.close(self.fig)
        print(self.name, "saved")


def one():
    d = D[1]
    z = {str(l): v for l, v in zip(d["labels"], d["z"])}
    new = [v for l, v in z.items() if len(l) == 3]
    amp = dict(zip(d["degrees"].tolist(), d["loose_amplitude"]))
    p = Page(1, "fig1_cms_recurrence", "The same ridges in sixteen files, until the background may bend",
             "CMS muon pairs. Each slab is the excess over a smooth background, along the logarithm of the pair mass. The 12 new files\n"
             f"repeat the frozen wave at {min(new):.1f}–{max(new):.1f}σ. In front, the same 12 files with a more flexible background: the ridges sink.", band=1.0, top=1.75)
    for i, m in enumerate(d["crests"]):
        x, y = p.at(f"crest{i}")
        p.text(x, y + .16, f"{m:.1f} GeV" if m < 10 else f"{m:.0f} GeV", 12, "#a8f5df", "semibold", "center")
    x, y = p.at("crest0")
    p.text(x - .32, y + .98, "Predicted crests, fixed before the 12 new files were opened. Each is 2.446 times the last", 12.5, "#a8f5df")
    for a, b, h, c in (("h_H1", "h_G2", "4 earlier\nfiles", INK), ("n_H00", "n_G05", "12 new\nfiles", INK), ("d_8", "d_16", "Same 12,\nbackground\ndegree 8–16", CMS)):
        (x0, y0), (x1, y1) = p.at("left_" + a), p.at("left_" + b)
        o = .12
        p.ax.plot([x0 - o, x1 - o], [y0 + .1, y1 + .1], color=c, lw=1.2, alpha=.7)
        p.text((x0 + x1) / 2 - o - .12, (y0 + y1) / 2 + .1, h, 11.8, c, "semibold", "right", "center", linespacing=1.25)
    for m in (2, 5, 10, 20, 50, 120):
        x, y = p.at(f"m{m}")
        p.text(x, y - .32, f"{m}" + (" GeV" if m == 120 else ""), 11.5, MUTED, ha="center")
    p.note(.62, 1.86, "What survives", "Mean wave size in the 12 new files,\nby degree of the background polynomial", CMS, 12.5)
    a = p.axes(5.6, 1.12, 5.2, .95)
    g = [7, 8, 9, 10, 11, 12, 14, 16]
    a.bar(range(8), [amp[i] for i in g], .56, color=["#f2a93b"] + ["#7a6b58"] * 7)
    a.axhline(0, color=FAINT, lw=.8)
    for i, v in enumerate(g):
        a.text(i, max(amp[v], 0) + .05, f"{abs(amp[v]) if abs(amp[v]) < .005 else amp[v]:.2f}", ha="center", fontsize=11, color=INK)
    a.set_xticks(range(8), g)
    a.set_yticks([])
    a.spines["left"].set_visible(False)
    a.spines["bottom"].set_visible(False)
    a.tick_params(length=0)
    a.set_ylim(-.05, 1.15)
    p.text(11.1, 1.86, "The data repeat. Their reading as a wave\ndepends on the degree-7 background.", 12.5, INK, va="top")
    p.key([("measured", "All surfaces, from 16 public CMS files"), ("conditional", "Every σ value here assumes the original degree-7 background")])
    p.save()


def two():
    d = D[2]
    p = Page(2, "fig2_lhcb_resonances", "One turns at every scale. The other turns only where the particles are",
             "Rare decays with a muon pair, measured by LHCb and CMS. A log-periodic wave is an even helix along the logarithm of q², the squared pair mass.\n"
             "The known resonances trace a flat line that coils up at four heavy states.", band=4.0, up=0., top=0.)
    x, y = p.at("helix")
    p.note(x - 3.3, y + .95, "Fitted wave", f"Frequency {float(d['k0']):.2f}, chosen after a look at earlier data. Same size everywhere", INK, 13.5)
    x, y = p.at("quiet")
    p.note(.62, 5.75, "Published resonances", "Nearly flat below 9 GeV²", LHCB, 13.5)
    (x0, y0), (x1, y1) = p.at("start0"), p.at("quiet")
    p.ax.plot([1.6, x0 + .28 * (x1 - x0)], [6.08, y0 + .28 * (y1 - y0) - .05], color=LHCB, lw=.9, alpha=.75)
    x, y = p.at("state3")
    p.text(14.35, 8.35, "Four states", 13.5, LHCB, "semibold")
    p.text(14.35, 8.22, "ψ(3770)\nψ(4040)\nψ(4160)\nψ(4415)", 12, MUTED, va="top")
    for q in ("0.3", "1", "3", "8", "14", "22"):
        x, y = p.at("q" + q)
        p.text(x - .08 if q != "22" else x + .1, y - (.24 if q != "22" else .04), q + (" GeV²" if q == "22" else ""), 12, MUTED, ha="center" if q != "22" else "left")
    # strips
    q, rate = d["q2"], d["rate"]
    k0, A, ph = (float(d[n]) for n in ("k0", "wave_amplitude", "wave_phase"))
    e, r, s = d["edges"], d["ratio"], d["error"]
    a = p.axes(1.15, 1.35, 7.6, 2.55, xscale="log", xlim=(.095, 23), ylim=(.25, 1.95))
    a.axhline(1, color=FAINT, lw=.8)
    c = np.sqrt(e[:, 0] * np.maximum(e[:, 1], 1e-9)) if e[:, 0].min() > 0 else e.mean(1)
    a.errorbar(c, r, s, fmt="o", ms=3.6, color="#cfd4e0", ecolor="#7d86a0", elinewidth=.9, zorder=3)
    qq = np.geomspace(.1, 22, 900)
    a.plot(qq, 1 + A * np.cos(k0 * np.log(qq) + ph), color="#efe3c8", lw=2, zorder=4)
    m = (q > 14.0) | (q < 8.68)
    a.plot(q, np.where(m, rate, np.nan), color="#ff5a3c", lw=2.2, zorder=5)
    a.axvspan(8.68, 14.0, color="#1a2030", alpha=.7, lw=0)
    a.text(11.0, 1.80, "J/ψ, ψ(2S)\nregion", ha="center", va="top", fontsize=10, color=FAINT)
    a.set_xticks([.1, .3, 1, 3, 10, 20], ["0.1", "0.3", "1", "3", "10", "20"])
    a.minorticks_off()
    a.set_yticks([.5, 1, 1.5])
    a.set_xlabel("q² (GeV²)")
    p.text(1.15, 4.16, "Measured rate over the smooth prediction, 48 bins", 12.5, INK, "semibold")
    a = p.axes(9.75, 1.35, 5.5, 2.55, xlim=(1.5, 12), ylim=(0, 1.12 * d["gain_smooth"].max()))
    a.plot(d["k"], d["gain_smooth"], color="#efe3c8", lw=2.2)
    a.plot(d["k"], d["gain_resonances"], color="#ff5a3c", lw=2.2)
    a.fill_between(d["k"], d["gain_resonances"], color="#ff5a3c", alpha=.16, lw=0)
    a.axvline(k0, color=FAINT, lw=.9, ls=(0, (3, 3)))
    a.plot([k0, k0], [float(d["gain"]), float(d["gain_after"])], "o", ms=7, color=INK, zorder=5)
    a.annotate(f"3.94σ, gain {float(d['gain']):.1f}", (k0, float(d["gain"])), (k0 + .3, float(d["gain"]) + 3.2), color=INK, fontsize=12.5, ha="left", fontweight="semibold")
    a.annotate(f"gain {float(d['gain_after']):.1f}, p = {float(d['p'][1]):.2f}", (k0, float(d["gain_after"])), (k0 + .3, float(d["gain_after"]) + 1.7), color=LHCB, fontsize=12.5, fontweight="semibold")
    a.set_xlabel("Frequency of the wave in ln q²")
    a.set_yticks([0, 10, 20, 30, 40][:1 + int(1.12 * d["gain_smooth"].max() // 10)])
    p.text(9.75, 4.16, "What a wave adds, before and after the resonances (Δχ²)", 12.5, INK, "semibold")
    p.key([("measured", "48 published bins"), ("conditional", "3.94σ holds only against a smooth prediction, before counting other frequencies"), ("derived", "Resonance curve from LHCb’s published fit")])
    assert abs(float(d["gain"]) - 20.35) < .01 and abs(float(d["gain_after"]) - 3.24) < .01
    p.save()


def three():
    d = D[3]
    p = Page(3, "fig3_four_shells", "Four spectra, four different shells",
             "Each spectrum is wound so that one turn multiplies its observable by its own ratio. Ribs and bright bands are where the data exceed a smooth\n"
             "background. A repeating pattern lines up with the white mark on every turn.", band=.75, top=.55)
    W_ = {n: np.exp(2 * np.pi / float(d[n + "_k"])) for n in ("fe", "gw", "cms", "lhcb")}
    turns = {n: float(d[n + "_k"]) * (np.max(d[n + "_x"]) - np.min(d[n + "_x"])) / (2 * np.pi) for n in W_}
    rows = (("fe", FE, "Ionised iron, Fe II", "9,447 spectral lines,\nwavenumber", "Fitted to these lines"),
            ("gw", GW, "Black-hole mergers", "344 events, chirp mass", "Frozen before GWTC-6"),
            ("cms", CMS, "CMS muon pairs", "16 files, pair mass", "Found in one file, then\nfrozen for the others"),
            ("lhcb", LHCB, "LHCb rare decays", "14,962 candidates,\nsquared pair mass", "The frozen CMS wave.\nNot seen here"))
    pos = dict(fe=(7.0, p.at("fe_at")[1] + .95), gw=(13.1, p.at("gw_at")[1] + .85), cms=(6.6, p.at("cms_at")[1] + .85), lhcb=(13.55, p.at("lhcb_at")[1] + 1.6))
    for n, c, h, what, status in rows:
        x, y = pos[n]
        p.text(x, y, f"×{W_[n]:.2f}", 30, c, "semibold")
        p.text(x, y - .36, f"per turn, {turns[n]:.1f} turns", 12, MUTED)
        p.text(x, y - .80, h, 13.5, INK, "semibold")
        p.text(x, y - .95, f"{what}\nFrequency {float(d[n + '_k']):.2f}\n{status}", 11.8, MUTED, va="top")
    p.text(.62, .92, "Dark grey: mass ranges left out of the analysis. Rib height is stretched separately for each shell, so sizes cannot be compared.", 11.5, MUTED)
    p.key([("measured", "Rib pattern on each shell"), ("derived", "Shell growth, ratio = exp(2π / frequency)"), ("proposed", "A shared origin. The ratios give no evidence for one")])
    p.save()


def four():
    d = D[4]
    p = Page(4, "fig4_geometry_to_scale", "Shape sets the ratio. Nothing yet sets the size",
             "Two knotted curves of equal length. Bending and twisting act as a potential along each curve, and its lowest wave gives one energy per knot.\n"
             "Shape alone fixes the ratio of the two energies. Shrink both knots and the energies rise together, so the ratio stays.", band=.75, top=.75)
    ga, gb, k = (float(np.ravel(d[n])[0]) for n in ("a_gap", "b_gap", "k"))
    x, y = p.at("a_low")
    p.text(x, y - .25, "(2,3) torus knot", 14, FE, "semibold", "center")
    p.text(x, y - .52, f"√λ = {ga:.3f}", 13, INK, ha="center")
    x, y = p.at("b_low")
    p.text(x, y - .25, "(3,4) torus knot", 14, "#e3c08c", "semibold", "center")
    p.text(x, y - .52, f"√λ = {gb:.3f}", 13, INK, ha="center")
    x, y = p.at("e0a")
    p.text(x, y - .42, f"One full turn between the two energies", 12.5, INK, "semibold", "center")
    p.text(x, y - .68, f"Ratio {gb / ga:.4f}, frequency 2π / ln ratio = {k:.2f}", 12, MUTED, ha="center")
    hx, hy = p.at("a_hot")
    p.note(.62, p.at("a_top")[1] + 1.35, "Orange: strongest twist", "Torsion τ peaks where the curve is\nstraightest, and pushes the wave away", "#ffa45c", 12.5)
    p.note(13.1, p.at("b_top")[1] + 1.35, "Glow: the lowest wave", "Thick on the untwisted\nbends, thin at the twists", "#e3c08c", 12.5)
    for w, (s, e) in enumerate((("Size 1", "energy × 1"), ("Size ½", "energy × 2"), ("Size ¼", "energy × 4"))):
        x, y = p.at(f"size{w}")
        if w:
            p.text(x + .1, y + .02, s, 12.5, INK, "semibold")
            p.text(x + .1, y - .22, e + ", same ratio", 11.8, MUTED)
    p.text(8, 1.42, "H = −∂²/∂s² + ⅔(κ² + τ²)          E = ħc√λ          size × a  →  energy ÷ a          kₙ = 2πn / ln(E₂ / E₁)", 14, INK, ha="center")
    p.text(8, 1.02, f"No measured spectrum has this frequency: iron {31.33}, mergers {9.70:.2f}, CMS {7.03}. No rule yet says which knot is which particle, atom or merger.", 12, HYP, ha="center")
    p.key([("derived", "Everything drawn in this figure, computed from the equations"), ("proposed", "That any physical state is one of these curves")])
    p.save()


def five():
    d = D[5]
    p = Page(5, "fig5_nulls", "How surprising is it? Ask what the data look like without a wave",
             "Each curtain is the range of wave scores from simulated data with no wave in it. The bright plane is the score actually observed.\n"
             "What spills past the plane, in white, is how often chance or ordinary structure does as well.", band=.75, top=.35)
    cnt = lambda n: (int((d[n] >= 1).sum()), len(d[n]))      # noqa: E731
    f = lambda n: tuple(int(v) for v in d[n + "_f"])         # noqa: E731
    arch = {"gw_kde": (84, 10001), "gw_gamma0.0": (316, 10001), "gw_gamma1.5": (30, 10001), "gw_gamma2.5": (44, 10001)}      # archived p-values
    rows = [("fe_poisson", "Smooth random lines", f("fe_poisson")), ("fe_completeness", "Uneven line lists", f("fe_completeness")), ("fe_cox", "Clustered lines", f("fe_cox")),
            ("cms_cheb_d7", "Polynomial, degree 7", cnt("cms_cheb_d7")), ("cms_pspline_16_0.1", "Penalised spline", cnt("cms_pspline_16_0.1")),
            ("cms_spline_s1", "Smoothing spline", cnt("cms_spline_s1")), ("cms_pois_poly12", "Polynomial, degree 12", cnt("cms_pois_poly12")),
            ("lhcb_smooth", "Smooth prediction", cnt("lhcb_smooth")), ("lhcb_resonances", "Known resonances", cnt("lhcb_resonances")),
            ("gw_kde", "Smooth masses, frozen", arch["gw_kde"]), ("gw_gamma1.5", "Structured masses, γ = 1.5", arch["gw_gamma1.5"]),
            ("gw_gamma2.5", "Structured masses, γ = 2.5", arch["gw_gamma2.5"]), ("gw_gamma0.0", "Structured masses, γ = 0", arch["gw_gamma0.0"])]

    def rate(k, n):
        if k == 0:
            return f"0 of {n:,}" if n < 1e6 else "0 of 20 million"
        v = 100 * k / n
        return f"{v:.3f}%" if v < .01 else f"{v:.2f}%" if v < 1 else f"{v:.1f}%" if v < 10 else f"{v:.0f}%"
    heads = dict(fe=("Iron, Fe II", FE), cms=("CMS, file G2", CMS), lhcb=("LHCb and CMS rare decays", LHCB), gw=("Mergers, GWTC-6", GW))
    y, tx = p.y0 + 3.0, 12.25
    for i, (n, t, (k, N)) in enumerate(rows):
        dom = n.split("_")[0]
        c = heads[dom][1]
        x0, y0 = p.at(n)
        if x0 < tx - .4 and dom != "fe":
            p.ax.plot([x0, tx - .3, tx - .1], [y0, y + .055, y + .055], color=c, lw=.7, alpha=.55)
        p.text(tx, y, t, 11.8, INK)
        p.text(15.45, y, rate(k, N), 11.8, "#ffffff" if k / N > .01 else c, "semibold", "right")
        y += .30
        if i + 1 == len(rows) or rows[i + 1][0].split("_")[0] != dom:
            p.text(tx, y + .03, heads[dom][0], 12.8, c, "semibold")
            y += .52
    p.text(15.45, y - .12, "Does as well as the data", 11.5, MUTED, ha="right")
    x, y = p.at("blade0")
    p.text(x, y - .42, "Observed score", 13, "#ffe9c4", "semibold", "center")
    x, y = p.at("zero")
    p.text(x, y - .3, "0", 12, MUTED, ha="center")
    p.text(.62, 1.62, "Frozen predictions", 13, INK, "semibold")
    p.text(.62, 1.44, "Mergers: passed on 67 new events, p = 0.008, about 2.4σ.  CMS: repeated in 12 of 12 new files, but only over the original background.\n"
                      "LHCb: the frozen CMS wave has zero size.  Iron: the one frequency fixed from theory failed, p = 0.29.", 12, MUTED, va="top")
    p.key([("measured", "The observed scores"), ("conditional", "Each percentage depends on the no-wave model named beside it")])
    p.save()


def six():
    p = Page(6, "fig6_one_law", "One exact law, three separate contours",
             "The surface is k = 2πn / ln R: the frequency produced by any ratio R wound n times. It holds for every pair of scales.\n"
             "Each measured frequency is one level line across it. The law allows all of them and predicts none.", band=.95, top=.35)
    for n, c, h, t in (("fe", FE, "Iron 31.33", "Fitted afterwards"), ("gw", GW, "Mergers 9.70", "Frozen, passed once"), ("cms", CMS, "CMS 7.03", "Only over the\noriginal background")):
        x, y = p.at(n + "_end")
        dx, dy = dict(fe=(.35, .5), gw=(.32, -.12), cms=(.32, -.36))[n]
        p.note(x + dx, y + dy, h, t, c, 12.5)
    for m in range(1, 6):
        x, y = p.at(f"n{m}")
        if m in (1, 2, 3, 4, 5):
            p.text(x + (.1 if m > 0 else 0), y - .08 + (0 if m not in (1,) else 0), f"n = {m}" if m in (1, 5) else f"{m}", 11.5, MUTED)
    for r in ("1.2", "1.5", "2", "3", "5"):
        x, y = p.at("r" + r)
        p.text(x, y - .26, ("Ratio R = " if r == "1.2" else "") + r, 11.8, MUTED, ha="center" if r != "1.2" else "right")
    V, K = "#d9ceff", "#ffc0b3"
    x, y = p.at("sqrt32")
    p.note(.62, y - 1.85, "√(3/2)", "Failed when\nfrozen, p = 0.29", HYP, 12)
    p.ax.plot([.95, x - .1], [y - 1.6, y - .2], color=HYP, lw=.9, alpha=.8)
    for k, h, t, c, dx, dy in (("eta", "2η = 1.90, matched later", "", V, .42, .24), ("sqrt6", "√6", "Matched later", V, .42, -.62), ("loop", "√(5/2)", "Predicts 13.7, missed", K, .38, .42)):
        x, y = p.at(k)
        p.text(x + dx, y + dy, h, 12.5, c, "semibold", halo=0)
        p.text(x + dx, y + dy - .24, t, 11.3, "#dfe5f2", halo=0)
    x, y = p.at("quark")
    p.ax.plot([x, x - .1], [y - .24, y - 1.95], color=LHCB, lw=.9, alpha=.8)
    p.note(x - .5, y - 2.2, "Quark-pair masses", "Predict 7.92, missed", LHCB, 12)
    p.text(.62, 1.62, "What connects the scales today", 13, INK, "semibold")
    p.text(.62, 1.44, "Established: the surface.  Observed: three frequencies, under the conditions beside each line.  Unresolved: which ratio and winding belong to which system.\n"
                      "Violet ratios that match were picked after the frequencies were known, so they are not evidence. One frozen prediction linked two experiments, CMS to LHCb. It found no wave.", 12, MUTED, va="top")
    p.key([("derived", "Surface and white rails"), ("measured", "Coloured level lines"), ("proposed", "Rings, candidate ratios for one winding")])
    p.save()


if __name__ == "__main__":
    f = (one, two, three, four, five, six)
    for i in [int(a) for a in sys.argv[1:] if a.isdigit()] or range(1, 7):
        f[i - 1]()
