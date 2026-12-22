"""Vector layer: titles, labels, scales and 2D panels over the 3D plates.

python compose.py [1-6 ...] [--preview]

Writes figures/figN_*.png, .pdf and .svg. Needs no Blender: the plates and the
projected label anchors are stored in plates/.
"""
import base64
import io
import json
import logging
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from matplotlib import font_manager
from matplotlib.patheffects import withStroke
from PIL import Image

from atlas import science as S
from atlas.palette import HEX as C

HERE = Path(__file__).parent
W, H, DPI = 16.0, 10.0, 240
for f in (HERE / "assets/fonts").glob("*.ttf"):
    font_manager.fontManager.addfont(f)
logging.getLogger("matplotlib.font_manager").setLevel(logging.ERROR)
plt.rcParams.update({
    "font.family": ["Atlas Sans", "DejaVu Sans"], "font.size": 11, "text.color": C["ink"],
    "axes.edgecolor": C["faint"], "axes.labelcolor": C["muted"], "axes.linewidth": 0.8,
    "xtick.color": C["faint"], "ytick.color": C["faint"], "xtick.labelcolor": C["muted"],
    "ytick.labelcolor": C["muted"], "xtick.labelsize": 10, "ytick.labelsize": 10,
    "xtick.major.width": 0.8, "ytick.major.width": 0.8, "axes.spines.top": False,
    "axes.spines.right": False, "axes.facecolor": "none", "pdf.fonttype": 42,
    "svg.fonttype": "path", "svg.hashsalt": "atlas", "lines.solid_capstyle": "round",
})
CHIP = dict(measured=("ivory", "o", "Measured"), background=("glass", "s", "Fitted background, an assumption"),
            harmonic=("brass", "o", "Fixed-frequency wave, conditional on the background"),
            control=("red", "o", "Control or failed transfer"), zero=("red", "o", "Zero amplitude"),
            simulation=("teal", "o", "Simulation"), hypothetical=("violet", "o", "Hypothetical, conceptual only"))


class Page:
    def __init__(self, n, name, preview=False):
        self.n, self.name, self.preview = n, name, preview
        d = HERE / (".cache/preview" if preview else "plates")
        self.marks = {k: np.array(v) * [W, H] for k, v in json.loads((d / f"fig{n}.json").read_text()).items()}
        self.plate = d / (f"fig{n}.png" if preview else f"fig{n}.jpg")
        self.fig = plt.figure(figsize=(W, H), facecolor=C["page"])
        self.ax = self.fig.add_axes([0, 0, 1, 1], zorder=2)
        self.ax.set(xlim=(0, W), ylim=(0, H))
        self.ax.axis("off")

    def at(self, name, i=0):
        return self.marks[name][i]

    def text(self, x, y, s, size=11, colour="ink", weight="regular", ha="left", va="baseline", **k):
        k.setdefault("linespacing", 1.32)
        return self.ax.text(x, y, s, fontsize=size, color=C[colour], fontweight=weight, ha=ha, va=va, **k)

    def title(self, title, sub, y=9.32):
        self.text(0.55, y + 0.27, title, 25, weight="semibold", linespacing=1.12, va="top")
        self.text(0.55, y - 0.30 - 0.56 * title.count("\n"), sub, 12.5, "muted", va="top")

    def lead(self, p, q, colour="muted", w=0.9):
        """Hairline from a label to the thing that it names."""
        self.ax.plot([p[0], q[0]], [p[1], q[1]], color=C[colour], lw=w, solid_capstyle="butt")

    def note(self, target, at, s, size=11, ha="left", va="center", colour="ink", gap=0.08, **k):
        at = np.array(at, float)
        dx = {"left": -gap, "right": gap, "center": 0}[ha]
        self.lead(target, at + [dx, 0])
        return self.text(*at, s, size, colour, ha=ha, va=va, **k)

    def foot(self, keys, source):
        x = 0.55
        r = self.fig.canvas.get_renderer()
        for k in keys:
            c, m, s = CHIP[k]
            self.ax.plot(x + 0.06, 0.70, m, ms=8, color=C[c], mec="none")
            t = self.text(x + 0.21, 0.70, s, 10.5, "muted", va="center")
            x += 0.21 + t.get_window_extent(r).width / self.fig.dpi + 0.38
        self.text(0.55, 0.46, source, 9, "faint2", va="top")

    def panel(self, x, y, w, h, title=None, note=None, **k):
        a = self.fig.add_axes([x / W, y / H, w / W, h / H], zorder=3, **k)
        if title:
            self.text(x, y + h + (0.44 if note else 0.16), title, 12.5, weight="semibold")
        if note:
            self.text(x, y + h + 0.17, note, 10.5, "muted")
        a.tick_params(length=3)
        return a

    def save(self):
        out = HERE / (".cache/preview" if self.preview else "figures")
        out.mkdir(exist_ok=True)
        stem = out / (f"page{self.n}" if self.preview else f"fig{self.n}_{self.name}")
        img = Image.open(self.plate)
        if img.mode == "RGBA":
            page = Image.new("RGBA", img.size, C["page"])
            page.alpha_composite(img)
            img = page.convert("RGB")
        dpi = 100 if self.preview else DPI
        size = (int(W * dpi), int(H * dpi))
        buf = io.BytesIO()
        self.fig.savefig(buf, dpi=dpi, format="png", transparent=True)
        base = img.resize(size, Image.LANCZOS).convert("RGBA") if img.size != size else img.convert("RGBA")
        base.alpha_composite(Image.open(buf).convert("RGBA"))
        base.convert("RGB").save(str(stem) + ".png", optimize=True)
        if self.preview:
            plt.close(self.fig)
            return
        jpg = self.plate.read_bytes()
        # SVG: vector layer over the plate, one self-contained file.
        buf = io.StringIO()
        self.fig.savefig(buf, format="svg", transparent=True, metadata=dict(Date=None))
        svg = buf.getvalue()
        i = svg.index(">", svg.index("<svg")) + 1
        tag = (f'\n<image x="0" y="0" width="{W * 72:g}" height="{H * 72:g}" '
               f'xlink:href="data:image/jpeg;base64,{base64.b64encode(jpg).decode()}"/>')
        Path(str(stem) + ".svg").write_text(svg[:i] + tag + svg[i:])
        # PDF: a placeholder image is swapped for the JPEG so that it is not recompressed.
        # Matplotlib stores rows bottom first and JPEG top first, hence the inverted extent.
        import pikepdf
        self.ax.imshow(np.zeros((2, 2, 3), np.uint8) + np.arange(12, dtype=np.uint8).reshape(2, 2, 3),
                       extent=(0, W, H, 0), aspect="auto", zorder=-5, interpolation="none")
        self.ax.set(xlim=(0, W), ylim=(0, H))
        buf = io.BytesIO()
        self.fig.savefig(buf, format="pdf", facecolor=C["page"], metadata=dict(CreationDate=None))
        with pikepdf.open(buf) as pdf:
            found = [o for o in pdf.objects if isinstance(o, pikepdf.Stream) and o.get("/Subtype") == "/Image"]
            assert len(found) == 1, "expected only the placeholder image"
            o = found[0]
            o.write(jpg, filter=pikepdf.Name.DCTDecode)
            o.Width, o.Height = img.size
            o.ColorSpace, o.BitsPerComponent = pikepdf.Name.DeviceRGB, 8
            for key in ("/DecodeParms", "/SMask", "/Decode"):
                if key in o:
                    del o[key]
            pdf.save(str(stem) + ".pdf", deterministic_id=True)
        plt.close(self.fig)


def logx(a, lo, hi, ticks, unit):
    a.set_xscale("log")
    a.set_xlim(lo, hi)
    a.set_xticks(ticks, [f"{t:g}" for t in ticks])
    a.xaxis.minorticks_off()
    a.set_xlabel(unit, fontsize=10.5)


def mask(a, windows, **k):
    for lo, hi in windows:
        a.axvspan(lo, hi, color=C["hair"], alpha=0.55, lw=0, **k)


# ------------------------------------------------------------------ figure 1
def fig1(p):
    p.title("Two muon-pair spectra, and what a smooth background leaves behind",
            "Upright sheets: every CMS pair from 2 to 120 GeV in file order, and every LHCb signal-window candidate stacked in its bin.\n"
            "Floor ribbons: the same data minus a fitted smooth curve. The bumps on the floor depend on that curve.")
    M = p.at
    n = {f: len([m for m in S.inputs.masses(f) if 2 <= m <= 120]) for f in S.FILES}
    kept = {f: int(S.spectrum(f)["n"][S.spectrum(f)["keep"]].sum()) for f in S.FILES}
    top = M("top1")
    p.text(top[0, 0] if top.ndim > 1 else p.marks["top1"][0, 0], p.marks["top1"][0, 1] + 0.13,
           f"CMS Run 2, {sum(n.values()):,} opposite-sign pairs", 12.5, weight="semibold")
    p.text(p.marks["top2"][0, 0], p.marks["top2"][0, 1] + 0.13, "LHCb B⁰ → K*⁰μμ, 14,962 candidates", 12.5, weight="semibold")
    for i, f in enumerate(S.FILES):
        a = p.marks[f"file{i}"].mean(0)
        p.text(a[0] - 0.12, a[1], f, 10.5, "muted", ha="right", va="center")
    for m in (2, 5, 10, 20, 50, 120):
        a = M(f"m{m}")
        p.text(a[0], a[1] - 0.16, f"{m}", 10.5, "muted", ha="center", va="center")
    p.text((M("m20")[0]), M("m20")[1] - 0.40, "muon-pair mass (GeV, log scale)", 10.5, "muted", ha="center", va="center")
    for (lo, _), s in zip(S.CMS_MASKS, ("J/ψ", "ψ(2S)", "Υ", "Z")):
        a = M(f"mask{lo}")
        dy = 0.45 if s == "ψ(2S)" else 0.75
        p.text(a[0], a[1] + (0.0 if s != "ψ(2S)" else -0.42), s, 11, "page" if s in ("Z", "Υ") else "ink", "semibold", ha="center", va="center",
               bbox=dict(boxstyle="round,pad=0.22", fc=C["glass"] if s in ("Z", "Υ") else C["page"], ec="none", alpha=0.92))
    for q in (0.1, 1, 10, 19):
        a = M(f"q{q}")
        p.text(a[0], a[1] - 0.16, f"{q:g}", 10.5, "muted", ha="center", va="center")
    a = (M("q1") + M("q10")) / 2
    p.text(a[0], a[1] - 0.40, "q² (GeV², log scale)", 10.5, "muted", ha="center", va="center")
    p.text(p.marks["top2"][0, 0] + 0.30, p.marks["top2"][0, 1] - 0.85,
           "ribbons, back to front:\nsignal window,\nlower sideband,\nupper sideband", 10.5, "muted", va="center")

    a = p.panel(0.95, 1.42, 8.75, 1.12, "The leftover wave shrinks as the background is given more freedom",
                "File G2, mean residual (σ per bin). Same counts and same refit method; only the background model changes.")
    s = S.spectrum("G2")
    k = s["keep"]
    mask(a, S.CMS_MASKS)
    a.axhline(0, color=C["faint"], lw=0.8)
    for (name, fam, size), col in zip((("degree-7 polynomial", "polynomial", 7), ("degree-12 polynomial", "polynomial", 12),
                                       ("16-term spline", "spline", 16)), ("brass", "glass", "ivory")):
        v = np.full(350, np.nan)
        v[k] = S.leftover(fam, size)
        h = S.smooth(v, k, 4)
        a.plot(s["m"], h, color=C[col], lw=2, label=name)
    logx(a, 2, 120, (2, 5, 10, 20, 50, 120), None)
    a.set_ylim(-2.6, 8.4)
    a.set_yticks((0, 4, 8))
    a.set_xlabel("")
    a.legend(loc="upper left", bbox_to_anchor=(0.10, 1.14), frameon=False, ncol=3, fontsize=10.5, labelcolor=C["ink"],
             handlelength=1.4, columnspacing=1.6)
    # Support table.
    x0 = 10.75
    p.text(x0, 3.0, "What is in the support", 12.5, weight="semibold")
    p.text(x0, 2.73, "Blue pairs on the sheet are excluded from every fit", 10.5, "muted")
    L = S.lhcb()
    head = ("sample", "in range", "in the fit")
    rows = [(f"CMS {f}", f"{n[f]:,}", f"{kept[f]:,}") for f in S.FILES]
    rows += [("LHCb signal window", "", f"{int(L['window'].sum()):,}"), ("LHCb lower sideband", "", f"{int(L['lower'].sum()):,}"),
             ("LHCb upper sideband", "", f"{int(L['upper'].sum()):,}")]
    for i, r in enumerate([head] + rows):
        y = 2.44 - i * 0.2
        for x, v, ha in zip((x0, x0 + 3.1, x0 + 4.45), r, ("left", "right", "right")):
            p.text(x, y, v, 10, "muted" if i == 0 else "ink", ha=ha)
    p.foot(("measured", "background", "harmonic"),
           "CMS: audit of 6 September, wct-cms 3746267. LHCb: stage 28 counts, LHC 5fc36d6; positions inside a bin are jittered because only binned counts are archived. "
           "\nCMS ribbons, back to front: H1, H2, G1, G2. Gaussian mean, width 4 bins, never across an excluded window. Panel: first-order refits (PR 18), so its degree-7 curve differs slightly from the archived floor ribbon.")


# ------------------------------------------------------------------ figure 2
def fig2(p):
    p.title("A wave in log mass repeats by equal ratios",
            "Radius is mass (left) or q² (right). Angle is the phase of the wave, so one turn is one repeat and every crest falls on one straight ray.\n"
            "Floor colour is the measured residual after a smooth fit: gold above, blue below. Black sectors are excluded windows.")
    c1, c2 = p.at("cms_centre"), p.at("lhcb_centre")
    p.text(0.55, 7.75, "CMS", 13, weight="semibold")
    p.text(0.55, 7.47, "one turn = mass × 2.4456", 11, "muted")
    cr = S.crests(S.OMEGA, -S.PHI, 2, 120)
    for i in (2, 3, 4):
        q = p.at(f"cms_crest{i}")
        p.text(q[0], q[1] + 0.14, f"{cr[i]:.1f}" + (" GeV" if i == 4 else ""), 11, ha="center", weight="semibold",
               path_effects=[withStroke(linewidth=3, foreground=C["page"])])
    p.text(p.at("cms_crest4")[0] + 0.22, p.at("cms_crest4")[1] - 0.38, "all crests of the\nfrozen wave", 11, "muted", va="top")
    p.text(12.6, 7.75, "LHCb", 13, weight="semibold")
    p.text(12.6, 7.47, "one turn = q² × 5.981", 11, "muted")
    q = p.at("lhcb_transfer2")
    p.text(q[0] + 0.22, q[1] + 0.14, "phase carried over from CMS:", 11, weight="semibold")
    p.text(q[0] + 0.22, q[1] - 0.36, "fitted amplitude 0, p = 1", 11, "muted")
    q = p.at("lhcb_fit1")
    p.text(q[0] - 0.05, q[1] - 0.80, "phase left free\n(degree-6 background)", 11, "muted", va="top")
    # Panel: every crest on one mass axis.
    a = p.panel(1.75, 1.55, 7.6, 1.25, "LHCb’s own crests do not sit on the CMS crests",
                "q² converted with m = √q². Bars are retained data. The carried-over row follows CMS by construction.")
    logx(a, 0.3, 130, (0.3, 1, 3, 10, 30, 100), "muon-pair mass (GeV)")
    a.set_ylim(-0.6, 2.5)
    a.set_yticks([])
    a.spines["left"].set_visible(False)
    edges = [2.0] + [e for w in S.CMS_MASKS for e in w] + [120.0]
    for y, iv in ((2, list(zip(edges[::2], edges[1::2]))), (1, [tuple(np.sqrt(i)) for i in S.LHCB_ACTIVE]),
                  (0, [tuple(np.sqrt(i)) for i in S.LHCB_ACTIVE])):
        for lo, hi in iv:
            a.plot([lo, hi], [y, y], color=C["hair"], lw=9, solid_capstyle="butt")
    dot = dict(ls="", marker="o", ms=9, mec=C["page"], mew=1.5)
    a.plot(cr, np.full(len(cr), 2), color=C["brass"], **dot)
    free, moved = S.crests(S.K, S.coils(6)["window"]["psi"], 0.1, 19), S.crests(S.K, S.PSI, 0.1, 19)
    a.plot(np.sqrt(free), np.full(len(free), 1), color=C["brass"], **dot)
    a.plot(np.sqrt(moved), np.full(len(moved), 0), color=C["red"], **dot)
    for v, y in [(v, 2) for v in cr] + [(v, 1) for v in np.sqrt(free)] + [(v, 0) for v in np.sqrt(moved)]:
        a.text(v, y + 0.30, f"{v:.3g}", fontsize=9.5, ha="center", color=C["ink"])
    for y, s in ((2, "CMS"), (1, "LHCb free"), (0, "LHCb carried over")):
        a.text(-0.012, y, s, transform=a.get_yaxis_transform(), ha="right", va="center", fontsize=10.5, color=C["ink"])
    # Panel: turns.
    a = p.panel(11.75, 1.55, 3.65, 1.25, "No support holds a whole number of turns",
                "Phase length ÷ 2π. A resonator would require an integer.")
    n1 = S.OMEGA * np.log(60) / (2 * np.pi)
    n2 = S.K * np.log(190) / (2 * np.pi)
    n3 = S.vetoes()["baseline_wide"]["n"]
    for i, (s, v) in enumerate((("CMS", n1), ("LHCb, full", n2), ("LHCb, retained", n3))):
        a.barh(2.2 - i, v, 0.42, color=C["brass"])
        a.text(v + 0.08, 2.2 - i, f"{v:.2f}", va="center", fontsize=10.5, color=C["ink"])
        a.text(-0.12, 2.2 - i, s, va="center", ha="right", fontsize=10.5, color=C["ink"])
    a.barh(-0.8, 5, 0.42, fc="none", ec=C["violet"], ls=(0, (3, 2)), lw=1.2)
    a.text(2.5, -0.82, "no value derived", va="center", ha="center", fontsize=10.5, color=C["ink"],
           bbox=dict(fc=C["page"], ec="none", pad=1.5))
    a.text(-0.12, -0.8, "WCT equations", va="center", ha="right", fontsize=10.5, color=C["ink"])
    for v in range(1, 6):
        a.axvline(v, color=C["hair"], lw=0.8, zorder=0)
    a.set(xlim=(0, 5.4), ylim=(-1.25, 2.65), yticks=[], xticks=range(6))
    a.spines["left"].set_visible(False)
    p.foot(("harmonic", "control", "hypothetical"),
           "k = 7.025825825825827 in ln(m / GeV) and 3.512912912912913 in ln(q² / GeV²). Since q² = m², halving k is algebra, not a second measurement. "
           "Both values came from fits and transfer; neither was derived from a boundary condition.")


# ------------------------------------------------------------------ figure 3
def fig3(p):
    p.title("How the CMS wave was frozen, one freedom at a time",
            "Distance from the axis is amplitude; direction around it is phase.")
    rec = {f: S.inputs.obj(f + "_summary") for f in ("H1", "H2", "G1")}
    M = p.at
    e0, e1 = p.marks["scan_ends"]
    steps = [((0.55, 7.45), "1  Discovery scan, file H1", "1,000 frequencies scanned\nphase and amplitude free\nΔχ² 75.8 at k = 7.0258", None),
             ((8.35, 8.80), "2  File H2", "frequency fixed\nphase and amplitude free\nΔχ² 118.9\nits own best k is 6.56", "H2foot"),
             ((10.85, 8.42), "3  File G1", "frequency fixed\nphase and amplitude free\nΔχ² 115.9\nits own best k is 7.41", "G1foot")]
    for (x, y), h, s, k in steps:
        p.text(x, y, h, 12.5, weight="semibold")
        p.text(x, y - 0.12, s, 11, "muted", va="top")
    q = M("G2")
    p.text(q[0] + 0.30, q[1] + 0.42, "4  File G2", 12.5, weight="semibold")
    p.text(q[0] + 0.30, q[1] + 0.30, "frequency and phase fixed\nonly a positive amplitude left\nA = 0.971, Δχ² 126.28\nits own best k is 7.33", 11, "muted", va="top")
    p.lead(M("frozen"), M("frozen") + [-0.25, -0.50])
    p.text(*(M("frozen") + [-0.25, -0.56]), "frozen frequency", 11, "muted", ha="center", va="top")
    # LHCb staircase.
    tab = S.crossrun()
    for r in tab:
        a = M(f"deg{r['degree']}")
        p.text(M("lock")[0] + 0.16, a[1], f"{r['degree']}", 10.5, "muted", va="center")
    p.text(M("lock")[0] + 0.12, M("deg6")[1] + 0.32, "degree", 10.5, "muted", va="center")
    x0 = min(p.marks[f"run{g}{d}"][0, 0] for g in "AB" for d in range(2, 7))
    p.text(x0 - 0.35, M("runA6")[1] + 0.02, "LHCb, frequency fixed", 12.5, weight="semibold", ha="right")
    p.text(x0 - 0.35, M("runA6")[1] - 0.10, "Best phase turns as the background\npolynomial goes from degree 2\n(bottom) to 6 (top), in both run\nperiods. The phase carried over\nfrom CMS (red) gets amplitude 0.",
           11, "muted", ha="right", va="top")
    # Panel: linear mass to log mass to residual.
    a = p.panel(0.95, 1.55, 6.9, 1.42, None)
    x = p.fig.add_axes([0.95 / W, 2.97 / H, 6.9 / W, 0.62 / H], zorder=3)
    s = S.spectrum("G2")
    k = s["keep"]
    lo, sp = np.log(2), np.log(60)
    f = lambda m: (np.log(m) - lo) / sp
    g = lambda m: (np.asarray(m) - 2) / 118
    x.set(xlim=(0, 1), ylim=(0, 1))
    x.axis("off")
    x.plot([0, 1], [1, 1], color=C["faint"], lw=0.9, clip_on=False)
    t = np.linspace(0, 1, 30)
    ease = t * t * (3 - 2 * t)
    for m in S.crests(S.OMEGA, -S.PHI, 2, 120):
        x.plot(g(m) + (f(m) - g(m)) * ease, 1 - t, color=C["brass"], lw=1.6)
    for m in (20, 40, 60, 80, 100, 120):
        x.plot([g(m)] * 2, [1, 1.07], color=C["faint"], lw=0.9, clip_on=False)
        x.text(g(m), 1.12, f"{m}", fontsize=10, color=C["muted"], ha="center", va="bottom")
    p.text(0.95, 4.28, "Even spacing appears only on a log axis", 12.5, weight="semibold")
    p.text(0.95, 4.01, "The same crests on a linear mass axis (top, GeV) and a log axis (bottom)", 10.5, "muted")
    u = np.linspace(2, 120, 900)
    mask(a, S.CMS_MASKS)
    g2 = S.inputs.obj("g2_locked")["observed"]
    for m in S.crests(S.OMEGA, -S.PHI, 2, 120):
        a.axvline(m, color=C["brass"], lw=0.8, alpha=0.6)
    a.plot(s["m"], S.smooth(s["r"], k, 4), color=C["ivory"], lw=2, label="G2 residual, degree-7 background")
    a.plot(u, g2["c0"] + g2["positive_amplitude"] * np.cos(S.OMEGA * np.log(u) - S.PHI), color=C["brass"], lw=2, label="frozen wave")
    logx(a, 2, 120, (2, 5, 10, 20, 50, 120), "muon-pair mass (GeV, log scale)")
    a.set_ylim(-2.6, 8.4)
    a.set_yticks((0, 4, 8))
    a.set_ylabel("σ per bin", fontsize=10.5)
    a.legend(loc="upper left", bbox_to_anchor=(0.14, 1.04), frameon=False, ncol=2, fontsize=10.5, labelcolor=C["ink"], handlelength=1.4,
             ).set_zorder(5)
    p.foot(("measured", "background", "harmonic", "control"),
           "Every Δχ² assumes the degree-7 background; none is a global discovery significance. Historical G2 126.2832399542, audit rerun 126.275001. "
           ""
           "\nOwn best k: archived free scan of each file, higher Δχ² than the frozen k in H2, G1 and G2. Rings on tips: 95% regions. LHCb: stages 31 and 34. The two experiments are not combined.")


# ------------------------------------------------------------------ figure 4
def fig4(p):
    p.title("A flexible background\ncan absorb the wave",
            "Each slice of the scene is one background\nmodel for file G2, stiff at the back left,\nflexible at the front right.")
    M = p.at
    deg = [f"d{i}" for i in range(17)] + ["s16"]
    for i in (0, 2, 4, 6, 7, 8, 10, 12, 14, 16):
        a = M(f"d{i}foot")
        p.text(a[0] - 0.10, a[1] - 0.13, f"{i}", 10.5, "ink" if i in (7, 12) else "muted", "semibold" if i in (7, 12) else "regular", ha="center", va="center")
    a = M("s16foot")
    p.text(a[0] + 0.16, a[1] - 0.02, "spline 16", 10.5, "ink", "semibold", va="center")
    a = (M("d2foot") + M("d4foot")) / 2
    p.text(a[0] - 0.55, a[1] - 0.42, "polynomial degree", 10.5, "muted", ha="right", va="center")
    p.note(M("d0"), (M("d0")[0] - 0.45, M("d0")[1] - 0.35), "blade tilt: angle between\nthe wave and everything the\nbackground can imitate", 11, ha="right", va="center")
    p.note(M("d0zero"), (M("d0zero")[0] - 0.3, M("d0zero")[1] + 0.62), "red: cost of no wave at all", 11, ha="right", va="center")
    p.text(15.45, 8.35, "glass profile: misfit in\nstandard errors for each\namplitude from −1 to 2.5,\ncut off at 8", 11, ha="right", va="center")
    p.lead((13.72, 8.35), M("d12back"))
    # Heaps.
    x = 13.55
    names = dict(cheb_d7="degree-7 polynomial", spline_s1="smooth spline", pois_poly12="degree-12 Poisson",
                 **{"pspline_16_0.1": "16-knot P-spline"})
    for f in S.FAMILIES:
        q = p.marks["tray" + f][1]
        p.text(q[0] + 0.15, q[1], names[f], 11, va="center")
    q = p.marks["traypspline_16_0.1"][1]
    p.text(q[0] + 0.15, q[1] + 0.62, "true background\nin the simulation", 10.5, "muted", va="center")
    q = p.marks["obs"][1]
    p.note(q, (q[0] - 0.55, q[1] - 0.05), "observed in G2: 0.971", 11, ha="right")
    q = p.marks["traycheb_d7"][0]
    p.text(q[0] - 0.12, q[1] + 0.05, "teal: no extra\nwave added\ngrey: 0.5 and\n1 added", 10.5, "muted", ha="right", va="center")
    for v in (0, 0.5, 1, 1.5, 2):
        q = M(f"amp{v}")
        p.text(q[0], q[1] - 0.16, f"{v:g}", 10.5, "muted", ha="center", va="center")
    q = M("amp2")
    p.text(q[0] + 0.28, q[1] - 0.16, "amplitude recovered by the frozen fit", 10.5, "muted", va="center")
    # Left panel.
    a = p.panel(1.15, 2.1, 3.1, 3.55, "Better fits leave less wave", "52 background models of the same G2 counts")
    B = S.background_scores()
    dev, Q = np.array([b["deviance"] for b in B]), np.array([b["q"] for b in B])
    a.axhline(0, color=C["faint"], lw=0.8)
    a.plot(dev, Q, "o", ms=7.5, color=C["brass"], mec=C["page"], mew=1.2, clip_on=False)
    a.set_xscale("log")
    a.set_xticks((100, 300, 1000, 3000), ("100", "300", "1,000", "3,000"))
    a.xaxis.minorticks_off()
    a.set_xlim(65, 7500)
    a.set_ylim(-8, 345)
    a.set_yticks((0, 100, 200, 300))
    a.set_xlabel("misfit of the background (deviance)", fontsize=10.5)
    a.set_ylabel("Δχ² of the frozen wave", fontsize=10.5)
    a.annotate("degree 7\n(historical)", (775.6, 126.3), (260, 190), fontsize=10.5, color=C["ink"], ha="center", va="center",
               arrowprops=dict(arrowstyle="-", color=C["muted"], lw=0.9, shrinkB=5))
    a.annotate("degree 12", (328.2, 0), (120, 62), fontsize=10.5, color=C["ink"], ha="center", va="center",
               arrowprops=dict(arrowstyle="-", color=C["muted"], lw=0.9, shrinkB=5))
    p.foot(("background", "harmonic", "zero", "simulation"),
           "Tilt and profiles: local projection, PR 18 convention (wct-cms 4339771). First-order amplitudes are unstable above degree 13. "
           "Heaps: 12,000 blinded pseudo-spectra."
           "\nThe three flexible generators were themselves fitted to G2, so they may already contain a wave-like shape. That is the ambiguity shown here, not evidence of absence.")


# ------------------------------------------------------------------ figure 5
def fig5(p):
    p.title("The LHCb transfer is not identifiable: sidebands respond like the signal",
            "Counts wound around a cylinder in ln q², rising from 0.1 to 19 GeV², and divided by a degree-6 smooth curve (the glass).\nA wave at the frozen frequency makes the coil lean to one side.")
    c = S.coils(6)
    M = p.at
    lab = dict(lower=("Lower B-mass sideband", 0), window=("Signal window", 0), upper=("Upper B-mass sideband", 0),
               contrast=("Signal ÷ all candidates", 1), control=("Lower ÷ both sidebands", 1))
    key = dict(contrast="window_vs_pool", control="lower_vs_upper")
    for k, (s, low) in lab.items():
        r = c[key.get(k, k)]
        if low:
            q = M(k + "_base")
            p.text(q[0], q[1] - 0.42, s, 12.5, weight="semibold", ha="center")
            p.text(q[0], q[1] - 0.68, f"amplitude {r['A']:.3f}" + (", no clear wave" if k == "contrast" else ", a control with no signal"), 11, "muted", ha="center")
        else:
            q = M(k + "_top")
            p.text(q[0], q[1] + 0.40, s, 12.5, weight="semibold", ha="center")
            p.text(q[0], q[1] + 0.16, f"amplitude {r['A']:.2f}", 11, "muted", ha="center")
    pr = S.pr12()
    a = p.panel(12.3, 5.25, 2.35, 2.5, "The control responds most", "Likelihood ratio T, log scale")
    for i, (s, T, pv, _, col) in enumerate(pr):
        y = -i
        a.plot([1e-3, T], [y, y], color=C[col], lw=2, alpha=0.7)
        a.plot(T, y, "o", ms=9, color=C[col], mec=C["page"], mew=1.5)
        a.text(-0.03, y, s, transform=a.get_yaxis_transform(), ha="right", va="center", fontsize=10.5, color=C["ink"])
        t = "p < 0.001" if pv < 1e-3 else f"p = {pv:.2f}" if pv > 0.05 else f"p = {pv:.3f}"
        a.text(1.02, y, t, transform=a.get_yaxis_transform(), va="center", fontsize=10.5, color=C["muted"])
    a.axvline(np.mean([r[3] for r in pr]), color=C["muted"], lw=1, ls=(0, (4, 3)))
    a.text(5, -5.3, "5% level", fontsize=10, ha="right", color=C["muted"])
    a.set_xscale("log")
    a.set(xlim=(1e-3, 400), ylim=(-5.6, 0.55), yticks=[])
    a.set_xticks((0.001, 0.1, 10), ("0.001", "0.1", "10"))
    a.xaxis.minorticks_off()
    a.spines["left"].set_visible(False)
    # Veto winding.
    a = p.panel(12.3, 1.55, 3.1, 1.95, "Vetoes change the winding", "Turns of the wave on the retained q² range")
    V = S.vetoes()
    names = (("tight", "narrow vetoes"), ("shift_high", "shifted up"), ("baseline_wide", "baseline"), ("shift_low", "shifted down"),
             ("wider", "wider"), ("very_wide", "widest"))
    for i, (k, s) in enumerate(names):
        v = V[k]["n"]
        a.plot(v, -i, "o", ms=9, color=C["brass"], mec=C["page"], mew=1.5)
        a.text(v + 0.035, -i, f"{v:.2f}", va="center", fontsize=10.5, color=C["ink"])
        a.text(-0.03, -i, s, transform=a.get_yaxis_transform(), ha="right", va="center", fontsize=10.5, color=C["ink"])
    a.axvline(3, color=C["muted"], lw=1)
    a.text(2.985, -5, "whole\nturns", fontsize=10, ha="right", va="center", color=C["muted"])
    a.set(xlim=(2.4, 3.05), ylim=(-5.6, 0.6), yticks=[], xticks=(2.4, 2.6, 2.8, 3.0))
    a.spines["left"].set_visible(False)
    p.foot(("measured", "background", "harmonic", "control"),
           "Beads: one per q² bin, size by weight. Red beads are sideband counts. Fins: fitted wave, gold or red above the glass, blue below. T and p: PR 12 (LHC 4007000). "
           "Coils refit at the same settings. Gaps are the charmonium vetoes.")


# ------------------------------------------------------------------ figure 6
def fig6(p):
    p.title("What stands between the residual and a physical origin",
            "Muon-pair mass runs left to right through every layer, from 2 to 120 GeV on a log scale. Each layer passes its uncertainty to the next.")
    M = p.at
    r = lambda k, i=1: p.marks[k][i]
    lay = [(r("t63174") + [0.06, 0.2], "Simulated Drell-Yan and multijet pairs", "shapes only; matched cross sections\nand heavy-flavour rates are missing"),
           (r("threads", 1) + [0.0, -0.25], "Simulated detector smearing", "keeps 98.7% of the wave; trigger and\nmuon efficiencies are missing"),
           (r("counts") + [0.02, 0.10], "Observed counts and smooth fit, G2", "a distortion of 9% in the response\ncould replace the whole wave"),
           (r("residual") + [0.02, 0.02], "Residual", "exists only relative to that fit"),
           (r("wct"), "WCT wave, conceptual", "length, boundary phase and mode\nnumber are not derived")]
    y = [8.30, 7.46, 6.62, 5.78, 5.18]
    for (t, a, b), yy in zip(lay, y):
        p.lead(t, (11.75, yy + 0.05))
        p.text(11.85, yy, a, 12, weight="semibold")
        p.text(11.85, yy - 0.10, b, 10.5, "muted", va="top")
    # Degeneracy panels.
    a = p.panel(8.35, 1.55, 2.9, 1.95, "CMS: wave or detector?", "Every point on the band fits equally")
    J = S.joint()
    A, se = (float(v) for v in J["known_OS"])
    e = np.linspace(-1.2, 1.2, 50)
    a.fill_between(e, A - e - 1.96 * se, A - e + 1.96 * se, color=C["brass"], alpha=0.9, lw=0)
    a.axhline(0, color=C["faint"], lw=0.8)
    a.axvline(0, color=C["faint"], lw=0.8)
    a.plot(0, A, "o", ms=9, color=C["ivory"], mec=C["page"], mew=1.5)
    a.plot(A, 0, "o", ms=9, color=C["ivory"], mec=C["page"], mew=1.5)
    a.text(0.09, A + 0.10, "perfect detector", fontsize=10.5, color=C["ink"])
    a.text(A - 0.05, -0.30, "no wave", fontsize=10.5, color=C["ink"], ha="right")
    a.set(xlim=(-0.35, 1.25), ylim=(-0.55, 1.4), xticks=(0, 0.5, 1), yticks=(0, 0.5, 1))
    a.set_xlabel("shared detector distortion", fontsize=10.5)
    a.set_ylabel("true wave amplitude", fontsize=10.5)
    a = p.panel(12.35, 1.55, 2.9, 1.95, "LHCb: signal or background?", "Same data, three assumed purities")
    d = np.linspace(-0.6, 0.6, 50)
    for f, col, at, ha, va in ((0.2, "#f0d9a6", (0.25, -1.2), "right", "center"), (0.5, "#d9a13b", (0.59, -0.72), "right", "top"),
                               (0.8, "#9a7430", (0.59, 0.05), "right", "bottom")):
        a.plot(d, S.mixture(f, d), color=col, lw=2.2)
        a.text(*at, f"{int(f * 100)}% signal", fontsize=10.5, color=C["ink"], ha=ha, va=va)
    a.axhline(0, color=C["faint"], lw=0.8)
    a.axvline(0, color=C["faint"], lw=0.8)
    a.set(xlim=(-0.35, 0.6), ylim=(-1.4, 1.4), yticks=(-1, 0, 1), xticks=(-0.3, 0, 0.3, 0.6))
    a.set_xlabel("sideband-to-window change", fontsize=10.5)
    a.set_ylabel("signal wave (cosine part)", fontsize=10.5)
    p.foot(("measured", "background", "harmonic", "simulation", "hypothetical"),
           "Simulation and joint fit: PR 19 (wct-cms 8cd4b48). LHCb: degree-6 fits, PR 13 mixture (LHC c7399ef). "
           "Red threads: pairs that moved more than 8 bins. Left panel band: 95%. Purities are assumed, not measured.")


FIGS = {1: (fig1, "spectra_and_residuals"), 2: (fig2, "log_phase_geometry"), 3: (fig3, "frozen_harmonic_validation"),
        4: (fig4, "background_identifiability"), 5: (fig5, "lhcb_controls_and_failed_transfer"),
        6: (fig6, "physical_origin_constraints")}
C["faint2"] = "#8a959a"

if __name__ == "__main__":
    preview = "--preview" in sys.argv
    for n in [int(a) for a in sys.argv[1:] if a.isdigit()] or list(FIGS):
        draw, name = FIGS[n]
        page = Page(n, name, preview)
        draw(page)
        page.save()
        print("figure", n, flush=True)
