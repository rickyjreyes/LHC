"""Page layer: type, axes and vector marks over the light, and the three file formats."""
import base64
import io
import logging
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from matplotlib import font_manager
from matplotlib.patches import Rectangle
from matplotlib.patheffects import withStroke
from PIL import Image

from .light import Light
from .palette import HEX as C

HERE = Path(__file__).resolve().parents[1]
W, DPI = 16.0, 240
for f in sorted((HERE / "assets/inter").glob("*.ttf")):
    font_manager.fontManager.addfont(f)
logging.getLogger("matplotlib.font_manager").setLevel(logging.ERROR)
plt.rcParams.update({
    "font.family": ["Inter", "DejaVu Sans"], "font.size": 11, "text.color": C["ink"],
    "axes.edgecolor": C["faint"], "axes.labelcolor": C["muted"], "axes.linewidth": 0.9,
    "axes.labelsize": 11, "xtick.color": C["faint"], "ytick.color": C["faint"],
    "xtick.labelcolor": C["muted"], "ytick.labelcolor": C["muted"], "xtick.labelsize": 10.5,
    "ytick.labelsize": 10.5, "xtick.major.width": 0.9, "ytick.major.width": 0.9,
    "axes.spines.top": False, "axes.spines.right": False, "axes.facecolor": "none",
    "pdf.fonttype": 3, "svg.fonttype": "path", "svg.hashsalt": "atlas", "lines.solid_capstyle": "round",
})
KEYS = dict(
    observed=("ivory", "bar", "Observed"), wave=("gold", "bar", "Fixed-frequency wave, conditional on the background"),
    trough=("blue", "bar", "Trough half of the wave"), below=("blue", "bar", "Below the smooth background"),
    smooth=("ink", "dash", "Smooth background"), failed=("orange", "bar", "Control or failed transfer"),
    simulation=("aqua", "bar", "Simulation"), hypothesis=("violet", "hatch", "Hypothesis (WCT), not data"),
)


class Page:
    def __init__(self, n, name, height, preview=False):
        self.n, self.name, self.h, self.preview = n, name, height, preview
        self.dpi = 100 if preview else DPI
        self.light = Light(W, height, self.dpi)
        self.fig = plt.figure(figsize=(W, height))
        self.ax = self.fig.add_axes([0, 0, 1, 1], zorder=2)
        self.ax.set(xlim=(0, W), ylim=(0, height))
        self.ax.axis("off")

    def text(self, x, y, s, size=11, colour="ink", weight="regular", ha="left", va="baseline", halo=0, **k):
        k.setdefault("linespacing", 1.5)
        if halo:
            k["path_effects"] = [withStroke(linewidth=halo, foreground=C["page"])]
        return self.ax.text(x, y, s, fontsize=size, color=C[colour], fontweight=weight, ha=ha, va=va, **k)

    def title(self, title, sub):
        self.text(0.6, self.h - 0.63, title, 23, weight="semibold")
        self.text(0.6, self.h - 0.98, sub, 12.2, "muted")

    def head(self, x, y, title, note=None, ha="left"):
        self.text(x, y, title, 13.6, weight="semibold", ha=ha)
        if note:
            self.text(x, y - 0.27, note, 10.6, "muted", ha=ha, va="top" if "\n" in note else "baseline")

    def line(self, x, y, colour="muted", lw=0.9, halo=0, **k):
        if halo:
            k["path_effects"] = [withStroke(linewidth=lw + halo, foreground=C["page"])]
        return self.ax.plot(x, y, color=C.get(colour, colour), lw=lw, **k)

    def bracket(self, x0, x1, y, colour="muted", tick=0.09):
        self.line([x0, x0, x1, x1], [y + tick, y, y, y + tick], colour, 1.0, solid_joinstyle="miter")

    def rect(self, x, y, w, h, **k):
        return self.ax.add_patch(Rectangle((x, y), w, h, **k))

    def legend(self, keys, note="", y=0.62, below=""):
        x, r = 0.6, self.fig.canvas.get_renderer()
        for k in keys:
            c, kind, s = KEYS[k]
            if kind == "dash":
                self.line([x, x + 0.34], [y, y], c, 1.8, dashes=(4, 2.4))
            else:
                self.rect(x, y - 0.065, 0.36, 0.13, fc=C["page"] if kind == "hatch" else C[c],
                          ec=C[c], lw=1 if kind == "hatch" else 0, hatch="//////" if kind == "hatch" else None)
            t = self.text(x + 0.45, y, s, 10.6, "muted", va="center")
            x += 0.45 + t.get_window_extent(r).width / self.fig.dpi + 0.42
        if note:
            self.text(W - 0.6, y, note, 10.2, "muted", ha="right", va="center")
        if below:
            self.text(0.6, y - 0.32, below, 9, "grey", va="center")

    def panel(self, x, y, w, h, **k):
        a = self.fig.add_axes([x / W, y / self.h, w / W, h / self.h], zorder=3, **k)
        a.tick_params(length=4)
        return a

    def flat(self):
        """Light and vector layer as one image."""
        light = Image.fromarray(self.light.exposed())
        buf = io.BytesIO()
        self.fig.savefig(buf, dpi=self.dpi, format="png", transparent=True)
        over = Image.open(buf).convert("RGBA")
        assert over.size == light.size, (over.size, light.size)
        base = light.convert("RGBA")
        base.alpha_composite(over)
        return light, base.convert("RGB")

    def raster(self):
        a = np.asarray(self.flat()[1])
        plt.close(self.fig)
        return a

    def save(self):
        out = HERE / (".cache/preview" if self.preview else "figures")
        out.mkdir(parents=True, exist_ok=True)
        stem = str(out / f"fig{self.n}_{self.name}")
        light, page = self.flat()
        page.save(stem + ".png", optimize=not self.preview)
        if not self.preview:
            buf = io.BytesIO()
            light.save(buf, "JPEG", quality=93, subsampling=0)
            self._svg(stem, buf.getvalue())
            self._pdf(stem, buf.getvalue(), light.size)
        plt.close(self.fig)

    def _svg(self, stem, jpg):
        buf = io.StringIO()
        self.fig.savefig(buf, format="svg", transparent=True, metadata=dict(Date=None))
        svg = buf.getvalue()
        i = svg.index(">", svg.index("<svg")) + 1
        tag = (f'\n<image x="0" y="0" width="{W * 72:g}" height="{self.h * 72:g}" '
               f'xlink:href="data:image/jpeg;base64,{base64.b64encode(jpg).decode()}"/>')
        Path(stem + ".svg").write_text(svg[:i] + tag + svg[i:])

    def _pdf(self, stem, jpg, size):
        """A placeholder image is swapped for the JPEG so that it is not compressed twice.

        Matplotlib stores rows bottom first and JPEG top first, hence the inverted extent.
        """
        import pikepdf
        self.ax.imshow(np.arange(12, dtype=np.uint8).reshape(2, 2, 3), extent=(0, W, self.h, 0),
                       aspect="auto", zorder=-5, interpolation="none")
        self.ax.set(xlim=(0, W), ylim=(0, self.h))
        buf = io.BytesIO()
        self.fig.savefig(buf, format="pdf", facecolor=C["page"], metadata=dict(CreationDate=None))
        with pikepdf.open(buf) as pdf:
            found = [o for o in pdf.objects if isinstance(o, pikepdf.Stream) and o.get("/Subtype") == "/Image"]
            assert len(found) == 1, "expected only the placeholder image"
            o = found[0]
            o.write(jpg, filter=pikepdf.Name.DCTDecode)
            o.Width, o.Height = size
            o.ColorSpace, o.BitsPerComponent = pikepdf.Name.DeviceRGB, 8
            for key in ("/DecodeParms", "/SMask", "/Decode"):
                if key in o:
                    del o[key]
            pdf.save(stem + ".pdf", deterministic_id=True)
