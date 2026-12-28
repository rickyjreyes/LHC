"""Draw the three figures from results/. python figures.py"""
import csv
import json
import sys
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from matplotlib import font_manager
from matplotlib.lines import Line2D

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "visualizations"))
from atlas.palette import HEX as C  # noqa: E402

import geometry as G  # noqa: E402
import published as P  # noqa: E402
import wells as W  # noqa: E402

for f in (HERE.parent / "visualizations/assets/inter").glob("*.ttf"):
    font_manager.fontManager.addfont(f)
plt.rcParams.update({
    "font.family": "Inter", "font.size": 11, "figure.facecolor": C["page"], "axes.facecolor": C["page"],
    "savefig.facecolor": C["page"], "text.color": C["ink"], "axes.labelcolor": C["muted"], "axes.edgecolor": C["faint"],
    "xtick.color": C["muted"], "ytick.color": C["muted"], "axes.spines.top": False, "axes.spines.right": False,
    "axes.titlelocation": "left", "axes.titlesize": 13, "axes.titleweight": "semibold", "axes.titlecolor": C["ink"],
    "axes.titlepad": 10, "pdf.fonttype": 3, "svg.hashsalt": "first-principles", "svg.fonttype": "path"})


def load(n):
    return json.loads((HERE / f"results/{n}.json").read_text())


def head(fig, title, sub):
    h = fig.get_figheight()
    fig.text(0.05, 1 - 0.42 / h, title, fontsize=21, weight="semibold", va="center")
    fig.text(0.05, 1 - 0.80 / h, sub, fontsize=12, color=C["muted"], va="center")


def key(fig, items, y=0.022):
    fig.legend(handles=[Line2D([], [], color=C.get(c, c), lw=w, ls=s, label=t) for c, w, s, t in items], loc="lower left",
               bbox_to_anchor=(0.043, y), ncols=len(items), frameon=False, labelcolor=C["ink"], fontsize=11, handlelength=1.8)


def save(fig, name):
    (HERE / "figures").mkdir(exist_ok=True)
    fig.savefig(HERE / f"figures/{name}.png", dpi=200)
    fig.savefig(HERE / f"figures/{name}.pdf", metadata=dict(CreationDate=None))
    plt.close(fig)
    print(name)


def _toy(a):
    r, s = a
    ell, c = W.counts()
    y = np.random.default_rng([9, s]).poisson(W.smooth(ell, c[r])).astype(float)
    return W.scan(ell, y, ks=W.KS[::5])[0]


def fig1():
    d = load("slope")
    ks = np.array(d["ks"])
    fig = plt.figure(figsize=(16, 9.6))
    head(fig, "Spectra without a wave give slopes all around 1.228",
         "The archived search finds “wells” at preferred frequencies. Smooth simulated spectra with the same counts and the same excluded windows have them too.")
    with ProcessPoolExecutor(4) as ex:
        for i, (r, name) in enumerate((("low", "Lower B-mass sideband"), ("signal", "Signal window"), ("high", "Upper B-mass sideband"))):
            ax = fig.add_axes([0.05 + 0.315 * i, 0.50, 0.275, 0.33])
            for g in ex.map(_toy, [(r, s) for s in range(60)]):
                ax.plot(ks[::5], g, color=C["aqua"], lw=0.7, alpha=0.32)
            ax.plot(ks, d["curves"][r]["data"], color=C["ivory"], lw=2)
            ax.set(title=name, xlim=(6, 32), ylim=(0, 620), xlabel="log-frequency k")
            if i == 0:
                ax.set_ylabel("gain in fit (deviance)")
            ax.text(31.8, 585, f"correlation of data with the smooth case {d['curve_correlation_with_smooth'][r]:.2f}", ha="right", color=C["muted"], fontsize=10.5)
    ax = fig.add_axes([0.05, 0.12, 0.42, 0.25])
    v = np.array(d["toys"]["6"]["slopes"])
    ax.hist(v[np.isfinite(v)], np.arange(0.4, 2.2, 0.05), color=C["aqua"], ec=C["page"], lw=1.5)
    ax.axvline(d["slope"], color=C["ivory"], lw=2.4)
    ax.text(d["slope"] - 0.02, ax.get_ylim()[1] * 0.93, "recorded 1.228", ha="right", weight="medium")
    ax.set(title="Slope in 250 simulated spectra without a wave", xlabel="slope between lower sideband and signal window", ylabel="spectra", xlim=(0.4, 2.1))
    ax = fig.add_axes([0.62, 0.12, 0.34, 0.25])
    names = [("archived settings", "top_12"), ("10 wells instead of 12", "top_10"), ("6 wells", "top_6"),
             ("amplitude limit 0.05", "bound_0p05"), ("no amplitude limit", "no_bound")]
    s = [d["settings"][k][0] for _, k in names]
    ax.axvline(np.sqrt(1.5), color=C["gold"], lw=2)
    ax.hlines(range(5), 0.9, s, color=C["hair"], lw=1.5)
    ax.plot(s, range(5), "o", color=C["ivory"], ms=9)
    for i, q in enumerate(s):
        ax.text(q + 0.025, i, f"{q:.3f}", va="center", fontsize=11)
    ax.set(title="Same data, other settings", yticks=range(5), yticklabels=[n for n, _ in names], ylim=(4.6, -0.6), xlim=(0.9, 1.6), xlabel="slope")
    key(fig, [("ivory", 4, "-", "Recorded data"), ("aqua", 4, "-", "Simulated, no wave"), ("gold", 3, "-", "√(3/2) = 1.2247")])
    save(fig, "fig1_slope_without_a_wave")


def fig2():
    a, b = load("P1"), load("P2")
    p = P.PRED
    grid = np.linspace(3.1, 40, 739)
    fig = plt.figure(figsize=(16, 10.4))
    head(fig, "The operator predicts other frequencies than the ones recorded",
         "Predictions use only the operator, the squared rest energy of the muon pair and its angular momentum. No spectrum was read to make them.")
    for i, (y, cur, title, unit, kp, kr) in enumerate((
            (0.655, a["curve"], "CMS, four files: how well three files predict the fourth", "ln m", p["k"]["cms_mass"], G.K_CMS),
            (0.36, b["curve"]["window"], "LHCb signal window, degree-6 background", "ln q²", p["k"]["lhcb_q2"], G.K_LHCB))):
        ax = fig.add_axes([0.05, y, 0.91, 0.19])
        v = np.clip(cur, 0, None)
        ax.fill_between(grid, v, color=C["ivory"], alpha=0.16, lw=0)
        ax.plot(grid, v, color=C["ivory"], lw=1.8)
        if i:
            for r in ("lower", "upper"):
                ax.plot(grid, b["curve"][r], color=C["orange"], lw=1.3, alpha=0.9)
        top = max(v) * 1.12
        for k, c, s in ((kr, "gold", f"recorded {kr:.3f}"), (kp, "violet", f"predicted {kp:.3f}")):
            ax.axvline(k, color=C[c], lw=2.4)
            ax.text(k + 0.25, top * (0.9 if c == "violet" else 0.7), s, color=C["ink"], weight="medium", fontsize=11.5,
                    bbox=dict(fc=C["page"], ec="none", pad=2, alpha=0.8), zorder=6)
        ax.set(xlim=(3.1, 40), ylim=(0, top), title=title, xlabel=f"log-frequency k in {unit}", ylabel="gain in fit")
    ax = fig.add_axes([0.13, 0.105, 0.83, 0.13])
    st = p["vector_states"]
    for j, n in enumerate(("bottomonium", "charmonium")):
        m = np.array(st[n]["measured"]) / st[n]["measured"][0]
        for key_, c, off, mk in (("circle", "violet", 0.24, "D"), ("ellipse", "blue", 0, "s"), ("cornell", "aqua", -0.24, "^")):
            q = np.array(st[n][key_]) / st[n]["measured"][0]
            q = q[q < 2.35]
            ax.plot(q, np.full(len(q), j + off), mk, color=C[c], ms=8)
        ax.vlines(m, j - 0.4, j + 0.4, color=C["ivory"], lw=2.2)
    ax.set(yticks=(0, 1), yticklabels=("bottomonium", "charmonium"), ylim=(-0.55, 1.55), xlim=(0.98, 2.35),
           title="Masses of the vector states, relative to the lowest one", xlabel="mass ratio")
    key(fig, [("ivory", 4, "-", "Recorded"), ("gold", 4, "-", "Recorded k"), ("orange", 3, "-", "Sidebands, no signal"), ("violet", 4, "-", "Predicted, circle"),
              ("blue", 4, "-", "Ellipse fitted to the first two"), ("aqua", 4, "-", "Potential model of 1980")], 0.008)
    save(fig, "fig2_predicted_frequencies")


def fig3():
    d = load("published")
    t, ix = P.theory()
    y, e = np.array(d["ratio_to_sm"]), np.array(d["ratio_error"])
    fig = plt.figure(figsize=(16, 9.8))
    head(fig, "The published decay rates do not contain the archived wave",
         "Measured rate over the Standard Model rate, one scale per experiment removed. These numbers were first read after the prediction had been frozen.")
    q = np.exp(np.linspace(np.log(0.1), np.log(22), 600))
    wv = P.ARCHIVE["amplitude"] * np.cos(P.ARCHIVE["k"] * np.log(q) + P.ARCHIVE["phase"])
    look = {"LHCb B0 K*0": ("ivory", "o"), "LHCb B+ K*+": ("ivory", "s"), "CMS B0 K*0": ("aqua", "D"), "CDF B0 K*0": ("grey", "^"),
            "LHCb B+ K+": ("ivory", "o"), "CMS B+ K+": ("aqua", "D")}
    for row, (group, names, title) in enumerate((
            ("K*", list(look)[:4], "B → K* μμ, the decay in which the wave was recorded"),
            ("other", list(look)[4:], "B⁺ → K⁺ μμ, another channel"))):
        ax = fig.add_axes([0.06, 0.545 - 0.415 * row, 0.62, 0.30])
        for lo, hi in ((8, 11), (12.5, 14.5)):
            ax.axvspan(lo, hi, color=C["hair"], alpha=0.55, lw=0)
        ax.plot(q, wv, color=C["gold"], lw=2.6)
        ax.axhline(0, color=C["ink"], lw=1.4, ls=(0, (4, 3)))
        for j, n in enumerate(names):
            s = d[group]["scales"][n]
            c, mk = look[n]
            ed = np.array(t["edges"][n])
            x = np.sqrt(np.maximum(ed[:, 0], .06) * ed[:, 1]) * np.exp(0.018 * (j - 1.5))
            ax.errorbar(x, y[ix[n]] / s - 1, e[ix[n]] / s, fmt=mk, color=C[c], ms=6.5, lw=1.5, label=n.replace("B0", "B⁰").replace("B+", "B⁺").replace("K*0", "K*⁰").replace("K*+", "K*⁺").replace(" K+", " K⁺"))
        ax.set(xscale="log", xlim=(0.1, 23), ylim=(-0.85, 0.85), title=title, xticks=(0.1, 0.3, 1, 3, 10, 20), xticklabels=("0.1", "0.3", "1", "3", "10", "20"),
               yticks=(-.5, 0, .5), yticklabels=("−50%", "0", "+50%"), xlabel="q² (GeV²)")
        ax.minorticks_off()
        ax.legend(frameon=False, labelcolor=C["ink"], ncols=4, loc="lower left", fontsize=10.5, handletextpad=0.3)
        if row:
            ax.annotate("ψ(4160)", (17.0, 0.72), (13.6, 0.7), ha="right", va="center", color=C["ink"], weight="medium", arrowprops=dict(arrowstyle="-", color=C["muted"]))
    ax = fig.add_axes([0.80, 0.545, 0.16, 0.30])
    r = d["K*"]
    rows = [("expected from the\narchived result", 0.1817, 0, "gold"), ("published,\narchived phase", r["archived_wave"]["values"][0], r["archived_wave"]["errors"][0], "ivory"),
            ("published,\nCMS phase", r["cms_phase"]["values"][0], r["cms_phase"]["errors"][0], "ivory")]
    for i, (n, v, s, c) in enumerate(rows):
        ax.errorbar(v, i, xerr=s or None, fmt="o", color=C[c], ms=9, lw=2)
    ax.axvline(0, color=C["faint"], lw=1)
    ax.set(yticks=range(3), yticklabels=[n[0] for n in rows], ylim=(2.6, -0.6), xlim=(-0.12, 0.25), xticks=(-.1, 0, .1, .2), title="Amplitude in B → K* μμ")
    fig.text(0.715, 0.40, "What this decides", fontsize=13, weight="semibold")
    fig.text(0.715, 0.375, "If the decay carried the wave seen in the\ncandidates, its amplitude here would be near 0.18.\nIt is 0.006 ± 0.061.\n\n"
             "The excess near 17.5 GeV² in B⁺ → K⁺ μμ is the\nknown resonance ψ(4160). The smooth Standard\nModel rate leaves it out. It is not periodic.",
             fontsize=11.5, color=C["muted"], va="top", linespacing=1.6)
    key(fig, [("ivory", 4, "-", "LHCb"), ("aqua", 4, "-", "CMS"), ("grey", 4, "-", "CDF"), ("gold", 4, "-", "Archived LHCb wave, not fitted here"), ("ink", 2, "--", "Standard Model shape"), ("hair", 9, "-", "Charmonium regions")], 0.008)
    save(fig, "fig3_published_rates")


if __name__ == "__main__":
    for f in (fig1, fig2, fig3):
        f()
