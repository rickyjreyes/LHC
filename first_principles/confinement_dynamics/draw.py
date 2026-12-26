"""Draw the four figures from results/. python draw.py [1|2|3|4]"""
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parent)]
import figures as F                                                   # noqa: E402  style of the first study
from closure import Wound, bulk                                       # noqa: E402

C, plt, load = F.C, F.plt, F.load
F.HERE = HERE
dot = dict(ls="", marker="o", ms=9, mec=C["page"], mew=1.2)


def fig1():
    fig = plt.figure(figsize=(16, 8.4))
    F.head(fig, "The existing field energy confines a wave, and the condition is exact",
           "Where the wave is dense, curvature costs less. When that gain beats the repulsion, enough wave holds itself together. Nothing was added to the energy.")
    ax = fig.add_axes([.06, .15, .40, .66])
    a = np.geomspace(.05, 60, 500)
    ax.fill_between(a, 2 * a / (1 + a) ** 2, color=C["gold"], alpha=.13, lw=0)
    ax.plot(a, 2 * a / (1 + a) ** 2, color=C["gold"], lw=2.6)
    for x in load("bound")["onset_1d"]:
        held = x["e_minus_spread"] < 0
        ax.plot(x["A"], x["b_over_threshold"] * bulk(x["A"], 1)["threshold"], color=C["aqua" if held else "orange"], **dot)
    ax.text(1.0, .13, "self-confined", ha="center", fontsize=14, weight="medium")
    ax.text(9, .47, "spreads for ever", ha="center", fontsize=14, weight="medium", color=C["muted"])
    ax.set(xscale="log", xlim=(.05, 60), ylim=(0, .62), xlabel="curvature feedback A = κᵣ / a₄δᵣ²", ylabel="repulsion b = 4βδᵣ²a₄ / a₂²", title="Condition for confinement in any dimension; dots are 1D runs")
    ax.set_xticks([.1, 1, 10], ["0.1", "1", "10"])
    ax = fig.add_axes([.55, .15, .40, .66])
    g, r = bulk(4., .1), np.linspace(0, 12, 400)
    ax.plot(r, -(1 + r) / (5 + r) + .05 * r, color=C["gold"], lw=2.6)
    ax.plot(r, -(1 + r) / (5 + r) + .2 * r, color=C["orange"], lw=2.2)
    ax.axhline(g["spread"], color=C["ink"], lw=1.2, ls=(0, (4, 3)))
    ax.plot(g["rho"], g["e"], color=C["ivory"], **dot)
    ax.annotate("chosen density, wavenumber\nand lowest possible energy", (g["rho"], g["e"]), (5.3, -.42), color=C["ink"], arrowprops=dict(arrowstyle="-", color=C["faint"]))
    ax.text(9.6, g["spread"] + .012, "wave spread to nothing", ha="right", color=C["muted"])
    ax.set(xlim=(0, 12), ylim=(-.46, .12), xlabel="density |ψ|² / δᵣ²", ylabel="energy per unit norm", title="Exact lower bound at each density, A = 4")
    F.key(fig, [("gold", 4, "-", "Exact condition, and confined case b = 0.1"), ("orange", 4, "-", "Not confined, b = 0.4 on the right"), ("aqua", 4, "-", "Bound in simulation")])
    F.save(fig, "fig1_confinement")


def fig2():
    t, p = load("tube")["tubes"][1], load("plane")
    fig = plt.figure(figsize=(16, 8.4))
    F.head(fig, "Keeping the full energy gives the loop a preferred length per turn",
           "The reduced operator alone always prefers a larger loop. The full energy has a minimum, and the bending cost follows from it with nothing adjusted.")
    ax = fig.add_axes([.06, .15, .40, .66])
    lam, G = np.array(t["curve"][0]), np.array(t["curve"][1])
    ax.plot(lam, G / abs(t["G"]), color=C["gold"], lw=2.6)
    red = -1 + .06 * (t["lam"] / lam) ** 2
    ax.plot(lam, red, color=C["blue"], lw=2.2)
    ax.plot(t["lam"], -1, color=C["ivory"], **dot)
    ax.text(t["lam"], -1.006, f"λ₀ = {t['lam']:.2f} / kₛ", ha="center", va="top", weight="medium")
    ax.set(xlim=(9, 15), ylim=(-1.02, -.9), xlabel="loop length per turn of phase, in 1/kₛ", ylabel="energy per turn (each curve scaled)", title="Energy against loop length, A = 4, b = 0.1")
    ax = fig.add_axes([.55, .15, .40, .66])
    for d, c in zip(p, ("gold", "violet")):
        x = 1 / np.array(d["n"]) ** 2
        ax.plot(x, d["scaled"], color=C[c], **dot)
        A = np.vander(x, min(3, len(x)), increasing=True)
        w = np.linalg.lstsq(A, np.array(d["scaled"]), rcond=None)[0]
        s = np.linspace(0, .0165 if len(x) > 3 else .0105, 100)
        ax.plot(s, np.vander(s, len(w), increasing=True) @ w, color=C[c], lw=1.6)
        ax.plot(0, d["C_from_tube"], color=C["ivory"], ls="", marker="D", ms=11, mec=C["page"], mew=1.2, clip_on=False, zorder=5)
        ax.text(*((.0021, 535) if d["A"] == 4 else (.0055, 700)), f"A = {d['A']:.0f}: predicted {d['C_from_tube']:.0f}, rings give {d['C_from_rings']:.0f}", va="bottom")
    ax.set(xlim=(0, .0165), ylim=(450, 960), xlabel="1 / n²", ylabel="(energy per turn − straight tube) × n²", title="Bending cost: closed rings against the prediction")
    F.key(fig, [("gold", 4, "-", "Full energy, A = 4"), ("violet", 4, "-", "Rings at A = 1"), ("blue", 4, "-", "Reduced operator, falls as 1/length²"), ("ivory", 4, "-", "Predicted from the straight tube")])
    F.save(fig, "fig2_length")


def fig3():
    fig = plt.figure(figsize=(16, 9.6))
    F.head(fig, "Wound rings are stable, but only above a minimum winding",
           "Each ring was disturbed in full 3D with no symmetry imposed. Stable means a local minimum: an unwound column of the same norm still has lower energy.")
    s = Wound(12, 4., .1, 36, 13.2, .3)
    s.minimise(s.ring(22.1), 11976., 400, 1e-6)
    U = (s.v.real / np.sqrt(s.r)).reshape(s.Nr, s.Nz)[:, s.Nz // 2]
    x = np.linspace(-31, 31, 900)
    X, Y = np.meshgrid(x, x)
    r = np.hypot(X, Y)
    a, wave = np.interp(r, s.R[:, 0], U), np.cos(12 * np.arctan2(Y, X))
    ax = fig.add_axes([.03, .13, .42, .70])
    page, gold, blue = (np.array(plt.matplotlib.colors.to_rgb(C[c])) for c in ("page", "gold", "blue"))
    h = np.clip(np.abs(a) / np.abs(U).max(), 0, 1)[..., None] ** 1.2
    ax.imshow(page + h * (np.where(wave[..., None] > 0, gold, blue) - page) * np.abs(wave[..., None]) ** .7, extent=(-31, 31, -31, 31), origin="lower")
    ax.set_axis_off()
    ax.set_title("Computed ring with 12 turns of phase, seen from above", x=.05)
    ax = fig.add_axes([.54, .55, .42, .27])
    for f, c in (("box_ring", "gold"), ("box_two", "aqua"), ("box_one", "violet"), ("box_control", "orange")):
        d = load(f)
        k = [z["step"] for z in d["log"]]
        ax.plot(k, [z["spin"] / d["n"] for z in d["log"]], color=C[c], lw=2.2, marker="o", ms=6, mec=C["page"])
    ax.set(xlim=(-4, 250), ylim=(-.06, 1.16), xlabel="relaxation step", ylabel="winding kept", title="After random waves are added in 3D")
    ax = fig.add_axes([.54, .14, .42, .27])
    ax.axhline(0, color=C["faint"], lw=1.2)
    for fs, c in ((("rings_a", "rings_b"), "gold"), (("rings_other",), "blue")):
        R = [z for f in fs for z in load(f)]
        ax.plot([z["n"] for z in R], [1e4 * z["modes"]["2"][0] for z in R], color=C[c], lw=1.6, marker="o", ms=9, mec=C["page"])
        for z in R:
            ax.plot([z["n"]] * 2, [1e4 * (z["modes"]["2"][0] + q * max(map(abs, z["modes"]["1"][:2]))) for q in (-1, 1)], color=C[c], lw=5, alpha=.35, solid_capstyle="butt")
    ax.text(14.4, 1.2, "A = 4: stable from n = 10", va="bottom")
    ax.text(14.6, -3.9, "A = 1: unstable up to n = 20", va="top")
    ax.set(xlim=(7, 21), ylim=(-12, 3.2), xlabel="turns of phase n", ylabel="softest bending mode (10⁻⁴)", title="Below zero the ring buckles in its plane")
    ax.set_xticks([8, 10, 12, 14, 20])
    F.key(fig, [("gold", 4, "-", "Thin ring, n = 12, A = 4"), ("aqua", 4, "-", "Compact, n = 2, large norm"), ("violet", 4, "-", "Compact, n = 1"), ("orange", 4, "-", "n = 2, small norm: unwinds"), ("blue", 4, "-", "Rings at A = 1")])
    F.save(fig, "fig3_stability")


def fig4():
    R = [z for f in ("rings_a", "rings_b", "rings_c") for z in load(f)]
    n = np.array([z["n"] for z in R])
    fig = plt.figure(figsize=(16, 7.6))
    F.head(fig, "Three readings of rest energy disagree on the same ring",
           "Each is scaled to 1 at n = 8. The field energy grows with n, the phase rule stays flat and the curvature rule falls. No particle mass follows until one is derived.")
    ax = fig.add_axes([.06, .16, .56, .64])
    for v, c, lab in ((np.array([-z["E"] for z in R]), "gold", "size of the field energy"), (np.array([z["phase_gradient"] for z in R]), "aqua", "phase rule: mean ∂φ/∂s"), (np.array([z["curvature"] for z in R]), "violet", "curvature rule: mean √(κ²+τ²)")):
        ax.plot(n, v / v[0], color=C[c], lw=2.2, marker="o", ms=9, mec=C["page"])
        ax.text(28.6, v[-1] / v[0], lab, va="center")
    ax.set(xlim=(7, 37.5), ylim=(0, 3.9), xlabel="turns of phase n", ylabel="value relative to n = 8", title="Same computed rings, three readings")
    ax.set_xticks([8, 12, 16, 20, 24, 28])
    ax = fig.add_axes([.70, .16, .26, .64])
    d = {**load("vibrations_a"), **load("vibrations_b")}
    w = [max((z for z in d[str(l)] if z["sign"] > 0 and z["re"] > 1e-3), key=lambda z: -z["re"])["re"] for l in (2, 3, 4, 5)]
    ax.plot([3, 4, 5], np.array(w[1:]) / np.array(w[:-1]), color=C["gold"], lw=2.2, marker="o", ms=9, mec=C["page"])
    ax.set(xlim=(2.6, 5.4), ylim=(1, 2.6), xlabel="mode number l", ylabel="frequency ratio to mode l − 1", title="Ring vibrations are not log-periodic")
    ax.set_xticks([3, 4, 5])
    ax.text(3, 1.12, "a log-periodic ladder\nwould be a flat line", color=C["muted"])
    F.key(fig, [("gold", 4, "-", "Field energy; vibrations"), ("aqua", 4, "-", "Phase rule"), ("violet", 4, "-", "Curvature rule")])
    F.save(fig, "fig4_rest_energy")


if __name__ == "__main__":
    for i in sys.argv[1:] or "1234":
        globals()[f"fig{i}"]()
