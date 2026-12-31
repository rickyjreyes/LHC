"""Draw the six figures from results/. python draw.py [1|2|3|4|5|6]"""
import json
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parent)]
import figures as F                                                   # noqa: E402  style of the first study
from shell import limit, spacing                                      # noqa: E402
from threshold import fitted                                          # noqa: E402

C, plt = F.C, F.plt
F.HERE = HERE
load = lambda n: json.loads((HERE / f"results/{n}.json").read_text())
dot = dict(ls="", marker="o", ms=9, mec=C["page"], mew=1.2)
rgb = lambda c: np.array(plt.matplotlib.colors.to_rgb(C[c]))
A, H0 = 4., .3625


def fig1():
    fig = plt.figure(figsize=(16, 8.4))
    F.head(fig, "Two time laws, one spacing",
           "The energy does not choose between a first- and a second-order law. The spacing of the levels near threshold is the same for both. Their number is not.")
    ax = fig.add_axes([.06, .15, .38, .66])
    k = np.linspace(0, .95, 400)
    x = (1 + A) * k ** 4 - 2 * k ** 2
    ax.plot(k, np.sqrt(H0 + x), color=C["gold"], lw=2.6)
    ax.plot(k, -np.sqrt(H0 + x), color=C["gold"], lw=2.6)
    ax.plot(k, np.sqrt(H0) + x / 2 / np.sqrt(H0), color=C["blue"], lw=2.2)
    ax.axhline(0, color=C["faint"], lw=1)
    ax.axvline(1 / np.sqrt(1 + A), color=C["faint"], lw=1.2, ls=(0, (4, 3)))
    ax.text(.455, -.10, "lowest frequency at k₀ = 1/√(1+A)", va="top", color=C["muted"])
    ax.text(.03, .70, "one sign of charge", va="bottom")
    ax.text(.03, -.70, "opposite charge:\nsecond-order law only", va="top")
    ax.set(xlim=(0, .95), ylim=(-1.55, 1.95), xlabel="wavenumber k (units of kₛ)", ylabel="frequency ω", title="Weak waves, A = 4, m₀² = 0.3625")
    ax = fig.add_axes([.54, .15, .41, .66])
    b, z, o = load("threshold_lump_b"), load("threshold_clock_z"), load("threshold_clock_first")
    for d, i, c, m in ((b, 0, "gold", "o"), (b, 1, "gold", "s"), (z, 0, "violet", "o"), (z, 1, "violet", "s"), (o, 0, "blue", "D")):
        ax.plot(d["l"], [v[i]["distance"] for v in d["levels"]], color=C[c], lw=1.6, marker=m, ms=8, mec=C["page"], mew=1)
    r = [fitted(b, 0)[1], fitted(z, 0)[1], fitted(o, 0)[1]]
    ax.text(28.3, 1.2e-2, "Large-l ratio of neighbours\npredicted  %.3f\nsecond order  %.3f\nsecond order, other inertia  %.3f\nfirst order  %.3f" % (b["ratio"], *r), ha="right", va="top", linespacing=1.5)
    ax.set(yscale="log", xlim=(1, 29), ylim=(1e-18, 2e-2), xlabel="partial wave l", ylabel="distance below threshold", title="Levels bound to a confined lump, three time laws")
    F.key(fig, [("gold", 4, "-", "Second order: two series (dot phase, square amplitude)"), ("violet", 4, "-", "Second order with density-dependent inertia"), ("blue", 4, "-", "First order: one series")])
    F.save(fig, "fig1_time_laws")


def fig2():
    fig = plt.figure(figsize=(16, 9.2))
    F.head(fig, "The confining vacuum and Lorentz symmetry exclude each other",
           "Confinement needs a stiffness that falls before it rises. A healthy relativistic vacuum can only have one that rises. The ring shows the conflict in its inertia.")
    ax = fig.add_axes([.055, .15, .26, .64])
    q = np.linspace(0, .5, 300)
    ax.axvspan(0, .2, color=C["orange"], alpha=.13, lw=0)
    ax.plot(q, 5 * q * q - 2 * q + H0, color=C["gold"], lw=2.6)
    ax.plot(q, H0 + .55 * q, color=C["aqua"], lw=2.2, ls=(0, (6, 3)))
    ax.text(.10, .065, "falls: a covariant\naction has negative\ninertia here", ha="center", va="center", fontsize=10.5)
    ax.set(xlim=(0, .5), ylim=(0, .72), xlabel="k² (units of kₛ²)", ylabel="static stiffness of the vacuum", title="Stiffness of weak waves")
    ax = fig.add_axes([.37, .15, .28, .64])
    d = next(r for r in load("decay_inertia") if r["n"] == 9)
    t = np.linspace(0, 2 * np.pi, 400)
    for key, c, w in (("plain", "gold", 2.6), ("covariant", "aqua", 5)):
        I = d["axis"][key] * np.cos(t) ** 2 + d["plane"][key] * np.sin(t) ** 2
        ax.plot(I * np.sin(t), I * np.cos(t), color=C[c], lw=w)
    ax.plot(d["H"] * np.sin(t), d["H"] * np.cos(t), color=C["ivory"], lw=1.4, ls=(0, (3, 3)))
    ax.text(0, 1800, "pushed along the axis: 1244", ha="center", va="bottom")
    ax.text(0, -2050, "pushed sideways: 2977\nratio 2.39", ha="center", va="top")
    ax.text(0, 0, "rest\nenergy\n617", ha="center", va="center", fontsize=9.5)
    ax.set(xlim=(-3200, 3200), ylim=(-4200, 4200), aspect="equal", title="Inertia of a 9-turn ring by direction")
    ax.set_axis_off()
    f = load("medium_front_3")
    x, page = np.array(f["x"]), rgb("page")
    for y, key, name in ((.505, "plain", "Original law: the pulse outruns any limit"), (.15, "bounded", "Finite-speed completion: it stays inside")):
        ax = fig.add_axes([.71, y, .255, .285])
        u = np.abs(np.array(f[key]["frames"]))
        h = np.clip(np.log10(np.maximum(u, 1e-6)) / 6 + 1, 0, 1)[..., None]
        ax.imshow(page + h * (rgb("gold") - page), extent=(x[0], x[-1], 0, f["T"]), origin="lower", aspect="auto", interpolation="bilinear")
        for s in (1, -1):
            ax.plot(s * (f["radius"] + np.sqrt(f["alpha"]) * np.array([0, f["T"]])), [0, f["T"]], color=C["aqua"], lw=1.8)
        ax.set(xlim=(-60, 60), ylim=(0, f["T"]), ylabel="time", title=name)
        ax.title.set_size(11.5)
        ax.set_xlabel("position" if key == "bounded" else "")
    F.key(fig, [("gold", 4, "-", "WCT as written"), ("aqua", 4, "-", "Relativistic: allowed stiffness (example), covariant inertia, signal limit"), ("ivory", 1.6, "--", "Rest energy"), ("orange", 6, "-", "Conflict")])
    F.save(fig, "fig2_relativity")


def fig3():
    from medium import MediumRing
    fig = plt.figure(figsize=(16, 10.4))
    F.head(fig, "Resting rings have separate energies, one per winding, and none is absolutely stable",
           "Four computed rings at the same couplings. Each sits behind an energy barrier, and the barrier found here grows with the winding.")
    N = (9, 12, 16, 20)
    P = dict(zip(N, (load(f"decay_{j}") for j in ("nine", "twelve", "sixteen", "twenty"))))
    cols = dict(zip(N, ("gold", "aqua", "violet", "blue")))
    y = np.linspace(-43, 43, 560)
    X, Y = np.meshgrid(y, y)
    r, ph, page = np.hypot(X, Y), np.arctan2(Y, X), rgb("page")
    for i, n in enumerate(N):
        s = MediumRing(0., n=n, R0=dict(zip(N, (16.8, 22., 29., 36.)))[n], h=.6)
        s.rest(-H0, P[n]["ring"]["M"], tol=1e-6)
        U = (s.v / np.sqrt(s.r)).reshape(s.Nr, s.Nz)[:, 0]
        a, w = np.interp(r, s.R[:, 0], U, right=0) / np.abs(U).max(), np.cos(n * ph)
        h = np.clip(np.abs(a), 0, 1)[..., None] ** 1.2 * np.abs(w)[..., None] ** .7
        ax = fig.add_axes([.03 + .235 * i, .50, .235, .235 * 1.6])
        ax.imshow(page + h * (np.where(w[..., None] > 0, rgb(cols[n]), rgb("ivory")) - page), extent=(-43, 43, -43, 43), origin="lower")
        ax.text(0, 0, f"{n} turns", ha="center", va="center", fontsize=13, weight="medium")
        ax.set_axis_off()
    ax = fig.add_axes([.06, .125, .41, .29])
    for n in N:
        p = P[n]
        m, H = np.array([z["M"] for z in p["path"]]), np.array([z["H"] for z in p["path"]])
        ax.plot(m / m[0], 100 * (H / H[0] - 1), color=C[cols[n]], lw=2.2)
        ax.plot(p["top"]["M"] / m[0], 100 * p["barrier"] / H[0], color=C[cols[n]], **dot)
    ax.axhline(0, color=C["faint"], lw=1)
    ax.set(xlim=(1.01, .5), ylim=(-7, 6.5), xlabel="part of the norm still in the ring (decay runs to the right)", ylabel="energy change (%)", title="Energy along the decay path at fixed winding; dots mark the barrier")
    ax = fig.add_axes([.56, .125, .39, .29])
    S, E = [P[n]["action"] for n in N], [P[n]["ring"]["H"] for n in N]
    ax.plot(E, S, color=C["faint"], lw=1.4)
    for n, e, s in zip(N, E, S):
        ax.plot(e, s, color=C[cols[n]], **dot)
        ax.text(e + 14, s * .93, f"n = {n}", va="top")
    ax.set(yscale="log", xlim=(560, 1360), ylim=(50, 5000), xlabel="rest energy (computed units)", ylabel="tunnelling action, upper bound", title="The bound grows with the winding; no lifetime in seconds follows")
    F.key(fig, [(cols[n], 4, "-", f"{n} turns") for n in N] + [("ivory", 4, "-", "Opposite sign of the wave")])
    F.save(fig, "fig3_winding")


def fig4():
    g = 4.24
    out = lambda l: np.sqrt(l * l * (l * l - 1) / 12)
    pln = lambda l: out(l) * np.sqrt((l * l - 1) / (l * l + g))
    fig = plt.figure(figsize=(16, 9.4))
    F.head(fig, "One photon cannot make a single bending wave; two photons can",
           "Lowest states of a neutral ring at rest, by spin, parity and charge conjugation. The two waves behind the √6 ratio never appear in one muon pair through a photon.")
    ax = fig.add_axes([.06, .14, .90, .70])
    col = {"one": "aqua", "two": "gold", "none": "grey"}

    def level(x, y, items, w=.17):
        for i, (t, c) in enumerate(items):
            a = x + (i - (len(items) - 1) / 2) * (w + .05)
            ax.plot([a - w / 2, a + w / 2], [y, y], color=C[col[c]], lw=6, solid_capstyle="butt")
            ax.text(a, y + .07, t, ha="center", va="bottom", fontsize=12)
    for j, (t, c) in enumerate((("0⁺⁺", "two"), ("1⁺⁻", "none"), ("2⁺⁺", "two"), ("3⁺⁻", "none"))):
        y = .06 * j * (j + 1)
        ax.plot([-.085, .085], [y, y], color=C[col[c]], lw=6, solid_capstyle="butt")
        ax.text(-.12, y, t, ha="right", va="center", fontsize=12)
    ax.text(.13, .37, "spacing 1 : 3 : 6\n(size not to scale)", va="center", color=C["muted"], fontsize=10.5)
    level(1, out(2), [("2⁻⁺", "two"), ("2⁻⁻", "none")])
    level(1, out(3), [("3⁺⁺", "two"), ("3⁺⁻", "none")])
    level(2, pln(2), [("2⁺⁺", "two"), ("2⁺⁻", "none")])
    level(2, pln(3), [("3⁻⁺", "none"), ("3⁻⁻", "none")])
    level(3, out(2) + pln(2), [("1⁻⁻", "one"), ("1⁻⁺", "none")])
    level(3, out(2) + out(3), [("1⁻⁻", "one"), ("1⁻⁺", "none")])
    ax.annotate("", (1.33, out(3)), (1.33, out(2)), arrowprops=dict(arrowstyle="<->", color=C["ink"], lw=1.2))
    ax.text(1.36, (out(2) + out(3)) / 2, "ratio √6", va="center")
    ax.text(3.33, out(2) + pln(2), "one wave of each kind,\nboth l = 2", va="center", color=C["muted"], fontsize=10.5)
    ax.text(3.33, out(2) + out(3), "out of plane,\nl = 2 with l = 3", va="center", color=C["muted"], fontsize=10.5)
    ax.set(xlim=(-.4, 3.85), ylim=(-.15, 3.95), ylabel="excitation energy (first out-of-plane wave = 1)")
    ax.set_xticks(range(4), ["Ring turning,\nno wave", "One wave\nout of the plane", "One wave\nin the plane", "Two waves"], fontsize=12.5, color=C["ink"])
    ax.tick_params(axis="x", length=0)
    F.key(fig, [("aqua", 5, "-", "Can form through one photon (seen in muon pairs)"), ("gold", 5, "-", "Can form from two photons or two gluons"), ("grey", 5, "-", "Neither")])
    F.save(fig, "fig4_selection")


def fig5():
    fig = plt.figure(figsize=(16, 8.6))
    F.head(fig, "Ring vibrations do not repeat in log mass. Levels just below threshold do, in log distance",
           "The first result rules out the log-periodic reading of the √6 ratio. The second is new, but the repeats shrink too fast to be seen as a wave in a mass spectrum.")
    ax = fig.add_axes([.06, .16, .25, .62])
    l = np.arange(2, 16)
    w = np.sqrt(l * l * (l * l - 1.))
    ax.plot(l[:-1], w[1:] / w[:-1], color=C["orange"], lw=1.8, marker="o", ms=8, mec=C["page"])
    ax.axhline(np.sqrt(6), color=C["muted"], lw=1.4, ls=(0, (4, 3)))
    ax.text(15, np.sqrt(6) + .02, "log-periodic: stays at √6", ha="right", va="bottom", color=C["muted"])
    ax.set(xlim=(1.4, 15), ylim=(1, 2.65), xlabel="mode number l", ylabel="ω(l+1) / ω(l)", title="Ring vibrations")
    ax = fig.add_axes([.385, .16, .25, .62])
    for f, c in (("a", "gold"), ("b", "aqua"), ("c", "violet")):
        o = load("threshold_lump_" + f)
        y, _ = fitted(o, 0)
        L = np.array(o["l"], float)
        ax.axhline(o["ratio"], color=C[c], lw=1.4, ls=(0, (4, 3)))
        ax.plot((L[1:] + L[:-1]) / 2, y, color=C[c], **dot)
        ax.text(29, o["ratio"] + .025, "predicted %.3f, found %.3f" % (o["ratio"], fitted(o, 0)[1]), ha="right", va="bottom", fontsize=10.5)
    ax.set(xlim=(1, 29), ylim=(1.9, 3.35), xlabel="partial wave l", ylabel="ratio of neighbouring distances, l⁻³ removed", title="Levels below threshold")
    ax = fig.add_axes([.72, .16, .24, .62])
    J = load("search")["lines"]
    for f, c, t in (("one_1p_box", "blue", "1 turn"), ("two_1p_box", "ivory", "2 turns"), ("nine_1p_box", "orange", "9 turns")):
        d = np.array(J[f]["distances"])
        ax.plot(range(1, len(d) + 1), d, color=C[c], lw=1.6, marker="o", ms=8, mec=C["page"])
    ax.axhspan(1e-2, 1, color=C["muted"], alpha=.10, lw=0)
    ax.text(6.2, .55, "within reach of 1% resolution", ha="right", va="top", color=C["muted"], fontsize=10.5)
    ax.set(yscale="log", xlim=(.6, 6.4), ylim=(1e-9, 1), xlabel="level, counted from the lowest", ylabel="distance below threshold / ω₀", title="Same series for rings")
    F.key(fig, [("orange", 4, "-", "Thin ring"), ("gold", 4, "-", "Lump, norm 200"), ("aqua", 4, "-", "Lump, norm 300"), ("violet", 4, "-", "Lump, norm 800"), ("blue", 4, "-", "One turn"), ("ivory", 4, "-", "Two turns")])
    F.save(fig, "fig5_recurrence")


def scores():
    """(label, |deviation| / tolerance, status) for every frozen test."""
    P = json.loads((HERE / "predictions.json").read_text())["blind_calculations"]
    b, i = load("threshold_lump_b"), -1
    base = b["levels"][i][0]["distance"]
    s = P["N1"]["strength_against_plain_phase_wave"]
    z, y, f = (load("threshold_clock_" + k) for k in ("z", "y", "first"))
    rows = [("N1  spacing, three other time laws", max(abs(fitted(o, k)[1] / P["N1"]["ratio"] - 1) for o in (z, y, f) for k in range(len(o["levels"][0]))) / .01, "pass"),
            ("N1  strength, three other time laws", max(abs(o["levels"][i][k]["distance"] / base / s[n] - 1) for o, k, n in ((z, 0, "Z1_phase"), (z, 1, "Z1_amplitude"), (y, 0, "Y1_phase"), (y, 1, "Y1_amplitude"), (f, 0, "first_order_single"))) / .02, "pass"),
            ("N2  spacing with finite signal speed", max(abs(fitted(o, k)[1] / o["ratio"] - 1) for o in map(load, ("threshold_speed_a", "threshold_speed_b")) for k in (0, 1)) / .01, "pass")]
    n3 = [v[0] for f_ in ("ring_1p", "ring_0m") for t, v in spacing(load("threshold_" + f_)).items() if t >= 24]
    rows.append(("N3  ring series, first formula", max(abs(v / P["N3"]["ratio"] - 1) for v in n3) / .10, "fail"))
    e = [load(f"medium_ring_{k}") for k in (1, 2, 3)]
    rows.append(("N4  ring stays confined (edge density)", max(x["edge"] for x in e) / 1e-4, "pass"))
    for k, t in (("one_1p", "1 turn, K = 1"), ("one_0m", "1 turn, K = 0"), ("two_1p", "2 turns"), ("nine_2p", "9 turns")):
        o = load(f"threshold_{k}_box")
        rows.append((f"N5  second formula, {t}", abs(limit(o) / o["ratio"] - 1) / .03, "open" if k == "nine_2p" else "rerun"))
    for k, v in load("identify").items():
        rows.append((f"{v['test']}  {k} as a turning ring", abs(v["ratio"] / 3 - 1) / .2, "fail"))
    return rows


def fig6():
    fig = plt.figure(figsize=(16, 9.4))
    F.head(fig, "Three of five frozen calculations pass cleanly. No particle matches, and no signal is claimed",
           "Left: every frozen test, passed or failed. Right: what a five-sigma result would need, from simulated spectra. No collider data were opened.")
    ax = fig.add_axes([.265, .15, .245, .66])
    R = scores()[::-1]
    col = dict(**{"pass": "aqua", "fail": "orange", "rerun": "gold", "open": "grey"})
    for i, (t, v, s) in enumerate(R):
        ax.plot([1e-4, v], [i, i], color=C["hair"], lw=1.2, zorder=1)
        ax.plot(v, i, color=C[col[s]], **dot)
    ax.axvline(1, color=C["ink"], lw=1.2, ls=(0, (4, 3)))
    ax.set(xscale="log", xlim=(1e-4, 30), ylim=(-.7, len(R) - .3), xlabel="deviation / allowed deviation", title="Frozen tests (right of the line = failed)")
    ax.set_yticks(range(len(R)), [r[0] for r in R], color=C["ink"], fontsize=10.5)
    ax.set_xticks([1e-4, 1e-2, 1], ["0.0001", "0.01", "1"])
    ax.tick_params(axis="y", length=0)
    S = load("search")
    ax = fig.add_axes([.58, .15, .17, .66])
    for rng, deg, c, t in (("2 to 120 GeV", 7, "blue", "2 to 120 GeV"), ("1 to 4.4 GeV", 5, "violet", "1 to 4.4 GeV")):
        r = [x for x in S["events_for_five_sigma"] if x["range"] == rng and x["degree"] == deg]
        a = [100 * x["amplitude"] for x in r]
        ax.plot(a, [x["scanned5"] for x in r], color=C[c], lw=2.2, marker="o", ms=8, mec=C["page"])
        ax.text(.30, r[0]["scanned5"] * (.035 if deg == 7 else 1.9), t, va="center", fontsize=10.5)
    ax.set(xscale="log", yscale="log", xlim=(.25, 12), ylim=(3e3, 1e9), xlabel="size of the modulation (%)", ylabel="events for 5σ after a scan", title="Events needed")
    ax.set_xticks([.3, 1, 3, 10], ["0.3", "1", "3", "10"])
    ax = fig.add_axes([.82, .15, .145, .66])
    w = S["wrong_background"]
    ax.plot([x["events"] for x in w], [100 * x["false_five_sigma"] for x in w], color=C["orange"], lw=2.2, marker="o", ms=8, mec=C["page"], clip_on=False)
    ax.set(xscale="log", xlim=(7e4, 1.4e7), ylim=(0, 104), xlabel="events", ylabel="false 5σ results (%)", title="No wave, background\nshape wrong by 1%")
    ax.title.set_size(11.5)
    F.key(fig, [("aqua", 4, "-", "Passed"), ("orange", 4, "-", "Failed; false signal"), ("gold", 4, "-", "Passed only in a larger box"), ("grey", 4, "-", "Not converged, not counted"), ("blue", 4, "-", "Wide mass range"), ("violet", 4, "-", "Narrow mass range")])
    F.save(fig, "fig6_tests")


if __name__ == "__main__":
    for j in sys.argv[1:] or "123456":
        globals()["fig" + j]()
