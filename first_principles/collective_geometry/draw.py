"""Draw the three figures from results/. python draw.py [1|2|3]"""
import json
import sys

import numpy as np

import resonances as R
from resonances import HERE, P

import figures as F                                              # noqa: E402  style of the first study
C, plt = F.C, F.plt
F.HERE = HERE
load = F.load
UP = str.maketrans({"-": "−"})


def fig1():
    d = load("retrospective")
    t, ix = P.theory()
    import retrospective as Q
    _, _, y, V = Q.data()
    par = R.SOLUTIONS["--"]
    fig = plt.figure(figsize=(16, 10))
    F.head(fig, "The strong signal in the other channels is the ψ(4160) and its neighbours",
           "LHCb measured these resonances directly. Put in with their published strengths and phases, and with nothing adjusted, they leave the wave little to explain.")
    q = np.linspace(.3, 22.4, 1500)
    q = q[((q < 8.1) | (q > 10.9)) & ((q < 12.6) | (q > 14.9))]
    r, s, a, b, c = R._response("B+->Kmumu")
    z = R.c9(q, par)
    line = 1 + np.interp(q, r, a) * z.real + np.interp(q, r, b) * z.imag + np.interp(q, r, c) * np.abs(z) ** 2
    ax = fig.add_axes([0.06, 0.535, 0.90, 0.30])
    for lo, hi in ((8.1, 10.9), (12.6, 14.9)):
        ax.axvspan(lo, hi, color=C["hair"], alpha=.55, lw=0)
    for i, j in zip(np.r_[0, np.flatnonzero(np.diff(q) > .5) + 1], np.r_[np.flatnonzero(np.diff(q) > .5) + 1, len(q)]):
        ax.plot(q[i:j], line[i:j], color=C["gold"], lw=2.6)
    ax.axhline(1, color=C["ink"], lw=1.3, ls=(0, (4, 3)))
    sc = d["other | resonances --"]["scales"]
    for n, col, mk, off in (("LHCb B+ K+", "ivory", "o", -.06), ("CMS B+ K+", "aqua", "D", .06)):
        e = np.array(t["edges"][n])
        x = e.mean(1) + off
        ax.errorbar(x, y[ix[n]] / sc[n], np.sqrt(np.diag(V)[ix[n]]) / sc[n], (e[:, 1] - e[:, 0]) / 2, fmt=mk, color=C[col], ms=6.5, lw=1.4)
    for name, m in (("ψ(4160)", 4.191), ("ψ(4040)", 4.039), ("ψ(4415)", 4.421)):
        ax.text(m * m, 2.62, name, ha="center", color=C["ink"] if "4160" in name else C["muted"], weight="medium" if "4160" in name else "normal")
    ax.text(9.5, 2.62, "J/ψ", ha="center", color=C["muted"])
    ax.text(13.75, 2.62, "ψ(2S)", ha="center", color=C["muted"])
    ax.set(xlim=(0, 22.6), ylim=(.4, 2.8), xlabel="q² (GeV²)", ylabel="rate / smooth prediction", title="B⁺ → K⁺ μμ, one scale per experiment removed")
    g = d["gain_curve"]
    k = np.array(g["k"])
    ax = fig.add_axes([0.06, 0.115, 0.53, 0.29])
    ax.fill_between(k, g["observed"], color=C["ivory"], alpha=.14, lw=0)
    ax.plot(k, g["observed"], color=C["ivory"], lw=2.2)
    ax.plot(k, g["predicted"], color=C["gold"], lw=2.2)
    ax.plot(k, d["other | resonances --"]["curve"], color=C["blue"], lw=2.2)
    for v, lab in ((6.857, "6.857"), (3.513, "3.513")):
        ax.axvline(v, color=C["faint"], lw=1.2, ls=(0, (2, 3)))
        ax.text(v + .1, 37.5, lab, color=C["muted"])
    ax.set(xlim=(1.5, 12), ylim=(0, 41), xlabel="log-frequency k in ln q²", ylabel="gain in fit from a wave", title="A wave gains little once the resonances are in (48 bins, four sets)")
    ax = fig.add_axes([0.67, 0.115, 0.29, 0.29])
    c = np.array(d["displaced"])
    ax.axvline(0, color=C["faint"], lw=1.2)
    ax.axhline(d["other | smooth"]["chi2"], color=C["ink"], lw=1.3, ls=(0, (4, 3)))
    ax.plot(c[:, 0], c[:, 1], color=C["orange"], lw=2.2)
    ax.plot([0], [c[np.argmin(abs(c[:, 0])), 1]], "o", color=C["gold"], ms=9)
    ax.set(xlim=(-.24, .16), ylim=(50, 160), xlabel="shift of the resonances in ln q²", ylabel="χ² (48 bins)", title="Moved elsewhere, they do not fit")
    F.key(fig, [("ivory", 4, "-", "Data (LHCb)"), ("aqua", 4, "-", "CMS"), ("gold", 4, "-", "Published resonances, not fitted"), ("blue", 4, "-", "Wave gain left over"),
                ("orange", 4, "-", "Control: shifted resonances"), ("ink", 2, "--", "Smooth prediction")], 0.008)
    F.save(fig, "fig1_resonances")


def fig2():
    d = load("loops")
    fig = plt.figure(figsize=(16, 9.4))
    F.head(fig, "No loop tried has a first mass ratio of 2 or more",
           "Closed curves of many shapes, with bending and torsion, equal frame weights. The recorded values 3.513 and √6 lie outside what the first two levels can give.")
    r = np.array([x["equal"][1] / x["equal"][0] for x in d["space"]])
    k = 2 * np.pi / np.log(r)
    ax = fig.add_axes([0.06, 0.47, 0.90, 0.35])
    ax.axvspan(0, 2 * np.pi / np.log(4), color=C["orange"], alpha=.13, lw=0)
    ax.hist(k, np.arange(4.5, 40, .5), color=C["aqua"], ec=C["page"], lw=1.2)
    top = ax.get_ylim()[1]
    ax.axvline(2 * np.pi / np.log(4), color=C["orange"], lw=2)
    ax.text(2.25, top * 1.12, "never reached", color=C["ink"], ha="center", weight="medium")
    ax.vlines(3.513, 0, top * .8, color=C["gold"], lw=3)
    ax.text(3.3, top * .72, "3.513, √6", ha="right", weight="medium")
    ax.vlines(2 * np.pi / np.log(2.5), 0, top, color=C["violet"], lw=2.4)
    ax.text(2 * np.pi / np.log(2.5) + .2, top * 1.02, "circle 6.857", weight="medium")
    ax.set(xlim=(0, 40), ylim=(0, top * 1.22), xlabel="log-frequency k in ln m² from the first two levels", ylabel="loops",
           title=f"{len(r)} random closed curves in three dimensions")
    ax = fig.add_axes([0.06, 0.115, 0.40, 0.22])
    a = np.linspace(.12, 1, 300)
    ax.plot(a, np.sqrt((1 + a) / a), color=C["violet"], lw=2.6)
    ax.axhline(2, color=C["orange"], lw=2)
    ax.axhline(6 ** .5, color=C["gold"], lw=2)
    ax.text(.99, 6 ** .5 + .05, "√6", ha="right", weight="medium")
    ax.plot([2 / 3], [2.5 ** .5], "o", color=C["violet"], ms=9)
    ax.text(2 / 3, 2.5 ** .5 - .2, "equal weights", ha="center", color=C["muted"])
    ax.set(xlim=(.12, 1), ylim=(1.2, 3), xlabel="curvature weight α, set by the polarization", ylabel="first mass ratio", title="Polarization decides the ratio (circle)")
    ax = fig.add_axes([0.62, 0.115, 0.34, 0.22])
    f = d["freedom"]
    v = [f[f"within_{t}"] for t in (.002, .01, .03)]
    ax.barh(range(3), v, .55, color=C["grey"])
    for i, q in enumerate(v):
        ax.text(q + .01, i, f"{100 * q:.0f}%", va="center")
    ax.set(yticks=range(3), yticklabels=("within 0.2%", "within 1%", "within 3%"), ylim=(2.5, -.5), xlim=(0, .7), xticks=(0, .2, .4, .6), xticklabels=("0", "20%", "40%", "60%"),
           xlabel="chance that some pair fits a random k", title="Choosing the pair afterwards proves nothing")
    F.key(fig, [("aqua", 4, "-", "Random loops"), ("violet", 4, "-", "Circle"), ("gold", 4, "-", "Recorded values"), ("orange", 4, "-", "Limit found: mass ratio 2")], 0.008)
    F.save(fig, "fig2_any_loop")


def fig3():
    v, a, p = load("validation"), load("after"), json.loads((HERE / "predictions.json").read_text())
    raw = json.loads((HERE / "data/validation.json").read_text())
    fig = plt.figure(figsize=(16, 10))
    F.head(fig, "Held-out data reject a spin-0 source and leave the rest open",
           "Predictions were pushed before these numbers were read. One test decides, one is too weak, one misses its pass mark by one pair.")
    f = p["FH"]
    e = np.array([b[1:] for b in f["bins"]])
    y, s = np.array(raw["FH"]["value"]), np.sqrt(np.diag(raw["FH"]["cov"]))
    ax = fig.add_axes([0.06, 0.535, 0.90, 0.30])
    for lo, hi in ((8, 11), (12.5, 15)):
        ax.axvspan(lo, hi, color=C["hair"], alpha=.55, lw=0)
    f0 = np.array(f["vector"])
    for key_, c, w in (("scalar_share_wave", "violet", 2.6), ("scalar_share_bump", "orange", 2.6)):
        h = np.array(f[key_])
        h = h + (1 - h) * f0
        ax.hlines(h, e[:, 0], e[:, 1], color=C[c], lw=w)
    ax.hlines(f0, e[:, 0], e[:, 1], color=C["gold"], lw=2.6)
    ax.errorbar(e.mean(1), y, s, fmt="o", color=C["ivory"], ms=7, lw=1.6)
    ax.annotate("LHCb 0.09 ± 0.08,\nscalar 0.42", (17.95, .423), (18.6, .47), color=C["ink"], va="center", arrowprops=dict(arrowstyle="-", color=C["muted"]))
    ax.set(xlim=(0, 22.6), ylim=(0, .55), xlabel="q² (GeV²)", ylabel="flat share $\\mathregular{F_H}$", title="Share of muon pairs without a preferred direction, B⁺ → K⁺ μμ")
    ax = fig.add_axes([0.13, 0.115, 0.28, 0.29])
    o = a["strength_opened"]
    rows = [("LHCb B⁺ → K⁺ (source)", *o["LHCb B+"], "grey"), ("CMS B⁺ → K⁺", *o["CMS B+"], "ivory"), ("LHCb B_s → φ", *o["Bs"], "ivory"),
            ("LHCb Λ_b → Λ", *o["Lambda_b"], "ivory"), ("B → K*, four sets", *o["K*"], "ivory"),
            ("held-out sets", a["rates"]["strength"], a["rates"]["strength_error"], "ivory")]
    ax.axvline(0, color=C["ink"], lw=1.3, ls=(0, (4, 3)))
    ax.axvline(1, color=C["gold"], lw=2)
    for i, (n, x, u, c) in enumerate(rows):
        ax.errorbar(x, i, xerr=u, fmt="o", color=C[c], ms=8, lw=2)
    ax.set(yticks=range(len(rows)), yticklabels=[r[0].replace("B_s", "$\\mathregular{B_s}$").replace("Λ_b", "$\\mathregular{Λ_b}$") for r in rows], ylim=(5.6, -.6), xlim=(-1, 2.2),
           xlabel="strength of the resonances (published = 1)", title="Where the ψ(4160) pattern appears")
    ax = fig.add_axes([0.60, 0.115, 0.36, 0.29])
    q = a["quarkonium"]["pairs"]
    names = {"Bc(2S)/Bc": ("$\\mathregular{B_c}$(2S) / $\\mathregular{B_c}$", 0, 1), "eta_c(2S)/eta_c": ("$\\mathregular{η_c}$(2S) / $\\mathregular{η_c}$", 0, 1),
             "h_c(1P)/eta_c": ("$\\mathregular{h_c}$ / $\\mathregular{η_c}$, outside", 0, 1), "h_b(2P)/h_b(1P)": ("$\\mathregular{h_b}$(2P) / $\\mathregular{h_b}$(1P)", 0, -1)}
    lim = np.array([.03, .23])
    ax.fill_between(lim, lim * .9, lim * 1.1, color=C["gold"], alpha=.16, lw=0)
    ax.plot(lim, lim, color=C["gold"], lw=1.6)
    ax.axhline(np.exp(np.mean([np.log(x["measured"]) for x in q.values()])), color=C["orange"], lw=2)
    for n, x in q.items():
        late = n in ("Bc(2S)/Bc", "eta_b(2S)/eta_b")
        ax.plot(x["predicted"], x["measured"], "o", color=C["ivory"], ms=9, mfc=C["page"] if late else C["ivory"], mew=2)
        if names.get(n, ("",))[0]:
            up = names[n][2] > 0
            ax.text(x["predicted"] * (.95 if up else 1.05), x["measured"] * (1.03 if up else .95), names[n][0], ha="right" if up else "left", va="bottom" if up else "top", fontsize=10.5, color=C["muted"])
    ax.set(xscale="log", yscale="log", xlim=lim, ylim=lim, xticks=(.04, .06, .1, .2), yticks=(.04, .06, .1, .2), xticklabels=("0.04", "0.06", "0.10", "0.20"),
           yticklabels=("0.04", "0.06", "0.10", "0.20"), xlabel="predicted ln(mass ratio), potentials of 1980", ylabel="measured", title="Heavy quarkonia found after the prediction")
    ax.minorticks_off()
    F.key(fig, [("ivory", 4, "-", "Measured (open rings added afterwards)"), ("gold", 4, "-", "Vector source, as published"), ("orange", 4, "-", "ψ(4160) excess as a scalar; one common ratio"),
                ("violet", 4, "-", "Archived wave as a scalar")], 0.008)
    F.save(fig, "fig3_held_out")


if __name__ == "__main__":
    for n in sys.argv[1:] or "123":
        globals()["fig" + n]()
