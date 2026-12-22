"""Source data behind each figure. python derive.py writes derived/*.csv."""
import csv
from pathlib import Path

import numpy as np

from atlas import science as S

HERE = Path(__file__).parent


def tables():
    """File name to (columns, rows). Everything here is drawn somewhere."""
    out = {}
    rows = []
    for f in S.FILES:
        d = S.spectrum(f)
        h = S.smooth(d["r"], d["keep"], 4)
        rows += [(f, d["m"][i], int(d["keep"][i]), int(d["n"][i]), d["b"][i], d["r"][i], h[i]) for i in range(350)]
    out["fig1_cms_residuals"] = ("file", "mass_GeV", "retained", "count", "background_degree7", "residual", "smoothed"), rows
    L = S.lhcb()
    rows = []
    for k in ("window", "lower", "upper"):
        r = S.pearson(k)
        rows += [(k, np.exp(x), int(n), v) for x, n, v in zip(L["x"], L[k], r)]
    out["fig1_lhcb_residuals"] = ("sample", "q2_GeV2", "count", "residual_degree6"), rows
    d = S.spectrum("G2")
    cols = [S.leftover(*m) for m in (("polynomial", 7), ("polynomial", 12), ("spline", 16))]
    out["fig1_background_freedom"] = ("mass_GeV", "degree7", "degree12", "spline16"), list(zip(d["m"][d["keep"]], *cols))
    a = S.cms_all()
    k, n = a["keep"], 72
    th, half = S.OMEGA * a["x"][k] - S.PHI, S.OMEGA * a["half"]
    f = lambda v: S.fold_bins(th, half, v, n)
    exp = f(a["b"][k])
    out["fig1_cms_fold"] = ("turn_position", "expected", "expected_with_wave", "left_degree7", "left_degree12", "left_spline16"), list(zip(
        (np.arange(n) + 0.5) / n, exp, f((a["b"] * (1 + a["wave"] * np.cos(S.OMEGA * a["x"] - S.PHI)))[k]),
        *(f(S.excess(*m)) / exp for m in (("polynomial", 7), ("polynomial", 12), ("spline", 16)))))
    out["fig1_halves"] = ("sample", "half", "observed", "expected"), [
        (s, h, int(o), e) for s, v in S.halves().items() for h, (o, e) in zip(("crest", "trough"), v)]

    rows = [("CMS", "frozen", v, v) for v in S.crests(S.OMEGA, -S.PHI, 2, 120)]
    rows += [("LHCb", "free_degree6", v, np.sqrt(v)) for v in S.crests(S.K, S.coils(6)["window"]["psi"], 0.1, 19)]
    rows += [("LHCb", "carried_over", v, np.sqrt(v)) for v in S.crests(S.K, S.PSI, 0.1, 19)]
    out["fig2_crests"] = ("experiment", "phase", "coordinate_GeV_or_GeV2", "mass_GeV"), rows
    tau = 2 * np.pi
    rows = [("CMS_full", np.log(60), S.OMEGA * np.log(60) / tau), ("LHCb_full", np.log(190), S.K * np.log(190) / tau)]
    rows += [("LHCb_" + k, v["length"], v["n"]) for k, v in S.vetoes().items()]
    out["fig2_fig5_turns"] = ("support", "log_length", "turns"), rows

    out["fig2_turns"] = ("experiment", "turn", "relative_amplitude", "se", "bins"), [
        (e, t["turn"], t["g"], t["se"], t["bins"]) for e, v in (("CMS", S.turns_cms()), ("LHCb", S.turns_lhcb())) for t in v]

    q = [S.scan(f) for f in S.FILES]
    out["fig3_scans"] = ("k", *S.FILES), list(zip(q[0][0], *(v[1] for v in q)))
    h = S.h1_scan()
    out["fig3_h1_scan"] = ("omega", "cosine", "sine", "delta_chi2", "archived_delta_chi2"), list(
        zip(h["omega"], h["a"], h["b"], h["dchi2"], h["archived"]))
    rows = []
    for f in ("H1", "H2", "G1", "G2"):
        s = S.spectrum(f)
        x, r = s["x"][s["keep"]], s["r"][s["keep"]]
        q = S.quadratures(x, r)
        rows.append((f, "free phase", q["A"], q["phase"], q["dchi2"]))
    q = S.locked(x, r)
    rows.append(("G2", "locked phase", q["A"], S.PHI, q["dchi2"]))
    out["fig3_chain"] = ("file", "model", "amplitude", "phase", "delta_chi2"), rows
    out["fig3_lhcb_phase_by_degree"] = ("degree", "phase_A", "phase_B", "q_joint"), [
        (r["degree"], r["A"], r["B"], r["q_joint"]) for r in S.crossrun()]

    k = ("family", "size", "rank", "info", "fraction", "angle", "A", "se")
    out["fig4_projection"] = k, [tuple(r[c] for c in k) for r in S.projection()]
    w, z = S.landscape(range(5, 21))
    out["fig4_landscape"] = ("k", *(f"degree{d}" for d in range(5, 21))), list(zip(w, *z))
    k = ("model", "A", "q", "deviance")
    out["fig4_backgrounds"] = k, [tuple(r[c] for c in k) for r in S.background_scores()]
    out["fig4_trials"] = ("generator", "injected_A", "fitted_A"), [
        (f, a, v) for (f, a), t in S.trials().items() for v in t]

    rows = []
    for d in (4, 6, 8):
        rows += [(d, k, c["a"], c["b"], c["A"], c["psi"], c["T"]) for k, c in S.coils(d).items()]
    out["fig5_fits"] = ("degree", "fit", "cosine", "sine", "amplitude", "psi", "T"), rows
    rows = [(k, np.exp(x), r, w) for k, c in S.coils(6).items() for x, r, w in zip(L["x"], c["ratio"], c["weight"])]
    out["fig5_beads"] = ("fit", "q2_GeV2", "ratio_to_smooth", "weight"), rows
    out["fig5_tests"] = ("contrast", "T", "p", "critical_5pct"), [r[:4] for r in S.pr12()]

    out["fig6_joint"] = ("model", "A", "conditional_SE"), [(k, *v) for k, v in S.joint().items()]
    out["fig6_crests_outside_range"] = ("mass_GeV",), [(v,) for v in S.crests(S.OMEGA, -S.PHI, 120, 600)]
    c = np.linspace(-0.6, 0.6, 13)
    out["fig6_mixture"] = ("assumed_purity", "assumed_change", "signal_cosine"), [
        (f, x, v) for f in (0.2, 0.5, 0.8) for x, v in zip(c, S.mixture(f, c))]
    return out


def cell(v):
    return f"{v:.12g}" if isinstance(v, (float, np.floating)) else str(v)


if __name__ == "__main__":
    (HERE / "derived").mkdir(exist_ok=True)
    for name, (head, rows) in tables().items():
        with open(HERE / f"derived/{name}.csv", "w", newline="") as f:
            w = csv.writer(f, lineterminator="\n")
            w.writerow(head)
            w.writerows([cell(v) for v in r] for r in rows)
        print(f"{len(rows):6d}  derived/{name}.csv")
