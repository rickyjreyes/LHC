"""Regeneration check. python check.py

Recomputes the numbers that the figures draw, compares them with the archived
results, and writes CHECK.md and check.json. Exits with status 1 on any failure.
python draw.py --verify draws the figures again and compares the pixels.
"""
import base64
import csv
import json
import io
import re
import subprocess
import sys
from pathlib import Path

import numpy as np

from atlas import inputs as I
from atlas import science as S
from archive_artifacts import read_artifact

HERE = Path(__file__).parent
ROWS = []


def near(group, what, got, want, tol, source):
    got, want = float(got), float(want)
    ROWS.append(dict(group=group, check=what, got=got, archived=want, tolerance=tol,
                     source=source, ok=bool(abs(got - want) <= tol)))


def true(group, what, ok, source=""):
    ROWS.append(dict(group=group, check=what, got=None, archived=None, tolerance=None, source=source, ok=bool(ok)))


def frozen_constants():
    g, rec = "Frozen constants", I.obj("g2_record")["observed"]
    near(g, "CMS frequency", S.OMEGA, rec["omega"], 0, "g2_record")
    near(g, "CMS phase", S.PHI, rec["phase"], 0, "g2_record")
    near(g, "historical G2 score", S.DCHI2_G2, rec["delta_chi2"], 5e-11, "g2_record")
    near(g, "LHCb frequency is half the CMS one", S.K, S.OMEGA / 2, 1e-15, "algebra, q² = m²")
    near(g, "transferred LHCb phase", S.PSI, re.search(r"phi = \+([\d.]+) rad", I.text("lhcb_locked"))[1], 0, "lhcb_locked")
    near(g, "CMS repeat ratio", S.LAMBDA_CMS, 2.4456195192568746, 1e-12, "exp(2π/k)")
    near(g, "LHCb repeat ratio is the CMS one squared", S.LAMBDA_LHCB, S.LAMBDA_CMS ** 2, 1e-12, "algebra")


def cms():
    g = "CMS spectra and fits"
    dx = np.log(60) / 350
    for f in S.FILES:
        s, m = S.spectrum(f), I.masses(f)
        m = m[(m >= 2) & (m <= 120)]
        n = np.histogram(m, np.r_[s["lo"], s["hi"][-1]])[0]
        near(g, f"{f}: pairs drawn on the sheet, largest bin difference", np.abs(n - s["n"]).max(), 0, 0, f"{f}_spectrum")
        x, r = s["x"][s["keep"]], s["r"][s["keep"]]
        q, old = S.quadratures(x, r), I.obj(f + "_summary")["frozen_scan"]
        near(g, f"{f}: score at the frozen frequency", q["dchi2"], old["delta_chi2"], 1e-8, f"{f}_summary")
        near(g, f"{f}: amplitude", q["A"], old["amplitude"], 1e-10, f"{f}_summary")
        near(g, f"{f}: phase", q["phase"], old["phase"], 1e-10, f"{f}_summary")
    h = S.h1_scan()
    near(g, "H1 scan, largest difference over 1,000 frequencies", np.abs(h["dchi2"] - h["archived"]).max(), 0, 1e-9, "h1_scan")
    near(g, "H1 scan, frequency of the maximum", h["omega"][h["dchi2"].argmax()], S.OMEGA, 0, "h1_scan")
    q, old = S.locked(x, r), I.obj("g2_locked")["observed"]
    near(g, "G2 locked amplitude, audit rerun", q["A"], old["positive_amplitude"], 1e-10, "g2_locked")
    near(g, "G2 locked score, audit rerun", q["dchi2"], old["delta_chi2"], 1e-8, "g2_locked")
    near(g, "G2 locked score, against the historical record", q["dchi2"], S.DCHI2_G2, 0.0083, "g2_record; known replay difference")
    # q and old above belong to G2, the last file.
    best = S.own_best()
    for f in S.FILES:
        w, d = S.scan(f)
        near(g, f"{f}: frequency of its own best score", w[d.argmax()], best[f][0], 0, f"{f}_summary")
        near(g, f"{f}: its own best score", d.max(), best[f][1], 1e-8, f"{f}_summary")
    a, H = S.cms_all(), S.halves()
    n = sum(((v := I.masses(f)) >= 2).sum() - (v > 120).sum() for f in S.FILES)
    near(g, "threads in the four files", n, a["n"].sum(), 0, "masses against spectra")
    near(g, "folded halves add up to the retained pairs", sum(o for o, _ in H["cms"]), a["n"][a["keep"]].sum(), 0, "spectra")
    near(g, "retained pairs", a["n"][a["keep"]].sum(), 74966, 0, "spectra")
    near(g, "folding keeps the expected total", S.fold_bins(S.OMEGA * a["x"][a["keep"]] - S.PHI, S.OMEGA * a["half"], a["b"][a["keep"]], 72).sum(),
         a["b"][a["keep"]].sum(), 1e-6, "spectra")
    near(g, "bin width in ln m", np.ptp(s["x"]) / 349, dx, 1e-12, "G2_spectrum")


def background():
    g = "Background identifiability"
    P = {("D" if r["family"] == "polynomial" else "S") + str(r["size"]): r for r in S.projection()}
    for r in I.rows("pr18_projection"):
        if r["method"] in ("D7", "D12", "S16"):
            p = P[r["method"]]
            near(g, f"{r['method']}: information left", p["fraction"], r["info_fraction"], 1e-8, "pr18_projection")
            near(g, f"{r['method']}: amplitude", p["A"], r["amplitude"], 1e-6, "pr18_projection")
            near(g, f"{r['method']}: standard error", p["se"], r["SE_white"], 1e-6, "pr18_projection")
    T = S.trials()
    near(g, "pseudo-spectra drawn", sum(len(v) for v in T.values()), 12000, 0, "pr18_blind")
    for r in I.rows("pr18_recovery"):
        if r["method"] == "historical":
            # PR 18 calibrated on the first 500 trials and evaluated the other 500.
            near(g, f"{r['family']}, injected {float(r['A']):g}: mean amplitude of the evaluation half",
                 T[r["family"], float(r["A"])][500:].mean(), r["mean"], 1e-10, "pr18_recovery")
    for r in I.rows("pr18_tails"):
        if r["method"] == "historical":
            near(g, f"{r['family']}: trials at or above the observed amplitude", (T[r["family"], 0] >= float(r["observed"])).sum(),
                 r["exceedances"], 0, "pr18_tails")
    B = S.background_scores()
    near(g, "background models drawn", len(B), 52, 0, "cms_backgrounds")
    near(g, "degree-7 row equals the audit rerun", next(b["q"] for b in B if b["model"] == "cheb_d7"),
         I.obj("g2_locked")["observed"]["delta_chi2"], 1e-3, "cms_backgrounds")


def lhcb():
    g = "LHCb fits, controls and vetoes"
    s = S.lhcb()
    near(g, "retained q² bins", len(s["x"]), 216, 0, "lhcb_bins")
    for k, n in (("window", 14962), ("lower", 27660), ("upper", 24774)):
        near(g, f"{k}: candidates", s[k].sum(), n, 0, "lhcb_bins")
    old = I.obj("pr13_diagnostics")["full"]
    for d in (4, 6, 8):
        for k, c in S.coils(d).items():
            o = old[str(d)]["rows"][k]
            for name, a, b in (("amplitude", c["A"], o["A"]), ("phase", c["psi"], o["psi"]), ("T", c["T"], o["T"])):
                near(g, f"degree {d}, {k}: {name}", a, b, 1e-5 if name != "T" else 1e-4, "pr13_diagnostics")
    P = I.obj("pr12_results")
    x, w, l, u = s["x"], s["window"], s["lower"], s["upper"]
    for k, y, n, d in (("pooled4", w, w + l + u, 4), ("pooled6", w, w + l + u, 6), ("pooled8", w, w + l + u, 8),
                       ("low6", w, w + l, 6), ("high6", w, w + u, 6), ("control6", l, l + u, 6)):
        near(g, f"PR 12 {k}: T", S.odds_fit(x, y, n, d)["T"], P[k]["T"], 1e-4, "pr12_results")
        near(g, f"PR 12 {k}: p from its count of exceedances", (P[k]["hits"] + 1) / 10001, P[k]["p"], 1e-12, "pr12_results")
    for k, v in S.vetoes().items():
        near(g, f"{k}: retained length in ln q²", v["recomputed"], v["length"], 1e-9, "lhcb_veto")
    near(g, "transfer with frequency, phase and sign fixed: amplitude",
         re.search(r"A_hat\s+=\s+([\d.]+)", I.text("lhcb_locked"))[1], 0, 0, "lhcb_locked")


def detector():
    g = "Detector and origin"
    A, se = (float(v) for v in S.joint()["known_OS"])
    near(g, "joint CMS amplitude", A, 0.897, 5e-4, "pr19_joint")
    near(g, "its conditional error", se, 0.042, 5e-4, "pr19_joint")
    s = S.spectrum("G2")
    x, r, b = s["x"][s["keep"]], s["r"][s["keep"]], s["b"][s["keep"]]
    t = np.cos(S.OMEGA * x - S.PHI)
    v = t - t.mean()
    # Smallest uniform bound on |distortion| that moves the whole projection.
    rho = (v @ r) / (np.abs(v) @ np.sqrt(b))
    near(g, "smallest distortion that replaces the G2 wave", rho, next(q["rho_min"] for q in I.rows("pr19_bounds") if q["file"] == "G2"),
         1e-8, "pr19_bounds")
    true(g, "a free shared detector error leaves the wave unidentified", S.joint()["shared_OS_error"][0] == "unidentified", "pr19_joint")
    near(g, "wave kept after simulated smearing (this package)", S.resolution_factor(), 0.987, 5e-4, "pr19_migration")


def pictures(stem, height):
    """The light layer must be the same JPEG in the SVG and the PDF, upright, on the full page."""
    import pikepdf
    svg = re.search(r'data:image/jpeg;base64,([^"]+)"', read_artifact(Path(stem + ".svg").relative_to(HERE)).decode("utf-8"))[1]
    with pikepdf.open(stem + ".pdf") as pdf:
        images = [o.read_raw_bytes() for o in pdf.objects if isinstance(o, pikepdf.Stream) and o.get("/Subtype") == "/Image"]
        place = re.search(rb"([\d.-]+) 0 0 ([\d.-]+) [\d.-]+ [\d.-]+ cm\s+/\w+ Do", pdf.pages[0].Contents.read_bytes())
        full = place and abs(float(place[1]) - 1152) < 0.01 and abs(float(place[2]) - 72 * height) < 0.01
    return images == [base64.b64decode(svg)] and bool(full)


def package():
    g = "Published files"
    from derive import cell, tables
    for name, (head, rows) in tables().items():
        with io.StringIO(read_artifact(f"derived/{name}.csv").decode("utf-8")) as f:
            old = list(csv.reader(f))
        ok = old[0] == list(head) and len(old) - 1 == len(rows)
        for a, b in zip(old[1:], rows):
            for p, q in zip(a, b):
                try:
                    ok &= p == cell(q) or abs(float(p) - float(q)) <= 1e-7 * max(1, abs(float(q)))
                except ValueError:
                    ok = False
        true(g, f"derived/{name}.csv regenerates", ok)
    from PIL import Image
    from draw import FIGS
    for n, (name, height) in FIGS.items():
        stem = str(HERE / f"figures/fig{n}_{name}")
        size = (3840, round(240 * height))
        true(g, f"fig{n}_{name}.png is {size[0]} × {size[1]}", Image.open(stem + ".png").size == size)
        true(g, f"fig{n}_{name}: SVG and PDF hold the same light layer, upright and full page", pictures(stem, height))


def untouched():
    g = "Frozen repository content"
    git = lambda *a: subprocess.run(["git", "-C", str(HERE), *a], capture_output=True, text=True)
    changed = git("diff", "--name-only", I.MAIN_LHC, "--", ":/").stdout.split("\n")
    other = [c for c in changed if c and not c.startswith(("visualizations/", "first_principles/"))]
    true(g, "nothing outside visualizations/ and first_principles/ differs from LHC " + I.MAIN_LHC[:7],
         git("cat-file", "-e", I.MAIN_LHC).returncode == 0 and not other, "git diff")
    lock = json.loads(I.LOCK.read_text())
    for k in I.FILES:
        I.raw(k)
    true(g, f"all {len(lock)} pinned inputs match their SHA256", len(lock) == len(I.FILES), "inputs.lock.json")


def report():
    bad = [r for r in ROWS if not r["ok"]]
    (HERE / "check.json").write_text(json.dumps(ROWS, indent=1, ensure_ascii=False) + "\n")
    out = ["# Regeneration check", "", f"{len(ROWS) - len(bad)} of {len(ROWS)} checks pass. Written by `python check.py`.", "",
           "Sources are the keys of [inputs.lock.json](inputs.lock.json), which gives repository, commit, path and SHA256."]
    for g in dict.fromkeys(r["group"] for r in ROWS):
        out += ["", f"## {g}", "", "|Check|Regenerated|Archived|Tolerance|Source|Result|", "|---|---:|---:|---:|---|---|"]
        for r in (r for r in ROWS if r["group"] == g):
            f = lambda v: "" if v is None else f"{v:.10g}"
            out.append(f"|{r['check']}|{f(r['got'])}|{f(r['archived'])}|{f(r['tolerance'])}|{r['source']}|{'pass' if r['ok'] else '**FAIL**'}|")
    (HERE / "CHECK.md").write_text("\n".join(out) + "\n")
    print(f"{len(ROWS) - len(bad)}/{len(ROWS)} checks pass")
    for r in bad:
        print("FAIL", r["group"], "|", r["check"], r["got"], r["archived"])
    return 1 if bad else 0


if __name__ == "__main__":
    for part in (frozen_constants, cms, background, lhcb, detector, package, untouched):
        if part is package and "--numbers" in sys.argv:
            continue
        part()
    sys.exit(report())
