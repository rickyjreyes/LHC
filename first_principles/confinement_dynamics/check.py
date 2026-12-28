"""Verify the study. python check.py [--report]   LEAN=/path/to/lean enables the formal check. About a minute and a half on four cores."""
import json
import os
import shutil
import subprocess
import sys
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent.parent
sys.path.insert(0, str(HERE))
import dynamics                                                       # noqa: E402
import study                                                          # noqa: E402

load = lambda n: json.loads((HERE / f"results/{n}.json").read_text())
FROZEN = {
    "0a3926924e130dc9bd04e03cde4fc34969bac2b4": ["PROTOCOL.md", "DERIVATION.md", "geometry.py", "opened.py", "published.py", "wells.py", "predictions.json", "data/standard_model.json"],
    "ccf300d4fce1dfe9076b7c46042da669716b210b": ["collective_geometry/" + f for f in ("DERIVATION.md", "PROTOCOL.md", "response.py", "resonances.py", "loops.py", "quarkonium.py", "retrospective.py",
                                                "validate.py", "predictions.json", "data/response.json", "data/quarkonium.json")],
    "28fc60bbecb585070f1115605d79d197ac18fba5": ["collective_geometry/data/validation.json", "collective_geometry/results/validation.json"]}


def flat(x):
    if isinstance(x, dict):
        return [z for k in sorted(x) for z in flat(x[k])]
    if isinstance(x, (list, tuple)):
        return [z for y in x for z in flat(y)]
    return [float(x)] if isinstance(x, (int, float)) else []


def again(j):
    """Run a job again. Residuals and step counts depend on rounding, so physics fields are compared instead."""
    if "symbolic" in j:
        p = subprocess.run([sys.executable, str(HERE / f"{j}.py")], capture_output=True, text=True)
        return j, p.returncode == 0 and "FAIL" not in p.stdout and p.stdout.count("PASS") == (14 if j == "symbolic" else 16)
    if j.startswith("dyn_"):
        drop = lambda d: {k: drop(v) for k, v in d.items() if k not in ("res", "misfit")} if isinstance(d, dict) else [drop(v) for v in d] if isinstance(d, list) else d
        new, old = flat(drop(json.loads(json.dumps(dynamics.JOBS[j[4:]]())))), flat(drop(load(j)))
        close = 1e-3 if "evolve" in j else 2e-7                       # the evolution starts from a mode found with a random start vector
        return j, len(new) == len(old) and np.allclose(new, old, rtol=3e-3, atol=close)
    new, old = json.loads(json.dumps(study.JOBS[j]())), load(j)
    if j == "box_control":
        return j, new["log"][-1]["spin"] < .01 and old["log"][-1]["spin"] < .01
    if j == "rings_a":
        pick = lambda d: [(r["e"], r["R"], r["modes"]["3"][0]) for r in d]
        return j, np.allclose(pick(new), pick(old), rtol=1e-3) and np.allclose([r["modes"]["2"][0] for r in new], [r["modes"]["2"][0] for r in old], atol=1e-5)
    drop = lambda d: {k: drop(v) for k, v in d.items() if k not in ("res", "steps", "overlap")} if isinstance(d, dict) else [drop(v) for v in d] if isinstance(d, list) else d
    return j, np.allclose(flat(drop(new)), flat(drop(old)), rtol=2e-3, atol=2e-5)


def claims():
    """Every number the report rests on, read back from the stored results."""
    B, T, P = load("bound"), load("tube"), load("plane")
    yield "energy bound holds on 180 random fields in 1, 2 and 3 dimensions", min(B["smallest_margin_random_fields"].values()) > 0 and min(x["e_minus_bulk"] for x in B["onset_1d"]) > 0
    yield "binding starts exactly at the predicted condition, 20 of 20 cases", all((x["e_minus_spread"] < 0) == (x["b_over_threshold"] < 1) for x in B["onset_1d"])
    o = [g["overlap"] for g in T["grid"]]
    yield "geometry equation: source overlap falls as h^2", abs(o[0] / o[2] - 4) < .1 and abs(o[1] / o[2] - 16 / 9) < .05
    yield "bending coefficient from rings within 1% of the tube prediction, both couplings", all(abs(p["C_from_rings"] / p["C_from_tube"] - 1) < .01 for p in P)
    t = {(x["A"], x["turn"]): x["lowest"] for x in T["tubes"]}
    yield "straight tube stable at m = 998 and 1150 (A = 4), 509 and 620 (A = 1); pinches at m = 900", all(min(t[k].values()) > 0 for k in ((4., 998.), (4., 1150), (1., 509), (1., 620))) and t[4., 900]["0"] < -.01
    R = {(r["A"], r["n"]): r for f in ("rings_a", "rings_b", "rings_other") for r in load(f)}
    noise = {k: max(map(abs, r["modes"]["1"][:2])) for k, r in R.items()}
    rest = lambda r: min([r["real"], r["imaginary"], r["modes"]["1"][2], r["modes"]["2"][1], r["modes"]["3"][0], r["modes"]["4"][0]])
    yield "rings n = 10, 12, 14, 20 at A = 4: every mode above zero by more than four times the grid error", all(min(rest(R[4., n]), R[4., n]["modes"]["2"][0]) > 4 * noise[4., n] for n in (10, 12, 14, 20))
    yield "ring n = 8 at A = 4: sign not settled on this grid (see the finer one below)", abs(R[4., 8]["modes"]["2"][0]) < 4 * noise[4., 8]
    yield "rings n = 10, 14, 20 at A = 1: buckle in mode 2", all(R[1., n]["modes"]["2"][0] < -4 * noise[1., n] for n in (10, 14, 20))
    e = {int(k): v for f in "abc" for k, v in load("every_" + f)["lowest"].items()}
    yield "ring n = 12: modes 1 to 26 have no negative value beyond grid error", sorted(e) == list(range(1, 27)) and min(e.values()) > -5e-5 and min(v for k, v in e.items() if k > 2) > 1e-3
    K = {(d["n"], d["M"], d["start"][2]): d for f in "abc" for d in load("compact_" + f)}
    soft = lambda d: min([d["modes"][l][0] for l in "234"] + [d["modes"]["1"][2]])
    yield "one-turn states: unstable at norm 600 to 1000, stable at 1100 to 1700", all(soft(K[1, M, 0]) < -5e-3 for M in (600, 700, 850, 1000)) and all(soft(K[1, M, 0]) > 5e-3 for M in (1100, 1200, 1300, 1500, 1700))
    yield "norm 2400: the short one-turn state is unstable, a longer one of lower energy is stable", soft(K[1, 2400, 0]) < -5e-3 and soft(K[1, 2400, .7]) > 5e-3 and K[1, 2400, .7]["e"] < K[1, 2400, 0]["e"]
    yield "two-turn state at norm 8000 is stable", soft(K[2, 8000, 0]) > 5e-3
    yield "locking condition holds exactly for one turn and fails by n otherwise", all(abs(d["phase"] / d["curvature"] - d["n"]) < 1e-9 for d in K.values())
    for f, n in (("box_ring", 12), ("box_two", 2), ("box_one", 1)):
        d = load(f)["log"][-1]
        yield f"3D box with random waves: n = {n} state keeps its winding and converges", d["res"] < 1e-6 and abs(d["spin"] / n - 1) < .002
    yield "3D box control: the n = 2 state of small norm unwinds", load("box_control")["log"][-1]["spin"] < .001
    g = load("grid")
    yield "two independent codes agree to 0.1% in energy", all(abs(x["limit"] / load(f)["log"][-1]["e"] - 1) < 1e-3 for x, f in zip(g, ("box_one", "box_ring")))
    yield "rings are not the ground state: an open column of the same norm is lower", min(x["e"] for x in load("rivals")) < R[4., 12]["e"] - .01
    L = [r for f in ("rings_a", "rings_b", "rings_c") for r in load(f)]
    yield "phase rule and curvature rule differ by the factor n", all(abs(r["phase_gradient"] / r["curvature"] / r["n"] - 1) < 1e-9 for r in L)
    yield "field energy grows as n (0.98 to 1.03), phase rule changes by less than 6%", all(.98 < r["E"] / r["n"] / (L[0]["E"] / L[0]["n"]) < 1.03 for r in L) and L[-1]["phase_gradient"] / L[0]["phase_gradient"] < 1.06
    v = {**load("vibrations_a"), **load("vibrations_b")}
    yield "ring vibrations in modes 2 to 6 have real frequencies under the assumed flow", all(abs(z["im"]) < 1e-5 for l in "23456" for z in v[l])
    q = load("loops")
    yield "proved loop inequality holds on 500 random loops; no ratio above 4", q["largest_gap_over_bound"] <= 1 and q["largest_ratio"] < 4


def moving():
    """Claims of DYNAMICS.md."""
    D = lambda n: load("dyn_" + n)
    big, t = [x for f in "abc" for x in D("large_" + f)], D("tubes")[0]
    x = 1 / np.array([q["n"] for q in big[-3:]]) ** 2.
    limit = lambda f: np.linalg.solve(np.vander(x, increasing=True), [f(q) for q in big[-3:]])[0]
    ok = lambda a, b, tol: abs(a / b - 1) < tol
    g, B = t["g"], t["beta"]
    yield "zero modes of large rings vanish to 2e-7 (shift, tilt, turn)", max(abs(v) for q in big[1:] for v in (q["up"][0], q["up"][1], q["flat"][0][0])) < 2e-7
    yield "out-of-plane levels extrapolate to B l^2(l^2-1)/2N within 1%, l = 2..5", all(ok(limit(lambda q: q["up"][l] * q["R"] ** 4), B * l * l * (l * l - 1), .01) for l in range(2, 6))
    yield "in-plane levels extrapolate to B l^2(l^2-1)^2/2N(l^2+g) within 1.5%, l = 2..5", all(ok(limit(lambda q: q["flat"][l - 1][0] * q["R"] ** 4), B * l * l * (l * l - 1) ** 2 / (l * l + g), .015) for l in range(2, 6))
    yield "lengthwise levels extrapolate to c^2(l^2+g) within 0.5%, l = 0..5", all(ok(limit(lambda q: (q["flat"][l - 1][1] if l else q["breath"]) * q["R"] ** 2), t["c2"] * (l * l + g), .005) for l in range(6))
    yield "first out-of-plane ratio extrapolates to 6 within 0.5%", ok(limit(lambda q: q["up"][3] / q["up"][2]), 6, .005)
    c = lambda q, l: (l * l - 1) * q["up"][l] / q["flat"][l - 1][0] - l * l
    yield "parameter-free relation 8/x_3 - 3/x_2 = 5 extrapolates to within 0.5%, and g from it agrees with the tube to 1%", ok(limit(lambda q: c(q, 3) - c(q, 2)) + 5, 5, .005) and ok(limit(lambda q: c(q, 2)), g, .01)
    lim = [limit(lambda q: -q["first_order"][p][i] * q["R"] ** 3) for p in ("up", "flat") for i in (0, 1, 2)]
    yield "first-order law: both bending families extrapolate to B l(l^2-1)/2 mu q within 2.5%", all(ok(a, B * t["N"] / t["mu"] / t["q"] * l * (l * l - 1), .025) for a, l in zip(lim, (2, 3, 4) * 2))
    yield "a turning ring goes from ratio sqrt 6 towards 4 as it turns faster", all(2.2 < q["charged"]["0.001"][1] / q["charged"]["0.001"][0] < q["charged"]["0.01"][1] / q["charged"]["0.01"][0] < q["charged"]["0.1"][1] / q["charged"]["0.1"][0] < 4 for q in big)
    z = D("refine")
    zero = lambda f: np.linalg.solve(np.vander([q["h"] ** 2 for q in z["old"]], increasing=True), [f(q) for q in z["old"]])[0]
    yield "the earlier code, refined to zero grid spacing, gives this code's energy to 2e-5 and levels to 0.5%", ok(zero(lambda q: q["E"]), z["new"]["E"], 2e-5) and all(ok(zero(lambda q: q["levels"][i]), z["new"]["levels"][i], .005) for i in range(4))
    yield "eight turns at m = 998, open before: just unstable, on three grids and in a larger box", all(-6e-6 < q["flat"] < -4 * max(abs(q["tilt"]), abs(q["shift"])) and q["up"] > 0 for q in D("eight"))
    e = D("evolve")
    yield "free 3D time evolution gives the two predicted frequencies within 0.2% and keeps ten turns", all(ok(a, c, 2e-3) for a, c in zip(e["measured"], e["predicted"])) and abs(e["turns_after"] - 10) < 1e-6 and max(e["misfit"]) < 2e-3
    L = {(r["m2"], r["n"]): r for f in "abc" for r in D("ladder_" + f)}
    rest = lambda r: r["found"] and min(v for k, m in r["modes"].items() for v in (m[1:] if k in ("0-", "1+", "1-") else m)) > 0
    yield "at m0^2 = 0.3625 rings rest from 9 turns up, not at 7 or 8", [n for (m, n), r in sorted(L.items()) if m == .3625 and rest(r)] == [9, 10, 11, 12, 14, 16, 20, 28]
    yield "at m0^2 = 0.358 rings rest from 8 turns up, not at 6 or 7", [n for (m, n), r in sorted(L.items()) if m == .358 and rest(r)] == [8, 9, 10, 12, 16]
    soft = lambda q: min(min(q["up"][2:]), min(v[0] for v in q["flat"][1:]), q["flat"][0][1], q["breath"]) * q["R"] ** 4
    yield "A = 1, m = 620: 40 and 60 turns rest, 20 turns buckle", min(soft(q) for q in D("large_d")) > 40 and soft(D("large_e")[0]) < -60
    F = [r for r in L.values() if r["found"]]
    yield "size balance (virial identity) holds to 1e-5 on every ring", max(abs(r["virial"] - 1) for r in F) < 1e-5
    yield "resting rings have positive energy, roughly proportional to the turns", all(r["E"] > 0 for r in F) and all(.9 < L[.3625, n]["E"] / n / L[.3625, 28]["E"] * 28 < 1.12 for n in (9, 12, 20))
    yield "inertia differs between directions by a factor 2.4 to 2.9", all(2.35 < r["inertia_plane"] / r["inertia_axis"] < 2.9 for r in F)
    w = D("window")
    yield "straight tubes can rest for m0^2 from 0.3556 to about 0.375 only", abs(w["vacuum"] - .35557) < 1e-5 and [r["m"] for r in w["tubes"] if r["lowest"] > 0 and -r["nu"] >= w["vacuum"]] == [940, 950, 960, 1000, 1100, 1200, 1240]
    c = D("compact")
    yield "one- and two-turn states survive with the norm free; beside an absolutely stable vacuum they must turn", all(r["slope"] > 0 and r["energy_at_rest"] > 0 and r["least_turning_rate"] > .19 for r in c)
    yield "turning at that rate they cannot break up into free waves", all(r["energy_per_charge"] < r["free_wave"] for r in c)
    s, z = D("spin")["rings"][1], D("spin_rings_a") + D("spin_rings_b")
    step = [(b_["E"] ** 2 - a["E"] ** 2) / (b_["J"] - a["J"]) for a, b_ in zip(z, z[1:])]
    yield "spinning rings: energy squared is linear in angular momentum, slope from the tube within 1%", ok(step[-1], s["slope_E2_J"], .01) and all(abs(v / s["slope_E2_J"] - 1) < .04 for v in step)
    v = [r["g"] for f in "ab" for r in D("coefficient_" + f)]
    yield "the coefficient that replaces 2/3 lies between 3 and 18 in 24 tubes, never near 2/3", len(v) == 24 and min(v) > 3 and max(v) < 18
    i = D("inputs")
    yield "k = 4 pi/ln 6 = 7.0134 in ln m; chance of a match this close 21% to 24%", abs(i["k_ln_m"]["rest 2,3"] - 7.01342) < 1e-5 and .20 < i["chance_within_error"] < .22 and .23 < i["chance_within_distance_found"] < .25
    yield "slopes between two rings cover 0.79 to 1.26, so 1.228 is allowed and not selected", i["slope_range"][0] < .80 and i["slope_range"][1] > 1.26


def main():
    out = []
    for c, files in FROZEN.items():
        p = subprocess.run(["git", "diff", "--quiet", c, "--"] + [f"first_principles/{f}" for f in files], cwd=ROOT)
        out.append((p.returncode == 0, f"{len(files)} frozen files of the earlier studies are unchanged since {c[:7]}"))
    lean = os.environ.get("LEAN") or shutil.which("lean")
    if lean:
        p = subprocess.run([lean, str(HERE / "formal/Closure.lean")], capture_output=True, text=True)
        text = p.stdout + p.stderr
        out.append((p.returncode == 0 and "error" not in text and "sorry" not in text and text.count("Quot.sound]") == 9, "Lean accepts nine theorems, no sorry, standard axioms only"))
        p = subprocess.run([lean, str(HERE / "formal/Dynamics.lean")], capture_output=True, text=True)
        text = p.stdout + p.stderr
        out.append((p.returncode == 0 and "error" not in text and "sorry" not in text and text.count("Quot.sound]") == 6, "Lean accepts six more theorems on the ring spectra"))
    else:
        out.append((None, "Lean check skipped: set LEAN to a Lean 4.23.0 binary"))
    with ProcessPoolExecutor(4) as ex:
        for j, ok in ex.map(again, ["dyn_evolve", "rings_a", "dyn_compact", "dyn_large_c", "compact_b", "symbolic", "dynamics_symbolic", "plane", "box_control", "grid", "bound", "loops", "tube", "buckling",
                                "dyn_tubes", "dyn_window", "dyn_spin", "dyn_coefficient_a", "dyn_coefficient_b", "dyn_inputs"]):
            out.append((bool(ok), f"{j} regenerates" if "symbolic" not in j else f"{j}: every identity checked by computer algebra"))
    out += [(bool(ok), n) for f in (claims, moving) for n, ok in f()]
    text = "\n".join(f"{'PASS' if ok else 'SKIP' if ok is None else 'FAIL'}  {n}" for ok, n in out)
    print(text)
    if "--report" in sys.argv:
        (HERE / "CHECK.md").write_text(f"# Receipt\n\nWritten by `python check.py --report`.\n\n```\n{text}\n```\n")
    return any(ok is False for ok, _ in out)


if __name__ == "__main__":
    sys.exit(main())
