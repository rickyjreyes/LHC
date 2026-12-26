"""Verify the study. python check.py [--report]   LEAN=/path/to/lean enables the formal check. About one minute on four cores."""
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
    if j == "symbolic":
        p = subprocess.run([sys.executable, str(HERE / "symbolic.py")], capture_output=True, text=True)
        return j, p.returncode == 0 and "FAIL" not in p.stdout and p.stdout.count("PASS") == 14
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
    yield "ring n = 8 at A = 4: sign not settled (within four times the grid error)", abs(R[4., 8]["modes"]["2"][0]) < 4 * noise[4., 8]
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
    else:
        out.append((None, "Lean check skipped: set LEAN to a Lean 4.23.0 binary"))
    with ProcessPoolExecutor(4) as ex:
        for j, ok in ex.map(again, ["rings_a", "compact_b", "symbolic", "plane", "box_control", "grid", "bound", "loops", "tube", "buckling"]):
            out.append((bool(ok), f"{j} regenerates" if j != "symbolic" else "14 identities checked by computer algebra"))
    out += [(bool(ok), n) for n, ok in claims()]
    text = "\n".join(f"{'PASS' if ok else 'SKIP' if ok is None else 'FAIL'}  {n}" for ok, n in out)
    print(text)
    if "--report" in sys.argv:
        (HERE / "CHECK.md").write_text(f"# Receipt\n\nWritten by `python check.py --report`.\n\n```\n{text}\n```\n")
    return any(ok is False for ok, _ in out)


if __name__ == "__main__":
    sys.exit(main())
