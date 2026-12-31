"""Verify the study. python check.py [--report]   LEAN=/path/to/lean enables the formal check. About a minute and a half on four cores. Needs no CMS or LHCb data."""
import hashlib
import json
import os
import shutil
import subprocess
import sys
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
import numpy as np                                                    # noqa: E402

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent.parent
sys.path.insert(0, str(HERE))
load = lambda n: json.loads((HERE / f"results/{n}.json").read_text())
FROZEN = {
    "a6538c46f01577f890a4ecce0782f3f6d7f63dfa": ["relativistic_completion/" + f for f in ("PROTOCOL.md", "predict.py", "predictions.json", "threshold.py", "medium.py", "quantum.py", "FREEZE.sha256")],
    "7e0172f84ecfe9f99c7aee5d39bce41320bc3e77": ["relativistic_completion/" + f for f in ("ADDENDUM.md", "shell.py", "FREEZE2.sha256")],
    "9f73d27": ["PROTOCOL.md", "DERIVATION.md", "geometry.py", "opened.py", "published.py", "wells.py", "predictions.json", "data", "results", "collective_geometry", "confinement_dynamics"]}
JOBS = ["threshold.ring_1p", "shell_box.one_1p", "shell_box.two_1p", "shell_box.nine_2p", "threshold.ring_0m", "shell_box.one_0m", "medium.ring_1", "decay.twenty", "threshold.lump_b", "threshold.clock_z", "threshold.clock_first", "threshold.speed_a",
        "threshold.lump_a", "threshold.lump_c", "threshold.clock_y", "threshold.speed_b", "medium.ring_2", "medium.ring_3", "medium.front_2", "decay.nine", "decay.inertia", "search.main", "identify.main", "quantum", "predict.main", "symbolic"]


class Solver:
    """The ring states are recomputed with another ordering and pivoting of the sparse solver. That is three times faster and tests that the result does not depend on it."""
    def __getattr__(s, n):
        import scipy.sparse.linalg as sl
        return s.solve if n == "spsolve" else getattr(sl, n)

    @staticmethod
    def solve(A, b):
        import scipy.sparse.linalg as sl
        return sl.splu(A.tocsc(), permc_spec="MMD_AT_PLUS_A", diag_pivot_thresh=.01, options=dict(SymmetricMode=True)).solve(b)


def flat(x):
    if isinstance(x, dict):
        return [z for k in sorted(x) for z in flat(x[k])]
    if isinstance(x, (list, tuple)):
        return [z for y in x for z in flat(y)]
    return [float(x)] if isinstance(x, (int, float)) and not isinstance(x, bool) else []


def again(j):
    """Run a job again and compare the physics fields. Residuals, and vectors whose sign is arbitrary, are left out."""
    import decay, identify, medium, predict, search, shell_box, threshold           # noqa: E401
    from shell import limit
    threshold.sl = Solver()
    m, _, n = j.partition(".")
    if m == "symbolic":
        p = subprocess.run([sys.executable, str(HERE / "symbolic.py")], capture_output=True, text=True)
        return j, p.returncode == 0 and "False" not in p.stdout and "22 checks passed" in p.stdout
    if m == "quantum":
        old = (HERE / "results/quantum.json").read_text()
        try:
            p = subprocess.run([sys.executable, str(HERE / "quantum.py")], capture_output=True, text=True)
            new = json.loads((HERE / "results/quantum.json").read_text())
        finally:
            (HERE / "results/quantum.json").write_text(old)
        old = json.loads(old)
        return j, p.returncode == 0 and new["table"] == old["table"] and np.allclose(flat(new["ladder"]), flat(old["ladder"])) and max(new["grid_check"]) < 1e-10
    if m == "threshold":
        new, old = threshold.JOBS[n](), load(f"threshold_{n}")
        if "levels" in new:
            return j, np.allclose(flat(new["levels"]), flat(old["levels"]), rtol=2e-4, atol=0)
        return j, np.allclose([d[3] for d in new["dets"]], [d[3] for d in old["dets"]], atol=2e-3)
    if m == "shell_box":
        k = shell_box.CASES[n]
        new, old = threshold.ring(k[4], k[5], top=k[6], n=k[0], nu=k[1], M=k[2], R0=k[3], outer=k[7] - k[3], Z=k[7], h=.65 if k[0] == 9 else .6), load(f"threshold_{n}_box")
        return j, abs(limit(new) / limit(old) - 1) < 2e-3
    if m == "medium" and "front" in n:
        new, old = medium.JOBS[n](), load(f"medium_{n}")
        return j, all(np.allclose([a for _, a in new[k]["ahead"]], [a for _, a in old[k]["ahead"]], rtol=1e-3, atol=1e-9) for k in ("plain", "bounded"))
    if m == "medium":
        new, old = medium.JOBS[n](), load(f"medium_{n}")
        return j, all(np.allclose(flat(new[k]), flat(old[k]), rtol=1e-3) for k in ("M", "F", "H", "radius", "axis", "plane"))
    if m == "decay" and n != "inertia":
        new, old = decay.JOBS[n](), load(f"decay_{n}")
        return j, all(abs(new[k] / old[k] - 1) < 2e-3 for k in ("barrier", "action"))
    if m == "predict":
        return j, json.loads(json.dumps(predict.main())) == json.loads((HERE / "predictions.json").read_text())
    f = {"decay.inertia": decay.inertia, "search.main": search.main, "identify.main": identify.main}[j]
    drop = lambda d: {k: drop(v) for k, v in d.items() if k != "residual"} if isinstance(d, dict) else [drop(v) for v in d] if isinstance(d, list) else d
    return j, np.allclose(flat(drop(json.loads(json.dumps(f())))), flat(drop(load(j.replace(".", "_").replace("_main", "")))), rtol=1e-3, atol=1e-6)


def claims():
    """Every number the report rests on, read back from the stored results."""
    from shell import limit, spacing
    from threshold import fitted
    P = json.loads((HERE / "predictions.json").read_text())["blind_calculations"]
    T = lambda n: load("threshold_" + n)
    ok = lambda a, b, tol: abs(a / b - 1) < tol
    yield "threshold series of three lumps: spacing within 0.1% of exp(2 eta), both kinds of wave", all(ok(fitted(T(f), i)[1], T(f)["ratio"], .001) for f in ("lump_a", "lump_b", "lump_c") for i in (0, 1))
    yield "finer grid changes the levels by less than 0.1%", all(ok(a["distance"], b["distance"], .001) for l, r in zip(T("fine")["l"], T("fine")["levels"]) for a, b in zip(r, T("lump_b")["levels"][T("lump_b")["l"].index(l)]))
    yield "N1 PASSED: three other time laws, spacing within 1% (0.04% found)", all(ok(fitted(T(f), i)[1], P["N1"]["ratio"], .0005) for f in ("clock_z", "clock_y", "clock_first") for i in range(len(T(f)["levels"][0])))
    base, s = T("lump_b")["levels"][-1][0]["distance"], P["N1"]["strength_against_plain_phase_wave"]
    yield "N1 PASSED: strengths within 2% (0.001% found); two series in second order, one in first", all(ok(T(f)["levels"][-1][i]["distance"] / base, s[k], 1e-5) for f, i, k in (("clock_z", 0, "Z1_phase"), ("clock_z", 1, "Z1_amplitude"), ("clock_y", 0, "Y1_phase"), ("clock_y", 1, "Y1_amplitude"), ("clock_first", 0, "first_order_single"))) and len(T("clock_first")["levels"][0]) == 1
    yield "N2 PASSED: with finite signal speed the general formula holds within 1% (0.03% found)", all(ok(fitted(T(f), i)[1], T(f)["ratio"], .0005) for f in ("speed_a", "speed_b") for i in (0, 1))
    off = lambda o: np.tanh(o["eta"]) / np.sqrt(o["E0"] / -o["nu"]) - 1
    yield "N2 PASSED: the special relation tanh eta = w_min/w(0) then fails, by 2.3% at eps = 0.05", abs(off(T("speed_a")) - .0228) < 2e-4 and abs(off(T("lump_b"))) < 1e-9
    n3 = [v[0] for f in ("ring_1p", "ring_0m") for t, v in spacing(T(f)).items() if t >= 24]
    yield "N3 FAILED as frozen: 34 to 42 found, 25.5 within 10% required", min(n3) > 1.1 * P["N3"]["ratio"] and 34 < min(n3) and max(n3) < 42.1
    R = [load(f"medium_ring_{k}") for k in (1, 2, 3)]
    yield "N4 PASSED: the ring stays confined with finite signal speed, plane/axis inertia 2.46 to 2.75", all(r["edge"] < 1e-6 and 2.45 < r["plane"]["plain"] / r["axis"]["plain"] < 2.76 for r in R)
    old = {k: limit(T(k)) / T(k)["ratio"] - 1 for k in ("one_1p", "one_0m")}
    yield "N5 in the frozen boxes FAILED for one turn (26%); two and nine turns could not be evaluated", all(.25 < v < .28 for v in old.values()) and all(max(spacing(T(k))) < 27 for k in ("two_1p", "nine_2p"))
    new = {k: limit(T(k + "_box")) / T(k + "_box")["ratio"] - 1 for k in ("one_1p", "one_0m", "two_1p", "nine_2p")}
    yield "N5 in boxes that hold the waves: 1.1%, 1.4%, 0.9% for one and two turns, 1.2% for nine; allowed 3%", all(0 < v < .015 for v in new.values()) and all(T(k + "_box")["held"] > .9999 for k in new)
    nine = {t: v[1] for t, v in spacing(T("nine_1p_box")).items() if t > 20}
    last = sorted(nine)[-1]
    yield "nine turns are not converged: a later straight line gives more than 28", limit(T("nine_1p_box"), last - 4, last) > 28
    I = load("identify")
    yield "T1 FAILED for charmonium (1.28) and bottomonium (1.32, 1.32), T2 FAILED for glueballs (0.56); 3 required", [round(v["ratio"], 2) for v in I.values()] == [1.28, 1.32, 1.32, .56] and not any(v["passed"] for v in I.values())
    D = load("decay_inertia")
    yield "covariant inertia equals the rest energy within 0.01% in every direction, four rings", all(ok(r[k]["covariant"], r["H"], 1e-4) for r in D for k in ("axis", "plane"))
    yield "plain law: plane/axis inertia 2.39 to 2.68", [round(r["plane"]["plain"] / r["axis"]["plain"], 2) for r in D] == [2.39, 2.53, 2.63, 2.68]
    mean = [3 / (1 / r["axis"]["plain"] + 2 / r["plane"]["plain"]) / r["H"] for r in D]
    yield "plain law: even the direction-averaged inertia over rest energy varies, 3.3 to 4.3, so no single c fits", 3.29 < mean[0] < 3.30 and 4.29 < mean[-1] < 4.30
    F = load("medium_front_3")
    yield "signals: with finite speed less than 1e-5 of the pulse gets ahead of the limit, falling with the grid; the original law puts 7% there", F["bounded"]["ahead"][-1][1] < 1e-5 < load("medium_front_2")["bounded"]["ahead"][-1][1] < load("medium_front_1")["bounded"]["ahead"][-1][1] and F["plain"]["ahead"][-1][1] > .05
    B = [load("decay_" + k) for k in ("nine", "twelve", "sixteen", "twenty")]
    yield "decay barriers 0.48%, 2.2%, 4.1%, 5.2% of the rest energy; actions 85, 565, 1577, 2987", [round(100 * b["barrier"] / b["ring"]["H"], 1) for b in B] == [.5, 2.2, 4.1, 5.2] and [round(b["action"]) for b in B] == [85, 565, 1577, 2987] and all(b["reaches_equal_energy"] for b in B)
    H = [r["H"] / r["n"] for r in D]
    yield "rest energy per turn changes by less than 8% from 9 to 20 turns", max(H) / min(H) < 1.08
    S = load("search")
    c = S["calibration"]["threshold"]["5"]
    yield "five sigma needs a gain of 30.1 at a fixed frequency and 37.1 after the scan", abs(c["local"] - 30.13) < .01 and abs(c["scanned"] - 37.15) < .05
    yield "calibration: simulated tails agree with the formulas, local and after the scan", all(abs(a - b) < .012 for a, b in S["calibration"]["local"].values()) and all(abs(a - b) < .05 for a, b in S["calibration"]["scan"].values())
    e = {(r["range"], r["degree"], r["amplitude"]): r for r in S["events_for_five_sigma"]}
    yield "a 1% wave needs 0.9 million events over 2 to 120 GeV and 21 million over 1 to 4.4 GeV", abs(e["2 to 120 GeV", 7, .01]["scanned5"] / 9.25e5 - 1) < .01 and abs(e["1 to 4.4 GeV", 5, .01]["scanned5"] / 2.13e7 - 1) < .01
    size = lambda k, n: np.sqrt(2 * (c["scanned"] - 2) / (n * e[k]["kept"]))
    yield "smallest wave that reaches five sigma: 6.5% with 21,930 events over 2 to 120 GeV", abs(size(("2 to 120 GeV", 7, .01), 21930) - .065) < .0005
    yield "injected wave is recovered: gain 25.6 found, 24.8 expected", abs(S["injection"]["mean_q"] / S["injection"]["expected_q"] - 1) < .04
    yield "no wave but a background shape wrong by 1%: false five sigma in 71% of samples of a million events", abs(S["wrong_background"][1]["false_five_sigma"] - .714) < .01
    L = S["lines"]
    yield "threshold levels: a nine-turn ring needs resolution 9e-5 of the excitation energy to separate two, one turn 2%", abs(L["nine_1p_box"]["resolution_for"]["two"] / 8.77e-5 - 1) < .01 and abs(L["one_1p_box"]["resolution_for"]["two"] / .0233 - 1) < .01


def main():
    out = []
    for c, files in FROZEN.items():
        p = subprocess.run(["git", "diff", "--quiet", c, "--"] + [f"first_principles/{f}" for f in files], cwd=ROOT)
        out.append((p.returncode == 0, f"frozen files and earlier studies unchanged since {c[:8]}"))
    good = all(hashlib.sha256((HERE / n).read_bytes()).hexdigest() == h for f in ("FREEZE.sha256", "FREEZE2.sha256") for h, n in (x.split() for x in (HERE / f).read_text().splitlines()))
    out.append((good, "hashes of both freezes match"))
    lean = os.environ.get("LEAN") or shutil.which("lean")
    if lean:
        p = subprocess.run([lean, str(HERE / "formal/Relativistic.lean")], capture_output=True, text=True)
        t = p.stdout + p.stderr
        out.append((p.returncode == 0 and "error" not in t and "sorry" not in t and t.count("Quot.sound]") == 20 and t.count("does not depend on any axioms") == 1, "Lean accepts 21 theorems, no sorry, standard axioms only"))
    else:
        out.append((None, "Lean check skipped: set LEAN to a Lean 4.23.0 binary"))
    with ProcessPoolExecutor(4) as ex:
        for j, ok in ex.map(again, JOBS):
            out.append((bool(ok), f"{j} regenerates"))
    out += [(bool(ok), n) for n, ok in claims()]
    text = "\n".join(f"{'PASS' if ok else 'SKIP' if ok is None else 'FAIL'}  {n}" for ok, n in out)
    print(text)
    if "--report" in sys.argv:
        (HERE / "CHECK.md").write_text(f"# Receipt\n\nWritten by `python check.py --report`. PASS means that the statement on the line is true. Lines that say FAILED record a prediction that failed.\n\n```\n{text}\n```\n")
    return any(ok is False for ok, _ in out)


if __name__ == "__main__":
    sys.exit(main())
