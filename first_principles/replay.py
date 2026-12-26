"""Run the unchanged archive stages 20 to 22 in a temporary copy and compare
their numbers with the archived ones. Needs pandas. Writes results/replay.json."""
import csv
import json
import shutil
import subprocess
import sys
import tempfile
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

HERE = Path(__file__).resolve().parent
KIT = HERE.parent / "lhcb_wct_analysis_kit"
STAGES = {"20_koide_proof.py": ["outputs_wct_well_proof/koide_geometry_proof_by_region.csv"],
          "21_cross_region_scaling_phase_test.py": ["outputs_wct_cross_region_scaling/cross_region_top_pairs.csv"],
          "22_cross_regional_stability_test.py": ["outputs_wct_cross_region_stability/stability_table.csv"]}


def compare(a, b):
    """Largest relative difference among numeric cells, by column type."""
    A, B = (list(csv.DictReader(open(p))) for p in (a, b))
    if "i_A" in A[0]:                                # tied rows come in either order
        A, B = (sorted(t, key=lambda r: (int(r["i_A"]), int(r["i_B"]))) for t in (A, B))
    fixed = drawn = 0.0
    assert len(A) == len(B)
    for r, s in zip(A, B):
        for k in r:
            try:
                x, y = float(r[k]), float(s[k])
            except ValueError:
                assert r[k] == s[k], (k, r[k], s[k])
                continue
            d = abs(x - y) / max(abs(x), 1e-3)
            if "p_" in k:
                drawn = max(drawn, abs(x - y))
            else:
                fixed = max(fixed, d)
    return dict(rows=len(A), largest_relative_difference=fixed, largest_p_difference=drawn)


def main():
    with tempfile.TemporaryDirectory() as t:
        kit = Path(t) / "kit"
        shutil.copytree(KIT, kit, ignore=shutil.ignore_patterns("*.png", "R", "figures_r"))

        def run(s):
            subprocess.run([sys.executable, s], cwd=kit, check=True, capture_output=True)
            return s, {f: compare(KIT / f, kit / f) for f in STAGES[s]}
        with ThreadPoolExecutor(3) as ex:
            out = dict(ex.map(run, STAGES))
        m = [json.loads((k / "outputs_wct_cross_region_scaling/cross_region_scaling_summary.json").read_text()) for k in (KIT, kit)]
        out["slope"] = [x["observed_map"]["scale_a"] for x in m]
        out["p_scale"] = [x["null_results"]["p_scale_rmse"] for x in m]
    (HERE / "results/replay.json").write_text(json.dumps(out, indent=1) + "\n")
    print(json.dumps(out, indent=1))


if __name__ == "__main__":
    main()
