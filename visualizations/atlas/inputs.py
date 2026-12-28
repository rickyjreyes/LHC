"""Read-only access to archived analysis artifacts, pinned by commit and SHA256.

Nothing here writes to either analysis repository. Files are read with
`git show <commit>:<path>` from a local clone when one is available and are
otherwise downloaded from raw.githubusercontent.com at the same commit. A file
whose SHA256 differs from inputs.lock.json is refused.

    ATLAS_LHC  path of the LHC clone      (default: this repository)
    ATLAS_CMS  path of the wct-cms clone  (default: ../../wct-cms, then download)
"""
import csv
import hashlib
import io
import json
import os
import subprocess
import urllib.request
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
CACHE = ROOT / ".cache"
LOCK = ROOT / "inputs.lock.json"

LHC = "rickyjreyes/LHC"
CMS = "rickyjreyes/wct-cms"
CLONES = {
    LHC: Path(os.environ.get("ATLAS_LHC", ROOT.parent)),
    CMS: Path(os.environ.get("ATLAS_CMS", ROOT.parents[1] / "wct-cms")),
}
# Commits are full object names so that a later branch update changes nothing.
MAIN_LHC = "5fc36d638e0ba1b03e236d6a11547b29966bbe8b"
MAIN_CMS = "3746267c1b380d698a6667b6e52c210b313573cd"
PR12 = "40070003a8cd1a5fc7689cf96bf47b0c3ec39938"
PR13 = "c7399efc64dd6e322ac984b6bdfe911dcd5f96bd"
PR18 = "43397710bcc4bdda034d08c40dbbd8f7dde46eaf"
PR19 = "8cd4b48b7789133529f4537dbcda0986d91f6017"

_K = "lhcb_wct_analysis_kit/"
_A = "audit/2026-09-06/"
FILES = {
    # LHCb, main
    "lhcb_bins": (LHC, MAIN_LHC, _K + "outputs_sideband_subtracted/sideband_subtracted_bins.csv"),
    "lhcb_summary": (LHC, MAIN_LHC, _K + "outputs_sideband_subtracted/sideband_subtracted_summary.json"),
    "lhcb_veto": (LHC, MAIN_LHC, _K + "outputs_wct_veto_covariance/veto_covariance_scan_summary.csv"),
    "lhcb_locked": (LHC, MAIN_LHC, _K + "CMS_TO_LHCB_FIXED_FREQUENCY_RESULT_2026-08-31.md"),
    "lhcb_crossrun": (LHC, MAIN_LHC, _K + "CMS_FIXED_K_CROSSRUN_BACKGROUND_RESULT_2026-08-31.md"),
    # LHCb, open pull requests
    "pr12_results": (LHC, PR12, "transfer/results.json"),
    "pr12_readme": (LHC, PR12, "transfer/README.md"),
    "pr13_diagnostics": (LHC, PR13, "transfer/discrimination/diagnostics.json"),
    # CMS, main
    "g2_record": (CMS, MAIN_CMS, "docs/CMS_RUN2016G_FILE2_PHASE_LOCK_RESULT_2026-08-31.json"),
    "cms_readme": (CMS, MAIN_CMS, "README.md"),
    "h1_scan": (CMS, MAIN_CMS, _A + "baseline/H1/omega_scan.csv"),
    "g2_locked": (CMS, MAIN_CMS, _A + "baseline/G2_locked/summary.json"),
    "cms_backgrounds": (CMS, MAIN_CMS, _A + "attacks/backgrounds.csv"),
    "cms_windows": (CMS, MAIN_CMS, _A + "attacks/binning_windows.csv"),
    "cms_certificate": (CMS, MAIN_CMS, _A + "certificate/summary.json"),
    # CMS, open pull requests
    "pr18_projection": (CMS, PR18, "experiments/identifiability/projection.csv"),
    "pr18_scores": (CMS, PR18, "experiments/identifiability/scores.csv"),
    "pr18_blind": (CMS, PR18, "experiments/identifiability/blind.csv"),
    "pr18_truth": (CMS, PR18, "experiments/identifiability/truth.csv"),
    "pr18_tails": (CMS, PR18, "experiments/identifiability/tails.csv"),
    "pr18_recovery": (CMS, PR18, "experiments/identifiability/recovery.csv"),
    "pr19_templates": (CMS, PR19, "experiments/detector/templates.csv"),
    "pr19_migration": (CMS, PR19, "experiments/detector/migration.csv"),
    "pr19_components": (CMS, PR19, "experiments/detector/components.csv"),
    "pr19_bounds": (CMS, PR19, "experiments/detector/bounds.csv"),
    "pr19_joint": (CMS, PR19, "experiments/detector/joint.csv"),
    "pr19_trigger": (CMS, PR19, "experiments/detector/trigger.csv"),
}
for _f in ("H1", "H2", "G1", "G2"):
    FILES[_f + "_spectrum"] = (CMS, MAIN_CMS, _A + f"baseline/{_f}/spectrum.csv")
    FILES[_f + "_summary"] = (CMS, MAIN_CMS, _A + f"baseline/{_f}/summary.json")
    FILES[_f + "_masses"] = (CMS, MAIN_CMS, _A + f"baseline/{_f}_masses.npz")


def _fetch(repo, commit, path):
    clone = CLONES[repo]
    if (clone / ".git").exists():
        got = subprocess.run(["git", "-C", str(clone), "show", f"{commit}:{path}"],
                             capture_output=True)
        if got.returncode == 0:
            return got.stdout
    url = f"https://raw.githubusercontent.com/{repo}/{commit}/{path}"
    with urllib.request.urlopen(url, timeout=120) as r:
        return r.read()


def raw(key):
    repo, commit, path = FILES[key]
    lock = json.loads(LOCK.read_text()) if LOCK.exists() else {}
    want = lock.get(key, {}).get("sha256")
    cached = CACHE / commit[:12] / path
    data = cached.read_bytes() if cached.exists() else _fetch(repo, commit, path)
    got = hashlib.sha256(data).hexdigest()
    if want and got != want:
        raise ValueError(f"{key}: SHA256 {got} differs from the locked {want}")
    if not cached.exists():
        cached.parent.mkdir(parents=True, exist_ok=True)
        cached.write_bytes(data)
    return data


def write_lock():
    """Maintainer step. Records the digest of every pinned input once."""
    out = {}
    for key, (repo, commit, path) in FILES.items():
        data = raw(key)
        out[key] = dict(repo=repo, commit=commit, path=path, bytes=len(data),
                        sha256=hashlib.sha256(data).hexdigest())
    LOCK.write_text(json.dumps(out, indent=1) + "\n")


def table(key):
    """CSV as a structured array of floats and strings."""
    return np.genfromtxt(io.StringIO(raw(key).decode()), delimiter=",", names=True,
                         dtype=None, encoding="utf-8")


def rows(key):
    return list(csv.DictReader(io.StringIO(raw(key).decode())))


def obj(key):
    return json.loads(raw(key))


def text(key):
    return raw(key).decode()


def masses(label):
    with np.load(io.BytesIO(raw(label + "_masses"))) as z:
        return z["masses"]


if __name__ == "__main__":
    write_lock()
    print(f"{len(FILES)} inputs locked in {LOCK}")
