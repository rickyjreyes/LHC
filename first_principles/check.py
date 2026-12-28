"""Regenerate the results and compare. python check.py [--report]

Needs numpy, scipy and the pinned inputs of ../visualizations. flavio is not
needed: its rates and the published values are stored in data/.
"""
import hashlib
import json
import subprocess
import sys
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np

import geometry
import opened
import published
import wells

HERE = Path(__file__).resolve().parent
FREEZE = "0a3926924e130dc9bd04e03cde4fc34969bac2b4"
JOBS = dict(P1=opened.p1, P2=opened.p2, P3=opened.p3)


def close(a, b, tol=1e-6):
    if isinstance(a, dict):
        return a.keys() == b.keys() and all(close(a[k], b[k], tol) for k in a)
    if isinstance(a, (list, tuple)):
        return len(a) == len(b) and all(close(x, y, tol) for x, y in zip(a, b))
    if isinstance(a, (int, float)):
        return bool(np.isclose(a, b, rtol=tol, atol=tol))
    return a == b


def plain(o):
    return json.loads(json.dumps(o))


def job(n):
    return n, close(plain(JOBS[n]()), json.loads((HERE / f"results/{n}.json").read_text()), 1e-4)


def main():
    rows = []
    for line in (HERE / "FREEZE.sha256").read_text().splitlines():
        h, f = line.split()
        blob = subprocess.run(["git", "show", f"{FREEZE}:first_principles/{f}"], cwd=HERE, capture_output=True).stdout
        rows.append((f"{f} is the frozen file", hashlib.sha256((HERE / f).read_bytes()).hexdigest() == h))
        rows.append((f"{f} is in the freeze commit", hashlib.sha256(blob).hexdigest() == h))
    seen = subprocess.run(["git", "ls-tree", "-r", "--name-only", FREEZE, "."], cwd=HERE, capture_output=True, text=True).stdout
    rows.append(("no result or published value is in the freeze commit", "published.csv" not in seen and "results/" not in seen))
    rows.append(("predictions regenerate", close(plain(geometry.predictions()), json.loads((HERE / "predictions.json").read_text()))))
    ell, c = wells.counts()
    a, rm = wells.run(ell, c["low"], c["signal"])[:2]
    rows.append((f"archived slope: {a:.12f}", abs(a - 1.2282873602374818) < 1e-9 and abs(rm - 0.17511381200126633) < 1e-9))
    old = (HERE / "results/published.json").read_text()
    published.results()
    new = (HERE / "results/published.json").read_text()
    (HERE / "results/published.json").write_text(old)
    rows.append(("P4, P5 and other channels regenerate", close(json.loads(new), json.loads(old), 1e-5)))
    with ProcessPoolExecutor(3) as ex:
        rows += [(f"{n} regenerates", ok) for n, ok in ex.map(job, JOBS)]
    text = "\n".join(f"{'PASS' if ok else 'FAIL'}  {n}" for n, ok in rows)
    text += f"\n\n{sum(ok for _, ok in rows)} of {len(rows)} checks pass"
    print(text)
    if "--report" in sys.argv:
        (HERE / "CHECK.md").write_text(f"# Receipt\n\nFreeze commit `{FREEZE}`. Written by `python check.py --report`.\n\n```\n{text}\n```\n")
    return not all(ok for _, ok in rows)


if __name__ == "__main__":
    sys.exit(main())
