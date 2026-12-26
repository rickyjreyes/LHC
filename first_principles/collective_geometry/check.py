"""Regenerate the results and compare. python check.py [--report]. Needs numpy, scipy and the CMS inputs."""
import hashlib
import json
import subprocess
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
FREEZE, OPENED = "ccf300d4fce1dfe9076b7c46042da669716b210b", "28fc60bbecb585070f1115605d79d197ac18fba5"
RUN = {"loops.py": "loops", "retrospective.py": "retrospective", "sqrt6.py": "sqrt6", "after.py": "after", "validate.py results": "validation"}


def close(a, b, tol):
    if isinstance(a, dict):
        return isinstance(b, dict) and a.keys() == b.keys() and all(close(a[k], b[k], tol) for k in a)
    if isinstance(a, list):
        return len(a) == len(b) and all(close(x, y, tol) for x, y in zip(a, b))
    if isinstance(a, (int, float)) and not isinstance(a, bool):
        return bool(np.isclose(a, b, rtol=tol, atol=tol))
    return a == b


def git(*a):
    return subprocess.run(["git", *a], cwd=HERE, capture_output=True).stdout


def main():
    rows = []
    for line in (HERE / "FREEZE.sha256").read_text().splitlines():
        h, f = line.split()
        rows.append((f"{f} is the frozen file", hashlib.sha256((HERE / f).read_bytes()).hexdigest() == h
                     and hashlib.sha256(git("show", f"{FREEZE}:./{f}")).hexdigest() == h))
    seen = git("ls-tree", "-r", "--name-only", FREEZE, ".").decode()
    rows.append(("no validation value is in the freeze commit", "validation.json" not in seen))
    for f in ("data/validation.json", "results/validation.json"):
        rows.append((f"{f} is unchanged since it was opened", git("show", f"{OPENED}:./{f}") == (HERE / f).read_bytes()))
    old = {r: (HERE / f"results/{r}.json").read_bytes() for r in RUN.values()}
    q = (HERE / "data/quarkonium.json").read_bytes()
    jobs = {c: subprocess.Popen([sys.executable, *c.split()], cwd=HERE, stdout=subprocess.DEVNULL, stderr=subprocess.PIPE) for c in [*RUN, "quarkonium.py"]}
    for c, j in jobs.items():
        err = j.communicate()[1].decode()
        f = HERE / (f"results/{RUN[c]}.json" if c in RUN else "data/quarkonium.json")
        was = old[RUN[c]] if c in RUN else q
        ok = j.returncode == 0 and close(json.loads(f.read_text()), json.loads(was), 2e-3 if c in ("loops.py", "sqrt6.py") else 1e-5)
        f.write_bytes(was)
        rows.append((f"{c} regenerates", ok))
        if j.returncode:
            print(err[-800:])
    text = "\n".join(f"{'PASS' if ok else 'FAIL'}  {n}" for n, ok in rows) + f"\n\n{sum(ok for _, ok in rows)} of {len(rows)} checks pass"
    print(text)
    if "--report" in sys.argv:
        (HERE / "CHECK.md").write_text(f"# Receipt\n\nFreeze commit `{FREEZE}`. Written by `python check.py --report`.\n\n```\n{text}\n```\n")
    return not all(ok for _, ok in rows)


if __name__ == "__main__":
    sys.exit(main())
