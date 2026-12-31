"""Second, improved blind test of the threshold spacing for rings (ADDENDUM.md). The first one, N3, failed as frozen.

The far density of a ring with n turns vanishes like sin^(2n) on its axis. In a sector K the shell waves are sin^m times polynomials, m = |n+K| and |n-K|.
The Gram determinant with the extra weight sin^(2n) is a ratio of norms of monic Gegenbauer polynomials, so this factor is known exactly.
What is left is of relative order 1/l and is removed by a straight line in 1/l through the cut-offs 22 and 26.
python shell.py JOB   writes results/threshold_JOB.json;   python shell.py   prints the comparison
"""
import json
import sys
from pathlib import Path

import numpy as np
from scipy.special import gammaln

HERE = Path(__file__).parent


def norm(k, mu):
    """ln of the squared norm of the monic polynomial of degree k for the weight (1-x^2)^mu."""
    a = mu + .5
    return np.log(np.pi) + (1 - 2 * a - 2 * k) * np.log(2) + gammaln(k + 1) + gammaln(k + 2 * a) - np.log(k + a) - 2 * gammaln(k + a)


def spacing(o):
    """cut-off -> (frozen N3 estimate, estimate with the axis factor)."""
    ld, n, K, out = {a[0]: a[3] for a in o["dets"]}, o["n"], o["K"], {}
    for t in sorted(ld):
        ms = (abs(n + K), abs(n - K))
        if t - 2 in ld and t + 2 in ld and t - 2 >= max(ms):
            d, p = ld[t + 2] - 2 * ld[t] + ld[t - 2], 3 * np.log((t + 2.5) / (t + .5))
            axis = sum(norm(t + 2 - m, m + n) - norm(t + 2 - m, m) - norm(t - m, m + n) + norm(t - m, m) for m in ms)
            out[t] = (float(np.exp(-d - p)), float(np.exp(-d - p + axis)))
    return out


def limit(o, a=22, b=26):
    s = spacing(o)
    a, b = (t if t in s else t + 1 for t in (a, b))
    x, y = np.log(s[a][1]), np.log(s[b][1])
    return float(np.exp((b * y - a * x) / (b - a)))


def job(n, nu, M, R0, K, sigma, **k):
    from threshold import ring
    return ring(K, sigma, top=28, n=n, nu=nu, M=M, R0=R0, **k)


JOBS = dict(one_1p=lambda: job(1, -.28, 1400., 4., 1, 1, outer=66., Z=66.), one_0m=lambda: job(1, -.28, 1400., 4., 0, -1, outer=66., Z=66.),
            two_1p=lambda: job(2, -.319, 8000., 9., 1, 1, outer=64., Z=66.), nine_2p=lambda: job(9, -.3625, 8114., 17.1, 2, 1, outer=62., Z=72.))

if __name__ == "__main__":
    for j in sys.argv[1:]:
        (HERE / "results" / f"threshold_{j}.json").write_text(json.dumps(JOBS[j](), indent=1) + "\n")
    if not sys.argv[1:]:
        for f in ("ring_1p", "ring_0m", *JOBS):
            p = HERE / "results" / f"threshold_{f}.json"
            if p.exists():
                o = json.loads(p.read_text())
                s = spacing(o)
                print(f, "nu %.4f M %.1f" % (o["nu"], o["M"]), "expected %.3f" % o["ratio"], "limit %.3f" % limit(o), "difference %.2f%%" % (100 * (limit(o) / o["ratio"] - 1)), {t: [round(x, 2) for x in v] for t, v in s.items() if t >= 20})
