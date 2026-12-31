"""N5 again in boxes that hold the waves. The recipe and the tolerance of shell.py are unchanged; only the box and the largest l differ (REPORT.md, Section 6).
In the frozen run the box held 86% (one turn) and 94% (two turns) of the l = 28 wave, and the odd sectors lacked cut-off 27.
Box rule: the wave of the largest l has at least 99.99% of its weight inside.   python shell_box.py JOB"""
import json
import sys

import numpy as np
from scipy.special import spherical_jn

from shell import HERE, limit, spacing
from threshold import Kernel, ring


def held(nu, l, Rb):
    K, r = Kernel(nu), (np.arange(30000) + .5) * .01
    f = spherical_jn(l, np.sqrt(K.q0) * r) ** 2 * np.exp(-2 * abs(np.sqrt(K.z).imag) * r)
    return float(f[r < Rb].sum() / f.sum())


CASES = dict(one_1p=(1, -.28, 1400., 4., 1, 1, 28, 96.), one_0m=(1, -.28, 1400., 4., 0, -1, 28, 96.), two_1p=(2, -.319, 8000., 9., 1, 1, 29, 90.), nine_2p=(9, -.3625, 8114., 17.1, 2, 1, 33, 108.), nine_1p=(9, -.3625, 8114., 17.1, 1, 1, 34, 108.))

if __name__ == "__main__":
    for j in sys.argv[1:]:
        n, nu, M, R0, K, sigma, top, box = CASES[j]
        o = ring(K, sigma, top=top, n=n, nu=nu, M=M, R0=R0, outer=box - R0, Z=box, h=.65 if n == 9 else .6)
        o["held"] = held(nu, top, box)
        (HERE / "results" / f"threshold_{j}_box.json").write_text(json.dumps(o, indent=1) + "\n")
        print(j, "held %.5f expected %.3f limit %.3f difference %.2f%%" % (o["held"], o["ratio"], limit(o), 100 * (limit(o) / o["ratio"] - 1)), {t: round(v[1], 3) for t, v in spacing(o).items() if t > 12})
