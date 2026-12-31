"""How a resting ring can decay, and its inertia under three readings (DERIVATION.md, Sections 4 and 7).

decay N   the ring of N turns at m0^2 = 0.3625 loses norm at fixed winding: energy H(M) = F + m0^2 M along the family of constrained minima, the top of the barrier, and the
          Euclidean action 2 int sqrt(G (H - H_ring)) dM, G = int |dU/dM|^2, of that path. It bounds the true barrier and the least action from above.
inertia   plain law 2 int |d_i psi|^2, covariant parent 4 (D_ij - G_ij), and the rest energy H, for several rings.
python decay.py JOB   writes results/decay_JOB.json"""
import json
import sys
from pathlib import Path

import numpy as np

from medium import MediumRing

HERE = Path(__file__).parent
M0 = .3625


def decay(n, M, R0, low, points=22):
    s = MediumRing(0., n=n, R0=R0, h=.6)
    u = (np.exp(-((s.R - s.R0) ** 2 + s.Z ** 2) / 10) * np.sqrt(s.R)).ravel()
    s.rest(-M0, M, u, tol=1e-7)
    Mr, rows, fields = s.M, [], []
    for m in np.linspace(Mr, low * Mr, points):
        from closure import descend
        s.v, o = descend(s.v, m, lambda x: s.slope(x, False), s.slope, s.P, s.dot, 1500, 1e-7)
        fields.append(s.v.copy())
        rows.append(dict(M=float(m), H=o["E"] + M0 * m, slope=o["nu"] + M0, residual=o["res"], radius=float(1 / (s.v ** 2 / s.r).sum() * (s.v ** 2).sum()), peak=float((s.v ** 2 / s.r).max())))
    m, H = np.array([r["M"] for r in rows]), np.array([r["H"] for r in rows])
    G = np.array([s.dot(a - b, a - b) for a, b in zip(fields[1:], fields[:-1])]) / np.diff(m) ** 2
    V = np.maximum(H - H[0], 0)
    end = next((i for i in range(1, len(H)) if H[i] < H[0] and i > np.argmax(H)), len(H))
    act = 2 * sum(np.sqrt(G[i] * (V[i] + V[i + 1]) / 2) * abs(m[i + 1] - m[i]) for i in range(end - 1))
    j = int(np.argmax(H))
    return dict(n=n, m0sq=M0, ring=dict(M=float(m[0]), H=float(H[0])), top=dict(M=float(m[j]), H=float(H[j])), barrier=float(H[j] - H[0]), action=float(act), reaches_equal_energy=bool(end < len(H)), path=rows, metric=G.tolist())


def inertia():
    out = []
    for n, M, R0 in ((9, 8114., 16.8), (12, 11000., 22.), (16, 14800., 29.), (20, 18700., 36.)):
        s = MediumRing(0., n=n, R0=R0, h=.55)
        s.rest(-M0, M)
        out.append(dict(n=n, M=s.M, nu=s.o["nu"], residual=s.o["res"], **s.inertia(-M0)))
    return out


JOBS = dict(nine=lambda: decay(9, 8114., 16.8, .3), twelve=lambda: decay(12, 11000., 22., .3), sixteen=lambda: decay(16, 16791., 29., .3), twenty=lambda: decay(20, 21632., 36., .3), inertia=inertia)

if __name__ == "__main__":
    for j in sys.argv[1:]:
        o = JOBS[j]()
        (HERE / "results" / f"decay_{j}.json").write_text(json.dumps(o, indent=1) + "\n")
        if j == "inertia":
            [print(r["n"], round(r["M"], 1), "H %.3f" % r["H"], *["%s plain %.2f covariant/H %.6f" % (k, r[k]["plain"], r[k]["covariant"] / r["H"]) for k in ("axis", "plane")], "ratio %.3f" % (r["plane"]["plain"] / r["axis"]["plain"])) for r in o]
        else:
            print({k: v for k, v in o.items() if k not in ("path", "metric")}, [(round(r["M"]), round(r["H"], 2), round(r["slope"], 4), round(r["radius"], 1), round(r["peak"], 2), "%.0e" % r["residual"]) for r in o["path"]])
