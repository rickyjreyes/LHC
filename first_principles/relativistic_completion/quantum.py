"""Quantum numbers of a ring at rest and of its excitations, and the reactions they allow (DERIVATION.md, Section 8).

A ring psi = U(r,z) e^{i n phi} at rest, U real and even in z. Its orientation is the unit vector e along the axis. Two facts, checked on a grid below:
    parity      psi(-x)         = (-1)^n psi(x)          a constant phase, so it does nothing to an uncharged ring
    conjugation psi*(x)         = psi(R x), R = half turn about an axis in the plane: it reverses e
A quantum of mode l carries body angular momentum K = +l or -l and reflection parity sigma in z.
python quantum.py   writes results/quantum.json
"""
import json
from pathlib import Path

import numpy as np

HERE = Path(__file__).parent


def grid_check(n=9, seed=3):
    """Largest violation of the two identities for a random smooth U."""
    g = np.random.default_rng(seed)
    r, z, f = g.uniform(5, 25, 4000), g.uniform(-8, 8, 4000), g.uniform(-np.pi, np.pi, 4000)
    U = lambda r, z: np.exp(-(r - 17) ** 2 / 9 - z ** 2 / 7) * (1 + .3 * np.cos(r) * z * z)
    psi = lambda r, f, z: U(r, z) * np.exp(1j * n * f)
    return float(np.abs(psi(r, f + np.pi, -z) - (-1) ** n * psi(r, f, z)).max()), float(np.abs(psi(r, f, z).conj() - psi(r, -f, -z)).max())


def name(J, P, C): return f"{J}{'+' if P > 0 else '-'}{'+' if C > 0 else '-'}"


def band(K, parity, zetas, top=4):
    """States J >= |K|. zeta: sign of the body state under conjugation with the half turn, so C = (-1)^J zeta. For K != 0 both signs occur."""
    return [name(J, parity, (-1) ** J * z) for J in range(abs(K), top + 1) for z in zetas]


def one(l, sigma, kind=None, top=4):
    """One quantum. l = 0 waves are of amplitude or of phase type; others mix the two."""
    if l == 0:
        return band(0, sigma, [sigma if kind == "amplitude" else -sigma], top)
    return band(l, (-1) ** l * sigma, [1, -1], top)


def two(a, b, top=4):
    """Two different quanta a = (l, sigma), b = (l', sigma')."""
    (l, s), (m, t) = a, b
    out = []
    for K in {l + m, abs(l - m)}:
        out += band(K, (-1) ** (l + m) * s * t, [1, -1], top)
    return sorted(set(out))


def photon(x): return x == "1--"
def dipole(x): return x in ("1--",)                                          # electric dipole step to the 0++ ground state


def two_photons(x):
    """Two real photons, or two gluons in a colour singlet: C = +, never J = 1, odd J only with P = + (Landau, Yang)."""
    J, P, C = int(x[0]), x[1], x[2]
    return C == "+" and J != 1 and (J % 2 == 0 or P == "+")


def table():
    rows = [("ring, no quantum", band(0, 1, [1]), "thin and thick"),
            ("phase wave, l = 0, odd in z", one(0, -1, "phase"), "charge moves along the axis"),
            ("amplitude wave, l = 0, even in z", one(0, 1, "amplitude"), "breathing"),
            ("wave along the ring, l = 1", one(1, 1), "charge moves across the ring"),
            ("bending in the plane, l = 2", one(2, 1), ""), ("bending in the plane, l = 3", one(3, 1), ""),
            ("bending out of the plane, l = 2", one(2, -1), "first of the sqrt 6 pair"), ("bending out of the plane, l = 3", one(3, -1), "second of the sqrt 6 pair"),
            ("out of plane l = 2 and l = 3 together", two((2, -1), (3, -1)), "energy w2 + w3"), ("in plane l = 2 and out of plane l = 2 together", two((2, 1), (2, -1)), "")]
    return [dict(state=a, JPC=b, note=c, single_photon=[x for x in b if photon(x)], two_photon=[x for x in b if two_photons(x)]) for a, b, c in rows]


def ladder(top=7):
    """Parameter-free numbers of the thin ring at rest: w_l = l sqrt(l^2-1) in units of w_2/sqrt(12)."""
    w = {l: l * np.sqrt(l * l - 1) for l in range(2, top + 1)}
    pair = [w[l] + w[l + 1] for l in range(2, top)]
    return dict(single=[w[l] / w[2] for l in w], pair=[p / pair[0] for p in pair], pair_spacing=(pair[2] - pair[1]) / (pair[1] - pair[0]), rotor=[J * (J + 1) / 2 for J in range(5)])


if __name__ == "__main__":
    o = dict(grid_check=grid_check(), table=table(), ladder=ladder())
    (HERE / "results").mkdir(exist_ok=True)
    (HERE / "results" / "quantum.json").write_text(json.dumps(o, indent=1) + "\n")
    print(o["grid_check"], o["ladder"])
    for r in o["table"]:
        print(r["state"], r["JPC"], "| photon", r["single_photon"], "| two photons", r["two_photon"])
