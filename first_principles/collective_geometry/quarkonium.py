"""Level ratios of heavy quarkonia from potentials published around 1980, with nothing adjusted.

    python quarkonium.py        writes data/quarkonium.json. Reads no measured mass.

Same logic as the molecular test: an independently fixed interaction gives level ratios, hence log
frequencies k = 2 pi / ln(M'/M), for systems that were not used to fix it. Parameters: Eichten and
Quigg, hep-ph/9402210, Eqs. (2.2)-(2.8), quoting Martin, Quigg-Rosner and the Cornell group.
"""
import json
from pathlib import Path

import numpy as np
from scipy.linalg import eigh_tridiagonal

HERE = Path(__file__).resolve().parent
POTENTIAL = {
    "power law": (lambda r: -8.064 + 6.898 * r ** .1, dict(c=1.8, b=5.174)),
    "logarithm": (lambda r: -.6635 + .733 * np.log(r), dict(c=1.5, b=4.906)),
    "Coulomb plus linear": (lambda r: -.52 / r + r / 2.34 ** 2, dict(c=1.84, b=5.18)),
}
# Centres of the 1S levels in the paper's Table I. They fix one additive constant per quark flavour, as the
# paper does with the J/psi and Upsilon. The b-c entry is then a check, not an input.
TABLE = {"power law": (3.067, 6.301, 9.446), "logarithm": (3.067, 6.317, 9.444), "Coulomb plus linear": (3.067, 6.321, 9.441)}
# Pairs whose upper or lower member was found after these parameters were published.
PAIRS = {
    "Bc(2S)/Bc": ("bc", (0, 2), (0, 1)), "eta_c(2S)/eta_c": ("cc", (0, 2), (0, 1)), "eta_b(2S)/eta_b": ("bb", (0, 2), (0, 1)),
    "h_b(1P)/eta_b": ("bb", (1, 1), (0, 1)), "h_b(2P)/h_b(1P)": ("bb", (1, 2), (1, 1)), "chi_b1(3P)/chi_b1(1P)": ("bb", (1, 3), (1, 1)),
    "h_c(1P)/eta_c": ("cc", (1, 1), (0, 1)), "Upsilon2(1D)/Upsilon": ("bb", (2, 1), (0, 1)),
}


def masses(V, m1, m2, l, n=4, R=30.0, N=6000):
    """M = m1 + m2 + E for the lowest n states of angular momentum l. Lengths in 1/GeV."""
    mu = m1 * m2 / (m1 + m2)
    h = R / (N + 1)
    r = h * np.arange(1, N + 1)
    d = (2 / h ** 2 + l * (l + 1) / r ** 2) / (2 * mu) + V(r)
    e = np.full(N - 1, -1 / h ** 2 / (2 * mu))
    return m1 + m2 + eigh_tridiagonal(d, e, select="i", select_range=(0, n - 1), eigvals_only=True)


if __name__ == "__main__":
    out = dict(levels={}, ln_ratio={})
    for name, (V, m) in POTENTIAL.items():
        lv = {q: [masses(V, m[q[0]], m[q[1]], l).tolist() for l in (0, 1, 2)] for q in ("cc", "bc", "bb")}
        own = [lv[q][0][0] for q in ("cc", "bc", "bb")]
        c, b = TABLE[name][0] - own[0], TABLE[name][2] - own[2]
        shift = dict(cc=c, bb=b, bc=(b + c) / 2)
        coarse = masses(V, m["b"], m["b"], 0, N=3000)
        assert abs(coarse[0] / own[2] - 1) < 1e-5
        lv = {q: (np.array(v) + shift[q]).tolist() for q, v in lv.items()}
        print(name, "b-c 1S level %.3f, paper %.3f" % (lv["bc"][0][0], TABLE[name][1]))
        out["levels"][name] = lv
        out["ln_ratio"][name] = {p: float(np.log(lv[q][a[0]][a[1] - 1] / lv[q][b[0]][b[1] - 1])) for p, (q, a, b) in PAIRS.items()}
        print(name, "1S,2S:", {q: np.round(v[0][:2], 3).tolist() for q, v in lv.items()})
    print("%-24s" % "pair", *("%20s" % n for n in POTENTIAL))
    for p in PAIRS:
        print("%-24s" % p, *("%20.5f" % out["ln_ratio"][n][p] for n in POTENTIAL))
    (HERE / "data/quarkonium.json").write_text(json.dumps(out, indent=1) + "\n")
