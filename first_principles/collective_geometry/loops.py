"""What the rest-energy operator fixes for any closed loop, and what it leaves open.

    python loops.py             writes results/loops.json (about 40 s)

H = -d^2/ds^2 + alpha kappa^2 + beta tau^2 on a closed loop; masses go as sqrt(lambda). The manuscript's
equal frame weights give alpha = beta = 2/3. Nothing here is compared with a measured frequency
except in `freedom`, which counts how often a match would happen by chance.
"""
import json
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np
from scipy.linalg import eigh, eigvalsh
from scipy.optimize import minimize

HERE = Path(__file__).resolve().parent
N = 1024
S = 2 * np.pi * np.arange(N) / N
RECORDED = dict(cms_m=7.025820, lhcb_q2=3.512910)


def planar(p, turns):
    """Tangent angle turns*s + Fourier series, so the curvature is band limited and cannot hide a spike."""
    h = len(p) // 2
    m = np.arange(1, h + 1)[:, None]
    a, b = p[:h], p[h:]
    return (turns * S + a @ np.sin(m * S) + b @ np.cos(m * S),
            turns + (a * m[:, 0]) @ np.cos(m * S) - (b * m[:, 0]) @ np.sin(m * S))


def levels(potential, M=64, keep=6, vectors=False):
    F = np.fft.fft(potential) / N
    q = np.arange(-M, M + 1)
    A = F[(q[:, None] - q) % N] + np.diag(q.astype(float) ** 2)
    A = (A + A.conj().T) / 2
    return np.linalg.eigh(A) if vectors else eigvalsh(A, subset_by_index=(0, keep - 1))


def extreme(job):
    """Largest first ratio lambda1/lambda0 over planar loops, with closure enforced by a growing penalty."""
    seed, turns, h, alpha = job
    p = np.random.default_rng(seed).normal(size=2 * h) * 1.2 / np.tile(np.arange(1, h + 1), 2)

    def f(p, mu):
        th, k = planar(p, turns)
        e = levels(alpha * k * k, 32, 2)
        return -e[1] / e[0] + mu * abs(np.exp(1j * th).mean()) ** 2
    for mu in (10, 300, 1e4):
        p = minimize(f, p, args=(mu,), method="BFGS", options=dict(maxiter=40)).x
    th, k = planar(p, turns)
    e = levels(alpha * k * k, 200, 3)
    return dict(alpha=alpha, turns=turns, harmonics=h, closure=float(abs(np.exp(1j * th).mean())),
                ratio=float(e[1] / e[0]), lowest=float(e[0]))


def space(seed):
    """A random closed curve in three dimensions with torsion. Returns levels for four polarizations."""
    rng = np.random.default_rng(seed)
    h = 3
    c = rng.normal(size=(h, 2, 3)) / np.arange(1, h + 1)[:, None, None] ** 1.5
    m = np.arange(1, h + 1)[:, None]
    a, b, j = [(m ** k * np.cos(m * S + k * np.pi / 2)).T @ c[:, 0] + (m ** k * np.sin(m * S + k * np.pi / 2)).T @ c[:, 1]
               for k in (1, 2, 3)]
    v = np.linalg.norm(a, axis=1)
    x = np.cross(a, b)
    n = np.linalg.norm(x, axis=1)
    kappa, tau = n / v ** 3, (x * j).sum(1) / np.maximum(n ** 2, 1e-300)
    out = {}
    for name, (al, be) in dict(equal=(2 / 3, 2 / 3), tangent=(1, 0), normal=(1, 1), binormal=(0, 1)).items():
        e = []
        for M in (48, 72):
            q = np.arange(-M, M + 1)
            T = [np.fft.fft(f)[(q[:, None] - q) % N] / N for f in (1 / v, (al * kappa ** 2 + be * tau ** 2) * v, v)]
            A = T[0] * np.outer(q, q) + T[1]
            e.append(eigh((A + A.conj().T) / 2, (T[2] + T[2].conj().T) / 2, eigvals_only=True, subset_by_index=(0, 4)))
        if np.max(np.abs(e[0] / e[1] - 1)) > 1e-3:
            return None                                          # not resolved: drop the whole loop
        out[name] = (e[1] * v.mean() ** 2).tolist()
    return out


def weighting():
    """Density weighting on one ellipse-like loop: exact for the level, wrong if the density is dropped."""
    p = np.array([0, .35, 0, 0, 0, 0, 0, 0])
    _, k = planar(p, 1)
    lam, C = levels(2 / 3 * k * k, 64, vectors=True)
    q = np.arange(-64, 65)
    psi = np.exp(1j * np.outer(S, q)) @ C[:, 0]
    d = np.exp(1j * np.outer(S, q)) @ (1j * q * C[:, 0])
    rho = np.abs(psi) ** 2
    full = np.mean(np.abs(d) ** 2 + 2 / 3 * k * k * rho) / rho.mean()
    return dict(level=float(lam[0]), density_weighted=float(full), unweighted=float(np.mean(2 / 3 * k * k)))


def collective():
    """Main peak of |S(k)|^2 for the levels of one circle, under different weights of the same levels."""
    n = np.arange(0, 6)
    lam = n ** 2 + 2 / 3
    g = np.where(n == 0, 1, 2)
    k = np.linspace(1.5, 12, 4201)
    out = {}
    for name, w in dict(equal=g * 1., inverse_level=g / lam, lowest_three=g * (n < 3), without_ground=g * (n > 0),
                        exponential=g * np.exp(-n)).items():
        w = w / w.sum()
        P = np.abs((w[:, None] * np.exp(1j * np.log(lam)[:, None] * k)).sum(0)) ** 2
        i = np.where((P[1:-1] > P[:-2]) & (P[1:-1] > P[2:]))[0] + 1
        out[name] = float(k[i[np.argmax(P[i])]])
    return out


def freedom():
    """How often some pair of the lowest eight circle levels matches a random k, at the recorded precision."""
    lam = np.arange(8) ** 2 + 2 / 3
    ks = np.array([2 * np.pi / np.log(lam[j] / lam[i]) for i in range(8) for j in range(i + 1, 8)])
    u = np.random.default_rng(1).uniform(2, 12, 20000)
    return dict(pairs=len(ks), **{f"within_{t}": float(np.mean(np.abs(ks[:, None] / u - 1).min(0) < t)) for t in (.002, .01, .03)},
                nearest_to_lhcb=float(ks[np.argmin(np.abs(ks - RECORDED["lhcb_q2"]))]))


if __name__ == "__main__":
    jobs = [(s, t, h, a) for a in (1 / 3, 1 / 2, 2 / 3, 1) for t in (0, 1) for h in (4, 7) for s in range(2)]
    with ProcessPoolExecutor(4) as ex:
        ext = list(ex.map(extreme, jobs))
        sp = [r for r in ex.map(space, range(400), chunksize=10) if r]
    out = dict(extreme=[r for r in ext if r["closure"] < 3e-3], space=sp, weighting=weighting(), collective=collective(),
               freedom=freedom())
    for a in (1 / 3, 1 / 2, 2 / 3, 1):
        r = [x["ratio"] for x in out["extreme"] if x["alpha"] == a]
        print(f"alpha {a:.3f}: circle {(1 + a) / a:.3f}, largest found {max(r):.3f} ({len(r)} loops)")
    print(len(sp), "resolved curves with torsion")
    for w in sp[0]:
        r = np.array([x[w][1] / x[w][0] for x in sp])
        print(f"{w:9s} lambda1/lambda0: min {r.min():.2f} median {np.median(r):.2f} max {r.max():.2f}")
    print(out["weighting"], out["collective"], out["freedom"], sep="\n")
    (HERE / "results").mkdir(exist_ok=True)
    (HERE / "results/loops.json").write_text(json.dumps(out) + "\n")
