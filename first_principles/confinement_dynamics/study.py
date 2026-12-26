"""Every number in the report. python study.py JOB [JOB ...] writes results/JOB.json; python study.py list names the jobs.
No measured particle property enters anywhere. A, b and the norm are examples from the allowed region, not fits."""
import json
import sys
import time
from pathlib import Path

import numpy as np

from closure import Box, Tube, Wound, bulk

HERE = Path(__file__).resolve().parent
A, b, TURN = 4., .1, 998.                      # reference couplings and norm per turn of phase
GRID = [.03, .06, .1, .15, .2, .3, .45, .6, .8, 1., 1.3, 1.6, 2.]


def bound():
    """Theorem 1: F >= M e_bulk for every field; Theorem 2: nothing binds above the threshold."""
    rng, worst = np.random.default_rng(0), {}
    for d, N, L in ((1, 512, 60.), (2, 96, 40.), (3, 40, 25.)):
        lo = np.inf
        for _ in range(60):
            a, c = 10 ** rng.uniform(-1, 1.3), 10 ** rng.uniform(-2.5, .5)
            B = Box(N, L, a, c, d)
            u = B.g(B.f(rng.normal(size=B.k2.shape) + 1j * rng.normal(size=B.k2.shape)) * np.exp(-((np.sqrt(B.k2) - rng.uniform(.2, 1.2)) / rng.uniform(.05, .6)) ** 2))
            u *= np.exp(-sum(x * x for x in B.X) / rng.uniform(10, 300)) * 10 ** rng.uniform(-1.5, 1) / np.abs(u).max()
            lo = min(lo, B.slope(u, False) / B.dot(u, u) - bulk(a, c)["e"])
        worst[str(d)] = float(lo)
    on = []
    for a in (.5, 1., 4., 10.):
        for f in (.6, .85, .95, 1.05, 1.2):
            g = bulk(a, f * bulk(a, 1)["threshold"])
            B = Box(1024, 400., a, f * g["threshold"], 1)
            best = np.inf
            for M, w in ((3, 20), (12, 30), (30, 40)):
                u, o = B.minimise(np.exp(-(B.X[0] / w) ** 2 + 1j * g["k"] * B.X[0]), M, 500, 1e-7)
                best = min(best, o["e"])
            on.append(dict(A=a, b_over_threshold=f, e_minus_spread=best - g["spread"], e_minus_bulk=best - g["e"]))
    return dict(smallest_margin_random_fields=worst, onset_1d=on)


def tube():
    out = []
    for a, c, ms in ((A, b, (900, TURN, 1150, 1317)), (1., .1, (509, 620, 733))):
        T = Tube(a, c)
        k = bulk(a, c)["k"]
        for m in ms:
            o, v = T.length(m, 7 if a < 2 else 9, 11 if a < 2 else 15)
            r = T.bend(v, o["nu"], o["q"])
            low = {str(l): min(float(np.linalg.eigvalsh(T.hessian(v, o["nu"], o["q"], p * k, l))[0]) for p in GRID) for l in range(4)}
            out.append(dict(A=a, b=c, turn=m, k_bulk=k, **o, **r, coefficient=2 * np.pi ** 2 * r["B"] / o["lam"], lowest=low))
    fine = []
    for h in (.3, .2, .15):
        T = Tube(A, b, h, 20.)
        o, v = T.length(TURN, 10, 12.5, 9)
        r = T.bend(v, o["nu"], o["q"])
        fine.append(dict(h=h, G=o["G"], lam=o["lam"], B=r["B"], overlap=r["overlap"]))
    return dict(tubes=out, grid=fine)


def _ring(a, c, m, n, lam, h=.3, pad=21, modes=(1, 2, 3, 4)):
    R0 = n * lam / (2 * np.pi) + .8
    s = Wound(n, a, c, R0 + pad, 18, h)
    o = s.minimise(s.ring(R0), m * n, 500)
    zero = s.lowest(0) if modes else None
    return s, dict(A=a, b=c, turn=m, n=n, h=h, **o, edge=s.edge(), R=s.mean(s.r), width_r=s.mean((s.r - s.mean(s.r)) ** 2) ** .5, width_z=s.mean(s.Z.ravel() ** 2) ** .5,
                   phase_gradient=s.mean(n / s.r), curvature=s.mean(1 / s.r), zero_modes=zero and [zero[0][0], zero[1][0]], real=zero and zero[0][1], imaginary=zero and zero[1][1],
                   modes={str(l): s.lowest(l, 3 if l == 1 else 2) for l in modes})


def rings(ns, a=A, c=b, m=TURN, lam=11.17, **k):
    return [_ring(a, c, m, n, lam, **k)[1] for n in ns]


def every(lo, hi):
    s, o = _ring(A, b, TURN, 12, 11.17, pad=16, modes=())
    return dict(ring=o, lowest={str(l): s.lowest(l, 1)[0] for l in range(lo, hi)})


def three(n, M, R0, pad, spacing, noise, workers, width=10., steps=400, tol=1e-6):
    """Put the wound state in an unconstrained 3D box, disturb it with random waves, and let it relax."""
    from scipy.ndimage import map_coordinates
    s = Wound(n, A, b, R0 + pad, pad, .3)
    o = s.minimise(s.ring(R0, width), M, 500)
    U = (s.v.real / np.sqrt(s.r)).reshape(s.Nr, s.Nz)
    L = 2 * (R0 + pad) * .92
    B = Box(int(np.ceil(L / spacing / 8) * 8), L, A, b, workers=workers)
    x, y, z = B.X
    r = np.hypot(x, y)
    u = map_coordinates(U, [r / s.h - .5, z / s.h + (s.Nz - 1) / 2], order=3) * np.exp(1j * n * np.arctan2(y, x))
    rng = np.random.default_rng(1)
    w = B.g(B.f(rng.normal(size=u.shape) + 1j * rng.normal(size=u.shape)) * np.exp(-((B.k2 - .5) / .8) ** 2)) * np.exp(-((r - s.mean(s.r)) ** 2 + z * z) / 40)
    u = u + w * noise * np.sqrt(M / B.dot(w, w))
    u *= np.sqrt(M / B.dot(u, u))
    J, ax = B.spin(u)
    log, k = [dict(step=0, e=B.slope(u, False) / M, spin=J, widths=ax)], 0
    while k < steps:
        u, q = B.minimise(u, M, 40, tol)
        k += q["steps"]
        J, ax = B.spin(u)
        log.append(dict(step=k, e=q["e"], res=q["res"], spin=J, widths=ax))
        if q["res"] < tol or q["steps"] == 0:
            break
    return dict(n=n, M=M, box=L, points=B.N, noise=noise, axisymmetric=o, log=log)


def plane():
    """Bending law E_n/n = G + C/n^2 + ...: C from the rings against C = 2 pi^2 B/lam0 from the straight tube.
    G is taken on the rings' own (x,z) grid, because an offset in G is multiplied by n^2."""
    import scipy.sparse as sp
    import scipy.sparse.linalg as sl
    from closure import descend
    load = lambda n: json.loads((HERE / f"results/{n}.json").read_text())
    tubes, h, N, out = load("tube")["tubes"], .3, 134, []
    x, e = (np.arange(N) - (N - 1) / 2) * h, np.ones(N)
    D, I = sp.diags([e[1:], -2 * e, e[1:]], [-1, 0, 1]) / h ** 2, sp.eye(N * N)
    L2 = sp.kron(D, sp.eye(N)) + sp.kron(sp.eye(N), D)
    dot = lambda p, q: float(p @ q) * h * h
    for a, c, m, files in ((A, b, TURN, ("rings_a", "rings_b", "rings_c")), (1., .1, 509., ("rings_other",))):
        t = next(z for z in tubes if z["A"] == a and z["turn"] == m)
        u, g, xs = np.exp(-(x[:, None] ** 2 + x[None] ** 2) / 8).ravel(), [], t["lam"] + np.linspace(-.15, .15, 5)
        for lam in xs:
            L = (L2 - (2 * np.pi / lam) ** 2 * I).tocsc()
            Q = L + I / (1 + a)
            lu = sl.splu(((1 + a / 2) * (Q @ Q) + .3 * I).tocsc())

            def slope(v, grad=True):
                r, l = v * v, L @ v
                w = 1 / (1 + r)
                E = float(((1 + a * w) * l * l + 2 * v * l + c / 2 * r * r).sum()) * h * h
                return (E, L @ ((1 + a * w) * l) + 2 * l - a * w * w * l * l * v + c * r * v) if grad else E
            u, o = descend(u, m / lam, lambda v: slope(v, False), slope, lu.solve, dot, 400, 1e-8)
            g.append(lam * o["E"])
        p = np.polyfit(xs - t["lam"], g, 2)
        G = float(np.polyval(p, -p[1] / 2 / p[0]))
        R = [r for f in files for r in load(f)]
        n, y = np.array([r["n"] for r in R], float), np.array([r["e"] * m for r in R]) - G
        k = min(3, len(n))
        fit = np.linalg.lstsq(np.stack([n ** -(2 * j) for j in range(1, k + 1)], 1), y, rcond=None)[0]
        out.append(dict(A=a, b=c, turn=m, G=G, n=n.tolist(), scaled=(y * n ** 2).tolist(), C_from_rings=float(fit[0]), C_from_tube=t["coefficient"]))
    return out


def compact(cases):
    """Small wound states. On every flow line the phase rate is n/r and the curvature is 1/r, so n = 1 satisfies the locking condition exactly."""
    out = []
    for n, M, R0, w, R1, k in cases:
        s = Wound(n, A, b, R1, R1, .4)
        o = s.minimise(s.ring(R0, w) * np.cos(k * s.Z), M, 700, 1e-7)
        out.append(dict(n=n, M=M, start=[R0, w, k], e=o["e"], res=o["res"], edge=s.edge(), radius=s.mean(s.r), phase=n * s.mean(1 / s.r), curvature=s.mean(1 / s.r),
                        modes={str(l): s.lowest(l, 4) for l in (1, 2, 3, 4)}))
    return out


def buckling():
    """Bending also moves norm and phase along the loop: f = P + B k^2/2 - D k^4/8 with D = grad B . (Hess e)^-1 . grad B.
    Predicted softest modes of Theorem 6 against the full second variation in rings_b."""
    T, d = Tube(A, b, .2, 22.), .01
    o, v = T.length(TURN, 10, 12.5, 9)
    e, B = {}, {}
    for i in (-1, 0, 1):
        for j in (-1, 0, 1):
            y, e[i, j], nu, _ = T.solve(o["mu"] * (1 + i * d), o["q"] * (1 + j * d), v)
            if i * j == 0:
                z = T.bend(y, nu, o["q"] * (1 + j * d))
                B[i, j] = z["B"]
                if i == j:
                    shift = z["shift"]
    x, y = o["mu"] * d, o["q"] * d
    m = (e[1, 1] + e[-1, -1] - e[1, -1] - e[-1, 1]) / 4 / x / y
    H = np.array([[(e[1, 0] + e[-1, 0] - 2 * e[0, 0]) / x ** 2, m], [m, (e[0, 1] + e[0, -1] - 2 * e[0, 0]) / y ** 2]])
    g = np.array([(B[1, 0] - B[-1, 0]) / 2 / x, (B[0, 1] - B[0, -1]) / 2 / y])
    D, B0 = float(g @ np.linalg.solve(H, g)), B[0, 0]
    out = []
    for r in json.loads((HERE / "results/rings_b.json").read_text()):
        R, l = r["R"], 2
        c = 2 * R ** 4 * shift
        out.append(dict(n=r["n"], out_of_plane=(B0 - D / 2 / R ** 2) * l * l * (l * l - 1) / c, in_plane=(B0 - 1.5 * D / R ** 2) * (l * l - 1) ** 2 / c, measured=r["modes"]["2"]))
    return dict(B=B0, D=D, critical_radius=(1.5 * D / B0) ** .5, critical_n=(1.5 * D / B0) ** .5 * 2 * np.pi / o["lam"], l2=out)


def rivals():
    """Lowest states found without a hole or with one turn, at the norm of the n = 12 ring."""
    out, M = [], 12 * TURN
    for n in (0, 1):
        s = Wound(n, A, b, 16, 36, .3)
        for asp in (1.5, 5.):
            w = (3 * M / (16 * np.pi * asp)) ** (1 / 3)
            u = np.exp(-((s.R / w) ** 2 + (s.Z / w / asp) ** 2) ** 2 + 1j * bulk(A, b)["k"] * s.Z) * (s.R / (s.R + .5)) ** n
            o = s.minimise(u, M, 300, 1e-6)
            out.append(dict(n=n, aspect=asp, **o, edge=s.edge(), R=s.mean(s.r), width_z=s.mean((s.Z.ravel() - s.mean(s.Z.ravel())) ** 2) ** .5))
    return out


def grid():
    """Same state on finer grids, against the spectral 3D box."""
    out = []
    for n, M, R0, R1, Z, w in ((1, 1200., 3, 24, 24, 6.), (12, 12 * TURN, 22.1, 36, 13.2, 10.)):
        e = []
        for h in (.4, .3, .2):
            s = Wound(n, A, b, R1, Z, h)
            e.append(s.minimise(s.ring(R0, w), M, 400, 1e-6)["e"])
        out.append(dict(n=n, M=M, h=[.4, .3, .2], e=e, limit=(e[2] * 9 - e[1] * 4) / 5))
    return out


def vibrations(ls):
    s, o = _ring(A, b, TURN, 12, 11.17, h=.33, pad=17, modes=())
    return {str(l): s.frequencies(l) for l in ls}


def loops():
    """Theorem 7 on random smooth closed space curves: lam1 - lam0 <= int(4 phi0'^2 + kappa^2 phi0^2)."""
    from scipy.linalg import eigh
    rng, N, out = np.random.default_rng(3), 256, []
    t, k = 2 * np.pi * np.arange(N) / N, np.fft.fftfreq(N, 1 / N)
    d = lambda f: np.fft.ifft(1j * k * np.fft.fft(f, axis=-1), axis=-1).real
    D = np.fft.ifft((1j * k)[:, None] * np.fft.fft(np.eye(N), axis=0), axis=0).real
    while len(out) < 500:
        m = rng.integers(1, 6)
        a = rng.normal(size=(3, m, 2)) / np.arange(1, m + 1)[None, :, None] ** rng.uniform(.5, 2.5)
        a[2] *= rng.choice([0, .3, 1])
        x = sum(a[:, j, :1] * np.cos((j + 1) * t) + a[:, j, 1:] * np.sin((j + 1) * t) for j in range(m))
        x1, x2, x3 = d(x), d(d(x)), d(d(d(x)))
        s, c = np.linalg.norm(x1, axis=0), np.cross(x1.T, x2.T).T
        q = (c * c).sum(0)
        if s.min() < .08 * s.max() or q.min() < 1e-3 * q.max():
            continue
        k2, V = q / s ** 6, q / s ** 6 + ((c * x3).sum(0) / q) ** 2
        if V.max() * (s.max() * 2 * np.pi / N) ** 2 > .3:
            continue                                                   # curvature not resolved by 256 points
        e, v = eigh(D.T @ np.diag(1 / s) @ D + np.diag(V * s), np.diag(s), subset_by_index=[0, 1])
        p = v[:, 0] / np.sqrt((v[:, 0] ** 2 * s).sum())
        out.append(((e[1] - e[0]) / (4 * d(p) ** 2 / s + k2 * p * p * s).sum(), e[1] / e[0]))
    g, r = np.array(out).T
    return dict(loops=len(g), largest_gap_over_bound=float(g.max()), largest_ratio=float(r.max()))


JOBS = dict(                                   # plane and buckling read tube and rings_*
    bound=bound, tube=tube, rivals=rivals, plane=plane, buckling=buckling, compact_a=lambda: compact([(1, M, 3, 6., 24, 0) for M in (600., 700., 850., 1000.)]),
    compact_b=lambda: compact([(1, M, 3, 6., 24, 0) for M in (1100., 1200., 1300., 1500.)]), compact_c=lambda: compact([(1, 1700., 3, 6., 24, 0), (1, 2400., 3, 6., 24, 0), (1, 2400., 3, 40., 24, .7), (2, 8000., 8, 20., 30, 0)]),
    grid=grid, loops=loops,
    rings_a=lambda: rings((8, 10, 12)), rings_b=lambda: rings((14, 20)), rings_c=lambda: rings((28,), modes=()),
    rings_other=lambda: rings((10, 14, 20), 1., .1, 509., 8.38, pad=19),
    every_a=lambda: every(1, 11), every_b=lambda: every(11, 19), every_c=lambda: every(19, 27),
    vibrations_a=lambda: vibrations((1, 2, 3)), vibrations_b=lambda: vibrations((4, 5, 6)),
    box_control=lambda: three(2, 1200., 3, 16, .55, .15, 1, 6., 160), box_one=lambda: three(1, 1200., 3, 23, .5, .1, 1, 6.),
    box_two=lambda: three(2, 8000., 6, 27, .55, .15, 1), box_ring=lambda: three(12, 12 * TURN, 22.1, 15, .55, .1, 2, steps=240))

if __name__ == "__main__":
    for j in sys.argv[1:] if sys.argv[1:] != ["list"] else []:
        t = time.time()
        d = JOBS[j]()
        (HERE / f"results/{j}.json").write_text(json.dumps(d, indent=1) + "\n")
        print(f"{j} {time.time() - t:.0f}s", flush=True)
    if sys.argv[1:] == ["list"]:
        print(*JOBS)
