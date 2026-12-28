"""Loop dynamics. python dynamics.py JOB...   writes results/dyn_JOB.json; `list` names the jobs.

A = 4, b = 0.1 and the values of m0^2 are examples inside the allowed window. No measured number enters any job.
"""
import json
import sys
import time
from pathlib import Path

import numpy as np
import scipy.fft as sf
from scipy.interpolate import RegularGridInterpolator
from scipy.optimize import least_squares, minimize_scalar

from closure import Box, Tube, Wound, bulk
from loop import Ring, constants, on_grid

HERE = Path(__file__).resolve().parent
load = lambda n: json.loads((HERE / f"results/dyn_{n}.json").read_text())
A, b = 4., .1


def tubes():
    return [constants(*x) for x in ((4., .1, 998., 10, 12.5), (4., .1, 1150., 9.7, 12.2), (1., .1, 620., 7.5, 9))]


def large(ns, a=A, m=998., lam=11.167, turning=True):
    """Large rings at a given norm per turn: every bending and lengthwise mode l = 0..5, for a resting and a turning phase."""
    out = []
    for n in ns:
        s = Ring(n, a, .1, n * lam / 2 / np.pi + .5)
        o = s.solve(m * n)
        out.append(dict(A=a, n=n, m=m, R=s.rad, E=o["E"], nu=o["nu"], res=o["res"], up=[s.levels(l, -1, 1)[0] for l in range(6)], flat=[s.levels(l, 1, 2) for l in range(1, 6)], breath=s.levels(0, 1, 1)[0],
                        first_order={p: [s.turning(l, q)[0] for l in (2, 3, 4)] for p, q in (("up", -1), ("flat", 1))} if turning else None,
                        charged={str(w): [s.turning(l, -1, w)[0] for l in (2, 3, 4)] for w in (.001, .01, .1)} if turning else None))
    return out


def ladder(m2, ns, guess):
    """The action fixes m0^2. Norm, radius and energy of the resting ring with n turns are then results."""
    out = []
    for n in ns:
        s = Ring(n, A, b, n * 11 / 2 / np.pi + .5, h=.6)
        try:
            o = s.tune(-m2, guess(n) * n)
            assert abs(o["nu"] + m2) < 1e-5 and o["res"] < 1e-4 and s.M / n > 600
        except (AssertionError, RuntimeError, np.linalg.LinAlgError):
            out.append(dict(n=n, m2=m2, found=False, nu=s.o["nu"], M=s.M))
            continue
        v, L = s.v, s.L
        rho, lap = v * v / s.r, L @ v
        w = 1 / (1 + rho)
        K, T, P = [float(x.sum()) * s.dv for x in ((1 + A * w) * lap * lap, -2 * v * lap, (b / 2 * rho + m2) * v * v)]
        U = (v / np.sqrt(s.r)).reshape(s.Nr, s.Nz)
        z = float((np.gradient(U, s.h, axis=1, edge_order=2) ** 2 * s.R).sum()) * s.dv
        out.append(dict(n=n, m2=m2, found=True, M=s.M, m=s.M / n, R=s.rad, E=o["E"] + m2 * s.M, res=o["res"], virial=(K + T) / 3 / P, inertia_axis=2 * z, inertia_plane=T / 2 - z,
                        modes={f"{l}{'+' if p > 0 else '-'}": s.levels(l, p, 2) for l in range(5) for p in (1, -1)}))
    return out


def compact():
    """Compact wound states: do they survive when the norm is free, and what is needed for them to exist beside a stable vacuum?
    psi = U e^{i(n phi - Omega t)} with nu = Omega^2 - m0^2. The vacuum is the absolute minimum when m0^2 >= -(bulk energy)."""
    out, m2 = [], -bulk(A, b)["e"]
    for n, Ms, R0, w, R1 in ((1, (1100., 1200., 1300., 1500., 1700.), 3, 6., 24), (2, (7000., 8000., 9000.), 8, 20., 30)):
        for M in Ms:
            s = Wound(n, A, b, R1, R1, .4)
            o = [s.minimise(s.ring(R0, w), x, 700, 1e-7) for x in (.98 * M, 1.02 * M, M)]
            W2 = max(0, m2 + o[2]["nu"])
            out.append(dict(n=n, M=M, nu=o[2]["nu"], e=o[2]["e"], slope=(o[1]["nu"] - o[0]["nu"]) / .04 / M, energy_at_rest=o[2]["e"] - o[2]["nu"], least_turning_rate=W2 ** .5,
                            energy_per_charge=(o[2]["e"] + m2 + W2) / 2 / W2 ** .5 if W2 else None, free_wave=(m2 - 1 / (1 + A)) ** .5))
    return out


def refine():
    """The earlier code (second-order differences, full height) on finer and finer grids, against this one, for ten turns at m = 998."""
    out = []
    for h in (.5, .4, .3):
        s = Wound(10, A, b, 38., 22., h)
        o = s.minimise(s.ring(18.3, 6.), 9980., 900, 1e-7)
        out.append(dict(h=h, E=o["e"] * 9980, levels=[x for l in (3, 4) for x in s.lowest(l, 2)]))
    s = Ring(10, A, b, 18.3, h=.45)
    return dict(old=out, new=dict(E=s.solve(9980.)["E"], levels=[s.levels(l, p, 1)[0] for l in (3, 4) for p in (1, -1)]))


def eight():
    """Ring with eight turns at m = 998, which the earlier grid could not settle."""
    out = []
    for h, wide in ((.6, 28.), (.5, 28.), (.4, 28.), (.6, 38.)):
        s = Ring(8, A, b, 14.8, outer=wide, Z=wide - 2, h=h)
        o = s.solve(998. * 8)
        out.append(dict(h=h, box=wide, res=o["res"], nu=o["nu"], flat=s.levels(2, 1, 1)[0], up=s.levels(2, -1, 1)[0], tilt=s.levels(1, -1, 1)[0], shift=s.levels(1, 1, 1)[0]))
    return out


def window():
    """Straight tubes that may be bent into resting rings: nu(m), lowest second-variation value against pinching and wriggling, energy per turn at rest."""
    T, v, out = Tube(A, b, .25, 22.), None, []
    for m in (900., 920., 930., 940., 950., 960., 1000., 1100., 1200., 1240., 1250., 1300.):
        o, v = T.length(m, 9.4, 12.6, 9)
        low = min(float(np.linalg.eigvalsh(T.hessian(v, o["nu"], o["q"], p, l))[0]) for l in (0, 1) for p in (.1, .2, .4, .6, .8, .9, 1., 1.1, 1.2, 1.3, 1.4, 1.5))
        out.append(dict(m=m, nu=o["nu"], lam=o["lam"], lowest=low, energy_per_turn=o["G"] - o["nu"] * m))
    return dict(vacuum=-bulk(A, b)["e"], tubes=out)


def inputs():
    """What the dynamics hands to k = 2 pi n / |beta ln(lambda2/lambda1)|, and how easily a parameter-free value matches a measured one by chance.
    The recorded CMS value 7.24 +- 0.19 (collective_geometry/REPORT.md) is only compared, never used to choose."""
    rest = {l: l * l * (l * l - 1) for l in range(2, 7)}
    turn = {l: l * (l * l - 1) for l in range(2, 7)}
    k = lambda x, l, beta: float(2 * np.pi / (beta * np.log(x[l + 1] / x[l])))
    c = {f"rest {l},{l + 1}": k(rest, l, .5) for l in range(2, 6)} | {f"turning {l},{l + 1}": k(turn, l, 1) for l in range(2, 6)}
    grid = np.linspace(4, 17, 130001)
    near = np.min([abs(grid - x) for x in c.values()], 0)
    r = {x["n"]: x["modes"]["3-"][0] / x["modes"]["2-"][0] for f in "ab" for x in load("ladder_" + f) if x["found"] and x["modes"]["2+"][0] > 0}
    L = np.log(list(r.values()) + [6.])
    g = load("tubes")[0]["g"]
    return dict(k_ln_m=c, k_ln_q2={a: x / 2 for a, x in c.items()}, chance_within_error=float(np.mean(near < .19)), chance_within_distance_found=float(np.mean(near < 7.24 - c["rest 2,3"])),
                ratio_by_turns=r, k_by_turns={n: float(4 * np.pi / np.log(x)) for n, x in r.items()}, slope_range=[float(L.min() / L.max()), float(L.max() / L.min())],
                lengthwise_k={f"{l},{l + 1}": float(4 * np.pi / np.log(((l + 1) ** 2 + g) / (l * l + g))) for l in range(3)})


def evolve(n=10, m2=.3625, T=200., spacing=.9, cut=2.4, size=.05):
    """Independent check in real time: psi_tt = -dF/dpsi* - m0^2 psi in a 3D Fourier box, plain leapfrog, no symmetry and no damping.
    The ring starts at rest, displaced by a small amount of its computed modes l = 2 and l = 3 (out of plane), and is let go."""
    s = Ring(n, A, b, n * 11 / 2 / np.pi + .5, h=.55)
    s.tune(-m2, 940. * n)
    X = [np.arange(-N / 2, N / 2) * spacing for N in (72, 72, 45)]
    k2 = sum(q * q for q in np.meshgrid(*[2 * np.pi * np.fft.fftfreq(len(x), spacing) for x in X], indexing="ij"))
    keep, k2 = k2 < cut ** 2, np.where(k2 < cut ** 2, k2, 0)
    x, y, z = np.meshgrid(*X, indexing="ij")
    ph, pts = np.arctan2(y, x), np.stack([np.hypot(x, y).ravel(), z.ravel()], 1)
    zz = np.r_[-s.Z[0][::-1], s.Z[0]]

    def spread(v, sign):
        U = (v / np.sqrt(s.r)).reshape(s.Nr, s.Nz)
        return RegularGridInterpolator((s.R[:, 0], zz), np.c_[sign * U[:, ::-1], U], method="cubic", bounds_error=False, fill_value=0)(pts).reshape(ph.shape)

    u, modes, want = spread(s.v, 1) * np.exp(1j * n * ph), [], []
    for l in (2, 3):
        lam, v = s.mode(l, -1)
        d = spread(v[::2], -1) * np.exp(1j * (n + l) * ph) + spread(v[1::2], -1) * np.exp(1j * (n - l) * ph)
        modes.append(d / np.abs(d).max())
        want.append(lam ** .5)
        u = u + size * modes[-1]
    P = lambda f: sf.ifftn(keep * f)

    def force(u):
        f = sf.fftn(u)
        lap, rho = P(-k2 * f), np.abs(u) ** 2
        w = 1 / (1 + rho)
        return P(-k2 * sf.fftn((1 + A * w) * lap) + sf.fftn((b * rho - A * w * w * np.abs(lap) ** 2) * u)) + 2 * lap + m2 * u

    dt = .98 * 2 / ((1 + A) * cut ** 4 + 1) ** .5
    look = lambda u: [float((u * d.conj()).real.sum() / (np.abs(d) ** 2).sum()) / size for d in modes]
    u = P(sf.fftn(u))
    old, now, rec = None, u, []
    for i in range(int(T / dt)):
        if i % 8 == 0:
            rec.append(look(now))
        a = force(now) * dt * dt
        old, now = now, (now - a / 2 if old is None else 2 * now - old - a)
    rec, t = np.array(rec), np.arange(len(rec)) * 8 * dt
    fit = [least_squares(lambda p: p[0] * np.cos(p[1] * t) - rec[:, j], [1, want[j]]) for j in (0, 1)]
    q = np.linspace(0, 2 * np.pi, 361)
    ring = RegularGridInterpolator(X, now, method="linear")(np.stack([s.rad * np.cos(q), s.rad * np.sin(q), 0 * q], 1))
    return dict(n=n, m2=m2, predicted=want, measured=[float(abs(f.x[1])) for f in fit], misfit=[float(np.sqrt(np.mean(f.fun ** 2))) for f in fit], t=t.tolist(), record=rec.tolist(),
                turns_after=float(np.angle(ring[1:] / ring[:-1]).sum() / 2 / np.pi))


def spin_rings(m2, ns):
    """The same relation on full closed rings: for each n, turn the phase at Omega and find the least E^2/J."""
    out = []
    for n in ns:
        s, M, rec = Ring(n, A, b, n * 10.9 / 2 / np.pi + .5, h=.6), 1000. * n, []
        def at(W):
            nonlocal M
            o = s.tune(W * W - m2, M, 5)
            M = s.M
            E, J = o["E"] + (m2 + W * W) * M, 2 * W * M * n
            rec.append((W, E, J, abs(o["nu"] - W * W + m2)))
            return E * E / J
        Ws = [.16, .19, .22]
        p = np.polyfit(Ws, [at(W) for W in Ws], 2)
        at(-p[1] / 2 / p[0])
        W, E, J, err = rec[-1]
        out.append(dict(n=n, m2=m2, Omega=W, E=E, J=J, M=M, off=err, slope_near=[(e, j) for _, e, j, _ in rec]))
    return out


def spin(m2s=(.36, .38, .40)):
    """Rings that turn: E = n [G(m) + m0^2 m + Omega^2 m], charge per turn Q = 2 Omega m, angular momentum J = n^2 Q. Least E at given J."""
    T, v = Tube(A, b, .25, 22.), None
    ms, G = np.arange(900., 1801., 100), []
    for m in ms:
        G.append(T.length(m, 9.4, 12.4, 13)[0]["G"])
    p = np.polyfit(ms / 1000, G, 5)
    g = lambda m: float(np.polyval(p, m / 1000))
    out = []
    for m2 in m2s:
        def cost(Q):
            f = minimize_scalar(lambda m: g(m) + m2 * m + Q * Q / 4 / m, bounds=(900, 1800), method="bounded", options=dict(xatol=1e-6))
            return f.fun ** 2 / Q, f.x, f.fun
        f = minimize_scalar(lambda Q: cost(Q)[0], bounds=(20, 2000), method="bounded", options=dict(xatol=1e-6))
        a, m, e = cost(f.x)
        out.append(dict(m2=m2, slope_E2_J=a, charge_per_turn=float(f.x), m=float(m), energy_per_turn=e, Omega=float(f.x / 2 / m), inside=bool(910 < m < 1790 and 25 < f.x < 1950)))
    return dict(m=ms.tolist(), G=G, rings=out)


def coefficient(part):
    """g = mu q^2 / N, the number that replaces 2/3 in the manuscript's operator, over a range of couplings and norms."""
    out = []
    for a in ((.5, 1., 2.), (4., 7., 10.))[part]:
        for frac in (.2, .4, .6, .8):
            c = frac * bulk(a, 1)["threshold"]
            k = bulk(a, c)["k"]
            for size in (30., 60., 120., 240.):
                m = size * 2 * np.pi / k * max(bulk(a, c)["rho"], .3) / 4
                try:
                    x = on_grid(a, c, m, .75 * 2 * np.pi / k, 2.2 * 2 * np.pi / k, .3)
                except (AssertionError, np.linalg.LinAlgError, ValueError):
                    continue
                if x["B"] > 0 and x["e_s"] > 0 and x["e_mm"] > 0:
                    out.append(dict(A=a, b=c, m=m, g=x["g"], nu=x["nu"], B=x["B"]))
    return out


JOBS = dict(tubes=tubes, large_a=lambda: large((14, 20)), large_b=lambda: large((28, 40)), large_c=lambda: large((56,)), large_d=lambda: large((40, 60), 1., 620., 8.23), large_e=lambda: large((20,), 1., 620., 8.23, False),
            ladder_a=lambda: ladder(.3625, (7, 8, 9, 10, 11), lambda n: 1150 - 2200 / n), ladder_b=lambda: ladder(.3625, (12, 14, 16, 20, 28), lambda n: 1150 - 2000 / n),
            ladder_c=lambda: ladder(.358, (6, 7, 8, 9, 10, 12, 16), lambda n: 1200 - 2000 / n),
            compact=compact, window=window, inputs=inputs, refine=refine, eight=eight, evolve=evolve, spin=spin, spin_rings_a=lambda: spin_rings(.38, (12, 16)), spin_rings_b=lambda: spin_rings(.38, (20, 28)), coefficient_a=lambda: coefficient(0), coefficient_b=lambda: coefficient(1))

if __name__ == "__main__":
    if sys.argv[1:] == ["list"]:
        print(*JOBS)
    for j in sys.argv[1:] if sys.argv[1:] != ["list"] else []:
        t = time.time()
        d = JOBS[j]()
        (HERE / f"results/dyn_{j}.json").write_text(json.dumps(d, indent=1) + "\n")
        print(f"{j} {time.time() - t:.0f}s", flush=True)
