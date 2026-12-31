"""Finite-speed completion of the closure functional in a medium, and what boosts require (DERIVATION.md, Sections 3 to 5).

Energy with a second field w that follows grad psi:   E = -2|grad psi|^2 + (2+alpha)|w - grad psi|^2 + c(rho)|div w|^2 + b rho^2/2.
Minimizing over w gives F_eps = -2|grad psi|^2 + <Lap psi, (1/c - eps Lap)^(-1) Lap psi> + b rho^2/2 with eps = 1/(2+alpha), and F itself for eps -> 0.
Time law: |psi_t|^2 + kappa|w_t|^2 - E - m0^2|psi|^2. All signals travel at sqrt(alpha) or slower when kappa >= (1+A)/alpha.
python medium.py JOB   writes results/medium_JOB.json
"""
import json
import sys
from pathlib import Path

import numpy as np
import scipy.sparse as sp

HERE = Path(__file__).parent
sys.path.insert(0, str(HERE.parent / "confinement_dynamics"))
from closure import descend  # noqa: E402
from loop import Factor, Ring, second  # noqa: E402

A, B = 4., .1


class MediumRing(Ring):
    def __init__(s, eps, n=9, R0=16.8, h=.55):
        super().__init__(n, A, B, R0, inner=R0, outer=25., Z=23., h=h)
        s.eps = eps
        F = second(2 * s.Nz, s.h)
        s.zz = sp.kron(sp.eye(s.Nr), F[s.Nz:, s.Nz:] + F[s.Nz:, :s.Nz][:, ::-1]).tocsr()
        I = sp.eye(s.Nr * s.Nz)
        Q = s.L + I / (1 + A)
        s.P = Factor((1 + A / 2) * (Q @ Q) + .3 * I)

    def p(s, v):
        rho = v * v / s.r
        g = (1 + rho) / (1 + rho + A)
        return Factor(sp.diags([g], [0]) - s.eps * s.L)(s.L @ v) if s.eps else (s.L @ v) / g

    def slope(s, v, grad=True):
        rho, l, P = v * v / s.r, s.L @ v, s.p(v)
        E = float((l * P + 2 * v * l + B / 2 * rho * v * v).sum()) * s.dv
        return (E, s.L @ P + 2 * l - A / (1 + rho + A) ** 2 * P * P / s.r * v + B * rho * v) if grad else E

    def rest(s, nu, M, u=None, tol=3e-7):
        """State whose multiplier is nu: secant steps in the norm."""
        u = (np.exp(-((s.R - s.R0) ** 2 + s.Z ** 2) / 10) * np.sqrt(s.R)).ravel() if u is None else u
        hist = []
        for _ in range(7):
            s.v, s.o = descend(u, M, lambda x: s.slope(x, False), s.slope, s.P, s.dot, 900, tol)
            s.M, u = M, s.v
            hist.append((M, s.o["nu"]))
            if abs(s.o["nu"] - nu) < 1e-5:
                break
            if len(hist) == 1:
                M *= 1.03
            else:
                (a, x), (c, y) = hist[-2:]
                M = c + float(np.clip((nu - y) * (c - a) / (y - x), -.15 * c, .15 * c))
        return s

    def inertia(s, nu):
        """Three inertia tensors, along the axis and in the plane, and the rest energy H."""
        v, l, H = s.v, s.L @ s.v, s.o["E"] - nu * s.M
        P = s.p(v)
        alpha = 1 / s.eps - 2 if s.eps else np.inf
        rows = {}
        for name, d in (("axis", s.zz @ v), ("plane", (l - s.zz @ v) / 2)):
            G, D, K = -s.dot(v, d), s.dot(P, d), s.dot(l, d)
            rows[name] = dict(plain=2 * G, second_field=2 * (1 + A) / alpha * K, covariant=4 * (D - G))
        return dict(H=H, **rows)


def ring(eps, M):
    nu = -.3625
    s = MediumRing(eps).rest(nu, M)
    q = s.v * s.v
    return dict(eps=eps, alpha=1 / eps - 2 if eps else None, n=9, nu=s.o["nu"], residual=s.o["res"], M=s.M, F=s.o["E"], radius=1 / s.mean(1 / s.r),
                edge=float(max(q.reshape(s.Nr, s.Nz)[-3:].max(), q.reshape(s.Nr, s.Nz)[:, -3:].max()) / q.max()), **s.inertia(nu))


def front(N=1024, L=160., alpha=18., T=6., h=.3625, amp=2., radius=6.):
    """One-dimensional pulse of strictly bounded extent: how much gets ahead of the signal cone |x| = radius + sqrt(alpha) t."""
    x, k = (np.arange(N) - N / 2) * L / N, 2 * np.pi * np.fft.fftfreq(N, L / N)
    k = np.where(np.abs(k) > np.abs(k).max() * 2 / 3, 0, k)
    d = lambda u: np.fft.ifft(1j * k * np.fft.fft(u)).real
    d2 = lambda u: np.fft.ifft(-k * k * np.fft.fft(u)).real
    c = lambda r: 1 + A / (1 + r)
    c1 = lambda r: -A / (1 + r) ** 2
    y = np.abs(x) / radius
    u0 = np.where(y < 1, amp * np.exp(1 - 1 / np.maximum(1 - y * y, 1e-300)), 0.)
    kappa = (1 + A) / alpha

    def plain(s):
        u, ut = s
        r, l = u * u, d2(u)
        return np.array([ut, -d2(c(r) * l) - 2 * l - (c1(r) * l * l + B * r + h) * u])

    def bounded(s):
        u, ut, w, wt = s
        r, q = u * u, d(w)
        return np.array([ut, alpha * d2(u) - (2 + alpha) * q - (c1(r) * q * q + B * r + h) * u, wt, (-(2 + alpha) * (w - d(u)) + d(c(r) * q)) / kappa])

    out = dict(N=N, x=x[::N // 512].tolist(), alpha=alpha, radius=radius, T=T)
    for name, f, s, fast in (("plain", plain, np.array([u0, 0 * u0]), np.sqrt(1 + A) * (np.abs(k).max()) ** 2), ("bounded", bounded, np.array([u0, 0 * u0, d(u0), 0 * u0]), np.sqrt(alpha) * np.abs(k).max() + np.sqrt((2 + alpha) / kappa))):
        n = int(np.ceil(T * fast / 2.2 / 24)) * 24
        dt, frames, ahead = T / n, [], []
        for i in range(n + 1):
            if i % (n // 24) == 0:
                t = i * dt
                far = np.abs(x) > radius + np.sqrt(alpha) * t
                frames.append([float(f"{z:.4g}") for z in s[0][::N // 512]])
                ahead.append([t, float(np.abs(s[0][far]).max()) if far.any() else 0.])
            a = f(s); b_ = f(s + dt / 2 * a); c_ = f(s + dt / 2 * b_); e = f(s + dt * c_)
            s = s + dt / 6 * (a + 2 * b_ + 2 * c_ + e)
        out[name] = dict(frames=frames, ahead=ahead, steps=n)
    return out


JOBS = dict(ring_0=lambda: ring(0., 8114.), ring_1=lambda: ring(.01, 8114.), ring_2=lambda: ring(.02, 8114.), ring_3=lambda: ring(.05, 8114.),
            front_1=front, front_2=lambda: front(N=2048), front_3=lambda: front(N=4096))

if __name__ == "__main__":
    for j in sys.argv[1:]:
        o = JOBS[j]()
        (HERE / "results").mkdir(exist_ok=True)
        (HERE / "results" / f"medium_{j}.json").write_text(json.dumps(o, indent=None if "front" in j else 1) + "\n")
        print(j, o if "front" not in j else {n: [f"{a:.1e}" for _, a in o[n]["ahead"][::4]] for n in ("plain", "bounded")})
