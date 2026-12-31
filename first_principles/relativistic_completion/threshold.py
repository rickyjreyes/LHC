"""Excitations bound just below the threshold of a confined WCT state.

Weak waves of the closure functional have their lowest frequency on a whole sphere |k| = k0, k0^2 = 1/(1+A). A localized state then binds a wave in every
partial wave l, and the distance d_l below threshold falls geometrically:  d_l/d_(l+1) -> exp(2 eta),  cosh^2 eta = (1+A)|nu|   (DERIVATION.md, Section 6).

Exact condition used (operator W = second variation minus its vacuum part, f = on-shell radial wave):
    sqrt(d) = -(pi/a^(1/2)) <f, W (1 + G' W)^(-1) f>,    G' = Green function minus its pole part,   a = curvature of the vacuum kernel at k0.
Units, A, b, nu as in ../confinement_dynamics.   python threshold.py JOB   writes results/threshold_JOB.json
"""
import json
import sys
from pathlib import Path

import numpy as np
import scipy.linalg as la
import scipy.sparse as sp
import scipy.sparse.linalg as sl
from scipy.special import gammaln, lpmv, spherical_jn, spherical_yn

HERE = Path(__file__).parent
sys.path.insert(0, str(HERE.parent / "confinement_dynamics"))
from closure import descend  # noqa: E402
from loop import W8  # noqa: E402

A, B = 4., .1


def laplacian(l, N, h):
    """d2/dr2 - l(l+1)/r^2 on r*u, eighth order, parity (-1)^(l+1) through r = 0."""
    r = (np.arange(N) + .5) * h
    L = sp.diags([np.full(N - abs(j), W8[abs(j)] / h ** 2) for j in range(-4, 5)], range(-4, 5)).tolil()
    for i in range(4):
        for j in range(4 - i):
            L[i, j] += (-1) ** (l + 1) * W8[i + j + 1] / h ** 2
    return (L.tocsc() - sp.diags([l * (l + 1) / r ** 2], [0])).tocsc()


class Kernel:
    """Vacuum kernel D(q) = |nu| - 2q + (1+A) q^2/(1 + eps (1+A) q), q = k^2. eps = 0 is the closure functional; eps = 1/(2+alpha) its finite-speed completion."""

    def __init__(s, nu, eps=0.):
        s.nu, s.eps, s.c = nu, eps, 1 + A
        e, c = eps, s.c
        q = 1 / c
        for _ in range(60):
            q -= s.d1(q) / s.d2(q)
        s.q0, s.E0, s.a = q, s.D(q), 2 * s.d2(q) * q          # D = E0 + a (k-k0)^2 + ...
        z = np.roots([c - 2 * e * c, -2 - e * c * nu, -nu])                # tail of the resting state: D(z) = 0
        s.z = z[np.argmax(z.imag)]
        s.cosh = 1 + (abs(s.z) - s.z.real) / s.q0
        s.eta = float(np.arccosh(s.cosh))

    def D(s, q): return -s.nu - 2 * q + s.c * q * q / (1 + s.eps * s.c * q)
    def d1(s, q): u = 1 + s.eps * s.c * q; return -2 + s.c * q * (1 + u) / u ** 2
    def d2(s, q): return 2 * s.c / (1 + s.eps * s.c * q) ** 3

    def poles(s, d):
        """1/(D - E0 + d) = sum of residue/(q - pole)."""
        e, c, m = s.eps, s.c, -s.nu - s.E0
        lead, half = c - 2 * e * c, 1 - e * c * (m + d) / 2
        root = np.sqrt(d * (lead + e * c * (2 - e * c * m) / 2 - (e * c) ** 2 * d / 4)) / lead       # the double root at d = 0 is split off exactly
        p = [half / lead + 1j * root, half / lead - 1j * root]
        return [(p[0], (1 + e * c * p[0]) / lead / (2j * root)), (p[1], -(1 + e * c * p[1]) / lead / (2j * root))]


class Lump:
    """Spherical state U(r) without winding, at rest (nu = -m0^2)."""

    def __init__(s, M, h=.25, R=120., eps=0., nu=None):
        s.h, s.N, s.eps = h, int(R / h), eps
        s.r, s.L = (np.arange(s.N) + .5) * h, laplacian(0, s.N, h)
        I = sp.eye(s.N)
        Q = s.L + I / (1 + A)
        lu, dv = sl.splu(((1 + A / 2) * (Q @ Q) + .3 * I).tocsc()), 4 * np.pi * h
        k = np.sqrt(.5) * s.r
        v, o = descend(np.sin(k) * np.exp(-(s.r / 12) ** 2), M, lambda x: s.slope(x)[0], s.slope, lu.solve, lambda p, q: float(p @ q) * dv, 3000, 1e-9)
        s.nu = o["nu"] if nu is None else nu
        for _ in range(12):                                                 # Newton at fixed multiplier
            F = s.slope(v)[1] - s.nu * v
            v = v - la.solve(s.hessian(0, v)[1], F)
        s.v, s.M, s.res = v, float(v @ v) * dv, float(np.abs(s.slope(v)[1] - s.nu * v).max())
        s.K = Kernel(s.nu, eps)
        s.vac = {}

    def p(s, v, g=None):
        """p = c Lap U, or its finite-speed form (1/c - eps Lap)^(-1) Lap U."""
        rho = (v / s.r) ** 2
        g = (1 + rho) / (1 + rho + A)
        return sl.spsolve((sp.diags([g], [0]) - s.eps * s.L).tocsc(), s.L @ v) if s.eps else (s.L @ v) / g

    def slope(s, v, grad=True):
        rho, P = (v / s.r) ** 2, s.p(v)
        g1 = A / (1 + rho + A) ** 2
        l = s.L @ v
        E = float((l * P + 2 * v * l + B / 2 * rho * v * v).sum()) * 4 * np.pi * s.h
        return E, s.L @ P + 2 * l - g1 * (P / s.r) ** 2 * v + B * rho * v

    def hessian(s, l, v=None, vacuum=False):
        """Phase part and amplitude part of the second variation of F - nu M in partial wave l (dense)."""
        v = s.v if v is None else v
        if vacuum:
            v = 0 * v
        U, P, L = v / s.r, s.p(v) / s.r, laplacian(l, s.N, s.h).toarray()
        rho = U * U
        g, g1, g2 = (1 + rho) / (1 + rho + A), A / (1 + rho + A) ** 2, -2 * A / (1 + rho + A) ** 3
        S = np.linalg.inv(np.diag(g) - s.eps * L) if s.eps else np.diag(1 / g)
        T = L @ S
        y = T @ L + 2 * L + np.diag(-g1 * P * P + B * rho - s.nu)
        c = 2 * g1 * U * P
        x = y - T * c - (T * c).T + c[:, None] * S * c + np.diag(-2 * g2 * rho * P * P + 2 * B * rho)
        return y, x

    def well(s, l):
        """Second variation minus its vacuum part, assembled without subtracting large numbers. Phase and amplitude waves."""
        U, P, L = s.v / s.r, s.p(s.v) / s.r, laplacian(l, s.N, s.h).toarray()
        rho, g0 = U * U, 1 / (1 + A)
        g, g1, g2, dg = (1 + rho) / (1 + rho + A), A / (1 + rho + A) ** 2, -2 * A / (1 + rho + A) ** 3, A * rho * g0 / (1 + rho + A)
        if s.eps:
            S, S0 = np.linalg.inv(np.diag(g) - s.eps * L), np.linalg.inv(g0 * np.eye(s.N) - s.eps * L)
            y = -(L @ S * dg) @ (S0 @ L)
        else:
            S = np.diag(1 / g)
            y = -(L * (dg / g / g0)) @ L
        y = y + np.diag(-g1 * P * P + B * rho)
        c, T = 2 * g1 * U * P, L @ S
        return (y + y.T) / 2, (y + y.T) / 2 - T * c - (T * c).T + c[:, None] * S * c + np.diag(-2 * g2 * rho * P * P + 2 * B * rho)

    def onshell(s, l): return np.sqrt(2 / np.pi * s.K.q0) * s.r * spherical_jn(l, np.sqrt(s.K.q0) * s.r)

    def regular(s, l, x):
        """Green function at distance x^2 below threshold, without its pole part."""
        G = 0
        for z, w in s.K.poles(x * x):
            k = np.sqrt(z + 0j)
            k = k if k.imag > 0 else -k
            j = spherical_jn(l, k * s.r)
            P = np.outer(j * s.r, (j + 1j * spherical_yn(l, k * s.r)) * s.r)
            G = G + w * 1j * k * (np.triu(P) + np.triu(P, 1).T)
        f = s.onshell(l)
        return (G.real - np.pi / np.sqrt(s.K.a) / x * np.outer(f, f)) * s.h

    def bound(s, l, extra=(0., 0.), first=False):
        """Distances below threshold in partial wave l: phase and amplitude waves. extra: density coefficients (Z', 4Y) of other time laws. first: first-order law."""
        rho = (s.v / s.r) ** 2
        W = list(s.well(l))
        f, w0, out = s.onshell(l), np.pi / np.sqrt(s.K.a), []
        if first:
            W, V, H = [(W[0] + W[1]) / 2], (W[1] - W[0]) / 2, s.hessian(l, vacuum=True)[0] + (W[0] + W[1]) / 2
        for i, X in enumerate(W):
            born = x = -w0 * s.h * (f @ X @ f)
            for _ in range(60):
                d = x * x
                if first:
                    Y = X - V @ la.solve(H + (s.K.E0 - d) * np.eye(s.N), V)
                else:
                    Y = X - (s.K.E0 - d) * np.diag((extra[0] + (extra[1] if i else 0)) * rho)
                    born = -w0 * s.h * (f @ Y @ f)
                n = -w0 * s.h * (f @ Y @ la.solve(np.eye(s.N) + s.regular(l, x) @ Y, f))
                x, old = n, x
                if abs(x - old) < 1e-10 * abs(x):
                    break
            out.append(dict(root=float(x), distance=float(x * x), born=float(born * born)))
        return out


def tail(K):
    """Strength of the far potential for phase and amplitude waves, in units of the mean density (closure functional)."""
    k4, L = 1 / (1 + A) ** 2, -K.nu * (1 + A)
    return A * k4 * (1 + L) - B, A * k4 * (5 + L) - 3 * B


def series(M, ls, h=.25, R=120., eps=0., nu=None, **k):
    s = Lump(M, h, R, eps, nu)
    K = s.K
    return dict(M=s.M, nu=s.nu, eps=eps, h=h, R=R, residual=s.res, centre=float(s.v[0] / s.r[0]), E0=K.E0, k0=float(np.sqrt(K.q0)), cosh=float(K.cosh), eta=K.eta, ratio=float(np.exp(2 * K.eta)),
                tail=list(tail(K)), l=list(ls), levels=[s.bound(l, **k) for l in ls])


def fitted(o, branch=0, power=3):
    """Spacing ratio per step, with the predicted factor l^-power divided out and the remaining 1/l^2 removed between the last two steps."""
    l, d = np.array(o["l"], float), np.array([x[branch]["root"] for x in o["levels"]]) ** 2
    y = np.exp(np.diff(-np.log(d) - power * np.log(l + .5)) / np.diff(l))
    m = (l[1:] + l[:-1]) / 2 + .5
    return y, float((y[-1] * m[-1] ** 2 - y[-2] * m[-2] ** 2) / (m[-1] ** 2 - m[-2] ** 2))


class RingShell:
    """The same operator for a ring U(r,z) e^{i n phi}, taken on the shell |k| = k0 (leading order in the distance below threshold).
    A wave of body angular momentum K has the two parts e^{i(n+K)phi} and e^{i(n-K)phi}, reflection parity sigma in z."""

    def __init__(s, n=9, nu=-.3625, M=8114., h=.5, R0=17.1, outer=68., Z=85.):
        from loop import Ring, second
        a = Ring(n, A, B, R0, inner=R0, outer=24., Z=22., h=h)
        a.tune(nu, M, steps=4)
        g = Ring(n, A, B, R0, inner=R0, outer=outer, Z=Z, h=h)          # large grid: extend, then Newton at fixed nu
        v = np.zeros((g.Nr, g.Nz))
        v[:a.Nr, :a.Nz] = a.v.reshape(a.Nr, a.Nz)
        g.v, g.o, g.M = v.ravel(), dict(nu=nu), a.M
        for _ in range(5):
            F = g.slope(g.v)[1] - nu * g.v
            g.v = g.v - sl.spsolve(g.hessian(0, 1).tocsc(), F)
        s.g, s.n, s.nu, s.K, s.res = g, n, nu, Kernel(nu), float(np.abs(g.slope(g.v)[1] - nu * g.v).max())
        s.rr, s.ct = np.hypot(g.R, g.Z).ravel(), (g.Z / np.hypot(g.R, g.Z)).ravel()

    def wave(s, l, m):
        """On-shell wave k0 sqrt(2/pi) j_l(k0 r) Theta_lm, times sqrt(r_cyl): matches v = sqrt(r) U."""
        m = abs(m)
        N = np.exp(.5 * (np.log((2 * l + 1) / 2) + gammaln(l - m + 1) - gammaln(l + m + 1)))
        return np.sqrt(2 / np.pi * s.K.q0) * spherical_jn(l, np.sqrt(s.K.q0) * s.rr) * N * lpmv(m, l, s.ct) * np.sqrt(s.g.r)

    def matrix(s, K, sigma, top):
        g, q0 = s.g, s.K.q0
        U, V = g.v / np.sqrt(g.r), (g.L @ g.v) / np.sqrt(g.r)
        w = 1 / (1 + U * U)
        d = (A * w - A) * q0 ** 2 - A * w * w * V * V + B * U * U            # Lap = -q0 on the shell, so W is a function of position
        c, e = -A * w * w * U * V, 2 * A * w ** 3 * U * U * V * V + B * U * U
        diag, off = d - 2 * q0 * c + e, -2 * q0 * c + e
        idx, F = [], []
        for part, m in enumerate((s.n + K, s.n - K)):
            for l in range(abs(m), top + 1):
                if (-1) ** (l + m) == sigma:
                    idx.append((l, part))
                    F.append(s.wave(l, m))
        F, part = np.array(F), np.array([p for _, p in idx])
        X, Y = (F * diag) @ F.T, (F * off) @ F.T
        same = part[:, None] == part[None]
        return np.array(idx), np.where(same, X, Y) * 2 * g.h ** 2                          # half space doubled; phi integral normalized

    def source(s, K, sigma, idx):
        """Charge dipole of a phase wave: z for K = 0, sigma = -1; r e^{i phi} for K = 1, sigma = +1."""
        g = s.g
        x = (g.Z if K == 0 else g.R).ravel() * g.v / np.sqrt(g.r)
        return np.array([(1 if p == 0 else -1) * (s.wave(l, s.n + K if p == 0 else s.n - K) * x).sum() * 2 * g.h ** 2 for l, p in idx])


def ring(K, sigma, top=32, **k):
    s = RingShell(**k)
    idx, T = s.matrix(K, sigma, top)
    dets, tops = [], [t for t in range(s.n + K + 1, top + 1) if (-1) ** (t + s.n + K) == sigma]
    for t in tops:
        i = idx[:, 0] <= t
        sg, ld = np.linalg.slogdet(-T[np.ix_(i, i)])
        dets.append([t, int(i.sum()), float(sg), float(ld)])
    e, X = np.linalg.eigh(T)
    a = np.pi / np.sqrt(s.K.a)
    src = s.source(K, sigma, idx) @ X
    return dict(n=s.n, K=K, sigma=sigma, nu=s.nu, M=float(s.g.dot(s.g.v, s.g.v)), residual=s.res, eta=s.K.eta, E0=s.K.E0, ratio=float(np.exp(4 * s.K.eta)), top=top, h=s.g.h, dets=dets,
                strengths=(-a * e).tolist(), dipole=src.tolist())


LS = [2, 3, 4, 5, 6, 8, 10, 12, 14, 17, 20, 24, 28]
JOBS = dict(
    lump_a=lambda: series(200, LS), lump_b=lambda: series(300, LS), lump_c=lambda: series(800, LS),
    fine=lambda: series(300, [2, 4, 6, 8, 10], h=.2, R=90.),
    clock_z=lambda: series(300, [6, 10, 14, 20, 28], extra=(1., 0.)), clock_y=lambda: series(300, [6, 10, 14, 20, 28], extra=(0., 1.)),
    clock_first=lambda: series(300, [6, 10, 14, 20, 28], first=True),
    speed_a=lambda: series(300, [6, 10, 14, 20, 24, 28], eps=.05), speed_b=lambda: series(300, [6, 10, 14, 20, 24, 28], eps=.02),
    ring_1p=lambda: ring(1, 1), ring_0m=lambda: ring(0, -1), ring_0p=lambda: ring(0, 1), ring_1p_coarse=lambda: ring(1, 1, h=.55))

if __name__ == "__main__":
    for j in sys.argv[1:]:
        o = JOBS[j]()
        (HERE / "results").mkdir(exist_ok=True)
        (HERE / "results" / f"threshold_{j}.json").write_text(json.dumps(o, indent=1) + "\n")
        if "levels" in o:
            print(j, "nu %.6f eta %.5f ratio %.5f" % (o["nu"], o["eta"], o["ratio"]), [[round(x, 4) for x in fitted(o, b)[0]] + [round(fitted(o, b)[1], 5)] for b in range(len(o["levels"][0]))], "res %.0e" % o["residual"])
