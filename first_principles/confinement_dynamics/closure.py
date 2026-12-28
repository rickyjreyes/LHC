"""The WCT closure functional, its confined states and its tube reduction.

F[psi] = a4 |Lap psi|^2 - a2 |grad psi|^2 + (beta/2)|psi|^4 + kr |Lap psi|^2/(|psi|^2+dr^2),  integrated, at fixed M = int |psi|^2.
Units used here: length 1/ks with ks^2 = a2/(2 a4), amplitude dr, energy density a4 dr^2 ks^4. Two numbers remain:
    A = kr/(a4 dr^2),   b = 4 beta dr^2 a4 / a2^2,   and   f = (1 + A/(1+|u|^2))|Lap u|^2 - 2|grad u|^2 + (b/2)|u|^4.
"""
import numpy as np
import scipy.fft as sf
import scipy.linalg as la
import scipy.sparse as sp
import scipy.sparse.linalg as sl
from scipy.optimize import minimize_scalar


def bulk(A, b):
    """Density, wavenumber and energy per norm of the best uniform wave, and the energy of a wave spread to nothing."""
    r = max(0., np.sqrt(2 * A / b) - 1 - A)
    return dict(rho=r, k=np.sqrt((1 + r) / (1 + r + A)), e=-(1 + r) / (1 + r + A) + b * r / 2, spread=-1 / (1 + A), threshold=2 * A / (1 + A) ** 2)


def descend(u, M, value, slope, prec, dot, steps, tol):
    """Preconditioned nonlinear conjugate gradient on the sphere int|u|^2 = M."""
    u = u * np.sqrt(M / dot(u, u))
    D, h = None, 1.
    E, G = slope(u)
    for i in range(steps):
        nu = dot(u, G) / M
        X = G - nu * u
        res = np.sqrt(dot(X, X) / M)
        if res < tol:
            break
        P = prec(X)
        P -= u * dot(u, P) / M
        if D is None:
            D = -P
        else:
            D = -P + max(0, dot(P, X - X0) / dot(P0, X0)) * D
            D -= u * dot(u, D) / M
            if dot(D, X) >= 0:
                D = -P
        s = 2 * dot(D, X)
        for _ in range(25):
            v = u + h * D
            v *= np.sqrt(M / dot(v, v))
            Ev = value(v)
            c = Ev - E - s * h
            best = -s * h * h / (2 * c) if c > 0 else 2 * h
            if Ev <= E + 1e-4 * h * s:
                break
            h = max(.1 * h, min(best, .7 * h))
        else:
            break
        X0, P0, u = X, P, v
        E, G = slope(u)
        h = min(max(best, .3 * h), 3 * h, 20.)
    return u, dict(E=float(E), e=float(E / M), nu=float(nu), res=float(res), steps=i)


class Box:
    """Periodic box in d dimensions, spectral, no symmetry imposed."""

    def __init__(s, N, L, A, b, d=3, workers=1):
        s.N, s.L, s.A, s.b, s.d, s.w = N, L, A, b, d, workers
        x, k = (np.arange(N) - N / 2) * L / N, 2 * np.pi * np.fft.fftfreq(N, L / N)
        s.X, s.K = np.meshgrid(*[x] * d, indexing="ij"), np.meshgrid(*[k] * d, indexing="ij")
        s.k2, s.dv = sum(q * q for q in s.K), (L / N) ** d

    def f(s, u): return sf.fftn(u, workers=s.w)
    def g(s, u): return sf.ifftn(u, workers=s.w)
    def dot(s, p, q): return float(np.vdot(p, q).real) * s.dv

    def slope(s, u, grad=True):
        uh = s.f(u)
        lap = s.g(-s.k2 * uh)
        r, q = np.abs(u) ** 2, np.abs(lap) ** 2
        w = 1 / (1 + r)
        E = float(((1 + s.A * w) * q + 2 * (u.conj() * lap).real + s.b / 2 * r * r).sum()) * s.dv
        if not grad:
            return E
        return E, s.g((s.k2 ** 2 - 2 * s.k2) * uh - s.k2 * s.f(s.A * w * lap)) - s.A * w * w * q * u + s.b * r * u

    def minimise(s, u, M, steps=400, tol=1e-6):
        P = 1 / ((1 + s.A / 2) * (s.k2 - 1 / (1 + s.A)) ** 2 + .3)
        return descend(u, M, lambda v: s.slope(v, False), s.slope, lambda X: s.g(P * s.f(X)), s.dot, steps, tol)

    def spin(s, u):
        """|angular momentum| per unit norm about the centre of mass, and the three principal widths."""
        q = np.abs(u) ** 2
        q /= q.sum()
        c = [float((q * X).sum()) for X in s.X]
        I = [[float((q * (P - a) * (Q - e)).sum()) for Q, e in zip(s.X, c)] for P, a in zip(s.X, c)]
        J = [(u.conj() * s.g(1j * K * s.f(u))).imag for K in s.K]
        n = (np.abs(u) ** 2).sum()
        L = [float(((s.X[(i + 1) % 3] - c[(i + 1) % 3]) * J[(i + 2) % 3] - (s.X[(i + 2) % 3] - c[(i + 2) % 3]) * J[(i + 1) % 3]).sum() / n) for i in range(3)]
        return float(np.linalg.norm(L)), np.sqrt(np.linalg.eigvalsh(I)).tolist()


def laplacian(m, Nr, Nz, h):
    """d2/dr2 + (1/r)d/dr - m2/r2 + d2/dz2 acting on v = sqrt(r) u; symmetric."""
    r, rp = (np.arange(Nr) + .5) * h, np.arange(1, Nr) * h
    q = rp / np.sqrt(r[1:] * r[:-1]) / h ** 2
    R = sp.diags([q, -2 / h ** 2 - m * m / r ** 2, q], [-1, 0, 1])
    e = np.ones(Nz)
    return (sp.kron(R, sp.eye(Nz)) + sp.kron(sp.eye(Nr), sp.diags([e[1:], -2 * e, e[1:]], [-1, 0, 1]) / h ** 2)).tocsc()


class Wound:
    """psi = U(r,z) e^{i n phi}: a critical point here is a critical point of F in three dimensions."""

    def __init__(s, n, A, b, Rmax, Zmax, h):
        s.n, s.A, s.b, s.h, s.Nr, s.Nz = n, A, b, h, int(round(Rmax / h)), int(2 * Zmax / h)
        s.R, s.Z = np.meshgrid((np.arange(s.Nr) + .5) * h, (np.arange(s.Nz) - (s.Nz - 1) / 2) * h, indexing="ij")
        s.r, s.dv, s.L = s.R.ravel(), 2 * np.pi * h * h, laplacian(n, s.Nr, s.Nz, h)

    def dot(s, p, q): return float(np.vdot(p, q).real) * s.dv

    def slope(s, v, grad=True):
        rho, l = np.abs(v) ** 2 / s.r, s.L @ v
        w, q = 1 / (1 + rho), np.abs(l) ** 2
        E = float(((1 + s.A * w) * q + 2 * (v.conj() * l).real + s.b / 2 * rho * np.abs(v) ** 2).sum()) * s.dv
        return (E, s.L @ ((1 + s.A * w) * l) + 2 * l - s.A * w * w * q / s.r * v + s.b * rho * v) if grad else E

    def minimise(s, u, M, steps=700, tol=1e-7):
        I = sp.eye(s.Nr * s.Nz)
        Q = s.L + I / (1 + s.A)
        lu = sl.splu(((1 + s.A / 2) * (Q @ Q) + .3 * I).tocsc())
        P = lambda X: lu.solve(X.real) + 1j * lu.solve(X.imag)
        v, o = descend((u * np.sqrt(s.R)).ravel() + 0j, M, lambda x: s.slope(x, False), s.slope, P, s.dot, steps, tol)
        s.v, s.o = v * np.exp(-.5j * np.angle((v * v).sum())), o
        o["standing"] = float(abs((v * v).sum()) / (np.abs(v) ** 2).sum())    # 1: U is real up to a constant phase
        return o

    def ring(s, R0, width=10.):
        return np.exp(-((s.R - R0) ** 2 + s.Z ** 2) / width) * (s.R / (s.R + .5)) ** min(s.n, 2)

    def mean(s, f):
        q = np.abs(s.v) ** 2
        return float((q * f).sum() / q.sum())

    def edge(s):
        q = (np.abs(s.v) ** 2).reshape(s.Nr, s.Nz)
        return float(max(q[-3:].max(), q[:, :3].max(), q[:, -3:].max()) / q.max())

    def hessian(s, l):
        """Second variation of F - nu M. l = 0: real and imaginary parts. l > 0: e^{i(n+l)phi} and e^{i(n-l)phi} together."""
        assert s.o["standing"] > 1 - 1e-8
        v, D = s.v.real, lambda x: sp.diags([x], [0])
        U, V = v / np.sqrt(s.r), (s.L @ v) / np.sqrt(s.r)
        w = 1 / (1 + U * U)
        c, e = -s.A * w * w * U * V, 2 * s.A * w ** 3 * U * U * V * V + s.b * U * U
        H = lambda L: L @ D(1 + s.A * w) @ L + 2 * L + D(-s.o["nu"] - s.A * w * w * V * V + s.b * U * U)
        if l == 0:
            return H(s.L) + 2 * (D(c) @ s.L + s.L @ D(c)) + D(2 * e), H(s.L)
        P, Q = (laplacian(s.n + j, s.Nr, s.Nz, s.h) for j in (l, -l))
        pq = D(c) @ Q + P @ D(c) + D(e)
        return sp.bmat([[H(P) + D(c) @ P + P @ D(c) + D(e), pq], [pq.T, H(Q) + D(c) @ Q + Q @ D(c) + D(e)]]).tocsc()

    def lowest(s, l, k=2):
        if l:
            return np.sort(sl.eigsh(s.hessian(l), k=k, sigma=-.6, which="LM", return_eigenvectors=False, tol=1e-8)).tolist()
        X, Y = s.hessian(0)                                            # real part: only variations that keep M
        a = s.v.real / np.linalg.norm(s.v)
        N = len(a)
        lu = sl.splu((X + .6 * sp.eye(N)).tocsc())
        z = lu.solve(a)
        def inv(x):
            y = lu.solve(x - a * (a @ x))
            return y - z * (a @ y) / (a @ z)
        m = sl.eigsh(sl.LinearOperator((N, N), matvec=inv, dtype=float), k=k, which="LA", return_eigenvectors=False)
        return np.sort(1 / m - .6).tolist(), np.sort(sl.eigsh(Y.tocsc(), k=k, sigma=-.6, return_eigenvectors=False, tol=1e-8)).tolist()

    def frequencies(s, l, k=8):
        """omega for i psi_t = dF/dpsi*. That time law is an assumption; F alone does not contain it."""
        N = s.Nr * s.Nz
        W, X = sl.eigs((sp.diags(np.r_[np.ones(N), -np.ones(N)]) @ s.hessian(l)).tocsc(), k=k, sigma=1e-3 + 1e-4j, which="LM", tol=1e-9)
        i = np.argsort(abs(W))
        return [dict(re=float(W[j].real), im=float(W[j].imag), sign=int(np.sign((abs(X[:N, j]) ** 2).sum() - (abs(X[N:, j]) ** 2).sum()))) for j in i]


class Tube:
    """Straight tube psi = U(r) e^{iqs}: energy per length e(mu,q), its second variation, and its response to bending."""

    def __init__(s, A, b, h=.25, width=24.):
        s.A, s.b, s.h, s.N = A, b, h, int(width / h)
        s.r, s.dv = (np.arange(s.N) + .5) * h, 2 * np.pi * h
        rp = np.arange(1, s.N) * h
        q = rp / np.sqrt(s.r[1:] * s.r[:-1]) / h ** 2
        s.L = {m: np.diag(-2 / h ** 2 - m * m / s.r ** 2) + np.diag(q, 1) + np.diag(q, -1) for m in range(-4, 5)}

    def op(s, m, q): return s.L[m] - q * q * np.eye(s.N)

    def slope(s, v, L):
        rho, l = v * v / s.r, L @ v
        w = 1 / (1 + rho)
        return float(((1 + s.A * w) * l * l + 2 * v * l + s.b / 2 * rho * v * v).sum()) * s.dv, L @ ((1 + s.A * w) * l) + 2 * l - s.A * w * w * l * l / s.r * v + s.b * rho * v

    def hessian(s, v, nu, q, p, l):
        L = s.op(0, q)
        U, V = v / np.sqrt(s.r), (L @ v) / np.sqrt(s.r)
        w = 1 / (1 + U * U)
        c, e = -s.A * w * w * U * V, np.diag(2 * s.A * w ** 3 * U * U * V * V + s.b * U * U)
        H = lambda X: X * (1 + s.A * w) @ X + 2 * X + np.diag(-nu - s.A * w * w * V * V + s.b * U * U)
        if l == 0 and p == 0:
            return H(L) + 2 * (c[:, None] * L + L * c) + 2 * e
        P, Q = s.op(l, q + p), s.op(-l, q - p)
        pq = c[:, None] * Q + P * c + e
        return np.block([[H(P) + c[:, None] * P + P * c + e, pq], [pq.T, H(Q) + c[:, None] * Q + Q * c + e]])

    def solve(s, mu, q, v):
        L, I = s.op(0, q), np.eye(s.N)
        Q = L + I / (1 + s.A)
        T = la.cho_factor((1 + s.A / 2) * Q @ Q + .3 * I)
        v = v * np.sqrt(mu / ((v @ v) * s.dv))
        E, G = s.slope(v, L)
        for i in range(460):
            nu = v @ G / (v @ v)
            R = G - nu * v
            res = np.sqrt(R @ R / (v @ v))
            if res < 1e-10:
                break
            if res > 1e-3 and i < 400:
                P = la.cho_solve(T, R)
                d, h = -(P - v * (v @ P) / (v @ v)), 1.
            else:
                d, h = la.solve(np.block([[s.hessian(v, nu, q, 0, 0), -v[:, None]], [-v[None], np.zeros((1, 1))]]), np.r_[-R, 0], assume_a="sym")[:-1], 0.
            while True:
                y = v + (h or 1.) * d
                y *= np.sqrt(v @ v / (y @ y))
                Ey, Gy = s.slope(y, L)
                if not h or Ey < E or h < 1e-6:
                    break
                h /= 2
            v, E, G = y, Ey, Gy
        return v, E, float(nu), float(res)

    def seed(s): return np.exp(-s.r ** 2 / 8) * np.sqrt(s.r)

    def length(s, m, lo, hi, points=25):
        """G(lam) = lam e(m/lam, 2 pi/lam): energy of one turn of phase with norm m spread over length lam. Returns the curve and its minimum."""
        v, xs, gs, vs = s.seed(), np.linspace(lo, hi, points), [], []
        for x in xs:
            v, E, nu, res = s.solve(m / x, 2 * np.pi / x, v)
            gs.append(x * E)
            vs.append(v)
        j = int(np.argmin(gs))
        assert 0 < j < points - 1, "no interior minimum"
        f = lambda x: x * s.solve(m / x, 2 * np.pi / x, vs[j])[1]
        x = minimize_scalar(f, bounds=(xs[j - 1], xs[j + 1]), method="bounded", options=dict(xatol=1e-8)).x
        v, E, nu, res = s.solve(m / x, 2 * np.pi / x, vs[j])
        return dict(lam=float(x), mu=float(m / x), q=float(2 * np.pi / x), G=float(x * E), nu=nu, res=res, curve=[xs.tolist(), [float(g) for g in gs]]), v

    def bend(s, v, nu, q):
        """Energy per length B kappa^2/2 of a tube bent to curvature kappa, from second-order perturbation theory.
        Around a circle Lap = Lap2 - k dX - q^2(1+2kX) + k^2(-X dX - 3q^2X^2) + ..., measure (1-kX). Also returns the overlap of the
        first-order source with the sideways shift dU/dX. It vanishes where the ring is in balance: that is the geometry equation."""
        A, b, r, h, N = s.A, s.b, s.r, s.h, s.N
        sr, W = np.sqrt(r), 2 * np.pi * r * h
        d = (np.diag(np.ones(N - 1), 1) - np.diag(np.ones(N - 1), -1)) / 2 / h
        even, odd = d.copy(), d.copy()
        even[0, 0], odd[0, 0] = -1 / 2 / h, 1 / 2 / h
        even[-1, -1] = 0
        U = v / sr
        dU, Q, w = even @ U, (s.op(0, q) @ v) / sr, 1 / (1 + U * U)
        P, PU, PQ = 2 * (1 + A * w) * Q + 2 * U, -4 * A * w * w * U * Q + 2, 2 * (1 + A * w)
        q1, q2 = -dU - 2 * q * q * r * U, -r * dU / 2 - 1.5 * q * q * r * r * U
        fU = -2 * A * w * w * U * Q * Q + 2 * Q + 2 * b * U ** 3 - 2 * nu * U
        row = .5 * W * (PU * q1 - r * fU) - W * P * (.5 / r + q * q * r)
        S = row / sr + s.op(1, q) @ (.5 * W * (PQ * q1 - r * P) / sr) - (.5 * W * P) @ odd / sr
        H = s.hessian(v, nu, q, 0, 1)
        K, c, z = (H[:N, :N] + H[:N, N:]) * 2 * np.pi * h, r * v, dU * sr
        g = la.solve(np.block([[K, c[:, None]], [c[None], np.zeros((1, 1))]]), np.r_[-S, 0], assume_a="sym")[:-1]   # centre of mass on the axis
        direct = float((W * (-r * P * q1 / 2 + (1 + A * w) * q1 * q1 / 2 + P * q2)).sum())
        return dict(B=float(2 * direct + S @ g), stiff_only=2 * direct, shift=float(.5 * (W * dU * dU).sum()), overlap=float(S @ z / np.linalg.norm(S) / np.linalg.norm(z)))
