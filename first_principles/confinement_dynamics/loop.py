"""Closed rings of the closure functional in motion.

Two time laws written down in the corpus are used, both with the closure functional F as the static energy (units of closure.py, time scaled so that the
kinetic coefficient is 1):
    second order:  L = |psi_t|^2 - F - m0^2 |psi|^2       (Geometry of Resonance, eq. 504)      psi_tt = -dF/dpsi* - m0^2 psi
    first order:   L = -Im(psi* psi_t) - F            (independent Hamiltonian model)         i psi_t = dF/dpsi*
A static ring of the second-order law has m0^2 = -nu, and its frequencies are omega^2 = eigenvalues of the second variation of F + m0^2 M.
Grid: half space z > 0, annulus around the ring, eighth-order differences, banded Cholesky factors.
"""
import numpy as np
import scipy.linalg as la
import scipy.sparse as sp
import scipy.sparse.linalg as sl
from scipy.linalg.blas import dtbsv

from closure import Tube, descend

W8 = [-205 / 72, 8 / 5, -1 / 5, 8 / 315, -1 / 560]


def second(N, h):
    return sp.diags([np.full(N - abs(j), W8[abs(j)] / h ** 2) for j in range(-4, 5)], range(-4, 5)).tocsr()


class Factor:
    """Cholesky factor of a banded positive matrix: H = L L^T."""

    def __init__(s, H):
        H = sp.tril(H.tocsr()).tocoo()
        s.N, s.w = H.shape[0], int((H.row - H.col).max())
        a = np.zeros((s.w + 1, s.N), order="F")
        np.add.at(a, (H.row - H.col, H.col), H.data)
        s.L = np.asfortranarray(la.cholesky_banded(a, lower=True, overwrite_ab=True, check_finite=False))

    def lo(s, x): return dtbsv(s.w, s.L, x, lower=1)
    def up(s, x): return dtbsv(s.w, s.L, x, lower=1, trans=1)
    def __call__(s, x): return s.up(s.lo(x))


class Ring:
    """psi = U(r,z) e^{i n phi}, U real and even in z."""

    def __init__(s, n, A, b, R0, inner=28., outer=28., Z=26., h=.55):
        s.n, s.A, s.b, s.h, s.R0 = n, A, b, h, R0
        s.r0 = max(0., R0 - inner)
        s.Nr, s.Nz = int(round((R0 + outer - s.r0) / h)), int(Z / h)
        s.R, s.Z = np.meshgrid(s.r0 + (np.arange(s.Nr) + .5) * h, (np.arange(s.Nz) + .5) * h, indexing="ij")
        s.r, s.dv, s.L = s.R.ravel(), 4 * np.pi * h * h, s.lap(n, 1)

    def lap(s, m, parity):
        F = second(2 * s.Nz, s.h)
        z = F[s.Nz:, s.Nz:] + parity * F[s.Nz:, :s.Nz][:, ::-1]
        r = second(s.Nr, s.h) + sp.diags([(.25 - m * m) / s.R[:, 0] ** 2], [0])
        return (sp.kron(r, sp.eye(s.Nz)) + sp.kron(sp.eye(s.Nr), z)).tocsc()

    def dot(s, p, q): return float(p @ q) * s.dv

    def slope(s, v, grad=True):
        rho, l = v * v / s.r, s.L @ v
        w = 1 / (1 + rho)
        E = float(((1 + s.A * w) * l * l + 2 * v * l + s.b / 2 * rho * v * v).sum()) * s.dv
        return (E, s.L @ ((1 + s.A * w) * l) + 2 * l - s.A * w * w * l * l / s.r * v + s.b * rho * v) if grad else E

    def solve(s, M, steps=1500, tol=1e-8):
        I = sp.eye(s.Nr * s.Nz)
        Q = s.L + I / (1 + s.A)
        P = Factor((1 + s.A / 2) * (Q @ Q) + .3 * I)
        u = (np.exp(-((s.R - s.R0) ** 2 + s.Z ** 2) / 10) * np.sqrt(s.R)).ravel()
        s.v, s.o = descend(u, M, lambda x: s.slope(x, False), s.slope, P, s.dot, steps, tol)
        s.M, s.rad = M, 1 / s.mean(1 / s.r)
        return s.o

    def tune(s, nu, M, steps=6):
        """The ring whose multiplier is nu: the norm is not chosen but follows from m0^2 = -nu."""
        for _ in range(steps):
            s.solve(M)
            H = s.hessian(0, 1).tocsr()
            z = sl.spsolve(H.tocsc(), s.v)
            d = (nu - s.o["nu"]) * 2 * s.dot(s.v, z)
            M += float(np.clip(d, -.1 * M, .1 * M))
            if abs(d) < 1e-6 * M:
                break
        return s.solve(M)

    def mean(s, f):
        q = s.v * s.v
        return float((q * f).sum() / q.sum())

    def hessian(s, l, parity):
        """Second variation of F - nu M, norm not fixed. l = 0: amplitude part. l > 0: e^{i(n+l)phi} and e^{i(n-l)phi}, interleaved."""
        v, D = s.v, lambda x: sp.diags([x], [0])
        U, V = v / np.sqrt(s.r), (s.L @ v) / np.sqrt(s.r)
        w = 1 / (1 + U * U)
        c, e, g = -s.A * w * w * U * V, 2 * s.A * w ** 3 * U * U * V * V + s.b * U * U, -s.o["nu"] - s.A * w * w * V * V + s.b * U * U
        H = lambda X: X @ D(1 + s.A * w) @ X + 2 * X + D(g)
        P, Q = s.lap(s.n + l, parity), s.lap(s.n - l, parity)
        if l == 0:
            return H(P) + 2 * (D(c) @ P + P @ D(c)) + D(2 * e)
        pq = D(c) @ Q + P @ D(c) + D(e)
        a, d = H(P) + D(c) @ P + P @ D(c) + D(e), H(Q) + D(c) @ Q + Q @ D(c) + D(e)
        N = len(v)
        i = np.r_[2 * np.arange(N), 2 * np.arange(N) + 1]
        X = sp.bmat([[a, pq], [pq.T, d]]).tocoo()
        return sp.coo_matrix((X.data, (i[X.row], i[X.col])), shape=(2 * N, 2 * N)).tocsr()

    def levels(s, l, parity, k=2, shift=1e-3):
        """Lowest eigenvalues of the second variation = omega^2 for a static ring."""
        H = s.hessian(l, parity)
        for c in (shift, .02, .3):
            try:
                f = Factor(H + c * sp.eye(H.shape[0]))
                break
            except la.LinAlgError:
                continue
        N = H.shape[0]
        return np.sort(1 / sl.eigsh(sl.LinearOperator((N, N), matvec=f, dtype=float), k=k, which="LA", return_eigenvectors=False, tol=1e-11) - c).tolist()

    def mode(s, l, parity, shift=1e-3):
        """Lowest mode with its shape."""
        H = s.hessian(l, parity)
        f, N = Factor(H + shift * sp.eye(H.shape[0])), H.shape[0]
        a, v = sl.eigsh(sl.LinearOperator((N, N), matvec=f, dtype=float), k=1, which="LA", tol=1e-11)
        return float(1 / a[0] - shift), v[:, 0]

    def turning(s, l, parity, Omega=None, k=6):
        """Frequencies of a stable ring that turns its phase. First-order law (Omega None): omega S x = H x, S = +1 and -1 on the two sidebands.
        Second-order law: omega^2 x + 2 Omega omega S x = H x. With H = L L^T both become symmetric problems, so every frequency is real when H > 0."""
        H = s.hessian(l, parity)
        N, f = H.shape[0], Factor(H)
        S = np.tile([1., -1.], N // 2)
        C = lambda z: f.lo(S * f.up(z))
        if Omega is None:
            x = sl.eigsh(sl.LinearOperator((N, N), matvec=C, dtype=float), k=k, which="LM", return_eigenvectors=False, tol=1e-10)
        else:
            T = lambda y: np.r_[2 * Omega * C(y[:N]) + f.lo(y[N:]), f.up(y[:N])]
            x = sl.eigsh(sl.LinearOperator((2 * N, 2 * N), matvec=T, dtype=float), k=k, which="LM", return_eigenvectors=False, tol=1e-10)
        return sorted((1 / x).tolist(), key=abs)


def constants(A, b, m, lo, hi):
    """Straight-tube constants without grid error: two grids, error proportional to h^2 removed."""
    x, y = (on_grid(A, b, m, lo, hi, h) for h in (.2, .1))
    d = {k: x[k] if x[k] == y[k] else (4 * y[k] - x[k]) / 3 for k in x}
    d["g"], d["beta"], d["c2"] = d["mu"] * d["q"] ** 2 / d["N"], d["B"] / 2 / d["N"], d["e_s"] / 2 / d["mu"]
    return d


def on_grid(A, b, m, lo, hi, h):
    """Everything the loop dynamics needs, from the straight tube alone: line norm mu, phase rate q, stiffness B, transverse gradient N, tension stiffness e_s."""
    T, d = Tube(A, b, h, 22.), .01
    o, v = T.length(m, lo, hi, 9)
    z, mu, q = T.bend(v, o["nu"], o["q"]), o["mu"], o["q"]
    e = {(i, j): T.solve(mu * (1 + i * d), q * (1 + j * d), v)[1] for i in (-1, 0, 1) for j in (-1, 0, 1)}
    mm, qq = (e[1, 0] + e[-1, 0] - 2 * e[0, 0]) / (mu * d) ** 2, (e[0, 1] + e[0, -1] - 2 * e[0, 0]) / (q * d) ** 2
    mq = (e[1, 1] + e[-1, -1] - e[1, -1] - e[-1, 1]) / 4 / (mu * q * d * d)
    N = z["shift"]
    es = qq - mq ** 2 / mm
    return dict(A=A, b=b, m=m, lam=o["lam"], mu=mu, q=q, nu=o["nu"], G=o["G"], B=z["B"], N=N, e_mm=mm, e_mq=mq, e_qq=qq, e_s=es, g=mu * q * q / N, beta=z["B"] / 2 / N, c2=es / 2 / mu)
