"""Computer-algebra checks of the identities used in DERIVATION.md. python symbolic.py"""
import sympy as sp

A, b, r, t, x = sp.symbols("A b rho t x", positive=True)
out = {}

# Theorem 1: e(rho) = min over wavenumber of the density of a uniform wave, and its minimum over rho
K = sp.symbols("K", positive=True)                                    # K = k^2
f = (1 + A / (1 + r)) * K ** 2 - 2 * K + b * r / 2
e = sp.simplify(f.subs(K, sp.solve(sp.diff(f, K), K)[0]))
out["uniform wave: e = -(1+rho)/(1+rho+A) + b rho/2"] = sp.simplify(e + (1 + r) / (1 + r + A) - b * r / 2) == 0
out["e is strictly convex in rho"] = sp.simplify(sp.diff(e, r, 2) - 2 * A / (1 + r + A) ** 3) == 0
out["slope at rho = 0 is b/2 - A/(1+A)^2"] = sp.simplify(sp.diff(e, r).subs(r, 0) - b / 2 + A / (1 + A) ** 2) == 0
rs = sp.sqrt(2 * A / b) - 1 - A
out["stationary density sqrt(2A/b) - 1 - A"] = sp.simplify(sp.diff(e, r).subs(r, rs)) == 0
out["bulk energy -1 + sqrt(2Ab) - b(1+A)/2"] = sp.simplify(e.subs(r, rs) + 1 - sp.sqrt(2 * A * b) + b * (1 + A) / 2) == 0
a4, a2, be, kr, dr = sp.symbols("a4 a2 beta kr dr", positive=True)
crit = (A / (1 + A) ** 2 - b / 2).subs({A: kr / (a4 * dr ** 2), b: 4 * be * dr ** 2 * a4 / a2 ** 2})
out["in the original coefficients: kr a2^2 > 2 beta (a4 dr^2 + kr)^2"] = sp.simplify(crit * (a4 * dr ** 2 + kr) ** 2 * a2 ** 2 / (a4 * dr ** 2) - (kr * a2 ** 2 - 2 * be * (a4 * dr ** 2 + kr) ** 2)) == 0

# Theorem 5: the Laplacian around a circle, X towards the centre
k, X, q = sp.symbols("kappa X q", real=True)
U = sp.Function("U")(X)
R = 1 / k
rad = R - X
full = -sp.diff(U, X) / rad - (q * R) ** 2 / rad ** 2 * U
ser = sp.series(full, k, 0, 3).removeO()
out["ring Laplacian to second order in curvature"] = sp.simplify(sp.expand(ser - (-q ** 2 * U - k * (sp.diff(U, X) + 2 * q ** 2 * X * U) - k ** 2 * (X * sp.diff(U, X) + 3 * q ** 2 * X ** 2 * U)))) == 0

# Theorem 6: second variation of int f(kappa) ds about the balanced circle, f = kappa f'
th, ep, Rr = sp.symbols("theta epsilon R", positive=True)
f0, f1, f2, B, G, p, c = sp.symbols("f0 f1 f2 B G p c")


def second(X_, Y_, Z_):
    g = sp.Matrix([X_, Y_, Z_])
    d, dd = g.diff(th), g.diff(th, 2)
    s2, w = sp.expand(d.dot(d)), d.cross(dd)
    ds = sp.series(sp.sqrt(s2), ep, 0, 3).removeO()
    ka = sp.series(sp.sqrt(sp.simplify(w.dot(w) / s2 ** 3)), ep, 0, 3).removeO()
    dk = sp.expand(ka - 1 / Rr)
    return sp.expand(sp.expand((f0 + f1 * dk + f2 * dk ** 2 / 2) * ds)).coeff(ep, 2).subs(f0, f1 / Rr)


def total(e_): return sp.integrate(sp.expand(sp.expand_trig(sp.expand(e_))), (th, 0, 2 * sp.pi))


ok_in, ok_out, ok_tw = [], [], []
for l in range(1, 6):
    u = sp.cos(l * th)
    ok_in.append(sp.simplify(total(second((Rr + ep * u) * sp.cos(th), (Rr + ep * u) * sp.sin(th), 0)) - sp.pi * f2 * (l * l - 1) ** 2 / (2 * Rr ** 3)) == 0)
    ok_out.append(sp.simplify(total(second(Rr * sp.cos(th), Rr * sp.sin(th), ep * u)) - sp.pi * f1 * l * l * (l * l - 1) / (2 * Rr ** 2)) == 0)
    if 2 <= l <= 4:                                                    # corkscrew: total torsion to second order
        g = sp.Matrix([(Rr + ep * p * u) * sp.cos(th), (Rr + ep * p * u) * sp.sin(th), ep * c * sp.sin(l * th)])
        d, dd, d3 = (g.diff(th, j) for j in (1, 2, 3))
        w = d.cross(dd)
        tau = sp.series(sp.expand(w.dot(d3)) * sp.series(1 / sp.expand(w.dot(w)), ep, 0, 3).removeO() * sp.series(sp.sqrt(sp.expand(d.dot(d))), ep, 0, 3).removeO(), ep, 0, 3).removeO()
        T = sp.simplify(total(sp.expand(tau).coeff(ep, 2)))
        H = sp.hessian(sp.pi * B / (2 * Rr ** 3) * ((l * l - 1) ** 2 * p ** 2 + l * l * (l * l - 1) * c ** 2) + G * T, (p, c))
        ok_tw.append(sp.simplify(H.det().subs(G, sp.sqrt(l * l - 1) * B / Rr)) == 0)
out["in-plane second variation pi f'' (l^2-1)^2 / 2R^3, l = 1..5"] = all(ok_in)
out["out-of-plane second variation pi f' l^2(l^2-1) / 2R^2, l = 1..5"] = all(ok_out)
out["twist threshold |G| R/B = sqrt(l^2-1), l = 2..4; sqrt 3 comes first"] = all(ok_tw)

# Theorem 7: [H, x_a] phi for H = -d2/ds2 + V, summed over the coordinates of the curve
s = sp.symbols("s")
ph, xs = sp.Function("phi")(s), [sp.Function(n)(s) for n in "xyz"]
com = [-sp.diff(y * ph, s, 2) + y * sp.diff(ph, s, 2) for y in xs]
want = sum(sp.diff(y, s, 2) ** 2 for y in xs) * ph ** 2 + 4 * sum(sp.diff(y, s) ** 2 for y in xs) * sp.diff(ph, s) ** 2 + 4 * sum(sp.diff(y, s, 2) * sp.diff(y, s) for y in xs) * ph * sp.diff(ph, s)
out["sum |[H,x]phi|^2 = kappa^2 phi^2 + 4 phi'^2 (the cross term is (|x'|^2)' = 0)"] = sp.simplify(sp.expand(sum(z ** 2 for z in com) - want)) == 0

# Theorem 8: residues of 1/P cancel for degree >= 2
z = sp.symbols("z1:5")
for n in (2, 3, 4):
    P = sp.prod([x - y for y in z[:n]])
    out[f"residues of 1/P add to zero, degree {n}"] = sp.simplify(sum(1 / sp.diff(P, x).subs(x, y) for y in z[:n])) == 0

if __name__ == "__main__":
    for name, ok in out.items():
        print("PASS" if ok else "FAIL", name)
    raise SystemExit(not all(out.values()))
