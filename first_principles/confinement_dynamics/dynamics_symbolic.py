"""Computer-algebra checks of the identities used in DYNAMICS.md. python dynamics_symbolic.py"""
import sympy as sp

R, N, mu, q, B, es, l, w, ep, a, c, d, z = sp.symbols("R N mu q B e_s l omega epsilon a c d z", positive=True)
emm, emq, em, eq, ph = sp.symbols("e_mm e_mq e_m e_q phi", real=True)
S, C = sp.sin(l * ph), sp.cos(l * ph)
out = {}


def around(e):
    """Mean over the loop of a quadratic form in cos(l phi), sin(l phi), l >= 1."""
    e = sp.expand(e).subs({S ** 2: sp.Rational(1, 2), C ** 2: sp.Rational(1, 2)})
    return sp.simplify(e.subs(S * C, 0))


cut = lambda x: sp.series(x, ep, 0, 3).removeO()
n0, turns = mu * R, q * R                                             # norm per angle and winding: mu and q are the values on the undisturbed ring
e0 = mu * em + q * eq + B / (2 * R ** 2)                              # balance: the loop neither grows nor shrinks

# Displacement in the plane (radial a cos), phase (c sin), norm per angle (d cos)
r = R + ep * a * C
ds = sp.sqrt(r ** 2 + sp.diff(r, ph) ** 2)
kap = (r ** 2 + 2 * sp.diff(r, ph) ** 2 - r * sp.diff(r, ph, 2)) / ds ** 3
dm, dq = cut((n0 + ep * d * C) / ds - mu), cut((turns + ep * sp.diff(c * S, ph)) / ds - q)
eqq = es + emq ** 2 / emm                                             # e_s: stiffness against stretching the phase once the norm has adjusted
line = (e0 + em * dm + eq * dq + emm * dm ** 2 / 2 + emq * dm * dq + eqq * dq ** 2 / 2) * cut(ds) + B / 2 * cut(kap ** 2) * cut(ds)
E2 = sp.expand(around(sp.expand(line).coeff(ep, 2)))
out["balance removes every first-derivative term of e(mu,q)"] = sp.simplify(E2.coeff(em)) == 0 and sp.simplify(E2.coeff(eq)) == 0

# Second-order law at rest: kinetic energy N x_t^2 + mu th_t^2 per length; the norm follows without delay
Ea = sp.simplify(E2.subs(d, sp.solve(sp.diff(E2, d), d)[0]))
H, K = sp.hessian(Ea, (a, c)), sp.diag(N * R, mu * R)
L = sp.symbols("Lambda")
P = sp.Poly(sp.expand((H - L * K).det()), L)
A2, A1, A0 = P.coeff_monomial(L ** 2), P.coeff_monomial(L), P.coeff_monomial(1)
g = mu * q ** 2 / N
thin = lambda x, p: sp.simplify(sp.limit(sp.together(x * R ** p), R, sp.oo))
out["in-plane bending: B l^2 (l^2-1)^2 / 2N(l^2+g) R^4"] = sp.simplify(thin(-A0 / A1, 4) - B * l ** 2 * (l ** 2 - 1) ** 2 / (2 * N * (l ** 2 + g))) == 0
out["lengthwise: e_s (l^2+g) / 2 mu R^2 with g = mu q^2 / N"] = sp.simplify(thin(-A1 / A2, 2) - es * (l ** 2 + g) / (2 * mu)) == 0
fast = sp.Matrix([q / sp.sqrt(N), -l / sp.sqrt(mu)])                  # mass-weighted direction of the lengthwise mode (sideways, along the loop)
W = sp.simplify(sp.Matrix(2, 2, lambda i, j: thin(H[i, j] / sp.sqrt(K[i, i] * K[j, j]), 2)))
out["lengthwise polarization: along l^2/(l^2+g), sideways g/(l^2+g)"] = all(sp.simplify(x) == 0 for x in W * fast - es * (l ** 2 + g) / (2 * mu) * fast) and sp.simplify(fast[0] ** 2 / fast.dot(fast) - g / (l ** 2 + g)) == 0
slow = sp.Matrix([l / sp.sqrt(mu), q / sp.sqrt(N)])
out["in-plane bending keeps the phase spacing: polarizations swapped"] = all(sp.simplify(x) == 0 for x in W * slow)

# Displacement out of the plane (z cos)
G = sp.Matrix([R * sp.cos(ph), R * sp.sin(ph), ep * z * C])
g1, g2, g3 = (G.diff(ph, j) for j in (1, 2, 3))
s2, cr = sp.simplify(g1.dot(g1)), g1.cross(g2)
dz = cut(sp.sqrt(s2))
Eo = around(sp.expand((e0 + em * cut(n0 / sp.sqrt(s2) - mu) + eq * cut(turns / sp.sqrt(s2) - q)) * dz + B / 2 * cut(sp.simplify(cr.dot(cr)) / s2 ** 3) * dz).coeff(ep, 2))
out["out-of-plane bending: B l^2 (l^2-1) / 2N R^4, exact in the loop action"] = sp.simplify(sp.diff(Eo, z, 2) / (N * R) - B * l ** 2 * (l ** 2 - 1) / (2 * N * R ** 4)) == 0
tau = sp.simplify(sp.diff(sp.simplify(cr.dot(g3)), ep).subs(ep, 0) / sp.simplify(cr.dot(cr)).subs(ep, 0))
out["out-of-plane mode l twists the loop by l(l^2-1) z / R^2; a tilt does not"] = sp.simplify(tau - l * (l ** 2 - 1) * z * S / R ** 2) == 0
Eb, Mz = 2 * sp.pi * R * B / (2 * R ** 2), 2 * N * 2 * sp.pi * R
out["omega^2 = 2 l^2 (l^2-1) E_bend / M_axis R^2"] = sp.simplify(2 * l ** 2 * (l ** 2 - 1) * Eb / Mz / R ** 2 - B * l ** 2 * (l ** 2 - 1) / (2 * N * R ** 4)) == 0

up, flat = l ** 2 * (l ** 2 - 1), l ** 2 * (l ** 2 - 1) ** 2 / (l ** 2 + sp.Symbol("g"))
rel = (l ** 2 - 1) / (flat / up) - l ** 2
out["(l^2-1)/x_l - l^2 = g for x_l = in-plane / out-of-plane, so 8/x_3 - 3/x_2 = 5"] = sp.simplify(rel - sp.Symbol("g")) == 0
A, k2, m2 = sp.symbols("A K m2", positive=True)
out["weak waves: (1+A)k^4 - 2k^2 + m0^2 = (1+A)(k^2 - 1/(1+A))^2 + m0^2 - 1/(1+A)"] = sp.expand((1 + A) * k2 ** 2 - 2 * k2 + m2 - (1 + A) * (k2 - 1 / (1 + A)) ** 2 - m2 + 1 / (1 + A)).simplify() == 0

# Turning phase, or first-order law: kinetic term -rho (phase rate at a fixed point), phase rate = th_t - q T.G_t. Waves e^{i(l phi - omega t)}
j = sp.I
x1, y1 = sp.symbols("x1 y1")


def first_order(kind):
    """Determinant of the linear equations, slow branch at large R, as omega R^3."""
    om = sp.symbols("Omega_3")                                        # omega = om / R^3
    if kind == "up":
        M = sp.Matrix([[B * l ** 2 * (l ** 2 - 1) / R ** 3 - 2 * mu * q * l * om / R ** 3]])
    else:
        # fields a (radial), c (phase), d (norm per angle), amplitudes of e^{i l phi}. a and d as cos, c as sin -> c = i c' in complex form
        E = sp.hessian(E2, (a, c, d)) * 2                             # E2 is a mean over cos^2 = 1/2
        U = sp.diag(1, -j, 1)                                         # cos -> 1, sin -> -i
        M = U.inv().H * E * U.inv()
        k = sp.zeros(3)
        k[0, 0] = -2 * mu * q * l * om / R ** 3                       # from +N q xi_phi xi_t / R per angle
        k[1, 2], k[2, 1] = -j * om / R ** 3, j * om / R ** 3          # from -nu th_t
        M = M + k
    D = sp.numer(sp.together(M.det()))
    top = sp.Poly(sp.expand(D), R).coeffs()[0]
    return sp.simplify(sp.solve(top, om)[0])


want = B * l * (l ** 2 - 1) / (2 * mu * q)
out["turning ring, out of plane: omega = B l(l^2-1) / 2 mu q R^3"] = sp.simplify(first_order("up") - want) == 0
out["turning ring, in plane: the same frequency"] = sp.simplify(first_order("flat") - want) == 0

# Numbers handed to the scale-winding equation
f = lambda m: m ** 2 * (m ** 2 - 1)
out["resting ring: second to first out-of-plane level = 6, so k = 4 pi / ln 6"] = sp.Rational(f(3), f(2)) == 6
out["turning ring: second to first frequency = 4, so k = 2 pi / ln 4"] = sp.Rational(3 * 8, 2 * 3) == 4

# Charge: E = E0 + Q^2 / 4M is least at Q = 0; at fixed J = nQ and E = n g + C/n the best n gives E^2 = alpha J + 2 g C
Q, M0, E0, Q1, g1_, Cb, J = sp.symbols("Q M E_0 Q_1 g_1 C J", positive=True)
out["at given shape the uncharged state is lowest"] = sp.diff(E0 + Q ** 2 / 4 / M0, Q).subs(Q, 0) == 0 and sp.diff(E0 + Q ** 2 / 4 / M0, Q, 2) == 1 / (2 * M0)
nn = sp.sqrt(J / Q1)
out["spinning rings: E^2 = (g^2/Q1) J + 2 g C + O(1/J)"] = sp.limit(sp.expand((nn * g1_ + Cb / nn) ** 2 - g1_ ** 2 / Q1 * J - 2 * g1_ * Cb), J, sp.oo) == 0

if __name__ == "__main__":
    for name, ok in out.items():
        print("PASS" if ok else "FAIL", name)
    raise SystemExit(not all(out.values()))
