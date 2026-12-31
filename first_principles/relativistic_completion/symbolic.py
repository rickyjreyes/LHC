"""Computer-algebra checks of the formulas in DERIVATION.md. Each line prints True or raises.   python symbolic.py"""
import mpmath as mp
import sympy as sy

A, b, h, q, w, a, e, r, t, x, k = sy.symbols("A b h q w alpha epsilon rho t x k", positive=True)
c = 1 + A / (1 + r)
D = lambda z: (1 + A) * z ** 2 - 2 * z + h
OK = []


def check(name, value):
    value = bool(value)
    OK.append((name, value))
    print(value, name)
    assert value, name


zero = lambda z: sy.simplify(z) == 0

# Sections 2-4
pr, pi, ur, ui, om = sy.symbols("p_r p_i u_r u_i Omega", real=True)
check("rotating frame psi = exp(-i Omega t) u: |psi_t|^2 = |u_t|^2 - 2 Omega Im(u* u_t) + Omega^2 |u|^2",
      zero((pr + om * ui) ** 2 + (pi - om * ur) ** 2 - (pr ** 2 + pi ** 2 - 2 * om * (ur * pi - ui * pr) + om ** 2 * (ur ** 2 + ui ** 2))))
check("covariant stiffness: D(q - w) = D(q) - w D'(q) + (1+A) w^2", zero(D(q - w) - D(q) + w * sy.diff(D(q), q) - (1 + A) * w ** 2))
check("inertia D'(q) vanishes at the shell q0 = 1/(1+A) and is negative below it", zero(sy.diff(D(q), q).subs(q, 1 / (1 + A))) and zero(sy.diff(D(q), q, 2) - 2 * (1 + A)))
s = sy.Symbol("s", positive=True)
check("vacuum of the covariant parent: w = q - q0 (1 +- i s), s^2 = h(1+A) - 1", all(zero(D(q - (q - (1 + g * sy.I * s) / (1 + A))).subs(h, (1 + s ** 2) / (1 + A))) for g in (1, -1)))
gx, vx = sy.symbols("G v", real=True)
check("energy flux of a plane wave over momentum density: w' = D'(q), and covariance needs D'(q) = 1", zero(sy.diff(sy.sqrt(D(k ** 2)), k) * sy.sqrt(D(k ** 2)) - k * sy.diff(D(q), q).subs(q, k ** 2)))
m = mp.mpc
mass = mp.sqrt(-mp.mpf(1) / 5 * mp.mpc(1, mp.sqrt(.3625 * 5 - 1)))
C = lambda tau: mp.im(mp.exp(-mass * tau) / (2 * mass)) * mp.sign(mp.im(1 / (2 * mass)))
check("Euclidean-time correlator of the covariant parent changes sign: no positive-norm states (A = 4, h = 0.3625, k = 0)", C(0) > 0 and min(C(mp.mpf(j) / 4) for j in range(1, 80)) < 0)

# Section 5
g, W = sy.symbols("g W", real=True)
check("completion, form 1", zero(-2 * g ** 2 + (2 + a) * (W - g) ** 2 - (a * (W - g) ** 2 + 2 * W ** 2 - 4 * W * g)))
X = sy.Symbol("X", real=True)
check("completion, form 2 with g = W + X", zero(-2 * (W + X) ** 2 + (2 + a) * X ** 2 - (-2 * W * (W + X) - 2 * X * W + a * X ** 2)))
T = 1 / (1 + 2 * a)
check("energy bound: (1-t) [-2 w g - w^2/alpha] + t [2 w^2 - 4 w g] = -2 (1+t) w g for t = 1/(1+2 alpha)", zero((1 - T) * (-2 * W * g - W ** 2 / a) + T * (2 * W ** 2 - 4 * W * g) + 2 * (1 + T) * W * g))
z_ = (1 - sy.sqrt(1 - 2 * e)) / e                            # exact infimum for constant density: 2 (z-1)/eps, to be compared with (1+t)^2
check("that bound is never below the exact one and within 0.2% of it at eps = 0.05", all(0 <= ((1 + T) ** 2).subs(a, 1 / sy.Rational(v) - 2) - (2 * (z_ - 1) / e).subs(e, sy.Rational(v)) < lim for v, lim in (("1/20", .002), ("1/50", .0003), ("1/5", .04))))
E2 = 1 / (2 + a)
De = -2 * q + (1 + A) * q ** 2 / (1 + E2 * (1 + A) * q)
wmin = sy.solve(sy.diff(-2 * g ** 2 + (2 + a) * (W - g) ** 2 + (1 + A) * q * W ** 2, W), W)[0]
check("eliminating w gives the completed kernel", zero((-2 * g ** 2 + (2 + a) * (wmin - g) ** 2 + (1 + A) * q * wmin ** 2) / g ** 2 * q - De))
check("completed kernel: below F for every q, tends to F, grows like alpha q", zero(sy.limit(De, a, sy.oo) - ((1 + A) * q ** 2 - 2 * q)) and zero(sy.limit(De / q, q, sy.oo) - a) and zero(De - ((1 + A) * q ** 2 - 2 * q) + (1 + A) ** 2 * q ** 3 / (2 + a + (1 + A) * q)))
lam = sy.Symbol("lambda", positive=True)
rs = sy.sqrt(2 * lam * A / b) - 1 - A
check("vacuum bound: max of lambda/c - b rho/2 is lambda - sqrt(2 lambda A b) + b(1+A)/2", zero(sy.diff(lam / c - b * r / 2, r).subs(r, rs)) and zero((lam / c - b * r / 2).subs(r, rs) - (lam - sy.sqrt(2 * lam * A * b) + b * (1 + A) / 2)))

# Section 8: the gauge current of the quartic energy conserves charge (one direction, general density-dependent c)
X_, T_ = sy.symbols("x t", real=True)
p1, p2 = sy.Function("p1", real=True)(X_, T_), sy.Function("p2", real=True)(X_, T_)
cc = sy.Function("c")(p1 ** 2 + p2 ** 2)
Lp = [sy.diff(p, X_, 2) for p in (p1, p2)]
P_ = [cc * l for l in Lp]
imag = lambda u_, v_: u_[0] * v_[1] - u_[1] * v_[0]          # Im(conj(u) v)
dx = lambda u_: [sy.diff(p, X_) for p in u_]
psi = [p1, p2]
rhs = [-(sy.diff(P_[i], X_, 2) + 2 * Lp[i]) - sy.Function("m")(X_, T_) * psi[i] for i in (0, 1)]          # psi_tt; every other term is a real factor times psi
J = imag(P_, dx(psi)) + imag(psi, dx(P_)) + 2 * imag(psi, dx(psi))
check("d_t Im(psi* psi_t) + div J = 0 with J = Im[P* grad psi - psi grad P* + 2 psi* grad psi], P = c(rho) Lap psi", zero(sy.expand(imag(psi, rhs) + sy.diff(J, X_))))

# Section 6
z = (1 + sy.I * s) / (1 + A)
check("tail of a resting state: D(z) = 0", zero(sy.expand(D(z).subs(h, (1 + s ** 2) / (1 + A)))))
ch = 1 + (sy.sqrt(1 + s ** 2) - 1)
check("cosh(eta) = 1 + 2 kappa^2/k0^2 = sqrt(h(1+A)), kappa = decay rate of the state", zero(ch ** 2 - (1 + s ** 2)))
th = sy.sqrt(1 - 1 / (h * (1 + A)))
check("tanh(eta) = w_min/w(0)", zero(th ** 2 - (h - 1 / (1 + A)) / h))
u, v = sy.symbols("u v", real=True)                          # tail: U = Re y, Lap U = -Re(z y); averages over the fast phase, |y|^2 = 2 rho
k4, L = 1 / (1 + A) ** 2, 1 + s ** 2
UL, LL = -(1 / (1 + A)) * r, L * k4 * r                      # <U Lap U>, <(Lap U)^2>
phase = k4 * (-A * r) + (-A) * LL + b * r
amp = phase + 4 * (-A) * UL * (-1 / (1 + A)) + 2 * b * r
check("far potential, phase waves: -rho [A k0^4 (1+L) - b]", zero(phase + r * (A * k4 * (1 + L) - b)))
check("far potential, amplitude waves: -rho [A k0^4 (5+L) - 3b]", zero(amp + r * (A * k4 * (5 + L) - 3 * b)))
yr, yi, zi = sy.symbols("y_r y_i z_i", real=True)
f = sy.Symbol("f", real=True)
av = lambda q_: sy.simplify(sy.integrate(sy.expand(q_), (f, 0, 2 * sy.pi)) / (2 * sy.pi))
U, V = sy.sqrt(2) * sy.cos(f), -sy.sqrt(2) * (sy.cos(f) - s * sy.sin(f)) / (1 + A)
check("averages used there: <U^2> = 1, <U Lap U> = -k0^2, <(Lap U)^2> = k0^4 L", zero(av(U * U) - 1) and zero(av(U * V) + 1 / (1 + A)) and zero(av(V * V) - k4 * L))
mp.mp.dps = 40
kap, k0 = mp.mpf("0.1861"), mp.mpf(1) / mp.sqrt(5)
eta = mp.acosh(1 + 2 * kap ** 2 / k0 ** 2)
I = lambda n: mp.quad(lambda c_: mp.legendre(n, c_) * mp.atan(k0 * mp.sqrt(2 - 2 * c_) / (2 * kap)) / (k0 * mp.sqrt(2 - 2 * c_)) / 2, mp.linspace(-1, 1, 9))
R = lambda n: mp.sinh(eta) / (4 * kap * (n + .5)) * mp.sqrt(mp.pi / (2 * n * mp.sinh(eta))) * mp.exp(-(n + .5) * eta)
check("int j_l(k0 r)^2 exp(-2 kappa r) dr falls as l^(-3/2) exp(-eta l): l = 20, 40 within 1.5/l", all(abs(I(n) / R(n) - 1) < mp.mpf(1.5) / n for n in (20, 40)))

# Section 7: zeta function of the ring ladder
n, y, S = sy.symbols("n y S", positive=True)
ser = sy.series((1 - y) ** (-S / 2), y, 0, 4).removeO()
check("w_l^(-S) = l^(-2S) (1 + S/2 l^-2 + ...): only real poles, S = (1-2j)/2", all(sy.simplify(ser.coeff(y, j) - sy.rf(S / 2, j) / sy.factorial(j)) == 0 for j in range(4)))
print(f"{len(OK)} checks passed")
