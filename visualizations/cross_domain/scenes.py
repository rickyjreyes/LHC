"""The six scenes. Geometry is data or a formula; only light, material and camera are artistic.

    blender-python scenes.py 1 [scale] [samples]        samples 0 writes the label positions only
"""
import math
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
from stage import C, COL, Stage, ramp  # noqa: E402

W, H = 3840, 2880
D = {n: np.load(HERE / f"derived/fig{n}.npz") for n in (1, 2, 3, 4, 5)}


def runs(keep):
    e = np.flatnonzero(np.diff(np.r_[0, np.asarray(keep).astype(int), 0]))
    return list(zip(e[::2], e[1::2]))


def one():
    """CMS. One lamella per file, then the 12 new files refitted with looser backgrounds, coming towards the viewer"""
    d, s = D[1], Stage("fig1", .05)
    X = lambda x: (x - math.log(2)) / math.log(60) * 13 - 6.5                  # noqa: E731
    x, keep = X(d["x"]), d["keep"]
    mat = s.material(rough=.42, coat=.25, emit=.10)
    gain, floor = .42, -1.15
    stops = lambda v: ramp(v, [(p, rgbhex(c)) for p, c in ((-2.4, "#102a86"), (-1, "#3560d0"), (-.1, "#59607a"), (.35, "#7a6b58"), (1.2, "#e8912a"), (3, "#ffc65c"), (5.5, "#ffeec2"))])  # noqa: E731
    rows = [(str(l), r) for l, r in zip(d["labels"], d["rows"])]
    order = [("d", int(g), v) for g, v in zip(d["degrees"][::-1], d["loose"][::-1]) if g > 7]
    order += [("n", l, v) for l, v in rows[4:][::-1]] + [("h", l, v) for l, v in rows[:4][::-1]]
    y, last, ys = 0., "d", {}
    for kind, label, v in order:
        if kind != last:
            y += .62
            last = kind
        ys[kind, label] = y
        for i, j in runs(keep):
            if j - i > 2:
                z = np.clip(v[i:j], -2.7, 6.2) * gain
                s.slab(x[i:j], z, y, .30, floor, mat, stops(v[i:j]))
        y += .43
    beam = s.material(emit=5, colour="aqua")
    for n, c in enumerate(d["crests"]):
        cx = X(math.log(c))
        z = 2.6
        s.mark(**{f"crest{n}": (cx, y + .5, z)})
        s.tube([(cx, -.45, floor + .03), (cx, y + .5, floor + .03)], .022, beam, sides=8)
        s.tube([(cx, y + .5, floor + .03), (cx, y + .5, 2.6)], .022, beam, sides=8)
    s.floor(floor, .22)
    for (k, l), v in ys.items():
        s.mark(**{f"row_{k}_{l}": (6.62, v + .15, floor), f"left_{k}_{l}": (-6.62, v + .15, floor)})
    for a, m in (("jpsi", 3.1), ("psi2", 3.7), ("ups", 10), ("z", 89.4)):
        s.mark(**{a: (X(math.log(m)), -.1, floor)})
    for m in (2, 5, 10, 20, 50, 120):
        s.mark(**{f"m{m}": (X(math.log(m)), -.35, floor)})
    s.area((-13, 9, 9), (0, 6, 0), 5, 2600, (1, .86, .68))
    s.area((12, 13, 8), (1, 6, 0), 6, 1500, (.55, .7, 1))
    s.area((0, -9, 9), (0, 4, 0), 8, 620, (.8, .88, 1))
    s.camera((-4.6, -15.2, 11.6), (.15, 4.0, -.75), 47, shift=(0, .02))
    return s


def rgbhex(h):
    from stage import rgb
    return rgb(h)


def two():
    """An even helix (the wave) and, on its own axis in front, the published resonances: both are curves in a plane swept along ln q2"""
    d, s = D[2], Stage("fig2", .05)
    q = np.log(d["q2"])
    SX, Y0, R, f, Z = 3.9, -3.7, 1.45, .7, 1.9
    X = lambda v: (v - math.log(22)) * SX                                       # noqa: E731
    k, ph = float(d["k0"]), float(d["wave_phase"])
    u = np.linspace(math.log(.1), math.log(22), 1800)
    a = k * u + ph
    helix = np.c_[X(u), -R * np.sin(a), Z + R * np.cos(a)]
    s.tube(helix, .075, s.material(rough=.16, coat=.6, emit=.42, colour=rgbhex("#efe3c8")), sides=20)
    t = np.linspace(0, 2 * np.pi, 97)
    A, B = np.meshgrid(np.linspace(X(u[0]), X(u[-1]), 60), t, indexing="ij")
    s.sheet(A, R * np.cos(B), Z + R * np.sin(B), s.halo(rgbhex("#8b7f68"), .55, .25, .0))
    c = d["broad"]
    P = np.c_[X(q), Y0 - f * c.imag, f * c.real]
    m = np.abs(c)
    heat = ramp(m, [(0, rgbhex("#8a2a1e")), (.3, rgbhex("#c33a22")), (1.2, rgbhex("#ff5a3c")), (2.5, rgbhex("#ffc2a3"))])
    s.tube(P, .034 + .042 * np.clip(m, 0, 1.6), s.material(rough=.28, coat=.6, emit=1., emit_attr=True), np.c_[heat, .35 + .8 * np.clip(m / 2.4, 0, 1)], sides=18)
    axis = s.material(emit=.6, colour="slate")
    for y, z in ((0, Z), (Y0, 0)):
        s.tube([(X(u[0]), y, z), (X(u[-1]) + .5, y, z)], .010, axis, sides=8)
    ring = s.material(emit=.7, colour=rgbhex("#ff8f73"))
    for j, v in enumerate(d["states"]):
        x = X(math.log(v))
        s.tube(np.c_[np.full(97, x), Y0 + 1.72 * np.cos(t), 1.72 * np.sin(t)][:-1], .010, ring, sides=8, closed=True)
        s.mark(**{f"state{j}": (x, Y0, 1.72)})
    floor = -2.1
    s.floor(floor, .16)
    for v in (.1, .3, 1, 3, 8, 14, 22):
        x = X(math.log(v))
        s.tube([(x, Y0 - 1.9, floor + .01), (x, 1.9, floor + .01)], .010, axis, sides=6)
        s.mark(**{f"q{v:g}": (x, Y0 - 2.1, floor)})
    i = int(np.argmin(abs(u - math.log(3.2))))
    s.mark(helix=(X(math.log(3.2)), 0, Z + R), start=helix[0], quiet=(X(math.log(3)), Y0, 0), start0=(X(u[0]), Y0, 0), coil=(X(math.log(17)), Y0, -1.2))
    s.area((-6, -10, 8), (-6, -1, 0), 6, 1500, (1, .87, .74))
    s.area((3, 8, 7), (-4, 0, 0), 5, 1500, (.5, .65, 1))
    s.area((5, -9, 3), (-1, Y0, 0), 3, 260, (1, .85, .8))
    s.camera((3.4, -17.4, 6.6), (-7.6, -.9, .35), 34, shift=(0, .0))
    return s


def shell(s, centre, x, ratio, k, phase, hue, R=2.5, relief=.30, weight=None, holes=None, spin=0., ghost=False, lift=.55):
    """Logarithmic shell. One whorl multiplies the observable by W = exp(2 pi / k), and neighbouring whorls touch.

    Radius of the coil: R W^((theta - theta_max) / 2 pi), tube / coil radius (W - 1) / (W + 1). The ribs are the
    measured excess over the smooth background, scaled to the 95th percentile of its size.
    """
    th = np.linspace(k * x[0], k * x[-1], 1500 if k < 20 else 3600)
    W_ = math.exp(2 * np.pi / k)
    r = np.interp(th / k, x, np.nan_to_num(ratio, nan=1.0)) - 1
    if weight is not None:
        r = r * np.interp(th / k, x, weight)
    e = np.clip(r / np.percentile(abs(r[r != 0]), 95), -1.15, 1.15)
    rad = R * W_ ** ((th - th[-1]) / (2 * np.pi))
    a = (W_ - 1) / (W_ + 1)
    ph = th - phase + spin
    n = 72
    v = np.linspace(0, 2 * np.pi, n, endpoint=False)
    tube = (a * rad)[:, None] * (1 + relief * e[:, None] * (.55 + .45 * np.sin(v)[None]))
    rr = rad[:, None] + tube * np.cos(v)[None]
    zz = lift * (R - rad)[:, None] * a * 1.2 + tube * np.sin(v)[None] * .95 + a * R
    X, Y = centre[0] + rr * np.cos(ph)[:, None], centre[1] + rr * np.sin(ph)[:, None]
    base = rgbhex(hue)
    lo, hi = base * .05, np.clip(base * 1.05 + .42, 0, 1)
    t = np.clip((e + 1) / 2, 0, 1)
    c = np.where(t[:, None] < .5, lo + (base * .62 - lo) * (t[:, None] * 2), base * .62 + (hi - base * .62) * (t[:, None] * 2 - 1))
    if holes is not None:
        hid = np.interp(th / k, x, holes.astype(float)) > .5
        c[hid] = rgbhex("#5a6070") * .6
    glow = np.clip(e, 0, 1) * .75 + .06
    m = s.material(rough=.26, coat=.8, emit=.55, emit_attr=True, glass=.45 if ghost else 0., ior=1.25)
    s.sheet(X, Y, zz + centre[2], m, np.repeat(np.c_[c, glow][:, None], n, 1), close=True)
    # the mouth
    lip = np.c_[X[-1], Y[-1], zz[-1] + centre[2]]
    s.tube(lip, .018 * R / 2.5 + .012, s.material(emit=1.2, colour=np.clip(base + .25, 0, 1)), sides=10, closed=True)
    # crest direction
    d = np.array([math.cos(spin), math.sin(spin), 0])
    o = np.array([*centre[:2], centre[2] + .02])
    top = (R * (1 + a) + .25)
    s.tube([o + d * R * (1 + a) * 1.02, o + d * (top + .75)], .022, s.material(emit=4, colour="ivory"), sides=8)
    return o + d * (top + .85), W_, rad


def three():
    """Four shells: the growth per whorl is the multiplicative ratio"""
    d, s = D[3], Stage("fig3", .05)
    sp = math.radians(68)
    at = dict(fe=(-4.1, 3.2, 0), gw=(3.9, 3.2, 0), cms=(-3.7, -4.1, 0), lhcb=(3.9, -4.0, 0))
    out = {}
    out["fe"] = shell(s, at["fe"], d["fe_x"], d["fe_ratio"], float(d["fe_k"]), float(d["fe_phase"]), "#4f86ff", R=2.9, relief=.75, spin=sp)
    g = d["gw_expected"]
    out["gw"] = shell(s, at["gw"], d["gw_x"], d["gw_ratio"], float(d["gw_k"]), float(d["gw_phase"]), "#19c9a3", R=2.35, relief=.30, spin=sp, weight=g / (g + 25))
    r = np.array(d["cms_ratio"])
    out["cms"] = shell(s, at["cms"], d["cms_x"], r, float(d["cms_k"]), float(d["cms_phase"]), "#f2a93b", R=2.2, relief=.28, spin=sp, holes=np.isnan(r))
    x = np.linspace(*d["lhcb_range"], 600)
    near = np.array([np.min(abs(d["lhcb_x"] - v)) for v in x])
    out["lhcb"] = shell(s, at["lhcb"], x, np.where(near < .03, np.interp(x, d["lhcb_x"], d["lhcb_ratio"]), np.nan), float(d["lhcb_k"]), float(d["lhcb_phase"]), "#ff5a3c",
                        R=1.85, relief=.22, spin=sp, holes=near >= .03)
    for n, (p, _, _) in out.items():
        s.mark(**{f"{n}_crest": p, f"{n}_at": at[n]})
    s.floor(0, .25)
    s.area((-13, 10, 11), (0, 1, 0), 6, 1700, (1, .9, .78))
    s.area((13, 4, 8), (0, 0, 0), 6, 900, (.55, .7, 1))
    s.area((0, -14, 12), (0, -1, 0), 9, 600, (.9, .93, 1))
    s.camera((0.5, -13.5, 21.5), (.5, -.1, 0), 47)
    return s


def four():
    """Knots, frame potential, lowest mode, and the one-turn winding between the two energies, at three sizes"""
    d, s = D[4], Stage("fig4", .05)
    from numpy.linalg import norm
    sizes = [(1.0, (0, 0, 0)), (.5, (0, 4.6, 2.35)), (.25, (0, 8.0, 4.05))]
    bright = {}
    for w, (size, o) in enumerate(sizes):
        o = np.array(o, float)
        for name, cx, rot in (("a", -3.75, .35), ("b", 3.75, .15)):
            j = np.arange(0, 2048, 2)
            X, Tn, Nn, Bn = (d[f"{name}_{q}"][j] for q in "XTNB")
            f = 2.15 / norm(X[:, :2], axis=1).max() * size
            tilt = math.radians(24)
            Rx = np.array([[1, 0, 0], [0, math.cos(tilt), -math.sin(tilt)], [0, math.sin(tilt), math.cos(tilt)]])
            Rz = np.array([[math.cos(rot), -math.sin(rot), 0], [math.sin(rot), math.cos(rot), 0], [0, 0, 1]])
            M = Rx @ Rz
            c = np.array([cx * size, 0, 0]) + o
            P = X @ M.T * f + c
            N_, B_ = Nn @ M.T, Bn @ M.T
            sig = np.sqrt(1.5 * d[f"{name}_V"][j])
            t = np.clip(np.log(sig / 1.27) / math.log(16 / 1.27), 0, 1)
            col = ramp(t, [(0, rgbhex("#1b3fb0")), (.35, rgbhex("#2f7fe0")), (.55, rgbhex("#d8dbe6")), (.75, rgbhex("#ffb347")), (1, rgbhex("#ff4a2a"))])
            s.tube(P, .075 * size, s.material(rough=.25, coat=.7, emit=1.4, emit_attr=True), np.c_[col, .15 + .85 * t], sides=18, closed=True)
            R2 = d[f"{name}_R0"][j] ** 2
            R2 = R2 / .2925
            sheath = (.09 + .34 * R2) * size
            s.tube(P, sheath, s.halo(rgbhex("#6f8fe0") if name == "a" else rgbhex("#d9b98a"), .75, .18, .012), sides=48, closed=True)
            if w == 0:                                        # the moving frame, every 32nd point
                bar = s.material(emit=1.1, colour=rgbhex("#eadfc8"))
                for i in range(0, len(P), 12):
                    s.tube([P[i], P[i] + N_[i] * .42], .0065, bar, sides=5)
                i = int(np.argmin(P[:, 1] * .6 - P[:, 2] * .3))
                hot, big = int(np.argmax(sig)), int(np.argmax(R2))
                s.mark(**{f"{name}_hot": P[hot], f"{name}_big": P[big], f"{name}_low": (cx, -2.6, -1.2), f"{name}_top": (cx, 2.0, 1.4), f"{name}_frame": P[i] + N_[i] * .42})
        # one cycle in ln E: height is ln E between the two gaps, angle is k ln E
        th = np.linspace(0, 2 * np.pi, 260)
        hgt = 2.1 * size
        r = .46 * size
        z = np.linspace(-hgt / 2, hgt / 2, 260)
        coil = np.c_[r * np.sin(th), -r * np.cos(th), z] + o
        s.tube(coil, .040 * size, s.material(emit=3.2, colour="ivory"), sides=14)
        axis = s.material(emit=.7, colour="slate")
        s.tube([o + [0, 0, -hgt / 2 - .1 * size], o + [0, 0, hgt / 2 + .1 * size]], .010 * size, axis, sides=8)
        a = np.linspace(0, 2 * np.pi, 90)
        for sg in (-1, 1):
            s.tube(np.c_[r * np.cos(a), r * np.sin(a), np.full(90, sg * hgt / 2)] + o, .012 * size, axis, sides=8, closed=True)
        for e, p in enumerate((coil[0], coil[-1])):
            s.ball(p, .10 * size, s.material(emit=2.5, colour=rgbhex("#8fb4ff") if e == 0 else rgbhex("#ffbe6e")))
        s.mark(**{f"e{w}a": coil[0], f"e{w}b": coil[-1], f"o{w}": o, f"coil{w}": o + [r, 0, 0], f"size{w}": o + [5.9 * size + .15, 0, 0]})
    fl = -2.3
    s.floor(fl, .14)
    s.area((-10, -6, 9), (-2, 0, 0), 5, 1200, (.75, .85, 1))
    s.area((10, -4, 8), (3, 0, 0), 5, 1100, (1, .82, .62))
    s.area((0, 10, 9), (0, 4, 0), 7, 700, (.7, .75, 1))
    s.area((0, -9, 3), (0, 0, 0), 5, 160, (1, .95, .9))
    s.camera((0, -16.4, 4.6), (0, 0, .75), 42, shift=(0, .0))
    return s


ROWS = [  # figure 5, front to back
    ("fe", "fe_poisson", None), ("fe", "fe_completeness", None), ("fe", "fe_cox", None),
    ("cms", "cms_cheb_d7", None), ("cms", "cms_pspline_16_0.1", None), ("cms", "cms_spline_s1", None), ("cms", "cms_pois_poly12", None),
    ("lhcb", "lhcb_smooth", None), ("lhcb", "lhcb_resonances", None),
    ("gw", "gw_kde", None), ("gw", "gw_gamma1.5", None), ("gw", "gw_gamma2.5", None), ("gw", "gw_gamma0.0", None),
]
HUE = dict(fe="#4f86ff", cms="#f2a93b", lhcb="#ff5a3c", gw="#19c9a3")


def density(name, x, w):
    """Density of T / T_observed on x, smoothed with a Gaussian of width w, largest value 1"""
    d = D[5]
    if name.startswith("fe"):
        c, n = d[name + "_x"], d[name + "_n"].astype(float)
        use = n > 0
        c, n = c[use], n[use]
    else:
        n, c = np.histogram(d[name], np.linspace(-6, 6, 4801))
        c, n = (c[1:] + c[:-1]) / 2, n.astype(float)
    f = (np.exp(-.5 * ((x[:, None] - c) / w) ** 2) * n).sum(1)
    return f / f.max()


def five():
    """The observation is one plane; every curtain is what a model without the wave gives"""
    s = Stage("fig5", .05)
    x = np.linspace(-2.0, 2.0, 900)
    SX = 3.3
    y, last = 0., None
    top = 1.75
    axis = s.material(emit=.35, colour="slate")
    for dom, name, _ in ROWS:
        if last and dom != last:
            y += .95
        last = dom
        f = density(name, x, .018 if dom in ("fe", "cms") else .035)
        z = top * f
        use = np.flatnonzero(f > 2e-4)
        i, j = max(use[0] - 6, 0), min(use[-1] + 7, len(x))
        base = rgbhex(HUE[dom])
        past = 1 / (1 + np.exp(-(x - 1) / .004))
        c = base * .55 * (1 - past[:, None]) + np.clip(base * .6 + .42, 0, 1) * past[:, None]
        for lay, (dy, al) in enumerate(((0, 1),)):
            body = s.material(rough=.18, coat=.5, glass=.55, ior=1.12, emit=1.0, emit_attr=True)
            n = 26
            v = np.linspace(0, 1, n)
            X, V = np.meshgrid(x[i:j] * SX, v, indexing="ij")
            Z = z[i:j, None] * v
            shade = np.repeat(c[i:j][:, None], n, 1) * (.25 + .75 * v[None, :, None])
            glow = (.10 + 2.3 * past[i:j])[:, None] * (.35 + .65 * v[None])
            s.sheet(X, np.full_like(X, y), Z, body, np.concatenate([shade, glow[..., None]], -1))
            s.sheet(X, np.full_like(X, y + .13), Z, body, np.concatenate([shade * .6, glow[..., None] * .6], -1))
        s.tube(np.c_[x[i:j] * SX, np.full(j - i, y - .005), z[i:j] + .01], .017, s.material(emit=1.7, emit_attr=True), np.c_[np.clip(c[i:j] + .22, 0, 1), .55 + 2.2 * past[i:j]], sides=8)
        s.tube([(-2 * SX, y, 0), (2 * SX, y, 0)], .006, axis, sides=5)
        s.mark(**{name: (2.0 * SX + .12, y, 0), name + "_l": (-2.0 * SX - .12, y, 0), name + "_p": (x[i + int(np.argmax(z[i:j]))] * SX, y, top)})
        y += .74
    # the observation
    Y0, Y1 = -.8, y + .1
    b = s.material(alpha=.10, emit=1.1, colour=rgbhex("#fff1d8"))
    s.mesh([(SX, Y0, 0), (SX, Y1, 0), (SX, Y1, 2.45), (SX, Y0, 2.45)], [[0, 1, 2, 3]], b, flat=True)
    e = s.material(emit=9, colour=rgbhex("#ffe9c4"))
    s.tube([(SX, Y0, 0), (SX, Y0, 2.45), (SX, Y1, 2.45), (SX, Y1, 0)], .018, e, sides=8)
    s.tube([(SX, Y0, .012), (SX, Y1, .012)], .014, e, sides=8)
    s.mark(blade=(SX, Y0, 2.45), blade0=(SX, Y0, 0), zero=(0, Y0, 0), far=(SX, Y1, 2.45), minus=(-SX, Y0, 0), two=(2 * SX, Y0, 0), left=(-2 * SX, Y0, 0))
    for v in (-2, -1, 0, 1, 2):
        s.tube([(v * SX, Y0, .004), (v * SX, Y1, .004)], .005, axis, sides=5)
    s.floor(-.004, .16)
    s.area((-10, -3, 9), (0, 5, 0), 6, 900, (.8, .88, 1))
    s.area((9, 14, 8), (0, 6, 0), 6, 900, (1, .85, .7))
    s.camera((-1.6, -10.8, 10.8), (2.75, 4.7, .0), 33)
    return s


def six():
    """The exact law k = 2 pi n / ln R as a surface; each measured frequency is one contour of it"""
    s = Stage("fig6", .05)
    k_obs = dict(fe=31.3265306122449, gw=9.7, cms=7.025825825825827)
    LX, LY, top = 1.72, 6.0, 40.
    SX, SY, SZ = 5.6, 1.42, .118
    ox = -LX * SX / 2
    p = lambda lr, n, z: np.stack([ox + lr * SX, (n - 3.4) * SY, z * SZ], -1)                # noqa: E731
    n = np.linspace(.55, LY, 240)
    t = np.linspace(0, 1, 420)
    lo = 2 * np.pi * n / top
    lr = lo[:, None] + (LX - lo[:, None]) * t[None] ** 1.7
    nn = np.repeat(n[:, None], 420, 1)
    zz = 2 * np.pi * nn / lr
    P = p(lr, nn, zz)
    base = ramp(np.log(zz), [(math.log(2), rgbhex("#101a3a")), (math.log(7), rgbhex("#20407e")), (math.log(16), rgbhex("#5f86c4")), (math.log(40), rgbhex("#dfe8ff"))])
    s.sheet(P[..., 0], P[..., 1], P[..., 2], s.material(rough=.12, coat=.6, glass=.62, ior=1.10, emit=.16), base)
    rail = s.material(emit=.9, colour=rgbhex("#c9d3ea"))
    for m in range(1, 7):
        a = np.linspace(2 * np.pi * m / top, LX, 300) if m < 6 else np.linspace(2 * np.pi * m / top, LX, 300)
        s.tube(p(a, np.full(300, min(m, LY)), 2 * np.pi * m / a) + [0, 0, .012], .014, rail, sides=8)
        s.mark(**{f"n{m}": p(LX, m, 2 * np.pi * m / LX) + [.1, 0, 0]})
        s.tube([p(0, m, 0), p(LX, m, 0)], .006, s.material(emit=.35, colour="slate"), sides=6)
        s.mark(**{f"f{m}": p(LX, m, 0) + [.12, 0, 0]})
    hue = dict(fe="#4f86ff", gw="#19c9a3", cms="#f2a93b")
    for d_, k in k_obs.items():
        a = np.linspace(.56, LY, 300)
        l_ = 2 * np.pi * a / k
        a, l_ = a[l_ < LX], l_[l_ < LX]
        c = s.material(emit=5.5, colour=rgbhex(hue[d_]))
        s.tube(p(l_, a, np.full(len(a), k)) + [0, 0, .015], .034, c, sides=12)
        s.tube(p(l_, a, np.zeros(len(a))) + [0, 0, .012], .016, s.material(emit=2.2, colour=rgbhex(hue[d_])), sides=8)
        for m in range(1, 7):
            if 2 * np.pi * m / k < LX:
                q = p(2 * np.pi * m / k, m, k)
                s.ball(q + [0, 0, .02], .085, s.material(emit=1.8, colour=np.clip(rgbhex(hue[d_]) * .7 + .35, 0, 1)))
                s.tube([q, p(2 * np.pi * m / k, m, 0)], .005, s.material(emit=.7, colour=rgbhex(hue[d_])), sides=5)
                s.mark(**{f"{d_}{m}": q})
        s.mark(**{f"{d_}_end": p(l_[-1], a[-1], k), f"{d_}_start": p(l_[0], a[0], k)})
    # proposed ratios (violet) and ratios computed first and then missed (coral), all with n = 1
    ring = np.linspace(0, 2 * np.pi, 60)
    for name, R, c in (("sqrt32", 1.5 ** .5, "violet"), ("eta", 2 * .95162, "violet"), ("sqrt6", 6 ** .5, "violet"),
                       ("quark", math.exp(2 * np.pi / 7.919), "coral"), ("loop", 2.5 ** .5, "coral")):
        l_ = math.log(R)
        q = p(l_, 1, 2 * np.pi / l_)
        m = s.material(emit=5, colour=c)
        s.tube(q + np.c_[.17 * np.cos(ring), np.zeros(60), .17 * np.sin(ring)], .022, m, sides=8, closed=True)
        s.mark(**{name: q})
    s.floor(-.01, .2)
    s.mark(origin=p(0, 1, 0), x1=p(LX, .55, 0), x0=p(0, .55, 0))
    for v in (1.2, 1.5, 2, 3, 5):
        s.mark(**{f"r{v:g}": p(math.log(v), .42, 0)})
        s.tube([p(math.log(v), .55, 0), p(math.log(v), LY, 0)], .005, s.material(emit=.3, colour="slate"), sides=5)
    s.area((-9, -5, 9), (0, 0, 1), 5, 1300, (.7, .82, 1), glossy=False)
    s.area((9, 6, 9), (0, 0, 1), 6, 1300, (1, .88, .72), glossy=False)
    s.area((2, -10, 6), (0, 0, 1), 6, 400, (.85, .9, 1), glossy=False)
    s.camera((5.6, -14.6, 8.6), (.0, -.35, 1.55), 41)
    return s


if __name__ == "__main__":
    n = int(sys.argv[1])
    scale = float(sys.argv[2]) if len(sys.argv) > 2 else 1.
    samples = int(sys.argv[3]) if len(sys.argv) > 3 else 160
    (one, two, three, four, five, six)[n - 1]().render(W, H, scale, samples)
