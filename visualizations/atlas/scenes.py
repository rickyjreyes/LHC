"""Six scenes. Positions come from science.py, never from hand-placed values
except object placement, sizes and light. Each builder returns a Studio."""
import numpy as np

from . import science as S
from .palette import RGB, diverge
from .studio import Studio

TAU = 2 * np.pi


def lights(st, key=900, fill=420, rim=380, at=(0, 0, 0), scale=1.0):
    a = np.array(at, float)
    st.light(a + scale * np.array([-6, -4, 9]), a, 4 * scale, key * scale ** 2, (1, 0.95, 0.88))
    st.light(a + scale * np.array([8, 0, 7]), a, 6 * scale, fill * scale ** 2, (0.75, 0.87, 1))
    st.light(a + scale * np.array([0, 9, 6]), a, 5 * scale, rim * scale ** 2, (0.95, 0.97, 1))


def unseen_in_glass(ob):
    """Data must not appear twice, so grains cast no mirror image in glass."""
    ob.visible_glossy = False
    return ob


# ------------------------------------------------------------------ figure 1
F1 = dict(w=10.0, w2=4.3, x2=11.6, lane=0.56, pitch=0.7, sigma=0.15, wall=3.5, bend=0.8, kernel=4)


def cove(s, bend):
    """Arc length along the sheet to (y offset, z). Floor edge at s = 0."""
    a = np.minimum(s / bend, np.pi / 2)
    return bend * np.sin(a), bend * (1 - np.cos(a)) + np.maximum(s - bend * np.pi / 2, 0)


def relief(st, name, x, half, r, keep, y0, x_to_world, fine=1):
    """One ribbon per file. Height is the kernel-averaged residual."""
    p = F1
    h = S.smooth(r, keep, p["kernel"])
    for i, j in S.segments(keep):
        if j - i < 2:
            continue
        e = np.r_[x[i] - half, x[i:j], x[j - 1] + half]
        z = np.r_[h[i], h[i:j], h[j - 1]]
        X = x_to_world(e)
        ys = np.array([y0, y0 - p["lane"]])
        g = np.stack([np.stack([X, np.full_like(X, y), z * p["sigma"]], -1) for y in ys])
        col = diverge(np.stack([z, z]), 2.0)
        st.sheet(f"{name}{i}", g, st.matte("ivory", rough=0.42, spec=0.5, attr="tint"), col)
        # A lip closes the ribbon edge so that its thickness reads.
        lip = np.stack([g[1], g[1] - [0, 0, 0.05]])
        st.sheet(f"{name}{i}lip", lip, st.matte("ivory", rough=0.42, spec=0.5, attr="tint"), col * 0.6)
    k = np.flatnonzero(keep)
    q = np.stack([x_to_world(x[k]), np.full(len(k), y0 - p["lane"] / 2), r[k] * p["sigma"]], -1)
    unseen_in_glass(st.grains(name + "bins", q, 0.013, st.matte("ivory")))


def scene1(size, samples):
    p = F1
    st = Studio(size, samples, ground=-0.62)
    lo, span = np.log(2), np.log(60)
    tx = lambda x: (np.asarray(x) - lo) / span * p["w"]
    length = p["bend"] * np.pi / 2 + p["wall"]

    # Every in-range reconstructed pair, in archived file order.
    xs, kept, sizes = [], [], []
    for f in S.FILES:
        m = S.inputs.masses(f)
        m = m[(m >= 2) & (m <= 120)]
        xs.append(np.log(m))
        kept.append(np.logical_and.reduce([(m < a) | (m > b) for a, b in S.CMS_MASKS]))
        sizes.append(len(m))
    n = sum(sizes)
    gap = 0.05
    order = np.concatenate([np.arange(c) / n * (length - 3 * gap) + sum(sizes[:i]) / n * (length - 3 * gap) + i * gap
                            for i, c in enumerate(sizes)])
    dy, z = cove(order, p["bend"])
    k = np.concatenate(kept)
    q = np.stack([tx(np.concatenate(xs)), dy, z], -1)
    col = np.where(k[:, None], np.array(RGB["ivory"]), np.array(RGB["glass"]) * 0.75)
    st.grains("pairs", q, 0.0075, st.matte("ivory", rough=0.7, attr="tint"), col)
    s = np.linspace(0, length, 60)
    by, bz = cove(s, p["bend"])
    back = np.stack([np.stack([np.full(60, X), by + 0.03, bz - 0.02], -1) for X in (0, p["w"])], 1)
    st.sheet("back", back, st.matte("hair", rough=0.9, spec=0.1))
    for i in range(4):
        a = sum(sizes[:i]) / n * (length - 3 * gap) + i * gap
        yy, zz = cove(np.array([a, a + sizes[i] / n * (length - 3 * gap)]), p["bend"])
        st.mark(f"file{i}", [[0, yy[0], zz[0]], [0, yy[1], zz[1]]])

    depth = 4 * p["pitch"]
    for i, f in enumerate(S.FILES):
        d = S.spectrum(f)
        relief(st, f, d["x"], span / 700, d["r"], d["keep"], -0.12 - i * p["pitch"], tx)
        st.mark("lane" + f, [p["w"], -0.12 - i * p["pitch"] - p["lane"] / 2, 0])
    keep = d["keep"]
    for i, j in S.segments(keep):
        a, b = tx(d["x"][i] - span / 700), tx(d["x"][j - 1] + span / 700)
        st.mesh("plane", [[a, -depth - 0.1, 0], [b, -depth - 0.1, 0], [b, 0, 0], [a, 0, 0]],
                [[0, 1, 2, 3]], st.glass(clear=0.8))
        u = np.linspace(d["x"][i], d["x"][j - 1], max(6, 2 * (j - i)))
        g2 = S.inputs.obj("g2_locked")["observed"]
        w = g2["c0"] + g2["positive_amplitude"] * np.cos(S.OMEGA * u - S.PHI)
        st.tube("wave", np.stack([tx(u), np.full_like(u, -depth - 0.1), w * p["sigma"]], -1), 0.022, st.brass())
        st.mark(f"seg{i}", [[a, -depth - 0.1, 0], [b, -depth - 0.1, 0]])
    for m in (2, 5, 10, 20, 50, 100, 120):
        st.mark(f"m{m}", [tx(np.log(m)), -depth - 0.12, -0.05])
    for a, b in S.CMS_MASKS:
        st.mark(f"mask{a}", [tx(np.log(np.sqrt(a * b))), p["bend"], length - 1.0])
        st.mark(f"gap{a}", [tx(np.log(np.sqrt(a * b))), -depth, 0])

    # LHCb. Only binned counts are archived, so grains stack inside their bin.
    L = S.lhcb()
    l0, l1 = np.log(S.LHCB_RANGE[0]), np.log(S.LHCB_RANGE[1])
    tl = lambda x: p["x2"] + (np.asarray(x) - l0) / (l1 - l0) * p["w2"]
    cnt = L["window"].astype(int)
    rng = np.random.default_rng(1)
    u = np.repeat(L["x"], cnt) + (rng.random(cnt.sum()) - 0.5) * 2 * L["half"]
    rank = np.concatenate([np.arange(c) + 0.5 for c in cnt])
    dy, z = cove(rank / cnt.max() * length * 0.94, p["bend"])
    st.grains("window", np.stack([tl(u), dy, z], -1), 0.0075, st.matte("ivory", rough=0.7, attr="tint"),
              np.tile(RGB["ivory"], (len(u), 1)))
    back = np.stack([np.stack([np.full(60, X), by + 0.03, bz - 0.02], -1) for X in tl([l0, l1])], 1)
    st.sheet("back2", back, st.matte("hair", rough=0.9, spec=0.1))
    grid = np.arange(240)
    allx = l0 + (grid + 0.5) * 2 * L["half"]
    where = np.round((L["x"] - l0) / (2 * L["half"]) - 0.5).astype(int)
    keep = np.zeros(240, bool)
    keep[where] = True
    for i, name in enumerate(("window", "lower", "upper")):
        r = np.zeros(240)
        r[where] = S.pearson(name)
        relief(st, name, allx, L["half"], r, keep, -0.12 - i * p["pitch"], tl)
        st.mark("lane" + name, [p["x2"] + p["w2"], -0.12 - i * p["pitch"] - p["lane"] / 2, 0])
    for i, j in S.segments(keep):
        a, b = tl(allx[i] - L["half"]), tl(allx[j - 1] + L["half"])
        st.mesh("plane2", [[a, -2.2, 0], [b, -2.2, 0], [b, 0, 0], [a, 0, 0]], [[0, 1, 2, 3]], st.glass(clear=0.8))
        st.mark(f"seg2{i}", [[a, -2.2, 0], [b, -2.2, 0]])
    for v in (0.1, 1, 10, 19):
        st.mark(f"q{v}", [tl(np.log(v)), -2.22, -0.05])
    st.mark("top1", [[0, p["bend"], cove(length, p["bend"])[1]], [p["w"], p["bend"], cove(length, p["bend"])[1]]])
    st.mark("top2", [[tl(l0), p["bend"], cove(length, p["bend"])[1]], [tl(l1), p["bend"], cove(length, p["bend"])[1]]])
    lights(st, key=1500, fill=700, rim=420, at=(7.5, -0.5, 0.5), scale=1.25)
    st.camera((6.6, -17.8, 9.4), (7.72, -0.35, 0.18), lens=32.5)
    return st


# ------------------------------------------------------------------ figure 2
def shell(st, name, w, offset, lo, hi, radius, at, x, half, v, limit):
    """Spiral with radius proportional to the coordinate and angle w ln(value).

    One turn multiplies the coordinate by exp(2 pi / w). The floor strip between
    value/lambda and value carries the residual measured at that value.
    """
    lam = np.exp(TAU / w)
    at = np.array(at, float)
    pos = lambda r, th, z: at + np.stack([r * np.cos(th), r * np.sin(th), z], -1)
    R = lambda val: val / hi * radius
    step = 0.012
    lx = np.linspace(np.log(lo), np.log(hi), int(np.log(hi / lo) * w / step))
    th, r = w * lx, R(np.exp(lx))
    # Spiral wall: height and thickness scale with radius, as in a growing shell.
    H, T = 0.17 * r + 0.02, np.maximum(0.018 * r, 0.004)
    prof = [(1, 0), (1, 1), (-1, 1), (-1, 0)]
    g = np.stack([pos(r + s * T / 2, th, H * t) for s, t in prof])
    st.sheet(name + "wall", g, st.brass(0.2), smooth=False)
    st.tube(name + "lip", pos(r, th, H), T * 0.62, st.brass(0.16))
    # Floor strips, one per retained bin, subdivided in angle.
    for i in range(len(x)):
        if not np.isfinite(v[i]):
            continue
        t = np.linspace(x[i] - half, x[i] + half, 4)
        rr = R(np.exp(t))
        z = 0.012 + 0.05 * rr
        lo_r = rr / lam
        g = np.stack([pos(lo_r * (1 + q * (lam - 1)), w * t, z * (0.35 + 0.65 * q)) for q in (0.03, 0.5, 0.97)])
        c = np.broadcast_to(diverge(v[i], limit), (3, 4, 3))
        st.sheet(name + "f", g, st.matte("ivory", rough=0.16, spec=0.5, coat=0.6, attr="tint"), c)
    # Low partitions every twelfth of a cycle from the frozen crest, all on straight constant-phase rays.
    for n in range(int(np.ceil((th[0] + offset) / (TAU / 12))), int((th[-1] + offset) // (TAU / 12)) + 1):
        a = n * TAU / 12 - offset
        rr = R(np.exp(a / w))
        q = np.linspace(rr / lam, rr, 5)
        z = 0.05 * q + 0.02
        st.tube(name + "s", pos(q, np.full(5, a), z), np.maximum(0.006 * rr, 0.0025), st.brass(0.3), sides=6, cap=False)
    return pos, R


def spoke(st, name, pos, R, w, offset, lo, hi, length, mat, bead, lift=0.0):
    """Constant-phase ray with a pin at each crest it meets."""
    a = -offset
    st.rod(name, pos(np.array([0.0]), np.array([a]), np.array([0.02]))[0],
           pos(np.array([length]), np.array([a]), np.array([0.17 * length + 0.12 + lift]))[0], 0.018, mat)
    for i, v in enumerate(S.crests(w, offset, lo, hi)):
        r = R(v)
        top = 0.17 * r + 0.10 + 0.02 * length + lift
        P = pos(np.array([r, r]), np.array([a, a]), np.array([0.0, top]))
        st.rod(name + "pin", P[0], P[1], 0.010 + 0.004 * r, mat)
        st.grains(name + "head", P[1:], 0.045 + 0.018 * r, bead)
        st.mark(f"{name}{i}", P[1])


def scene2(size, samples):
    st = Studio(size, samples, ground=0.0)
    d = S.spectrum("G2")
    v = np.where(d["keep"], S.smooth(d["r"], d["keep"], 4), np.nan)
    at1, at2 = (-3.75, 0.2, 0), (4.75, 0.25, 0)
    pos, R = shell(st, "cms", S.OMEGA, -S.PHI, 2, 120, 4.5, at1, d["x"], np.log(60) / 700, v, 2.0)
    spoke(st, "cms_crest", pos, R, S.OMEGA, -S.PHI, 2, 120, 5.0, st.brass(), st.brass(0.12))
    L = S.lhcb()
    l0 = np.log(0.1)
    allx = l0 + (np.arange(240) + 0.5) * 2 * L["half"]
    where = np.round((L["x"] - l0) / (2 * L["half"]) - 0.5).astype(int)
    r = np.zeros(240)
    keep = np.zeros(240, bool)
    r[where], keep[where] = S.pearson("window"), True
    v = np.where(keep, S.smooth(r, keep, 4), np.nan)
    pos2, R2 = shell(st, "lhcb", S.K, S.PSI, 0.1, 19, 3.9, at2, allx, L["half"], v, 2.0)
    red = st.matte("red", rough=0.22, coat=0.6)
    spoke(st, "lhcb_transfer", pos2, R2, S.K, S.PSI, 0.1, 19, 3.6, red, red)
    c = S.coils(6)["window"]
    spoke(st, "lhcb_fit", pos2, R2, S.K, c["psi"], 0.1, 19, 3.6, st.brass(), st.brass(0.12))
    for nm, P, RR, w, lo, hi in (("cms", pos, R, S.OMEGA, 2, 120), ("lhcb", pos2, R2, S.K, 0.1, 19)):
        for val in (lo, hi):
            st.mark(f"{nm}_end{val}", P(np.array([RR(val)]), np.array([w * np.log(val)]), np.array([0.17 * RR(val)])))
        st.mark(nm + "_centre", P(np.array([0.0]), np.array([0.0]), np.array([0.0])))
    lights(st, key=1150, fill=600, rim=420, at=(0.8, 0, 0), scale=1.25)
    st.camera((0.45, -11.4, 14.4), (0.45, -0.75, 0), lens=33)
    return st


# ------------------------------------------------------------------ figure 3
F3 = dict(amp=1.75)


def scene3(size, samples):
    """x along the axis of increasing constraint. a = A cos(phase) up, b toward the viewer."""
    st = Studio(size, samples, ground=-2.6)
    k = F3["amp"]
    P = lambda x, a, b: np.stack(np.broadcast_arrays(x, -k * np.asarray(b, float), k * np.asarray(a, float)), -1)
    ring = np.linspace(0, TAU, 145)
    arm = st.matte("brass", rough=0.3, coat=0.5)
    # H1. Amplitude and phase at each of the 1,000 scanned frequencies.
    h = S.h1_scan()
    X = lambda w: -1.0 - 7.4 * np.log(np.asarray(w) / 3.1) / np.log(80 / 3.1)
    t = np.linspace(0, 999, 6000)
    j = np.arange(1000)
    w, a, b, q = (np.interp(t, j, h[c]) for c in ("omega", "a", "b", "dchi2"))
    f = np.clip(q / h["dchi2"].max(), 0, 1)[:, None]
    col = (1 - f) * np.array(RGB["muted"]) + f * np.array(RGB["brass"])
    unseen_in_glass(st.tube("scan", P(X(w), a, b), 0.016 + 0.05 * f[:, 0], st.matte("ivory", rough=0.35, attr="tint"), col))
    ends = [X(80), X(3.1)]
    st.sheet("free", np.stack([P(e, np.cos(ring), np.sin(ring)) for e in ends]), st.glass(clear=0.93))
    for e in ends:
        st.tube("rim", P(e, np.cos(ring), np.sin(ring)), 0.012, st.matte("glass", rough=0.2), cap=False)
    i = h["dchi2"].argmax()
    st.tube("frozen", P(X(S.OMEGA), np.cos(ring), np.sin(ring)), 0.026, st.brass(), cap=False)
    st.mark("scan_peak", P(X(S.OMEGA), h["a"][i], h["b"][i]))
    st.mark("scan_ends", [P(ends[0], -1, 0), P(ends[1], -1, 0)])
    st.mark("frozen", P(X(S.OMEGA), -1, 0))
    st.rod("axis", P(ends[0] - 0.2, 0, 0), P(6.5, 0, 0), 0.008, st.matte("faint"))
    # H2 and G1. Frequency fixed, both quadratures free.
    tips = {}
    for f, x in (("H2", 1.35), ("G1", 3.25)):
        d = S.spectrum(f)
        m = d["keep"]
        r = S.quadratures(d["x"][m], d["r"][m])
        v = np.linspace(0, 1, 2)
        g = np.stack([P(x, s * np.cos(ring), s * np.sin(ring)) for s in v])
        st.sheet(f, g, st.glass(clear=0.82), smooth=False)
        st.tube(f + "rim", P(x, np.cos(ring), np.sin(ring)), 0.018, st.matte("glass", rough=0.2), cap=False)
        st.rod(f + "arm", P(x, 0, 0), P(x, r["a"], r["b"]), 0.045, arm)
        st.grains(f + "tip", P(np.array([x]), r["a"], r["b"]), 0.085, st.brass(0.12))
        e, U = np.linalg.eigh(r["cov"])
        c = np.array([r["a"], r["b"]])[:, None] + np.sqrt(5.991) * U @ (np.sqrt(e)[:, None] * np.stack([np.cos(ring), np.sin(ring)]))
        st.tube(f + "err", P(x, c[0], c[1]), 0.012, st.matte("ivory"), cap=False)
        tips[f] = r
        st.mark(f, P(x, r["a"], r["b"]))
        st.mark(f + "foot", P(x, -1, 0))
    # G2. One positive half line at the frozen phase.
    x = 5.6
    g2 = S.inputs.obj("g2_record")["observed"]
    c, s = np.cos(S.PHI), np.sin(S.PHI)
    st.rod("rail", P(x, 0, 0), P(x, 1.12 * c, 1.12 * s), 0.045, arm)
    A = g2["positive_amplitude"]
    st.grains("bead", P(np.array([x]), A * c, A * s), 0.13, st.brass(0.1))
    for u in (-1, 1):
        q = A + u * 1.96 * S.locked(*[S.spectrum("G2")[v][S.spectrum("G2")["keep"]] for v in "xr"])["se"]
        n = np.array([-s, c]) * 0.07
        st.rod("bar", P(x, q * c - n[0], q * s - n[1]), P(x, q * c + n[0], q * s + n[1]), 0.012, st.matte("ivory"))
    st.mark("G2", P(x, A * c, A * s))
    st.mark("G2foot", P(x, 0, 0))
    # The two free phases converge on the locked one, their circular mean.
    for f, x0 in (("H2", 1.35), ("G1", 3.25)):
        r = tips[f]
        st.tube("lead" + f, np.linspace(P(x0, 1.0 * np.cos(r["phase"]), 1.0 * np.sin(r["phase"])), P(x, 1.12 * c, 1.12 * s), 20),
                0.007, st.matte("brass", rough=0.4), cap=False)

    # LHCb. Direction of the fixed-frequency response as the background gains degrees.
    o = np.array([0.0, 0.0, 0.0])
    rad, dz = 1.45, 0.46
    st.frame((7.25, -1.35, -2.6), 40, 0.80)
    Q = lambda r, th, z: o + np.stack(np.broadcast_arrays(r * np.cos(th), r * np.sin(th), z), -1)
    tab = S.crossrun()
    for i, r in enumerate(tab):
        z = 0.1 + i * dz
        g = np.stack([Q(v * rad, ring, z) for v in (0, 1)])
        st.sheet(f"deg{i}", g, st.glass(clear=0.90), smooth=False)
        st.tube(f"degrim{i}", Q(rad, ring, z), 0.010, st.matte("glass", rough=0.2), cap=False)
        st.mark(f"deg{r['degree']}", Q(rad, 0.35, z))
        for run, mat in (("A", st.matte("ivory", rough=0.35)), ("B", st.matte("muted", rough=0.35))):
            st.rod(f"n{run}{i}", Q(0, 0, z), Q(rad, r[run], z), 0.026, mat)
            st.grains(f"t{run}{i}", Q(rad, np.array([r[run]]), z), 0.055, mat)
            st.mark(f"run{run}{r['degree']}", Q(rad, r[run], z))
    red = st.matte("red", rough=0.22, coat=0.6)
    H = 0.1 + 4 * dz + 0.25
    st.rod("lock", Q(rad * 1.18, S.PSI, 0.0), Q(rad * 1.18, S.PSI, H), 0.024, red)
    st.rod("lockfoot", Q(0, 0, 0.0), Q(rad * 1.18, S.PSI, 0.0), 0.016, red)
    st.grains("lockbead", Q(np.array([0.0]), S.PSI, 0.02), 0.085, red)
    st.mark("lock", Q(rad * 1.18, S.PSI, H))
    st.mark("lockzero", Q(0, 0, 0.02))
    st.rod("post", Q(0, 0, 0), Q(0, 0, H), 0.014, st.matte("faint"))
    st.frame()
    lights(st, key=1500, fill=900, rim=500, at=(1, -2, 0), scale=1.35)
    st.camera((13.4, -13.6, 6.9), (0.95, -0.9, -0.98), lens=37)
    return st


# ------------------------------------------------------------------ figure 4
F4 = dict(dx=0.62, blade=1.9, cap=8.0, zs=0.25, ys=1.35, alo=-1.0, ahi=2.5, top=16)


def scene4(size, samples):
    """One brass blade and one glass slice per background model."""
    st = Studio(size, samples, ground=-0.30)
    p = F4
    proj = S.projection()
    models = [r for r in proj if r["family"] == "polynomial" and r["size"] <= p["top"]]
    models.append(next(r for r in proj if r["family"] == "spline" and r["size"] == 16))
    X = lambda i: (i + (i > p["top"]) * 0.7) * p["dx"]
    y = lambda a: 0.42 + (a - p["alo"]) * p["ys"]
    xa, xb = X(0) - 0.45, X(p["top"] + 1) + 0.45
    # Glass bed: the space spanned by the background model.
    st.mesh("bed", [[xa, -2.25, 0], [xb, -2.25, 0], [xb, 0.1, 0], [xa, 0.1, 0]], [[0, 1, 2, 3]], st.glass(clear=0.6, edge=0.25))
    st.tube("bededge", [[xa, 0.1, 0], [xa, -2.25, 0], [xb, -2.25, 0], [xb, 0.1, 0]], 0.014, st.matte("glass", rough=0.3), cap=False)
    A = np.linspace(p["alo"], p["ahi"], 281)
    hist = S.inputs.obj("g2_locked")["observed"]["positive_amplitude"]
    red = st.matte("red", rough=0.22, coat=0.6)
    zero = []
    for i, r in enumerate(models):
        x, th = X(i), np.radians(r["angle"])
        name = f"d{r['size']}" if r["family"] == "polynomial" else "s16"
        # Blade: fixed length, tilted by the angle to the background space.
        w, t, L = 0.17, 0.035, p["blade"]
        d, n = np.array([0, -np.cos(th), np.sin(th)]), np.array([0, np.sin(th), np.cos(th)])
        c = np.array([x, 0, 0.025])
        v = [c + sx * np.array([w, 0, 0]) + sl * L * d + sn * t * n for sn in (0, 1) for sl in (0, 1) for sx in (-1, 1)]
        st.mesh(name, v, [[0, 1, 3, 2], [4, 6, 7, 5], [0, 4, 5, 1], [2, 3, 7, 6], [0, 2, 6, 4], [1, 5, 7, 3]], st.matte("brass", rough=0.35, coat=0.4))
        tip = c + L * d
        if tip[2] > 0.1:
            st.rod(name + "drop", tip, [x, tip[1], 0.0], 0.010, st.matte("ivory"))
        st.mark(name, tip)
        # Slice: conditional standard errors between A and the best fit, capped.
        z = np.minimum(abs(A - r["A"]) / r["se"], p["cap"]) * p["zs"] + 0.03
        g = np.stack([np.stack([np.full(281, x), y(A), v], -1) for v in (np.zeros(281), z)])
        st.sheet(name + "slice", g, st.glass(clear=0.80, edge=0.25), smooth=False)
        st.tube(name + "rim", g[1], 0.013, st.matte("glass", rough=0.35), cap=False)
        h0, h1 = (min(abs(a - r["A"]) / r["se"], p["cap"]) * p["zs"] + 0.03 for a in (0, hist))
        zero.append([x, y(0), h0])
        st.grains(name + "zero", [[x, y(0), h0]], 0.075, red)
        st.mark(name + "zero", [x, y(0), h0])
        st.mark(name + "foot", [x, -2.25, 0])
        st.mark(name + "back", [x, y(p["ahi"]), z[-1]])
    zero = np.array(zero)
    st.tube("zeroline", zero, 0.016, red)
    st.mark("scale", [[xa, y(p["ahi"]), 0.03], [xa, y(p["ahi"]), 0.03 + p["zs"] * p["cap"]]])
    st.mark("amps", [[xb, y(a), 0.0] for a in (-1, 0, 1, 2)])
    st.tube("zerofloor", [[xa, y(0), 0.004], [xb, y(0), 0.004]], 0.008, red, cap=False)

    # 12,000 blinded pseudo-spectra. One grain per trial, stacked by fitted amplitude.
    st.frame((9.1, -9.4, 0), 38, 1.0)
    sx, dy = 2.75, 1.05
    ax = lambda a: (a + 0.35) * sx
    bin_w, across, rad = 0.02, 7, 0.027
    T = S.trials()
    for i, fam in enumerate(S.FAMILIES):
        yy = i * dy
        for inj, colr in ((0, "teal"), (0.5, "faint"), (1, "faint")):
            v = T[fam, inj]
            b = np.floor(v / bin_w).astype(int)
            o = np.argsort(b, kind="stable")
            rank = np.concatenate([np.arange(c) for c in np.unique(b, return_counts=True)[1]])
            q = np.stack([ax((b[o] + 0.5) * bin_w), yy + (rank % across - (across - 1) / 2) * 2 * rad,
                          rad + (rank // across) * 2 * rad], -1)
            st.grains(f"{fam}{inj}", q, rad, st.matte(colr, rough=0.45))
            st.mark(f"{fam}{inj}", [ax(v.mean()), yy, 2 * rad * (rank.max() // across + 1)])
        st.box("tray", [ax(-0.35), yy - 0.28, -0.06], [ax(2.3), yy + 0.28, -0.002], st.matte("hair", rough=0.8, spec=0.2))
        st.mark("tray" + fam, [[ax(-0.35), yy, 0], [ax(2.3), yy, 0]])
    y0, y1 = -0.5, 3 * dy + 0.5
    st.mesh("obs", [[ax(hist), y0, -0.05], [ax(hist), y1, -0.05], [ax(hist), y1, 1.15], [ax(hist), y0, 1.15]], [[0, 1, 2, 3]], st.glass("brass", clear=0.8, edge=0.3))
    st.tube("obsedge", [[ax(hist), y0, -0.02], [ax(hist), y0, 1.15], [ax(hist), y1, 1.15], [ax(hist), y1, -0.02]], 0.018, st.brass(), cap=False)
    st.mark("obs", [[ax(hist), y0, 1.15], [ax(hist), y1, 1.15]])
    for a in (0, 0.5, 1, 1.5, 2):
        st.mark(f"amp{a}", [ax(a), -0.42, -0.05])
    st.frame()
    lights(st, key=1700, fill=950, rim=600, at=(7, -1.5, 0), scale=1.45)
    st.camera((17.5, -14.5, 11.2), (5.45, -2.85, -1.22), lens=28.6)
    return st


# ------------------------------------------------------------------ figure 5
PITCH = 0.62


def coil(st, name, c, at, bead, metal, scale=1.0):
    x = S.lhcb()["x"]
    at = np.array(at, float)
    start = S.K * np.log(S.LHCB_RANGE[0])
    z = lambda t: PITCH * (t - start) / TAU + 0.18
    P = lambda r, t, h: at + scale * np.stack(np.broadcast_arrays(r * np.cos(t), r * np.sin(t), h), -1)
    a = np.linspace(0, TAU, 181)
    H = (0.0, PITCH * 3.05 + 0.18)
    st.sheet(name + "glass", np.stack([P(1.0, a, h) for h in H]), st.glass(clear=0.93))
    for h in H:
        st.tube(name + "rim", P(1.0, a, h + 0.004), 0.007, st.matte("glass", rough=0.2), cap=False)
    edge = st.brass() if metal == "brass" else st.matte("red", rough=0.22, coat=0.6)
    for lo, hi in S.LHCB_ACTIVE:
        t = np.linspace(S.K * np.log(lo), S.K * np.log(hi), max(10, int(220 * np.log(hi / lo))))
        r = np.exp(c["A"] * np.cos(t + c["psi"]))
        col = np.where((r > 1)[:, None], np.array(RGB[metal]), np.array(RGB["trough"]))
        fin = st.sheet(name + "fin", np.stack([P(1.0, t, z(t)), P(r, t, z(t))]),
                       st.matte("ivory", rough=0.35, attr="tint"), np.stack([col, col]), smooth=False)
        unseen_in_glass(fin)
        unseen_in_glass(st.tube(name + "edge", P(r, t, z(t)), 0.014, edge))
        st.tube(name + "floor", P(r, t, 0.006), 0.009, edge, cap=False)
    # Lean: centroid direction of the fitted curve, i.e. crest angle -psi.
    st.rod(name + "lean", P(0.0, 0.0, 0.012), P(c["A"], -c["psi"], 0.012), 0.022, edge)
    st.grains(name + "leantip", P(np.array([c["A"]]), -c["psi"], 0.02), 0.045, edge)
    w = np.sqrt(c["weight"])
    th = S.K * x
    unseen_in_glass(st.grains(name + "beads", P(c["ratio"], th, z(th)), 0.009 + 0.021 * w / w.max(), st.matte(bead, rough=0.5)))
    st.mark(name + "_base", P(1.0, -np.pi / 2, 0.0))
    st.mark(name + "_top", P(1.0, np.pi / 2, H[1]))
    st.mark(name + "_sides", [P(1.0, np.pi, H[1] / 2), P(1.0, 0.0, H[1] / 2)])
    for q in (8, 11, 12.5, 14.5):
        st.mark(f"{name}_q{q}", P(1.0, S.K * np.log(q), z(S.K * np.log(q))))


def scene5(size, samples):
    st = Studio(size, samples, ground=0.0)
    c = S.coils(6)
    coil(st, "lower", c["lower"], (-3.3, 1.7, 0), "red", "brass")
    coil(st, "window", c["window"], (0.0, 1.7, 0), "ivory", "brass")
    coil(st, "upper", c["upper"], (3.3, 1.7, 0), "red", "brass")
    coil(st, "contrast", c["window_vs_pool"], (-1.8, -2.0, 0), "ivory", "brass", 1.0)
    coil(st, "control", c["lower_vs_upper"], (1.8, -2.0, 0), "red", "red", 1.0)
    lights(st, key=1150, fill=650, rim=600, scale=1.2)
    st.camera((-0.2, -13.4, 11.0), (1.95, -0.45, 0.62), lens=35)
    return st


# ------------------------------------------------------------------ figure 6
def scene6(size, samples):
    """Loom. x = ln m is shared, depth runs from production to residual."""
    st = Studio(size, samples, ground=-0.05)
    W = 11.0
    lo, span = np.log(2), np.log(60)
    tx = lambda x: (np.asarray(x) - lo) / span * W
    grid = lo + (np.arange(350) + 0.5) * span / 350
    d = S.spectrum("G2")
    T = S.templates()
    teal = st.matte("teal", rough=0.6, spec=0.2)

    def ridge(name, h, y, mat, thick=0.05, floor=0.0):
        X = tx(grid)
        top = np.stack([X, np.full(350, y), floor + h], -1)
        bot = np.stack([X, np.full(350, y), np.full(350, floor)], -1)
        back = [0, thick, 0]
        st.sheet(name, np.stack([bot, top, top + back, bot + back]), mat, smooth=False)

    def coarse(v, k=7):
        """Block average, 7 bins = 0.082 in ln m. Simulated samples are small."""
        return np.repeat(v.reshape(-1, k).mean(1), k)
    recs = (("35631", 6.6), ("35669", 5.8), ("63164", 5.0), ("63174", 4.2))
    for rec, y in recs:
        v = coarse(np.maximum(T[rec, "OS"], 0))
        ridge("t" + rec, 1.35 * (v / v.max()) ** 0.5, y, teal)
        st.mark("t" + rec, [[0, y, 0], [W, y, 0]])
    # Simulated migration. One thread per populated (generated, reconstructed) cell.
    m = S.migration()
    ya, yb = 3.7, 1.9
    s = np.linspace(0, 1, 14)
    ease = s * s * (3 - 2 * s)
    order = np.argsort(np.abs(m[:, 2] - m[:, 1]))
    paths, cols, rads = [], [], []
    for rec, g, r, n in m[order]:
        x0, x1 = tx(grid[g]), tx(grid[r])
        far = abs(r - g) > 8
        paths.append(np.stack([x0 + (x1 - x0) * ease, ya + (yb - ya) * s, 0.32 + 0.10 * np.sin(np.pi * s)], -1))
        cols.append(RGB["red"] if far else RGB["teal"])
        rads.append(0.0045 + 0.0035 * np.sqrt(n))
    merge_tubes(st, "threads", paths, rads, cols)
    st.mark("threads", [[0, ya, 0.32], [W, ya, 0.32], [W, yb, 0.32], [0, yb, 0.32]])
    # Observed counts of the locked file.
    ridge("counts", 1.5 * np.sqrt(d["n"] / d["n"].max()), 1.0, st.matte("ivory", rough=0.55), 0.07)
    st.mark("counts", [[0, 1.0, 0], [W, 1.0, 0]])
    # Smooth background as a glass blade standing in front of the counts.
    g = np.stack([np.stack([tx(grid), np.full(350, 0.55), v], -1) for v in (np.zeros(350), 1.5 * np.sqrt(d["b"] / d["n"].max()))])
    st.sheet("fit", g, st.glass(clear=0.72), smooth=False)
    st.tube("fitedge", g[1], 0.012, st.matte("glass", rough=0.2))
    # Residual relief.
    h = S.smooth(d["r"], d["keep"], 4)
    for i, j in S.segments(d["keep"]):
        X = tx(grid[i:j])
        z = 0.42 + 0.13 * h[i:j]
        g = np.stack([np.stack([X, np.full(j - i, y), z], -1) for y in (-0.2, -1.05)])
        st.sheet("res", g, st.matte("ivory", rough=0.4, attr="tint"), diverge(np.stack([h[i:j]] * 2), 2.0))
    st.mark("residual", [[0, -0.6, 0.42], [W, -0.6, 0.42]])
    # Hypothetical mechanism: a wire wave with no thread to the loom.
    u = np.linspace(lo, lo + span, 700)
    vio = st.matte("violet", rough=0.4, glow=0.55)
    zz = 0.55 + 0.26 * np.cos(S.OMEGA * u - S.PHI)
    for y in np.linspace(-1.95, -2.75, 5):
        st.tube("wire", np.stack([tx(u), np.full(700, y), zz], -1), 0.0075, vio, cap=False, sides=6)
    for q in range(0, 700, 9):
        st.rod("rung", [tx(u[q]), -1.95, zz[q]], [tx(u[q]), -2.75, zz[q]], 0.005, vio)
    st.mark("wct", [[0, -2.35, 0.55], [W, -2.35, 0.55]])
    for v in (2, 5, 10, 20, 50, 120):
        st.mark(f"m{v}", [tx(np.log(v)), -1.12, 0.0])
    lights(st, key=1500, fill=800, rim=500, at=(5.5, 1.5, 0), scale=1.3)
    st.camera((1.8, -13.6, 11.0), (8.05, 0.0, -0.32), lens=31)
    return st


def merge_tubes(st, name, paths, rads, cols, sides=6):
    V, F, C = [], [], []
    n = 0
    th = np.arange(sides) * TAU / sides
    for p, r, c in zip(paths, rads, cols):
        ring = np.stack([np.cos(th), 0 * th, np.sin(th)], -1) * r
        v = p[:, None] + ring
        k = len(p)
        i, j = np.meshgrid(np.arange(k - 1), np.arange(sides), indexing="ij")
        j1 = (j + 1) % sides
        F.append(n + np.stack([i * sides + j, i * sides + j1, (i + 1) * sides + j1, (i + 1) * sides + j], -1).reshape(-1, 4))
        V.append(v.reshape(-1, 3))
        C.append(np.tile(c, (k * sides, 1)))
        n += k * sides
    st.mesh(name, np.concatenate(V), np.concatenate(F), st.matte("ivory", rough=0.5, attr="tint"), np.concatenate(C), smooth=True)


SCENES = {1: scene1, 2: scene2, 3: scene3, 4: scene4, 5: scene5, 6: scene6}
