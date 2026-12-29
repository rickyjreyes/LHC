"""Blender helpers: meshes from arrays, tubes, materials, lights, camera, and the screen position of every label anchor."""
import json
import math
from pathlib import Path

import bpy
import numpy as np
from bpy_extras.object_utils import world_to_camera_view
from mathutils import Vector

HERE = Path(__file__).resolve().parent
C = dict(ivory="#f2ece0", gold="#f2a93b", blue="#3f7bff", coral="#ff5a3c", aqua="#19c9a3", violet="#9b7bff", slate="#5d6680", night="#0b1020", ink="#1b2136")


def rgb(h):
    """sRGB hex to linear"""
    v = np.array([int(h[i:i + 2], 16) / 255 for i in (1, 3, 5)])
    return np.where(v <= .04045, v / 12.92, ((v + .055) / 1.055) ** 2.4)


COL = {k: rgb(v) for k, v in C.items()}


def ramp(t, stops):
    """Colours at t for [(position, colour name or triple), ...]"""
    p = [s[0] for s in stops]
    c = np.array([COL[s[1]] if isinstance(s[1], str) else s[1] for s in stops])
    return np.stack([np.interp(t, p, c[:, i]) for i in range(3)], -1)


class Stage:
    def __init__(self, name, world=.02):
        bpy.ops.wm.read_factory_settings(use_empty=True)
        self.name, self.s, self.anchors = name, bpy.context.scene, {}
        w = bpy.data.worlds.new("w")
        w.use_nodes = True
        w.node_tree.nodes["Background"].inputs[0].default_value = (*COL["night"], 1)
        w.node_tree.nodes["Background"].inputs[1].default_value = world
        self.s.world = w
        self.n = 0

    # ---------------------------------------------------------------- materials
    def material(self, rough=.35, coat=.0, emit=0., alpha=1., glass=0., ior=1.35, metal=0., sss=0., colour=None, attr=True, emit_attr=False):
        self.n += 1
        m = bpy.data.materials.new(f"m{self.n}")
        m.use_nodes = True
        t = m.node_tree
        b = t.nodes["Principled BSDF"]
        i = b.inputs
        i["Roughness"].default_value, i["Coat Weight"].default_value = rough, coat
        i["Metallic"].default_value, i["Transmission Weight"].default_value, i["IOR"].default_value = metal, glass, ior
        i["Alpha"].default_value, i["Emission Strength"].default_value = alpha, emit
        i["Coat Roughness"].default_value = .12
        if sss:
            i["Subsurface Weight"].default_value, i["Subsurface Scale"].default_value = sss, .3
        if colour is not None:
            c = COL[colour] if isinstance(colour, str) else colour
            i["Base Color"].default_value = i["Emission Color"].default_value = (*c, 1)
        elif attr:
            a = t.nodes.new("ShaderNodeAttribute")
            a.attribute_name = "col"
            t.links.new(a.outputs["Color"], i["Base Color"])
            t.links.new(a.outputs["Color"], i["Emission Color"])
            if emit_attr:                                    # the alpha channel of the colour attribute scales the emission
                k = t.nodes.new("ShaderNodeMath")
                k.operation = "MULTIPLY"
                k.inputs[1].default_value = emit
                t.links.new(a.outputs["Alpha"], k.inputs[0])
                t.links.new(k.outputs[0], i["Emission Strength"])
        return m

    # ---------------------------------------------------------------- geometry
    def mesh(self, V, F, mat, col=None, flat=False):
        V, F = np.asarray(V, float), np.asarray(F, int)
        me = bpy.data.meshes.new("g")
        me.vertices.add(len(V))
        me.vertices.foreach_set("co", V.ravel())
        me.loops.add(F.size)
        me.loops.foreach_set("vertex_index", F.ravel())
        me.polygons.add(len(F))
        me.polygons.foreach_set("loop_start", np.arange(len(F)) * F.shape[1])
        me.polygons.foreach_set("loop_total", np.full(len(F), F.shape[1]))
        me.polygons.foreach_set("use_smooth", np.full(len(F), not flat))
        me.update(calc_edges=True)
        if col is not None:
            col = np.broadcast_to(col, (len(V), np.shape(col)[-1]))
            if col.shape[1] == 3:
                col = np.c_[col, np.ones(len(V))]
            me.color_attributes.new("col", "FLOAT_COLOR", "POINT").data.foreach_set("color", col.astype(float).ravel())
        o = bpy.data.objects.new("o", me)
        o.data.materials.append(mat)
        self.s.collection.objects.link(o)
        return o

    def sheet(self, X, Y, Z, mat, col=None, close=False):
        """Surface over a grid of points"""
        a, b = X.shape
        i = np.arange(a * b).reshape(a, b)
        F = np.stack([i[:-1, :-1], i[1:, :-1], i[1:, 1:], i[:-1, 1:]], -1).reshape(-1, 4)
        if close:
            F = np.r_[F, np.stack([i[:-1, -1], i[1:, -1], i[1:, 0], i[:-1, 0]], -1)]
        return self.mesh(np.stack([X, Y, Z], -1).reshape(-1, 3), F, mat, None if col is None else np.asarray(col).reshape(a * b, -1))

    def tube(self, P, r, mat, col=None, sides=16, closed=False, frame=None):
        """Round tube of radius r(s) along the points P, without twist"""
        P = np.asarray(P, float)
        n = len(P)
        T = np.roll(P, -1, 0) - np.roll(P, 1, 0) if closed else np.gradient(P, axis=0)
        T /= np.linalg.norm(T, axis=1)[:, None] + 1e-12
        U = np.zeros_like(P)
        u = np.cross(T[0], [.13, .31, .94])
        for i in range(n):
            u = u - (u @ T[i]) * T[i]
            u /= np.linalg.norm(u)
            U[i] = u
        W = np.cross(T, U)
        a = np.linspace(0, 2 * np.pi, sides, endpoint=False)
        r = np.broadcast_to(r, n)[:, None, None]
        Q = P[:, None] + r * (np.cos(a)[None, :, None] * U[:, None] + np.sin(a)[None, :, None] * W[:, None])
        if closed:                                            # the last ring is matched to the first by the nearest rotation
            k = int(np.argmin([np.linalg.norm(np.roll(Q[-1], -j, 0) - Q[0]) for j in range(sides)]))
            i = np.arange(n * sides).reshape(n, sides)
            nxt = np.roll(i[0], k)
            F = np.r_[self._ring(i), np.stack([i[-1], nxt, np.roll(nxt, -1), np.roll(i[-1], -1)], -1)]
        else:
            F = self._ring(np.arange(n * sides).reshape(n, sides))
        c = None if col is None else np.repeat(np.broadcast_to(col, (n, np.shape(col)[-1])), sides, 0)
        o = self.mesh(Q.reshape(-1, 3), F, mat, c)
        if not closed:
            for j in (0, -1):
                self.ball(P[j], float(np.broadcast_to(r[:, 0, 0], n)[j]), mat, None if col is None else np.broadcast_to(col, (n, np.shape(col)[-1]))[j])
        return o

    @staticmethod
    def _ring(i):
        j = np.roll(i, -1, 1)
        return np.stack([i[:-1], i[1:], j[1:], j[:-1]], -1).reshape(-1, 4)

    def ball(self, p, r, mat, col=None, n=24):
        u, v = np.meshgrid(np.linspace(0, np.pi, n), np.linspace(0, 2 * np.pi, 2 * n), indexing="ij")
        X, Y, Z = p[0] + r * np.sin(u) * np.cos(v), p[1] + r * np.sin(u) * np.sin(v), p[2] + r * np.cos(u)
        return self.sheet(X, Y, Z, mat, None if col is None else np.broadcast_to(col, (*X.shape, np.shape(col)[-1])))

    def slab(self, x, z, y, depth, floor, mat, col):
        """Solid lamella between the curve z(x) and a flat floor"""
        n = len(x)
        c = np.broadcast_to(col, (n, np.shape(col)[-1]))
        for a, b, flip in ((y, y, 0),):
            top0, top1 = np.c_[x, np.full(n, y), z], np.c_[x, np.full(n, y + depth), z]
            bot0, bot1 = np.c_[x, np.full(n, y), np.full(n, floor)], np.c_[x, np.full(n, y + depth), np.full(n, floor)]
            dark = c.copy()
            dark[:, :3] *= .22
            i = np.arange(n - 1)
            for P, Q, cp, cq in ((bot0, top0, dark, c), (top0, top1, c, c), (top1, bot1, c, dark)):
                self.mesh(np.r_[P, Q], np.stack([i, i + 1, i + 1 + n, i + n], -1), mat, np.r_[cp, cq], flat=False)
            for j in (0, n - 1):
                self.mesh([bot0[j], bot1[j], top1[j], top0[j]], [[0, 1, 2, 3]], mat, np.array([dark[j], dark[j], c[j], c[j]]), flat=True)

    # ---------------------------------------------------------------- light and camera
    def floor(self, z, rough=.2, colour="#080c17"):
        """Dark mirror. Lamps do not shine on it (light linking), so it only shows reflections of the objects"""
        o = self.mesh([(-90, -60, z), (90, -60, z), (90, 90, z), (-90, 90, z)], [[0, 1, 2, 3]], self.material(rough=rough, colour=rgb(colour)), flat=True)
        self.ground = o

    def halo(self, colour, strength=1., edge=.35, base=.02):
        """Sheath seen only at grazing angles: transparent in the middle, glowing at the rim; no refraction"""
        self.n += 1
        m = bpy.data.materials.new(f"m{self.n}")
        m.use_nodes = True
        t = m.node_tree
        t.nodes.clear()
        out, mix, clear, em, lw, mul = (t.nodes.new("ShaderNode" + k) for k in ("OutputMaterial", "MixShader", "BsdfTransparent", "Emission", "LayerWeight", "Math"))
        em.inputs[0].default_value, em.inputs[1].default_value = (*colour, 1), strength
        lw.inputs[0].default_value = edge
        mul.operation, mul.inputs[1].default_value, mul.inputs[2].default_value = "MULTIPLY_ADD", .75, base
        t.links.new(lw.outputs["Facing"], mul.inputs[0])
        t.links.new(mul.outputs[0], mix.inputs[0])
        t.links.new(clear.outputs[0], mix.inputs[1])
        t.links.new(em.outputs[0], mix.inputs[2])
        t.links.new(mix.outputs[0], out.inputs[0])
        return m

    def area(self, at, to, size, power, colour=(1, 1, 1), size_y=None, spread=180, glossy=True):
        l = bpy.data.lights.new("a", "AREA")
        l.energy, l.color, l.size, l.spread = power, colour, size, math.radians(spread)
        if size_y:
            l.shape, l.size_y = "RECTANGLE", size_y
        o = bpy.data.objects.new("a", l)
        o.location = at
        o.rotation_euler = (Vector(to) - Vector(at)).to_track_quat("-Z", "Y").to_euler()
        o.visible_camera = False
        o.visible_glossy = glossy
        self.s.collection.objects.link(o)

    def camera(self, at, to, lens=50, shift=(0, 0), fstop=None, focus=None):
        c = bpy.data.cameras.new("c")
        c.lens, c.shift_x, c.shift_y, c.clip_end = lens, *shift, 500
        o = bpy.data.objects.new("c", c)
        o.location = at
        o.rotation_euler = (Vector(to) - Vector(at)).to_track_quat("-Z", "Y").to_euler()
        if fstop:
            c.dof.use_dof, c.dof.aperture_fstop = True, fstop
            c.dof.focus_distance = (Vector(focus) - Vector(at)).length
        self.s.collection.objects.link(o)
        self.s.camera = o

    def mark(self, **points):
        self.anchors.update({k: list(map(float, np.ravel(v))) for k, v in points.items()})

    def render(self, w, h, scale=1., samples=128):
        s = self.s
        s.render.engine = "CYCLES"
        s.cycles.device, s.cycles.samples = "CPU", samples
        s.cycles.use_adaptive_sampling, s.cycles.adaptive_threshold = True, .04
        s.cycles.use_denoising, s.cycles.denoiser = True, "OPENIMAGEDENOISE"
        s.cycles.max_bounces, s.cycles.transmission_bounces, s.cycles.transparent_max_bounces = 8, 8, 24
        s.cycles.caustics_reflective = s.cycles.caustics_refractive = False
        s.cycles.sample_clamp_indirect, s.cycles.seed = 4, 7
        s.render.resolution_x, s.render.resolution_y, s.render.resolution_percentage = round(w * scale), round(h * scale), 100
        s.render.threads_mode = "AUTO"
        s.view_settings.view_transform, s.view_settings.look = "AgX", "AgX - Medium High Contrast"
        s.render.image_settings.file_format, s.render.image_settings.color_depth = "PNG", "16"
        out = HERE / ".cache/render"
        out.mkdir(parents=True, exist_ok=True)
        s.render.filepath = str(out / f"{self.name}.png")
        if getattr(self, "ground", None):
            lit = bpy.data.collections.new("lit")
            for o in s.objects:
                if o.type == "MESH" and o != self.ground:
                    lit.objects.link(o)
            for o in s.objects:
                if o.type == "LIGHT":
                    o.light_linking.receiver_collection = lit
        bpy.context.view_layer.update()
        a = {k: list(world_to_camera_view(s, s.camera, Vector(v)))[:2] for k, v in self.anchors.items()}
        (out / f"{self.name}.json").write_text(json.dumps(a))
        if samples:
            bpy.ops.render.render(write_still=True)
