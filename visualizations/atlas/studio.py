"""Thin layer over Blender Cycles. Turns NumPy geometry into a rendered plate.

Material carries epistemic status throughout the atlas:
    ivory grains    measured candidates and counts
    clear glass     a fitted smooth background, i.e. an assumption
    brass           the frozen harmonic, conditional on that background
    red lacquer     negative controls and failed transfers
    teal ceramic    simulation
    violet wire     hypothetical mechanism with no derived collider prediction
    empty space     excluded windows and constraints that do not exist
"""
import json
from pathlib import Path

import bpy
import numpy as np
from bpy_extras.object_utils import world_to_camera_view
from mathutils import Vector

from .palette import RGB, linear


class Studio:
    def __init__(self, size=(3840, 2400), samples=96, ground=0.0, exposure=0.0, page="page"):
        bpy.ops.wm.read_factory_settings(use_empty=True)
        self.scene = s = bpy.context.scene
        s.render.engine = "CYCLES"
        c = s.cycles
        c.device, c.samples, c.seed = "CPU", samples, 0
        c.use_adaptive_sampling, c.adaptive_threshold = True, 0.015
        c.use_denoising, c.denoiser = True, "OPENIMAGEDENOISE"
        c.max_bounces, c.transparent_max_bounces = 8, 48
        c.transmission_bounces, c.glossy_bounces, c.diffuse_bounces = 6, 4, 3
        c.caustics_reflective = c.caustics_refractive = False
        s.render.resolution_x, s.render.resolution_y = size
        s.view_settings.view_transform = "Khronos PBR Neutral"
        s.view_settings.exposure = exposure
        w = bpy.data.worlds.new("world")
        s.world = w
        w.use_nodes = True
        bg = w.node_tree.nodes["Background"]
        # The page itself is added when composing, so the world is only soft light.
        bg.inputs[0].default_value = (*linear(RGB["hair"]), 1)
        bg.inputs[1].default_value = 1.5
        s.render.film_transparent = True
        self.cache = {}
        self.marks = {}
        self.frame()
        if ground is not None:
            g = 400.0
            floor = self.mesh("ground", [[-g, -g, ground], [g, -g, ground], [g, g, ground], [-g, g, ground]],
                              [[0, 1, 2, 3]], self.matte(page, rough=0.95, spec=0.05))
            floor.is_shadow_catcher = True

    def frame(self, origin=(0, 0, 0), turn=0.0, scale=1.0):
        """Placement of everything added next. turn is degrees about z."""
        c, q = np.cos(np.radians(turn)), np.sin(np.radians(turn))
        self.R = scale * np.array([[c, -q, 0], [q, c, 0], [0, 0, 1]])
        self.t = np.array(origin, float)
        self.k = scale

    def world_xyz(self, p):
        return np.asarray(p, float) @ self.R.T + self.t

    # ---------------------------------------------------------- materials
    def _new(self, key):
        m = bpy.data.materials.new(key)
        m.use_nodes = True
        self.cache[key] = m
        return m, m.node_tree.nodes["Principled BSDF"], m.node_tree

    def matte(self, colour="ivory", rough=0.55, spec=0.4, metal=0.0, coat=0.0, glow=0.0, attr=None):
        key = f"matte{colour}{rough}{spec}{metal}{coat}{glow}{attr}"
        if key in self.cache:
            return self.cache[key]
        m, p, t = self._new(key)
        rgb = linear(RGB[colour] if isinstance(colour, str) else colour)
        p.inputs["Base Color"].default_value = (*rgb, 1)
        p.inputs["Roughness"].default_value = rough
        p.inputs["Metallic"].default_value = metal
        p.inputs["Specular IOR Level"].default_value = spec
        p.inputs["Coat Weight"].default_value = coat
        if attr:
            a = t.nodes.new("ShaderNodeAttribute")
            a.attribute_name = attr
            t.links.new(a.outputs["Color"], p.inputs["Base Color"])
            if glow:
                t.links.new(a.outputs["Color"], p.inputs["Emission Color"])
        elif glow:
            p.inputs["Emission Color"].default_value = (*rgb, 1)
        p.inputs["Emission Strength"].default_value = glow
        return m

    def brass(self, rough=0.24):
        return self.matte("brass", rough=rough, metal=1.0, spec=0.6)

    def glass(self, colour="glass", clear=0.86, edge=0.55):
        """Thin sheet that tints toward grazing view. It has no mirror reflection,
        so no light source or data point is ever drawn twice."""
        key = f"glass{colour}{clear}{edge}"
        if key in self.cache:
            return self.cache[key]
        m, p, t = self._new(key)
        n, l = t.nodes, t.links
        n.remove(p)
        rgb = np.array(linear(RGB[colour]))
        through = n.new("ShaderNodeBsdfTransparent")
        through.inputs[0].default_value = (*(clear * (0.6 + 0.4 * rgb / rgb.max())), 1)
        body = n.new("ShaderNodeEmission")
        body.inputs[0].default_value = (*rgb, 1)
        body.inputs[1].default_value = 0.55
        face = n.new("ShaderNodeLayerWeight")
        face.inputs[0].default_value = 0.35
        scale = n.new("ShaderNodeMath")
        scale.operation = "MULTIPLY_ADD"
        scale.inputs[1].default_value = edge
        scale.inputs[2].default_value = (1 - clear) * 0.35
        mix = n.new("ShaderNodeMixShader")
        l.new(face.outputs["Facing"], scale.inputs[0])
        l.new(scale.outputs[0], mix.inputs[0])
        l.new(through.outputs[0], mix.inputs[1])
        l.new(body.outputs[0], mix.inputs[2])
        l.new(mix.outputs[0], n["Material Output"].inputs[0])
        return m

    # ----------------------------------------------------------- geometry
    def mesh(self, name, v, f, mat, colour=None, smooth=False):
        v, f = self.world_xyz(v), np.asarray(f, int)
        me = bpy.data.meshes.new(name)
        me.vertices.add(len(v))
        me.vertices.foreach_set("co", v.ravel())
        k = f.shape[1]
        me.loops.add(f.size)
        me.loops.foreach_set("vertex_index", f.ravel())
        me.polygons.add(len(f))
        me.polygons.foreach_set("loop_start", np.arange(0, f.size, k))
        me.update(calc_edges=True)
        if colour is not None:
            a = me.attributes.new("tint", "FLOAT_COLOR", "POINT")
            a.data.foreach_set("color", np.c_[linear(colour), np.ones(len(v))].ravel())
        if smooth:
            me.polygons.foreach_set("use_smooth", np.ones(len(f), bool))
        me.materials.append(mat)
        ob = bpy.data.objects.new(name, me)
        self.scene.collection.objects.link(ob)
        return ob

    def sheet(self, name, grid, mat, colour=None, smooth=True, wrap=False):
        """grid has shape (rows, columns, 3)."""
        r, c = grid.shape[:2]
        i, j = np.meshgrid(np.arange(r - 1), np.arange(c if wrap else c - 1), indexing="ij")
        j1 = (j + 1) % c
        f = np.stack([i * c + j, i * c + j1, (i + 1) * c + j1, (i + 1) * c + j], -1).reshape(-1, 4)
        col = None if colour is None else np.asarray(colour).reshape(-1, 3)
        return self.mesh(name, grid.reshape(-1, 3), f, mat, col, smooth)

    def tube(self, name, path, radius, mat, colour=None, sides=12, cap=True, up=None):
        """Round tube along a polyline using a parallel-transported frame."""
        p = np.asarray(path, float)
        t = np.gradient(p, axis=0)
        t /= np.linalg.norm(t, axis=1, keepdims=True)
        n = np.zeros_like(p)
        a = np.eye(3)[np.argmin(np.abs(t[0]))]
        n[0] = a - (a @ t[0]) * t[0]
        for i in range(1, len(p)):
            n[i] = n[i - 1] - (n[i - 1] @ t[i]) * t[i]
        n /= np.linalg.norm(n, axis=1, keepdims=True)
        b = np.cross(t, n)
        rad = np.broadcast_to(np.asarray(radius, float), (len(p),))
        th = np.arange(sides) * 2 * np.pi / sides
        g = p[:, None] + rad[:, None, None] * (np.cos(th)[:, None] * n[:, None] + np.sin(th)[:, None] * b[:, None])
        col = None if colour is None else np.repeat(np.asarray(colour)[:, None], sides, 1)
        ob = self.sheet(name, g, mat, col, wrap=True)
        if cap:
            self.grains(name + "caps", p[[0, -1]], rad[[0, -1]], mat,
                        None if colour is None else np.asarray(colour)[[0, -1]])
        return ob

    def rod(self, name, a, b, radius, mat):
        return self.tube(name, np.linspace(a, b, 3), radius, mat, sides=16)

    def box(self, name, lo, hi, mat):
        lo, hi = np.asarray(lo, float), np.asarray(hi, float)
        v = np.array([[(lo, hi)[(i >> k) & 1][k] for k in range(3)] for i in range(8)])
        f = [[0, 2, 3, 1], [4, 5, 7, 6], [0, 1, 5, 4], [2, 6, 7, 3], [0, 4, 6, 2], [1, 3, 7, 5]]
        return self.mesh(name, v, f, mat)

    def grains(self, name, p, radius, mat, colour=None):
        """One rendered sphere per row. Cycles draws these as exact spheres."""
        p = self.world_xyz(p)
        me = bpy.data.meshes.new(name)
        me.vertices.add(len(p))
        me.vertices.foreach_set("co", p.ravel())
        r = me.attributes.new("grain", "FLOAT", "POINT")
        r.data.foreach_set("value", self.k * np.broadcast_to(np.asarray(radius, float), (len(p),)))
        if colour is not None:
            a = me.attributes.new("tint", "FLOAT_COLOR", "POINT")
            a.data.foreach_set("color", np.c_[linear(colour), np.ones(len(p))].ravel())
        me.materials.append(mat)
        ob = bpy.data.objects.new(name, me)
        self.scene.collection.objects.link(ob)
        g = bpy.data.node_groups.new(name, "GeometryNodeTree")
        g.interface.new_socket("Geometry", in_out="INPUT", socket_type="NodeSocketGeometry")
        g.interface.new_socket("Geometry", in_out="OUTPUT", socket_type="NodeSocketGeometry")
        i, o = g.nodes.new("NodeGroupInput"), g.nodes.new("NodeGroupOutput")
        pts = g.nodes.new("GeometryNodeMeshToPoints")
        size = g.nodes.new("GeometryNodeInputNamedAttribute")
        size.data_type = "FLOAT"
        size.inputs["Name"].default_value = "grain"
        paint = g.nodes.new("GeometryNodeSetMaterial")
        paint.inputs["Material"].default_value = mat
        g.links.new(i.outputs[0], pts.inputs["Mesh"])
        g.links.new(size.outputs["Attribute"], pts.inputs["Radius"])
        g.links.new(pts.outputs[0], paint.inputs[0])
        g.links.new(paint.outputs[0], o.inputs[0])
        ob.modifiers.new("points", "NODES").node_group = g
        return ob

    # ------------------------------------------------------- light, camera
    def light(self, at, target, size, power, colour=(1, 1, 1)):
        d = bpy.data.lights.new("area", "AREA")
        d.shape, d.size, d.energy, d.color = "DISK", size, power, colour
        ob = bpy.data.objects.new("area", d)
        ob.location = at
        ob.rotation_euler = (Vector(target) - Vector(at)).to_track_quat("-Z", "Y").to_euler()
        ob.visible_camera = False
        self.scene.collection.objects.link(ob)
        return ob

    def camera(self, at, target, lens=50, ortho=None, shift=(0, 0)):
        d = bpy.data.cameras.new("camera")
        d.lens, d.clip_end = lens, 1000
        d.shift_x, d.shift_y = shift
        if ortho:
            d.type, d.ortho_scale = "ORTHO", ortho
        ob = bpy.data.objects.new("camera", d)
        ob.location = at
        ob.rotation_euler = (Vector(target) - Vector(at)).to_track_quat("-Z", "Y").to_euler()
        self.scene.collection.objects.link(ob)
        self.scene.camera = ob
        return ob

    def mark(self, name, p):
        """Remember a world point (or polyline) so vector labels can find it."""
        self.marks[name] = np.atleast_2d(self.world_xyz(p))

    def anchors(self):
        """Page position of every marked point, as fractions of width and height."""
        bpy.context.view_layer.update()
        cam = self.scene.camera
        return {k: [[*world_to_camera_view(self.scene, cam, Vector(q))[:2]] for q in v]
                for k, v in self.marks.items()}

    def render(self, path):
        path = Path(path)
        path.parent.mkdir(parents=True, exist_ok=True)
        path.with_suffix(".json").write_text(json.dumps(self.anchors(), indent=0) + "\n")
        self.scene.render.image_settings.file_format = "PNG"
        self.scene.render.image_settings.color_mode = "RGBA"
        self.scene.render.filepath = str(path)
        bpy.ops.render.render(write_still=True)
