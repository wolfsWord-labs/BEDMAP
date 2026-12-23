# Copyright (C) 2026 Alperen Sözer
# SPDX-License-Identifier: AGPL-3.0-or-later
# Free software under the GNU Affero General Public License, version 3 or later (LICENSE); commercial licence: COMMERCIAL.md.
"""PKS (bedmap/pks.py) on any GPU through WebGPU (wgpu: Vulkan, Metal, Direct3D 12), single precision.

The same physics and tables as pks.beamDose; per beam and per grid (the coarse cube, its part inside the fine box, the
fine box, the coarse cube's 4 mm blocks) four steps, all on the GPU:
    TERMA      one invocation per column of the beam grid: the density read from the patient grid (trilinear, 0
               outside), summed from the source side down (the depth), Psi dens exp(-mu depth) of the two Co-60 lines
               written as the real and the imaginary part of one complex grid, zero in the padding
    FFT        bedmap/wgpuFft.py, one forward transform for both lines: their own transforms are
               (Z(k) +- conj Z(-k)) / 2
    kernels    S(k) = F1 K1 + F2 K2 with the kernels' transforms (made once per padded size on the CPU, double
               precision, kept on the GPU as their half spectrum); one inverse transform, its real part the dose grid
    sampling   trilinear at the asked points (held at the grid's edge), added to the points' sums per collimator with
               the beam's weight (a compensated sum); inside the fine box the coarse short range out, the fine in
The 4 mm blocks (the long kernel beyond pks.LONG_SPLIT_MM): the coarse TERMA's 2 x 2 x 2 block sums (one small
shader between the coarse TERMA and its transform), then the same steps with the 4 mm kernels, the dose read between
the blocks' centres.  The padded sizes: the next product of 2, 3 and 5 at or above the grid + the kernel's
half-width, as in pks.py.  The
focus (pks.beamFocus) is the same convolution read at the focus, not the direct sums of the CuPy engine.

ROI boxes (pks.setRoiBoxes): after the fine box, for every box this beam can reach, the same four steps on the box's
0.25 mm grid with three differences.  The depth at the grid's source-side face comes from the fine box (its columns
summed above that face by one small shader, read between them by the TERMA step); Psi and mu are read from the radial
tables at the grid's planes (sent per beam, pks.Physics.roiPlanes) with the capsule tilt's part from the fine box's
nodes; and the sampling adds the result only at the points of that box, which the fine box's sampling leaves out.
Its two complex grids are a pair of their own.

One (collimator, ring) Psi per grid on the GPU at a time, a few kernel transforms, one density; the beams of a shot are
sent one command buffer each and read back once.
"""
import time

import numpy as np

from . import wgpuFft

KERNELS_KEPT = 8                              # the kernel transforms kept: four kinds for two collimators
MANY_POINTS = 200000                          # more points: their extent from the farthest one, not beam by beam
SYNC_EVERY = 8                                # beams sent before waiting for the GPU
PROFILE = {'on': False}                       # True: every step sent and waited for on its own (pks.TIMES gets the split)

_DENSITY = """
fn density(c: vec3<f32>) -> f32 {
    let top = vec3<f32>(u.dn.xyz - vec3<u32>(1u));
    if (!(all(c >= vec3<f32>(0.0)) && all(c <= top))) { return 0.0; }
    let i = min(vec3<u32>(floor(c)), u.dn.xyz - vec3<u32>(2u));
    let f = c - vec3<f32>(i);
    let b = (i.x * u.dn.y + i.y) * u.dn.z + i.z;
    let sy = u.dn.z; let sx = u.dn.y * u.dn.z;
    let v00 = mix(dens[b], dens[b + 1u], f.z); let v01 = mix(dens[b + sy], dens[b + sy + 1u], f.z);
    let v10 = mix(dens[b + sx], dens[b + sx + 1u], f.z); let v11 = mix(dens[b + sx + sy], dens[b + sx + sy + 1u], f.z);
    return mix(mix(v00, v01, f.y), mix(v10, v11, f.y), f.x);
}
"""

# the fine box's depth at one of its planes (the source-side face of an ROI grid), per fine column: half the fine
# step times (the densities above the plane + half the plane's own), summed from the source side as pks.beamDose does
ROI_DEPTH = """
struct U {
    dn: vec4<u32>,         // the patient grid; the dispatch's row
    k: vec4<u32>,          // the plane, the fine box's planes, its nodes across
    c0: vec4<f32>, c1: vec4<f32>, c2: vec4<f32>,
    off: vec4<f32>,        // patient voxel of the fine box's first node; its step along z (mm)
};
@group(0) @binding(0) var<uniform> u: U;
@group(0) @binding(1) var<storage, read> dens: array<f32>;
@group(0) @binding(2) var<storage, read_write> dst: array<f32>;
""" + _DENSITY + """
@compute @workgroup_size(64)
fn main(@builtin(global_invocation_id) gid: vec3<u32>) {
    let g = gid.x + gid.y * u.dn.w;
    if (g >= u.k.z * u.k.z) { return; }
    let base = u.off.xyz + u.c1.xyz * f32(g / u.k.z) + u.c2.xyz * f32(g % u.k.z);
    var cum = 0.0;
    for (var zz = u.k.y; zz > u.k.x + 1u; zz = zz - 1u) { cum = cum + density(base + u.c0.xyz * f32(zz - 1u)); }
    var out = 0.0;
    if (u.k.x < u.k.y) {
        let d = density(base + u.c0.xyz * f32(u.k.x));
        out = ((cum + d) - 0.5 * d) * u.off.w;
    }
    dst[g] = out;
}
"""

# the TERMA of both lines on an ROI box's 0.25 mm grid, as pks._roiDose
ROI_TERMA = """
struct U {
    N: vec4<u32>,          // the padded grid (z, y, x)
    n: vec4<u32>,          // the box's grid inside it
    dn: vec4<u32>,         // the patient grid; the dispatch's row
    tab: vec4<u32>,        // radial knots, the fine box's nodes across, 1 with the capsule tilt's table
    fdim: vec4<u32>,       // the fine box's whole grid (z, y, x) and its number of nodes
    k0: vec4<i32>,         // the box grid's first node in the fine box's whole grid (z, y, x)
    c0: vec4<f32>, c1: vec4<f32>, c2: vec4<f32>,
    off: vec4<f32>,        // patient voxel of the box grid's first node; its step (mm)
    lat: vec4<f32>,        // the first node across (y, x; mm), the radial step, the fine box's first node across
};
@group(0) @binding(0) var<uniform> u: U;
@group(0) @binding(1) var<storage, read> dens: array<f32>;
@group(0) @binding(2) var<storage, read> planes: array<f32>;       // Psi1, mu1, Psi2, mu2 on [plane][radius]
@group(0) @binding(3) var<storage, read> above: array<f32>;        // the fine box's depth at the source-side face
@group(0) @binding(4) var<storage, read> tilt: array<f32>;         // the tilt's part of Psi1, Psi2 on the fine nodes
@group(0) @binding(5) var<storage, read_write> dst: array<vec2<f32>>;
""" + _DENSITY + """
fn tiltAt(line: u32, k: vec3<i32>) -> f32 {
    if (k.x < 0 || k.x >= i32(u.fdim.x) || k.y < 0 || k.y >= i32(u.fdim.y) || k.z < 0 || k.z >= i32(u.fdim.z)) { return 0.0; }
    return tilt[line * u.fdim.w + (u32(k.x) * u.fdim.y + u32(k.y)) * u.fdim.z + u32(k.z)];
}

// between the fine nodes: the mean of the two neighbours along every axis the node lies half-way on
fn tiltHere(line: u32, j: vec3<u32>) -> f32 {
    let k = u.k0.xyz + vec3<i32>(j / vec3<u32>(2u));
    let odd = vec3<i32>(j % vec3<u32>(2u));
    var sum = 0.0;
    for (var a = 0; a <= odd.x; a = a + 1) { for (var b = 0; b <= odd.y; b = b + 1) { for (var c = 0; c <= odd.z; c = c + 1) {
        sum = sum + tiltAt(line, k + vec3<i32>(a, b, c));
    } } }
    return sum / f32((1 + odd.x) * (1 + odd.y) * (1 + odd.z));
}

@compute @workgroup_size(64)
fn main(@builtin(global_invocation_id) gid: vec3<u32>) {
    let g = gid.x + gid.y * u.dn.w;
    if (g >= u.N.y * u.N.z) { return; }
    let y = g / u.N.z; let x = g % u.N.z;
    let inside = y < u.n.y && x < u.n.z;
    let yy = u.lat.x + u.off.w * f32(y); let xx = u.lat.y + u.off.w * f32(x);
    // the depth above the grid, between the fine box's columns
    let nl = u.tab.y;
    let fy = clamp((yy - u.lat.w) / (2.0 * u.off.w), 0.0, f32(nl - 1u)); let fx = clamp((xx - u.lat.w) / (2.0 * u.off.w), 0.0, f32(nl - 1u));
    let iy = min(u32(floor(fy)), nl - 2u); let ix = min(u32(floor(fx)), nl - 2u);
    let ty = fy - f32(iy); let tx = fx - f32(ix);
    let pre = mix(mix(above[iy * nl + ix], above[iy * nl + ix + 1u], tx), mix(above[(iy + 1u) * nl + ix], above[(iy + 1u) * nl + ix + 1u], tx), ty);
    // the radius on the tables' knots
    let r = sqrt(yy * yy + xx * xx);
    let nr = u.tab.x;
    let ir = min(u32(r / u.lat.z), nr - 2u);
    let fr = (r - f32(ir) * u.lat.z) / u.lat.z;
    let cnt = u.n.x * nr;
    var cum = 0.0; var dtop = 0.0;
    for (var zz = u.N.x; zz > 0u; zz = zz - 1u) {
        let z = zz - 1u;
        let o = (z * u.N.y + y) * u.N.z + x;
        if (!inside || z >= u.n.x) { dst[o] = vec2<f32>(0.0, 0.0); continue; }
        let d = density(u.off.xyz + u.c0.xyz * f32(z) + u.c1.xyz * f32(y) + u.c2.xyz * f32(x));
        if (z == u.n.x - 1u) { dtop = d; }
        cum = cum + d;
        let depth = ((cum - 0.5 * d) - 0.5 * dtop) * u.off.w + pre;
        let p = z * nr + ir;
        var psi1 = planes[p] * (1.0 - fr) + planes[p + 1u] * fr;
        let mu1 = planes[cnt + p] * (1.0 - fr) + planes[cnt + p + 1u] * fr;
        var psi2 = planes[2u * cnt + p] * (1.0 - fr) + planes[2u * cnt + p + 1u] * fr;
        let mu2 = planes[3u * cnt + p] * (1.0 - fr) + planes[3u * cnt + p + 1u] * fr;
        if (u.tab.z == 1u) {
            psi1 = psi1 + tiltHere(0u, vec3<u32>(z, y, x)); psi2 = psi2 + tiltHere(1u, vec3<u32>(z, y, x));
        }
        dst[o] = vec2<f32>(exp(-(mu1 * depth)) * d * psi1, exp(-(mu2 * depth)) * d * psi2);
    }
}
"""

TERMA = """
struct U {
    N: vec4<u32>,          // the padded grid (z, y, x)
    n: vec4<u32>,          // the beam grid inside it
    lay: vec4<u32>,        // the Psi tables' grid (z, y, x) and its number of voxels
    layOff: vec4<u32>,     // the beam grid's first voxel in the Psi tables
    gOff: vec4<u32>,       // the beam grid's first voxel in the grid the density map starts from
    dn: vec4<u32>,         // the patient grid; the dispatch's row
    c0: vec4<f32>, c1: vec4<f32>, c2: vec4<f32>,   // patient voxel per step along z, y, x of the beam grid
    off: vec4<f32>,        // patient voxel of the map's first voxel; the beam grid's step along z (mm)
};
@group(0) @binding(0) var<uniform> u: U;
@group(0) @binding(1) var<storage, read> dens: array<f32>;
@group(0) @binding(2) var<storage, read> lay: array<f32>;
@group(0) @binding(3) var<storage, read_write> dst: array<vec2<f32>>;

""" + _DENSITY + """
@compute @workgroup_size(64)
fn main(@builtin(global_invocation_id) gid: vec3<u32>) {
    let g = gid.x + gid.y * u.dn.w;
    if (g >= u.N.y * u.N.z) { return; }
    let y = g / u.N.z; let x = g % u.N.z;
    let inside = y < u.n.y && x < u.n.z;
    let cnt = u.lay.w;
    var cum = 0.0;
    for (var zz = u.N.x; zz > 0u; zz = zz - 1u) {
        let z = zz - 1u;
        let o = (z * u.N.y + y) * u.N.z + x;
        if (!inside || z >= u.n.x) { dst[o] = vec2<f32>(0.0, 0.0); continue; }
        let gi = vec3<f32>(vec3<u32>(z, y, x) + u.gOff.xyz);
        let d = density(u.off.xyz + u.c0.xyz * gi.x + u.c1.xyz * gi.y + u.c2.xyz * gi.z);
        cum = cum + d;
        let depth = (cum - 0.5 * d) * u.off.w;
        let li = ((z + u.layOff.x) * u.lay.y + (y + u.layOff.y)) * u.lay.z + (x + u.layOff.z);
        dst[o] = vec2<f32>(lay[li] * d * exp(-lay[cnt + li] * depth), lay[2u * cnt + li] * d * exp(-lay[3u * cnt + li] * depth));
    }
}
"""

COMBINE = """
struct U { N: vec4<u32>, misc: vec4<u32>, f: vec4<f32> };      // N.w: the half spectrum's length; misc: count, row
@group(0) @binding(0) var<uniform> u: U;
@group(0) @binding(1) var<storage, read> src: array<vec2<f32>>;
@group(0) @binding(2) var<storage, read> kern: array<vec4<f32>>;
@group(0) @binding(3) var<storage, read_write> dst: array<vec2<f32>>;

fn mul(a: vec2<f32>, b: vec2<f32>) -> vec2<f32> { return vec2<f32>(a.x * b.x - a.y * b.y, a.x * b.y + a.y * b.x); }

@compute @workgroup_size(64)
fn main(@builtin(global_invocation_id) gid: vec3<u32>) {
    let g = gid.x + gid.y * u.misc.y;
    if (g >= u.misc.x) { return; }
    let k = g % u.N.z; let r = g / u.N.z; let j = r % u.N.y; let i = r / u.N.y;
    let mi = (u.N.x - i) % u.N.x; let mj = (u.N.y - j) % u.N.y; let mk = (u.N.z - k) % u.N.z;
    let a = src[g];
    let c = src[(mi * u.N.y + mj) * u.N.z + mk];
    let b = vec2<f32>(c.x, -c.y);
    var K: vec4<f32>;
    if (k < u.N.w) { K = kern[(i * u.N.y + j) * u.N.w + k]; }
    else { let q = kern[(mi * u.N.y + mj) * u.N.w + mk]; K = vec4<f32>(q.x, -q.y, q.z, -q.w); }
    let f1 = 0.5 * (a + b);                    // the first line's transform
    let e = 0.5 * (a - b);
    let f2 = vec2<f32>(e.y, -e.x);             // the second line's: (a - b) / (2 i)
    dst[g] = (mul(f1, K.xy) + mul(f2, K.zw)) * u.f.x;
}
"""

# the coarse TERMA's 2 x 2 x 2 block sums (both lines), into the 4 mm grid's padded layout (zero in its padding)
BLOCKS = """
struct U { N2: vec4<u32>, N4: vec4<u32>, misc: vec4<u32> };   // misc: blocks per side, the dispatch's row, the count
@group(0) @binding(0) var<uniform> u: U;
@group(0) @binding(1) var<storage, read> src: array<vec2<f32>>;
@group(0) @binding(2) var<storage, read_write> dst: array<vec2<f32>>;

@compute @workgroup_size(64)
fn main(@builtin(global_invocation_id) gid: vec3<u32>) {
    let g = gid.x + gid.y * u.misc.y;
    if (g >= u.misc.z) { return; }
    let X = g % u.N4.z; let r = g / u.N4.z; let Y = r % u.N4.y; let Z = r / u.N4.y;
    var s = vec2<f32>(0.0, 0.0);
    if (Z < u.misc.x && Y < u.misc.x && X < u.misc.x) {
        for (var a = 0u; a < 2u; a = a + 1u) { for (var b = 0u; b < 2u; b = b + 1u) { for (var c = 0u; c < 2u; c = c + 1u) {
            let z = 2u * Z + a; let y = 2u * Y + b; let x = 2u * X + c;
            if (z < u.N2.x && y < u.N2.y && x < u.N2.z) { s = s + src[(z * u.N2.y + y) * u.N2.z + x]; }
        } } }
    }
    dst[g] = s;
}
"""

SAMPLE = """
struct U {
    N: vec4<u32>,          // the padded grid
    n: vec4<u32>,          // the beam grid; w: 0 every point, 1 those inside the fine box, 2 of them those not in an
                           // ROI box this beam computes, 3 of them those of one ROI box
    misc: vec4<u32>,       // points, row, collimator index; w: the ROI boxes this beam computes (bits), or the one box
    r0: vec4<f32>, r1: vec4<f32>, r2: vec4<f32>,   // the beam frame: u, e2, e1
    o: vec4<f32>,          // the grid's first node (z, y, x; mm), its step
    par: vec4<f32>,        // the weight (signed), the fine box's half-width, the grid's half-length along z
};
@group(0) @binding(0) var<uniform> u: U;
@group(0) @binding(1) var<storage, read> pts: array<vec4<f32>>;
@group(0) @binding(2) var<storage, read> grid: array<vec2<f32>>;
@group(0) @binding(3) var<storage, read_write> sums: array<f32>;
@group(0) @binding(4) var<storage, read_write> comp: array<f32>;

@compute @workgroup_size(64)
fn main(@builtin(global_invocation_id) gid: vec3<u32>) {
    let i = gid.x + gid.y * u.misc.y;
    if (i >= u.misc.x) { return; }
    let w = pts[i].xyz;
    let q = vec3<f32>(dot(u.r0.xyz, w), dot(u.r1.xyz, w), dot(u.r2.xyz, w));
    if (u.n.w >= 1u && !(abs(q.y) <= u.par.y && abs(q.z) <= u.par.y && abs(q.x) <= u.par.z)) { return; }
    let box = u32(pts[i].w);                   // the point's ROI box (pks.roiFlags), 0: none
    if (u.n.w == 2u && box > 0u && ((u.misc.w >> (box - 1u)) & 1u) == 1u) { return; }
    if (u.n.w == 3u && box != u.misc.w) { return; }
    let top = vec3<f32>(u.n.xyz - vec3<u32>(1u));
    let c = clamp((q - u.o.xyz) / u.o.w, vec3<f32>(0.0), top);
    let i0 = min(vec3<u32>(floor(c)), u.n.xyz - vec3<u32>(2u));
    let f = c - vec3<f32>(i0);
    let b = (i0.x * u.N.y + i0.y) * u.N.z + i0.z;
    let sy = u.N.z; let sx = u.N.y * u.N.z;
    let v00 = mix(grid[b].x, grid[b + 1u].x, f.z); let v01 = mix(grid[b + sy].x, grid[b + sy + 1u].x, f.z);
    let v10 = mix(grid[b + sx].x, grid[b + sx + 1u].x, f.z); let v11 = mix(grid[b + sx + sy].x, grid[b + sx + sy + 1u].x, f.z);
    let v = u.par.x * mix(mix(v00, v01, f.y), mix(v10, v11, f.y), f.x);
    let k = 3u * i + u.misc.z;
    let s = sums[k]; let y = v - comp[k]; let t = s + y;
    comp[k] = (t - s) - y; sums[k] = t;
}
"""

_RUNNER = {}


def runner():
    """The pipelines and buffers on wgpuEngine's device, made once."""
    if 'r' not in _RUNNER:
        _RUNNER['r'] = Runner()
    return _RUNNER['r']


def _words(*parts):
    """A uniform block: tuples of four numbers, float32 for floats, else int32 with a negative one, else uint32."""
    out = b''
    for p in parts:
        p = list(p) + [0] * (4 - len(p))
        kind = np.float32 if any(isinstance(v, (float, np.floating)) for v in p) else np.int32 if min(p) < 0 else np.uint32
        out += np.array(p, kind).tobytes()
    return np.frombuffer(out, np.uint8)


class Runner:
    def __init__(self):
        from . import wgpuEngine
        self.eng = eng = wgpuEngine.engine()
        self.wgpu = wgpu = eng.wgpu
        self.dev = dev = eng.device
        make = lambda code: dev.create_compute_pipeline(layout='auto', compute={
            'module': dev.create_shader_module(code=code), 'entry_point': 'main'})
        self.pTerma, self.pCombine, self.pSample, self.pBlocks = make(TERMA), make(COMBINE), make(SAMPLE), make(BLOCKS)
        self.make, self.pRoi = make, None    # the ROI boxes' two shaders, compiled when a box is first computed
        self.workRoi = None                  # the two complex grids of the ROI boxes
        self.work4 = None                    # the two complex grids of the 4 mm blocks
        self.tiltHeld = None                 # ((collimator, ring), buffer): the capsule tilt's part of Psi, fine nodes
        self.above = None                    # the fine box's depth at a plane, per fine column
        self.rw = wgpu.BufferUsage.STORAGE | wgpu.BufferUsage.COPY_SRC | wgpu.BufferUsage.COPY_DST
        self.work = None                     # (elements, a, b): the two complex grids every step works between
        self.layHeld = {}                    # grid -> (key, buffer, dims)
        self.kernels = {}                    # (kind, N) -> (buffer, uniform, N)
        self.density = None                  # (the Density, its values' buffer)
        self.limit = int(eng.adapter.limits['max-storage-buffer-binding-size'])

    # -- the buffers ---------------------------------------------------------------------------------------------
    def sync(self, buf):
        """Wait for everything sent so far (a few bytes of `buf` read back)."""
        self.dev.queue.read_buffer(buf, 0, 8)

    def fits(self, nbytes, what):
        """An error when one buffer of nbytes is more than this GPU binds to a shader."""
        if nbytes > self.limit:
            raise ValueError(f'PKS on wgpu: {what} needs {nbytes >> 20} MB in one buffer, this GPU binds {self.limit >> 20} MB')

    def workBuffers(self, elements, name='work'):
        held = getattr(self, name)
        if held is None or held[0] < elements:
            self.fits(8 * elements, f'a beam grid of {elements} voxels')
            if held is not None:
                self.eng.release(held[1], held[2])
            size = 8 * int(elements)
            held = (elements, self.dev.create_buffer(size=size, usage=self.rw), self.dev.create_buffer(size=size, usage=self.rw))
            setattr(self, name, held)
        return held[1], held[2]

    def bytes(self):
        """The bytes of the buffers held between beams: the complex grids, Psi, the kernels' transforms, the density,
        the ROI boxes' tables (what PKS keeps on the GPU; a beam's own small buffers and the points aside)."""
        size = lambda b: int(b.size)
        total = sum(2 * size(w[1]) for w in (self.work, self.workRoi, self.work4) if w is not None)
        total += sum(size(h[1]) for h in self.layHeld.values()) + sum(size(k[0]) for k in self.kernels.values())
        total += sum(size(x[1]) for x in (self.density, self.tiltHeld) if x is not None)
        return total + (size(self.above) if self.above is not None else 0)

    def tiltBuffer(self, c, ring):
        """The capsule tilt's part of Psi of both lines on the fine box's nodes, or None without one: (buffer, dims)."""
        from . import pks
        ph = pks.physics()
        orient = ph.radial(c, ring)[3]
        dims = (len(ph.axfZ), len(ph.axf), len(ph.axf))
        if orient is None:
            return None, dims
        cnt = int(np.prod(dims))
        if self.tiltHeld is None or self.tiltHeld[0] != (c, ring):
            buf = self.tiltHeld[1] if self.tiltHeld is not None else self.dev.create_buffer(size=8 * cnt, usage=self.rw)
            for i, (E, _) in enumerate(ph.wb.LINES):
                d = np.zeros(cnt, np.float32)
                d[orient[E][0]] = orient[E][1]
                self.dev.queue.write_buffer(buf, 4 * cnt * i, d)
            self.tiltHeld = ((c, ring), buf)
        return self.tiltHeld[1], dims

    def densityBuffer(self, dens):
        if self.density is None or self.density[0] is not dens:
            if self.density is not None:
                self.eng.release(self.density[1])
            v = np.ascontiguousarray(np.asarray(dens.values), np.float32)
            if min(v.shape) < 2:
                raise ValueError('PKS on wgpu: the density grid needs two voxels along every axis')
            self.fits(v.nbytes, 'the density grid')
            self.density = (dens, self.eng.buffer(v.ravel()), v.shape)
        return self.density[1], self.density[2]

    def layBuffer(self, c, ring, grid):
        """Psi and its attenuation of both lines laid on the beam grid, on the GPU: (buffer, dims)."""
        from . import pks
        held = self.layHeld.get(grid)
        if held is None or held[0] != (c, ring):
            ph = pks.physics()
            lay = ph.psiLaid(c, ring, grid)
            parts = [lay[k] for E, _ in ph.wb.LINES for k in (E, ('mu', E))]
            dims, cnt = parts[0].shape, parts[0].size
            self.fits(16 * cnt, f'Psi on the {grid} beam grid')
            buf = held[1] if held is not None else self.dev.create_buffer(size=16 * cnt, usage=self.rw)
            for i, p in enumerate(parts):
                self.dev.queue.write_buffer(buf, 4 * cnt * i, np.ascontiguousarray(p, np.float32))
            self.layHeld[grid] = held = ((c, ring), buf, dims)
        return held[1], held[2]

    def kernel(self, kind, shape, half=None):
        """The transforms of the two lines' kernels laid circularly for a grid of `shape` (as pks.Physics.wrappedFft):
        (buffer of the half spectrum, the combine step's uniform, the padded size N)."""
        import scipy.fft
        from . import pks
        ph = pks.physics()
        lines = [E for E, _ in ph.wb.LINES]
        if len(lines) != 2:
            raise ValueError('PKS on wgpu: two Co-60 lines')
        pick = {'inner': ph.innerKernel, 'outer4': lambda E: ph.outerKernel4(E, half if half is not None else pks.COARSE_HALF),
                'box': lambda E: ph.Ks['coarse'][E], 'fine': lambda E: ph.Ks['fine'][E], 'roi': ph.roiKernel}[kind]
        Ks = [np.asarray(pick(E)) for E in lines]
        N = tuple(wgpuFft.nextFast(a + k // 2) for a, k in zip(shape, Ks[0].shape))
        key = (kind, ph._kc, N, half)
        if key not in self.kernels:
            while len(self.kernels) >= KERNELS_KEPT + 2 * len(pks.ROI['boxes']):
                self.eng.release(self.kernels.pop(next(iter(self.kernels)))[:2])
            half = N[2] // 2 + 1
            self.fits(16 * N[0] * N[1] * half, f'the {kind} kernels on {N[0]} x {N[1]} x {N[2]}')
            arr = np.empty((N[0], N[1], half, 4), np.float32)
            for i, K in enumerate(Ks):
                W = np.zeros(N, np.float64)
                W[:K.shape[0], :K.shape[1], :K.shape[2]] = K
                W = np.roll(W, tuple(-(k // 2) for k in K.shape), axis=(0, 1, 2))
                F = scipy.fft.rfftn(W, workers=-1)
                arr[..., 2 * i], arr[..., 2 * i + 1] = F.real, F.imag
            count = int(np.prod(N))
            uni = self.eng.buffer(_words((N[0], N[1], N[2], half), (count, wgpuFft.ROW), (1.0 / count,)), self.wgpu.BufferUsage.UNIFORM)
            self.kernels[key] = (self.eng.buffer(arr.ravel()), uni, N)
        else:
            self.kernels[key] = self.kernels.pop(key)          # the latest used last
        return self.kernels[key]

    def group(self, pipeline, *buffers):
        return self.dev.create_bind_group(layout=pipeline.get_bind_group_layout(0), entries=[
            {'binding': i, 'resource': {'buffer': b}} for i, b in enumerate(buffers)])

    # -- one beam ------------------------------------------------------------------------------------------------
    def beam(self, c, ring, dens, iso, u, zAxis, w32, pbuf, sbuf, cbuf, ci, weight, reach, farthest=None, boxes=()):
        """One beam's dose times `weight` added to the sums of collimator index ci at the points w32 (pts - iso,
        float32, on the GPU as pbuf).  farthest: the largest distance of a point from the focus, given for many
        points: the grids then reach that far along every axis of the beam (at least as far as the points' extent
        in the beam's frame, which the CuPy engine takes; the convolution is the same linear one) and the fine box
        is always computed."""
        from . import pks
        ph = pks.physics()
        ph.select(c)                                            # the kernels of this collimator's beams
        e1, e2 = pks.beamFrame(u, zAxis)
        axc, axf, axb, axfZ = ph.axc, ph.axf, ph.axb, ph.axfZ
        R = np.stack([u, e2, e1]).astype(np.float32)
        if farthest is None:
            q = w32 @ R.T                                       # (n, 3): z, y, x in the beam's frame
            far = max(reach, float(np.abs(q).max()) if q.size else 0.0)
        else:
            far = max(reach, farthest)
        h = min(pks.COARSE_HALF, max(pks.FINE_HALF + ph.wb.CUT + 2 * pks.COARSE_STEP,
                                     np.ceil((far + 2 * pks.COARSE_STEP) / pks.CROP_STEP) * pks.CROP_STEP))
        kc = (len(axc) - 1) // 2; m = int(round(h / pks.COARSE_STEP))
        kf = (len(axfZ) - 1) // 2; mf = int(round(h / pks.FINE_STEP))
        ax, azf = axc[kc - m:kc + m + 1], axfZ[kf - mf:kf + mf + 1]
        nb = len(axb); i0 = int(round((axb[0] - ax[0]) / pks.COARSE_STEP))
        inBox = farthest is not None or bool(((np.abs(q[:, 1]) <= pks.FINE_HALF) & (np.abs(q[:, 2]) <= pks.FINE_HALF) & (np.abs(q[:, 0]) <= h)).any())
        nc = len(ax)
        # kind, grid of the Psi tables, beam grid, its first voxel in the tables / in the grid the density map starts
        # from, the map's first node and steps, the sampling grid's first node and step, only inside the box, the sign
        jobs = [('inner', 'coarse', (nc, nc, nc), (kc - m,) * 3, (0, 0, 0), (ax[0], ax[0], ax[0]), pks.COARSE_STEP,
                 (ax[0], ax[0], ax[0]), 0, 1.0)]
        windows = {}                                            # box number -> its grid's first node, for this beam
        if inBox:
            for k in boxes:                                     # the ROI boxes with points that this beam can reach
                first = pks.roiWindow(pks.ROI['boxes'][k - 1], iso, u, e2, e1, h)
                if first is not None:
                    windows[k] = first
            jobs.append(('box', 'coarse', (nc, nb, nb), (kc - m, kc - m + i0, kc - m + i0), (0, i0, i0), (ax[0], ax[0], ax[0]),
                         pks.COARSE_STEP, (ax[0], axb[0], axb[0]), 1, -1.0))
            jobs.append(('fine', 'fine', (len(azf), len(axf), len(axf)), (kf - mf, 0, 0), (0, 0, 0), (azf[0], axf[0], axf[0]),
                         pks.FINE_STEP, (azf[0], axf[0], axf[0]), 2 if windows else 1, 1.0))
        mask = sum(1 << (k - 1) for k in windows)
        dbuf, dn = self.densityBuffer(dens)
        steps = []                                              # (name, encode(cp)) in order
        keep = []
        n = len(w32)
        kh = max(pks.KERNEL_MIN_HALF, h)
        kerns = [self.kernel(job[0], job[2], None) for job in jobs]
        a, b = self.workBuffers(max([int(np.prod(k[2])) for k in kerns] + [self.work[0] if self.work else 0]))
        g4 = (nc + 1) // 2                                      # the 4 mm blocks along each axis
        k4buf, k4uni, N4 = self.kernel('outer4', (g4, g4, g4), kh)
        c4, d4 = self.workBuffers(max(int(np.prod(N4)), self.work4[0] if self.work4 else 0), 'work4')
        for (kind, grid, shape, layOff, gOff, first, step, sFirst, box, sign), (kbuf, kuni, N) in zip(jobs, kerns):
            count = int(np.prod(N))
            lbuf, ldims = self.layBuffer(c, ring, grid)
            M = np.column_stack([np.asarray(u, float), np.asarray(e2, float), np.asarray(e1, float)]) * step / dens.step
            off = (np.asarray(iso, float) - dens.origin + np.asarray(u) * first[0] + np.asarray(e2) * first[1]
                   + np.asarray(e1) * first[2]) / dens.step
            tuni = self.eng.buffer(_words(N, shape, ldims + (int(np.prod(ldims)),), layOff, gOff, dn + (wgpuFft.ROW,),
                                          [float(v) for v in M[:, 0]], [float(v) for v in M[:, 1]], [float(v) for v in M[:, 2]],
                                          [float(v) for v in off] + [float(step)]), self.wgpu.BufferUsage.UNIFORM)
            suni = self.eng.buffer(_words(N, shape + (box,), (n, wgpuFft.ROW, ci, mask),
                                          [float(v) for v in R[0]], [float(v) for v in R[1]], [float(v) for v in R[2]],
                                          [float(sFirst[0]), float(sFirst[1]), float(sFirst[2]), float(step)],
                                          [float(sign * weight), float(pks.FINE_HALF), float(h)]), self.wgpu.BufferUsage.UNIFORM)
            keep += [tuni, suni]
            pl = wgpuFft.plan(N, self.eng)
            odd = len(pl.passes) % 2
            z, o = (b, a) if odd else (a, b)                    # the forward transform's result and the other buffer
            res = z if odd else o                               # the inverse's (from o)
            gT = self.group(self.pTerma, tuni, dbuf, lbuf, a)
            gC = self.group(self.pCombine, kuni, z, kbuf, o)
            gS = self.group(self.pSample, suni, pbuf, res, sbuf, cbuf)

            def terma(cp, gT=gT, N=N):
                cp.set_pipeline(self.pTerma); cp.set_bind_group(0, gT); wgpuFft.dispatch(cp, N[1] * N[2])

            def combine(cp, gC=gC, count=count):
                cp.set_pipeline(self.pCombine); cp.set_bind_group(0, gC); wgpuFft.dispatch(cp, count)

            def sample(cp, gS=gS):
                cp.set_pipeline(self.pSample); cp.set_bind_group(0, gS); wgpuFft.dispatch(cp, n)

            steps += [(f'{kind}: TERMA', terma)]
            if kind == 'inner':                                 # the 4 mm blocks from the coarse TERMA, before its transform
                count4 = int(np.prod(N4))
                buni = self.eng.buffer(_words(N + (0,), N4 + (0,), (g4, wgpuFft.ROW, count4)), self.wgpu.BufferUsage.UNIFORM)
                keep.append(buni)
                gB = self.group(self.pBlocks, buni, a, c4)

                def blocks(cp, gB=gB, count4=count4):
                    cp.set_pipeline(self.pBlocks); cp.set_bind_group(0, gB); wgpuFft.dispatch(cp, count4)
                steps.append(('outer4: blocks', blocks))
            steps += [(f'{kind}: FFT', lambda cp, pl=pl, a=a, b=b: pl.encode(cp, a, b)),
                      (f'{kind}: kernels', combine), (f'{kind}: FFT', lambda cp, pl=pl, a=a, b=b, o=o: pl.encode(cp, o, b if o is a else a, True)),
                      (f'{kind}: sampling', sample)]
        # the 4 mm blocks: transform, kernels, inverse, read between the blocks' centres at every point
        count4 = int(np.prod(N4))
        s4 = float(ax[0]) + 0.5 * pks.COARSE_STEP
        suni4 = self.eng.buffer(_words(N4, (g4, g4, g4, 0), (n, wgpuFft.ROW, ci, mask),
                                       [float(v) for v in R[0]], [float(v) for v in R[1]], [float(v) for v in R[2]],
                                       [s4, s4, s4, float(2.0 * pks.COARSE_STEP)],
                                       [float(weight), float(pks.FINE_HALF), float(h)]), self.wgpu.BufferUsage.UNIFORM)
        keep.append(suni4)
        pl4 = wgpuFft.plan(N4, self.eng)
        odd4 = len(pl4.passes) % 2
        z4, o4 = (d4, c4) if odd4 else (c4, d4)
        res4 = z4 if odd4 else o4
        gC4 = self.group(self.pCombine, k4uni, z4, k4buf, o4)
        gS4 = self.group(self.pSample, suni4, pbuf, res4, sbuf, cbuf)

        def combine4(cp, gC4=gC4, count4=count4):
            cp.set_pipeline(self.pCombine); cp.set_bind_group(0, gC4); wgpuFft.dispatch(cp, count4)

        def sample4(cp, gS4=gS4):
            cp.set_pipeline(self.pSample); cp.set_bind_group(0, gS4); wgpuFft.dispatch(cp, n)
        steps += [('outer4: FFT', lambda cp: pl4.encode(cp, c4, d4)), ('outer4: kernels', combine4),
                  ('outer4: FFT', lambda cp: pl4.encode(cp, o4, d4 if o4 is c4 else c4, True)), ('outer4: sampling', sample4)]
        for k, first in windows.items():
            self.roiSteps(steps, keep, k, first, c, ring, dens, iso, u, e1, e2, R, h, azf, n, ci, weight, pbuf, sbuf, cbuf)
        if PROFILE['on']:
            for name, step in steps:
                t0 = time.perf_counter()
                self.run([step]); self.sync(sbuf)
                pks._tick(name, t0)
        else:
            self.run([s for _, s in steps])
        return keep

    def roiSteps(self, steps, keep, k, first, c, ring, dens, iso, u, e1, e2, R, h, azf, nPts, ci, weight, pbuf, sbuf, cbuf):
        """The steps of ROI box number k for one beam, added to `steps` (see the module's text; pks._roiDose)."""
        from . import pks
        ph = pks.physics()
        if self.pRoi is None:
            self.pRoi = (self.make(ROI_DEPTH), self.make(ROI_TERMA))
        box = pks.ROI['boxes'][k - 1]
        shape, _ = pks.roiShape(box[1] - box[0])
        kbuf, kuni, N = self.kernel('roi', shape)
        count = int(np.prod(N))
        a, b = self.workBuffers(max(count, self.workRoi[0] if self.workRoi else 0), 'workRoi')
        dbuf, dn = self.densityBuffer(dens)
        nl = len(ph.axf)
        if self.above is None:
            self.above = self.dev.create_buffer(size=4 * nl * nl, usage=self.rw)
        uv, e2v, e1v = (np.asarray(v, float) for v in (u, e2, e1))
        grid = lambda z0, y0, x0, step: (np.column_stack([uv, e2v, e1v]) * step / dens.step,
                                         (np.asarray(iso, float) - dens.origin + uv * z0 + e2v * y0 + e1v * x0) / dens.step)
        cols = lambda M: [[float(v) for v in M[:, j]] for j in range(3)]
        # the fine box's depth at the plane of the grid's source-side face
        kt = int(round((first[0] + pks.ROI_STEP * (shape[0] - 1) - azf[0]) / pks.FINE_STEP))
        M, off = grid(azf[0], ph.axf[0], ph.axf[0], pks.FINE_STEP)
        duni = self.eng.buffer(_words(dn + (wgpuFft.ROW,), (min(max(kt, 0), 1 << 30), len(azf), nl), *cols(M),
                                      [float(v) for v in off] + [float(pks.FINE_STEP)]), self.wgpu.BufferUsage.UNIFORM)
        gD = self.group(self.pRoi[0], duni, dbuf, self.above)
        # the TERMA on the box's grid
        planes, rho = ph.roiPlanes(c, ring, first[0], shape[0])
        plbuf = self.eng.buffer(planes.ravel())
        tbuf, fdim = self.tiltBuffer(c, ring)
        k0 = (int(round((first[0] - ph.axfZ[0]) / pks.FINE_STEP)), int(round((first[1] - ph.axf[0]) / pks.FINE_STEP)),
              int(round((first[2] - ph.axf[0]) / pks.FINE_STEP)), 0)
        M, off = grid(first[0], first[1], first[2], pks.ROI_STEP)
        tuni = self.eng.buffer(_words(N, shape, dn + (wgpuFft.ROW,), (len(rho), nl, 0 if tbuf is None else 1),
                                      fdim + (int(np.prod(fdim)),), k0, *cols(M), [float(v) for v in off] + [float(pks.ROI_STEP)],
                                      [float(first[1]), float(first[2]), float(rho[1] - rho[0]), float(ph.axf[0])]),
                               self.wgpu.BufferUsage.UNIFORM)
        gT = self.group(self.pRoi[1], tuni, dbuf, plbuf, self.above, self.above if tbuf is None else tbuf, a)
        suni = self.eng.buffer(_words(N, shape + (3,), (nPts, wgpuFft.ROW, ci, k),
                                      [float(v) for v in R[0]], [float(v) for v in R[1]], [float(v) for v in R[2]],
                                      [float(first[0]), float(first[1]), float(first[2]), float(pks.ROI_STEP)],
                                      [float(weight), float(pks.FINE_HALF), float(h)]), self.wgpu.BufferUsage.UNIFORM)
        keep += [duni, tuni, suni, plbuf]
        pl = wgpuFft.plan(N, self.eng)
        odd = len(pl.passes) % 2
        z, o = (b, a) if odd else (a, b)
        res = z if odd else o
        gC = self.group(self.pCombine, kuni, z, kbuf, o)
        gS = self.group(self.pSample, suni, pbuf, res, sbuf, cbuf)

        def depth(cp):
            cp.set_pipeline(self.pRoi[0]); cp.set_bind_group(0, gD); wgpuFft.dispatch(cp, nl * nl)

        def terma(cp):
            cp.set_pipeline(self.pRoi[1]); cp.set_bind_group(0, gT); wgpuFft.dispatch(cp, N[1] * N[2])

        def combine(cp):
            cp.set_pipeline(self.pCombine); cp.set_bind_group(0, gC); wgpuFft.dispatch(cp, count)

        def sample(cp):
            cp.set_pipeline(self.pSample); cp.set_bind_group(0, gS); wgpuFft.dispatch(cp, nPts)

        steps += [('ROI: depth above', depth), ('ROI: TERMA', terma), ('ROI: FFT', lambda cp: pl.encode(cp, a, b)),
                  ('ROI: kernels', combine), ('ROI: FFT', lambda cp: pl.encode(cp, o, b if o is a else a, True)),
                  ('ROI: sampling', sample)]

    def run(self, steps):
        enc = self.dev.create_command_encoder()
        cp = enc.begin_compute_pass()
        for step in steps:
            step(cp)
        cp.end()
        self.dev.queue.submit([enc.finish()])

    # -- a shot --------------------------------------------------------------------------------------------------
    def beams(self, rows, dens, iso, pts, zAxis=None, roi=False):
        """(3, n) float32: sum over rows (collimator, ring, u, weight) of weight x the beam's dose at pts, per
        collimator (geometry.COLLIMATORS).  roi: the points' ROI box numbers (pks.roiFlags), or False for none."""
        from . import geometry, pks
        pts = np.asarray(pts, float).reshape(-1, 3); iso = np.asarray(iso, float)
        n = len(pts)
        if not n or not rows:
            return np.zeros((3, n), np.float32)
        w32 = np.asarray(pts - iso, np.float32)
        p4 = np.zeros((n, 4), np.float32); p4[:, :3] = w32
        boxes = ()
        if roi is not False and roi is not None:
            p4[:, 3] = roi
            boxes = tuple(int(k) for k in np.unique(np.asarray(roi)) if k > 0)
        pbuf = self.eng.buffer(p4)
        sbuf = self.eng.buffer(np.zeros(3 * n, np.float32), self.rw); cbuf = self.eng.buffer(np.zeros(3 * n, np.float32), self.rw)
        reach = pks._reach(dens, iso)
        farthest = float(np.sqrt((w32.astype(np.float64) ** 2).sum(axis=1).max())) if n > MANY_POINTS else None
        keep = []
        t0 = time.perf_counter()
        for k, (c, ring, u, weight) in enumerate(rows):
            keep += self.beam(c, ring, dens, iso, np.asarray(u, float), zAxis, w32, pbuf, sbuf, cbuf,
                              geometry.COLLIMATORS.index(c), np.float32(weight), reach, farthest, boxes)
            if (k + 1) % SYNC_EVERY == 0:
                self.sync(sbuf)
        out = np.frombuffer(self.dev.queue.read_buffer(sbuf), np.float32).reshape(n, 3).T.copy()
        if not PROFILE['on']:
            pks._tick('beams (wgpu)', t0)
        self.eng.release(pbuf, sbuf, cbuf, keep)
        return out


def beamDose(c, ring, dens, iso, u, pts, zAxis=None, roi=False):
    """One beam's dose (uncalibrated) at the points pts (n, 3) on density `dens`: pks.beamDose on wgpu, a numpy array."""
    from . import geometry
    return runner().beams([(c, ring, u, 1.0)], dens, iso, pts, zAxis, roi)[geometry.COLLIMATORS.index(c)]


def beamFocus(c, ring, dens, iso, u, zAxis=None):
    """One beam's dose (uncalibrated) at the focus: the convolution read at the focus (a node of every beam grid)."""
    return float(beamDose(c, ring, dens, iso, u, np.asarray(iso, float)[None, :], zAxis)[0])
