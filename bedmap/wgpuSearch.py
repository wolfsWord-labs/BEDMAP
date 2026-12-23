# Copyright (C) 2026 Alperen Sözer
# SPDX-License-Identifier: AGPL-3.0-or-later
# Free software under the GNU Affero General Public License, version 3 or later (LICENSE); commercial licence: COMMERCIAL.md.
"""The exact searches of compare.gammaExact and compare.distanceToAgreement on the GPU (WebGPU, as wgpuEngine).

The same faces of the Kuhn tetrahedra around each reference voxel (compare._blockSimplices), the same nearest point
on each (gamma: the projection onto the face's affine hull in the space of position / DTA and dose / tolerance, kept
when no weight is negative, by QR rather than the normal equations, which single precision cannot carry where the
dose / tolerance is large, as in the low-dose bands of the local gamma; distance to agreement: the nearest point of the face where E = G, from the same
constrained least squares), in single precision, one thread per voxel.  The faces are visited nearest first (by the
distance of their positions alone, which no point of the face can beat) and a voxel stops at the first face that
cannot improve its smallest value: the result is the smallest over every face of the block, as on the CPU.
"""
import contextlib
import hashlib
from itertools import combinations

import numpy as np

from . import compare, wgpuEngine

WORKGROUP = 64
VOXELS_PER_DISPATCH = 65536
FACES_PER_DISPATCH = 512           # short dispatches: no GPU reset by the operating system, also on small cards
VOXELS_PER_BISECTION = 8192        # a bisection runs all its steps in one dispatch: fewer voxels at a time
INVALID = -1e30                    # a dose not computed there (NaN on the CPU)

SHADER = """
struct Params { n: u32, f0: u32, f1: u32, s0: u32, s1: u32, s2: u32, steps: u32, pad: u32,
                stopAt: f32, cap: f32, top: f32, pad2: f32 };
@group(0) @binding(0) var<uniform> P: Params;
@group(0) @binding(1) var<storage, read> ev: array<f32>;
@group(0) @binding(2) var<storage, read> vox: array<vec4<i32>>;    // i, j, k, flat index
@group(0) @binding(3) var<storage, read> gt: array<vec2<f32>>;     // reference dose, tolerance
@group(0) @binding(4) var<storage, read> offs: array<vec4<i32>>;   // 4 per face: di, dj, dk, flat offset
@group(0) @binding(5) var<storage, read> pos: array<vec4<f32>>;    // 4 per face: position (gamma: / DTA; DTA: mm)
@group(0) @binding(6) var<storage, read> info: array<vec2<f32>>;   // per face: vertices, bound (gamma: squared)
@group(0) @binding(7) var<storage, read_write> best: array<f32>;

const NEG: f32 = -1e-6;

fn unit(i: u32) -> vec4<f32> {
    return vec4<f32>(f32(i == 0u), f32(i == 1u), f32(i == 2u), f32(i == 3u));
}

fn fromOn(i: u32) -> vec4<f32> {                  // 1 for the components i and after
    return vec4<f32>(f32(i == 0u), f32(i <= 1u), f32(i <= 2u), f32(i <= 3u));
}

fn corner(v: vec4<i32>, o: vec4<i32>) -> f32 {
    let a = v.xyz + o.xyz;
    if (a.x < 0 || a.y < 0 || a.z < 0 || a.x >= i32(P.s0) || a.y >= i32(P.s1) || a.z >= i32(P.s2)) { return -2e30; }
    return ev[u32(v.w + o.w)];
}

// gamma^2 of face f at voxel v (1e30 when a corner is outside or not computed, or the nearest point of the hull
// lies outside the face)
fn faceD2(v: vec4<i32>, f: u32, g0: f32, tol: f32) -> f32 {
    let m = u32(info[f].x);
    var q: array<vec4<f32>, 4>;
    var ok = true;
    for (var k = 0u; k < m; k = k + 1u) {
        let e = corner(v, offs[4u * f + k]);
        if (e < -1e29) { ok = false; break; }
        q[k] = vec4<f32>(pos[4u * f + k].xyz, (e - g0) / tol);
    }
    if (!ok) { return 1e30; }
    if (m == 1u) { return dot(q[0], q[0]); }
    // the nearest point of the affine hull: least squares min |c + V w| (c the last vertex, V the others minus
    // it, 4 x r) by Householder QR, backward stable in single precision also where dose / tolerance is large;
    // the squared distance is the part of Q'c outside the columns, taken without a difference of large numbers
    let r = m - 1u;
    var c = q[r];
    var A: array<vec4<f32>, 3>;
    for (var k = 0u; k < r; k = k + 1u) { A[k] = q[k] - c; }
    // components by dot products with unit vectors, not by a variable index (FXC, Direct3D's compiler, cannot
    // unroll loops that index vector components)
    for (var j = 0u; j < r; j = j + 1u) {
        let ej = unit(j);
        var x = A[j] * fromOn(j);
        let nx = length(x);
        if (nx == 0.0) { continue; }
        let alpha = select(nx, -nx, dot(x, ej) > 0.0);
        x = x - alpha * ej;
        let vv = dot(x, x);
        if (vv == 0.0) { continue; }
        for (var k = j; k < r; k = k + 1u) { A[k] = A[k] - (2.0 * dot(x, A[k]) / vv) * x; }
        c = c - (2.0 * dot(x, c) / vv) * x;
    }
    var w: array<f32, 3>;
    var sum = 0.0; var good = true;
    for (var kk = 0u; kk < r; kk = kk + 1u) {
        let k = r - 1u - kk;
        let ek = unit(k);
        var s = -dot(c, ek);
        for (var t = k + 1u; t < r; t = t + 1u) { s = s - dot(A[t], ek) * w[t]; }
        w[k] = s / dot(A[k], ek);
        sum = sum + w[k];
        if (w[k] < NEG) { good = false; }
    }
    if (!(good && 1.0 - sum >= NEG)) { return 1e30; }
    let rest = c * fromOn(r);
    return dot(rest, rest);
}

// the smallest gamma^2 per voxel over faces f0..f1, from best; stopAt: stop at the first value at or below it (pass
// only), cap: faces that cannot go below it are skipped (1 for pass only, 1e30 for the value)
@compute @workgroup_size(64)
fn gamma(@builtin(global_invocation_id) gid: vec3<u32>) {
    let i = gid.x;
    if (i >= P.n) { return; }
    let v = vox[i]; let g0 = gt[i].x; let tol = gt[i].y;
    var b = best[i];
    if (b <= P.stopAt) { return; }
    for (var f = P.f0; f < P.f1; f = f + 1u) {
        if (info[f].y >= min(b, P.cap)) { break; }
        b = min(b, faceD2(v, f, g0, tol));
        if (b <= P.stopAt) { break; }
    }
    best[i] = b;
}

fn passes(v: vec4<i32>, g0: f32, tol: f32) -> bool {
    for (var f = 0u; f < P.f1; f = f + 1u) {
        if (info[f].y >= 1.0) { return false; }
        if (faceD2(v, f, g0, tol) <= 1.0) { return true; }
    }
    return false;
}

// inverse gamma: the bisection of the smallest passing dose tolerance per voxel (tolerance top x norm
// first, then `steps` halvings of [0, top]), as the integer k of the smallest passing tolerance k / 2^steps x top;
// -1 when top itself does not pass.  gt: reference dose, norm
@compute @workgroup_size(64)
fn bisect(@builtin(global_invocation_id) gid: vec3<u32>) {
    let i = gid.x;
    if (i >= P.n) { return; }
    let v = vox[i]; let g0 = gt[i].x; let norm = gt[i].y;
    if (!passes(v, g0, P.top * norm)) { best[i] = -1.0; return; }
    var lo = 0u; var hi = 1u << P.steps;
    for (var s = 0u; s < P.steps; s = s + 1u) {
        let mid = (lo + hi) / 2u;
        if (passes(v, g0, f32(mid) / f32(1u << P.steps) * P.top * norm)) { hi = mid; } else { lo = mid; }
    }
    best[i] = f32(hi);
}

@compute @workgroup_size(64)
fn zeroSet(@builtin(global_invocation_id) gid: vec3<u32>) {
    let i = gid.x;
    if (i >= P.n) { return; }
    let v = vox[i]; let g0 = gt[i].x;
    var b = best[i];
    for (var f = P.f0; f < P.f1; f = f + 1u) {
        let fi = info[f];
        if (fi.y >= b) { break; }
        let m = u32(fi.x);
        var x: array<vec3<f32>, 4>;
        var e: array<f32, 4>;
        var ok = true; var lo = 1e30; var hi = -1e30; var big = 0.0;
        for (var k = 0u; k < m; k = k + 1u) {
            let d = corner(v, offs[4u * f + k]);
            if (d < -1e29) { ok = false; break; }
            x[k] = pos[4u * f + k].xyz; e[k] = d - g0;
            lo = min(lo, e[k]); hi = max(hi, e[k]); big = max(big, abs(e[k]));
        }
        if (!ok || lo > 0.0 || hi < 0.0) { continue; }
        // [2 X'X, 1, e; 1', 0, 0; e', 0, 0] [w; l1; l2] = [0; 1; 0], Gaussian elimination with partial pivoting
        let n = m + 2u;
        var A: array<f32, 42>;
        for (var r = 0u; r < n; r = r + 1u) {
            for (var c = 0u; c < 7u; c = c + 1u) { A[r * 7u + c] = 0.0; }
        }
        for (var r = 0u; r < m; r = r + 1u) {
            for (var c = 0u; c < m; c = c + 1u) { A[r * 7u + c] = 2.0 * dot(x[r], x[c]); }
            A[r * 7u + m] = 1.0; A[m * 7u + r] = 1.0;
            A[r * 7u + m + 1u] = e[r]; A[(m + 1u) * 7u + r] = e[r];
        }
        A[m * 7u + 6u] = 1.0;
        var det = 1.0;
        for (var c = 0u; c < n; c = c + 1u) {
            var p = c; var pv = abs(A[c * 7u + c]);
            for (var r = c + 1u; r < n; r = r + 1u) { if (abs(A[r * 7u + c]) > pv) { pv = abs(A[r * 7u + c]); p = r; } }
            if (p != c) {
                for (var k = 0u; k < 7u; k = k + 1u) { let t = A[c * 7u + k]; A[c * 7u + k] = A[p * 7u + k]; A[p * 7u + k] = t; }
                det = -det;
            }
            let piv = A[c * 7u + c];
            det = det * piv;
            if (piv == 0.0) { break; }
            for (var r = c + 1u; r < n; r = r + 1u) {
                let fr = A[r * 7u + c] / piv;
                for (var k = c; k < 7u; k = k + 1u) { A[r * 7u + k] = A[r * 7u + k] - fr * A[c * 7u + k]; }
            }
        }
        if (!(abs(det) > 1e-12 * (1.0 + big * big))) { continue; }
        var w: array<f32, 6>;
        for (var rr = 0u; rr < n; rr = rr + 1u) {
            let r = n - 1u - rr;
            var s = A[r * 7u + 6u];
            for (var k = r + 1u; k < n; k = k + 1u) { s = s - A[r * 7u + k] * w[k]; }
            w[r] = s / A[r * 7u + r];
        }
        var pt = vec3<f32>(0.0);
        var neg = false;
        for (var k = 0u; k < m; k = k + 1u) { pt = pt + w[k] * x[k]; if (w[k] < NEG) { neg = true; } }
        if (!neg) { b = min(b, length(pt)); }
    }
    best[i] = b;
}
"""

_STATE = {}


def available():
    """The searches can run on the GPU (wgpuEngine.available()) and its shader compiled."""
    if 'ok' not in _STATE:
        try:
            _STATE['ok'] = wgpuEngine.available() and _pipelines() is not None
        except Exception as e:  # noqa: BLE001  (shader refused by the driver)
            _STATE['ok'], _STATE['error'] = False, f'{type(e).__name__}: {e}'
    return _STATE['ok']


def _pipelines():
    if 'pipelines' not in _STATE:
        dev = wgpuEngine.engine().device
        module = dev.create_shader_module(code=SHADER)
        _STATE['pipelines'] = {name: dev.create_compute_pipeline(layout='auto', compute={'module': module, 'entry_point': name})
                               for name in ('gamma', 'zeroSet', 'bisect')}
    return _STATE['pipelines']


def _hullDistance(X):
    """Distance from the origin to the affine hull of the columns of X (3, m) at its nearest point, or inf when that
    point has a negative weight (float64)."""
    m = X.shape[1]
    if m == 1:
        return float(np.linalg.norm(X[:, 0]))
    V = X[:, :-1] - X[:, -1:]
    w = np.linalg.solve(V.T @ V, -V.T @ X[:, -1])
    if (w < -1e-12).any() or 1 - w.sum() < -1e-12:
        return np.inf
    return float(np.linalg.norm(X[:, -1] + V @ w))


def _faces(K, M, scale, fewest, shape):
    """The faces of the block with at least `fewest` vertices, nearest first: offsets (F, 4, 4) int32 (di, dj, dk,
    flat offset), positions (F, 4, 4) float32 (M @ offset / scale), info (F, 2) float32 (vertices, bound), where the
    bound is the distance of the face's positions alone from the voxel (squared for gamma, scale the DTA), a little
    under the exact value so that rounding never drops a face."""
    key = (K, np.asarray(M, float).tobytes(), float(scale), fewest, tuple(shape))
    if key not in _STATE.setdefault('faces', {}):
        Mf = np.asarray(M, float)
        faces = [f for f in compare._blockSimplices(K)]
        near = {}
        for f in faces:                                   # every subset is a face itself, listed earlier (by size)
            X = Mf @ np.array(f, float).T / scale
            d = _hullDistance(X)
            for sub in combinations(f, len(f) - 1) if len(f) > 1 else ():
                d = min(d, near[sub])
            near[f] = d
        faces = [f for f in faces if len(f) >= fewest]
        bound = np.array([near[f] for f in faces])
        order = np.argsort(bound, kind='stable')
        stride = np.array([shape[1] * shape[2], shape[2], 1])
        offs = np.zeros((len(faces), 4, 4), np.int32); posn = np.zeros((len(faces), 4, 4), np.float32)
        for n, j in enumerate(order):
            for k, o in enumerate(faces[j]):
                offs[n, k, :3] = o; offs[n, k, 3] = int(np.dot(o, stride))
                posn[n, k, :3] = Mf @ np.array(o, float) / scale
        b = bound[order]
        info = np.stack([[len(faces[j]) for j in order], (b * b if fewest == 1 else b) * (1 - 1e-5)], axis=1).astype(np.float32)
        cache = _STATE['faces']
        if len(cache) >= 16:
            cache.pop(next(iter(cache)))
        cache[key] = (offs, posn, info)
    return _STATE['faces'][key]


@contextlib.contextmanager
def holding(ev):
    """A block in which the caller does not change the array `ev`: its searches inside the block take the evaluated
    dose already on the GPU without preparing and comparing the whole grid again (compare.gammaExact: one grid, several
    criteria).  Outside such a block every search compares the grid with the one on the GPU."""
    held = _STATE.get('held')
    if held is not None and held[0] is ev:           # already held by an outer block
        yield
        return
    _STATE['held'] = [ev, None]
    try:
        yield
    finally:
        _STATE['held'] = held


def _evaluated(ev):
    """The evaluated dose on the GPU, NaN as INVALID; the last one kept (gammaExact sends it once per criterion), found
    again by its content, or within a holding() block of this very array by the array itself."""
    held = _STATE.get('held')
    if held is not None and held[0] is ev and held[1] is not None and held[1] == _STATE.get('evKey'):
        return _STATE['evBuf']
    e = np.ascontiguousarray(ev, np.float32).ravel()
    e = np.where(np.isfinite(e), e, np.float32(INVALID)).astype(np.float32)
    key = hashlib.sha1(e.tobytes()).hexdigest()
    if _STATE.get('evKey') != key:
        wgpuEngine.Engine.release(_STATE.pop('evBuf', None))
        _STATE['evBuf'] = wgpuEngine.engine().buffer(e); _STATE['evKey'] = key
    if held is not None and held[0] is ev:
        held[1] = key
    return _STATE['evBuf']


def _run(entry, ev, ref, g0, tol, start, faces, shape, passOnly=False, steps=0, top=0.0):
    """best per voxel after the faces, from `start` (bisect: the integer k, -1 censored)."""
    eng = wgpuEngine.engine(); wgpu = eng.wgpu; dev = eng.device
    pipe = _pipelines()[entry]
    offs, posn, info = faces
    evBuf = _evaluated(ev)
    obuf, pbuf, ibuf = eng.buffer(offs.reshape(-1, 4)), eng.buffer(posn.reshape(-1, 4)), eng.buffer(info)
    ref = np.asarray(ref, np.int64)
    flat = np.ravel_multi_index(tuple(ref), tuple(shape))
    out = np.empty(len(g0))
    voxels = VOXELS_PER_BISECTION if entry == 'bisect' else VOXELS_PER_DISPATCH
    faceStep = len(info) if entry == 'bisect' else FACES_PER_DISPATCH       # a bisection runs over all its faces
    stopAt, cap = (1.0, 1.0) if passOnly else (-1.0, 1e30)
    for a in range(0, len(g0), voxels):
        m = min(voxels, len(g0) - a)
        vx = np.zeros((m, 4), np.int32); vx[:, :3] = ref[:, a:a + m].T; vx[:, 3] = flat[a:a + m]
        gtv = np.stack([g0[a:a + m], tol[a:a + m]], axis=1).astype(np.float32)
        vbuf, gbuf = eng.buffer(vx), eng.buffer(gtv)
        bbuf = eng.buffer(np.minimum(start[a:a + m], 1e30).astype(np.float32), wgpu.BufferUsage.STORAGE | wgpu.BufferUsage.COPY_SRC)
        uniforms = []
        for f0 in range(0, len(info), faceStep):
            f1 = min(f0 + faceStep, len(info))
            head = np.array([m, f0, f1, *shape, steps, 0], np.uint32).tobytes() + np.array([stopAt, cap, top, 0.0], np.float32).tobytes()
            ubuf = eng.buffer(np.frombuffer(head, np.uint8), wgpu.BufferUsage.UNIFORM); uniforms.append(ubuf)
            group = dev.create_bind_group(layout=pipe.get_bind_group_layout(0), entries=[
                {'binding': k, 'resource': {'buffer': b}} for k, b in enumerate((ubuf, evBuf, vbuf, gbuf, obuf, pbuf, ibuf, bbuf))])
            enc = dev.create_command_encoder()
            cp = enc.begin_compute_pass()
            cp.set_pipeline(pipe); cp.set_bind_group(0, group)
            cp.dispatch_workgroups((m + WORKGROUP - 1) // WORKGROUP, 1, 1)
            cp.end()
            dev.queue.submit([enc.finish()])
        got = np.frombuffer(dev.queue.read_buffer(bbuf), np.float32).astype(float)
        out[a:a + m] = np.where(got >= 1e30, np.inf, got)
        eng.release(vbuf, gbuf, bbuf, uniforms)
    eng.release(obuf, pbuf, ibuf)
    return out


def gammaSquared(ev, M, ref, g0, tol, dta, K, start, passOnly=False):
    """min(start, the squared distance to the evaluated dose surface over the block of K cubes) per reference voxel,
    as compare._simplexDistance2 with numpy.minimum.  passOnly: a voxel stops at its first value <= 1 and skips the
    faces that cannot reach 1 (the pass flags are the same, the values above 1 stay `start`)."""
    shape = np.asarray(ev).shape
    got = _run('gamma', ev, ref, g0, tol, start, _faces(K, M, dta, 1, shape), shape, passOnly)
    return np.where(got < np.asarray(start, np.float32), got, start)          # start itself where no face beat it


def bisection(ev, M, ref, g0, norm, dta, K, top, steps):
    """Per reference voxel the integer k of the bisection of the dose tolerance (fraction of `norm`) at distance
    `dta`: the smallest passing tolerance is k / 2^steps x top;
    -1 where top does not pass."""
    shape = np.asarray(ev).shape
    got = _run('bisect', ev, ref, g0, np.asarray(norm, float), np.zeros(len(g0)), _faces(K, M, dta, 1, shape), shape,
               steps=steps, top=top)
    return got.astype(np.int64)


def zeroSetDistance(ev, M, ref, g0, K):
    """Distance (mm) to the set E = G over the block of K cubes per reference voxel, as compare._zeroSetDistance."""
    shape = np.asarray(ev).shape
    return _run('zeroSet', ev, ref, g0, np.ones(len(g0)), np.full(len(g0), np.inf), _faces(K, M, 1.0, 2, shape), shape)
