# Copyright (C) 2026 Alperen Sözer
# SPDX-License-Identifier: AGPL-3.0-or-later
# Free software under the GNU Affero General Public License, version 3 or later (LICENSE); commercial licence: COMMERCIAL.md.
"""The dose engine on any GPU through WebGPU (wgpu: Vulkan, Metal, Direct3D 12): NVIDIA, AMD, Intel and Apple.

One compute shader does what dose.shotDose does, for one shot and a piece of the points: every open beam in turn,
its inverse square, the entry of its ray into the head, the attenuation and the single-beam profile, summed per
collimator.  The work is sent in small dispatches (a piece of the points, a group of beams) so that no dispatch runs long
enough for the operating system to reset the GPU, also on small or old cards; sums run on with a compensated (Kahan) sum.

The entry into a head with a grid (RadialSurface).  A ray's entry is solved on the ray itself: 64 samples bracket the
first entry, 20 bisections refine it, single precision.  All rays of a beam start at its source, so the entry varies
smoothly across the beam; for many points it is therefore solved once per beam on a transverse grid (the entry map: the
rays through the nodes of a square grid of MAP_STEP_MM in the focal plane, about the points as that beam sees them) and
read from there by each point, linear between four nodes, as the CPU engine does on its own grid
(skull.RadialSurface.entryDistance).  Where one of the four node rays passes beside the head, the entry changes by more
than MAP_MAX_CHANGE_MM between the four (a ray grazing the head, a step of the surface), or a point lies off the map,
the point's own ray is solved.  The maps are used when there are more points than nodes of a map; fewer points (the
foci, a few surface points) are solved ray by ray.  Against every point on its own ray the dose from the maps differs by
1e-5 in the median and by less than 1e-3 at any point, also at the head's surface (tests GpuEngine.testEntryMaps).
Timing, one shot of 192 beams on a million points (RTX 3060 Laptop, Vulkan): 0.13 s with the maps, 0.6 to 0.9 s with
every ray solved; with the closed-form SphereCylinder 0.05 s.

Skulls: a RadialSurface (the exported *Skull, unequal SSI radii) or the SphereCylinder of equal SSI radii.  Profiles:
tables as they are; the analytic form and profile modules as a fine table (0.005 mm to 20 mm, 0.05 mm beyond, to
200 mm; zero further out, where the analytic tails are below 1e-8 of the centre).
"""
import hashlib

import numpy as np

from . import dose, geometry, profiles, skull as skullmod

WORKGROUP = 64
POINTS_PER_DISPATCH = 262144
BEAMS_PER_DISPATCH = 24
SAMPLES, ITERATIONS = skullmod.ENTRY_SAMPLES, 20   # entry search per ray: samples along the chord, bisection steps (float32)
MAP_STEP_MM = skullmod.ENTRY_GRID_MM   # entry map: node spacing in the focal plane (the CPU engine's grid)
MAP_MAX_NODES = 256                    # nodes along a side at most; a wider map takes a larger step
MAP_MAX_CHANGE_MM = skullmod.ENTRY_MAX_CHANGE_MM   # the entry read from a map where it changes by no more than this between the four
                                       # nodes around the ray (linear there to about 0.005 mm at 1 mm); else the ray itself
NODES_PER_DISPATCH = 1048576           # map nodes (one ray each) in one dispatch

SHADER = """
struct Params {
    nPoints: u32, beamStart: u32, beamCount: u32, skullMode: u32,
    nT: u32, nP: u32, samples: u32, iterations: u32,
    stepT: f32, stepP: f32, mu: f32, calDepth: f32,
    centre: vec4<f32>,
    sc: vec4<f32>,
    prof: array<vec4<u32>, 3>,
    maps: vec4<u32>,                   // entry maps: nodes along a side (0: none), their place in rgrid, first node, nodes
    mapf: vec4<f32>,                   // their step (mm); the largest change of the entry between four nodes read from them (mm)
    forms: vec4<u32>,                  // forms of the profile summed in one pass: their number, then each one's mask of
                                       // the profile's parts (1 depth table, 2 cross-section, 4 size table)
};
@group(0) @binding(0) var<uniform> P: Params;
@group(0) @binding(1) var<storage, read> points: array<vec4<f32>>;
@group(0) @binding(2) var<storage, read> beams: array<vec4<f32>>;
@group(0) @binding(3) var<storage, read> rgrid: array<f32>;
@group(0) @binding(4) var<storage, read> knots: array<f32>;
@group(0) @binding(5) var<storage, read> vals: array<f32>;
@group(0) @binding(6) var<storage, read_write> sums: array<f32>;
@group(0) @binding(7) var<storage, read_write> comp: array<f32>;

const DEG: f32 = 57.29577951308232;

fn radius(px: f32, py: f32, pz: f32) -> f32 {
    let rho = sqrt(px * px + py * py + pz * pz);
    let inv = 1.0 / max(rho, 1e-9);
    let z = clamp(pz * inv, -1.0, 1.0);
    let th = acos(z) * DEG / P.stepT;
    let ph = (atan2(py * inv, px * inv) * DEG + 180.0) / P.stepP;
    let nT = i32(P.nT); let nP = i32(P.nP);
    let i0 = clamp(i32(floor(th)), 0, nT - 2);
    let ft = th - f32(i0);
    var j0 = i32(floor(ph)) % nP;
    if (j0 < 0) { j0 = j0 + nP; }
    let fp = ph - floor(ph);
    let j1 = (j0 + 1) % nP;
    let a = rgrid[u32(i0 * nP + j0)]; let b = rgrid[u32(i0 * nP + j1)];
    let c = rgrid[u32((i0 + 1) * nP + j0)]; let d = rgrid[u32((i0 + 1) * nP + j1)];
    return (1.0 - ft) * ((1.0 - fp) * a + fp * b) + ft * ((1.0 - fp) * c + fp * d);
}

fn g(S: vec3<f32>, b: vec3<f32>, t: f32) -> f32 {
    let p = S + t * b - P.centre.xyz;
    return length(p) - radius(p.x, p.y, p.z);
}

// first entry along the unit ray b from S: -1 when it misses
fn entryRadial(S: vec3<f32>, b: vec3<f32>, tlo: f32, thi: f32) -> f32 {
    let dt = (thi - tlo) / f32(P.samples - 1u);
    var lo = tlo; var hi = tlo; var hit = false; var gprev = 1.0;
    for (var k = 0u; k < P.samples; k = k + 1u) {
        let tt = tlo + f32(k) * dt;
        let gk = g(S, b, tt);
        if (gk < 0.0 && k > 0u && gprev >= 0.0) { lo = tt - dt; hi = tt; hit = true; break; }
        gprev = gk;
    }
    if (!hit) { return -1.0; }
    for (var k = 0u; k < P.iterations; k = k + 1u) {
        let mid = 0.5 * (lo + hi);
        if (g(S, b, mid) > 0.0) { lo = mid; } else { hi = mid; }
    }
    return 0.5 * (lo + hi);
}

// the transverse axes of a beam (axis bax, from the source to the focus): the same in the map and in its reading
struct Frame { e1: vec3<f32>, e2: vec3<f32> };
fn beamFrame(bax: vec3<f32>) -> Frame {
    var e1 = cross(bax, vec3<f32>(0.0, 0.0, 1.0));
    if (dot(e1, e1) < 1e-12) { e1 = cross(bax, vec3<f32>(0.0, 1.0, 0.0)); }
    e1 = normalize(e1);
    return Frame(e1, cross(bax, e1));
}

// the entry of the ray to a point (w from the source, tt along the axis, dist long) read from the entry map of beam j:
// the entry as a fraction of the ray's length to the focal plane, linear between the four nodes around the ray;
// -2 when the ray lies off the map, one of the four node rays passes beside the head, or the entry changes by more
// than P.mapf.y between the four (a ray grazing the head, a step of the surface: not linear between the nodes)
fn entryFromMap(j: u32, w: vec3<f32>, tt: f32, sfd: f32, bax: vec3<f32>, dist: f32, umin: f32, vmin: f32) -> f32 {
    let n = i32(P.maps.x);
    let fr = beamFrame(bax);
    let s = sfd / tt;
    let fu = (dot(w, fr.e1) * s - umin) / P.mapf.x;
    let fv = (dot(w, fr.e2) * s - vmin) / P.mapf.x;
    if (!(fu >= 0.0 && fv >= 0.0 && fu <= f32(n - 1) && fv <= f32(n - 1))) { return -2.0; }
    let i0 = min(i32(floor(fu)), n - 2); let j0 = min(i32(floor(fv)), n - 2);
    let du = fu - f32(i0); let dv = fv - f32(j0);
    let base = P.maps.y + j * u32(n * n) + u32(i0 * n + j0);
    let a = rgrid[base]; let b = rgrid[base + 1u]; let c = rgrid[base + u32(n)]; let d = rgrid[base + u32(n) + 1u];
    let least = min(min(a, b), min(c, d));
    if (least < 0.0 || (max(max(a, b), max(c, d)) - least) * dist * s > P.mapf.y) { return -2.0; }
    return ((1.0 - du) * ((1.0 - dv) * a + dv * b) + du * ((1.0 - dv) * c + dv * d)) * dist * s;
}

// the sphere above the seam and the vertical cylinder below it (skull.SphereCylinder)
fn entrySphereCylinder(S: vec3<f32>, b: vec3<f32>, t: f32) -> f32 {
    let R = P.sc.x; let rCyl = P.sc.y; let zSeam = P.sc.z; let seam = P.sc.w;
    let C = P.centre.xyz;
    let sc = S - C;
    let bq = 2.0 * dot(b, sc);
    let cq = dot(sc, sc) - R * R;
    let disc = bq * bq - 4.0 * cq;
    var tS = 1e30;
    if (disc > 0.0) { tS = (-bq - sqrt(disc)) / 2.0; }
    if (!(S.z + tS * b.z <= zSeam + seam)) { tS = 1e30; }
    let a2 = b.x * b.x + b.y * b.y;
    let sx = S.x - C.x; let sy = S.y - C.y;
    let bq2 = 2.0 * (b.x * sx + b.y * sy);
    let cq2 = sx * sx + sy * sy - rCyl * rCyl;
    let d2 = bq2 * bq2 - 4.0 * a2 * cq2;
    var tC = 1e30;
    if (d2 > 0.0 && a2 > 1e-12) { tC = (-bq2 - sqrt(d2)) / (2.0 * max(a2, 1e-12)); }
    if (!(S.z + tC * b.z >= zSeam - seam)) { tC = 1e30; }
    let te = min(tS, tC);
    if (te >= 1e29) { return t; }
    return min(te, t);
}

fn profileAt(ci: u32, r: f32) -> f32 {
    let off = P.prof[ci].x; let n = P.prof[ci].y;
    let last = knots[off + n - 1u];
    if (r > last) { return 0.0; }
    if (r <= knots[off]) { return vals[off]; }
    var lo = 0u; var hi = n - 1u;
    // knots of the fine table (0.005 mm to 20 mm, 0.05 mm beyond, a few corners): the index the grid gives, then a
    // step or two to the knot the search finds
    if (P.prof[ci].z == 1u) {
        let g = select(4000.0 + (r - 20.0) / 0.05, r / 0.005, r < 20.0);
        lo = min(u32(g), n - 2u);
        loop { if (knots[off + lo] <= r) { break; } lo = lo - 1u; }
        loop { if (lo + 2u >= n || knots[off + lo + 1u] > r) { break; } lo = lo + 1u; }
        hi = lo + 1u;
    }
    loop {
        if (hi - lo <= 1u) { break; }
        let m = (lo + hi) / 2u;
        if (knots[off + m] <= r) { lo = m; } else { hi = m; }
    }
    let x0 = knots[off + lo]; let x1 = knots[off + hi];
    let f = (r - x0) / max(x1 - x0, 1e-12);
    return vals[off + lo] + f * (vals[off + hi] - vals[off + lo]);
}

@group(0) @binding(8) var<storage, read> dep: array<f32>;

// depth table C(r, s) of a profile (profiles.TableProfile): header (s0, ds, ns, r0, dr, nr, 0, 0), then tables
// [s][r] one after another: C of the three collimators (tables 0-2), then, for a profile with them, cos1 (3-5) and
// cos2 (6-8); bilinear, held at the edge value beyond the knots (as profiles.depthFactor)
fn depthAt(table: u32, r: f32, s: f32) -> f32 {
    let nz = i32(dep[2]); let nr = i32(dep[5]);
    let fz = clamp((s - dep[0]) / dep[1], 0.0, f32(nz - 1)); let fr = clamp((r - dep[3]) / dep[4], 0.0, f32(nr - 1));
    let iz = min(i32(floor(fz)), nz - 2); let ir = min(i32(floor(fr)), nr - 2);
    let tz = fz - f32(iz); let tr = fr - f32(ir);
    let off = 8u + table * u32(nz * nr);
    let v00 = dep[off + u32(iz * nr + ir)]; let v01 = dep[off + u32(iz * nr + ir + 1)];
    let v10 = dep[off + u32((iz + 1) * nr + ir)]; let v11 = dep[off + u32((iz + 1) * nr + ir + 1)];
    return (1.0 - tz) * ((1.0 - tr) * v00 + tr * v01) + tz * ((1.0 - tr) * v10 + tr * v11);
}

@compute @workgroup_size(64)
fn main(@builtin(global_invocation_id) gid: vec3<u32>) {
    let i = gid.x;
    if (i >= P.nPoints) { return; }
    let p = points[i].xyz;
    let nF = P.forms.x;
    var acc: array<f32, 9>; var cmp: array<f32, 9>;   // per form and collimator, kept here over the beams
    for (var k = 0u; k < 3u * nF; k = k + 1u) { acc[k] = sums[3u * nF * i + k]; cmp[k] = comp[3u * nF * i + k]; }
    for (var j = P.beamStart; j < P.beamStart + P.beamCount; j = j + 1u) {
        let A = beams[5u * j]; let B = beams[5u * j + 1u]; let E = beams[5u * j + 2u]; let F = beams[5u * j + 3u];
        let G = beams[5u * j + 4u];                   // the direction of increasing latitude across the beam
        let S = A.xyz; let sfd = A.w; let bax = B.xyz; let w0 = B.w;
        let w = p - S;
        let t = dot(w, bax);
        let perp = w - t * bax;
        let tt = max(t, 1e-6);
        let off = length(perp);
        let r = off * (sfd / tt);
        let dist = length(w);
        let vsd = E.w;
        let isl = (vsd / max(t + (vsd - sfd), 1e-6)) * (vsd / max(t + (vsd - sfd), 1e-6));
        let dir = w / max(dist, 1e-9);
        var te = dist;
        if (P.skullMode == 0u) {
            var e = -2.0;
            if (P.maps.x > 0u) { e = entryFromMap(j, w, tt, sfd, bax, dist, F.y, F.z); }
            if (e < -1.5) { e = entryRadial(S, dir, E.x, E.y); }
            if (e >= 0.0 && e <= dist) { te = e; }
        } else {
            te = entrySphereCylinder(S, dir, dist);
        }
        let depth = max(dist - te, 0.0);
        let att = exp(-P.mu * (depth - P.calDepth) - F.x * (t - sfd));
        let ci = u32(E.z);
        let parts = P.prof[ci].w;
        var all = 0u;                                // the parts some form uses: each computed once
        for (var f = 0u; f < nF; f = f + 1u) { all = all | (parts & P.forms[1u + f]); }
        let pr0 = profileAt(ci, r);
        var fd = 1.0; var fa = 1.0; var fs = 1.0;
        if ((all & 1u) == 1u) { fd = depthAt(ci, r, t - sfd); }
        if ((all & 2u) == 2u) {                      // the cross-section: 1 + a1 cos phi + a2 cos 2 phi, 0 on the axis
            let cph = dot(perp, G.xyz) / max(off, 1e-12);
            fa = 1.0 + depthAt(3u + ci, r, t - sfd) * cph + depthAt(6u + ci, r, t - sfd) * (2.0 * cph * cph - 1.0);
        }
        if ((all & 4u) == 4u) {                      // the head's size: exp F between the two radii about the point's
            let nR = u32(dep[6]); let ro = u32(dep[7]);
            let q = clamp(points[i].w, dep[ro], dep[ro + nR - 1u]);
            var k = 0u;
            for (var kk = 0u; kk + 2u < nR; kk = kk + 1u) { if (q >= dep[ro + kk + 1u]) { k = kk + 1u; } }
            let fq = (q - dep[ro + k]) / (dep[ro + k + 1u] - dep[ro + k]);
            let f0 = depthAt(9u + ci * nR + k, r, t - sfd); let f1 = depthAt(9u + ci * nR + k + 1u, r, t - sfd);
            fs = exp(f0 + fq * (f1 - f0));
        }
        var bf = 1.0;
        var anyBf = 0u;                              // some form takes the build-up (dose.FORM_BUILDUP)
        for (var f = 0u; f < nF; f = f + 1u) { anyBf = anyBf | (P.forms[1u + f] & 8u); }
        if (anyBf == 8u) {                   // the build-up below the skin (dose.BUILDUP_MM / BUILDUP_F)
            let bd = clamp(depth, 0.0, 5.0);
//BUILDUP//
        }
        for (var f = 0u; f < nF; f = f + 1u) {       // each form: the same products in the same order as alone
            let um = parts & P.forms[1u + f];
            var pr = pr0;
            if ((um & 1u) == 1u) { pr = pr * fd; }
            if ((um & 2u) == 2u) { pr = pr * fa; }
            if ((um & 4u) == 4u) { pr = pr * fs; }
            if ((P.forms[1u + f] & 8u) == 8u) { pr = pr * bf; }
            let v = w0 * isl * att * pr;
            let at = 3u * f + ci;
            let y = v - cmp[at]; let qv = acc[at] + y; cmp[at] = (qv - acc[at]) - y; acc[at] = qv;
        }
    }
    for (var k = 0u; k < 3u * nF; k = k + 1u) { sums[3u * nF * i + k] = acc[k]; comp[3u * nF * i + k] = cmp[k]; }
}

@group(0) @binding(9) var<storage, read_write> emap: array<f32>;

// the entry maps: node k of beam j (k = iu n + iv on the beam's transverse axes, from (umin, vmin) in steps of
// P.mapf.x in the focal plane) holds the entry of the ray through it as a fraction of that ray's length to the
// focal plane, -1 where the ray passes beside the head.  rgrid: the skull alone; emap: the buffer the dose reads as
// rgrid afterwards, the skull first and the maps from P.maps.y
@compute @workgroup_size(64)
fn entryMap(@builtin(global_invocation_id) gid: vec3<u32>) {
    if (gid.x >= P.maps.w) { return; }
    let node = P.maps.z + gid.x;
    let n = P.maps.x; let nn = n * n;
    let j = node / nn; let k = node % nn;
    let A = beams[5u * j]; let B = beams[5u * j + 1u]; let E = beams[5u * j + 2u]; let F = beams[5u * j + 3u];
    let fr = beamFrame(B.xyz);
    let q = A.w * B.xyz + (F.y + f32(k / n) * P.mapf.x) * fr.e1 + (F.z + f32(k % n) * P.mapf.x) * fr.e2;
    let len = length(q);
    let e = entryRadial(A.xyz, q / len, E.x, E.y);
    emap[P.maps.y + node] = select(-1.0, e / len, e >= 0.0);
}
"""


def _patched(shader, old, new):
    """`shader` with the text `old` (there exactly once) replaced by `new`: an error, not the old constants, when the
    shader text has changed."""
    if shader.count(old) != 1:
        raise RuntimeError(f'wgpuEngine: the shader holds {old!r} {shader.count(old)} times, not once')
    return shader.replace(old, new)


SHADER = _patched(SHADER, '//BUILDUP//', dose.buildupWgsl())     # the build-up table (dose.BUILDUP_MM / BUILDUP_F)
SHADER = _patched(SHADER, 'clamp(depth, 0.0, 5.0)', f'clamp(depth, 0.0, {float(dose.BUILDUP_MM[-1]):.1f})')
SHADER = _patched(SHADER, 'select(4000.0 + (r - 20.0) / 0.05, r / 0.005, r < 20.0)',      # the fine table's knots (profiles)
                  f'select({round(profiles.FINE_SPLIT_MM / profiles.FINE_NEAR_MM):.1f} + (r - {profiles.FINE_SPLIT_MM:.1f}) / '
                  f'{profiles.FINE_FAR_MM}, r / {profiles.FINE_NEAR_MM}, r < {profiles.FINE_SPLIT_MM:.1f})')

_ENGINE = {}


def available():
    """A WebGPU adapter is there (any GPU the operating system can drive), or False; why not: whyNot()."""
    try:
        return engine() is not None
    except Exception as e:  # noqa: BLE001  (no wgpu, no adapter, driver refused, shader refused)
        _ENGINE['error'] = f'{type(e).__name__}: {e}'
        return False


def whyNot():
    """The reason the GPU could not be used, or ''."""
    return _ENGINE.get('error', '')


def engine():
    if 'e' not in _ENGINE:
        _ENGINE['e'] = Engine()
    return _ENGINE['e']


def adapterName():
    """'<card> (<backend>)', or None with the reason in whyNot()."""
    try:
        info = engine().adapter.info
        return f"{info.get('device', '?')} ({info.get('backend_type', '?')})"
    except Exception as e:  # noqa: BLE001
        _ENGINE['error'] = f'{type(e).__name__}: {e}'
        return None


def profileTable(profile, collimator):
    """(knots, values) of a profile for the shader: a table as it is (a function's own fine table), a module sampled
    on the same fine knots."""
    p = profile[collimator]
    if isinstance(p, (profiles.TableProfile, profiles.AnalyticProfile)):
        return np.asarray(p.knots, np.float32), np.asarray(p.values, np.float32)
    r = profiles.FINE_KNOTS
    return r.astype(np.float32), np.asarray(p(r), np.float32)


def beamFrames(B):
    """(e1, e2) across the beam axes B (m, 3), as the shader's beamFrame makes them."""
    e1 = np.cross(B, [0.0, 0.0, 1.0])
    flat = (e1 * e1).sum(axis=1) < 1e-12
    e1[flat] = np.cross(B[flat], [0.0, 1.0, 0.0])
    e1 /= np.linalg.norm(e1, axis=1)[:, None]
    return e1, np.cross(B, e1)


def entryMapGrid(pts, S, B, D):
    """The entry maps of the beams (sources S, axes B, source-to-focus distances D) for the points pts: (nodes along a
    side, step in mm, umin (m), vmin (m)), each beam's map from its (umin, vmin) on its transverse axes in the focal
    plane; or None when a point lies at or behind a source.  A beam sees the points' box as the hull of its eight
    corners, so their extent on its axes bounds every point's; the maps reach a node beyond it on every side.  The
    step is MAP_STEP_MM, larger when the widest extent would need more than MAP_MAX_NODES nodes."""
    lo, hi = pts.min(axis=0), pts.max(axis=0)
    corners = np.array([[x, y, z] for x in (lo[0], hi[0]) for y in (lo[1], hi[1]) for z in (lo[2], hi[2])])
    W = corners[None, :, :] - S[:, None, :]                       # (beams, 8, 3)
    t = np.einsum('mkc,mc->mk', W, B)
    if not len(S) or t.min() < 1.0:
        return None
    e1, e2 = beamFrames(B)
    u = np.einsum('mkc,mc->mk', W, e1) * (D[:, None] / t)
    v = np.einsum('mkc,mc->mk', W, e2) * (D[:, None] / t)
    umin, vmin = u.min(axis=1), v.min(axis=1)
    extent = float(max((u.max(axis=1) - umin).max(), (v.max(axis=1) - vmin).max()))
    step = max(MAP_STEP_MM, extent / (MAP_MAX_NODES - 3))
    return int(np.ceil(extent / step)) + 3, step, umin - step, vmin - step


def depthBuffer(depths, anisos=(None, None, None), sizes=(None, None, None)):
    """The depth tables of the three collimators for the shader: header (s0, ds, ns, r0, dr, nr, nR, offset) and
    C[ci][s][r] (float32); one shared uniform grid (profiles.TableProfile checks it); a zero header when no collimator
    has one.  With `anisos` (a collimator's (cos1, cos2) or None), cos1[ci][s][r] and cos2[ci][s][r] after them, zeros
    for a collimator without.  With `sizes` (a collimator's (radii, F[radius][s][r]) or None): the cos tables (zeros
    when none), then F[ci][radius][s][r] (tables 9 + ci nR + k; zeros for a collimator without) and the nR radii at
    float `offset`; the header's nR and offset 0 without."""
    have = [d for d in depths if d is not None]
    if not have:
        return np.zeros(8, np.float32)
    zk, rk = have[0][0], have[0][1]
    head = np.array([zk[0], zk[1] - zk[0], len(zk), rk[0], rk[1] - rk[0], len(rk), 0, 0], np.float32)
    ones = np.ones((len(zk), len(rk)))
    for d in have:
        if not (np.array_equal(d[0], zk) and np.array_equal(d[1], rk)):
            raise ValueError('the depth tables of a profile must share one grid')
    parts = [np.asarray(ones if d is None else d[2], np.float32).ravel() for d in depths]
    withSize = [s for s in sizes if s is not None]
    if any(a is not None for a in anisos) or withSize:
        for k in (0, 1):
            parts += [np.asarray(0 * ones if a is None else a[k], np.float32).ravel() for a in anisos]
    if withSize:
        radii = withSize[0][0]
        if any(not np.array_equal(s[0], radii) for s in withSize):
            raise ValueError('the size tables of a profile must share their radii')
        for s in sizes:
            parts += [np.zeros(len(radii) * ones.size, np.float32) if s is None else np.asarray(s[1], np.float32).ravel()]
        head[6] = len(radii); head[7] = 8 + sum(len(p) for p in parts)
        parts.append(np.asarray(radii, np.float32))
    return np.concatenate([head] + parts)


class Engine:
    def __init__(self):
        import os
        import wgpu
        self.wgpu = wgpu
        self.adapter = wgpu.gpu.request_adapter_sync(power_preference='high-performance')
        if self.adapter is None:
            raise RuntimeError('no GPU adapter')
        kind = str(self.adapter.info.get('adapter_type', ''))
        if kind.lower() == 'cpu' and os.environ.get('BEDMAP_GPU', '').lower() != 'wgpu-cpu':
            raise RuntimeError(f"only a software adapter ({self.adapter.info.get('device')}): no GPU")
        lim = self.adapter.limits
        self.device = self.adapter.request_device_sync(required_limits={
            'max-storage-buffer-binding-size': int(lim['max-storage-buffer-binding-size']), 'max-buffer-size': int(lim['max-buffer-size'])})
        module = self.device.create_shader_module(code=SHADER)
        self.pipeline = self.device.create_compute_pipeline(layout='auto', compute={'module': module, 'entry_point': 'main'})
        self.mapPipeline = self.device.create_compute_pipeline(layout='auto', compute={'module': module, 'entry_point': 'entryMap'})
        self.cache = {}
        self.held = set()             # the kept buffers the running call uses: never dropped

    def buffer(self, data, usage=None):
        wgpu = self.wgpu
        data = np.ascontiguousarray(data)
        if data.nbytes == 0:
            data = np.zeros(4, np.float32)
        return self.device.create_buffer_with_data(data=data, usage=usage or wgpu.BufferUsage.STORAGE)

    @staticmethod
    def release(*items):
        """Destroy the GPU buffers among `items` (nested tuples and lists too); the memory goes back at once instead of
        whenever the driver collects it, which long runs on small cards need."""
        for x in items:
            if isinstance(x, (tuple, list)):
                Engine.release(*x)
            elif hasattr(x, 'destroy'):
                x.destroy()

    def remember(self, key, make):
        """A cached GPU copy, keyed by the content it holds (never by object identity: Python reuses the id of a
        freed object, and a later plan would get an earlier plan's skull); a few kept, the oldest dropped, but never
        one the running call has taken (shotDose clears `held` when it starts): its skull stays while its profile is
        made."""
        if key not in self.cache:
            for old in [k for k in self.cache if k not in self.held][:max(0, len(self.cache) - 7)]:
                self.release(self.cache.pop(old))
            self.cache[key] = make()
        self.held.add(key)
        return self.cache[key]

    def surfaceBuffers(self, surface):
        """The skull's grid and its parameters."""
        if isinstance(surface, skullmod.RadialSurface):
            r = np.ascontiguousarray(surface.r, np.float32)
            centre = np.asarray(surface.centre, np.float32)
            nT, nP = r.shape
            key = ('radial', hashlib.sha1(r.tobytes() + centre.tobytes()).hexdigest())
            return self.remember(key, lambda: (0, self.buffer(r.ravel()), nT, nP, 180.0 / (nT - 1), 360.0 / nP, centre,
                                               np.zeros(4, np.float32)))
        if isinstance(surface, skullmod.SphereCylinder):
            sc = np.array([surface.R, surface.rCylinder, surface.zSeam, skullmod.SEAM_MM], np.float32)
            centre = np.asarray(surface.centre, np.float32)
            return (1, self.remember(('empty',), lambda: self.buffer(np.zeros(4, np.float32))), 2, 2, 1.0, 1.0, centre, sc)
        raise ValueError(f'{type(surface).__name__}: not on wgpu')

    def profileBuffers(self, profile):
        """The profile's tables on the GPU (remember: keyed by their content).  The key and the tables are worked out
        once per profile object (a loaded profile's tables do not change); the GPU copy stays the cache's (remember
        drops old ones and holds the running call's)."""
        memo = self.__dict__.setdefault('_profileMemo', {})
        hit = memo.get(id(profile))
        if hit is None or hit[0] is not profile:
            if len(memo) >= 8:                               # a few profiles alternate in one pass (physicsTps rides along)
                memo.clear()
            hit = memo[id(profile)] = (profile, *self._profileKey(profile))      # the profile kept: its id not reused
        return self.remember(hit[1], hit[2])

    def _profileKey(self, profile):
        """(key, make) of the profile's GPU tables: the key from their content, make() builds the buffers."""
        tables = [profileTable(profile, c) for c in geometry.COLLIMATORS]
        fine = [0 if isinstance(profile[c], profiles.TableProfile) else 1 for c in geometry.COLLIMATORS]   # knots: the fine table
        key = ('profile', hashlib.sha1(b''.join(k.tobytes() + v.tobytes() for k, v in tables) + bytes(fine)).hexdigest())
        depths = [getattr(profile[c], 'depth', None) for c in geometry.COLLIMATORS]
        anisos = [getattr(profile[c], 'aniso', None) for c in geometry.COLLIMATORS]
        sizes = [getattr(profile[c], 'size', None) for c in geometry.COLLIMATORS]
        dep = depthBuffer(depths, anisos, sizes)
        key = key + (hashlib.sha1(dep.tobytes()).hexdigest(),)

        def make():
            ks, vs, meta, off = [], [], [], 0
            for (k, v), f, d, a, s in zip(tables, fine, depths, anisos, sizes):   # the last: 1 a depth table, 2 its cos1 / cos2, 4 its size table
                ks.append(k); vs.append(v)
                meta.append((off, len(k), f, (0 if d is None else 1) | (0 if a is None else 2) | (0 if s is None else 4)))
                off += len(k)
            return self.buffer(np.concatenate(ks)), self.buffer(np.concatenate(vs)), meta, self.buffer(dep)
        return key, make

    def uniform(self, m, j0, cnt, mode, nT, nP, stepT, stepP, centre, sc, pmeta, mapStep=0.0, mapping=(0, 0, 0, 0), forms=(7,)):
        """The shader's Params for one dispatch; forms: up to three masks of the profile's parts summed in one pass (with
        dose.FORM_BUILDUP for the build-up below the skin)."""
        head = np.array([m, j0, cnt, mode, nT, nP, SAMPLES, ITERATIONS], np.uint32).tobytes()
        head += np.array([stepT, stepP, geometry.MU_WATER, geometry.CALIBRATION_DEPTH], np.float32).tobytes()
        head += np.concatenate([centre, [0.0]]).astype(np.float32).tobytes() + np.asarray(sc, np.float32).tobytes()
        head += np.array(pmeta, np.uint32).tobytes() + np.array(mapping, np.uint32).tobytes()
        head += np.array([mapStep, MAP_MAX_CHANGE_MM, 0.0, 0.0], np.float32).tobytes()
        head += np.array([len(forms)] + list(forms) + [0] * (3 - len(forms)), np.uint32).tobytes()
        return self.buffer(np.frombuffer(head, np.uint8), self.wgpu.BufferUsage.UNIFORM)

    def entryMaps(self, surface, rbuf, bbuf, nBeams, nodes, mapStep, about):
        """The entry maps of nBeams beams (bbuf), `nodes` along a side: a buffer with the skull's grid first and the
        maps after it, which the dose shader reads in place of the skull's grid alone; (buffer, where the maps start).
        about: (nT, nP, stepT, stepP, centre, sc) of the skull."""
        wgpu = self.wgpu
        r = np.ascontiguousarray(surface.r, np.float32).ravel()
        total = nBeams * nodes * nodes
        xbuf = self.device.create_buffer(size=4 * (len(r) + total), usage=wgpu.BufferUsage.STORAGE | wgpu.BufferUsage.COPY_DST)
        self.device.queue.write_buffer(xbuf, 0, r)
        nT, nP, stepT, stepP, centre, sc = about
        uniforms = []
        for a in range(0, total, NODES_PER_DISPATCH):
            cnt = min(NODES_PER_DISPATCH, total - a)
            ubuf = self.uniform(0, 0, 0, 0, nT, nP, stepT, stepP, centre, sc, [(0, 0, 0, 0)] * 3, mapStep, (nodes, len(r), a, cnt))
            uniforms.append(ubuf)
            group = self.device.create_bind_group(layout=self.mapPipeline.get_bind_group_layout(0), entries=[
                {'binding': 0, 'resource': {'buffer': ubuf}}, {'binding': 2, 'resource': {'buffer': bbuf}},
                {'binding': 3, 'resource': {'buffer': rbuf}}, {'binding': 9, 'resource': {'buffer': xbuf}}])
            enc = self.device.create_command_encoder()
            cp = enc.begin_compute_pass()
            cp.set_pipeline(self.mapPipeline); cp.set_bind_group(0, group)
            cp.dispatch_workgroups((cnt + WORKGROUP - 1) // WORKGROUP, 1, 1)
            cp.end()
            self.device.queue.submit([enc.finish()])
        return xbuf, len(r), uniforms

    def shotDose(self, points, iso, sectors, calibration, surface, profile, gammaDeg=90.0, frameRotation=None, entryMap=None,
                 forms=None):
        """Dose rate of one shot per collimator, (3, n) float32 in Gy/min, as dose.shotDose(minutes=1); points in the
        frame of `frameRotation` (the rotation of the Leksell -> grid affine) as there.  entryMap: the entry into a
        head with a grid from the beams' entry maps (True), on every point's own ray (False), or the maps when there
        are more points than nodes of a map (None).  forms: up to three masks of the profile's parts (dose.FORM_*):
        (len(forms), 3, n) from one pass over the beams, each form as the profile without the other parts alone."""
        if getattr(profile, 'engine', None) == 'pks':                  # PKS: its own engine (bedmap/pks.py)
            return dose.shotDose(points, iso, sectors, calibration, surface, profile, 1.0, frameRotation, gammaDeg)
        wgpu = self.wgpu
        self.held.clear()                                   # the buffers of the call before may go
        pts = np.asarray(points, float)
        n = len(pts)
        S, B, D, W, C, V, M, E1 = dose.beamList(iso, sectors, calibration, gammaDeg, frameRotation, across=True)
        masks = tuple(int(f) for f in forms) if forms is not None else \
            (dose.FORM_FULL | (dose.FORM_BUILDUP if getattr(profile, 'buildup', False) else 0),)
        if not 1 <= len(masks) <= 3:
            raise ValueError(f'forms: one to three, not {len(masks)}')
        nF = len(masks)
        out = np.zeros((nF, 3, n), np.float32)
        if not len(S) or not n:
            return out if forms is not None else out[0]
        mode, rbuf, nT, nP, stepT, stepP, centre, sc = self.surfaceBuffers(surface)
        kbuf, vbuf, pmeta, dbuf = self.profileBuffers(profile)
        req = dose.sizeRadius(surface, iso, pts) if dose.hasSize(profile) and any(m & 4 for m in masks) else None
        lo = np.zeros(len(S)); hi = np.zeros(len(S))
        if mode == 0:
            for j, s in enumerate(S):
                lo[j], hi[j] = surface._bracket(s)
        beams = np.zeros((len(S), 5, 4), np.float32)
        beams[:, 4, :3] = E1                                # across the beam, towards higher latitude (profiles.latitudeAxis)
        beams[:, 0, :3], beams[:, 0, 3] = S, D
        beams[:, 1, :3], beams[:, 1, 3] = B, W
        beams[:, 2, 0], beams[:, 2, 1] = lo, hi
        beams[:, 2, 2] = [geometry.COLLIMATORS.index(int(c)) for c in C]
        beams[:, 2, 3] = V
        beams[:, 3, 0] = M - geometry.MU_WATER              # mu_i - mu0, on the axial distance
        grid = entryMapGrid(pts, S, B, D) if mode == 0 and entryMap is not False else None
        if grid is not None and entryMap is None and n <= grid[0] * grid[0]:
            grid = None                                     # few points: each on its own ray
        mapping, mapStep, held = (0, 0, 0, 0), 0.0, []
        if grid is not None:
            beams[:, 3, 1], beams[:, 3, 2] = grid[2], grid[3]
        bbuf = self.buffer(beams.reshape(-1, 4))
        if grid is not None:                                # the maps first; the dose then reads them with the skull
            xbuf, start, used = self.entryMaps(surface, rbuf, bbuf, len(S), grid[0], grid[1], (nT, nP, stepT, stepP, centre, sc))
            rbuf, mapping, mapStep, held = xbuf, (grid[0], start, 0, 0), grid[1], [xbuf, used]
        for a in range(0, n, POINTS_PER_DISPATCH):
            m = min(POINTS_PER_DISPATCH, n - a)
            p4 = np.zeros((m, 4), np.float32); p4[:, :3] = pts[a:a + m]
            if req is not None:
                p4[:, 3] = req[a:a + m]                     # the head's size at the point (dose.sizeRadius)
            pbuf = self.buffer(p4)
            usage = wgpu.BufferUsage.STORAGE | wgpu.BufferUsage.COPY_SRC
            sbuf = self.buffer(np.zeros(3 * nF * m, np.float32), usage); cbuf = self.buffer(np.zeros(3 * nF * m, np.float32), usage)
            uniforms = []
            for j0 in range(0, len(S), BEAMS_PER_DISPATCH):
                cnt = min(BEAMS_PER_DISPATCH, len(S) - j0)
                ubuf = self.uniform(m, j0, cnt, mode, nT, nP, stepT, stepP, centre, sc, pmeta, mapStep, mapping, masks)
                uniforms.append(ubuf)
                group = self.device.create_bind_group(layout=self.pipeline.get_bind_group_layout(0), entries=[
                    {'binding': 0, 'resource': {'buffer': ubuf}}, {'binding': 1, 'resource': {'buffer': pbuf}},
                    {'binding': 2, 'resource': {'buffer': bbuf}}, {'binding': 3, 'resource': {'buffer': rbuf}},
                    {'binding': 4, 'resource': {'buffer': kbuf}}, {'binding': 5, 'resource': {'buffer': vbuf}},
                    {'binding': 6, 'resource': {'buffer': sbuf}}, {'binding': 7, 'resource': {'buffer': cbuf}},
                    {'binding': 8, 'resource': {'buffer': dbuf}}])
                enc = self.device.create_command_encoder()
                cp = enc.begin_compute_pass()
                cp.set_pipeline(self.pipeline); cp.set_bind_group(0, group)
                cp.dispatch_workgroups((m + WORKGROUP - 1) // WORKGROUP, 1, 1)
                cp.end()
                self.device.queue.submit([enc.finish()])
            got = np.frombuffer(self.device.queue.read_buffer(sbuf), np.float32).reshape(m, nF, 3)
            out[:, :, a:a + m] = got.transpose(1, 2, 0)
            self.release(pbuf, sbuf, cbuf, uniforms)                 # the read above waited for the GPU
        self.release(bbuf, held)
        if any(mk & dose.FORM_BUILDUP for mk in masks):          # the skin table with the build-up (dose.SKIN_TABLE)
            f = dose.skinFactor(surface, pts, np.float32)
            for i, mk in enumerate(masks):
                if mk & dose.FORM_BUILDUP:
                    out[i] *= f[None, :]
        return out if forms is not None else out[0]
