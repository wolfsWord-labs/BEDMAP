# Copyright (C) 2026 Alperen Sözer
# SPDX-License-Identifier: AGPL-3.0-or-later
# Free software under the GNU Affero General Public License, version 3 or later (LICENSE); commercial licence: COMMERCIAL.md.
"""The TPS-imitation form of a ray profile (a profile with "tps" in its file: physicsTps): the dose as the
treatment planning system's exported doses behave, not as the physics would have it.

The TPS computes the dose of a target on a calculation cube of 31 x 31 x 31 nodes (Millar et al. 2015, Hopewell et
al. 2013: per-shot doses exported on such a cube), so a larger cube has a coarser node spacing (its side / 30); a plan
with more targets has a cube for each.  Outside the cubes the exported dose (RTDOSE) is linear between the nodes of a
coarser grid along each of the grid's three axes (the second difference vanishes there except on planes every few
voxels) and behaves as the profile alone, without the change along the beam (no depth table).  The form here:

    inside a cube      the profile's full tables (P(r), depth table, cross-section) at the cube's 31 x 31 x 31 nodes,
                       filled in trilinearly (the nodes measured in the RTDOSE, measureLattice)
    outside the cubes  P(r) alone (tpsOuter), then on the coarse grid: each shot's dose taken at nodes every `coarseMm`
                       along each axis (half-way between voxel planes, the phase measured from the RTDOSE) and filled
                       back linearly; zero outside the head (as the RTDOSE) and outside the computed voxels

The cubes and the grid come from the plan's RTDOSE when the dose is computed on its grid (findCubes, nodePhase): the
first grown from the dose maximum where the RTDOSE is not linear and made a cube, a further one only for a further
target (a region apart from the cubes so far whose dose reaches TARGET_SHARE of the maximum); a box overlapping one
found before is the same target.  Without the RTDOSE, a cube about the shots (defaultBox, BOX_MARGIN_MM beyond the
outermost isocentres, made a cube) and the phase 0 (an assumption: the grid of a plan without its RTDOSE is not known).
"""
import copy

import numpy as np

LINEAR, LOW = 0.002, 0.2                 # |second difference| below 0.2 % of G: linear; box faces: share below 0.2
BOX_MARGIN_MM = 15.0                     # the default box: beyond the outermost isocentres
NODES = 31                               # the calculation cube's nodes a side
TARGET_SHARE = 0.5                       # a further cube: a non-linear region apart from the cubes reaching this share
REGION_VOXELS = 300                      # of the maximum dose, with at least this many voxels with G >= SEED_SHARE
SEED_SHARE = 0.1                         # of the maximum
INSIDE_MARGIN_MM = 0.75                  # coarse form: a node counts as inside the head up to this far beyond the
                                         # exported surface (the coarse VS-SEG exports: the dose falls under
                                         # the surface as nodes zero beyond it, by the same 0.5-1 mm on every side)
EMULATE_THREADS = 4                      # emulate: shots at once (each a few hundred MB of float64 grids)
COARSE_SCORE = 0.35                     # exportedCoarsely: the coarse grid's node pattern outside the cubes correlating
                                         # this well (the VS-SEG exports 0.5-0.9, exports at full resolution below 0.2)
LATTICE_BAND = (0.2, 0.7)                # measureLattice: the voxels of the cube with G in this share of the maximum,
LATTICE_MIN_VOXELS = 50                  # at least this many (else the cube found's own nodes, cubeNodes);
LATTICE_STEP_MM = 0.1                    # node spacings: multiples of 0.1 mm (the cube's side a multiple of 3 mm),
LATTICE_MIN_MM = 0.3                     # from 0.3 mm up to the side found plus LATTICE_SLACK_MM, over 30 spacings;
LATTICE_SLACK_MM = 3.0
LATTICE_OFFSETS = 10                     # node offsets: every tenth of the spacing along each axis,
LATTICE_SWEEPS = 2                       # the axes in turn, twice
LATTICE_PAD = 3                          # voxels beyond the cube kept for the cubic sampling at its nodes


def linearShare(G):
    """Per voxel the share of the three axes along which G is locally linear, averaged over 3 x 3 x 3."""
    from scipy import ndimage
    lin = np.zeros(G.shape)
    for ax in range(3):
        lin += np.abs(_second(G, ax)) < LINEAR * np.maximum(G, 1e-12)
    return ndimage.uniform_filter(lin, 3) / 3


def _grow(low, valid, seed):
    """A box grown from `seed`: each face moves out while more than half of the next plane's voxels (valid, within
    the box) are not linear."""
    lo, hi = np.asarray(seed) - 1, np.asarray(seed) + 1
    grew = True
    while grew:
        grew = False
        for ax in range(3):
            for d in (-1, 1):
                k = (lo if d < 0 else hi)[ax] + d
                if not 0 <= k < low.shape[ax]:
                    continue
                idx = tuple(slice(lo[a], hi[a] + 1) if a != ax else k for a in range(3))
                v = valid[idx]
                if v.sum() >= 5 and low[idx][v].mean() > 0.5:
                    (lo if d < 0 else hi)[ax] = k; grew = True
    return np.maximum(lo, 0), np.minimum(hi, np.asarray(low.shape) - 1)


def _masks(G):
    valid = G > 0.005 * G.max()
    return (linearShare(G) < LOW) & valid, valid


def cubic(box, shape):
    """The box padded to a cube (its longest side; the grid's voxels of equal size), each side padded evenly, within
    the grid."""
    lo, hi = np.array(box[0]), np.array(box[1]); side = int((hi - lo + 1).max())
    for a in range(3):
        add = side - (hi[a] - lo[a] + 1); lo[a] -= add // 2; hi[a] += add - add // 2
        if lo[a] < 0:
            hi[a] -= lo[a]; lo[a] = 0
        if hi[a] > shape[a] - 1:
            lo[a] -= hi[a] - (shape[a] - 1); hi[a] = shape[a] - 1
    return np.maximum(lo, 0), hi


_FOUND = {}                       # findCubes of the RTDOSE grids seen last (a plan's passes ask it twice)


def findCubes(G):
    """[(lo, hi)] the calculation cubes of an RTDOSE G, or [] (no fine box): the first grown from the dose maximum
    (each face moving out while more than half of the next plane's voxels, G above 0.5 % of the maximum within the box,
    are not linear), a further one from the highest dose of a non-linear region apart from the cubes so far (G >= SEED_SHARE
    of the maximum, REGION_VOXELS or more) reaching TARGET_SHARE of the maximum; a box overlapping a cube found before
    is the same target (one cube around both).  Each made a cube (cubic).  Kept for the last few grids (by content)."""
    import hashlib
    G = np.ascontiguousarray(G)
    key = (G.shape, str(G.dtype), hashlib.sha1(G.view(np.uint8).ravel()).hexdigest())
    if key not in _FOUND:
        if len(_FOUND) >= 4:
            _FOUND.pop(next(iter(_FOUND)))
        _FOUND[key] = _findCubes(G)
    return [(np.array(lo), np.array(hi)) for lo, hi in _FOUND[key]]


def _findCubes(G):
    from scipy import ndimage
    low, valid = _masks(G)
    cubes = []
    seed = np.array(np.unravel_index(np.argmax(G), G.shape))
    if not low[tuple(seed)]:                                  # no fine box about the maximum
        return []
    while len(cubes) < 6:
        b = cubic(_grow(low, valid, seed), G.shape)
        hit = [i for i, c in enumerate(cubes) if boxMask(G.shape, c)[tuple(slice(x, y + 1) for x, y in zip(*b))].any()]
        if hit:
            i = hit[0]; cubes[i] = cubic((np.minimum(cubes[i][0], b[0]), np.maximum(cubes[i][1], b[1])), G.shape)
        else:
            cubes.append(b)
        cand = low & (G >= SEED_SHARE * G.max()) & ~cubesMask(G.shape, cubes)
        lab, n = ndimage.label(cand, structure=np.ones((3, 3, 3)))
        if not n:
            break
        sizes = ndimage.sum(cand, lab, range(1, n + 1)); tops = ndimage.maximum(G, lab, range(1, n + 1))
        ok = [i for i in range(n) if sizes[i] >= REGION_VOXELS and tops[i] >= TARGET_SHARE * G.max()]
        if not ok:
            break
        k = max(ok, key=lambda i: tops[i]) + 1
        seed = np.array(np.unravel_index(int(np.argmax(np.where(lab == k, G, -1))), G.shape))
    return cubes


def cubeNodes(cube):
    """The NODES node positions (fractional voxel indices) along each axis of a cube found as (lo, hi): from one voxel
    before its first plane to one beyond its last (the faces found lie about a voxel inside the outer nodes), evenly
    spaced."""
    lo, hi = np.asarray(cube[0], float), np.asarray(cube[1], float)
    c = (lo + hi) / 2; half = (hi - lo + 2) / 2
    return [np.linspace(c[a] - half[a], c[a] + half[a], NODES) for a in range(3)]


def _keys(t):
    """Keys' cubic convolution weights (a = -0.5) at offsets t (voxels)."""
    t = np.abs(t)
    return np.where(t <= 1, 1.5 * t ** 3 - 2.5 * t ** 2 + 1, np.where(t < 2, -0.5 * t ** 3 + 2.5 * t ** 2 - 4 * t + 2, 0.0))


def _axisFill(n, nodes):
    """(n x n): n voxels along an axis sampled at `nodes` (fractional voxel indices; cubic convolution) and filled back
    linearly between them; a voxel beyond the nodes keeps its own value."""
    j = np.arange(n)
    B = _keys(nodes[:, None] - j[None, :]); B /= B.sum(axis=1, keepdims=True)
    A = np.zeros((n, len(nodes)))
    m = np.searchsorted(nodes, j, side='right') - 1
    ok = (m >= 0) & (m < len(nodes) - 1)
    f = (j[ok] - nodes[m[ok]]) / (nodes[m[ok] + 1] - nodes[m[ok]])
    A[j[ok], m[ok]] = 1 - f; A[j[ok], m[ok] + 1] = f
    M = A @ B
    M[~ok] = 0.0; M[j[~ok], j[~ok]] = 1.0
    return M


def _fill(E, Ms):
    return np.einsum('ia,jb,kc,abc->ijk', Ms[0], Ms[1], Ms[2], E, optimize=True)


def _second(X, ax):
    """The second difference of X along axis `ax` (zero on the first and last planes)."""
    a, b, c = [slice(None)] * 3, [slice(None)] * 3, [slice(None)] * 3
    a[ax], b[ax], c[ax] = slice(2, None), slice(1, -1), slice(None, -2)
    out = np.zeros(X.shape); out[tuple(b)] = X[tuple(a)] - 2 * X[tuple(b)] + X[tuple(c)]
    return out


def _latticeScore(dG, F, w):
    """Misfit of the fill F's second differences along the three axes to the RTDOSE's (dG), the scale free; rounded
    to 9 digits so that the choice does not hang on the last bits of the arithmetic."""
    dF = [_second(F, a) for a in range(3)]
    den = sum(float(np.sum(w * y * y)) for y in dF)
    if not den > 0:
        return np.inf
    s = sum(float(np.sum(w * x * y)) for x, y in zip(dG, dF)) / den
    v = sum(float(np.sum(w * (x - s * y) ** 2)) for x, y in zip(dG, dF))
    return float(f'{v:.9g}')


def _nodesAt(centre, h, offset):
    """NODES nodes `h` voxels apart about `centre`, a node at `offset` (a share of h) beyond a whole multiple of h from
    voxel 0."""
    base = centre - 15 * h
    shift = (offset * h - base) % h
    base += shift - (h if shift > h / 2 else 0.0)
    return base + h * np.arange(NODES)


def measureLattice(G, E, cube, voxelMm):
    """(nodes along each axis, (lo, hi) of the voxels they span) of a calculation cube found as (lo, hi), measured from
    the RTDOSE G: inside a cube the exported dose is the trilinear fill of its nodes, so a lattice is scored by how
    well the fill of E (the dose of the cube's own form at the voxels, sampled at the lattice's nodes) reproduces G's
    second differences (the kinks of the fill; smooth differences of the dose itself drop out) on the voxels of the
    cube with G in LATTICE_BAND of the maximum.  Spacings: multiples of LATTICE_STEP_MM (the same in mm along every
    axis) from LATTICE_MIN_MM to the side found plus LATTICE_SLACK_MM over 30; offsets every 1 / LATTICE_OFFSETS of the
    spacing, the axes in turn LATTICE_SWEEPS times; NODES nodes centred on the cube found.  None when the band holds
    fewer than LATTICE_MIN_VOXELS voxels."""
    G = np.asarray(G, float); E = np.asarray(E, float); vox = np.asarray(voxelMm, float)
    lo0, hi0 = np.asarray(cube[0]), np.asarray(cube[1])
    lo = np.maximum(lo0 - LATTICE_PAD, 0); hi = np.minimum(hi0 + LATTICE_PAD, np.asarray(G.shape) - 1)
    sl = tuple(slice(a, b + 1) for a, b in zip(lo, hi))
    g, e = G[sl], E[sl]; n = g.shape
    inCube = np.zeros(n, bool); inCube[tuple(slice(a - l, b - l + 1) for a, b, l in zip(lo0, hi0, lo))] = True
    w = (inCube & (g >= LATTICE_BAND[0] * G.max()) & (g < LATTICE_BAND[1] * G.max())).astype(float)
    if w.sum() < LATTICE_MIN_VOXELS:
        return None
    dG = [_second(g, a) for a in range(3)]
    centre = (lo0 + hi0) / 2.0                                    # in voxels of the grid
    side = float(((hi0 - lo0 + 1) * vox).max())
    steps = np.arange(round(LATTICE_MIN_MM / LATTICE_STEP_MM), int((side + LATTICE_SLACK_MM) / 30 / LATTICE_STEP_MM) + 1)
    offsets = np.arange(LATTICE_OFFSETS) / LATTICE_OFFSETS
    best = None
    for k in steps:
        hMm = k * LATTICE_STEP_MM; hv = hMm / vox                 # the spacing in voxels along each axis
        nodes = [_nodesAt(centre[a], hv[a], 0.0) for a in range(3)]
        Ms = [_axisFill(n[a], nodes[a] - lo[a]) for a in range(3)]
        for _ in range(LATTICE_SWEEPS):
            for a in range(3):
                pick = None
                for o in offsets:
                    nd = _nodesAt(centre[a], hv[a], o); M = _axisFill(n[a], nd - lo[a])
                    sc = _latticeScore(dG, _fill(e, Ms[:a] + [M] + Ms[a + 1:]), w)
                    if pick is None or sc < pick[0]:
                        pick = (sc, nd, M)
                nodes[a], Ms[a] = pick[1], pick[2]
        sc = _latticeScore(dG, _fill(e, Ms), w)
        if best is None or sc < best[0]:
            best = (sc, [x.copy() for x in nodes])
    nodes = best[1]
    span = (np.maximum(np.array([int(np.ceil(x[0])) for x in nodes]), 0),
            np.minimum(np.array([int(np.floor(x[-1])) for x in nodes]), np.asarray(G.shape) - 1))
    return nodes, span


def _fitNodes(ks, prof, spacings):
    """(spacing, offset, score): nodes offset + spacing j whose kink pattern (sum over nodes of max(0, 1 - |k - n|):
    the second difference of a linear fill at a plane k) correlates best with the profile less its 5-plane mean."""
    if len(prof) < 12:
        return None
    x = prof - np.convolve(prof, np.ones(5) / 5, mode='same'); x = x[2:-2]; k = ks[2:-2].astype(float)
    x = (x - x.mean()) / (x.std() + 1e-30)
    best = None
    for s in spacings:
        for o in np.arange(0, s, 0.05):
            n = o + s * np.arange(np.floor((k.min() - 2 - o) / s), np.ceil((k.max() + 2 - o) / s) + 1)
            p = np.clip(1 - np.abs(k[:, None] - n[None, :]), 0, None).sum(1)
            if p.std() < 1e-9:
                continue
            r = float(np.mean(x * (p - p.mean()) / p.std()))
            if best is None or r > best[2]:
                best = (float(s), float(o), r)
    return best


def cubesMask(shape, cubes):
    m = np.zeros(shape, bool)
    for c in cubes:
        m |= boxMask(shape, c)
    return m


def nodePhase(G, box, ax, period):
    """The coarse grid's phase along axis `ax` (0..period-1: nodes half-way between voxel planes k and k + 1 for k =
    phase + period j): outside the box, where G is above 0.5 % of its maximum, the phase whose plane pairs hold most of
    the non-linear voxels."""
    valid = G > 0.005 * G.max()
    if box is not None:
        valid &= ~boxMask(G.shape, box)
    d2 = _second(G, ax)
    kink = (np.abs(d2) > LINEAR * np.maximum(G, 1e-12)) & valid
    n = G.shape[ax]
    share = np.array([kink.take(k, axis=ax).sum() / max(valid.take(k, axis=ax).sum(), 1) for k in range(n)])
    score = [np.mean([share[k] + share[k + 1] for k in range(o, n - 1, period)]) for o in range(period)]
    return int(np.argmax(score))


def exportedCoarsely(G, cubes, period, step=None):
    """(coarse, score): whether the RTDOSE G was exported on a coarse grid outside its calculation cubes.  A linear fill
    between nodes bends at the nodes only, so along an axis the median |second difference| per voxel plane (in the
    stored values' steps, over the voxels outside the cubes between 0.3 and 30 % of the maximum) repeats with the node
    spacing.  The node pattern fitted (_fitNodes) about `period` voxels (the coarse grid's spacing) and
    its half: score, the best correlation over the axes; coarse at COARSE_SCORE or more.  step: the stored values' step
    (DoseGridScaling), else the smallest difference between G's values."""
    if step is None:
        v = np.unique(G[G > 0].ravel()[:: max(1, int(np.count_nonzero(G) // 200000))])
        step = float(np.min(np.diff(v))) if len(v) > 1 else 1.0
    V = G / step
    m = (V > 0.003 * V.max()) & (V < 0.3 * V.max())
    if cubes:
        m &= ~cubesMask(G.shape, cubes)
    spacings = np.unique(np.round(np.concatenate([np.arange(0.94, 1.0601, 0.01) * period,
                                                  np.arange(0.94, 1.0601, 0.01) * period / 2]), 2))
    spacings = spacings[spacings >= 1.5]
    best = float('nan')
    for ax in range(3):
        a, b, c = [slice(None)] * 3, [slice(None)] * 3, [slice(None)] * 3
        a[ax], b[ax], c[ax] = slice(2, None), slice(1, -1), slice(None, -2)
        d2 = np.full(G.shape, np.nan); d2[tuple(b)] = np.abs(V[tuple(a)] - 2 * V[tuple(b)] + V[tuple(c)])
        d2[~m] = np.nan
        dm = np.moveaxis(d2, ax, 0).reshape(G.shape[ax], -1)
        n = np.isfinite(dm).sum(1)
        ok = n >= 200
        if ok.sum() < 12 or not len(spacings):
            continue
        prof = np.array([np.nanmedian(dm[k]) for k in np.flatnonzero(ok)])
        f = _fitNodes(np.flatnonzero(ok), prof, spacings)
        if f is not None and not (f[2] <= best):
            best = f[2]
    if not np.isfinite(best):
        return False, float('nan')
    return best >= COARSE_SCORE, float(best)


def defaultBox(shape, isoIndex, spacing):
    """A box about the shots on a dose grid without its RTDOSE: BOX_MARGIN_MM beyond the outermost isocentres (their
    fractional voxel indices `isoIndex`, (n, 3)), within the grid."""
    m = np.ceil(BOX_MARGIN_MM / np.asarray(spacing, float)).astype(int)
    lo = np.maximum(np.floor(np.min(isoIndex, axis=0)).astype(int) - m, 0)
    hi = np.minimum(np.ceil(np.max(isoIndex, axis=0)).astype(int) + m, np.asarray(shape) - 1)
    return lo, hi


def boxMask(shape, box):
    inBox = np.zeros(shape, bool)
    lo, hi = box
    inBox[lo[0]:hi[0] + 1, lo[1]:hi[1] + 1, lo[2]:hi[2] + 1] = True
    return inBox


def towardsCentre(points, surface, mm):
    """`points` moved `mm` towards the head surface's centre (radially), for an inside test with a margin."""
    P = np.asarray(points, float)
    v = P - np.asarray(surface.centre, float)
    d = np.sqrt((v * v).sum(axis=1))[:, None]
    return P - mm * v / np.maximum(d, 1e-9)


def coarse(D, ax, phase, period):
    """D (3-D) along axis `ax`: taken at nodes x = phase + 0.5 + period j (linear between the voxel planes; zero
    beyond the grid) and filled back linearly."""
    n = D.shape[ax]; x = np.arange(n, dtype=float)
    nodes = np.arange(phase + 0.5 - period, n + period, period)
    i = np.clip(np.floor(nodes).astype(int), 0, n - 1); j = np.clip(i + 1, 0, n - 1); f = nodes - np.floor(nodes)
    inside = (nodes >= 0) & (nodes <= n - 1)
    sh = [1] * D.ndim; sh[ax] = -1                                              # the weights along `ax`, in place
    vn = np.where(inside.reshape(sh), np.take(D, i, axis=ax) * (1 - f).reshape(sh) + np.take(D, j, axis=ax) * f.reshape(sh), 0.0)
    k = np.clip(np.searchsorted(nodes, x, side='right') - 1, 0, len(nodes) - 2)
    w = ((x - nodes[k]) / (nodes[k + 1] - nodes[k])).reshape(sh)
    return np.take(vn, k, axis=ax) * (1 - w) + np.take(vn, k + 1, axis=ax) * w


def coarseSupport(shape, axes, phases, periods):
    """The grid voxels whose values `coarse` reads along all of `axes` (each node: the two voxel planes about it):
    outside the cubes the coarse grid depends on these alone, so the dose is needed there only.  Bool grid mask."""
    keep = []
    for ax in range(3):
        n = shape[ax]; k = np.zeros(n, bool)
        if ax in axes:
            ph, per = phases[axes.index(ax)], periods[axes.index(ax)]
            nodes = np.arange(ph + 0.5 - per, n + per, per)
            i = np.clip(np.floor(nodes).astype(int), 0, n - 1)
            k[i] = True; k[np.clip(i + 1, 0, n - 1)] = True
        else:
            k[:] = True
        keep.append(k)
    return keep[0][:, None, None] & keep[1][None, :, None] & keep[2][None, None, :]


_RIDES = {}


def ridesOn(tpsProfile, profile):
    """True when `tpsProfile` (a profile with "tps") is `profile` without its size table and nothing else apart (its
    names, descriptions and source lists aside): its doses inside and outside the cubes are then forms of `profile` from one pass
    over the beams (dose.FORM_NO_SIZE, dose.FORM_FOCAL)."""
    import os
    from . import profiles
    a, b = getattr(tpsProfile, 'path', None), getattr(profile, 'path', None)
    if not a or not b or not a.endswith('.json') or not b.endswith('.json'):
        return False
    stamp = lambda p: tuple(os.path.getmtime(q) for q in (p, os.path.splitext(p)[0] + '.arrays.npz') if os.path.exists(q))  # noqa: E731
    key = (a, stamp(a), b, stamp(b))
    if key not in _RIDES:
        A, B = profiles.readFile(a), profiles.readFile(b)          # the tables kept beside a file read back in place
        if 'tps' not in A or 'tps' in B:
            _RIDES[key] = False
        else:
            skip = {'name', 'title', 'titleTr', 'description', 'sources', 'tps', 'table', 'buildup'}
            ta, tb = dict(A.get('table') or {}), dict(B.get('table') or {})
            if isinstance(tb.get('depth'), dict):
                tb['depth'] = {k: v for k, v in tb['depth'].items() if k != 'size'}
            _RIDES[key] = ta == tb and {k: v for k, v in A.items() if k not in skip} == {k: v for k, v in B.items() if k not in skip}
    return _RIDES[key]


def archiveCubes(plan):
    """The TPS's calculation cubes from the archive: one a target, its centre (Leksell mm) and side (the target's
    'width'), NODES nodes a side every side / (NODES - 1); [] when the archive does not give them."""
    out = []
    for t in plan.get('targets') or []:
        c, w = t.get('centerLeksell'), t.get('widthMm')
        if w and c and None not in c and float(w) > 0:
            out.append((np.asarray(c, float), float(w)))
    return out


def emulate(doses, near, shape, inside, axes, phases, periods):
    """Each shot's dose (rows of `doses`, over the voxels `near` of a grid of `shape`) outside the cubes (`inside`, a
    grid mask) on the coarse grid (coarse along `axes` with their `phases` and `periods`, in voxels); inside as it is.
    In place; float32 rows.  The shots in EMULATE_THREADS threads (NumPy's loops let go of the GIL; each row alone)."""
    import os
    from concurrent.futures import ThreadPoolExecutor
    inn = inside.ravel()[near]

    def one(r):
        full = np.zeros(int(np.prod(shape)), np.float64)
        full[near] = doses[r]
        C = full.reshape(shape)
        for ax, ph, per in zip(axes, phases, periods):
            C = coarse(C, ax, ph, per)
        doses[r] = np.where(inn, doses[r], C.ravel()[near]).astype(np.float32)

    if len(doses):
        with ThreadPoolExecutor(max_workers=max(1, min(len(doses), os.cpu_count() or 1, EMULATE_THREADS))) as ex:
            list(ex.map(one, range(len(doses))))
    return doses


def outerProfile(profile):
    """The profile outside the box: P(r) alone (no depth table, cross-section or size table), the same file."""
    q = copy.deepcopy(profile)
    for c in (4, 8, 16):
        p = q[c]
        for name in ('depth', 'aniso', 'size'):
            if hasattr(p, name):
                setattr(p, name, None)
    q.tpsOuter = True
    return q
