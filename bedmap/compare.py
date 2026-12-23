# Copyright (C) 2026 Alperen Sözer
# SPDX-License-Identifier: AGPL-3.0-or-later
# Free software under the GNU Affero General Public License, version 3 or later (LICENSE); commercial licence: COMMERCIAL.md.
"""Engine dose against an exported RTDOSE grid, and NRRD output.

    bands       median |engine - grid| / grid over the voxels above 50, 25 and 10 % of the grid maximum
    levelBands  the same above absolute dose levels
    dice        overlap of the isodose volumes at a fraction of the grid maximum
    equivalentShift  the Dice as a shift (mm) of a sphere of the reference's isodose volume (the RTDOSE's, the TPS's)
    gammaIndices  global or local gamma (dose criterion in % of the grid maximum or of the local dose, distance to
                agreement in mm) where the grid is above a threshold: exact (gammaExact) by default, or on a
                sub-voxel lattice of shifts with linear interpolation (exact=False)
    gammaExact    the gamma behind it, at given reference voxels, global or local: the
                  evaluated dose linear on tetrahedra, no search lattice (Ju et al. 2008)
    gammaSquares  the same on a search lattice with trilinear interpolation, for comparison
    searchReach   how far from a voxel the exact searches read the evaluated dose: the margin it must be computed in
    searchOnGpu   the exact searches on the GPU (wgpuSearch, single precision) from then on
    writeNrrd   an array on the dose grid (RTDOSE grid or Leksell box) as NRRD, in DICOM patient (LPS) coordinates
"""
import numpy as np


PIECE = 4_000_000                 # voxels at a time where a statistic needs only some voxels in double precision
SEARCH = dict(gpu=False)          # where the exact searches run (searchOnGpu); 'auto': the GPU if there is one, at first use


def searchOnGpu(on=True):
    """The exact searches of gammaExact and distanceToAgreement on the GPU from now on (bedmap.wgpuSearch: the same
    faces and nearest points in single precision), when there is one; on=False: on the CPU; 'auto': decided at the
    first search.  True if on the GPU ('auto' until decided)."""
    if on is True:
        from . import wgpuSearch
        on = wgpuSearch.available()
    SEARCH['gpu'] = on if on == 'auto' else bool(on)
    return SEARCH['gpu']


def gpuSearch():
    """True when the exact searches run on the GPU now."""
    if SEARCH['gpu'] == 'auto':
        searchOnGpu(True)
    return SEARCH['gpu']


def _gpuThere():
    from . import wgpuSearch
    return wgpuSearch.available()


def _gather(engine, grid, keep):
    """(engine, grid) in double precision at the voxels where keep(grid in double precision), a piece of the grid at a
    time: the values a double copy of both whole grids would give there, without the copies."""
    e = np.asarray(engine).ravel(); g = np.asarray(grid).ravel()
    es, gs = [np.zeros(0)], [np.zeros(0)]
    for a in range(0, len(g), PIECE):
        gp = g[a:a + PIECE].astype(float)
        m = keep(gp)
        es.append(e[a:a + PIECE][m].astype(float)); gs.append(gp[m])
    return np.concatenate(es), np.concatenate(gs)


def bands(engine, grid, fractions=(0.5, 0.25, 0.1), scale=1.0):
    """Median |scale x engine - grid| / grid over the voxels where the grid is above each fraction of its maximum:
    {fraction: value}, NaN where no voxel is."""
    top = float(np.asarray(grid).max())
    out = {}
    for f in fractions:
        e, g = _gather(engine, grid, lambda gp, t=f * top: gp > t)
        out[f] = float(np.median(np.abs(scale * e - g) / g)) if len(g) else float('nan')
    return out


def levelBands(engine, grid, levels=(50, 25, 10, 5)):
    """The same above absolute levels in Gy: {level: {'n', 'median', 'p95'}} for the levels any voxel reaches."""
    out = {}
    for lo in levels:
        e, g = _gather(engine, grid, lambda gp, lo=lo: gp >= lo)
        if len(g):
            r = np.abs(e - g) / g
            out[lo] = dict(n=int(len(g)), median=float(np.median(r)), p95=float(np.percentile(r, 95)))
    return out


def dice(engine, grid, fraction=0.5):
    e = np.asarray(engine).ravel(); g = np.asarray(grid).ravel()
    t = fraction * float(g.max())
    both = na = nb = 0
    for a in range(0, len(g), PIECE):
        ea, gb = e[a:a + PIECE].astype(float) >= t, g[a:a + PIECE].astype(float) >= t
        both += int((ea & gb).sum()); na += int(ea.sum()); nb += int(gb.sum())
    return float(2 * both / max(na + nb, 1))


def equivalentShift(dice, volumeMm3):
    """The shift (mm) of a sphere of the given volume against itself that gives this Dice: two equal spheres of radius
    r at distance d overlap (pi/12)(4r + d)(2r - d)^2, so Dice(d) = (4r + d)(2r - d)^2 / (16 r^3).  A size-free reading
    of the Dice of an isodose volume (a volume difference is counted as a shift).  `volumeMm3` is the reference's isodose
    volume (the RTDOSE's or the TPS's), so the same pair of volumes gives the same shift wherever it is computed."""
    if not (0 < dice <= 1) or not volumeMm3 > 0:
        return float('nan')
    r = (3 * volumeMm3 / (4 * np.pi)) ** (1 / 3)
    lo, hi = 0.0, 2 * r                                  # Dice falls monotonically from 1 to 0 on [0, 2r]
    for _ in range(80):
        d = 0.5 * (lo + hi)
        if (4 * r + d) * (2 * r - d) ** 2 / (16 * r ** 3) > dice:
            lo = d
        else:
            hi = d
    return 0.5 * (lo + hi)


def gammaIndices(engine3d, grid3d, spacing, criteria, threshold=0.1, step=None, searchFactor=2.0, bands=None, local=False,
                 floor=None, exact=True, gpu=None):
    """Global gamma of the engine dose (evaluated) against the grid (reference), spacing along the array axes in mm, for
    several (dose %, DTA mm) criteria at once, exact (gammaExact; exact=False: the lattice search of gammaSquares, step
    half the DTA, at most 0.5 mm, to searchFactor x DTA).  Returns {criterion: result},
    the pass rate, mean and p95 over the voxels above `threshold` of the grid maximum.  floor (a fraction below threshold): the search also covers
    the voxels down to it, for bands; bands: [(lo, hi)] in % of the maximum, adds 'bands' {'lo-hi': pass rate};
    local: adds 'local' {'passRate', 'bands'}, the dose criterion taken in % of each reference voxel's own dose.
    gpu: the exact search on the GPU (True), on the CPU (False), or where searchOnGpu put it (None)."""
    ref0 = np.asarray(grid3d, float); ev0 = _evaluatedArray(engine3d)
    dmax = ref0.max()
    ref = np.array(np.nonzero(ref0 >= min(threshold, floor if floor is not None else threshold) * dmax))
    g0 = ref0[tuple(ref)]
    top = g0 >= threshold * dmax                      # the voxels of the pass rate, mean and p95
    if not top.any():
        return {c: dict(passRate=float('nan'), mean=float('nan'), p95=float('nan'), n=0, notFinite=0) for c in criteria}
    level = 100 * g0 / dmax

    def perBand(passed):
        out = {}
        for lo, hi in bands:
            m = inBand(level, lo, hi)
            out[f'{lo:g}-{hi:g}'] = float(passed[m].mean()) if m.any() else float('nan')
        return out
    out = {}
    with _heldOnGpu(ev0, gpu if exact else False):    # one evaluated dose for every criterion: sent to the GPU once
        for dtaMm in dict.fromkeys(dta for _, dta in criteria):
            group = [c for c in criteria if c[1] == dtaMm]
            kinds = [(c, dmax) for c in group] + ([(c, g0) for c in group] if local else [])
            crit, norms, Ms = [(c[0] / 100.0, dtaMm) for c, _ in kinds], [norm for _, norm in kinds], np.diag(np.asarray(spacing, float))
            best = (gammaExact(ev0, ref0, Ms, ref, crit, norms, gpu=gpu) if exact else
                    gammaSquares(np.asarray(ev0, float), ref0, Ms, ref, crit, norms, searchFactor * dtaMm, step or min(0.5, dtaMm / 2)))
            for c, g2 in zip(group, best):
                gamma = np.sqrt(g2[top])
                fin = np.isfinite(gamma)                   # NaN (no evaluated dose there) fails, outside mean and p95
                out[c] = dict(passRate=float(np.mean(gamma <= 1.0)),
                              mean=float(gamma[fin].mean()) if fin.any() else float('nan'),
                              p95=float(np.percentile(gamma[fin], 95)) if fin.any() else float('nan'),
                              n=int(top.sum()), notFinite=int((~fin).sum()))
                if bands:
                    out[c]['bands'] = perBand(g2 <= 1.0)
            for c, g2 in zip(group, best[len(group):]):
                out[c]['local'] = dict(passRate=float(np.mean(g2[top] <= 1.0)), **({'bands': perBand(g2 <= 1.0)} if bands else {}))
    return out


def _evaluatedArray(evaluated):
    """The evaluated dose as the exact search reads it: a float32 grid as it is (the engine's dose; each value read
    from it is taken into double precision, the same number, without a double copy of the whole grid), anything
    else in double precision."""
    ev = np.asarray(evaluated)
    return ev if ev.dtype == np.float32 else ev.astype(float, copy=False)


def _heldOnGpu(ev, gpu):
    """A block in which the evaluated dose `ev` does not change: with the search on the GPU it is sent there once and
    not compared again at every call (wgpuSearch.holding); on the CPU nothing."""
    import contextlib
    if gpuSearch() if gpu is None else bool(gpu) and _gpuThere():
        from . import wgpuSearch
        return wgpuSearch.holding(ev)
    return contextlib.nullcontext()


def tailBands(floorPct):
    """The level bands (lo, hi) in % of the maximum down to floorPct: 50-100, 20-50, 10-20, 5-10, 2-5, 1-2 and below
    1 % in halves, the last ending at the floor."""
    edges = [e for e in (100, 50, 20, 10, 5, 2, 1, 0.5, 0.2, 0.1) if e > floorPct] + [floorPct]
    return [(lo, hi) for hi, lo in zip(edges, edges[1:])]


def inBand(level, lo, hi):
    """lo <= level < hi, the top band (hi 100) with the maximum itself."""
    return (level >= lo) & ((level < hi) if hi < 100 else (level <= hi))


def bandTable(engine, grid, bands):
    """Per band (lo, hi) in % of the grid maximum: {'lo-hi': {'n', 'medianPct'}}, the median of 100 (E - G) / G."""
    top = float(np.asarray(grid).max())
    out = {}
    for lo, hi in bands:
        e, g = _gather(engine, grid, lambda gp, lo=lo, hi=hi: inBand(100 * gp / top, lo, hi))
        out[f'{lo:g}-{hi:g}'] = dict(n=int(len(g)), medianPct=float(np.median(100 * (e / g - 1))) if len(g) else float('nan'))
    return out


def _kuhnTetrahedra():
    """The six tetrahedra of the unit cube that share its main diagonal (Kuhn / Freudenthal): 000, e_a, e_a + e_b, 111
    for every order (a, b, c) of the axes.  The same split in every cube, so neighbouring cubes meet on the same triangles
    and the dose, linear on each tetrahedron, is continuous."""
    from itertools import permutations
    out = []
    for a, b, _ in permutations(range(3)):
        v1 = [0, 0, 0]; v1[a] = 1
        v2 = list(v1); v2[b] = 1
        out.append(((0, 0, 0), tuple(v1), tuple(v2), (1, 1, 1)))
    return out


_BLOCKS = {}


def _blockSimplices(K):
    """Every face of the Kuhn tetrahedra of the cubes around a grid point, K cubes out along each axis: vertices, edges,
    triangles and tetrahedra, each once, as tuples of vertex offsets (array index units)."""
    if K not in _BLOCKS:
        from itertools import combinations, product
        faces = set()
        for c in product(range(-K, K), repeat=3):
            for tet in _kuhnTetrahedra():
                verts = [tuple(int(c[i] + v[i]) for i in range(3)) for v in tet]
                for m in range(1, 5):
                    faces.update(tuple(sorted(s)) for s in combinations(verts, m))
        _BLOCKS[K] = sorted(faces, key=len)
    return _BLOCKS[K]


def searchReach(M, distance):
    """The farthest voxel (mm) whose evaluated dose the exact searches (gammaExact, distanceToAgreement) read for a
    distance criterion of `distance` mm: the corners of the block of cubes around the reference voxel.  The evaluated
    dose must be computed that far around every reference voxel (5.2 mm for 3 mm on a 1 mm grid)."""
    M = np.asarray(M, float)
    K = int(np.ceil(distance / np.linalg.norm(M, axis=0).min() - 1e-9))
    corners = np.array(np.meshgrid(*[[-K, K]] * 3, indexing='ij')).reshape(3, -1)
    return float(np.linalg.norm(M @ corners, axis=0).max())


def gammaExact(evaluated, reference, M, ref, criteria, norms, piece=200_000, passOnly=False, gpu=None):
    """gamma^2 at the reference voxels `ref` (3, n array indices) for each criterion (dose fraction, DTA mm), with the
    evaluated dose linear on tetrahedra between its voxels: the distance from the reference point to the dose surface in
    the space of position / DTA and dose / (fraction x norm) (Ju et al., Med Phys 2008;35:879), with no search lattice.
    Each cube of eight voxels is split into the six Kuhn tetrahedra; the distance to a tetrahedron is the shortest
    distance to whichever of its vertices, edges, triangles or itself holds the nearest point (the projection with no
    negative weight, Ju's eq. 7 and 9).  First, cheaply: the dose difference at the voxel itself, and along each array axis
    (edges of the tetrahedra) the nearest place within the DTA where the evaluated dose meets the reference dose; the
    voxels not passing that way take the whole block of cubes within the DTA.  A pass is exact; gamma of a voxel that
    passes the cheap way is an upper bound (<= 1), of the others exact within the block.  M: mm per array index (3 x 3);
    norms per criterion: the maximum (global) or the reference doses (local).  passOnly: only gamma <= 1 is wanted;
    on the GPU a voxel then stops at its first pass and gamma above 1 is an upper bound (same flags).  gpu: the search
    on the GPU (True, when there is one), on the CPU (False), or where searchOnGpu put it (None)."""
    onGpu = gpuSearch() if gpu is None else bool(gpu) and _gpuThere()
    ev = _evaluatedArray(evaluated); ref = np.asarray(ref)
    g0 = np.asarray(reference, float)[tuple(ref)]
    e0 = ev[tuple(ref)].astype(float)
    shape = np.array(ev.shape)
    h = np.linalg.norm(np.asarray(M, float), axis=0)
    out = []
    with _heldOnGpu(ev, onGpu):                       # one evaluated dose for every criterion
        for (fraction, dta), norm in zip(criteria, norms):
            tol = fraction * np.broadcast_to(np.asarray(norm, float), g0.shape)
            g2 = ((e0 - g0) / tol) ** 2
            for ax in range(3):                                # the axis edges: exact for the linear interpolation too
                K = int(np.ceil(dta / h[ax] - 1e-9))
                for sgn in (-1, 1):
                    prev = e0
                    for k in range(1, K + 1):
                        idx = ref.copy(); idx[ax] = idx[ax] + sgn * k
                        inside = (idx[ax] >= 0) & (idx[ax] < shape[ax])
                        cur = np.where(inside, ev[tuple(np.clip(idx, 0, (shape - 1)[:, None]))].astype(float), np.nan)
                        span = cur - prev
                        t = np.where(np.abs(span) > 0, (g0 - prev) / np.where(span == 0, 1, span), 0.0)
                        meet = inside & ((prev - g0) * (cur - g0) <= 0) & (t >= 0) & (t <= 1)
                        dist = ((k - 1) + t) * h[ax]
                        np.minimum(g2, np.where(meet & (dist <= dta), (dist / dta) ** 2, np.inf), out=g2)
                        prev = cur
            need = np.flatnonzero(g2 > 1.0)
            if need.size and onGpu:
                from . import wgpuSearch
                K = int(np.ceil(dta / h.min() - 1e-9))
                g2[need] = wgpuSearch.gammaSquared(ev, M, ref[:, need], g0[need], tol[need], dta, K, g2[need], passOnly)
            elif need.size:
                K = int(np.ceil(dta / h.min() - 1e-9))
                for a in range(0, need.size, piece):
                    sub = need[a:a + piece]
                    np.minimum.at(g2, sub, _simplexDistance2(ev, M, ref[:, sub], g0[sub], tol[sub], dta, K, shape))
            out.append(g2)
    return out


def distanceToAgreement(evaluated, reference, M, ref, reach=3.0, atVoxel=0.0, piece=100_000, gpu=None):
    """Distance (mm) from each reference voxel `ref` (3, n) to the nearest point where the evaluated dose, linear on
    the Kuhn tetrahedra (as gammaExact), equals the reference dose there; 0 where |E - G| <= atVoxel x G at the voxel
    itself; inf beyond `reach`.  On every edge, triangle and tetrahedron of the cubes around the voxel the points with
    E = G form a point, a segment or a plane piece: the nearest of them is the least-squares point under the two
    constraints (weights summing to 1, E = G), valid when no weight is negative.  The search widens in steps of 1 mm,
    only for the voxels with no agreement found yet within the radius already covered.  gpu: as gammaExact."""
    ev = np.asarray(evaluated, float); ref = np.asarray(ref)
    g0 = np.asarray(reference, float)[tuple(ref)]
    shape = np.array(ev.shape)
    hmin = float(np.linalg.norm(np.asarray(M, float), axis=0).min())
    out = np.full(len(g0), np.inf)
    out[np.abs(ev[tuple(ref)] - g0) <= atVoxel * np.abs(g0)] = 0.0
    todo = np.flatnonzero(~np.isfinite(out))
    radii = np.arange(1.0, reach + 1e-9, 1.0)
    if todo.size and radii.size and (gpuSearch() if gpu is None else bool(gpu) and _gpuThere()):          # the whole block of the last radius at once: the same
        from . import wgpuSearch                              # nearest point (within a radius it lies in its block)
        found = wgpuSearch.zeroSetDistance(ev, M, ref[:, todo], g0[todo], int(np.ceil(radii[-1] / hmin - 1e-9)))
        out[todo] = np.where(found <= radii[-1] + 1e-9, found, np.inf)
        return out
    for radius in radii:
        if not todo.size:
            break
        K = int(np.ceil(radius / hmin - 1e-9))
        found = np.full(todo.size, np.inf)
        for a in range(0, todo.size, piece):
            sub = todo[a:a + piece]
            found[a:a + piece] = _zeroSetDistance(ev, M, ref[:, sub], g0[sub], K, shape)
        done = found <= radius + 1e-9                     # the ball of this radius lies in the block: exact
        out[todo[done]] = found[done]
        todo = todo[~done]
    return out


def _zeroSetDistance(ev, M, ref, g0, K, shape):
    """Distance (mm) from each reference point to the set E = G over the block of cubes within K cubes of it."""
    best = np.full(len(g0), np.inf)
    cache = {}
    Mf = np.asarray(M, float)

    def vertex(off):
        if off not in cache:
            idx = ref + np.array(off)[:, None]
            inside = np.all((idx >= 0) & (idx < shape[:, None]), axis=0)
            e = ev[tuple(np.clip(idx, 0, (shape - 1)[:, None]))] - g0
            cache[off] = (Mf @ np.array(off, float), e, inside & np.isfinite(e))     # NaN: a dose not computed there
        return cache[off]
    for face in _blockSimplices(K):
        m = len(face)
        if m < 2:
            continue
        vs = [vertex(o) for o in face]
        X = np.stack([v[0] for v in vs], axis=1)                         # (3, m) positions relative to the voxel
        e = np.stack([v[1] for v in vs], axis=1)                         # (n, m) E - G at the corners
        ok = np.all([v[2] for v in vs], axis=0) & (e.min(axis=1) <= 0) & (e.max(axis=1) >= 0)
        if not ok.any():
            continue
        n = int(ok.sum()); es = e[ok]
        A = np.zeros((n, m + 2, m + 2))
        A[:, :m, :m] = 2 * (X.T @ X)
        A[:, :m, m] = 1; A[:, m, :m] = 1
        A[:, :m, m + 1] = es; A[:, m + 1, :m] = es
        rhs = np.zeros((n, m + 2)); rhs[:, m] = 1
        det = np.abs(np.linalg.det(A))
        good = det > 1e-12 * (1 + np.abs(es).max(axis=1) ** 2)
        if not good.any():
            continue
        w = np.linalg.solve(A[good], rhs[good][..., None])[:, :m, 0]
        d = np.linalg.norm(w @ X.T, axis=1)
        d = np.where(np.all(w >= -1e-9, axis=1), d, np.inf)
        rows = np.flatnonzero(ok)[good]
        np.minimum.at(best, rows, d)
    return best


def _simplexDistance2(ev, M, ref, g0, tol, dta, K, shape):
    """Squared distance from each reference point to the evaluated dose surface over the block of cubes within K
    cubes of it (see gammaExact).  Each corner's points (position, dose) are built once; a face is solved only for the
    points it could bring closer: its squared distance is at least the squared distance of the origin from the box of
    its corners' positions, so a point whose best is already that close keeps its best (the minimum as solving every
    face for every point, to the rounding of the batched products); the faces nearest the voxel go first."""
    best = np.full(len(g0), np.inf)
    cache = {}
    Mf = np.asarray(M, float)

    def vertex(off):                                       # (position / DTA (3,), q (n, 4), usable (n,))
        if off not in cache:
            idx = ref + np.array(off)[:, None]
            inside = np.all((idx >= 0) & (idx < shape[:, None]), axis=0)
            dose = ev[tuple(np.clip(idx, 0, (shape - 1)[:, None]))].astype(float)
            p = Mf @ np.array(off, float) / dta
            q = np.concatenate([np.broadcast_to(p, (len(g0), 3)), ((dose - g0) / tol)[:, None]], axis=1)
            cache[off] = (p, q, inside & np.isfinite(dose))
        return cache[off]

    def bound(face):                                       # squared distance of the origin from the box of the positions,
        P = np.array([Mf @ np.array(o, float) / dta for o in face])    # less a margin for the weights' -1e-12 below
        gap = np.maximum(np.maximum(P.min(axis=0), -P.max(axis=0)), 0.0)
        lb = float(gap @ gap)
        return max(lb - 1e-9 * (1.0 + lb), 0.0)
    for lb, face in sorted(((bound(f), f) for f in _blockSimplices(K)), key=lambda x: x[0]):
        vs = [vertex(o) for o in face]
        rows = np.flatnonzero(np.all([v[2] for v in vs], axis=0) & (best > lb))
        if not len(rows):
            continue
        # points q_i = (position_i, dose_i) relative to the reference point; the nearest point of their affine hull
        q = [v[1][rows] for v in vs]
        base = q[-1]
        if len(q) == 1:
            d2 = (base ** 2).sum(axis=1)
        else:
            V = np.stack([qi - base for qi in q[:-1]], axis=2)            # (n, 4, m - 1)
            A = np.einsum('nij,nik->njk', V, V)
            b = -np.einsum('nij,ni->nj', V, base)
            w = np.linalg.solve(A, b[..., None])[..., 0]
            weights = np.concatenate([w, 1 - w.sum(axis=1, keepdims=True)], axis=1)
            near = base + np.einsum('nij,nj->ni', V, w)
            d2 = np.where(np.all(weights >= -1e-12, axis=1), (near ** 2).sum(axis=1), np.inf)
        best[rows] = np.minimum(best[rows], d2)
    return best


def gammaSquares(evaluated, reference, M, ref, criteria, norms, reach, step=0.5, fine=None):
    """gamma^2 at the reference voxels `ref` (3, n array indices) for each criterion (dose fraction, DTA mm): the
    smallest (dose difference / (fraction x norm))^2 + (distance / DTA)^2 over shifts of the evaluated dose within
    `reach` mm on a lattice of `step` mm, with linear interpolation.  M: mm per array index (3 x 3, so oblique grids
    too); norms per criterion: the maximum (global gamma) or the reference doses themselves (local).  The reference and
    evaluated doses are arrays on the same grid.  The voxels still above 1 are searched again within the DTA (no farther
    shift can pass) on a `fine` mm lattice: a coarse lattice misses the passing shift between its points, a pass found
    on it stays one (e.g. fine=0.1).  fine=None: the first search only.  For comparison with gammaExact."""
    best = _gammaSearch(evaluated, reference, M, ref, criteria, norms, reach, step)
    if fine:
        for k, ((fraction, dta), norm) in enumerate(zip(criteria, norms)):
            bad = np.flatnonzero(best[k] > 1.0)
            if bad.size and fine < step:
                sub = norm if np.ndim(norm) == 0 else np.asarray(norm)[bad]
                best[k][bad] = np.minimum(best[k][bad], _gammaSearch(evaluated, reference, M, np.asarray(ref)[:, bad],
                                                                     [(fraction, dta)], [sub], min(reach, dta), fine)[0])
    return best


def _gammaSearch(evaluated, reference, M, ref, criteria, norms, reach, step):
    from scipy.ndimage import map_coordinates
    g0 = np.asarray(reference, float)[tuple(ref)]
    Minv = np.linalg.inv(M)
    ax = np.arange(-reach, reach + 1e-9, step)
    off = np.array(np.meshgrid(ax, ax, ax, indexing='ij')).reshape(3, -1).T
    off = off[np.linalg.norm(off, axis=1) <= reach + 1e-9]
    best = [np.full(len(g0), np.inf) for _ in criteria]
    at = np.asarray(ref, float)
    for d in off:
        e = map_coordinates(evaluated, at + (Minv @ d)[:, None], order=1, mode='nearest')
        r2 = d @ d
        for b, (fraction, dta), norm in zip(best, criteria, norms):
            np.minimum(b, ((e - g0) / (fraction * norm)) ** 2 + r2 / dta ** 2, out=b)
    return best


def writeNrrd(path, arr, origin, M, note):
    """`arr` indexed (k, i, j) on a grid where voxel (k, i, j) sits at origin + M @ (k, i, j)."""
    a = np.asarray(arr, np.float32)
    dirs = ' '.join('(' + ','.join(f'{v:.6f}' for v in M[:, ax]) + ')' for ax in (2, 1, 0))
    header = ['NRRD0004', '# ' + note, 'type: float', 'dimension: 3', 'space: left-posterior-superior',
              f'sizes: {a.shape[2]} {a.shape[1]} {a.shape[0]}', f'space directions: {dirs}',
              'kinds: domain domain domain', 'endian: little', 'encoding: raw',
              f'space origin: ({",".join(f"{v:.6f}" for v in origin)})', '']
    with open(path, 'wb') as f:
        f.write('\n'.join(header).encode() + b'\n'); f.write(a.tobytes())
