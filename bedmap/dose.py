# Copyright (C) 2026 Alperen Sözer
# SPDX-License-Identifier: AGPL-3.0-or-later
# Free software under the GNU Affero General Public License, version 3 or later (LICENSE); commercial licence: COMMERCIAL.md.
"""Dose of one Gamma Knife shot at any set of points, beam by beam, in the TMR formalism.

For source i of a shot (Cho et al., Med Phys 2010;37:1325, eq. 4):

    D_i(p) = Dc_i * ISL_i(p) * ATT_i(p) * P_c(r_i(p), s_i(p))

    Dc_i   dose rate at the focus from source i alone: calibration dose rate x ring output factor / the sum of the
           output factors of all 192 sources at 16 mm
    ISL    inverse square about the beam model's virtual source, (V / (V - l))^2: V its distance to the focus
           (geometry.VIRTUAL_DISTANCE), l the point's distance from the focus along the beam axis towards the source
           (Hur et al. 2021, eq. 4); 1 at the focus
    ATT    exp(-mu0 (depth - calibration depth) - (mu_i - mu0) z): depth along the ray from the source to the point,
           from where it enters the head; z the point's distance from the focus along the beam axis, away from the
           source positive; mu0 = geometry.MU_WATER, mu_i the beam's own coefficient (geometry.BEAM_MU); 1 at the focus
           in the calibration phantom (Chagas Saraiva et al. 2020, eq. 8)
    P_c    single-beam profile of the collimator (profiles.py), at the distance r from the beam axis scaled to the
           focal plane; for a profile with a depth table also at s, the distance from the focus along the beam (away
           from the source positive): the off-axis dose changes along the beam (P_c(r, 0) = P_c(r), P_c(0, s) = 1);
           with the table's cos1 / cos2 also at phi, the angle about the beam axis from the direction of increasing
           latitude (profiles.latitudeAxis): P_c(r, s) (1 + a1 cos phi + a2 cos 2 phi), the beam's cross-section;
           with the table's size table also times exp F(r, s; R): the tables are those of the 80 mm sphere about the
           focus, and a larger head scatters more into the point (sizeRadius: R the radius of the sphere about the
           focus in which the point would have the same mean distance to the surface; F from the beams in spheres of
           80-160 mm, linear in R between them)

Sources, the skull and the gamma-angle turn are set up in the Leksell frame; `frameRotation` (the rotation part of
the Leksell -> grid affine) carries the source directions into the frame of the points.  This is the CPU form; the
GPU runs the same loop in one shader (wgpuEngine), with the beams from beamList.  `fast`: the same loop in single
precision with the skull entry on a 2 mm grid (FAST_ENTRY_GRID_MM), 1.3 to 2 times faster (by the computer), within 0.01 % of the
double-precision result.
"""
import numpy as np

from . import geometry, profiles

GAMMA_SIGN = -1.0      # sense of the gamma-angle turn about the Leksell x axis


# forms of a profile (masks of its parts) summed in one pass over the beams (wgpuEngine.Engine.shotDose(forms=)):
FORM_FULL = 7                 # every part the profile has
FORM_NO_SIZE = 3              # the depth table and the cross-section, no size table (physicsTps inside its cubes)
FORM_FOCAL = 0                # the focal-plane profile alone, P(r) (physicsTps outside its cubes)
FORM_BUILDUP = 8              # added to a form: each beam times the build-up below the skin (BUILDUP_MM / BUILDUP_F)


def gammaRotation(gammaDeg):
    """Rotation of the source cone for a shot at gamma angle `gammaDeg` (70, 90 or 110 degrees): the head is pitched
    about the Leksell x axis by gamma - 90."""
    a = np.radians(GAMMA_SIGN * (float(gammaDeg) - 90.0))
    c, s = np.cos(a), np.sin(a)
    return np.array([[1.0, 0.0, 0.0], [0.0, c, -s], [0.0, s, c]])


def shotRotation(gammaDeg, frameRotation=None):
    """The rotation that turns a shot's source directions: the gamma angle (none at 90 degrees), then the frame's."""
    rotation = gammaRotation(gammaDeg) if gammaDeg is not None and abs(float(gammaDeg) - 90.0) > 1e-9 else np.eye(3)
    if frameRotation is not None:
        rotation = np.asarray(frameRotation, float) @ rotation
    return rotation


def openSectors(sectors, gammaDeg=90.0, frameRotation=None, only=None):
    """The open sectors of a shot, by collimator (4, 8, 16) and then by sector: yields (collimator, U, D, output
    factors, V, M, E1) of the sector's sources, U the source directions turned by the gamma angle and `frameRotation`,
    D the source-to-focus distances, V those of the inverse square, M the beams' attenuation coefficients on the axial
    distance, E1 the directions of increasing latitude across the beams (profiles.latitudeAxis, the machine's z turned
    like the sources); `only`: one sector (the machine's number, 1-8)."""
    rotation = shotRotation(gammaDeg, frameRotation)
    for c in sorted({int(s) for s in sectors if int(s)}, key=geometry.COLLIMATORS.index):
        src = geometry.sources(c)
        directions = src['direction'] @ rotation.T
        across = profiles.latitudeAxis(directions, rotation[:, 2])
        for sec in geometry.SECTOR_ORDER:
            if int(sectors[sec - 1]) != c or (only is not None and sec != only):
                continue
            sel = src['sector'] == sec
            yield (c, directions[sel], src['distance'][sel], src['outputFactor'][sel], src['virtualDistance'][sel], src['mu'][sel],
                   across[sel])


# The build-up below the skin: the dose at a depth along the ray over the equilibrium dose there, 1 beyond 5 mm.
# Rogers & Bielajew 1985 (Med Phys 12:738), Table I, 1.25 MeV, broad parallel beam on ICRU tissue: each bin's value (to
# the curve's peak) at the bin's centre, times exp(-0.005/mm (5 mm - depth)) to the equilibrium dose at the same depth.
BUILDUP_MM = np.array([0.0, 0.08, 0.25, 0.6, 1.0, 1.4, 1.8, 2.2, 2.6, 3.0, 3.4, 3.8, 4.6, 5.0])
BUILDUP_F = np.array([0.059, 0.141, 0.217, 0.374, 0.529, 0.657, 0.760, 0.851, 0.914, 0.944, 0.960, 0.984, 0.992, 1.0])


# The skin table of a profile with the build-up (physicsTmr10): the build-up above holds for a beam meeting the skin
# square; a head's skin meets most beams at an angle, and the collimators' electrons add dose in the outer millimetres.
# Monte Carlo (Geant4 11.4, the same sources and collimators, with the electrons of the phase space) over physicsTmr10 for a
# 16 mm shot 40 mm off the centre of an 80 mm water sphere, per 0.25 mm of depth under the surface (along the radius
# from the head's centre), smoothed over three bins, relative to 5-10 mm; 1 from 3.5 mm on.  Tested on the head of
# VS-SEG-034 (TCIA; Monte Carlo there too): within 1 % from 0.5 mm deep, 8-12 % low above it.
SKIN_MM = np.arange(0.0, 3.5001, 0.25)
SKIN_TABLE = np.array([1.114, 1.125, 1.125, 1.104, 1.091, 1.068, 1.055, 1.044, 1.039, 1.027, 1.022, 1.014, 1.015, 1.009])


def skinFactor(skull, points, dtype):
    """The skin table's factor at each point (SKIN_TABLE on its depth under the surface, skinDepth), in `dtype`: what a
    profile with the build-up multiplies its dose by, on every path (CPU, GPU, a run's pieces)."""
    return np.asarray(depthTable(skinDepth(skull, points), SKIN_MM, SKIN_TABLE, len(points)), dtype)


def skinDepth(skull, points):
    """The depth of each point under the head's surface along the radius from its centre (mm; negative outside), or
    None for a head without radii."""
    if not hasattr(skull, 'radius') or not hasattr(skull, 'centre'):
        return None
    v = np.asarray(points, float) - np.asarray(skull.centre, float); d = np.sqrt((v * v).sum(axis=1))
    return skull.radius(v / np.maximum(d, 1e-9)[:, None]) - d


def depthTable(depth, edges, table, n=None):
    """A table per bin of `edges` (mm) read at each depth; 1 outside the bins (deeper, or outside the head); depth None
    (a head without radii): n ones."""
    if depth is None:
        return np.ones(n)
    k = np.clip(np.floor(depth / (edges[1] - edges[0])).astype(int), 0, len(table) - 1)
    return np.where((depth >= 0) & (depth < edges[-1]), table[k], 1.0)


def buildupWgsl(indent=12):
    """The table as WGSL: bf from bd (the depth clamped to 0..5 mm), piecewise linear between the knots."""
    pad = ' ' * indent; out = []
    for k in range(len(BUILDUP_MM) - 1):
        d0, d1, f0, f1 = BUILDUP_MM[k], BUILDUP_MM[k + 1], BUILDUP_F[k], BUILDUP_F[k + 1]
        out.append(f'{pad}{"if" if k == 0 else "else if"} (bd < {d1:.4f}) {{ bf = {f0:.4f} + ({f1:.4f} - {f0:.4f}) * (bd - {d0:.4f}) / {d1 - d0:.4f}; }}')
    return '\n'.join(out)
FAST_ENTRY_GRID_MM = 2.0                      # skull entry grid of the fast CPU mode (the reference mode: 1 mm)


def beams(points, iso, sectors, calibration, skull, frameRotation=None, gammaDeg=90.0, only=None, fast=False,
          downstream=False, buildup=False, azimuth=False, split=False):
    """Every open beam of a shot: yields (weight, r, collimator), weight = Dc ISL ATT in Gy/min per unit profile and r
    the off-axis distance at the focal plane (float32); with `downstream`, (weight, r, s, collimator), s the distance
    from the focus along the beam, away from the source positive (float32; a depth-table profile's P(r, s)); with
    `azimuth` too, (weight, r, s, cos phi, collimator), phi the point's angle about the beam axis from the direction of
    increasing latitude (float32, 0 on the axis; a profile's cos1 / cos2).  `sectors`: 8 collimators (4, 8, 16, or 0 for blocked);
    `calibration`: dose rate at the focus in the calibration condition (Gy/min) on the treatment date; `only`: one
    sector (the machine's number, 1-8); `fast`: single precision, the skull entry on a coarser grid; `split` (with
    `downstream` and `azimuth`): the build-up factor apart, (weight, build-up factor or None, r, s, cos phi, collimator),
    weight without it (the forms of one pass, shotDoseForms)."""
    dt = np.float32 if fast else np.float64
    pts = np.asarray(points, dt)
    iso = np.asarray(iso, float)
    denominator = geometry.outputFactorSum()
    mu0 = dt(geometry.MU_WATER)
    for c, U, D, factors, V, M, E1 in openSectors(sectors, gammaDeg, frameRotation, only):
        Sall = (iso + D[:, None] * U).astype(dt)
        B = (-U).astype(dt)
        E1 = E1.astype(dt)
        for j, (sfd, of, vsd, mu) in enumerate(zip(D, factors, V, M, strict=True)):
            S, b = Sall[j], B[j]
            sfd, vsd = dt(sfd), dt(vsd)
            w = pts - S
            t = w @ b
            perp = w - t[:, None] * b[None, :]
            tt = np.maximum(t, dt(1e-6))
            off = np.sqrt((perp * perp).sum(axis=1))
            r = off * (sfd / tt)
            dist = np.sqrt((w * w).sum(axis=1))                  # source to point, along the ray
            isl = (vsd / np.maximum(t + (vsd - sfd), dt(1e-6))) ** 2       # l = sfd - t
            depth = np.clip(dist - entryDistance(skull, S, pts, fast), 0.0, None)
            att = np.exp(-mu0 * (depth - dt(geometry.CALIBRATION_DEPTH)) - (dt(mu) - mu0) * (t - sfd))
            weight = dt(calibration * of / denominator) * isl * att
            bf = None
            if buildup:
                bf = np.interp(depth, BUILDUP_MM, BUILDUP_F).astype(dt)
                if not split:
                    weight = weight * bf
            if split:
                cosPhi = (perp @ E1[j]) / np.maximum(off, dt(1e-12))
                yield weight, bf, r.astype(np.float32), (t - sfd).astype(np.float32), cosPhi.astype(np.float32), c
            elif downstream and azimuth:
                cosPhi = (perp @ E1[j]) / np.maximum(off, dt(1e-12))        # 0 on the axis (perp = 0)
                yield weight, r.astype(np.float32), (t - sfd).astype(np.float32), cosPhi.astype(np.float32), c
            elif downstream:
                yield weight, r.astype(np.float32), (t - sfd).astype(np.float32), c
            else:
                yield weight, r.astype(np.float32), c


def entryDistance(skull, source, points, fast=False):
    """Where each ray from `source` enters the head; in the fast mode on the coarser grid of a surface that has one
    (a closed-form surface has none), in single precision."""
    if not fast:
        return skull.entryDistance(source, points)
    import inspect
    kw = {'gridMm': FAST_ENTRY_GRID_MM} if 'gridMm' in inspect.signature(skull.entryDistance).parameters else {}
    return skull.entryDistance(np.asarray(source, float), points, **kw).astype(np.float32)


def beamList(iso, sectors, calibration, gammaDeg=90.0, frameRotation=None, across=False):
    """The open beams of a shot as arrays, in the order beams() takes them: source positions S (m, 3), beam directions
    B = -U (m, 3), source-to-focus distances (m), the constant part of the weight Dc (m), the collimators (m), the
    distances of the inverse square (m) and the beams' attenuation coefficients on the axial distance (m); with
    `across`, also the directions of increasing latitude across the beams (m, 3).  For an engine that runs the whole
    beam loop itself (wgpuEngine)."""
    iso = np.asarray(iso, float)
    denominator = geometry.outputFactorSum()
    S, B, D, W, C, V, M, E = [], [], [], [], [], [], [], []
    for c, U, Dk, factors, Vk, Mk, E1 in openSectors(sectors, gammaDeg, frameRotation):
        S.append(iso + Dk[:, None] * U); B.append(-U); D.append(Dk); V.append(Vk); M.append(Mk); E.append(E1)
        W.append([float(calibration * of / denominator) for of in factors]); C.append(np.full(len(Dk), c))
    if not S:
        out = (np.zeros((0, 3)), np.zeros((0, 3)), np.zeros(0), np.zeros(0), np.zeros(0, int), np.zeros(0), np.zeros(0))
        return out + (np.zeros((0, 3)),) if across else out
    out = (np.concatenate(S), np.concatenate(B), np.concatenate(D), np.concatenate(W), np.concatenate(C), np.concatenate(V),
           np.concatenate(M))
    return out + (np.concatenate(E),) if across else out


SIZE_GRID_MM = 5.0                    # mm: the grid of the head's mean distance to its surface (sizeRadius)
SIZE_DIRECTIONS = 26                  # directions of that mean (Fibonacci sphere)
SIZE_STEP_MM = 4.0                    # mm: the march out to the surface, then halved 6 times


def _fibonacci(n):
    k = np.arange(n) + 0.5
    th = np.arccos(1 - 2 * k / n); fi = np.pi * (1 + 5 ** 0.5) * k
    return np.stack([np.sin(th) * np.cos(fi), np.sin(th) * np.sin(fi), np.cos(th)], 1)


SURFACE_REACH_MM = 300.0     # the farthest a head's surface is looked for from a point inside it
SIZE_FIELD_HALF_MM = 130.0   # the mean-distance field of a head: a cube of this half-width about its centre
REQ_RADII_MM = (60.0, 400.0)   # the sphere radii R(d, L) is searched between
REQ_D_MM, REQ_L_MM = 300, 400  # R(d, L) tabulated on d 0-300 mm and L 0-400 mm in 1 mm steps


def _toSurface(skull, P, dirs, reach=SURFACE_REACH_MM):
    """Distance from each point (inside) to the head's surface along each direction: (n, len(dirs)), by marching
    SIZE_STEP_MM until outside, then halving the last step."""
    out = np.zeros((len(P), len(dirs)))
    for k, d in enumerate(dirs):
        lo = np.zeros(len(P)); hi = np.full(len(P), np.nan); t = 0.0
        todo = np.ones(len(P), bool)
        while todo.any() and t < reach:
            t += SIZE_STEP_MM
            ins = np.asarray(skull.inside(P[todo] + t * d), bool)
            idx = np.flatnonzero(todo)
            hi[idx[~ins]] = t; lo[idx[ins]] = t
            todo[idx[~ins]] = False
        hi[todo] = reach; lo = hi - SIZE_STEP_MM                 # every point has its step now
        for _ in range(6):
            mid = 0.5 * (lo + hi)
            ins = np.asarray(skull.inside(P + mid[:, None] * d), bool)
            lo = np.where(ins, mid, lo); hi = np.where(ins, hi, mid)
        out[:, k] = 0.5 * (lo + hi)
    return out


def _meanDistField(skull):
    """The head's mean distance to its surface (SIZE_DIRECTIONS directions) on a SIZE_GRID_MM grid over the head:
    (origin, step, L[x, y, z]), kept on the skull object."""
    got = getattr(skull, '_bedmapMeanDist', None)
    if got is not None:
        return got
    c = np.asarray(skull.centre, float)
    g = np.arange(-SIZE_FIELD_HALF_MM, SIZE_FIELD_HALF_MM + 1e-9, SIZE_GRID_MM)
    X, Y, Z = np.meshgrid(g + c[0], g + c[1], g + c[2], indexing='ij')
    P = np.stack([X.ravel(), Y.ravel(), Z.ravel()], 1)
    ins = np.asarray(skull.inside(P), bool)
    L = np.zeros(len(P))
    L[ins] = _toSurface(skull, P[ins], _fibonacci(SIZE_DIRECTIONS)).mean(1)
    L = L.reshape(X.shape)
    if (~ins).any() and ins.any():                       # outside the head: the nearest node inside (no zeros to blend in)
        from scipy.ndimage import distance_transform_edt
        _, ind = distance_transform_edt(~ins.reshape(X.shape), return_indices=True)
        L = L[tuple(ind)]
    got = (c - SIZE_FIELD_HALF_MM, SIZE_GRID_MM, L)
    try:
        skull._bedmapMeanDist = got
    except AttributeError:
        pass
    return got


def _sphereMeanDist(d, R, dirs):
    """Mean distance to the surface of a sphere of radius R from points at distance d from its centre (arrays)."""
    b = d[:, None] * dirs[None, :, 2]
    return (-b + np.sqrt(np.maximum(b * b - (d * d - R * R)[:, None], 0.0))).mean(1)


_REQ = {}


def _reqTable():
    """R(d, L): the radius of the sphere in which a point at distance d from its centre has the mean distance L to the
    surface (bisection on 60-400 mm), on d 0-300 mm and L 0-400 mm in 1 mm steps; made once."""
    if 'table' not in _REQ:
        dirs = _fibonacci(SIZE_DIRECTIONS)
        D, Lg = np.meshgrid(np.arange(0.0, REQ_D_MM + 1.0), np.arange(0.0, REQ_L_MM + 1.0), indexing='ij')
        d, Lh = D.ravel(), Lg.ravel()
        lo = np.full(len(d), REQ_RADII_MM[0]); hi = np.full(len(d), REQ_RADII_MM[1])
        for _ in range(24):
            mid = 0.5 * (lo + hi)
            big = _sphereMeanDist(d, mid, dirs) > Lh
            hi = np.where(big, mid, hi); lo = np.where(big, lo, mid)
        _REQ['table'] = (0.5 * (lo + hi)).reshape(D.shape)
    return _REQ['table']


def sizeRadius(skull, iso, points):
    """Per point the radius R of the sphere about the focus `iso` in which the point would have the same mean distance
    to the surface as in this head: the head's mean distance read from its grid (_meanDistField, trilinear), R from
    the table R(d, L) (_reqTable, bilinear): the size table's argument (profiles.sizeFactor)."""
    from scipy.ndimage import map_coordinates
    o, step, L = _meanDistField(skull)
    P = np.asarray(points, float)
    Lh = map_coordinates(L, [(P[:, a] - o[a]) / step for a in range(3)], order=1, mode='nearest')
    d = np.linalg.norm(P - np.asarray(iso, float), axis=1)
    return map_coordinates(_reqTable(), [d, Lh], order=1, mode='nearest')


def hasSize(profile):
    """True when the profile's tables carry the head's size (a size table)."""
    try:
        return any(getattr(profile[c], 'size', None) is not None for c in geometry.COLLIMATORS)
    except (KeyError, TypeError):
        return False


def sectorBeams(points, iso, sectors, sector, calibration, skull, profile, gammaDeg=90.0, fast=False):
    """The beams of one sector one by one, (nSources, n) float64 in the order shotDose adds them: a shot split by
    sector over processes is added up in the same order, so to the same bits."""
    req = sizeRadius(skull, iso, points) if hasSize(profile) else None
    rows = [weight * profileAt(profile, c, r, s, cosPhi, req)
            for weight, r, s, cosPhi, c in beams(points, iso, sectors, calibration, skull, None, gammaDeg, sector, fast, True,
                                                 getattr(profile, 'buildup', False), True)]
    return np.stack(rows) if rows else np.zeros((0, len(points)))


def shotDose(points, iso, sectors, calibration, skull, profile, minutes=1.0, frameRotation=None, gammaDeg=90.0, fast=False):
    """Dose of one shot (Gy) at every point, split by collimator: array (3, n) over 4, 8 and 16 mm."""
    if getattr(profile, 'engine', None) == 'pks':                     # PKS: every beam on the head's density (float32)
        from . import pks
        return pks.shotDose(points, iso, sectors, calibration, pks.densityFor(skull), frameRotation, gammaDeg,
                            getattr(profile, 'pksOutputFactors', 'own')) * np.float32(minutes)
    parts = np.zeros((3, len(points)), np.float32 if fast else np.float64)
    req = sizeRadius(skull, iso, points) if hasSize(profile) else None
    for weight, r, s, cosPhi, c in beams(points, iso, sectors, calibration, skull, frameRotation, gammaDeg, fast=fast,
                                         downstream=True, buildup=getattr(profile, 'buildup', False), azimuth=True):
        parts[geometry.COLLIMATORS.index(c)] += weight * profileAt(profile, c, r, s, cosPhi, req)
    if getattr(profile, 'buildup', False):                       # the skin table (SKIN_TABLE) with the build-up
        parts *= skinFactor(skull, points, parts.dtype)[None, :]
    return parts * minutes


def _formBeams(points, iso, sectors, calibration, skull, forms, frameRotation, gammaDeg, only, fast):
    """The beams once, each form's rows: yields (form index, collimator, rows), each row as shotDose / sectorBeams of that
    profile alone computes it (the same weight, build-up factor and profile value, multiplied in the same order)."""
    reqs = [sizeRadius(skull, iso, points) if hasSize(p) else None for p in forms]
    bu = [bool(getattr(p, 'buildup', False)) for p in forms]
    for weight, bf, r, s, cosPhi, c in beams(points, iso, sectors, calibration, skull, frameRotation, gammaDeg, only, fast, True,
                                             any(bu), True, split=True):
        for f, p in enumerate(forms):
            w = weight * bf if bu[f] else weight
            yield f, c, w * profileAt(p, c, r, s, cosPhi, reqs[f])


def shotDoseForms(points, iso, sectors, calibration, skull, forms, minutes=1.0, frameRotation=None, gammaDeg=90.0, fast=False):
    """shotDose of several ray profiles in one pass over the beams, (len(forms), 3, n): each form the bits shotDose gives
    for that profile alone (on the CPU; the GPU's forms are wgpuEngine's): the TPS imitation riding on the profile it is a
    form of (planrun.alongsideTps), and by itself in the same pass shape (planrun.ownPass)."""
    parts = np.zeros((len(forms), 3, len(points)), np.float32 if fast else np.float64)
    for f, c, row in _formBeams(points, iso, sectors, calibration, skull, forms, frameRotation, gammaDeg, None, fast):
        parts[f, geometry.COLLIMATORS.index(c)] += row
    for f, p in enumerate(forms):
        if getattr(p, 'buildup', False):
            parts[f] *= skinFactor(skull, points, parts.dtype)[None, :]
    return parts * minutes


def sectorBeamsForms(points, iso, sectors, sector, calibration, skull, forms, gammaDeg=90.0, fast=False):
    """sectorBeams of several profiles in one pass, (len(forms), nSources, n)."""
    rows = [[] for _ in forms]
    for f, c, row in _formBeams(points, iso, sectors, calibration, skull, forms, None, gammaDeg, sector, fast):
        rows[f].append(row)
    return np.stack([np.stack(x) if x else np.zeros((0, len(points))) for x in rows])


def profileAt(profile, c, r, s, cosPhi=None, req=None):
    """P(r), P(r, s) for a profile with a depth table (profiles.TableProfile), P(r, s, phi) for one with cos1 / cos2;
    with a size table and `req` (sizeRadius) also times its factor (profiles.sizeFactor)."""
    p = profile[c]
    if getattr(p, 'depth', None) is None:
        return p(r)
    v = p(r, s, cosPhi) if getattr(p, 'aniso', None) is not None else p(r, s)
    if req is not None and getattr(p, 'size', None) is not None:
        v = v * profiles.sizeFactor(p.depth, p.size, r, s, req).astype(v.dtype)
    return v


def focusDoseRate(iso, sectors, calibration, skull, profile, frameRotation=None, gammaDeg=90.0):
    """Dose rate at the shot's own focus (Gy/min): comparable with the RTPLAN DoseRateSet and the protocol."""
    p = np.asarray(iso, float).reshape(1, 3)
    return float(shotDose(p, iso, sectors, calibration, skull, profile, 1.0, frameRotation, gammaDeg).sum())
