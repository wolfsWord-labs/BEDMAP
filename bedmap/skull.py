# Copyright (C) 2026 Alperen Sözer
# SPDX-License-Identifier: AGPL-3.0-or-later
# Free software under the GNU Affero General Public License, version 3 or later (LICENSE); commercial licence: COMMERCIAL.md.
"""Head surfaces for the beam-entry distance.

Every surface answers one question for the dose engine: entryDistance(source, points), the distance from a source
along each ray to the point where the ray enters the head (or the point's own distance when the ray reaches it
without entering).  The attenuation depth is the rest of the way.

  SphereCylinder   the skull from equal skull-scaling-instrument (SSI) radii: a sphere of that radius about the
                   frame centre (100, 100, 100), continued below the lowest measurement ring as a vertical cylinder
                   down to a flat bottom at z = BOTTOM_Z
  RadialSurface    a star-shaped surface r(theta, phi) about a centre inside the head, on a 1 degree grid: built
                   from the contours of the exported *Skull structure, or from unequal SSI radii (SsiModel)

SSI geometry: a vertex point and 23 points on four rings of 8 columns 45 degrees apart (Zhang P et al., J Appl Clin Med
Phys 2000;1(4):158, Table II), at the polar angles from the vertex of RING_POLAR_DEG (rings C
and D as Zhang's table; rings A and B, which the table gives as 37.5 and 63.8 degrees for an earlier helmet, measured
on the TPS's own exported heads, where its surface passes through the measured radii).  The cells of that grid that
were not measured are first completed from the measured cells beside them (completeGrid); through the grid a surface
spline: along each ring the periodic cubic spline of its points' Cartesian coordinates, between
the vertex and the rings a natural cubic spline of the radius over the polar angle.  Below the lowest ring (D) the head keeps the ring D
radius about the frame centre down to WALL_FROM_DEG and continues from there as a vertical wall, at each azimuth at
the horizontal distance it has reached; so where the wall starts and how wide it is follow the measured D radii (round
for a few mm below the ring D points, then vertical).  The wall ends in a
flat bottom at z = BOTTOM_Z, as the sphere and cylinder do.

All coordinates are millimetres.  The CPU engine solves the entry distance of a beam on a 1 mm transverse grid and
interpolates it to the points (RadialSurface.entryDistance); the GPU (wgpuEngine) does the same on a grid of its own
for many points (the same 64 samples and a bisection in single precision, 20 steps; the CPU's grid rays take 24 in
double).  Both solve a point's own ray where the entry changes by more than ENTRY_MAX_CHANGE_MM between the four nodes
around it (a ray grazing the head, a step of the surface) or some of them miss the head, so both follow every ray.
"""

import numpy as np

FRAME_CENTRE = np.array([100.0, 100.0, 100.0])
ALIGNED = np.diag([1.0, -1.0, -1.0])           # Leksell x, y, z along DICOM x, -y, -z: a frame upright in a head-first supine scan
RING_POLAR_DEG = {1: 34.9, 2: 64.8, 3: 90.0, 4: 107.6}     # polar angle from the vertex: C, D Zhang 2000 Table II; A, B
                                                           # measured on the TPS's exported heads (the table: 37.5, 63.8)
WALL_FROM_DEG = 109.7      # polar angle where the head below ring D turns into the vertical wall (TPS's exported heads)
LOWEST_RING_DEG = WALL_FROM_DEG - 90.0                     # the sphere and cylinder's seam, 19.7 degrees below the equator
ENTRY_MAX_CHANGE_MM = 1.0              # mm: an entry interpolated between four node rays only where they agree within this
ENTRY_GRID_MM = 1.0                    # mm: the node rays' spacing in the focal plane (the GPU's entry maps: the same)
ENTRY_SAMPLES = 64                     # an entry search: samples along the chord (then bisection; CPU 24 steps, GPU 20)
                                       # (linear there to about 0.005 mm at 1 mm); else the point's own ray (CPU and GPU)
ENTRY_MEMO_POINTS = 16         # entryDistance keeps its answer for at most this many points (the foci of step 3)
SEAM_MM = 0.01               # sphere and cylinder overlap this much at the seam, so no ray falls between them
BOTTOM_Z = 210.0             # Leksell z (mm) of the flat bottom of the heads made from SSI radii: their wall below ring D
                             # ends 110 mm below the frame centre (planrun.FAR_BOX)


class SphereCylinder:
    """Equal SSI radii R: the sphere of radius R about the frame centre down to WALL_FROM_DEG from the vertex (past
    the ring D points), below it the vertical cylinder, radius R sin(WALL_FROM_DEG).  Leksell frame (+z inferior)."""

    def __init__(self, radius, lowestRingDeg=LOWEST_RING_DEG):
        self.R = float(radius)
        a = np.radians(lowestRingDeg)
        self.rCylinder = self.R * np.cos(a)
        self.zSeam = FRAME_CENTRE[2] + self.R * np.sin(a)
        self.centre = FRAME_CENTRE.copy()

    def radius(self, directions):
        """The head's radius from the centre along unit directions (n, 3) (the skin depth, dose.skinDepth): R above the
        seam, the cylinder's below it, the flat bottom at BOTTOM_Z."""
        d = np.asarray(directions, float)
        onSphere = self.R * d[:, 2] <= self.zSeam - self.centre[2]          # +z is inferior
        wall = self.rCylinder / np.maximum(np.hypot(d[:, 0], d[:, 1]), 1e-9)
        bottom = np.where(d[:, 2] > 1e-9, (BOTTOM_Z - self.centre[2]) / np.maximum(d[:, 2], 1e-9), np.inf)
        return np.where(onSphere, self.R, np.minimum(wall, bottom))

    def inside(self, points):
        """Leksell points inside the head: within the sphere above the seam, within the cylinder below it down to the
        flat bottom at BOTTOM_Z."""
        p = np.asarray(points, float) - self.centre
        below = p[:, 2] > self.zSeam - self.centre[2]                        # +z is inferior
        cyl = (np.hypot(p[:, 0], p[:, 1]) <= self.rCylinder) & (p[:, 2] <= BOTTOM_Z - self.centre[2])
        return np.where(below, cyl, np.linalg.norm(p, axis=1) <= self.R)

    def entryDistance(self, source, points):
        """Closed form: the first root on the sphere above the seam, else on the cylinder below it."""
        S = np.asarray(source, float); pts = np.asarray(points, float)
        w = pts - S
        t = np.sqrt((w * w).sum(axis=1))
        b = w / np.maximum(t, 1e-9)[:, None]
        sc = S - self.centre                                            # sphere, first root, above the seam
        bq = 2.0 * (b @ sc); cq = float(sc @ sc - self.R ** 2)
        disc = bq * bq - 4.0 * cq
        tSphere = np.where(disc > 0, (-bq - np.sqrt(np.maximum(disc, 0))) / 2.0, np.inf)
        tSphere = np.where(float(S[2]) + tSphere * b[:, 2] <= self.zSeam + SEAM_MM, tSphere, np.inf)
        a2 = b[:, 0] ** 2 + b[:, 1] ** 2                                 # cylinder about the frame z axis, below the seam
        sx, sy = float(S[0] - FRAME_CENTRE[0]), float(S[1] - FRAME_CENTRE[1])
        bq2 = 2.0 * (b[:, 0] * sx + b[:, 1] * sy); cq2 = sx * sx + sy * sy - self.rCylinder ** 2
        d2 = bq2 * bq2 - 4.0 * a2 * cq2
        tCyl = np.where((d2 > 0) & (a2 > 1e-12), (-bq2 - np.sqrt(np.maximum(d2, 0))) / (2.0 * np.maximum(a2, 1e-12)), np.inf)
        tCyl = np.where(float(S[2]) + tCyl * b[:, 2] >= self.zSeam - SEAM_MM, tCyl, np.inf)
        te = np.minimum(tSphere, tCyl)
        return np.minimum(np.where(np.isfinite(te), te, t), t)


CONTOUR_STEP_MM = 0.5        # the head contours' edges are sampled this finely before they make the radial grid


def headModelKey():
    """The rules the head surfaces are built by, for the keys of saved results (planrun.shotKey): a saved shot of a
    head built by other rules is not reused."""
    return (f'contours sampled {CONTOUR_STEP_MM} mm; SSI rings {sorted(RING_POLAR_DEG.items())}, wall from {WALL_FROM_DEG}, '
            f'grid completed, ring and polar cubic splines')


def densifyContour(contour, step=CONTOUR_STEP_MM):
    """The points of a closed polygon (n, 3) with its edges sampled every `step` mm or finer (the vertices kept)."""
    c = np.asarray(contour, float)
    nxt = np.roll(c, -1, axis=0)
    n = np.maximum(1, np.ceil(np.linalg.norm(nxt - c, axis=1) / step).astype(int))
    f = np.concatenate([np.arange(k) / k for k in n])
    i = np.repeat(np.arange(len(c)), n)
    return c[i] + (nxt[i] - c[i]) * f[:, None]


class RadialSurface:
    """r(theta, phi) on a regular grid about `centre`: theta polar angle from +z (0-180), phi azimuth (-180-180)."""

    def __init__(self, thetaDeg, phiDeg, radius, centre, clippedTopDeg=None, clippedBottomDeg=None):
        self.theta = np.asarray(thetaDeg, float)
        self.phi = np.asarray(phiDeg, float)
        self.r = np.asarray(radius, float)
        self.centre = np.asarray(centre, float)
        self.clippedTopDeg, self.clippedBottomDeg = clippedTopDeg, clippedBottomDeg

    @classmethod
    def fromContours(cls, contours, centre=None, stepDeg=1.0, smooth=1):
        """From closed planar contours (list of (n, 3) arrays).  Each contour's edges are sampled every
        CONTOUR_STEP_MM first (an exported contour has a point every 3-4 mm, a few degrees of azimuth, so most 1-degree
        cells of a plane got no point and were filled from other heights, leaving column-wise streaks).
        Cells without contour points are filled along theta, then along phi; rows above and below the contoured range
        are closed by a fitted ellipsoid."""
        contours = [densifyContour(c) for c in contours]
        pts = np.concatenate([np.asarray(c, float) for c in contours])
        centre = np.asarray(pts.mean(axis=0) if centre is None else centre, float)
        d = pts - centre
        rho = np.linalg.norm(d, axis=1)
        th = np.degrees(np.arccos(np.clip(d[:, 2] / np.maximum(rho, 1e-9), -1, 1)))
        ph = np.degrees(np.arctan2(d[:, 1], d[:, 0]))
        nT, nP = int(round(180 / stepDeg)) + 1, int(round(360 / stepDeg))
        theta = np.linspace(0, 180, nT)
        phi = -180 + stepDeg * np.arange(nP)
        it = np.clip(np.round(th / stepDeg).astype(int), 0, nT - 1)
        ip = np.round((ph + 180) / stepDeg).astype(int) % nP
        acc = np.zeros((nT, nP)); cnt = np.zeros((nT, nP))
        np.add.at(acc, (it, ip), rho); np.add.at(cnt, (it, ip), 1)
        r = np.full((nT, nP), np.nan)
        filled = cnt > 0
        r[filled] = acc[filled] / cnt[filled]
        rows = np.where(filled.any(axis=1))[0]
        top, bottom = rows.min(), rows.max()
        for j in range(nP):
            col = r[top:bottom + 1, j]; ok = ~np.isnan(col)
            if ok.sum() >= 2:
                col[~ok] = np.interp(np.where(~ok)[0], np.where(ok)[0], col[ok])
            elif ok.sum() == 1:
                col[:] = col[ok][0]
            r[top:bottom + 1, j] = col
        for i in range(top, bottom + 1):
            row = r[i]; ok = ~np.isnan(row)
            if (~ok).any() and ok.any():
                idx = np.arange(nP)
                row[~ok] = np.interp(idx[~ok], np.r_[idx[ok] - nP, idx[ok], idx[ok] + nP], np.r_[row[ok], row[ok], row[ok]])
        kernel = np.ones(3) / 3.0
        for _ in range(smooth):
            r[top:bottom + 1] = np.apply_along_axis(lambda v: np.convolve(np.r_[v[-1], v, v[0]], kernel, 'valid'), 1, r[top:bottom + 1])
        clippedTop = theta[top] if top > 0 else None
        clippedBottom = theta[bottom] if bottom < nT - 1 else None
        r = cls._closeCaps(r, theta, top, bottom)
        return cls(theta, phi, r, centre, clippedTop, clippedBottom)

    @staticmethod
    def _closeCaps(r, theta, top, bottom):
        """Rows outside [top, bottom]: an ellipsoid of revolution fitted to the 10 outermost covered rows, plus each
        column's offset from it at the last covered row, tapered to zero at the pole."""
        nT, nP = r.shape
        t = np.radians(theta)
        for side in ('top', 'bottom'):
            if (side == 'top' and top == 0) or (side == 'bottom' and bottom == nT - 1):
                continue
            i0, i1 = (top, min(top + 10, bottom)) if side == 'top' else (max(bottom - 10, top), bottom)
            rr = r[i0:i1 + 1, :].ravel(); tt = np.repeat(t[i0:i1 + 1], nP)
            coef, *_ = np.linalg.lstsq(np.c_[np.sin(tt) ** 2, np.cos(tt) ** 2], 1.0 / rr ** 2, rcond=None)
            coef = np.maximum(coef, 1e-6)
            ellipse = lambda tx: 1.0 / np.sqrt(coef[0] * np.sin(tx) ** 2 + coef[1] * np.cos(tx) ** 2)
            if side == 'top':
                edge, rows = top, np.arange(0, top); taper = (theta[rows] / theta[edge])[:, None]
            else:
                edge, rows = bottom, np.arange(bottom + 1, nT); taper = ((180.0 - theta[rows]) / (180.0 - theta[edge]))[:, None]
            offset = (r[edge, :] - ellipse(t[edge]))[None, :]
            r[rows, :] = ellipse(t[rows])[:, None] + taper * offset
        return r

    def radius(self, directions):
        """r in the direction of each unit vector (n, 3), bilinear on the grid."""
        rgrid = self.r
        nT, nP = rgrid.shape
        stepT, stepP = 180.0 / (nT - 1), 360.0 / nP
        th = np.degrees(np.arccos(np.clip(directions[:, 2], -1, 1))) / stepT
        ph = (np.degrees(np.arctan2(directions[:, 1], directions[:, 0])) + 180.0) / stepP
        i0 = np.clip(np.floor(th).astype(int), 0, nT - 2); ft = th - i0
        j0 = np.floor(ph).astype(int) % nP; fp = ph - np.floor(ph); j1 = (j0 + 1) % nP
        return ((1 - ft) * ((1 - fp) * rgrid[i0, j0] + fp * rgrid[i0, j1])
                + ft * ((1 - fp) * rgrid[i0 + 1, j0] + fp * rgrid[i0 + 1, j1]))

    def inside(self, points):
        d = np.asarray(points, float) - self.centre
        rho = np.sqrt((d * d).sum(axis=1))
        return rho <= self.radius(d / np.maximum(rho, 1e-9)[:, None])

    def entryDistance(self, source, points, gridMm=ENTRY_GRID_MM):
        """All rays of one beam start at one source, so the entry distance varies smoothly with the ray's transverse
        position: it is solved exactly on a transverse grid of `gridMm` over the points and interpolated to them, and
        solved on the point's own ray where the four nodes around it disagree by more than ENTRY_MAX_CHANGE_MM or some
        of them miss the head (the GPU engine does the same on its entry maps).  For a few points (the shots' foci, step 3) the answer is
        kept: every profile run of a plan asks it again with the same surface."""
        S = np.asarray(source, float); points = np.asarray(points, float)
        if len(points) <= ENTRY_MEMO_POINTS:
            memo = self.__dict__.setdefault('_entryMemo', {})
            key = (S.tobytes(), points.tobytes(), points.shape, float(gridMm))
            if key not in memo:
                memo[key] = self._entryDistance(S, points, gridMm)
            return memo[key].copy()
        return self._entryDistance(S, points, gridMm)

    def _entryDistance(self, S, points, gridMm):
        w = points - S
        t = np.sqrt((w * w).sum(axis=1))
        centroid = points.mean(axis=0)                       # the grid: the plane through the centroid square to the source
        b0 = centroid - S; t0 = np.linalg.norm(b0); b0 /= t0
        u = np.cross(b0, [0, 0, 1.0])
        if np.linalg.norm(u) < 1e-6:
            u = np.cross(b0, [0, 1.0, 0])
        u /= np.linalg.norm(u); v = np.cross(b0, u)
        along = w @ b0
        scale = t0 / np.maximum(along, 1e-6)                 # rays diverge: project each point to the centroid plane
        pu = (w @ u) * scale; pv = (w @ v) * scale
        umin, umax = float(pu.min()) - gridMm, float(pu.max()) + gridMm
        vmin, vmax = float(pv.min()) - gridMm, float(pv.max()) + gridMm
        nu, nv = int(np.ceil((umax - umin) / gridMm)) + 1, int(np.ceil((vmax - vmin) / gridMm)) + 1
        GU, GV = np.meshgrid(umin + gridMm * np.arange(nu), vmin + gridMm * np.arange(nv), indexing='ij')
        Q = S + t0 * b0 + GU.ravel()[:, None] * u + GV.ravel()[:, None] * v
        dirs = Q - S; dq = np.linalg.norm(dirs, axis=1); dirs /= dq[:, None]
        frac = (self._entryCpu(S, dirs) / dq).reshape(nu, nv)  # the entry on each node ray, as a fraction of its length
        fi = (pu - umin) / gridMm; fj = (pv - vmin) / gridMm
        i0 = np.clip(np.floor(fi).astype(int), 0, nu - 2); j0 = np.clip(np.floor(fj).astype(int), 0, nv - 2)
        di = fi - i0; dj = fj - j0
        four = np.stack([frac[i0, j0], frac[i0 + 1, j0], frac[i0, j0 + 1], frac[i0 + 1, j0 + 1]])
        f = ((1 - di) * (1 - dj) * four[0] + di * (1 - dj) * four[1] + (1 - di) * dj * four[2] + di * dj * four[3])
        entry = f * (t * scale)
        # where the four nodes disagree by more than ENTRY_MAX_CHANGE_MM (a ray grazing the head, a step of the surface)
        # or some of them miss the head: the point's own ray, as the GPU engine
        miss = np.isnan(four)
        span = (np.where(miss, -np.inf, four).max(axis=0) - np.where(miss, np.inf, four).min(axis=0)) * (t * scale)
        own = (miss.any(axis=0) & ~miss.all(axis=0)) | (span > ENTRY_MAX_CHANGE_MM)
        if own.any():
            entry[own] = self._entryCpu(S, w[own] / t[own, None])
        return np.where(np.isnan(entry) | (entry > t), t, entry)

    def _bracket(self, S):
        dSC = float(np.linalg.norm(self.centre - S)); rmax = float(self.r.max())
        return max(dSC - rmax - 5.0, 0.0), dSC + rmax + 5.0


    def _bisect(self, S, dirs, lo, hi, hit, iterations):
        """The entry distance of each ray from S along dirs, refined by bisection between lo (outside) and hi
        (inside); NaN where the ray has no hit."""
        C = self.centre
        for _ in range(iterations):
            mid = 0.5 * (lo + hi)
            dm = S + mid[:, None] * dirs - C; rho = np.sqrt((dm * dm).sum(axis=1))
            outside = rho - self.radius(dm / np.maximum(rho, 1e-9)[:, None]) > 0
            lo = np.where(outside, mid, lo); hi = np.where(outside, hi, mid)
        return np.where(hit, 0.5 * (lo + hi), np.nan)

    def _entryCpu(self, S, dirs, samples=ENTRY_SAMPLES, iterations=24, block=8):
        """First entry along rays from S: `samples` points along the chord through the head bracket the first sign
        change of |P - C| - r, bisection refines it; NaN where the ray misses.  The samples are scanned in blocks of
        `block` from the first one inside the sphere of the largest radius, and a ray stops at its first sample
        inside: the same answer as testing every sample."""
        C = self.centre
        lo0, hi0 = self._bracket(S)
        ts = np.linspace(lo0, hi0, samples)
        n = len(dirs)
        # outside the sphere of the largest radius about the centre every sample is outside: scan only its chord
        rmax = float(self.r.max())
        along = dirs @ (C - S)
        miss2 = float((C - S) @ (C - S)) - along * along                      # squared distance of the ray from C
        half = np.sqrt(np.maximum(rmax * rmax - miss2, 0.0))
        dt = (hi0 - lo0) / (samples - 1)
        kin = np.ceil((along - half - lo0) / dt).astype(int)
        last = np.minimum(np.floor((along + half - lo0) / dt).astype(int), samples - 1)    # the last sample to look at
        k = np.maximum(1, kin)
        first = np.full(n, samples)
        todo = np.flatnonzero((miss2 < rmax * rmax) & (k <= last))
        while len(todo):
            idx = k[todo][:, None] + np.arange(block)[None, :]                   # (rays, block)
            valid = idx <= last[todo][:, None]
            tk = ts[np.minimum(idx, samples - 1)]
            P = S + tk[:, :, None] * dirs[todo][:, None, :]
            d = (P - C).reshape(-1, 3); rho = np.sqrt((d * d).sum(axis=1))
            g = (rho - self.radius(d / np.maximum(rho, 1e-9)[:, None])).reshape(len(todo), block)
            inside = (g < 0) & valid
            found = inside.any(axis=1)
            first[todo[found]] = idx[found, np.argmax(inside[found], axis=1)]
            k[todo] += block
            todo = todo[~found & (k[todo] <= last[todo])]
        hit = first < samples
        f = np.minimum(first, samples - 1)
        return self._bisect(S, dirs, ts[np.maximum(f - 1, 0)], ts[f], hit, iterations)


class SsiModel:
    """The skull from the 24 SSI radii of a plan (the .lgp attributes r00, r10 ... r47: first digit the ring, second
    the column).  radiusAt(polar, azimuth) in the Leksell frame about the frame centre, polar angle from the vertex
    (-z), azimuth from +x towards +y."""

    def __init__(self, radii):
        self.measured = {(int(k[1]), int(k[2])): float(v) for k, v in radii.items()
                         if len(k) == 3 and k[0] == 'r' and k[1:].isdigit()}
        if (0, 0) not in self.measured:
            raise ValueError('no vertex radius r00')
        self.rings = sorted({ring for ring, _ in self.measured if ring > 0})
        self.filled = completeGrid(self.measured, self.rings)
        self.cells = {**self.measured, **self.filled}
        self._ringRadius = {ring: ringCurve({c: r for (g, c), r in self.cells.items() if g == ring}) for ring in self.rings}

    def radiusAt(self, polarDeg, azimuthDeg):
        """Head radius in a direction (degrees), a surface spline through the grid (Zhang et al. 2000): along
        each ring the periodic cubic spline of its points' Cartesian coordinates (ringCurve), between the vertex and
        the rings a natural cubic spline of the radius over the polar angle at that azimuth.  Exact at the grid
        points; below the lowest ring the radius of that ring (surface() adds the wall)."""
        from scipy.interpolate import CubicSpline
        p = np.asarray(polarDeg, float); a = np.asarray(azimuthDeg, float)
        knots = np.array([0.0] + [RING_POLAR_DEG[ring] for ring in self.rings])
        if not hasattr(self, '_basis'):
            self._basis = CubicSpline(knots, np.eye(len(knots)), bc_type='natural', axis=0)
        pc = np.clip(p.ravel(), 0.0, knots[-1])
        aa = np.broadcast_to(a, p.shape).ravel()
        R = np.stack([np.full(aa.shape, self.cells[(0, 0)])] + [self._ringRadius[ring](aa) for ring in self.rings], axis=1)
        return (self._basis(pc) * R).sum(axis=1).reshape(p.shape)

    def surface(self, stepDeg=1.0):
        """A RadialSurface about the frame centre: the interpolated radii down to ring D, the ring D radius on down to
        WALL_FROM_DEG, below it the vertical wall."""
        nT, nP = int(round(180 / stepDeg)) + 1, int(round(360 / stepDeg))
        theta = np.linspace(0, 180, nT)                   # RadialSurface polar angle runs from +z
        phi = -180 + stepDeg * np.arange(nP)
        T, P = np.meshgrid(theta, phi, indexing='ij')
        polar = 180.0 - T                                 # from the vertex (-z)
        lowest = RING_POLAR_DEG[self.rings[-1]]
        wallFrom = WALL_FROM_DEG if self.rings[-1] == 4 else lowest
        r = self.radiusAt(np.minimum(polar, lowest), P)            # below the lowest ring: its radius (round) ...
        rWall = self.radiusAt(np.full(P.shape, lowest), P) * np.sin(np.radians(wallFrom))
        r = np.where(polar > wallFrom, rWall / np.maximum(np.sin(np.radians(polar)), 1e-6), r)   # ... then the wall
        down = -np.cos(np.radians(polar))                 # the +z (inferior) share of the direction
        bottom = np.where(down > 1e-6, (BOTTOM_Z - FRAME_CENTRE[2]) / np.maximum(down, 1e-6), np.inf)
        return RadialSurface(theta, phi, np.minimum(r, bottom), FRAME_CENTRE.copy())


def ringCurve(columns):
    """Radius over the azimuth (degrees) along one ring: the periodic cubic spline of the ring points' Cartesian
    coordinates over their azimuth (columns: {column 0-7: radius}), read back as a radius per
    direction."""
    from scipy.interpolate import CubicSpline
    cols = sorted(columns)
    ang = np.radians(45.0 * np.array(cols + [cols[0] + 8], float))
    r = np.array([columns[c] for c in cols] + [columns[cols[0]]])
    pts = np.column_stack([r * np.cos(ang), r * np.sin(ang)]); pts[-1] = pts[0]
    t = np.linspace(ang[0], ang[-1], 2880, endpoint=False)
    c = CubicSpline(ang, pts, bc_type='periodic', axis=0)(t)
    az = np.degrees(np.arctan2(c[:, 1], c[:, 0])); rr = np.hypot(c[:, 0], c[:, 1]); o = np.argsort(az)
    az, rr = np.r_[az[o] - 360, az[o], az[o] + 360], np.r_[rr[o], rr[o], rr[o]]
    return lambda a: np.interp(((np.asarray(a, float) + 180.0) % 360.0) - 180.0, az, rr)


def completeGrid(measured, rings):
    """The cells of the rings x 8 columns grid that were not measured, completed before the surface is laid
    through them (A 2/4/6/8, B 1/3/5/7, D 3 of the usual 24): the mean of the measured cells above
    and below in the same column (above ring A: the vertex); in the lowest ring, which has no cell below, the mean of
    the cell above and the measured neighbours in the ring.  Not rounded.  With them the
    surface has a point in every column of every ring."""
    out = {}
    for i, ring in enumerate(rings):
        for col in range(8):
            if (ring, col) in measured:
                continue
            up = measured.get((rings[i - 1], col)) if i > 0 else measured.get((0, 0))
            down = measured.get((rings[i + 1], col)) if i + 1 < len(rings) else None
            if up is not None and down is not None:
                value = 0.5 * (up + down)
            else:
                near = [measured.get((ring, (col - 1) % 8)), measured.get((ring, (col + 1) % 8)), up]
                near = [x for x in near if x is not None]
                if not near:
                    continue
                value = float(np.mean(near))
            out[(ring, col)] = float(value)
    return out


def ssiSkull(radii, equalTolMm=0.01):
    """The skull of an SSI plan: SphereCylinder when the radii are equal, else the SsiModel surface.
    Returns (surface, description), both in the Leksell frame."""
    r = np.array([float(v) for k, v in radii.items() if len(k) == 3 and k[0] == 'r' and k[1:].isdigit()])
    if not len(r):
        raise ValueError('no SSI radii in the plan')
    if r.std() < equalTolMm:
        return SphereCylinder(float(r.mean())), f'SSI sphere and cylinder, R {r.mean():.2f} mm'
    model = SsiModel(radii)
    return model.surface(), (f'SSI 24-radius model (Zhang 2000), radii {r.min():.1f}-{r.max():.1f} mm, '
                             f'{len(model.filled)} grid cells completed from the measured cells beside them')


HEAD_CONTOUR_MIN_POINTS = 11      # a head contour of fewer points (a sliver at the vertex or the neck) is left out


def headContours(ds, name='*Skull'):
    """The contours of the head structure of an RTSTRUCT dataset that make its surface (HEAD_CONTOUR_MIN_POINTS or
    more points)."""
    return [c for c in contoursFromRtstruct(ds, name) if len(c) >= HEAD_CONTOUR_MIN_POINTS]


def contoursFromRtstruct(ds, name='*Skull'):
    """The contour polygons of one structure of a pydicom RTSTRUCT dataset."""
    names = {int(r.ROINumber): r.ROIName for r in ds.StructureSetROISequence}
    for rc in ds.ROIContourSequence:
        if names[int(rc.ReferencedROINumber)] == name:
            return [np.array(c.ContourData, float).reshape(-1, 3) for c in rc.get('ContourSequence', [])]
    raise KeyError(name)
