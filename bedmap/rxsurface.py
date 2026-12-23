# Copyright (C) 2026 Alperen Sözer
# SPDX-License-Identifier: AGPL-3.0-or-later
# Free software under the GNU Affero General Public License, version 3 or later (LICENSE); commercial licence: COMMERCIAL.md.
"""The BED on the prescription isodose surface of each target.

A target is prescribed its dose on an isodose surface, but the voxel BED differs over that surface: each point gets its
dose from the shots in other shares and at other times.  For each target with a prescription the surface is where the
dose of the course crosses the prescription along a grid edge (linear between the two voxel centres), within MARGIN_MM
of the target (the whole surface when the plan has no target structure and one prescription).  A surface element dA with unit normal n cuts the edges along axis k dA |n_k| / A_k times (A_k: the cell
face across axis k), so the weight w = 1 / sum_k |n_k| / A_k (n from the dose gradient at the point) makes the points an
area sample of the surface.  At most MAX_POINTS points (an even subsample keeps the weights).  At the points the engine
gives each shot's dose (a shot's dose is not linear between voxels, so it is computed there, not interpolated), and
the voxel BED follows with the delivery order, beam-on times and pauses of the plan's BED.

Per target: the points and the surface area; the voxel BED at the 5th, 50th and 95th percentile of the area and its
spread (P95 - P5) / P50; the area-weighted mean BED against the BED of the mean dose (each shot's area-weighted mean
dose on the surface, with the same times), as a gap in %; and the area-weighted mean dose against the prescription (a
check of the surface, about 0).
"""
import numpy as np
from scipy import ndimage

MARGIN_MM = 5.0
MAX_POINTS = 4000


def weightedPercentiles(v, w, qs):
    """The percentiles qs (0-100) of v weighted by w: the value at least 1 - q / 100 of the weight lies at or above
    (dicomrt.atLeast)."""
    from .dicomrt import atLeast
    return [atLeast(v, w, 1.0 - q / 100.0) for q in qs]


def crossings(D, steps, level):
    """(flat index of the lower voxel, of the upper voxel, t, area weight) of every grid edge where the 3D dose D crosses
    `level`; steps: the voxel spacing along the three array axes (mm)."""
    grad = np.gradient(D, *steps)
    faces = np.array([steps[1] * steps[2], steps[0] * steps[2], steps[0] * steps[1]])
    flat = np.arange(D.size).reshape(D.shape)
    out = []
    for k in range(3):
        a = [slice(None)] * 3; b = [slice(None)] * 3
        a[k] = slice(0, -1); b[k] = slice(1, None)
        d0, d1 = D[tuple(a)], D[tuple(b)]
        cut = (d0 - level) * (d1 - level) < 0
        t = (level - d0[cut]) / (d1[cut] - d0[cut])
        g = np.stack([x[tuple(a)][cut] * (1 - t) + x[tuple(b)][cut] * t for x in grad], -1)
        out.append((flat[tuple(a)][cut], flat[tuple(b)][cut], t, g))
    i0, i1, t, g = (np.concatenate(x) for x in zip(*out))
    norm = np.linalg.norm(g, axis=1); ok = norm > 0
    w = 1.0 / ((np.abs(g[ok]) / norm[ok, None]) / faces).sum(axis=1)
    return i0[ok], i1[ok], t[ok], w


def dilatedByBox(mask, reach):
    """A 3D mask widened by `reach` voxels along each axis (a box of 2 reach + 1 voxels): what
    ndimage.binary_dilation(mask, structure=np.ones(2 reach + 1)) gives, computed in the mask's own box and `reach`
    around it only (a target is a small part of the grid) and axis by axis."""
    out = np.zeros(mask.shape, bool)
    found = np.nonzero(mask)
    if not len(found[0]):
        return out
    box = tuple(slice(max(int(i.min()) - int(r), 0), min(int(i.max()) + int(r) + 1, n)) for i, r, n in zip(found, reach, mask.shape))
    out[box] = ndimage.maximum_filter(mask[box], size=tuple(2 * int(r) + 1 for r in reach), mode='constant', cval=0)
    return out


def surfacePoints(total, shape, steps, inside, rx):
    """(i0, i1, t, w, area) of the prescription surface of one target: the crossings of the dose `total` (flat, over the grid
    of `shape`) at rx within MARGIN_MM of the target's voxels `inside` (flat bool; None: anywhere), as flat indices into the grid, at
    most MAX_POINTS (evenly spaced in the order found, which keeps the weights an area sample); area: the whole
    surface's (mm2), from all its crossings."""
    if inside is None:                               # the voxels about the level: the surface lies between them
        near = ndimage.binary_dilation(np.asarray(total).reshape(shape) >= 0.5 * rx, iterations=2)
    else:
        reach = np.ceil(MARGIN_MM / np.asarray(steps, float)).astype(int)
        near = dilatedByBox(inside.reshape(shape), reach)
    if not near.any():
        return None
    box = tuple(slice(max(int(i.min()) - 1, 0), int(i.max()) + 2) for i in np.nonzero(near))
    D = np.asarray(total).reshape(shape)[box].astype(np.float64)      # the box alone in double precision
    i0, i1, t, w = crossings(D, steps, rx)
    sub = near[box].ravel()
    keep = sub[i0] & sub[i1]
    i0, i1, t, w = i0[keep], i1[keep], t[keep], w[keep]
    area = float(w.sum())
    if len(t) > MAX_POINTS:
        k = np.linspace(0, len(t) - 1, MAX_POINTS).round().astype(int)
        i0, i1, t, w = i0[k], i1[k], t[k], w[k]
    lo = np.array([s.start for s in box]); sshape = D.shape
    toFull = lambda i: np.ravel_multi_index(tuple(np.array(np.unravel_index(i, sshape)) + lo[:, None]), shape)   # noqa: E731
    return toFull(i0), toFull(i1), t, w, area


def summarise(doses, w, area, bedOf, nFx, rx):
    """The row of one target from each shot's dose at its surface points (shots x points, one fraction), their area
    weights w, the surface area (mm2), bedOf(doses) -> the voxel BED of the course (the plan's order, times and
    pauses), the number of fractions and the prescription (Gy, of the course)."""
    doses = np.asarray(doses, np.float64)
    vb = np.asarray(bedOf(doses), np.float64)
    p5, p50, p95 = weightedPercentiles(vb, w, (5, 50, 95))
    meanDose = (doses * w).sum(axis=1) / w.sum()
    bom = float(np.asarray(bedOf(meanDose[:, None]), np.float64)[0])
    return dict(points=int(len(w)), areaMm2=area, bedP5=p5, bedMedian=p50, bedP95=p95,
                spreadPct=100.0 * (p95 - p5) / p50 if p50 > 0 else float('nan'),
                bedOfMeanDose=bom, meanGapPct=100.0 * (float(np.average(vb, weights=w)) / bom - 1.0) if bom > 0 else float('nan'),
                doseCheckPct=100.0 * float(np.average(doses.sum(axis=0) * nFx / rx - 1.0, weights=w)))
