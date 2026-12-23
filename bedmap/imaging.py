# Copyright (C) 2026 Alperen Sözer
# SPDX-License-Identifier: AGPL-3.0-or-later
# Free software under the GNU Affero General Public License, version 3 or later (LICENSE); commercial licence: COMMERCIAL.md.
"""The planning images of a plan, for display: the archive's image stacks sampled at any point.

An archive stack holds its slices (DICOM datasets) and the matrix that carries a pixel (column, row, slice index) into
the Leksell frame; with the plan's Leksell -> DICOM transform, a stack can be sampled at the points of a dose grid or of
a structure's contour plane.
  ArchiveImage      one stack as a volume, sampled at Leksell points (trilinear; outside the stack: NaN)
  structureView     the plane of a structure where its contour is largest, the image there and the contours on it
"""
import numpy as np
from scipy.ndimage import map_coordinates

from . import dicomrt, lgp

MARGIN_MM, STEP_MM = 25.0, 0.5


class ArchiveImage:
    def __init__(self, plan, stack=None):
        self.stack = stack or lgp.defaultStack(plan)
        ds = lgp.readImageStack(plan, self.stack)
        self.volume = np.stack([dicomrt.pixels(d).astype(np.float32) * float(getattr(d, 'RescaleSlope', 1) or 1)
                                + float(getattr(d, 'RescaleIntercept', 0) or 0) for d in ds])       # (slice, row, column)
        self.pixelToLeksell = np.array(plan['registrations'][self.stack]['matrix'], float)
        self.leksellToPixel = np.linalg.inv(self.pixelToLeksell)
        lo, hi = np.percentile(self.volume[self.volume > 0], [1, 99.5]) if (self.volume > 0).any() else (0, 1)
        self.window = (float(lo), float(hi))

    def sampleLeksell(self, points):
        p = np.asarray(points, float)
        pix = p @ self.leksellToPixel[:3, :3].T + self.leksellToPixel[:3, 3]          # x = column, y = row, z = slice
        return map_coordinates(self.volume, [pix[:, 2], pix[:, 1], pix[:, 0]], order=1, mode='constant', cval=np.nan)


def _area(xy):
    return 0.5 * abs(np.dot(xy[:, 0], np.roll(xy[:, 1], -1)) - np.dot(xy[:, 1], np.roll(xy[:, 0], -1)))


def structureView(plan, image, key, rtssMasks, archiveMasks, leksellToDicom):
    """The image on the plane where structure `key` (rtss:<name> or lgp:<name>) has its largest contour.
    Returns dict(image=2D array, extent=(left, right, bottom, top) in mm, contours={key: [Nx2 arrays]}, note=str,
    focus=(low, high) corners of the structure with a margin, window=(low, high) grey levels);
    the other structures cut by the same plane are drawn too."""
    source, name = key.split(':', 1)
    if source == 'lgp':
        m = archiveMasks[name]
        z = max(m.polygons, key=lambda k: sum(_area(v) for v in m.polygons[k]))
        sp = [float(np.linalg.norm(m.pixelToLeksell[:3, i])) for i in range(3)]
        img = ArchiveImage(plan, next(st for st, r in plan['registrations'].items()
                                      if np.allclose(r['matrix'], m.pixelToLeksell))) if image is None or not np.allclose(
            image.pixelToLeksell, m.pixelToLeksell) else image
        sl = img.volume[int(z)]
        contours = {f'lgp:{n}': [v * sp[:2] for v in o.polygons.get(z, [])] for n, o in archiveMasks.items()
                    if np.allclose(o.pixelToLeksell, m.pixelToLeksell)}
        own = np.concatenate([v * sp[:2] for v in m.polygons[z]])
        return dict(image=sl, extent=(0, sl.shape[1] * sp[0], sl.shape[0] * sp[1], 0), contours=contours,
                    focus=(own.min(axis=0) - MARGIN_MM, own.max(axis=0) + MARGIN_MM),
                    note=f'{img.stack}, slice {int(z) + 1} / {img.volume.shape[0]}', window=img.window)
    m = rtssMasks[name]
    z = max(m.planes, key=lambda k: sum(_area(p.vertices) for p in m.planes[k]))
    own = np.concatenate([p.vertices for p in m.planes[z]])
    contours = {}
    for n, o in rtssMasks.items():
        if np.allclose(o.basis, m.basis, atol=1e-3) and len(o.zs):
            k = int(np.argmin(np.abs(o.zs - z)))
            if abs(o.zs[k] - z) <= 0.5 * o.spacing + 1e-6:
                contours[f'rtss:{n}'] = [p.vertices for p in o.planes[o.zs[k]]]
    allXY = np.concatenate([v for vs in contours.values() for v in vs])          # the whole plane, the head included
    lo, hi = allXY.min(axis=0) - 5, allXY.max(axis=0) + 5
    step = max(STEP_MM, float(np.max(hi - lo)) / 500)
    u = np.arange(lo[0], hi[0], step); v = np.arange(lo[1], hi[1], step)
    U, V = np.meshgrid(u, v)                                                   # rows follow v, columns u
    P = np.stack([U.ravel(), V.ravel(), np.full(U.size, z)], 1) @ m.basis     # plane coordinates -> DICOM
    D2L = np.linalg.inv(leksellToDicom)
    sl = image.sampleLeksell(P @ D2L[:3, :3].T + D2L[:3, 3]).reshape(U.shape)
    focus = (own.min(axis=0) - MARGIN_MM, own.max(axis=0) + MARGIN_MM)
    return dict(image=sl, extent=(u[0], u[-1], v[-1], v[0]), contours=contours, focus=focus,
                note=f'{image.stack} resampled on the RTSTRUCT plane {z:.1f} mm', window=image.window)
