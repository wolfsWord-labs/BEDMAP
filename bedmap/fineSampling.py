# Copyright (C) 2026 Alperen Sözer
# SPDX-License-Identifier: AGPL-3.0-or-later
# Free software under the GNU Affero General Public License, version 3 or later (LICENSE); commercial licence: COMMERCIAL.md.
"""Fine sampling of chosen structures: a structure in a chosen slot (tgt<n> or oar<n>: the number it has among the
plan's targets or organs at risk, as the Structures window gives it; the same slot in every plan, whatever the name)
gets a second row of statistics, from the dose at the points of a FINE_MM grid inside its contour computed for those
points (every shot, the engine of the run), not from the voxels of the dose grid: for a structure of a few voxels such
as the cochlea.

    setting fineSlots: []                 (default: none; no number of a run changes)
    command line --fineSlots oar1 tgt2

The grid: for an RTSTRUCT contour in the contour planes' own frame (in-plane axes and normal, over the contour's box,
points at the cell centres), for an archive volume in Leksell axes over its box; the points inside the structure.  Dose
of each shot there (planrun.shotDoses: the profile of the run, the same calibration); the BED of the course with the
run's delivery order, pauses and constants (a structure's tissue: its constants); TPS values (gp): the RTDOSE
trilinear between its voxels, no BED.  The row is named '<structure> (0.25 mm)', its source 'fine sampling'; every
statistic as a dose-grid row (dicomrt.structureRow), the volume the points' (n x FINE_MM^3)."""
import numpy as np
from scipy.ndimage import map_coordinates

FINE_MM = 0.25
MAX_POINTS = 2_000_000          # about 31 cm3: a larger structure is left out (flagged), the method is for small ones
PIECE = 200_000                  # points per pass of the engine


def slots(items):
    """{index into items: 'tgt<n>' or 'oar<n>'} for the targets and organs at risk: the slot planStructures gave each
    (structColours.slotsOf over the plan's whole list, as the GUI numbers them), else numbered over `items`."""
    from .structColours import slotsOf
    its = [it for it, _, _ in items]
    got = [it.get('slot') for it in its] if all('slot' in it for it in its) else slotsOf(its)
    return {i: s for i, s in enumerate(got) if s and s.startswith(('tgt', 'oar'))}


def gridInside(axes, inside, toFrame=None, limit=MAX_POINTS):
    """The points of the grid `axes` (three 1-D arrays) inside a structure (inside(P) -> bool), built one plane of the
    first axis at a time, so that a large box is never held whole; toFrame(Q) maps grid points to the frame `inside`
    takes.  None when more than `limit` points are inside (the counting stops there)."""
    out, n = [], 0
    V, W = np.meshgrid(axes[1], axes[2], indexing='ij')
    for x in axes[0]:
        Q = np.stack([np.full(V.size, x), V.ravel(), W.ravel()], 1)
        P = toFrame(Q) if toFrame is not None else Q
        P = P[np.asarray(inside(P), bool)]
        n += len(P)
        if n > limit:
            return None
        out.append(P)
    return np.concatenate(out) if out else np.zeros((0, 3))


def contourPoints(mask, step=FINE_MM, limit=MAX_POINTS):
    """Points (DICOM mm) of a grid inside an RTSTRUCT contour, in the frame of its planes (dicomrt.ContourMask: box and
    basis), cell centres from the box's low corner; None past `limit`."""
    lo, hi = np.asarray(mask.box[0], float), np.asarray(mask.box[1], float)
    basis = np.asarray(mask.basis, float)
    return gridInside([np.arange(lo[k] + step / 2, hi[k], step) for k in range(3)], mask.inside, lambda Q: Q @ basis, limit)


def volumePoints(mask, step=FINE_MM, limit=MAX_POINTS):
    """Points (Leksell mm) of a grid in Leksell axes inside an archive volume (dicomrt.VolumeMask), over its box; None
    past `limit`."""
    A = np.asarray(mask.pixelToLeksell, float)
    lo, hi = np.asarray(mask.lo, float), np.asarray(mask.hi, float)
    corners = np.array([[x, y, z, 1.0] for x in (lo[0], hi[0]) for y in (lo[1], hi[1]) for z in (mask.zLo, mask.zHi)])
    L = (A @ corners.T).T[:, :3]
    a, b = L.min(axis=0), L.max(axis=0)
    return gridInside([np.arange(a[k] + step / 2, b[k], step) for k in range(3)], mask.inside, None, limit)


def rtdoseAt(path, P):
    """The RTDOSE at points P (DICOM mm), trilinear between its voxel centres (the file's own values)."""
    from . import dicomrt
    grid, origin, M, _ = dicomrt.readDose(path)
    idx = np.linalg.solve(np.asarray(M, float)[:3, :3], (np.asarray(P, float) - np.asarray(origin, float)).T)
    return map_coordinates(np.asarray(grid, np.float64), idx, order=1, mode='nearest')


def rows(items, chosen, plan, L2D, order, nFx, stretch, S, doseAt, rtdose, constantsOf, log, rtdoseDivisor=1):
    """(rows, flags): a fine-sampled row for each structure of `items` (planStructures: (item, mask, frame)) whose slot
    is in `chosen`.  doseAt(P): every shot's dose of one fraction at Leksell points (shots, points), archive order;
    rtdose: the RTDOSE file of TPS values (gp), else None, its values divided by rtdoseDivisor (the run takes the export
    of a course as one fraction of it: planrun.fractionOf); constantsOf(item): (BED constants, alpha/beta)."""
    from . import bed as bedmod, delivery, dicomrt
    out, flags = [], []
    want = {str(s).lower() for s in chosen}
    for i, slot in sorted(slots(items).items()):
        if slot not in want:
            continue
        item, mask, frame = items[i]
        name = item['label']
        if frame == 'dicom' and L2D is None:
            flags.append(f'{name}: no fine sampling (no Leksell frame for its RTSTRUCT contour)'); continue
        got = contourPoints(mask) if frame == 'dicom' else volumePoints(mask)
        if got is None:
            flags.append(f'{name}: not fine-sampled (more than {MAX_POINTS} points of {FINE_MM:g} mm: the method is for small '
                         f'structures)'); continue
        if frame == 'dicom':
            P = got
            D2L = np.linalg.inv(np.asarray(L2D, float))
            Lk = P @ D2L[:3, :3].T + D2L[:3, 3]
        else:
            Lk = got
            P = Lk @ np.asarray(L2D, float)[:3, :3].T + np.asarray(L2D, float)[:3, 3] if L2D is not None else None
        if not len(Lk):
            flags.append(f'{name}: no point of the {FINE_MM:g} mm grid inside it'); continue
        constants, ab = constantsOf(item)
        if rtdose is not None:                            # TPS values: the RTDOSE there, no BED
            if P is None:
                flags.append(f'{name}: no fine sampling of the RTDOSE (no DICOM frame)'); continue
            d = rtdoseAt(rtdose, P) / rtdoseDivisor
            b = np.full(len(d), np.nan)
        else:
            shots = [plan['shots'][k] for k in order]
            P_ = delivery.pauses(shots, S['pauseModel'], S['intervalSeconds'], S['couchOverheadSeconds'], S['couchSpeed'])
            T0 = np.array([s['minutes'] for s in shots]) / 60.0
            d, b = np.zeros(len(Lk)), np.zeros(len(Lk))
            for a in range(0, len(Lk), PIECE):
                ds = np.asarray(doseAt(Lk[a:a + PIECE]), np.float64)         # (shots, points), one fraction
                d[a:a + PIECE] = ds.sum(axis=0) * nFx
                dso = ds[order]
                for f in sorted(set(stretch)):                               # the course: each fraction's times
                    b[a:a + PIECE] += stretch.count(f) * bedmod.bed(dso, T0 * f, P_, **constants)
        w = np.full(len(d), FINE_MM ** 3)
        sf = bedmod.sfed(b, ab) if rtdose is None else np.full(len(d), np.nan)
        r = dicomrt.structureRow(f'{name} ({FINE_MM:g} mm)', item['role'], 'fine sampling', getattr(mask, 'volumeMm3', np.nan),
                                 d, b, sf, w, len(d), slot=slot, finePoints=int(len(d)))
        out.append(r)
        log(f"  7 {name} ({slot}) on {len(d)} points of {FINE_MM:g} mm: D {r['Dmin']:.2f}/{r['Dmean']:.2f}/{r['Dmax']:.2f} Gy"
            + ('' if rtdose is not None else f" | BED {r['BEDmin']:.1f}/{r['BEDmean']:.1f}/{r['BEDmax']:.1f}"))
    return out, flags
