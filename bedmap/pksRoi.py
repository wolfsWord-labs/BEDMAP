# Copyright (C) 2026 Alperen Sözer
# SPDX-License-Identifier: AGPL-3.0-or-later
# Free software under the GNU Affero General Public License, version 3 or later (LICENSE); commercial licence: COMMERCIAL.md.
"""ROI boxes of a PKS run: small boxes in which every beam's short-range dose is computed on a 0.25 mm grid
(bedmap/pks.py, setRoiBoxes) instead of the fine box's 0.5 mm, for a small target such as a functional nucleus.

A box has its sides along the Leksell axes (the frame the shots are given in and PKS computes in).  The run setting
`pksRoiBoxes` is a list of boxes, each one of

    {"structure": NAME, "marginMm": M}     the box around a structure of the plan (as named in its structure list),
                                           M mm wider on every side (default 2)
    {"centre": [x, y, z], "size": [sx, sy, sz]}     Leksell mm

on the command line `--pksRoiBox NAME[:M]` or `--pksRoiBox x,y,z,sx,sy,sz` (repeatable).  A box may not be larger
than MAX_SIDE_MM along a side: the method is for a small region, and the memory grows with the box (pks.roiVram; the
run refuses a box that needs more GPU memory than is free, where the free memory can be read).

What a run with boxes does differently:
  - every dose point inside a box (the dose grid's, the 2 mm head grid's) takes the 0.25 mm short-range dose; every
    other point is computed as without boxes, to the same bits;
  - the dose grid is usually coarser than 0.25 mm, so each box also gets its own grid of 0.25 mm in Leksell
    coordinates: roiBox<k>.npz in the run folder (dose in Gy of the course, [x][y][z], with origin, spacing, the box
    and its label), and roiBox<k>_dose.nrrd beside the other NRRD volumes when those are asked for;
  - summary.json lists the boxes (pksRoiBoxes, with the memory estimate), the saved shots' key holds them, and the run
    is flagged: it is not a standard run for the DICOM RT agreement (bedmap/agreement.py).
The focus dose rates (step 3) and the calibration never use the boxes.
"""
import os

import numpy as np

DEFAULT_MARGIN_MM = 2.0
MAX_SIDE_MM = 40.0
MAX_BOXES = 8
SUBGRID_PIECE = 400000                 # box grid points per pass of the engine


def parse(text):
    """A box from the command line: 'NAME[:MARGIN]' or 'x,y,z,sx,sy,sz' (Leksell mm)."""
    text = str(text).strip()
    parts = [p.strip() for p in text.split(',')]
    if len(parts) == 6:
        try:
            v = [float(p) for p in parts]
        except ValueError:
            v = None
        if v is not None:
            return checked(dict(centre=v[:3], size=v[3:]))
    name, sep, margin = text.rpartition(':')
    if sep:
        try:
            margin = float(margin)
        except ValueError:
            margin = None                            # a name with a colon in it
        if margin is not None:
            return checked(dict(structure=name.strip(), marginMm=margin))
    return checked(dict(structure=text, marginMm=DEFAULT_MARGIN_MM))


def text(box):
    """The command-line form of a box (parse's inverse)."""
    if 'structure' in box:
        return f"{box['structure']}:{float(box.get('marginMm', DEFAULT_MARGIN_MM)):g}"
    return ','.join(f'{float(v):g}' for v in list(box['centre']) + list(box['size']))


def checked(box):
    """The box in its plain form, or a ValueError that says what is wrong with it."""
    if 'structure' in box:
        name, margin = str(box['structure']).strip(), float(box.get('marginMm', DEFAULT_MARGIN_MM))
        if not name:
            raise ValueError('ROI box: a structure name, or x,y,z,sx,sy,sz')
        if not 0 <= margin <= MAX_SIDE_MM / 2:
            raise ValueError(f'ROI box {name}: margin {margin:g} mm (0 to {MAX_SIDE_MM / 2:g})')
        return dict(structure=name, marginMm=margin)
    centre, size = [float(v) for v in box['centre']], [float(v) for v in box['size']]
    if len(centre) != 3 or len(size) != 3 or not all(np.isfinite(centre + size)):
        raise ValueError('ROI box: centre x, y, z and size sx, sy, sz (Leksell mm)')
    if min(size) <= 0 or max(size) > MAX_SIDE_MM:
        raise ValueError(f'ROI box {size}: every side above 0 and at most {MAX_SIDE_MM:g} mm')
    return dict(centre=centre, size=size)


def structureBox(mask, frame, L2D):
    """(low, high) Leksell corners of the box around a structure's mask (dicomrt.ContourMask in DICOM mm, frame
    'dicom'; dicomrt.VolumeMask of the archive, frame 'leksell'): the mask's own box carried into Leksell
    coordinates, its eight corners' extent there."""
    if hasattr(mask, 'box') and hasattr(mask, 'basis'):
        lo, hi = mask.box
        corners = np.array([[a[0], b[1], c[2]] for a in (lo, hi) for b in (lo, hi) for c in (lo, hi)]) @ mask.basis
    elif hasattr(mask, 'pixelToLeksell'):
        lo = np.r_[mask.lo, mask.slices[0] - 0.5]; hi = np.r_[mask.hi, mask.slices[-1] + 0.5]
        corners = np.array([[a[0], b[1], c[2]] for a in (lo, hi) for b in (lo, hi) for c in (lo, hi)])
        corners = corners @ mask.pixelToLeksell[:3, :3].T + mask.pixelToLeksell[:3, 3]
        frame = 'leksell'
    else:
        raise ValueError(f'ROI box: no extent for a structure of kind {type(mask).__name__}; give the box as x,y,z,sx,sy,sz')
    if frame == 'dicom':
        if L2D is None:
            raise ValueError('ROI box from an RTSTRUCT structure: the plan has no Leksell -> DICOM frame')
        Linv = np.linalg.inv(np.asarray(L2D, float))
        corners = corners @ Linv[:3, :3].T + Linv[:3, 3]
    return corners.min(axis=0), corners.max(axis=0)


def resolved(boxes, items, L2D):
    """The boxes of the setting as [{label, low, high (Leksell mm), spec}]; items(): the plan's structures
    [(structure, mask, frame)] (planrun.planStructures), asked only when a box names one."""
    out, listed = [], None
    if len(boxes) > MAX_BOXES:
        raise ValueError(f'{len(boxes)} ROI boxes: at most {MAX_BOXES}')
    for box in boxes:
        box = checked(box)
        if 'structure' in box:
            listed = items() if listed is None else listed
            found = [(s, m, f) for s, m, f in listed if box['structure'] in (s.get('label'), s.get('name'), s.get('key'))]
            if not found:
                names = ', '.join(sorted({str(s.get('label') or s.get('name')) for s, _, _ in listed}))
                raise ValueError(f"ROI box: the plan has no structure {box['structure']!r} (it has: {names})")
            lo, hi = structureBox(found[0][1], found[0][2], L2D)
            lo, hi = lo - box['marginMm'], hi + box['marginMm']
            label = f"{box['structure']} + {box['marginMm']:g} mm"
            if max(hi - lo) > MAX_SIDE_MM:
                raise ValueError(f'ROI box {label}: {" x ".join(f"{v:.1f}" for v in hi - lo)} mm, a side over {MAX_SIDE_MM:g} mm; '
                                 f'the 0.25 mm grid is for a small region')
        else:
            c, s = np.array(box['centre']), np.array(box['size'])
            lo, hi, label = c - s / 2, c + s / 2, 'box at ' + ', '.join(f'{v:g}' for v in c)
        out.append(dict(label=label, low=[float(v) for v in lo], high=[float(v) for v in hi], spec=box))
    return out


def vramText(nbytes):
    return f'{nbytes / 2 ** 20:.0f} MB'


def prepare(S, profile, items, L2D, res, log):
    """Set the run's ROI boxes in PKS (none for a run without them: the engine keeps its boxes between runs) and
    return them resolved; S['pksRoiResolved'] holds them for the saved shots' key.  A box needs the PKS engine and no
    more GPU memory than is free (an error that says so)."""
    boxes = S.get('pksRoiBoxes') or []
    isPks = getattr(profile, 'engine', None) == 'pks'
    S['pksRoiResolved'] = []
    if isPks:
        from . import pks
        pks.setRoiBoxes(())
    if not boxes:
        return []
    if not isPks:
        log(f"  ROI boxes: left out, they belong to the PKS engine (profile {getattr(profile, 'name', '?')} is not one)")
        return []
    out = resolved(boxes, items, L2D)
    free = pks.freeVram()
    for b in out:
        size = np.array(b['high']) - np.array(b['low'])
        b['sizeMm'] = [round(float(v), 3) for v in size]
        b['vramBytes'] = pks.roiVram(size)
        b['gridNodes'], b['paddedNodes'] = [list(map(int, v)) for v in pks.roiShape(size)]
    need = max(b['vramBytes'] for b in out)
    for k, b in enumerate(out, 1):
        log(f"  ROI box {k}: {b['label']}, {' x '.join(f'{v:.1f}' for v in b['sizeMm'])} mm at Leksell "
            f"{', '.join(f'{0.5 * (a + c):.1f}' for a, c in zip(b['low'], b['high']))}; 0.25 mm grid "
            f"{' x '.join(map(str, b['gridNodes']))}, about {vramText(b['vramBytes'])} of GPU memory")
    if free is not None and need > free:
        raise ValueError(f'ROI boxes: the largest needs about {vramText(need)} of GPU memory, {vramText(free)} are free '
                         f'({pks.deviceName()}); make the box smaller or free the GPU')
    log('  ROI boxes: ' + (f'{vramText(free)} of GPU memory free' if free is not None else
                           'the free GPU memory cannot be read on this device; not checked'))
    pks.setRoiBoxes([(b['low'], b['high']) for b in out])
    S['pksRoiResolved'] = [dict(low=[round(v, 4) for v in b['low']], high=[round(v, 4) for v in b['high']]) for b in out]
    res['pksRoiBoxes'] = out
    import hashlib                                    # the 0.25 mm kernel's table, beside engineTables (index.json)
    with open(os.path.join(pks.TABLES, 'roi.json'), 'rb') as f:
        res['pksRoiTables'] = hashlib.sha256(f.read()).hexdigest()[:12]
    res['flags'].append(f"{len(out)} PKS ROI box{'es' if len(out) > 1 else ''} on a 0.25 mm grid ("
                        + '; '.join(b['label'] for b in out) + '): not a standard run for the DICOM RT agreement')
    return out


def subGrid(low, high, step):
    """The box's own grid: (points (n, 3), shape, origin), nodes from the low corner in steps of `step` up to the high."""
    low, high = np.asarray(low, float), np.asarray(high, float)
    shape = tuple(int(np.floor((high[k] - low[k]) / step + 1e-9)) + 1 for k in range(3))
    ax = [low[k] + step * np.arange(shape[k]) for k in range(3)]
    X, Y, Z = np.meshgrid(*ax, indexing='ij')
    return np.column_stack([X.ravel(), Y.ravel(), Z.ravel()]), shape, low


def write(od, boxes, doseAt, nFx, L2D, S, res, log):
    """Each box's dose on its own 0.25 mm Leksell grid into the run folder: roiBox<k>.npz, and roiBox<k>_dose.nrrd
    with the NRRD output.  doseAt(points): every shot's dose there, (shots, points) in Gy of one fraction; nFx: the
    fractions of the course."""
    if not boxes:
        return
    from . import compare, export, pks
    kept, pks.EXTRA['points'] = pks.EXTRA['points'], None      # the box's points alone (not the head grid again)
    try:
        for k, b in enumerate(boxes, 1):
            pts, shape, origin = subGrid(b['low'], b['high'], pks.ROI_STEP)
            dose = np.zeros(len(pts), np.float64)
            for a in range(0, len(pts), SUBGRID_PIECE):
                dose[a:a + SUBGRID_PIECE] = doseAt(pts[a:a + SUBGRID_PIECE]).sum(axis=0, dtype=np.float64)
            dose = (dose * nFx).astype(np.float32).reshape(shape)
            name = f'roiBox{k}.npz'
            np.savez_compressed(os.path.join(od, name), dose=dose, origin=origin, spacing=pks.ROI_STEP, shape=shape,
                                low=b['low'], high=b['high'], label=b['label'], frame='leksell', unit='Gy')
            b['file'], b['shape'], b['maxGy'] = name, list(shape), float(dose.max())
            i = np.unravel_index(int(dose.argmax()), shape)
            b['maxAtLeksell'] = [float(origin[j] + pks.ROI_STEP * i[j]) for j in range(3)]
            log(f"  ROI box {k}: {' x '.join(map(str, shape))} points of 0.25 mm -> {name}; maximum {b['maxGy']:.2f} Gy at "
                f"Leksell {', '.join(f'{v:.2f}' for v in b['maxAtLeksell'])}")
            if 'nrrd' in S['outputs'] and L2D is not None:
                geo = export.leksellGrid(origin, pks.ROI_STEP, L2D)
                if geo is None:
                    res['flags'].append(f'ROI box {k}: no NRRD (the Leksell -> DICOM transform is not a rotation)')
                else:
                    order, o, A = geo
                    b['nrrd'] = f'roiBox{k}_dose.nrrd'
                    compare.writeNrrd(os.path.join(od, b['nrrd']), dose.transpose(order), o, A,
                                      f"Physical dose (Gy), PKS ROI box {b['label']}, 0.25 mm")
    finally:
        pks.EXTRA['points'] = kept
