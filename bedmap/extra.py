# Copyright (C) 2026 Alperen Sözer
# SPDX-License-Identifier: AGPL-3.0-or-later
# Free software under the GNU Affero General Public License, version 3 or later (LICENSE); commercial licence: COMMERCIAL.md.
"""Structures added after the plan: drawn on the Slices tab, imported from a FreeSurfer (or any) label volume, or from
STL surfaces (as Brainlab exports objects).  Kept per plan in <output>/extraStructures/ (the data they need copied there,
so the output folder carries them to another computer) and listed with the plan's own structures as extra:<name>.

Every mask answers inside(points in the Leksell frame), like the archive's own volumes:

  drawn    polygons on slices of a run's grid, slices between drawn ones filled by shape-based interpolation
           (dicomrt.VolumeMask)
  labels   the voxels of chosen labels of a label volume (.mgz / .mgh of FreeSurfer, .nii / .nii.gz), nearest voxel;
           its scanner coordinates (RAS) are the DICOM patient coordinates (LPS) of the series it was made from, with x
           and y negated; that series is the planning series or a follow-up series with a confirmed registration
  stl      a closed surface (mm) cut into contours on planes 0.5 mm apart across the patient z axis, even-odd filled;
           in the DICOM patient coordinates of the planning series (LPS) or in RAS

A structure added here goes into the runs already made at once (addToRuns): its voxels on the run's grids are
appended to regions.npz / regions.json, structures.csv and dvh.csv, without the engine.
"""
import gzip
import json
import os
import re
import struct

import numpy as np
from matplotlib.path import Path

from .files import readJson
from . import files, maps

FOLDER = 'extraStructures'
PLANE_MM = 0.5                 # STL: contour planes this far apart


# ------------------------------------------------------------------------------------------------------ storage
safe = files.safeName


def planFolder(outDir, planId):
    return os.path.join(outDir, FOLDER, safe(planId))


def listed(outDir, planId):
    """The plan's extra structures as structure-list items: [{name, key 'extra:<name>', source, role, kind}]."""
    p = os.path.join(planFolder(outDir, planId), 'structures.json')
    try:
        with open(p, encoding='utf-8') as f:
            items = json.load(f)
    except (OSError, ValueError):
        return []
    return [dict(name=s['name'], key='extra:' + s['name'], source=s['source'], type=s['kind'], role=s.get('role', 'other'),
                 kind=s['kind']) for s in items]


def records(outDir, planId):
    p = os.path.join(planFolder(outDir, planId), 'structures.json')
    try:
        with open(p, encoding='utf-8') as f:
            return json.load(f)
    except (OSError, ValueError):
        return []


def save(outDir, planId, record, arrays=None):
    """Adds or replaces the extra structure record['name'] of a plan; `arrays` (dict) go to <name>.npz beside it."""
    folder = planFolder(outDir, planId)
    os.makedirs(folder, exist_ok=True)
    if arrays is not None:
        np.savez_compressed(os.path.join(folder, safe(record['name']) + '.npz'), **arrays)
    items = [r for r in records(outDir, planId) if r['name'] != record['name']] + [record]
    with files.atomic(os.path.join(folder, 'structures.json'), 'w', encoding='utf-8') as f:
        json.dump(items, f, indent=1)


def freeName(outDir, planId, name, taken=()):
    """`name`, or name-2, name-3 ... when the plan already has a structure of that name."""
    used = {r['name'] for r in records(outDir, planId)} | set(taken)
    if name not in used:
        return name
    k = 2
    while f'{name}-{k}' in used:
        k += 1
    return f'{name}-{k}'


# ------------------------------------------------------------------------------------------------------ masks
class LabelMask:
    """Voxels of a label volume (nearest voxel), carried into the Leksell frame by `leksellToPatient` (the patient
    coordinates of the series the labels were made from).  `offset`: the voxel offset of the stored crop."""

    def __init__(self, inside, voxToPatient, leksellToPatient, offset=(0, 0, 0), name=''):
        self.name = name
        self.vol = np.asarray(inside, bool)
        self.offset = np.asarray(offset, int)
        self.patientToVox = np.linalg.inv(np.asarray(voxToPatient, float))
        self.leksellToPatient = np.asarray(leksellToPatient, float)
        self.volumeMm3 = float(self.vol.sum() * abs(np.linalg.det(np.asarray(voxToPatient, float)[:3, :3])))

    def boundsLeksell(self):
        lo = self.offset - 0.5; hi = self.offset + np.array(self.vol.shape) - 0.5
        c = np.array([[x, y, z, 1.0] for x in (lo[0], hi[0]) for y in (lo[1], hi[1]) for z in (lo[2], hi[2])])
        V = np.linalg.inv(self.patientToVox @ self.leksellToPatient)
        q = c @ V.T
        return q[:, :3].min(axis=0), q[:, :3].max(axis=0)

    def inside(self, pointsLeksell):
        p = np.asarray(pointsLeksell, float)
        A = self.patientToVox @ self.leksellToPatient
        v = np.rint(p @ A[:3, :3].T + A[:3, 3]).astype(int) - self.offset
        ok = np.all((v >= 0) & (v < self.vol.shape), axis=1)
        out = np.zeros(len(p), bool)
        out[ok] = self.vol[v[ok, 0], v[ok, 1], v[ok, 2]]
        return out


class PlaneMask:
    """Contours on parallel planes of the patient z axis (from an STL surface): a point is tested against the plane
    nearest to it (within half the spacing), polygons combined even-odd (a contour inside another is a hole)."""

    def __init__(self, planes, spacing, leksellToPatient, name=''):
        self.name = name
        self.zs = np.array(sorted(planes), float)
        self.paths = {z: [Path(np.asarray(c, float)) for c in planes[z]] for z in planes}
        self.spacing = float(spacing)
        self.leksellToPatient = np.asarray(leksellToPatient, float)
        area = 0.0
        for z, cs in planes.items():                      # even-odd: a contour inside an odd number of others is a hole
            for i, c in enumerate(map(np.asarray, cs)):
                a = 0.5 * abs(np.dot(c[:, 0], np.roll(c[:, 1], -1)) - np.dot(c[:, 1], np.roll(c[:, 0], -1)))
                depth = sum(bool(q.contains_point(c[0])) for j, q in enumerate(self.paths[z]) if j != i)
                area += -a if depth % 2 else a
        self.volumeMm3 = float(area * self.spacing)

    def boundsLeksell(self):
        xy = np.concatenate([p.vertices for ps in self.paths.values() for p in ps])
        lo = [xy[:, 0].min(), xy[:, 1].min(), self.zs[0] - self.spacing]
        hi = [xy[:, 0].max(), xy[:, 1].max(), self.zs[-1] + self.spacing]
        c = np.array([[x, y, z, 1.0] for x in (lo[0], hi[0]) for y in (lo[1], hi[1]) for z in (lo[2], hi[2])])
        q = c @ np.linalg.inv(self.leksellToPatient).T
        return q[:, :3].min(axis=0), q[:, :3].max(axis=0)

    def inside(self, pointsLeksell):
        out = np.zeros(len(pointsLeksell), bool)
        if not len(self.zs):
            return out
        A = self.leksellToPatient
        p = np.asarray(pointsLeksell, float) @ A[:3, :3].T + A[:3, 3]
        k = np.clip(np.rint((p[:, 2] - self.zs[0]) / self.spacing).astype(int), 0, len(self.zs) - 1)
        near = np.abs(self.zs[k] - p[:, 2]) <= 0.5 * self.spacing + 1e-6
        for i in np.unique(k[near]):
            sel = np.flatnonzero(near & (k == i))
            hit = np.zeros(len(sel), bool)
            for path in self.paths[self.zs[i]]:
                hit ^= path.contains_points(p[sel, :2])
            out[sel] = hit
        return out


def drawnMask(record, name=''):
    """The VolumeMask of a drawn structure: its polygons are in the index space of the run grid it was drawn on, the
    drawn axis last, so undrawn slices are filled by shape-based interpolation."""
    from .dicomrt import VolumeMask
    vol = dict(name=name, regions=[dict(slice=int(s), vertices=v) for s, polys in record['polygons'].items() for v in polys])
    m = VolumeMask(vol, np.array(record['pixelToLeksell'], float))
    m.name = name
    return m


def boundsOf(mask):
    """(lo, hi) Leksell box of a mask: its own boundsLeksell, or a VolumeMask's pixel box carried over."""
    if hasattr(mask, 'boundsLeksell'):
        return mask.boundsLeksell()
    lo, hi = mask.lo - 1, mask.hi + 1
    c = np.array([[x, y, z, 1.0] for x in (lo[0], hi[0]) for y in (lo[1], hi[1])
                  for z in (mask.slices[0] - 1, mask.slices[-1] + 1)])
    q = c @ np.asarray(mask.pixelToLeksell, float).T
    return q[:, :3].min(axis=0), q[:, :3].max(axis=0)


def gridInside(mask, geo, margin=1.0):
    """Flat indices of the grid (grid.json) voxels inside a mask, testing only the voxels in its box."""
    lo, hi = boundsOf(mask)
    lo, hi = lo - margin, hi + margin
    A = gridIndexToLeksell(geo); Ai = np.linalg.inv(A)
    c = np.array([[x, y, z, 1.0] for x in (lo[0], hi[0]) for y in (lo[1], hi[1]) for z in (lo[2], hi[2])]) @ Ai.T
    shape = tuple(int(x) for x in geo['shape'])
    a = np.clip(np.floor(c[:, :3].min(axis=0)).astype(int), 0, np.array(shape) - 1)
    b = np.clip(np.ceil(c[:, :3].max(axis=0)).astype(int) + 1, 0, np.array(shape))
    if np.any(b <= a):
        return np.zeros(0, np.int64)
    idx = np.stack(np.meshgrid(*[np.arange(x, y) for x, y in zip(a, b)], indexing='ij'), -1).reshape(-1, 3)
    out = []
    for k in range(0, len(idx), 2_000_000):
        part = idx[k:k + 2_000_000]
        pts = part.astype(float) @ A[:3, :3].T + A[:3, 3]
        hit = np.asarray(mask.inside(pts), bool)
        out.append(np.ravel_multi_index(tuple(part[hit].T), shape))
    return np.concatenate(out) if out else np.zeros(0, np.int64)


def masks(outDir, planId, leksellToDicom=None, store=None, problems=None):
    """{name: mask (inside(Leksell points))} of the plan's extra structures.  Follow-up series need the plan's
    registration records (`store`, coreg.Store) for their transform.  problems: a list that gets (name, reason) for
    each structure that could not be read (a run flags them instead of leaving them out unsaid)."""
    out = {}
    folder = planFolder(outDir, planId)
    for r in records(outDir, planId):
        try:
            if r['kind'] == 'drawn':
                out[r['name']] = drawnMask(r, r['name'])
                continue
            L2P = leksellToSeries(r, leksellToDicom, store)
            if L2P is None:                               # its series' registration not confirmed (or rejected)
                if problems is not None:
                    problems.append((r.get('name', '?'), 'its series has no confirmed registration'))
                continue
            z = np.load(os.path.join(folder, safe(r['name']) + '.npz'))
            if r['kind'] == 'labels':
                out[r['name']] = LabelMask(z['inside'], z['voxToPatient'], L2P, z['offset'], r['name'])
            elif r['kind'] == 'stl':
                planes = {float(zv): [z[f'p{i}_{j}'] for j in range(int(n))] for i, (zv, n) in enumerate(z['planes'])}
                out[r['name']] = PlaneMask(planes, float(z['spacing']), L2P, r['name'])
        except (OSError, ValueError, KeyError) as e:
            if problems is not None:
                problems.append((r.get('name', '?'), f'{type(e).__name__}: {e}'))
    return out


def leksellToSeries(record, leksellToDicom, store=None):
    """Leksell -> the patient coordinates of the series a structure was made in: the planning series (the plan's
    Leksell -> DICOM transform) or a follow-up series (the inverse of its confirmed registration)."""
    src = record.get('series', 'planning')
    if src == 'planning':
        return None if leksellToDicom is None else np.asarray(leksellToDicom, float)
    if store is None:
        return None
    rec = store.get(src)
    if not rec or rec.get('state') != 'confirmed':
        return None
    return np.linalg.inv(np.array(rec['movingToLeksell'], float))


# ------------------------------------------------------------------------------------------------------ label volumes
MGH_TYPES = {0: '>u1', 1: '>i4', 3: '>f4', 4: '>i2'}
NIFTI_TYPES = {2: 'u1', 4: 'i2', 8: 'i4', 16: 'f4', 64: 'f8', 256: 'i1', 512: 'u2', 768: 'u4'}
RAS_TO_LPS = np.diag([-1.0, -1.0, 1.0, 1.0])


def readLabels(path):
    """(labels (x, y, z) int array, voxel -> patient LPS 4x4) of a FreeSurfer .mgz / .mgh or a NIfTI .nii / .nii.gz."""
    low = path.lower()
    raw = files.readBytes(path, gzip.open if low.endswith(('.mgz', '.gz')) else open)
    if low.endswith(('.mgz', '.mgh')):
        return readMgh(raw)
    if low.endswith(('.nii', '.nii.gz')):
        return readNifti(raw)
    raise ValueError(f'{os.path.basename(path)}: not a .mgz, .mgh, .nii or .nii.gz file')


def readMgh(raw):
    version, w, h, d, frames, typ, _ = struct.unpack('>7i', raw[:28])
    if version != 1 or typ not in MGH_TYPES:
        raise ValueError('not an MGH volume this reader knows')
    good = struct.unpack('>h', raw[28:30])[0]
    if good <= 0:
        raise ValueError('MGH volume without its scanner coordinates')
    delta = np.array(struct.unpack('>3f', raw[30:42]))
    mdc = np.array(struct.unpack('>9f', raw[42:78])).reshape(3, 3).T           # columns: the voxel axes in RAS
    centre = np.array(struct.unpack('>3f', raw[78:90]))
    n = w * h * d
    data = np.frombuffer(raw, dtype=MGH_TYPES[typ], count=n, offset=284).reshape((w, h, d), order='F')
    M = mdc * delta
    vox2ras = np.eye(4); vox2ras[:3, :3] = M; vox2ras[:3, 3] = centre - M @ (np.array([w, h, d]) / 2.0)
    return np.asarray(data).astype(np.int64), RAS_TO_LPS @ vox2ras


def readNifti(raw):
    end = '<' if struct.unpack('<i', raw[:4])[0] == 348 else '>'
    if struct.unpack(end + 'i', raw[:4])[0] != 348:
        raise ValueError('not a NIfTI-1 file')
    dims = struct.unpack(end + '8h', raw[40:56])
    typ = struct.unpack(end + 'h', raw[70:72])[0]
    pix = struct.unpack(end + '8f', raw[76:108])
    off = int(struct.unpack(end + 'f', raw[108:112])[0])
    slope, inter = struct.unpack(end + '2f', raw[112:120])
    qcode, scode = struct.unpack(end + '2h', raw[252:256])
    if typ not in NIFTI_TYPES:
        raise ValueError(f'NIfTI data type {typ} not read here')
    shape = tuple(int(x) for x in dims[1:4])
    data = np.frombuffer(raw, dtype=end + NIFTI_TYPES[typ], count=int(np.prod(shape)), offset=off).reshape(shape, order='F')
    data = np.asarray(data, float) * (slope or 1.0) + inter if slope not in (0.0, 1.0) or inter else np.asarray(data)
    if scode > 0:
        A = np.eye(4); A[0] = struct.unpack(end + '4f', raw[280:296]); A[1] = struct.unpack(end + '4f', raw[296:312])
        A[2] = struct.unpack(end + '4f', raw[312:328])
    elif qcode > 0:
        b, c, d = struct.unpack(end + '3f', raw[256:268]); q = struct.unpack(end + '3f', raw[268:280])
        a = np.sqrt(max(0.0, 1.0 - (b * b + c * c + d * d)))
        R = np.array([[a * a + b * b - c * c - d * d, 2 * (b * c - a * d), 2 * (b * d + a * c)],
                      [2 * (b * c + a * d), a * a + c * c - b * b - d * d, 2 * (c * d - a * b)],
                      [2 * (b * d - a * c), 2 * (c * d + a * b), a * a + d * d - c * c - b * b]])
        qfac = -1.0 if pix[0] < 0 else 1.0
        A = np.eye(4); A[:3, :3] = R * np.array([pix[1], pix[2], pix[3] * qfac]); A[:3, 3] = q
    else:
        raise ValueError('NIfTI file without scanner coordinates (qform and sform codes 0)')
    return np.rint(data).astype(np.int64), RAS_TO_LPS @ A


# FreeSurfer's names of the labels of aseg (FreeSurferColorLUT); another table is read from a FreeSurferColorLUT.txt
# beside the file, one folder up or in $FREESURFER_HOME, when there is one.
ASEG_NAMES = {
    2: 'Left-Cerebral-White-Matter', 3: 'Left-Cerebral-Cortex', 4: 'Left-Lateral-Ventricle', 5: 'Left-Inf-Lat-Vent',
    7: 'Left-Cerebellum-White-Matter', 8: 'Left-Cerebellum-Cortex', 10: 'Left-Thalamus', 11: 'Left-Caudate',
    12: 'Left-Putamen', 13: 'Left-Pallidum', 14: '3rd-Ventricle', 15: '4th-Ventricle', 16: 'Brain-Stem',
    17: 'Left-Hippocampus', 18: 'Left-Amygdala', 24: 'CSF', 26: 'Left-Accumbens-area', 28: 'Left-VentralDC',
    30: 'Left-vessel', 31: 'Left-choroid-plexus', 41: 'Right-Cerebral-White-Matter', 42: 'Right-Cerebral-Cortex',
    43: 'Right-Lateral-Ventricle', 44: 'Right-Inf-Lat-Vent', 46: 'Right-Cerebellum-White-Matter',
    47: 'Right-Cerebellum-Cortex', 49: 'Right-Thalamus', 50: 'Right-Caudate', 51: 'Right-Putamen', 52: 'Right-Pallidum',
    53: 'Right-Hippocampus', 54: 'Right-Amygdala', 58: 'Right-Accumbens-area', 60: 'Right-VentralDC', 62: 'Right-vessel',
    63: 'Right-choroid-plexus', 77: 'WM-hypointensities', 85: 'Optic-Chiasm', 251: 'CC_Posterior', 252: 'CC_Mid_Posterior',
    253: 'CC_Central', 254: 'CC_Mid_Anterior', 255: 'CC_Anterior'}


def labelNames(path):
    """{label: name}: FreeSurferColorLUT.txt next to the file (or one or two folders up, or in $FREESURFER_HOME),
    else the aseg names above."""
    here = os.path.dirname(os.path.abspath(path))
    places = [here, os.path.dirname(here), os.path.dirname(os.path.dirname(here))]
    if os.environ.get('FREESURFER_HOME'):
        places.append(os.environ['FREESURFER_HOME'])
    for d in places:
        p = os.path.join(d, 'FreeSurferColorLUT.txt')
        if os.path.exists(p):
            names = {}
            for line in open(p, encoding='utf-8', errors='replace'):
                parts = line.split()
                if len(parts) >= 2 and parts[0].isdigit():
                    names[int(parts[0])] = parts[1]
            return names
    return dict(ASEG_NAMES)


def labelCrop(labels, wanted):
    """(inside, offset) of the voxels whose label is in `wanted`, cropped to their box (small to store)."""
    inside = np.isin(labels, list(wanted))
    if not inside.any():
        raise ValueError('none of these labels is in the volume')
    idx = np.argwhere(inside)
    lo, hi = idx.min(axis=0), idx.max(axis=0) + 1
    return inside[lo[0]:hi[0], lo[1]:hi[1], lo[2]:hi[2]], lo


def importLabels(outDir, planId, path, wanted, series='planning', names=None, role='other', sourceLabel=None):
    """One extra structure per chosen label (or one for all of them with `names` = {label: name}).  Returns the names."""
    labels, vox2pat = readLabels(path)
    lut = labelNames(path)
    out = []
    for lab in wanted:
        inside, off = labelCrop(labels, [lab])
        name = freeName(outDir, planId, (names or {}).get(lab) or lut.get(int(lab), f'label{int(lab)}'))
        save(outDir, planId, dict(name=name, kind='labels', source=sourceLabel or f'labels {os.path.basename(path)} ({int(lab)})',
                                  role=role, series=series, label=int(lab)),
             dict(inside=inside, offset=off, voxToPatient=vox2pat))
        out.append(name)
    return out


def labelsIn(path):
    """[(label, name, voxels)] of a label volume, background (0) left out."""
    labels, _ = readLabels(path)
    lut = labelNames(path)
    vals, counts = np.unique(labels, return_counts=True)
    return [(int(v), lut.get(int(v), f'label{int(v)}'), int(c)) for v, c in zip(vals, counts) if v != 0]


# ------------------------------------------------------------------------------------------------------ STL
def readStl(path):
    """Triangles (n, 3, 3) of a binary or ASCII STL file."""
    raw = files.readBytes(path)
    if len(raw) >= 84:
        n = struct.unpack('<I', raw[80:84])[0]
        if 84 + 50 * n == len(raw):
            rec = np.frombuffer(raw, dtype=np.dtype([('n', '<f4', 3), ('v', '<f4', (3, 3)), ('a', '<u2')]), count=n, offset=84)
            return rec['v'].astype(float)
    text = raw.decode('ascii', errors='replace')
    v = np.array(re.findall(r'vertex\s+(\S+)\s+(\S+)\s+(\S+)', text), float)
    if not len(v) or len(v) % 3:
        raise ValueError(f'{os.path.basename(path)}: no triangles read')
    return v.reshape(-1, 3, 3)


def meshPlanes(tri, spacing=PLANE_MM):
    """Contours of a closed triangle mesh on the planes z = z0 + k spacing: {z: [polygon (m, 2) in x, y]}.  The
    crossing points are keyed by the mesh edge they lie on, so the segments join into closed loops."""
    pts = tri.reshape(-1, 3)
    key = np.round(pts / 1e-4).astype(np.int64)
    _, vid = np.unique(key, axis=0, return_inverse=True)
    vid = vid.reshape(-1, 3)
    z0 = np.ceil(tri[..., 2].min() / spacing) * spacing
    planes = {}
    for z in np.arange(z0, tri[..., 2].max(), spacing):
        zz = z + 1e-7                                       # never exactly through a vertex
        above = tri[..., 2] > zz
        cross = np.flatnonzero(above.any(axis=1) & ~above.all(axis=1))
        nxt = {}
        for t in cross:
            ends = []
            for a, b in ((0, 1), (1, 2), (2, 0)):
                if above[t, a] != above[t, b]:
                    pa, pb = tri[t, a], tri[t, b]
                    f = (zz - pa[2]) / (pb[2] - pa[2])
                    ends.append((tuple(sorted((int(vid[t, a]), int(vid[t, b])))), pa[:2] + f * (pb[:2] - pa[:2])))
            if len(ends) == 2:
                (ka, pa), (kb, pb) = ends
                nxt.setdefault(ka, []).append((kb, pb)); nxt.setdefault(kb, []).append((ka, pa))
                nxt.setdefault(('p', ka), pa); nxt.setdefault(('p', kb), pb)
        loops, seen = [], set()
        for start in [k for k in nxt if k[0] != 'p']:
            if start in seen:
                continue
            loop, prev, cur = [], None, start
            while cur not in seen:
                seen.add(cur); loop.append(nxt[('p', cur)])
                options = [k for k, _ in nxt[cur] if k != prev]
                if not options:
                    break
                prev, cur = cur, options[0]
            if len(loop) >= 3:
                loops.append(np.array(loop))
        if loops:
            planes[round(float(z), 4)] = loops
    return planes


def importStl(outDir, planId, path, frame='lps', series='planning', role='other', name=None):
    """An STL surface as an extra structure; frame 'lps' (DICOM patient coordinates) or 'ras' (x and y negated)."""
    tri = readStl(path)
    if frame == 'ras':
        tri = tri * np.array([-1.0, -1.0, 1.0])
    planes = meshPlanes(tri)
    if not planes:
        raise ValueError(f'{os.path.basename(path)}: the surface gives no contour')
    arrays = dict(spacing=PLANE_MM, planes=np.array([(z, len(cs)) for z, cs in sorted(planes.items())], float))
    for i, (z, cs) in enumerate(sorted(planes.items())):
        for j, c in enumerate(cs):
            arrays[f'p{i}_{j}'] = c
    name = freeName(outDir, planId, name or os.path.splitext(os.path.basename(path))[0])
    save(outDir, planId, dict(name=name, kind='stl', source=f'STL {os.path.basename(path)} ({frame.upper()})', role=role,
                              series=series, frame=frame), arrays)
    return name


# ------------------------------------------------------------------------------------------------------ drawn
def gridIndexToLeksell(geo):
    """4x4: (array index 0, 1, 2) of a run grid (grid.json) -> Leksell mm."""
    A = np.eye(4)
    if geo.get('dicomAxes'):
        D = np.eye(4); D[:3, :3] = np.array(geo['dicomAxes'], float); D[:3, 3] = geo['dicomOrigin']
        return np.linalg.inv(np.array(geo['leksellToDicom'], float)) @ D
    A[:3, :3] *= float(geo.get('spacing', 1.0)); A[:3, 3] = geo['leksellOrigin']
    return A


def saveDrawn(outDir, planId, name, geo, axis, polygons, role='other'):
    """A structure drawn on slices across array axis `axis` of a run grid: polygons {slice index: [[(a, b), ...]]} in
    the indices of the other two axes (in increasing order).  Stored with its pixel -> Leksell transform (the drawn
    axis last)."""
    others = [a for a in range(3) if a != axis]
    P = np.zeros((4, 4)); P[3, 3] = 1.0
    P[others[0], 0] = P[others[1], 1] = P[axis, 2] = 1.0            # pixel (a, b, slice) -> array index
    pix2lek = gridIndexToLeksell(geo) @ P
    name = freeName(outDir, planId, name)
    save(outDir, planId, dict(name=name, kind='drawn', source='drawn', role=role, axis=int(axis),
                              polygons={str(int(k)): [np.asarray(p, float).tolist() for p in v] for k, v in polygons.items() if v},
                              pixelToLeksell=pix2lek.tolist(), grid=dict(geo)))
    return name


# ------------------------------------------------------------------------------------------------------ into the runs
def planLeksellToDicom(outDir, planId):
    """The plan's Leksell -> DICOM transform as its runs recorded it (grid.json), so no archive is needed."""
    for p in runFolders(outDir, planId):
        try:
            g = readJson(os.path.join(p, 'grid.json'), encoding='utf-8')
        except (OSError, ValueError):
            continue
        if g.get('leksellToDicom'):
            return np.array(g['leksellToDicom'], float)
    return None


def addAll(outDir, planId, names, store=None, leksellToDicom=None, log=print):
    """addToRuns for structures just saved; returns the names that could not be placed (no transform for them)."""
    L2D = leksellToDicom if leksellToDicom is not None else planLeksellToDicom(outDir, planId)
    ms = masks(outDir, planId, L2D, store)
    roles = {r['name']: r.get('role', 'other') for r in records(outDir, planId)}
    missing = []
    for n in names:
        if n in ms:
            addToRuns(outDir, planId, n, ms[n], roles.get(n, 'other'), log)
        else:
            missing.append(n)
    return missing


def runFolders(outDir, planId):
    """Run folders of a plan (plans/<plan>__<profile>, TPS values too; not sums, not unfinished runs)."""
    root = os.path.join(outDir, 'plans')
    out = []
    for d in sorted(os.listdir(root)) if os.path.isdir(root) else []:
        p = os.path.join(root, d)
        if d.endswith(('.partial', '.work')) or not os.path.exists(os.path.join(p, 'grid.json')):
            continue                                       # a run still being written, or stopped
        try:
            with open(os.path.join(p, 'summary.json'), encoding='utf-8') as f:
                res = json.load(f)
        except (OSError, ValueError):
            continue
        if res.get('plan') == planId and not res.get('members') and os.path.exists(os.path.join(p, 'regions.json')):
            out.append(p)
    return out


def addToRuns(outDir, planId, name, mask, role, log=print):
    """Puts one extra structure into every run of the plan: its voxels on the fine grid (where the run kept the dose,
    the dose floor as at the run; every voxel of a TPS-values run, which has no floor and no head grid) and on
    the head grid, appended to regions.npz / regions.json, a row in structures.csv and its curves in dvh.csv.
    Returns the folders done."""
    import csv
    from . import bed as bedmod
    from . import dicomrt, report
    from .planrun import FAR_SPACING
    done = []
    for p in runFolders(outDir, planId):
        geo = readJson(os.path.join(p, 'grid.json'), encoding='utf-8')
        meta = readJson(os.path.join(p, 'regions.json'), encoding='utf-8')
        res = readJson(os.path.join(p, 'summary.json'), encoding='utf-8')
        z = dict(np.load(os.path.join(p, 'regions.npz')))
        label = 'extra:' + name
        keep = [i for i, s in enumerate(meta['structures']) if s.get('key') != label]
        if len(keep) < len(meta['structures']):                 # replaced: drop the old one and renumber
            z = {f'{k}{n}': z[f'{k}{i}'] for k in 'fcw' for n, i in enumerate(keep) if f'{k}{i}' in z}
            meta['structures'] = [meta['structures'][i] for i in keep]
        dose = maps.load(p, 'dose')
        bedA = maps.load(p, 'bed')
        far = np.load(os.path.join(p, meta.get('coarse', 'far.npz')))
        gpValues = res.get('engine') == 'none'              # the RTDOSE as it is: every voxel, no floor
        floor = 0.0 if gpValues else float((res.get('doseSettings') or {}).get('doseFloor', 1.0))
        fine = np.zeros(int(np.prod(geo['shape'])), bool)
        hit = gridInside(mask, geo)
        has = np.asarray(dose)[hit] >= floor if bedA is None or gpValues else np.asarray(bedA)[hit] > 0
        fine[hit[has]] = True                               # where the run kept the BED (as its 2 mm grid counts)
        cut = False
        if gpValues and fine.any():                         # the RTDOSE grid ends inside the structure: partial
            shape = [int(x) for x in geo['shape']]
            kij = np.array(np.unravel_index(np.flatnonzero(fine), shape))
            cut = bool((kij == 0).any() or (kij == (np.array(shape) - 1)[:, None]).any())
        sh = tuple(int(x) for x in far['shape'])
        head = far['head']; notFine = np.flatnonzero(~far['fine'])
        ijk = np.stack(np.unravel_index(head[notFine], sh), 1).astype(float)
        farPts = far['origin'] + ijk * float(far['spacing'])
        lo, hi = boundsOf(mask)
        farIn = np.zeros(len(farPts), bool)
        box = np.flatnonzero(np.all((farPts >= lo - 2) & (farPts <= hi + 2), axis=1))
        farIn[box] = np.asarray(mask.inside(farPts[box]), bool)
        from .planrun import cellShares
        bits = np.asarray(far['coveredBits'])[notFine] if 'coveredBits' in far.files else np.zeros(len(notFine), np.uint32)
        share = cellShares(farPts, farIn, bits, mask.inside, lo, hi)      # a cell covered in part: its own share
        farIn = share > 0
        n = len(meta['structures'])
        z[f'f{n}'], z[f'c{n}'], z[f'w{n}'] = np.flatnonzero(fine), notFine[farIn], share[farIn].astype(np.float32)
        meta['structures'].append(dict(label=label, name=name, role=role, key=label, source='extra',
                                       contourMm3=float(getattr(mask, 'volumeMm3', np.nan)), rx=None, rxIso=None,
                                       **({'cutByGrid': cut} if gpValues else {})))
        with files.atomic(os.path.join(p, 'regions.npz'), 'wb') as f:          # whole files only: the Output tab reads them
            np.savez_compressed(f, **z)
        with files.atomic(os.path.join(p, 'regions.json'), 'w', encoding='utf-8') as f:
            json.dump(meta, f, indent=1, default=float)
        voxel = float(meta['fineMm3'])
        d = np.concatenate([np.asarray(dose)[fine], np.asarray(far['dose'])[notFine[farIn]]]).astype(float)
        if len(d):
            ab = float((res.get('settings') or {}).get('alphaBeta', bedmod.DEFAULTS['alphaBeta']))
            b = (np.concatenate([np.asarray(bedA)[fine], np.asarray(far['bed'])[notFine[farIn]]]).astype(float)
                 if bedA is not None else np.full(len(d), np.nan))
            w = np.concatenate([np.full(int(fine.sum()), voxel), FAR_SPACING ** 3 * share[farIn]])
            sf = bedmod.sfed(b, ab)
            row = dicomrt.structureRow(label, role, 'extra', getattr(mask, 'volumeMm3', np.nan), d, b, sf, w, int(fine.sum()))
            sp = os.path.join(p, 'structures.csv')
            rows = files.readCsv(sp, encoding='utf-8') if os.path.exists(sp) else []
            rows = [r for r in rows if r.get('structure') != label] + [{k: str(v) for k, v in row.items()}]
            fields = list(dict.fromkeys(k for r in rows for k in r))
            with files.atomic(sp, 'w', newline='', encoding='utf-8') as f:
                wr = csv.DictWriter(f, fieldnames=fields); wr.writeheader(); wr.writerows(rows)
            dp = os.path.join(p, 'dvh.csv')
            lines = [ln for ln in files.readText(dp, encoding='utf-8').splitlines() if not ln.startswith(report.csvField(label) + ',')] \
                if os.path.exists(dp) else ['structure,metric,level,volume_mm3']
            for metric, values in (('dose', d), ('bed', b), ('sfed', sf)):
                if np.isfinite(values).all():
                    lines += report.dvhLines(label, metric, values, w)
            with files.atomic(dp, 'w', encoding='utf-8') as f:
                f.write('\n'.join(lines) + '\n')
        os.utime(os.path.join(p, 'summary.json'))               # the Output tab's cache is keyed by its time: refresh
        log(f'{os.path.basename(p)}: {label} {int(fine.sum())} fine voxels, {int(farIn.sum())} head-grid points')
        done.append(p)
    return done
