# Copyright (C) 2026 Alperen Sözer
# SPDX-License-Identifier: AGPL-3.0-or-later
# Free software under the GNU Affero General Public License, version 3 or later (LICENSE); commercial licence: COMMERCIAL.md.
"""The TPS DICOM-RT exports: RTPLAN shots, RTDOSE grid, RTSTRUCT structures, in DICOM patient coordinates.

Per shot a TPS RTPLAN carries the isocentre (ControlPoint 0 IsocenterPosition), the beam-on time in minutes
(BeamMeterset, PrimaryDosimeterUnit MINUTE), the focus dose rate of that shot (DoseRateSet, Gy/min, output factors
and attenuation included), the gamma angle (FixationDevicePitchAngle of its patient setup) and the dose it gives at
the plan's dose specification point (BeamDose).  It does not carry the sector collimators (BeamLimitingDevice is a
placeholder) or the calibration dose rate.
"""
import numpy as np
import pydicom
from matplotlib.path import Path


def readShots(ds):
    """One dict per beam with a positive beam-on time, in BeamNumber order; 'gammaGiven' False where the RTPLAN gives
    no gamma angle for the shot (90 degrees taken).  An error for a beam whose meterset is not in minutes."""
    beams = {int(b.BeamNumber): b for b in ds.BeamSequence}
    for n, b in beams.items():
        unit = str(b.get('PrimaryDosimeterUnit', '') or '').strip().upper()
        if unit and unit != 'MINUTE':
            raise ValueError(f'RTPLAN beam {n}: PrimaryDosimeterUnit {unit!r}; BEDMAP reads the beam-on time in minutes')
    gammaOfSetup = {}
    for ps in ds.get('PatientSetupSequence', []):
        pitch = [float(f.FixationDevicePitchAngle) for f in ps.get('FixationDeviceSequence', []) if 'FixationDevicePitchAngle' in f]
        gammaOfSetup[int(ps.PatientSetupNumber)] = pitch[0] if pitch else None
    refs = {int(rb.ReferencedBeamNumber): rb for fg in ds.FractionGroupSequence for rb in fg.ReferencedBeamSequence}
    shots = []
    for n in sorted(beams):
        b = beams[n]
        cp = b.ControlPointSequence[0]
        g = gammaOfSetup.get(int(b.get('ReferencedPatientSetupNumber', 1)))
        s = dict(beam=n, name=str(b.get('BeamName', n)), isoDicom=np.array(cp.IsocenterPosition, float),
                 minutes=float(b.FinalCumulativeMetersetWeight), rateAtFocus=float(cp.DoseRateSet),
                 gamma=90.0 if g is None else g, gammaGiven=g is not None)
        rb = refs.get(n)
        if rb is not None and rb.get('BeamMeterset') is not None:     # optional (type 3): else the control points' weight
            s['minutes'] = float(rb.BeamMeterset)
        if s['minutes'] > 0:
            shots.append(s)
    return shots


def readPlan(path):
    """An RTPLAN file: software, label, frame of reference, the structure set it refers to, the prescriptions of its
    dose references and its shots (readShots)."""
    ds = pydicom.dcmread(path)
    return dict(path=path, software=str(ds.get('SoftwareVersions', '')), label=str(ds.get('RTPlanLabel', '')),
                frameOfReference=str(ds.FrameOfReferenceUID),
                referencedStructureSet=str(ds.ReferencedStructureSetSequence[0].ReferencedSOPInstanceUID),
                prescriptionGy=[float(d.get('TargetPrescriptionDose', 0)) for d in ds.get('DoseReferenceSequence', [])],
                shots=readShots(ds))


def gridGeometry(ds):
    """(origin, M) of an RTDOSE dataset: voxel (k, i, j) sits at origin + M @ (k, i, j)."""
    iop = np.array(ds.ImageOrientationPatient, float); r, c = iop[:3], iop[3:]
    ps = [float(x) for x in ds.PixelSpacing]; g = np.atleast_1d(np.array(ds.get('GridFrameOffsetVector', [0.0]), float))
    step = g[1] - g[0] if len(g) > 1 else float(ds.get('SliceThickness') or 1.0)          # one frame: its thickness
    if len(g) > 2 and not np.allclose(np.diff(g), step, atol=1e-3 * max(abs(step), 1.0)):
        raise ValueError('RTDOSE frames not evenly spaced (GridFrameOffsetVector)')
    return np.array(ds.ImagePositionPatient, float), np.column_stack([np.cross(r, c) * step, c * ps[0], r * ps[1]])


CODECS = {                       # compressed transfer syntaxes -> the imagecodecs decoder of their frames
    '1.2.840.10008.1.2.4.57': 'ljpeg', '1.2.840.10008.1.2.4.70': 'ljpeg',          # JPEG Lossless
    '1.2.840.10008.1.2.4.50': 'jpeg8', '1.2.840.10008.1.2.4.51': 'jpeg8',          # JPEG baseline / extended
    '1.2.840.10008.1.2.4.80': 'jpegls', '1.2.840.10008.1.2.4.81': 'jpegls',        # JPEG-LS
    '1.2.840.10008.1.2.4.90': 'jpeg2k', '1.2.840.10008.1.2.4.91': 'jpeg2k',        # JPEG 2000
}


def pixels(ds):
    """The stored pixel values of a DICOM image (frames, rows, columns or rows, columns), as pydicom gives them; when
    pydicom has no decoder for a compressed image (python-gdcm and pylibjpeg are not installed for every Python),
    the frames are decoded with imagecodecs and the stored bits and sign applied as pydicom does."""
    try:
        return ds.pixel_array
    except Exception as first:  # noqa: BLE001  (no plugin for this transfer syntax)
        ts = str(getattr(getattr(ds, 'file_meta', None), 'TransferSyntaxUID', ''))
        if ts not in CODECS:
            raise
        try:
            return decodeFrames(ds, ts)
        except ImportError:
            raise first from None


def decodeFrames(ds, ts):
    """pixels() through imagecodecs."""
    import imagecodecs
    from pydicom.encaps import generate_frames
    n = int(getattr(ds, 'NumberOfFrames', 1) or 1)
    decode = getattr(imagecodecs, CODECS[ts] + '_decode')
    frames = [np.asarray(decode(f)) for f in generate_frames(ds.PixelData, number_of_frames=n)]
    a = np.stack(frames) if n > 1 else frames[0]
    bits, stored = int(ds.BitsAllocated), int(getattr(ds, 'BitsStored', ds.BitsAllocated))
    if int(getattr(ds, 'PixelRepresentation', 0)) == 1:              # two's complement in `stored` bits
        a = a.astype(np.int64) & ((1 << stored) - 1)
        a = np.where(a >= 1 << (stored - 1), a - (1 << stored), a).astype(f'int{bits}')
    elif a.dtype != np.dtype(f'uint{bits}') and int(getattr(ds, 'SamplesPerPixel', 1)) == 1:
        a = a.astype(f'uint{bits}')
    return a


def dicomDate(v):
    """A DICOM date (YYYYMMDD...) as YYYY-MM-DD, or '' when it is not one."""
    v = str(v or '')
    return f'{v[:4]}-{v[4:6]}-{v[6:8]}' if len(v) >= 8 and v[:8].isdigit() else ''


def fractionsPlanned(ds):
    """The planned number of fractions of an RTPLAN (1 when it does not say)."""
    try:
        return int(ds.FractionGroupSequence[0].NumberOfFractionsPlanned or 1)
    except (AttributeError, IndexError, TypeError, ValueError):
        return 1


def stackMatrix(first, last, n):
    """Voxel (column, row, slice, 1) -> DICOM patient position (mm) of a stack of n slices, 4 x 4, from the headers of
    its first and last slice."""
    ipp0 = np.array(first.ImagePositionPatient, float); ippN = np.array(last.ImagePositionPatient, float)
    iop = np.array(first.ImageOrientationPatient, float); ps = [float(x) for x in first.PixelSpacing]
    D = np.eye(4)
    D[:3, 0] = ps[1] * iop[:3]; D[:3, 1] = ps[0] * iop[3:]
    D[:3, 2] = (ippN - ipp0) / (n - 1); D[:3, 3] = ipp0
    return D


def readDose(path):
    """(dose in Gy (k, i, j), origin, M, dataset).  An error for a dose not in Gy or not the whole plan's (DoseUnits,
    DoseSummationType, when given)."""
    ds = pydicom.dcmread(path)
    units = str(ds.get('DoseUnits', '') or '').strip().upper()
    if units and units != 'GY':
        raise ValueError(f'{path}: DoseUnits {units!r}; BEDMAP reads an RTDOSE in Gy')
    summed = str(ds.get('DoseSummationType', '') or '').strip().upper()
    if summed and summed != 'PLAN':
        raise ValueError(f"{path}: DoseSummationType {summed!r}; BEDMAP compares the whole plan's dose (PLAN)")
    origin, M = gridGeometry(ds)
    v = pixels(ds)
    v = v[None] if v.ndim == 2 else v                        # one frame: pydicom gives (rows, columns)
    return v.astype(np.float64) * float(ds.DoseGridScaling), origin, M, ds


def affine(x, y, z, M, t, out=None):
    """(x, y, z) @ M.T + t as explicit sums, column by column: element by element, so the same bits for any number of
    rows (a matrix product may round differently with the row count, e.g. Apple's Accelerate)."""
    out = np.empty((len(x), 3)) if out is None else out
    for c in range(3):
        out[:, c] = x * M[c, 0] + y * M[c, 1] + z * M[c, 2] + t[c]
    return out


def gridPoints(shape, origin, M, piece=2_000_000, out=None):
    """Voxel centres of a grid, in (k, i, j) order; built a few planes at a time (the same numbers, less memory), into
    `out` when given (an (n, 3) float64 array, e.g. a file-backed one)."""
    plane = int(shape[1]) * int(shape[2])
    out = np.empty((int(shape[0]) * plane, 3)) if out is None else out
    step = max(1, piece // max(plane, 1))
    for k0 in range(0, int(shape[0]), step):
        k1 = min(int(shape[0]), k0 + step)
        kk, ii, jj = np.meshgrid(np.arange(k0, k1), np.arange(shape[1]), np.arange(shape[2]), indexing='ij')
        affine(kk.ravel(), ii.ravel(), jj.ravel(), M, origin, out[k0 * plane:k1 * plane])
    return out


def gridRows(shape, origin, M, a, b):
    """Rows a to b of gridPoints(shape, origin, M), made from the planes that hold them (the same numbers)."""
    plane = int(shape[1]) * int(shape[2])
    k0, k1 = a // plane, -(-b // plane)
    kk, ii, jj = np.meshgrid(np.arange(k0, k1), np.arange(shape[1]), np.arange(shape[2]), indexing='ij')
    return affine(kk.ravel(), ii.ravel(), jj.ravel(), M, origin)[a - k0 * plane:b - k0 * plane]


SINGLE_PLANE_MM = 1.0      # mm: the thickness of a structure drawn on one plane only (a slab about that plane)
PLANE_TOLERANCE_MM = 0.05  # mm: contours whose planes lie this close are one plane (a contour and its hole, two islands)


def planeKeys(zs):
    """The plane of each contour, from the contours' plane coordinates zs: contours within PLANE_TOLERANCE_MM of the
    lowest of their group are one plane, keyed by that lowest coordinate rounded to 0.01 mm.  Rounding each contour on its
    own would split one plane in two where its coordinate falls on a rounding boundary (x.xx5 mm with a little noise)."""
    zs = np.asarray(zs, float)
    out = [0.0] * len(zs)
    start = None
    for i in np.argsort(zs, kind='stable'):
        if start is None or zs[i] - start > PLANE_TOLERANCE_MM:
            start = float(zs[i]); key = round(start, 2)
        out[i] = key
    return out


class ContourMask:
    """An RTSTRUCT structure tested exactly: each point goes to the nearest contour plane (within half the plane
    spacing) and is tested against that plane's polygons.  The structure ends at its first and last contour planes (no
    half plane spacing beyond them); a structure of one plane is that plane's slab of
    SINGLE_PLANE_MM.  The planes may be oblique (contours drawn on a tilted image series): their common normal comes
    from the contours (Newell's method), and points are compared in the plane's own coordinates; for axial planes these
    are x, y and z as they are."""

    def __init__(self, contours, name=''):
        self.name = name
        n = np.zeros(3)
        for c in contours:                                   # Newell normal, summed over the contours with one sign
            m = np.cross(c, np.roll(c, -1, axis=0)).sum(axis=0)
            n += m if m @ n >= 0 else -m
        n = n / np.linalg.norm(n) if np.linalg.norm(n) > 0 else np.array([0.0, 0.0, 1.0])
        if n[np.argmax(np.abs(n))] < 0:
            n = -n
        u = np.array([1.0, 0.0, 0.0]) if abs(n[0]) < 0.9 else np.array([0.0, 1.0, 0.0])
        u = u - (u @ n) * n; u /= np.linalg.norm(u); v = np.cross(n, u)
        self.basis = np.stack([u, v, n])                     # rows: in-plane u, v and the normal
        qs = [c @ self.basis.T for c in contours]
        key = planeKeys([float(q[:, 2].mean()) for q in qs])
        self.planes = {}
        for q, z in zip(qs, key, strict=True):
            self.planes.setdefault(z, []).append(Path(q[:, :2]))
        self.zs = np.array(sorted(self.planes))
        self.spacing = float(np.median(np.diff(self.zs))) if len(self.zs) > 1 else SINGLE_PLANE_MM
        areas = {}                                           # even-odd: a contour inside another is a hole
        for z, polys in self.planes.items():
            areas[z] = 0.0
            for i, poly in enumerate(polys):
                q = poly.vertices
                a = 0.5 * abs(np.dot(q[:, 0], np.roll(q[:, 1], -1)) - np.dot(q[:, 1], np.roll(q[:, 0], -1)))
                depth = sum(bool(o.contains_point(q[0])) for j, o in enumerate(polys) if j != i)
                areas[z] += a if depth % 2 == 0 else -a
        ends = 0.0 if len(self.zs) == 1 else 0.5 * (areas[self.zs[0]] + areas[self.zs[-1]])
        self.volumeMm3 = (sum(areas.values()) - ends) * self.spacing      # the end planes' half slabs left out
        self.zLo, self.zHi = ((self.zs[0] - 0.5 * self.spacing, self.zs[-1] + 0.5 * self.spacing) if len(self.zs) == 1
                              else (float(self.zs[0]), float(self.zs[-1])))
        verts = np.concatenate([poly.vertices for polys in self.planes.values() for poly in polys])
        self.box = (np.r_[verts.min(axis=0), self.zLo - 1e-3] - 1e-3,     # a little wider than the test below: the box
                    np.r_[verts.max(axis=0), self.zHi + 1e-3] + 1e-3)     # only leaves out points that test outside anyway

    def inside(self, points):
        """True for the points (n, 3, DICOM mm) inside the structure: in the plane coordinates each point goes to the
        nearest contour plane within half the plane spacing and is tested against that plane's polygons by the even-odd
        rule (a contour inside another is a hole).  Points outside the structure's box are left out before the test."""
        p = np.asarray(points, float)
        out = np.zeros(len(p), bool)
        lo, hi = self.box
        # first, cheaply, the points near the box: its eight corners carried back into the points' own axes give a box
        # there that holds it (a millimetre wider); only those points go into the plane coordinates and the test
        corners = np.array([[a[0], b[1], c[2]] for a in (lo, hi) for b in (lo, hi) for c in (lo, hi)]) @ self.basis
        pLo, pHi = corners.min(axis=0) - 1.0, corners.max(axis=0) + 1.0
        keep = (p[:, 0] >= pLo[0]) & (p[:, 0] <= pHi[0])
        for k in (1, 2):
            keep &= (p[:, k] >= pLo[k]) & (p[:, k] <= pHi[k])
        rough = np.flatnonzero(keep)
        if not len(rough):
            return out
        q = p[rough] @ self.basis.T
        ok = np.all((q >= lo) & (q <= hi), axis=1)
        cand = rough[ok]
        if not len(cand):
            return out
        out[cand] = self.insideOf(q[ok])
        return out

    def insideOf(self, p):
        """inside() of points already in the plane coordinates."""
        out = np.zeros(len(p), bool)
        k = np.clip(np.searchsorted(self.zs, p[:, 2]), 0, len(self.zs) - 1)
        k = np.where((k > 0) & (np.abs(self.zs[np.maximum(k - 1, 0)] - p[:, 2]) < np.abs(self.zs[k] - p[:, 2])), k - 1, k)
        near = (np.abs(self.zs[k] - p[:, 2]) <= 0.5 * self.spacing + 1e-6) & (p[:, 2] >= self.zLo - 1e-6) & (p[:, 2] <= self.zHi + 1e-6)
        idx = np.flatnonzero(near)                       # the points by plane: sorted once (stable: each plane's
        order = np.argsort(k[idx], kind='stable')        # points in their own order), not a mask per plane
        idx = idx[order]
        cut = np.searchsorted(k[idx], np.arange(len(self.zs) + 1))
        for i, z in enumerate(self.zs):
            sel = idx[cut[i]:cut[i + 1]]
            if len(sel):
                hit = np.zeros(len(sel), bool)
                for poly in self.planes[z]:
                    hit ^= poly.contains_points(p[sel, :2])
                out[sel] = hit
        return out


def structureMasks(path, skipStar=True):
    """{name: ContourMask} of the structures of an RTSTRUCT file (the TPS's own '*' objects skipped)."""
    ds = pydicom.dcmread(path)
    names = {int(r.ROINumber): str(r.ROIName) for r in ds.StructureSetROISequence}
    out = {}
    for rc in ds.ROIContourSequence:
        name = names[int(rc.ReferencedROINumber)]
        if skipStar and name.startswith('*'):
            continue
        cs = [np.array(c.ContourData, float).reshape(-1, 3) for c in rc.get('ContourSequence', []) if int(c.NumberOfContourPoints) >= 3]
        if cs:
            out[name] = ContourMask(cs, name)
    return out


EDGE_MM = 1e-3            # pixels: points this close to an archive outline are tested by their distance to it


class VolumeMask:
    """A target volume of the .lgp archive, tested exactly: a Leksell point is carried into the stack's pixel space and
    tested on its slice.  A volume may be drawn on some slices only (its RTSTRUCT
    export holds every slice); a slice between two drawn ones is filled by shape-based interpolation, the
    signed in-plane distances to the two neighbouring contours blended linearly along z (Raya and Udupa 1990).  The
    volume ends at its first and last drawn slices (no half slice beyond them); a volume drawn on
    one slice is that slice."""

    def __init__(self, volume, registrationMatrix):
        self.name = volume['name']
        self.classification = volume.get('classification')
        self.pixelToLeksell = np.array(registrationMatrix, float)
        self.leksellToPixel = np.linalg.inv(self.pixelToLeksell)
        self.polygons = {}
        for r in volume['regions']:
            self.polygons.setdefault(r['slice'], []).append(np.array(r['vertices'], float))
        self.slices = np.array(sorted(self.polygons))
        self.lo = lo = np.min([v.min(axis=0) for vs in self.polygons.values() for v in vs], axis=0)
        self.hi = hi = np.max([v.max(axis=0) for vs in self.polygons.values() for v in vs], axis=0)
        gx, gy = np.meshgrid(np.arange(np.floor(lo[0]), np.ceil(hi[0]) + 1), np.arange(np.floor(lo[1]), np.ceil(hi[1]) + 1))
        grid = np.stack([gx.ravel(), gy.ravel()], 1)            # pixel centres of the bounding box, every slice in range
        counts = [int(self._insidePixel(grid, np.full(len(grid), float(z))).sum()) for z in range(self.slices[0], self.slices[-1] + 1)]
        n = sum(counts) - (0.5 * (counts[0] + counts[-1]) if len(counts) > 1 else 0.0)     # the end slices' outer halves out
        self.volumeMm3 = float(n * abs(np.linalg.det(self.pixelToLeksell[:3, :3])))
        self.zLo, self.zHi = ((self.slices[0] - 0.5, self.slices[-1] + 0.5) if self.slices[0] == self.slices[-1]
                              else (float(self.slices[0]), float(self.slices[-1])))

    def _signedDistance(self, z, xy):
        """In-plane distance (pixels) of xy to the contours of drawn slice z; negative inside."""
        d = np.full(len(xy), np.inf); inside = np.zeros(len(xy), bool)
        for v in self.polygons[z]:
            inside ^= Path(v).contains_points(xy)            # even-odd: a contour inside another is a hole
            a, b = v, np.roll(v, -1, axis=0)
            for i in range(0, len(xy), 4096):
                p = xy[i:i + 4096, None, :]
                ab = b - a; t = np.clip(((p - a) * ab).sum(-1) / np.maximum((ab * ab).sum(-1), 1e-12), 0, 1)
                d[i:i + 4096] = np.minimum(d[i:i + 4096], np.linalg.norm(p - (a + t[..., None] * ab), axis=-1).min(1))
        return np.where(inside, -d, d)

    def _insidePixel(self, xy, zf):
        """Inside test in pixel coordinates (xy, fractional slice zf): on a drawn slice the signed distance to its
        outline, between two drawn slices the two distances interpolated linearly."""
        out = np.zeros(len(xy), bool)
        k = np.rint(zf).astype(int)
        drawn = np.isin(k, self.slices)
        for z in np.unique(k[drawn]):                     # a drawn slice: its outline (even-odd); the distance only
            sel = np.flatnonzero(k == z)                  # near the outline, where a point on it counts as inside
            hit = np.zeros(len(sel), bool); near = np.zeros(len(sel), bool)
            for v in self.polygons[z]:
                path = Path(v)
                hit ^= path.contains_points(xy[sel])
                near |= path.contains_points(xy[sel], radius=EDGE_MM) != path.contains_points(xy[sel], radius=-EDGE_MM)
            check = np.flatnonzero(near)
            if len(check):
                hit[check] = self._signedDistance(z, xy[sel[check]]) <= 0
            out[sel] = hit
        between = ~drawn & (k > self.slices[0]) & (k < self.slices[-1])
        for z in np.unique(k[between]):
            sel = np.flatnonzero(k == z)
            j = np.searchsorted(self.slices, z); z0, z1 = self.slices[j - 1], self.slices[j]
            t = (z - z0) / (z1 - z0)
            out[sel] = (1 - t) * self._signedDistance(z0, xy[sel]) + t * self._signedDistance(z1, xy[sel]) <= 0
        return out

    def inside(self, pointsLeksell):
        """True for the points (n, 3, Leksell mm) inside the volume; only those within the drawn slices and the
        outline's box are tested."""
        p = np.asarray(pointsLeksell, float)
        pix = p @ self.leksellToPixel[:3, :3].T + self.leksellToPixel[:3, 3]
        out = np.zeros(len(p), bool)
        cand = np.flatnonzero((pix[:, 2] >= self.zLo - 1e-6) & (pix[:, 2] <= self.zHi + 1e-6)
                              & np.all(pix[:, :2] >= self.lo - 1, axis=1) & np.all(pix[:, :2] <= self.hi + 1, axis=1))
        if len(cand):
            out[cand] = self._insidePixel(pix[cand, :2], pix[cand, 2])
        return out


def archiveMasks(plan):
    """{volume name: VolumeMask} of the archive's target volumes drawn on a registered stack."""
    return {v['name']: VolumeMask(v, plan['registrations'][v['stack']]['matrix'])
            for v in plan['volumes'] if v['regions'] and v['stack'] in plan['registrations']}


def atLeast(values, volumes, fraction):
    """The largest value that at least `fraction` of the volume receives or more (D98: fraction 0.98), the values
    standing for the given volumes: with the values sorted and c the cumulative share of the volume, the value at the
    first place where c exceeds 1 - fraction (the shares rounded to 12 digits, so that 1 - 0.98 is 0.02)."""
    v = np.asarray(values, float); w = np.asarray(volumes, float)
    order = np.argsort(v, kind='stable')
    cw = np.round(np.cumsum(w[order]) / w.sum(), 12)
    return float(v[order][min(int(np.searchsorted(cw, round(1.0 - float(fraction), 12), side='right')), len(v) - 1)])


def structureRow(name, role, source, contourMm3, d, b, sf, w, voxels, protraction=float('nan'), **more):
    """One structure's row of structures.csv (the run's, the session sum's and an extra structure's alike): dose d, BED b
    and SFED sf of its points with the volumes w (mm3; the first `voxels` of them fine voxels, the rest the 2 mm grid's
    cells), its contour volume; `more` (e.g. tissue, alphaBeta) after the source.  NaN SFED values are left out of the SFED
    minimum and maximum (the dose and BED statistics take every value)."""
    sd, sb = weightedStats(d, w, levels=(10, 12)), weightedStats(b, w)
    sf = np.asarray(sf, float); w = np.asarray(w, float)
    finite = np.isfinite(sf)
    return dict(structure=name, role=role, source=source, **more, contourMm3=float(contourMm3), volumeMm3=sd['volumeMm3'],
                voxels=int(voxels), coarseMm3=float(w[int(voxels):].sum()), Dmin=sd['min'], Dmean=sd['mean'], Dmax=sd['max'],
                D98=sd['D98'], D2=sd['D2'], V10mm3=sd['V10'], V12mm3=sd['V12'], BEDmin=sb['min'], BEDmean=sb['mean'],
                BEDmax=sb['max'], SFEDmin=float(sf[finite].min()) if finite.any() else float('nan'),
                SFEDmean=float((sf * w).sum() / w.sum()), SFEDmax=float(sf[finite].max()) if finite.any() else float('nan'),
                protraction=float(protraction))


def weightedStats(values, volumesMm3, levels=()):
    """Statistics of values that stand for different volumes (two grids): min, mean, max, D98, D50, D2 (the dose at
    least 98 / 50 / 2 % of the volume receives) and V<level> in mm3."""
    v = np.asarray(values, float); w = np.asarray(volumesMm3, float)
    if not len(v):
        return {}
    out = dict(n=int(len(v)), volumeMm3=float(w.sum()), min=float(v.min()), mean=float((v * w).sum() / w.sum()),
               max=float(v.max()), D98=atLeast(v, w, 0.98), D50=atLeast(v, w, 0.5), D2=atLeast(v, w, 0.02))
    for lv in levels:
        out[f'V{lv:g}'] = float(w[v >= lv].sum())
    return out
