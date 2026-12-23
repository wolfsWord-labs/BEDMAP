# Copyright (C) 2026 Alperen Sözer
# SPDX-License-Identifier: AGPL-3.0-or-later
# Free software under the GNU Affero General Public License, version 3 or later (LICENSE); commercial licence: COMMERCIAL.md.
"""Orientation of the Leksell frame in an MR series (DICOM patient coordinates), from the rods of the MR indicator.

The Leksell MR indicator (an N-localiser) has, on each lateral plate, two rods parallel to the frame z axis and one
diagonal rod between them; in an axial slice they are bright dots outside the head.  Per slice the dots in the outer
lateral bands of the image are found (small bright connected blobs).  On each side a 3-D line is found for each of the
two vertical rods: of all lines through two dots (at least 30 mm apart, within ~18 degrees of the DICOM z axis), the
one whose inliers (within 0.8 mm, spanning at least 60 mm or 80 % of the series) fall on the most distinct slices -
a rod gives one dot per slice, tissue does not - then the smaller inlier rms.  Every pair of dots is tried, so the
result is deterministic.  A least-squares line is fitted to each rod's inliers.  The mean rod direction is the frame
z axis; the normal of the plane through the two rods of a plate is the x axis.  With three rods (the fourth outside
the field of view) z comes from the three, x from the complete plate.

A fit is accepted when the rod rms is below 0.6 mm and the plates are 187-193 mm apart (nominal 190 mm).  The outer
band is 14 mm wide; when the head sits off the image centre the rods fall farther in, and bands of 18, 22 and 26 mm
are tried in turn if the narrower band gives no accepted fit.

Only the orientation is measured: the vertical rods do not tell where the frame's origin is.  A plan without its
archive takes the origin from the Leksell coordinates of its shots (dicomplan.py).
"""
import json
import os
import threading
import time

import numpy as np
from scipy import ndimage

from . import dicomrt, files
from .files import readJson, readJsonShared
from .skull import ALIGNED   # Leksell x, y, z along DICOM x, -y, -z for an upright frame

BANDS_MM = (14.0, 18.0, 22.0, 26.0)
ROD_TOL_MM = 0.8
ROD_RMS_MM = 0.6
PLATES_MM = (187.0, 193.0)


def sortedSlices(datasets):
    """The image slices (those with ImagePositionPatient), sorted by z."""
    sl = [s for s in datasets if hasattr(s, 'ImagePositionPatient')]
    sl.sort(key=lambda s: float(s.ImagePositionPatient[2]))
    return sl


def dots(s, bandMm):
    """Bright small blobs in the outer lateral bands of one slice: [(side, position)]."""
    im = dicomrt.pixels(s).astype(float)
    ps = np.array(s.PixelSpacing, float); ipp = np.array(s.ImagePositionPatient, float)
    iop = np.array(s.ImageOrientationPatient, float); r, c = iop[:3], iop[3:]
    nb = int(round(bandMm / ps[1]))
    out = []
    for side, cols in (('R', slice(0, nb)), ('L', slice(im.shape[1] - nb, im.shape[1]))):
        sub = im[:, cols]
        thr = max(np.percentile(im, 99.0), 0.5 * sub.max())
        lab, n = ndimage.label(sub > thr)
        for k in range(1, n + 1):
            yy, xx = np.nonzero(lab == k)
            if not (1 <= len(yy) <= 60):
                continue
            w = sub[yy, xx]; cy = (yy * w).sum() / w.sum(); cx = (xx * w).sum() / w.sum() + (cols.start or 0)
            out.append((side, ipp + r * cx * ps[1] + c * cy * ps[0]))
    return out


def fitLine(P):
    """(centre, direction with positive z, rms distance) of the least-squares line through P."""
    m = P.mean(axis=0); _, _, vt = np.linalg.svd(P - m)
    d = vt[0] * np.sign(vt[0][2] if vt[0][2] != 0 else 1)
    res = np.linalg.norm((P - m) - np.outer((P - m) @ d, d), axis=1)
    return m, d, float(np.sqrt((res ** 2).mean()))


def rodLine(P, minSpan, tol=ROD_TOL_MM, maxPairs=200000):
    """Inlier mask of the best rod line among the dots P (see the module text), or None."""
    n = len(P)
    _, sIdx = np.unique(np.round(P[:, 2], 1), return_inverse=True)
    S = np.zeros((n, sIdx.max() + 1)); S[np.arange(n), sIdx] = 1.0          # dot -> slice
    ii, jj = np.triu_indices(n, 1)
    d = P[jj] - P[ii]; L = np.linalg.norm(d, axis=1)
    ok = (L >= 30) & (np.abs(d[:, 2]) >= 0.95 * L)
    ii, jj, d, L = ii[ok], jj[ok], d[ok], L[ok]
    if len(ii) > maxPairs:                                                  # the longest pairs
        k = np.argsort(-L)[:maxPairs]; ii, jj, d, L = ii[k], jj[k], d[k], L[k]
    if not len(ii):
        return None
    u = d / L[:, None]
    best, bestKey = None, None
    for a in range(0, len(ii), 2000):
        A = P[ii[a:a + 2000]]; U = u[a:a + 2000]
        V = P[None, :, :] - A[:, None, :]
        proj = np.einsum('cnk,ck->cn', V, U)
        r = np.linalg.norm(V - proj[:, :, None] * U[:, None, :], axis=2)   # distance of every dot to every line
        inl = r < tol
        z = np.where(inl, P[None, :, 2], np.nan)
        span = np.nanmax(z, axis=1) - np.nanmin(z, axis=1)
        score = ((inl.astype(float) @ S) > 0).sum(axis=1)
        rms = np.sqrt(np.where(inl, r ** 2, 0).sum(axis=1) / np.maximum(inl.sum(axis=1), 1))
        score = np.where(span >= minSpan, score, 0)
        for c in np.flatnonzero(score == score.max()):
            key = (score[c], -rms[c])
            if score[c] > 0 and (bestKey is None or key > bestKey):
                best, bestKey = inl[c].copy(), key
    return best


def frameFromSlices(sl, bandMm):
    """Frame fit of one series for one band width: frame axes R (columns x, y, z as DICOM vectors), angles, rod rms and
    plate separation; None with fewer than three rods or the plates outside PLATES_MM."""
    pts = [(sd, p) for s in sl for sd, p in dots(s, bandMm)]
    zAll = [float(s.ImagePositionPatient[2]) for s in sl]
    minSpan = min(60.0, 0.8 * (max(zAll) - min(zAll)))
    fits = {}
    for side in 'RL':
        P = np.array([p for sd, p in pts if sd == side])
        for k in range(2):
            if len(P) < 10:
                break
            inl = rodLine(P, minSpan)
            if inl is None or inl.sum() < 10:
                break
            fits[(side, k)] = fitLine(P[inl]); P = P[~inl]
    full = [sd for sd in 'RL' if (sd, 1) in fits]
    if len(fits) < 3 or not full:
        return None
    for side in full:                                       # anterior rod first
        a, b = fits[(side, 0)], fits[(side, 1)]
        if a[0][1] > b[0][1]:
            fits[(side, 0)], fits[(side, 1)] = b, a
    z = np.mean([f[1] for f in fits.values()], axis=0); z /= np.linalg.norm(z)
    plates = []
    for side in full:
        a, b = fits[(side, 0)][0], fits[(side, 1)][0]
        n = np.cross(z, b - a); n /= np.linalg.norm(n); plates.append(n * np.sign(n[0]))
    x = np.mean(plates, axis=0); x -= z * (x @ z); x /= np.linalg.norm(x)
    y = np.cross(z, x)
    R = np.c_[x, y, z]
    if len(full) == 2:
        sep = np.linalg.norm(fits[('R', 0)][0][[0]] - fits[('L', 0)][0][[0]])
    else:
        lone = fits[('L' if full[0] == 'R' else 'R', 0)][0]
        mate = min((fits[(full[0], k)][0] for k in range(2)), key=lambda m: abs(m[1] - lone[1]))
        sep = abs((lone - mate) @ x)
    if not PLATES_MM[0] < sep < PLATES_MM[1]:
        return None
    return dict(nSlices=len(sl), pitchDeg=np.degrees(np.arctan2(z[1], z[2])), rollDeg=np.degrees(np.arctan2(z[0], z[2])),
                yawDeg=np.degrees(np.arctan2(x[1], x[0])), angleFromDicomDeg=float(np.degrees(np.arccos(np.clip((np.trace(R) - 1) / 2, -1, 1)))),
                rodRmsMm=max(f[2] for f in fits.values()), plateSeparationMm=float(sep), nRods=len(fits),
                nPts=len(pts), **{f'R{i}{j}': float(R[i, j]) for i in range(3) for j in range(3)},
                rods=[dict(side=sd, centre=[float(v) for v in f[0]], direction=[float(v) for v in f[1]], rmsMm=f[2])
                      for (sd, _), f in sorted(fits.items())])


def frameOfSeries(datasets, rodRmsMm=ROD_RMS_MM):
    """The fit from the first band of BANDS_MM that is accepted (rod rms below rodRmsMm, plates PLATES_MM apart), with
    bandMm; None when the rods are not found."""
    sl = sortedSlices(datasets)
    if len(sl) < 10:
        return None
    for band in BANDS_MM:
        r = frameFromSlices(sl, band)
        if r is not None and r['rodRmsMm'] < rodRmsMm and PLATES_MM[0] < r['plateSeparationMm'] < PLATES_MM[1]:
            r['bandMm'] = band
            return r
    return None


def leksellRotation(fit):
    """The Leksell -> DICOM rotation of a rod fit (the frame axes, with Leksell y and z pointing anterior and inferior)."""
    return np.array([[fit[f'R{i}{j}'] for j in range(3)] for i in range(3)]) @ ALIGNED


# ------------------------------------------------------------------------------------------------- the user's look
FOLDER, FILE = 'frames', 'frames.json'
STATES = ('computed', 'confirmed', 'rejected', 'notFound')


_LOCKS, _LOCKS_GUARD = {}, threading.Lock()


class Store:
    """<output>/frames/frames.json: per plan (pseudonym:key) the rod fit of its planning series and the user's decision.
    states: computed (waiting for a look), confirmed, rejected, notFound (no rods in the series).  A fit is used only
    once confirmed, as a registration is (coreg.py).  Every Store of one folder in this process shares one lock (as
    coreg.Store), so a decision written by the window and a fit written by a worker thread never lose one another."""

    def __init__(self, outDir):
        self.path = os.path.join(outDir, FOLDER, FILE)
        with _LOCKS_GUARD:
            self.lock = _LOCKS.setdefault(os.path.normcase(os.path.abspath(self.path)), threading.RLock())

    def records(self, shared=True):
        """Every frame record; shared (the default): a new dict of the records kept while the file is unchanged
        (files.readJsonShared), to read; put reads the file itself."""
        with self.lock:
            try:
                return dict(readJsonShared(self.path)) if shared else readJson(self.path, encoding='utf-8')
            except (OSError, ValueError):
                return {}

    def get(self, planId):
        return self.records().get(planId)

    def put(self, planId, **fields):
        with self.lock:                                  # read, change and write as one
            data = self.records(shared=False)
            data.setdefault(planId, {}).update(fields)
            os.makedirs(os.path.dirname(self.path), exist_ok=True)
            with files.atomic(self.path, 'w', encoding='utf-8') as f:
                json.dump(data, f, indent=1)
            return data[planId]

    def byState(self, *states):
        return {k: r for k, r in self.records().items() if r.get('state') in states}

    def confirmAll(self):
        """Confirm every fit waiting for a look, without one: marked unchecked."""
        out = []
        for k in self.byState('computed'):
            self.put(k, state='confirmed', decided=time.strftime('%Y-%m-%d %H:%M'), unchecked=True); out.append(k)
        return out

    def fitFor(self, planId, seriesUid):
        """(the fit when confirmed for this series or None, the record's state or None)."""
        r = self.get(planId)
        if not r or r.get('series') != seriesUid:
            return None, None
        return (r['fit'] if r.get('state') == 'confirmed' else None), r.get('state')

    def measure(self, planId, seriesUid, files_, log=print):
        """The rod fit of a planning series, recorded (computed or notFound) unless this series has a record already."""
        r = self.get(planId)
        if r and r.get('series') == seriesUid:
            return r
        import pydicom
        fit = frameOfSeries([pydicom.dcmread(f) for f in files_])
        rec = self.put(planId, series=seriesUid, state='computed' if fit else 'notFound', fit=fit,
                       computed=time.strftime('%Y-%m-%d %H:%M'), decided=None, unchecked=False)
        log(f"  {planId}: frame rods {'found, waiting for a look (Check frames)' if fit else 'not found in the planning series'}"
            + (f" (tilt {fit['angleFromDicomDeg']:.2f} deg, rod rms {fit['rodRmsMm']:.2f} mm)" if fit else ''))
        return rec
