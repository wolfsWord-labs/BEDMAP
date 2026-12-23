# Copyright (C) 2026 Alperen Sözer
# SPDX-License-Identifier: AGPL-3.0-or-later
# Free software under the GNU Affero General Public License, version 3 or later (LICENSE); commercial licence: COMMERCIAL.md.
"""Fit a single-beam profile to published composite dose profiles.

    python tools/fitProfile.py --name myProfile --curvesDir MY_CURVES --curves "scans.csv|microDiamond|det=microDiamond" ... --out myProfile.json

A published profile is the dose of a whole shot (all eight sectors, 192 beams) along one axis through the focus in a
phantom, normalised to its maximum.  The engine's dose of such a shot is linear in the single-beam profile P(r) of the
collimator (bedmap/dose.py), so a single-beam profile can be fitted to the published curves of each collimator:

  form     the analytic form 'tail3d' of bedmap/profiles.py (aperture radius mu, edge width sigma, shoulder a1 and
           lambda1, scatter tail a2 and lambda2, inner dome beta), P(0) = 1
  curves   each with a free scale (the curves are relative) and a free shift of at most 0.8 mm (centring);
           residuals weighted by 1 / (y + 0.3) so the low-dose tails count
  geometry an 80 mm radius water sphere centred on the focus, one shot at its centre, gamma 90; detector volumes
           (PTW microDiamond: 2.2 mm disc; Exradin W2: 1 x 1 mm cylinder) averaged over; 'moving' curves (detector
           fixed at the sphere centre, the shot moved) computed that way
  lambda2  the scatter term's length, held at the decay length of the beam's scatter in water at TAIL['fromMm']
           (tools/scatterTail.json), so the form and the tail beyond meet in value and slope
  widths   optionally, published shot widths (FWHM and 20-80 % penumbra per collimator and axis, e.g. a planning
           system's own table) as further residuals: a width off by WIDTH_SIGMA_MM counts as much as a curve point off
           by 1 % of the maximum at half maximum (CURVE_SIGMA, the weighted residual of that point)
  correction  a smooth correction of the tail outside the aperture, c(r) = 1 for r <= mu, cInf + (1 - cInf)
           exp(-(r - mu) / ell) beyond, ell at least 5 mm; kept only when it predicts the curves left out of its fit
           better than the form alone, by 1 % of the error or more (leave-one-curve-out cross-validation)
  tail     beyond R = TAIL['fromMm'] (20 mm: below about 1 % of the maximum the published curves are read to a pixel),
           the shape of the beam's scatter in water from tools/scatterTail.json: P(r) = P(R) shape(r); in the fit and in
           the output
  knots    the profile enters the fit on 0.05 mm knots (linear interpolation: the shot doses of the fit lie within
           0.1 % of their maximum of those of the function); the engine takes it as the function
           (bedmap.profiles.AnalyticProfile)

The output is a profile file (bedmap/profiles.py format): per collimator the parameters, the correction (or null) and
the scatter tail (from R, b), and the fit record: every curve with its scale, shift and rms residual (also with the
correction), the reach of the data, the correction and its cross-validation, and the parameters that ended at a bound
of BOUNDS.

Curves: CSV files (in --curvesDir) with columns collimator, axis, series, posMm, relDose.  A curve is named
"file|series|options"; options: det=microDiamond|W2 (detector volume), moving, axes=x,y (only these axes),
coll=4,8 (only these collimators), below50 (only points under half the curve's own maximum, after the curve is
normalised to it: for a curve of the tails only, half of the tail's top, the free scale keeping its level).  Widths: a CSV (--widths) with
columns collimator, axis, fwhmMm, penumbraMm.
"""
import argparse
import hashlib
import json
import os
import sys

import numpy as np
import pandas as pd
from scipy.optimize import least_squares

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.normpath(os.path.join(HERE, '..'))
sys.path.insert(0, REPO)
from bedmap import dose, geometry, profiles, skull   # noqa: E402

CURVES = '.'                                    # folder of the curve files (--curvesDir)
with open(os.path.join(HERE, 'scatterTail.json'), encoding='utf-8') as _f:
    TAIL = json.load(_f)                        # the scatter tail of the beam in water beyond TAIL['fromMm']
KNOTS = np.arange(0, 60.0 + 1e-9, 0.05)         # knots of the fit (the profile file holds the function)
RANGE_MM = 120.0                                # the profile is zero beyond
FINE = np.arange(-46.0, 46.0001, 0.1)           # positions where a curve's dose is tabulated
ISO = skull.FRAME_CENTRE.copy()
AXIS = {'x': 0, 'y': 1, 'z': 2}
PHANTOM_RADIUS = geometry.PHANTOM_RADIUS_MM
SHIFT_MM = 0.8
TAIL_WEIGHT = 0.3
NAMES = ['mu', 'sigma', 'a1', 'lambda1', 'a2', 'lambda2', 'beta']
START = {4: [2.2, 0.8, 0.1, 1.5, 0.01, 12.0, 0.0], 8: [4.2, 1.2, 0.05, 1.5, 0.02, 12.0, 0.0], 16: [8.1, 1.4, 0.05, 1.5, 0.03, 12.0, 0.0]}
BOUNDS = ([0.5, 0.05, 0.0, 0.2, 0.0, 6.0, -0.05], [12.0, 4.0, 0.6, 3.0, 0.3, 60.0, 0.1])
CORRECTION_BOUNDS = ([0.0, 5.0], [2.0, 200.0])       # cInf, ell (mm): no corner sharper than 5 mm
CORRECTION_GAIN = 0.01                              # kept when it lowers the cross-validation error by 1 % or more
WIDTH_SIGMA_MM = 0.02                               # a published width's weight (see widths above)
CURVE_SIGMA = 0.01 / (0.5 + TAIL_WEIGHT)            # the weighted residual of 1 % at half maximum
DETECTORS = {'W2': ('cylinder', 1.0, 1.0), 'microDiamond': ('disc', 2.2, 0.0)}   # diameter, length (mm); axis z

_beams, _designs = {}, {}
PHANTOM = skull.SphereCylinder(PHANTOM_RADIUS, lowestRingDeg=90.0)               # a whole sphere


# ---------------------------------------------------------------- the shot in the phantom
def beams(points, collimator, iso=ISO):
    key = (collimator, points.shape, hashlib.sha1(np.ascontiguousarray(points, dtype=np.float64).tobytes()).hexdigest(), tuple(np.round(iso, 4)))
    if key not in _beams:
        _beams[key] = [(np.asarray(w, float), np.asarray(r, float)) for w, r, _ in
                       dose.beams(np.asarray(points, float), np.asarray(iso, float), [collimator] * 8, 1.0, PHANTOM)]
    return _beams[key]


def design(points, collimator, iso=ISO):
    """(n, len(KNOTS)): dose at the points = design @ P for a profile P on KNOTS (linear interpolation)."""
    nk = len(KNOTS)
    A = np.zeros((len(points), nk)); rows = np.arange(len(points))
    for w, r in beams(points, collimator, iso):
        x = r / (KNOTS[1] - KNOTS[0])
        i0 = np.floor(x).astype(int); f = x - i0
        ok = i0 < nk - 1
        np.add.at(A, (rows[ok], i0[ok]), w[ok] * (1 - f[ok]))
        np.add.at(A, (rows[ok], i0[ok] + 1), w[ok] * f[ok])
    return A


def detectorPoints(detector):
    """Offsets (mm) sampling a detector's sensitive volume, or None for a point."""
    if not detector:
        return None
    kind, diameter, length = detector
    r = diameter / 2.0
    ring = [(0.0, 0.0)] + [(rr * np.cos(t), rr * np.sin(t)) for rr in (r * 0.45, r * 0.85) for t in np.linspace(0, 2 * np.pi, 8, endpoint=False)]
    zs = [0.0] if kind == 'disc' else list((np.arange(3) - 1) * length / 3.0)
    return np.array([(x, y, z) for x, y in ring for z in zs])


def curveDesign(axis, collimator, detector, moving):
    """Design rows on FINE for one axis: the detector moves along the axis through a fixed shot, or (moving) the
    detector stays at the sphere centre and the shot moves."""
    key = (axis, collimator, detector, moving)
    if key in _designs:
        return _designs[key]
    sub = detectorPoints(detector)
    if moving:
        pts = ISO + (sub if sub is not None else np.zeros((1, 3)))
        rows = []
        for p in FINE:
            iso = ISO.copy(); iso[AXIS[axis]] -= p
            rows.append(design(pts, collimator, iso).mean(axis=0))
        A = np.array(rows)
    else:
        base = np.tile(ISO, (len(FINE), 1)); base[:, AXIS[axis]] += FINE
        if sub is None:
            A = design(base, collimator)
        else:
            A = design((base[:, None, :] + sub[None, :, :]).reshape(-1, 3), collimator).reshape(len(FINE), len(sub), -1).mean(axis=1)
    _designs[key] = A
    return A


# ---------------------------------------------------------------- curves
def loadCurves(specs, collimator):
    curves = []
    for spec in specs:
        file, series, *opts = spec.split('|')
        o = dict(x.split('=') if '=' in x else (x, True) for x in opts)
        if 'coll' in o and str(collimator) not in o['coll'].split(','):
            continue
        d = pd.read_csv(os.path.join(CURVES, os.path.basename(file)))
        for axis in (o['axes'].split(',') if 'axes' in o else ('x', 'y', 'z')):
            h = d[(d.series == series) & (d.collimator == collimator) & (d.axis == axis)].sort_values('posMm')
            if h.empty:
                continue
            pos = h.posMm.values - (float(skull.FRAME_CENTRE[0]) if h.posMm.abs().max() > 50 else 0.0)   # Leksell -> from the focus
            y = h.relDose.values / h.relDose.max()
            if 'below50' in o:
                k = y < 0.5; pos, y = pos[k], y[k]
            k = np.abs(pos) <= FINE[-1] - SHIFT_MM
            curves.append(dict(name=f'{os.path.basename(file)[:-4]} {series} {axis}', axis=axis, pos=pos[k], y=y[k],
                               design=(axis, collimator, DETECTORS.get(o.get('det')), 'moving' in o)))
    return curves


# ---------------------------------------------------------------- the analytic fit
def tailOf(collimator):
    """The scatterTail entry of a profile file for one collimator."""
    t = TAIL[str(collimator)]
    return dict(fromMm=float(TAIL['fromMm']), knotsMm=t['knotsMm'], shape=t['shape'], beyondMm=t['beyondMm'])


def shape(theta, r=KNOTS, collimator=None, z=None):
    """tail3d normalised to P(0) = 1, times the correction z (or none), and beyond TAIL['fromMm'] the scatter tail of
    the collimator (none without one)."""
    p = dict(zip(NAMES, theta)); r = np.asarray(r, float)
    near = lambda x: (profiles.tail3d(x, **p) / profiles.tail3d(np.zeros(1), **p)[0]          # noqa: E731
                      * (1.0 if z is None else smoothCorrection(z, x, p['mu'])))
    out = near(r)
    if collimator is None:
        return out
    t = tailOf(collimator); R = t['fromMm']
    return np.where(r > R, float(near(np.array([R]))[0]) * profiles.tailShape(r, np.asarray(t['knotsMm'], float),
                                                                            np.asarray(t['shape'], float), t['beyondMm']), out)


def expand(free, fixed):
    it = iter(free)
    return np.array([fixed[i] if i in fixed else next(it) for i in range(len(NAMES))], float)


def shotWidths(P, axis, collimator):
    """(FWHM, 20-80 % penumbra) in mm of the shot along one axis through the focus for a profile P on KNOTS."""
    m = curveDesign(axis, collimator, None, False) @ P
    m = m / m.max(); i = int(np.argmax(m))
    left = lambda lv: np.interp(lv, m[:i + 1], FINE[:i + 1])                 # noqa: E731
    right = lambda lv: np.interp(lv, m[i:][::-1], FINE[i:][::-1])            # noqa: E731
    return right(0.5) - left(0.5), ((right(0.2) - right(0.8)) + (left(0.8) - left(0.2))) / 2.0


def loadWidths(path, collimator):
    """[(axis, collimator, fwhm, penumbra)] of the widths file for one collimator; [] without a file."""
    if not path:
        return []
    d = pd.read_csv(path)
    d = d[d.collimator == collimator]
    return [(r.axis, collimator, float(r.fwhmMm), float(r.penumbraMm)) for r in d.itertuples()]


def residuals(z, curves, nFree, fixed, record=None, widths=()):
    P = shape(expand(z[:nFree], fixed), collimator=curves[0]['design'][1])
    out = []
    for axis, col, fw, pen in widths:
        f, p = shotWidths(P, axis, col)
        out.append(np.array([f - fw, p - pen]) / WIDTH_SIGMA_MM * CURVE_SIGMA)
    for i, c in enumerate(curves):
        m = np.interp(c['pos'] - z[nFree + i], FINE, curveDesign(*c['design']) @ P)
        wt = 1.0 / (c['y'] + TAIL_WEIGHT)
        s = float((m * wt) @ (c['y'] * wt) / max((c['y'] * wt) @ (c['y'] * wt), 1e-12))
        out.append((m / s - c['y']) * wt)
        if record is not None:
            record.append(dict(curve=c['name'], scale=s, shiftMm=float(z[nFree + i]), rms=float(np.sqrt(np.mean((m / s - c['y']) ** 2))), n=len(c['y'])))
    return np.concatenate(out)


def fitForm(curves, collimator, fixed, widths=()):
    keep = [i for i in range(len(NAMES)) if i not in fixed]
    n = len(keep)
    z0 = np.concatenate([np.array(START[collimator])[keep], np.zeros(len(curves))])
    lo = np.concatenate([np.array(BOUNDS[0])[keep], -SHIFT_MM * np.ones(len(curves))])
    hi = np.concatenate([np.array(BOUNDS[1])[keep], SHIFT_MM * np.ones(len(curves))])
    r = least_squares(residuals, z0, bounds=(lo, hi), args=(curves, n, fixed, None, widths), x_scale='jac', max_nfev=600)
    record = []
    residuals(r.x, curves, n, fixed, record)
    dof = max(len(r.fun) - len(r.x), 1)
    try:
        se = np.sqrt(np.clip(np.diag(np.linalg.pinv(r.jac.T @ r.jac) * float(r.fun @ r.fun) / dof), 0, None))[:n]
    except np.linalg.LinAlgError:
        se = np.full(n, np.nan)
    return expand(r.x[:n], fixed), expand(se, {i: 0.0 for i in fixed}), record


# ---------------------------------------------------------------- the correction
def smoothCorrection(z, r, mu):
    """c(r): 1 inside the aperture radius mu, then cInf + (1 - cInf) exp(-(r - mu) / ell), levelling off at cInf."""
    cInf, ell = z
    return cInf + (1 - cInf) * np.exp(-np.maximum(np.asarray(r, float) - mu, 0.0) / ell)


def correctionBlocks(curves, Pref, record):
    """Per curve the weighted design that maps c on KNOTS to the curve, with the analytic form Pref and the curve's own
    scale and shift."""
    blocks = []
    for c, rec in zip(curves, record):
        F = curveDesign(*c['design'])
        x = (c['pos'] - rec['shiftMm'] - FINE[0]) / (FINE[1] - FINE[0])
        j0 = np.clip(np.floor(x).astype(int), 0, len(FINE) - 2); f = x - j0
        A = (F[j0] * (1 - f)[:, None] + F[j0 + 1] * f[:, None]) * Pref[None, :]
        wt = 1.0 / (c['y'] + TAIL_WEIGHT)
        blocks.append((A * wt[:, None] / rec['scale'], c['y'] * wt))
    return blocks


def fitCorrection(blocks, mu):
    M = np.vstack([B for B, _ in blocks]); b = np.concatenate([v for _, v in blocks])
    return least_squares(lambda z: M @ smoothCorrection(z, KNOTS, mu) - b, [0.5, 15.0], bounds=CORRECTION_BOUNDS).x


def correction(curves, Pref, record, mu):
    """(cInf, ell) of the smooth correction, or None unless it predicts the curves left out by CORRECTION_GAIN better than
    the analytic form alone (leave-one-curve-out cross-validation); and the two cross-validation errors."""
    blocks = correctionBlocks(curves, Pref, record)
    none = smooth = 0.0
    for k, (B, v) in enumerate(blocks):
        z = fitCorrection([b for j, b in enumerate(blocks) if j != k], mu)
        smooth += float(np.sum((B @ smoothCorrection(z, KNOTS, mu) - v) ** 2))
        none += float(np.sum((B @ np.ones(len(KNOTS)) - v) ** 2))
    cv = dict(withoutCorrection=none, withCorrection=smooth)
    return (fitCorrection(blocks, mu) if smooth < (1 - CORRECTION_GAIN) * none else None), cv


# ---------------------------------------------------------------- one profile
def fitProfile(curveSpecs, lambda2=None, log=print, widthsFile=None):
    """Parameters, correction, scatter tail and fit record per collimator from the published curves `curveSpecs` (and
    the published widths of `widthsFile`, if given).  lambda2: None for the scatter-tail lengths of
    tools/scatterTail.json, or {collimator: mm} to hold other values."""
    lambda2 = lambda2 or {int(c): TAIL[c]['lambda2Mm'] for c in ('4', '8', '16')}
    out = dict(parameters={}, correction={}, scatterTail={}, rangeMm=RANGE_MM, fit={})
    for c in profiles.COLLIMATORS:
        curves = loadCurves(curveSpecs, c)
        if not curves:
            raise ValueError(f'no curve for {c} mm')
        fixed = {NAMES.index('lambda2'): lambda2[c]} if lambda2 and c in lambda2 else {}
        widths = loadWidths(widthsFile, c)
        theta, se, record = fitForm(curves, c, fixed, widths)
        reach = max(np.abs(cv['pos']).max() for cv in curves)
        mu = theta[NAMES.index('mu')]
        z, cv = correction(curves, shape(theta, collimator=c), record, mu)
        Pk = shape(theta, collimator=c, z=z)
        if z is not None:                                  # the residual with the correction kept, scaled as rms is
            for curve, rec in zip(curves, record):
                m = np.interp(curve['pos'] - rec['shiftMm'], FINE, curveDesign(*curve['design']) @ Pk)
                wt = 1.0 / (curve['y'] + TAIL_WEIGHT)
                s = float((m * wt) @ (curve['y'] * wt) / max((curve['y'] * wt) @ (curve['y'] * wt), 1e-12))
                rec['rmsWithCorrection'] = float(np.sqrt(np.mean((m / s - curve['y']) ** 2)))
        out['parameters'][str(c)] = dict(zip(NAMES, map(float, theta)))
        out['correction'][str(c)] = None if z is None else dict(cInf=float(z[0]), ellMm=float(z[1]))
        out['scatterTail'][str(c)] = tailOf(c)
        atBounds = [n for i, (n, t) in enumerate(zip(NAMES, theta)) if i not in fixed
                    and min(t - BOUNDS[0][i], BOUNDS[1][i] - t) <= 0.005 * (BOUNDS[1][i] - BOUNDS[0][i])]
        corrRecord = None if z is None else dict(cInf=float(z[0]), ellMm=float(z[1]))
        if z is not None:
            atBounds += [f'correction {n}' for n, t, lo, hi in zip(('cInf', 'ell'), z, *CORRECTION_BOUNDS)
                         if min(t - lo, hi - t) <= 0.005 * (hi - lo)]
        widthRecord = [dict(axis=a, fwhmMm=fw, penumbraMm=pen, fittedFwhmMm=float(f), fittedPenumbraMm=float(p))
                       for (a, _, fw, pen), (f, p) in zip(widths, [shotWidths(Pk, a, c) for a, *_ in widths])]
        out['fit'][str(c)] = dict(curves=record, **({'widths': widthRecord} if widthRecord else {}), dataReachMm=float(reach), standardErrors=dict(zip(NAMES, map(float, se))),
                                  fixed=[NAMES[i] for i in fixed], correction=corrRecord, crossValidation=cv, atBounds=atBounds)
        log(f'{c:2d} mm: ' + ', '.join(f'{n} {t:.4g}' for n, t in zip(NAMES, theta)) + f'; data reach {reach:.1f} mm; '
            + ('no correction' if z is None else f'correction cInf {z[0]:.3f}, ell {z[1]:.1f} mm')
            + (f"; at a bound: {', '.join(atBounds)}" if atBounds else ''))
    return out


def write(path, name, title, description, sources, body):
    d = dict(name=name, title=title, description=description, sources=sources, form='tail3d', **body)
    os.makedirs(os.path.dirname(os.path.abspath(path)), exist_ok=True)
    with open(path, 'w', encoding='utf-8', newline='\n') as f:
        json.dump(d, f, indent=1)


def main():
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0], formatter_class=argparse.RawDescriptionHelpFormatter, epilog=__doc__)
    ap.add_argument('--name', required=True); ap.add_argument('--curves', nargs='+', required=True)
    ap.add_argument('--curvesDir', default='.', help='folder of the curve files')
    ap.add_argument('--lambda2', help='scatter-tail length held fixed per collimator, e.g. "4:13.97,8:13.31,16:11.87" (scatterTail.json)')
    ap.add_argument('--widths', help='CSV of published shot widths to fit as well (collimator, axis, fwhmMm, penumbraMm)')
    ap.add_argument('--title', default=''); ap.add_argument('--description', default=''); ap.add_argument('--sources', nargs='*', default=[])
    ap.add_argument('--out', required=True)
    a = ap.parse_args()
    global CURVES
    CURVES = a.curvesDir
    lam = {int(k): float(v) for k, v in (x.split(':') for x in a.lambda2.split(','))} if a.lambda2 else None
    write(a.out, a.name, a.title or a.name, a.description, a.sources, fitProfile(a.curves, lam, widthsFile=a.widths))
    print('written', a.out)


if __name__ == '__main__':
    main()
