# Copyright (C) 2026 Alperen Sözer
# SPDX-License-Identifier: AGPL-3.0-or-later
# Free software under the GNU Affero General Public License, version 3 or later (LICENSE); commercial licence: COMMERCIAL.md.
"""Single-beam dose profiles and the folder they are read from.

A profile gives P(r) for each collimator: the relative dose of one beam at distance r from its axis, measured in
the focal plane, with P(0) = 1 (the dose at the focus comes from the calibration and the output factors); a file's
"shotOutputFactors" (measured shot output factors at 4 and 8 mm) scale a collimator's P(r) so that the shot gives
them (shotScale).

Profiles live in the `profiles/` folder of the repository, one file each, and in any folder listed in the
environment variable BEDMAP_PROFILES (separated by os.pathsep).  Two kinds of file are read:

  name.json   {"name", "title", "titleTr" (optional, the Turkish window's), "description", "sources": [...],
               "form": "tail3d", "parameters": {"4": {...}, "8": {...}, "16": {...}},     the function below, or
               "correction": {"4": {"cInf", "ellMm"} or null, ...},
               "scatterTail": {"4": {"fromMm", "knotsMm", "shape", "beyondMm"}, ...}, "rangeMm": 120,
               "fit": {"4": {...}, ...}}     the fit record of tools/fitProfile.py (curves, scales, shifts, rms):
                                             kept for the reader, not read here and not part of digest()
               "table": {"knotsMm": [...], "4": [...], "8": [...], "16": [...],            a table of P(r), with
                         "depth": {"downstreamMm": [...], "rMm": [...],                   (optional) the depth table
                                   "4": [[...]], "8": [[...]], "16": [[...]],             C(r, s) as [downstreamMm][rMm]
                                   "cos1": {"4": [[...]] or null, "8": ..., "16": ...},   and (optional) the beam's
                                   "cos2": {"4": [[...]] or null, "8": ..., "16": ...},   cross-section on the same grid,
                                   "size": {"radiiMm", "rMm", "4": F[radius][z][r], ...}}},  (optional) the head-size table
               and optionally "buildup": true (each beam times the build-up below the skin), "shotOutputFactors":
               {"4": OF, "8": OF, "source": "..."} (measured shot output factors: shotScale), "tps": {"coarseMm": ...}
               (the TPS-imitation form, bedmap/tps.py), "engine": "pks" (the dose from bedmap/pks.py; its table unread);
              "fitRecord": {...} (a table sampled from a fit: the fit's form, parameters and record; not read here and
              not part of digest());
              "arrays": "name.arrays.npz" when its large tables are kept in that file beside it, each in the JSON as
              "@arrays:<key>" (readFile puts them back as the lists they are)
  name.py     NAME, TITLE, DESCRIPTION and a function value(collimator, r) returning P(r) for an array r

The function (AnalyticProfile): the form 'tail3d',

    F(r) = [(1 - a1 - a2) erfc((r - mu)/sigma)/2 + a1 exp(-max(r - mu, 0)/lambda1) + a2 exp(-max(r - mu, 0)/lambda2)]
           x (1 - beta min(r/mu, 1)^2), divided by its value at r = 0,

with mu the aperture radius, sigma the edge width, a1/lambda1 a short shoulder, a2/lambda2 the phantom scatter tail
and beta a shallow dome inside the aperture; times the smooth correction of the tail where the fit kept one,
c(r) = cInf + (1 - cInf) exp(-max(r - mu, 0)/ell); beyond fromMm (R) the scatter tail of the beam in water,
P(R) shape(r), shape tabulated on knotsMm from R (ln shape linear between knots) and exp(-(r - last knot)/beyondMm)
after the last one (tools/scatterTail.json), so P(r) = F(r) c(r) up to R and that tail after it; zero beyond
rangeMm.  It is evaluated through one fine table (FINE_KNOTS: 0.005 mm steps to 20 mm, 0.05 mm to 200 mm; linear
interpolation, within 2e-6 of the function), the same on the CPU and the GPU; a module's value() is sampled on the
same knots on the GPU.  A table file is interpolated linearly as it is and is zero beyond its last knot.  See
docs/profiles.md and tools/fitProfile.py.

A table's depth part (TableProfile): P(r, s) = P(r) C(r, s), s the distance from the focus along the beam, away from
the source positive.  With "cos1" and "cos2" the beam is no longer round about its axis:

    P(r, s, phi) = P(r) C(r, s) (1 + a1(r, s) cos phi + a2(r, s) cos 2 phi),

phi the angle about the beam axis from the direction of increasing latitude across the beam (latitudeAxis: the plane
of the source capsule's tilt), a1 = cos1 and a2 = cos2 read like C; the factor's mean over phi is 1 and a1 = a2 = 0
on the axis.  A file without them, or a collimator with null there, has a round beam.
"""
import glob
import hashlib
import importlib.util
import json
import os

import numpy as np
from scipy.special import erfc

from .geometry import COLLIMATORS

HERE = os.path.dirname(os.path.abspath(__file__))
PROFILE_DIR = os.path.normpath(os.path.join(HERE, '..', 'profiles'))
DEFAULT_PROFILE = 'physicsTmr10'
GP_PROFILE = 'gp'          # not a profile: the TPS's own dose (the RTDOSE export) read without the engine
TPS_CHECK_PROFILE = 'physicsTps'    # the TPS imitation: the profile of the RTDOSE check (gamma) and the DICOM RT agreement
GP_TITLE = 'TPS values: the RTDOSE export read as it is, no dose engine, no BED'
GP_TITLE_TR = 'TPS değerleri: RTDOSE dışa aktarımı olduğu gibi okunur, doz motoru yok, BED yok'


def tail3d(r, mu, sigma, a1, lambda1, a2, lambda2, beta):
    """The analytic profile form, not yet normalised to P(0) = 1."""
    outside = np.maximum(r - mu, 0.0)
    shape = ((1 - a1 - a2) * 0.5 * erfc((r - mu) / sigma) + a1 * np.exp(-outside / lambda1)
             + a2 * np.exp(-outside / lambda2))
    return shape * (1.0 - beta * np.minimum(r / mu, 1.0) ** 2)


class Tabulated:
    """P(r) through its knots and values: linear interpolation, zero beyond the last knot."""

    def __call__(self, r):
        r = np.asarray(r)
        dt = r.dtype if r.dtype.kind == 'f' else np.float64       # the table rounded to r's precision, as the GPU's table
        return np.interp(r, self.knots.astype(dt), self.values.astype(dt), right=0.0)


class TableProfile(Tabulated):
    """P(r) from a table on radial knots (mm); linear interpolation, zero beyond the last knot.  With a depth table,
    P(r, z) = P(r) C(r, z): z the distance from the focus along the beam, away from the source positive (downstream),
    C bilinear on its (downstreamMm, rMm) knots and held at the edge value beyond them; C(r, 0) = C(0, z) = 1.  With
    `aniso` = (a1, a2), arrays on the depth table's grid, times 1 + a1 cos phi + a2 cos 2 phi (the module's text);
    .aniso is None for a round beam."""

    def __init__(self, knots, values, depth=None, aniso=None, size=None):
        self.knots = np.asarray(knots, float)
        self.values = np.asarray(values, float)
        self.depth = None if depth is None else (np.asarray(depth[0], float), np.asarray(depth[1], float),
                                                 np.asarray(depth[2], float))
        self.aniso = None if aniso is None else (np.asarray(aniso[0], float), np.asarray(aniso[1], float))
        # the head's size (sizeFactor): (radii of the spheres about the focus (mm), F[radius][z][r] on the depth grid)
        self.size = None if size is None else (np.asarray(size[0], float), np.asarray(size[1], float))
        if self.size is not None:
            if self.depth is None:
                raise ValueError('a size table needs the depth table (it lies on its grid)')
            if self.size[1].shape != (len(self.size[0]),) + self.depth[2].shape or len(self.size[0]) < 2 \
                    or np.any(np.diff(self.size[0]) <= 0):
                raise ValueError('a size table must be [radius][downstreamMm][rMm], two or more increasing radii')
        if self.aniso is not None:
            if self.depth is None:
                raise ValueError('cos1 / cos2 need the depth table (they lie on its grid)')
            if any(a.shape != self.depth[2].shape for a in self.aniso):
                raise ValueError('cos1 / cos2 must be [downstreamMm][rMm] like the depth table')
        if self.depth is not None:
            for k in self.depth[:2]:
                if len(k) < 2 or not np.allclose(np.diff(k), k[1] - k[0], rtol=0, atol=1e-9):
                    raise ValueError('a depth table needs evenly spaced knots (the GPU indexes them)')
            if self.depth[2].shape != (len(self.depth[0]), len(self.depth[1])):
                raise ValueError('a depth table must be [downstreamMm][rMm]')

    def __call__(self, r, z=None, cosPhi=None):
        p = Tabulated.__call__(self, r)
        if self.depth is None or z is None:
            return p
        p = p * depthFactor(self.depth, r, z)
        if self.aniso is None or cosPhi is None:
            return p
        return p * anisoFactor(self.depth, self.aniso, r, z, cosPhi)


def depthFactor(depth, r, z, pick=None):
    """C(r, z) of a depth table (zKnots, rKnots, C[z, r]), knots evenly spaced: bilinear, held at the edge value beyond
    the knots; in the precision of r (the GPU's: float32), the arithmetic of wgpuEngine's depthAt.  C may be a tuple of
    tables (one result each), or with `pick` (per-point layer indices, one array per result) a stack C[layer, z, r]
    read only at each point's layers."""
    zk, rk, C = depth
    r = np.asarray(r); z = np.asarray(z)
    dt = r.dtype if r.dtype.kind == 'f' else np.float64

    def locate(k, x):
        f = np.clip((x.astype(dt) - dt.type(k[0])) / dt.type(k[1] - k[0]), dt.type(0), dt.type(len(k) - 1))
        i = np.minimum(np.floor(f).astype(np.int64), len(k) - 2)
        return i, f - i.astype(dt)
    iz, fz = locate(zk, z); ir, fr = locate(rk, r)
    one = np.asarray(1.0, dt)

    def read(T, layer=None):
        T = T.astype(dt)
        if layer is not None:                                 # each point's own layer of the stack
            return ((one - fz) * ((one - fr) * T[layer, iz, ir] + fr * T[layer, iz, ir + 1])
                    + fz * ((one - fr) * T[layer, iz + 1, ir] + fr * T[layer, iz + 1, ir + 1]))
        return ((one - fz) * ((one - fr) * T[iz, ir] + fr * T[iz, ir + 1])
                + fz * ((one - fr) * T[iz + 1, ir] + fr * T[iz + 1, ir + 1]))
    if pick is not None:
        return tuple(read(C, layer) for layer in pick)
    return read(C) if isinstance(C, np.ndarray) else tuple(read(T) for T in C)


def sizeFactor(depth, size, r, z, req):
    """exp F at (r, z) for points whose equivalent sphere has the radius req (dose.sizeRadius; clipped to the table's
    radii): F of the two radii about req read like the depth table, linear between them.  In the precision of r, the
    arithmetic of wgpuEngine's shader."""
    radii, F = size
    r = np.asarray(r); dt = r.dtype if r.dtype.kind == 'f' else np.float64
    q = np.clip(np.asarray(req, dt), dt.type(radii[0]), dt.type(radii[-1]))
    k = np.clip(np.searchsorted(radii.astype(dt), q, side='right') - 1, 0, len(radii) - 2)
    f = (q - radii.astype(dt)[k]) / (radii.astype(dt)[k + 1] - radii.astype(dt)[k])
    lo, hi = depthFactor((depth[0], depth[1], np.stack(F)), r, z, pick=(k, k + 1))   # F of the two radii about req
    return np.exp(lo + f * (hi - lo))


def anisoFactor(depth, aniso, r, z, cosPhi):
    """1 + a1 cos phi + a2 cos 2 phi, a1 and a2 read at (r, z) like the depth table; in the precision of r, the
    arithmetic of wgpuEngine's shader (cos 2 phi = 2 cos^2 phi - 1)."""
    a1, a2 = depthFactor((depth[0], depth[1], aniso), r, z)
    c = np.asarray(cosPhi).astype(a1.dtype)
    one = np.asarray(1.0, a1.dtype)
    return one + a1 * c + a2 * (np.asarray(2.0, a1.dtype) * c * c - one)


def latitudeAxis(u, zAxis=(0.0, 0.0, 1.0)):
    """The unit vector(s) across the beam(s) of direction u (n, 3; from the focus towards the source) along which the
    latitude grows: the machine's -z (zAxis after the gamma / frame rotation) made perpendicular to u.  phi of a
    profile's cos1 / cos2 is measured from it."""
    u = np.asarray(u, float); z = np.asarray(zAxis, float)
    e1 = -z + (u @ z)[..., None] * u
    return e1 / np.linalg.norm(e1, axis=-1, keepdims=True)


FINE_NEAR_MM, FINE_SPLIT_MM, FINE_FAR_MM, FINE_END_MM = 0.005, 20.0, 0.05, 200.0     # the fine table's knots (the GPU's too)
FINE_KNOTS = np.concatenate([np.arange(0.0, FINE_SPLIT_MM, FINE_NEAR_MM), np.arange(FINE_SPLIT_MM, FINE_END_MM + 1e-9, FINE_FAR_MM)])   # mm


def tailShape(r, knots, shape, beyondMm):
    """The scatter tail relative to its value at the first knot: ln shape linear between the knots, then
    exp(-(r - last knot) / beyondMm); 1 before the first knot."""
    r = np.asarray(r, float)
    inside = np.exp(np.interp(r, knots, np.log(shape)))
    return np.where(r > knots[-1], shape[-1] * np.exp(-(r - knots[-1]) / beyondMm), inside)


def smoothCorrection(r, mu, cInf, ellMm):
    """c(r): 1 inside the aperture radius mu, then cInf + (1 - cInf) exp(-(r - mu) / ell), levelling off at cInf."""
    return cInf + (1 - cInf) * np.exp(-np.maximum(np.asarray(r, float) - mu, 0.0) / ellMm)


class AnalyticProfile(Tabulated):
    """P(r) as a function: the form normalised to P(0) = 1, times the correction (or None), the pencil-beam tail beyond
    scatterTail['fromMm'] (or None), zero beyond rangeMm; value(r) exactly, a call through the fine table."""

    def __init__(self, parameters, correction=None, scatterTail=None, rangeMm=120.0):
        self.p = {k: float(v) for k, v in parameters.items()}
        self.norm = float(tail3d(np.zeros(1), **self.p)[0])
        self.correction = None if not correction else (float(correction['cInf']), float(correction['ellMm']))
        self.tail = None if not scatterTail else (float(scatterTail['fromMm']), np.asarray(scatterTail['knotsMm'], float),
                                                  np.asarray(scatterTail['shape'], float), float(scatterTail['beyondMm']))
        self.rangeMm = float(rangeMm)
        corners = [self.p['mu']] + ([self.tail[0]] if self.tail else [])     # where the slope steps: knots of their own
        self.knots = np.unique(np.concatenate([FINE_KNOTS, corners]))
        self.values = self.value(self.knots)

    def near(self, r):
        """The form times the correction (the profile within the reach of the data)."""
        r = np.asarray(r, float)
        out = tail3d(r, **self.p) / self.norm
        return out if self.correction is None else out * smoothCorrection(r, self.p['mu'], *self.correction)

    def value(self, r):
        r = np.asarray(r, float)
        out = self.near(r)
        if self.tail is not None:
            R = self.tail[0]
            out = np.where(r > R, float(self.near(np.array([R]))[0]) * tailShape(r, *self.tail[1:]), out)
        return np.where(r > self.rangeMm, 0.0, out)


class FunctionProfile:
    """P(r) from a function value(collimator, r) defined in a profile module."""

    def __init__(self, function, collimator):
        self.function, self.collimator = function, collimator

    def __call__(self, r):
        return self.function(self.collimator, r)


class Profile:
    """One profile file: its name, its description and P(r) per collimator (profile[4](r) ...)."""

    def __init__(self, name, title, description, sources, perCollimator, path, titleTr=None):
        self.name, self.title, self.description, self.sources = name, title, description, sources
        self.titleTr = titleTr or title
        self.perCollimator, self.path = perCollimator, path

    def __getitem__(self, collimator):
        return self.perCollimator[int(collimator)]

    def __repr__(self):
        return f'Profile({self.name!r}: {self.title})'


def _sizeOnDepthGrid(size, c, rDepth):
    """A size table's F[radius][z][r] on the depth table's r knots: as it is when the file gives no r knots of its own
    (or the same ones), else linear in r from the file's coarser knots ('rMm', within the depth table's span)."""
    F = np.asarray(size[c], float)
    rk = size.get('rMm')
    rDepth = np.asarray(rDepth, float)
    if rk is None or (len(rk) == len(rDepth) and np.allclose(rk, rDepth)):
        return F
    rk = np.asarray(rk, float)
    if rk[0] > rDepth[0] + 1e-9 or rk[-1] < rDepth[-1] - 1e-9:
        raise ValueError("a size table's r knots must span the depth table's")
    j = np.clip(np.searchsorted(rk, rDepth, side='right') - 1, 0, len(rk) - 2)
    f = (rDepth - rk[j]) / (rk[j + 1] - rk[j])
    return F[..., j] * (1 - f) + F[..., j + 1] * f


ARRAY_REF = '@arrays:'      # a table kept in the file named by "arrays" beside the JSON


def readFile(path):
    """A profile JSON file as one dict: the tables kept beside it ("arrays": name.arrays.npz) put back in place as the
    lists they were written from (numbers and their types unchanged), the "arrays" key dropped."""
    with open(path, encoding='utf-8') as f:
        d = json.load(f)
    side = d.pop('arrays', None)
    if not side:
        return d
    with np.load(os.path.join(os.path.dirname(path), side), allow_pickle=False) as z:
        def put(x):
            if isinstance(x, dict):
                return {k: put(v) for k, v in x.items()}
            if isinstance(x, list):
                return [put(v) for v in x]
            if isinstance(x, str) and x.startswith(ARRAY_REF):
                return z[x[len(ARRAY_REF):]].tolist()
            return x
        return put(d)


def readJson(path):
    """A profile file: its table when it has one, else the function ('tail3d', its parameters, correction and scatter
    tail)."""
    d = readFile(path)
    scale = shotScale(d, path)
    if 'table' in d:
        knots = d['table']['knotsMm']
        dep = d['table'].get('depth')
        cos = None if dep is None or 'cos1' not in dep else (dep['cos1'], dep['cos2'])
        size = None if dep is None else dep.get('size')                  # {'radiiMm', 'rMm', '4': F[radius][z][r], ...}
        per = {c: TableProfile(knots, [v * scale[c] for v in d['table'][str(c)]] if scale[c] != 1.0 else d['table'][str(c)],
                               None if dep is None else (dep['downstreamMm'], dep['rMm'], dep[str(c)]),
                               None if cos is None or cos[0].get(str(c)) is None else (cos[0][str(c)], cos[1][str(c)]),
                               None if size is None or size.get(str(c)) is None else
                               (size['radiiMm'], _sizeOnDepthGrid(size, str(c), dep['rMm'])))
               for c in COLLIMATORS}
    elif d.get('form') == 'tail3d':
        if any(s != 1.0 for s in scale.values()):
            raise ValueError(f'{path}: "shotOutputFactors" needs a table profile')
        per = {c: AnalyticProfile(d['parameters'][str(c)], (d.get('correction') or {}).get(str(c)),
                                  (d.get('scatterTail') or {}).get(str(c)), d.get('rangeMm', 120.0)) for c in COLLIMATORS}
    else:
        raise ValueError(f'{path}: neither a "table" nor "form": "tail3d"')
    prof = _fromJson(path, d, per)
    prof.engine = d.get('engine')            # 'pks': the dose from bedmap/pks.py (every beam on the head), the table unused
    prof.buildup = bool(d.get('buildup', False))   # each beam times the build-up below the skin (dose.BUILDUP_F)
    if prof.engine not in (None, 'pks'):
        raise ValueError(f'{path}: engine {prof.engine!r}: none or "pks"')
    prof.tps = d.get('tps')                  # the TPS-imitation form (bedmap/tps.py): {"coarseMm": ...}
    if prof.tps is not None and (prof.engine is not None or not isinstance(prof.tps, dict) or float(prof.tps.get('coarseMm', 0)) <= 0):
        raise ValueError(f'{path}: "tps" needs a table profile and a coarseMm above 0')
    return prof


def shotScale(d, path=''):
    """{collimator: scale} of a profile file's "shotOutputFactors" ({"4": OF, "8": OF, "source": "..."}: measured
    output factors of the shot of all eight sectors relative to 16 mm): each collimator's P(r) times OF / the shot
    output factor of the ring output factors (geometry.shotOutputFactor), so that the shot's dose at the focus of the
    80 mm sphere is the measured one and the rings keep their ratios; 1 where the file gives none (16 mm always)."""
    from . import geometry
    of = d.get('shotOutputFactors') or {}
    out = {c: 1.0 for c in COLLIMATORS}
    for c in (4, 8):
        if of.get(str(c)) is not None:
            v = float(of[str(c)])
            if not 0.5 < v <= 1.0:
                raise ValueError(f'{path}: shot output factor {v} at {c} mm')
            out[c] = v / geometry.shotOutputFactor(c)
    return out


def _fromJson(path, d, per):
    name = d.get('name') or os.path.splitext(os.path.basename(path))[0]
    return Profile(name, d.get('title', name), d.get('description', ''), d.get('sources', []), per, path, d.get('titleTr'))


_DIGESTS = {}


def digest(path):
    """SHA-256 (hex) of what the engine takes from a profile file: for a JSON file its form, parameters, correction,
    scatter tail, range, table (not for the PKS engine, which does not read it), shot output factors, engine, build-up
    and TPS form (so a description or a fit record leaves it unchanged; the same whether its tables are in the JSON or
    beside it, readFile), for a module the file itself.  Computed again only when the file (or its tables) changed."""
    side = os.path.splitext(path)[0] + '.arrays.npz'
    stamp = tuple((st.st_mtime_ns, st.st_size) for st in (os.stat(p) for p in (path, side) if os.path.exists(p)))
    key = os.path.normcase(os.path.abspath(path))
    if _DIGESTS.get(key, (None,))[0] == stamp:
        return _DIGESTS[key][1]
    if path.lower().endswith('.json'):
        d = readFile(path)
        keys = ('form', 'parameters', 'correction', 'scatterTail', 'rangeMm') + (() if d.get('engine') == 'pks' else ('table',)) \
            + tuple(k for k in ('shotOutputFactors', 'engine', 'buildup', 'tps') if k in d)
        raw = json.dumps({k: d.get(k) for k in keys}, sort_keys=True).encode('utf-8')
    else:
        with open(path, 'rb') as f:
            raw = f.read()
    _DIGESTS[key] = (stamp, hashlib.sha256(raw).hexdigest())
    return _DIGESTS[key][1]


def readModule(path):
    """A profile module (NAME, TITLE, DESCRIPTION, SOURCES and value(collimator, r))."""
    spec = importlib.util.spec_from_file_location('bedmapProfile_' + os.path.splitext(os.path.basename(path))[0], path)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    name = getattr(module, 'NAME', os.path.splitext(os.path.basename(path))[0])
    per = {c: FunctionProfile(module.value, c) for c in COLLIMATORS}
    return Profile(name, getattr(module, 'TITLE', name), getattr(module, 'DESCRIPTION', ''), getattr(module, 'SOURCES', []), per, path)


def folders():
    extra = [p for p in os.environ.get('BEDMAP_PROFILES', '').split(os.pathsep) if p]
    return [PROFILE_DIR] + extra


def available():
    """{name: path} of every profile file found, the repository folder first."""
    found = {}
    for folder in folders():
        for path in sorted(glob.glob(os.path.join(folder, '*.json')) + glob.glob(os.path.join(folder, '*.py'))):
            if os.path.basename(path).startswith('_'):
                continue
            name = os.path.splitext(os.path.basename(path))[0]
            found.setdefault(name, path)
    return found


_TITLES = {}


def titles(name):
    """(title, Turkish title) of a profile, read once while its file is unchanged and without building its tables
    (the window's profile list)."""
    path = available().get(name)
    if path is None:
        raise KeyError(f'no profile {name!r}')
    st = os.stat(path)
    stamp = (path, st.st_mtime_ns, st.st_size)
    if _TITLES.get(name, (None,))[0] != stamp:
        if path.endswith('.json'):
            with open(path, encoding='utf-8') as f:
                d = json.load(f)
            title = d.get('title', name)
            _TITLES[name] = (stamp, (title, d.get('titleTr') or title))
        else:
            p = load(name)
            _TITLES[name] = (stamp, (p.title, p.titleTr))
    return _TITLES[name][1]


def load(name=DEFAULT_PROFILE):
    """A profile by name, or from a file path."""
    found = {} if os.path.isfile(name) else available()
    path = name if os.path.isfile(name) else found.get(name)
    if path is None:
        raise KeyError(f'no profile {name!r}; available: {", ".join(found)}')
    return readJson(path) if path.endswith('.json') else readModule(path)
