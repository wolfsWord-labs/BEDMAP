# Copyright (C) 2026 Alperen Sözer
# SPDX-License-Identifier: AGPL-3.0-or-later
# Free software under the GNU Affero General Public License, version 3 or later (LICENSE); commercial licence: COMMERCIAL.md.
"""The scatter that the water kernels carry but a head does not give: PKS's kernels come from infinite water, so the
dose of photons scattered two and more times includes paths through water beyond the head's surface.  For one shot,
the change is estimated by a Monte Carlo of Compton chains: photons start where the shot's beams release energy
(their TERMA, from PKS's Psi tables, the depth along each beam's axis; their energies those of PKS's polyenergetic
kernel, the TERMA shares of the beam's photons), make a first Compton interaction there and a
chain after it: free paths in water from its Compton, photoelectric and Rayleigh cross-sections, a Compton
interaction with Klein-Nishina's angle and energy, a photoelectric one absorbing the photon where it happens, a Rayleigh
one leaving its energy and (small angle) its direction.  The energy the
chain's interactions from the second on transfer to electrons, deposited where they happen, is tallied twice on a
grid: for every chain, and for the chains whose interaction points so far all lie in the head.  The difference, in
PKS's units (each chain carries its share of the shot's TERMA), is the change of the dose; it is smoothed over one
grid step and taken at the points, per collimator.  Water: the photon cross-sections Geant4 11.4 gives
for G4_WATER (G4EmStandardPhysics_option4: Livermore models, EPICS2017 data).  Nothing here depends on the TPS or on a fitted value.

    change(rows, weight, dens, iso, zAxis, points) -> (3, n) float32

The chains run in CHUNKS fixed parts, each with its own random stream (from SEED), on up to WORKERS processes, and
their tallies are added in the parts' order: the same result whatever the number of processes (BEDMAP_PKS_BOUNDARY_
WORKERS; 1: in this process).
"""
import os

import numpy as np

from . import geometry
from .arrays import THREAD_VARS

NCHAIN = 250_000              # chains per shot (a plan's shots add up to millions; the change is smoothed over 4 mm)
NORD = 30                     # interactions followed after the first (Rayleigh ones count): Geant4's point kernel in a
                              # 195 mm sphere against 600 mm within 0.4 % to the surface; 12 gave 70-75 % of the change
ECUT = 0.01                   # MeV: below this a photon is absorbed where it interacts (the tables' lowest energy)
STEP = 4.0                    # mm: the tally grid
SEED = 20261117
CHUNKS = 8                    # the chains' fixed parts (each its own random stream)
WORKERS = max(1, int(os.environ.get('BEDMAP_PKS_BOUNDARY_WORKERS', min(4, max(1, (os.cpu_count() or 2) // 4)))))
_POOL = {}
ME = 0.51099895               # MeV
_E = np.array([0.01, 0.015, 0.02, 0.03, 0.04, 0.05, 0.06, 0.08, 0.1, 0.15, 0.2, 0.3, 0.4, 0.5, 0.6, 0.8, 1.0, 1.25, 1.5])
_COMPTON = np.array([1.54925e-02, 1.70288e-02, 1.77738e-02, 1.83087e-02, 1.82912e-02, 1.80408e-02, 1.76806e-02,
                     1.69620e-02, 1.62525e-02, 1.47033e-02, 1.35282e-02, 1.17697e-02, 1.05673e-02, 9.65511e-03,
                     8.92108e-03, 7.84822e-03, 7.05765e-03, 6.30819e-03, 5.72408e-03])          # 1/mm, water
_PHOTO = np.array([4.88607e-01, 1.36431e-01, 5.48339e-02, 1.47371e-02, 5.65414e-03, 2.67017e-03, 1.46082e-03,
                   5.74071e-04, 2.75672e-04, 7.33114e-05, 2.89249e-05, 8.13655e-06, 3.48699e-06, 1.88360e-06,
                   1.17482e-06, 5.93006e-07, 3.67516e-07, 2.37705e-07, 1.71352e-07])
_RAYLEIGH = np.array([2.35798e-02, 1.35268e-02, 8.95199e-03, 4.71047e-03, 2.88019e-03, 1.93856e-03, 1.39232e-03,
                      8.15706e-04, 5.34147e-04, 2.43621e-04, 1.38418e-04, 6.19830e-05, 3.49595e-05, 2.24019e-05,
                      1.55680e-05, 8.76297e-06, 5.61007e-06, 3.59118e-06, 2.49415e-06])
_RADIAL = {}


_TERMA_RADIAL = {}


def _radialTerma(c, ring):
    """(z axis, rho, its steps, {E: Psi(z, rho) x the ring's area x dz}, {E: mu(z, rho)}) of a beam's coarse table,
    out to its last radius with Psi (zero beyond)."""
    key = (c, ring)
    if key not in _TERMA_RADIAL:
        ax, rho, P, M = _radial(c, ring)
        dr = np.diff(np.r_[rho, rho[-1] + (rho[-1] - rho[-2])])
        L = int(max(np.flatnonzero(np.asarray(P[E]).max(axis=0) > 0)[-1] for E in P)) + 1
        area = 2 * np.pi * rho[:L] * dr[:L] * (ax[1] - ax[0])
        _TERMA_RADIAL[key] = (ax, rho[:L], dr[:L], {E: np.asarray(P[E])[:, :L] * area[None, :] for E in P},
                              {E: np.asarray(M[E])[:, :L] for E in M})
    return _TERMA_RADIAL[key]


def _xs(E):
    """(Compton, photoelectric, Rayleigh) linear coefficients of water at E, 1/mm, log-log in energy."""
    lE = np.log(np.clip(E, _E[0], _E[-1])); x = np.log(_E)
    return tuple(np.exp(np.interp(lE, x, np.log(t))) for t in (_COMPTON, _PHOTO, _RAYLEIGH))


def _radial(c, ring):
    """(z axis, rho, {E: Psi(z, rho)}, {E: mu(z, rho)}) of PKS's coarse table of a beam."""
    from . import pks
    key = (c, ring)
    if key not in _RADIAL:
        ph = pks.physics()
        with np.load(ph._file(f'{c}_{ring}')) as z:
            _RADIAL[key] = (ph.axc, z['coarse_rho'], {E: z[f'coarse_psi_{E:.4f}'] for E, _ in ph.wb.LINES},
                            {E: z[f'coarse_mu_{E:.4f}'] for E, _ in ph.wb.LINES})
    return _RADIAL[key]


def _knSample(rng, E):
    """Klein-Nishina: cos(angle) and the scattered energy (Kahn's rejection)."""
    k = E / ME; c = np.empty_like(E); todo = np.arange(E.size)
    while todo.size:
        cc = 2 * rng.random(todo.size) - 1; r = 1 / (1 + k[todo] * (1 - cc))
        ok = rng.random(todo.size) * 2 <= r * r * (r + 1 / r - (1 - cc * cc))
        c[todo[ok]] = cc[ok]; todo = todo[~ok]
    return c, E / (1 + k * (1 - c))


def _turn(rng, d, c):
    ph = 2 * np.pi * rng.random(len(c)); s = np.sqrt(np.maximum(1 - c * c, 0.0))
    a = np.where(np.abs(d[:, 0:1]) < 0.9, np.array([[1.0, 0.0, 0.0]]), np.array([[0.0, 1.0, 0.0]]))
    e1 = np.cross(d, a); e1 /= np.linalg.norm(e1, axis=1)[:, None]; e2 = np.cross(d, e1)
    return c[:, None] * d + (s * np.cos(ph))[:, None] * e1 + (s * np.sin(ph))[:, None] * e2


def _spectrum(c, E):
    """(energies, weights) of the TERMA of collimator c's line E: the mix of PKS's polyenergetic kernel (index.json)."""
    from . import pks
    rec = np.asarray(pks.physics().index['spectrum'][f'c{c}_{E:.4f}']['energiesWeights'], float)
    return rec[:, 0], rec[:, 1]


def _sources(rows, weight, dens, iso, zAxis, rng, n, spectral=True):
    """The chains' starts: positions (n, 3) mm from iso, directions (n, 3), energies (spectral: drawn from the TERMA
    shares of PKS's kernel mix, else the line's), collimator indices, and the TERMA (PKS units x mm3) each chain
    stands for."""
    from . import pks
    cells = []
    for c, ring, j, u in rows:
        ax, rho, dr, F, M = _radialTerma(c, ring)
        e1, e2 = pks.beamFrame(u, zAxis)
        d = np.asarray(pks._host(dens.sampleGrid(iso, u, e1, e2, ax, np.array([0.0, 1.0]), np.array([0.0, 1.0]), host=True)), float)[:, 0, 0]
        dz = ax[1] - ax[0]
        depth = (np.cumsum(d[::-1])[::-1] - 0.5 * d) * dz          # water above each z on the axis (source at +z)
        rows_ = np.flatnonzero(d > 0)                                 # the planes with water on the axis: the TERMA's
        if not rows_.size:                                            # other planes are zero, never drawn
            continue
        for E, _ in pks.physics().wb.LINES:
            W = np.zeros((len(ax), len(rho)))
            W[rows_] = F[E][rows_] * (d[rows_, None] * float(weight(c, ring))) * np.exp(-M[E][rows_] * depth[rows_, None])
            cells.append((c, u, e1, e2, E, ax, rho, dr, W))
    tot = np.array([cl[-1].sum() for cl in cells]); total = float(tot.sum())
    if not total > 0:
        return None
    k = rng.choice(len(cells), n, p=tot / total)
    X = np.empty((n, 3)); D = np.empty((n, 3)); En = np.empty(n); col = np.empty(n, int)
    order = np.argsort(k, kind='stable')                              # the chains of each cell, in their order
    bounds = np.searchsorted(k[order], np.arange(len(cells) + 1))
    for i, (c, u, e1, e2, E, ax, rho, dr, W) in enumerate(cells):
        m = order[bounds[i]:bounds[i + 1]]
        if not m.size:
            continue
        cdf = np.cumsum(W.ravel())                                     # the cell's voxels by their TERMA
        flat = np.minimum(np.searchsorted(cdf, rng.random(m.size) * cdf[-1], side='right'), W.size - 1)
        iz, ir = np.unravel_index(flat, W.shape)
        z = ax[iz] + (rng.random(m.size) - 0.5) * (ax[1] - ax[0]); r = rho[ir] + rng.random(m.size) * dr[ir]
        a = 2 * np.pi * rng.random(m.size)
        X[m] = z[:, None] * u + (r * np.cos(a))[:, None] * e1 + (r * np.sin(a))[:, None] * e2
        D[m] = -np.asarray(u, float); col[m] = geometry.COLLIMATORS.index(c)
        if spectral:
            es, ws = _spectrum(c, E)
            En[m] = es[rng.choice(len(es), m.size, p=ws / ws.sum())]
        else:
            En[m] = E
    return X, D, En, col, total / n


def _pool():
    """The processes the parts run on, started once (None: WORKERS 1, in this process)."""
    if WORKERS <= 1:
        return None
    if 'pool' not in _POOL:
        import multiprocessing
        from concurrent.futures import ProcessPoolExecutor
        keep = {k: os.environ.get(k) for k in THREAD_VARS}
        os.environ.update({k: '1' for k in THREAD_VARS})          # one thread each, read as each worker starts
        try:
            from .arrays import exitWithParent
            _POOL['pool'] = ProcessPoolExecutor(max_workers=WORKERS, mp_context=multiprocessing.get_context('spawn'),
                                                initializer=exitWithParent)
        finally:
            for k, v in keep.items():
                if v is None:
                    os.environ.pop(k, None)
                else:
                    os.environ[k] = v
    return _POOL['pool']


def _run(args):
    """The parts' tallies, in their order: on the processes; where they cannot start (a program whose main module
    the spawned processes cannot import, e.g. one read from standard input) in this process, said once: the parts'
    random streams are their own, so the numbers are the same."""
    global WORKERS
    pool = _pool()
    if pool is not None:
        from concurrent.futures.process import BrokenProcessPool
        try:
            return list(pool.map(_chains, args))
        except BrokenProcessPool:
            import sys
            print("PKS: the scatter beyond the head's surface runs in this process (its worker processes could not "
                  "start); the same numbers, slower", file=sys.stderr)
            _POOL.pop('pool', None); WORKERS = 1
    return [_chains(a) for a in args]


def _chains(args):
    """One part of the chains: from their starts (positions X mm from the focus, directions D, energies E0, collimator
    indices col) the energy their interactions from the second on leave in infinite water but not in the head, on the
    tally grid (mask: the head on it; lo: its corner, mm), (3,) + mask.shape float64 per unit TERMA of a chain."""
    X, D, E0, col, mask, lo, seed = args
    rng = np.random.default_rng(seed)
    shape = mask.shape
    diff = np.zeros((3,) + shape)
    n = len(E0)
    k = np.floor((X[:, ::-1] - lo) / STEP).astype(int)
    inb = np.all((k >= 0) & (k < np.array(shape)), axis=1)
    live = np.zeros(n, bool); live[inb] = mask[k[inb, 0], k[inb, 1], k[inb, 2]]   # a start outside the head is no TERMA
    c, E = _knSample(rng, E0); d = _turn(rng, D, c); inside = np.ones(n, bool)     # Compton at the start
    for _ in range(NORD):
        X, d, E, E0, col, inside = X[live], d[live], E[live], E0[live], col[live], inside[live]   # the live chains only
        n = len(E); live = np.ones(n, bool)
        if not n:
            break
        co, pe, ra = _xs(np.maximum(E, ECUT)); tot = co + pe + ra
        X = X + d * rng.exponential(1.0 / tot)[:, None]
        k = np.floor((X[:, ::-1] - lo) / STEP).astype(int)              # (z, y, x) indices
        inb = np.all((k >= 0) & (k < np.array(shape)), axis=1)
        here = np.zeros(n, bool); here[inb] = mask[k[inb, 0], k[inb, 1], k[inb, 2]]
        gone = ~(inside & here)                                          # deposited in infinite water, not in the head
        x = rng.random(n) * tot
        photo = (x < pe) | (E < ECUT); rayl = ~photo & (x < pe + ra)
        c, Ep = _knSample(rng, np.maximum(E, ECUT))
        dep = np.where(photo, E, np.where(rayl, 0.0, E - Ep)) / E0
        sel = gone & here                                                # only where the head is (the points are)
        np.add.at(diff, (col[sel], k[sel, 0], k[sel, 1], k[sel, 2]), -dep[sel])
        inside &= here; live &= ~photo
        d = np.where(rayl[:, None], d, _turn(rng, d, c)); E = np.where(photo, 0.0, np.where(rayl, E, Ep))
    return diff


def change(rows, weight, dens, iso, zAxis, points, nchain=None, spectral=True):
    """(3, n) float32: the change of the shot's dose (PKS's units, before the calibration) at `points` (Leksell mm),
    per collimator, from the scatter the head does not give.  rows: the shot's open beams (pks._beams), weight(c,
    ring): each beam's factor in the shot.  spectral: the chains start at the energies of PKS's kernel mix (its
    polyenergetic kernels); False: at the line's (for a dose from the line kernels alone)."""
    from scipy.ndimage import gaussian_filter, map_coordinates
    from . import pks
    rng = np.random.default_rng(SEED)
    n = int(nchain or NCHAIN)
    src = _sources(rows, weight, dens, iso, zAxis, rng, n, spectral)
    out = np.zeros((3, len(points)), np.float32)
    if src is None or not len(points):
        return out
    X, D, E0, col, w = src
    reach = float(dens.reach(iso)) + STEP
    ax = np.arange(-reach, reach + 1e-9, STEP)
    mask = np.asarray(pks._host(dens.sampleGrid(iso, np.array([0, 0, 1.0]), np.array([1.0, 0, 0]), np.array([0, 1.0, 0]),
                                                ax, ax, ax, host=True)), float) > 0.5          # (z, y, x) about iso
    shape = mask.shape
    lo = np.array([ax[0]] * 3) - STEP / 2
    seeds = np.random.SeedSequence(SEED + 1).spawn(CHUNKS)
    parts = np.array_split(np.arange(n), CHUNKS)
    args = [(X[p], D[p], E0[p], col[p], mask, lo, s) for p, s in zip(parts, seeds)]
    diff = np.zeros((3,) + shape)
    for part in _run(args):                                           # in the parts' order
        diff += part
    diff *= w / STEP ** 3
    m = mask.astype(float); norm = np.maximum(gaussian_filter(m, 1.0), 1e-6)   # smoothed within the head only
    at = ((np.asarray(points, float) - iso)[:, ::-1] - ax[0]) / STEP
    for j in range(3):
        if diff[j].any():
            out[j] = map_coordinates(np.where(mask, gaussian_filter(diff[j], 1.0) / norm, 0.0), at.T, order=1, mode='nearest')
    return out
