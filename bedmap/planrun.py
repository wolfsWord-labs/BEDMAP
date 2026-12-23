# Copyright (C) 2026 Alperen Sözer
# SPDX-License-Identifier: AGPL-3.0-or-later
# Free software under the GNU Affero General Public License, version 3 or later (LICENSE); commercial licence: COMMERCIAL.md.
"""One treatment plan from a TPS archive: per-shot dose, check against the exported RTDOSE, voxel BED.

Steps, as printed in the log:
  1 frame       Leksell -> DICOM transform from the archive's image registration; with an RTPLAN, the RTPLAN
                isocentres are reproduced as a check (or give the transform when no image stack is registered); a
                plan without its archive takes the frame of its sectors table (dicomplan.py)
  2 skull       the exported *Skull structure when the export has one (--skull auto), else the SSI radii (Zhang 2000
                model)
  3 focus       the engine's focus dose rate of every shot against the TPS's own (RTPLAN DoseRateSet; the
                archive's target weight for single-shot targets); without the archive the treatment-day dose rate is
                the one that meets the RTPLAN's focus dose rates in the median
  4 dose        every shot on the RTDOSE grid (or a Leksell box), within `reach` of a shot or where the RTDOSE is at
                least 0.25 Gy; with the setting limitTail off also on every RTDOSE voxel above tailFloorPct of the
                maximum and the gamma search around it
  5 check       against the RTDOSE: dose bands, Dice of the 50 % isodose, best single scale factor, gamma (above
                10 % of the maximum); with limitTail off also gamma global and local per level band down to
                tailFloorPct (long; for research and stress tests of the engine only)
  6 BED         Millar-Canney eq. 21 with the shots in delivery order (setting order 'auto': the order table or the
                order column of a sectors table when given, else the RTPLAN order when exported, else from the lowest
                shot to the nearest) and the chosen pauses; the other orders as a sensitivity line
  7 structures  rtss:<name> from the RTSTRUCT, lgp:<name> from the archive for volumes the export does not hold
                (structures.py); roles and names from <output>/structureRoles.json; the skull is one of them (DVH: head
                volume above a dose):
                BED and SFED statistics, DVH, BED-VH and SFED-VH, V10 / V12, protraction factor; plan-level V12 Gy and the volume above
                the BED of 12 Gy given at once
  8 volumes     dose and BED written in the frame of the plan's images (export.py)

Outputs in <output>/plans/<plan>__<profile>/ (<plan>: pseudonym and plan key, or with outputName 'archive' the .lgp file
name), written to <folder>.partial and moved into place when the plan is done; always: summary.json, dvh.csv,
the dose map (whole grid, flattened; shape in grid.json), far.npz (the 2 mm head grid), regions.npz and regions.json
(each structure's voxels), grid.json; the BED map except for TPS values; structures.csv when the plan has
structures.  The maps are dose.sparse.npz and bed.sparse.npz (only the voxels with a dose, maps.py), or with the setting
sparseMaps off dose.npy and bed.npy.  Chosen with the setting `outputs` (html by default):
  rtdose   RTDOSE_dose.dcm, RTDOSE_BED_ab<alpha/beta>.dcm and RTDOSE_SFED_ab<alpha/beta>.dcm, DICOM RT Dose objects for
           a planning system or viewer
  html     report.html, the interactive plan report (report.py)
  nrrd     dose.nrrd, BED_ab<alpha/beta>.nrrd and SFED_ab<alpha/beta>.nrrd for 3D Slicer
  shots    each shot's dose (one fraction) wherever the engine computed it: shots.npy (float32, shots x voxels) with
           shotIndex.npy (the voxels, flat indices into the dose map), farShots.npy (the points of the 2 mm head grid
           below the floor) and shots.json; a recomputation from them (setting fromSaved) needs no engine
  shotsBed the same where the BED is computed (the floor or more, and the structures' voxels), with nearDose.npy (the
           summed dose on every computed voxel); a recomputation from them computes the 2 mm head grid with the engine
"""
import copy
import csv
import json
import os
import shutil
import time
import traceback
from concurrent.futures import ProcessPoolExecutor
from datetime import date

import numpy as np
import pydicom

from .files import FAILED_SUFFIX, NOTRUN_SUFFIX, SUM_KIND, failedRuns, readBytes, readJson, runSummaries, safeName, writeJson, writeText
from . import bed as bedmod
from . import compare, delivery, dicomplan, dicomrt, dose, export, files, inventory, lgp, maps, profiles, report, rxsurface, skull, structures
from . import __version__
from .arrays import PLAN_MEMORY_GB, THREAD_VARS, availableMemoryGb, awakeSeconds, exitWithParent, gpuAvailable, memoryMode, processAlive

CO60_HALF_LIFE_DAYS = lgp.CO60_HALF_LIFE_DAYS
SETTINGS = dict(profile=profiles.DEFAULT_PROFILE, **bedmod.DEFAULTS, pauseModel='fixed', couchSpeed=10.0,
                couchOverheadSeconds=3.0, order='auto', skull='auto', grid='auto', spacing='auto', margin=25.0,
                reach=30.0, gpu=None, cpuMode='reference', gammaCriteria=['2,1', '3,1'], limitTail=True, tailFloorPct=1.0, doseFloor=1.0,
                bedrockPath=None, workers=None,
                outputs=['html'], sparseMaps=True, compareOrders=False, tables='ignore', dicomPatient='pseudonym', reportLanguage='en', outputName='pseudonym',
                skipDone=False, referenceCheck=None, memory='auto', fromSaved=False, tissues={}, targetTissue='', oarTissue='',
                calibrationGyPerMin=None, calibrationDate='', buildup=False, pksOutputFactors='own', pksRoiBoxes=[], tpsCoarseExport=None, alongside=(), fineSlots=[], structColours={})
from .files import TISSUE_KEYS  # noqa: E402  (one definition)
POSITIVE_SETTINGS = ('alphaBeta', 'fastHalfLife', 'slowHalfLife', 'couchSpeed', 'reach')
NON_NEGATIVE_SETTINGS = ('partition', 'intervalSeconds', 'couchOverheadSeconds', 'doseFloor', 'margin', 'tailFloorPct')


def checkSettings(settings):
    """Stop on a setting that is not one (a misspelt key would otherwise run with the default) or a value the equations
    are not defined for (a zero or negative alpha/beta or half-life, a partition outside 0-1, a couch that does not
    move), as BEDROCK's checkSettings does; the tissues' constants alike.  Returns the settings unchanged."""
    import difflib
    unknown = sorted(set(settings) - set(SETTINGS))
    if unknown:
        hints = [f"{k} (did you mean {', '.join(m)}?)" if (m := difflib.get_close_matches(k, SETTINGS, n=2)) else k for k in unknown]
        raise ValueError('not a setting: ' + '; '.join(hints))
    problems = []

    def check(where, name, value, positive, upTo=None):
        if isinstance(value, bool) or not isinstance(value, (int, float)) or not np.isfinite(value):
            problems.append(f'{where}{name} should be a number, not {value!r}')
        elif value < 0 or (positive and value == 0) or (upTo is not None and value > upTo):
            limit = 'above zero' if positive else 'zero or more' if upTo is None else f'between 0 and {upTo:g}'
            problems.append(f'{where}{name} should be {limit}, not {value!r}')
    for name in POSITIVE_SETTINGS + NON_NEGATIVE_SETTINGS:
        if name in settings:
            check('', name, settings[name], name in POSITIVE_SETTINGS, 1.0 if name == 'partition' else None)
    if settings.get('spacing', 'auto') != 'auto':
        check('', 'spacing', settings['spacing'], True)
    if settings.get('calibrationGyPerMin') is not None:
        check('', 'calibrationGyPerMin', settings['calibrationGyPerMin'], True)
    for tissue, values in (settings.get('tissues') or {}).items():
        for name in TISSUE_KEYS:
            if name in values:
                check(f'tissue {tissue}: ', name, values[name], name != 'partition', 1.0 if name == 'partition' else None)
    if problems:
        raise ValueError('; '.join(problems))
    return settings
SETTINGS_SPACING_MM = 1.0          # mm: the Leksell grid's voxels (setting spacing a number, or 'auto')
FINE_SPACING_MM = 0.5              # mm: spacing 'auto' for a plan whose smallest target is below SMALL_TARGET_CM3
SMALL_TARGET_CM3 = 4.0             # cm3: below it 1 mm voxels count the volume and the minimum dose 1-3 % off
TPS_CHECK_PROFILE = profiles.TPS_CHECK_PROFILE
RIDER, HOST = 'physicsTps', 'physicsTmr10'     # physicsTps rides on physicsTmr10's engine pass (one pass, two results)
NEAR_REFERENCE_GY = 0.25    # Gy: an RTDOSE voxel with this much or more is compared wherever it lies
FRAME_TOLERANCE_MM = 0.5    # mm: the most a frame (archive, export, image stack) may miss the shots by
from .files import SFED_LEVELS  # noqa: E402  (Gy: the volumes above these SFED levels, all and outside the targets)
FAR_SPACING, FAR_BOX = 2.0, (-10.0, 210.0)   # mm: the coarse Leksell grid over the head, below the dose floor (its box when
FAR_REACH = 250.0                              # the head surface gives no extent, farBox); mm from the frame centre at most
COVER_SUB = 3                                  # sub-points per axis in a 2 mm cell for the share the fine grid covers
_SUB = (np.arange(COVER_SUB) + 0.5) / COVER_SUB - 0.5
COVER_OFFSETS = FAR_SPACING * np.stack(np.meshgrid(_SUB, _SUB, _SUB, indexing='ij'), -1).reshape(-1, 3)
OUTPUTS = ('rtdose', 'nrrd', 'html', 'shots', 'shotsBed')
PIECE = 2_000_000                      # grid points at a time where a whole-grid step would need several copies of it
BED_PIECE = 1_000_000                  # voxels at a time in the BED (float32 doses, each voxel's shots contiguous)


def treatmentDayRate(plan):
    """Calibration dose rate decayed to the treatment date (Gy/min); a plan without its archive carries the rate taken
    from its RTPLAN (rateFromRtplan) unless the settings give the unit's calibration (calibrationFromSettings)."""
    if plan.get('treatmentDayGyPerMin') is not None:
        return plan['treatmentDayGyPerMin']
    return lgp.decayedRate(plan['calibrationGyPerMin'], plan['calibrationDate'], plan['treatmentDate'])


def transformed(points, A, out=None):
    """points @ A[:3, :3].T + A[:3, 3], a piece at a time: the same numbers as at once, without the copies."""
    out = np.empty((len(points), 3)) if out is None else out
    for a in range(0, len(points), PIECE):
        p = points[a:a + PIECE]
        dicomrt.affine(p[:, 0], p[:, 1], p[:, 2], A[:3, :3], A[:3, 3], out[a:a + PIECE])
    return out


class PlanShare:
    """What the profile runs of one plan (runRow) have in common, made by the first run and taken by the others: the
    archive's plan, the RTPLAN, the frame, the skull, the RTDOSE, the voxels near the shots, the structures with their
    voxels on both grids, and the 2 mm head grid.  None of it depends on the profile, and the runs of a row differ in
    nothing else.  A step that adds to the summary or the log (replay) adds the same entries and lines each time."""

    def __init__(self):
        self.store = {}

    def get(self, key, make):
        if key not in self.store:
            self.store[key] = make()
        return self.store[key]

    def replay(self, key, make, res, log):
        """make(res, log) once; every call returns its result and adds its summary entries and log lines."""
        if key not in self.store:
            r, lines = dict(flags=[]), []
            self.store[key] = (make(r, lines.append), r, lines)
        out, r, lines = self.store[key]
        for k, v in r.items():
            if k == 'flags':
                res['flags'].extend(v)
            else:
                res[k] = copy.deepcopy(v)
        for line in lines:
            log(line)
        return out


class Rows:
    """(n, 3) points made a piece at a time where they are sliced (transformed, voxelsInside), so that only the piece
    in use is in memory: make(a, b) gives rows a to b, the same numbers as the whole array would hold.  A boolean mask
    over the rows gives the rows it selects (made a piece at a time)."""

    def __init__(self, n, make):
        self.n, self.make = n, make

    def __len__(self):
        return self.n

    def __getitem__(self, s):
        if isinstance(s, slice):
            a, b, _ = s.indices(self.n)
            return self.make(a, b)
        mask = np.asarray(s, bool)
        return np.concatenate([np.zeros((0, 3))] + [self.make(a, min(a + PIECE, self.n))[mask[a:a + PIECE]]
                                                    for a in range(0, self.n, PIECE) if mask[a:a + PIECE].any()])


def tailVoxels(reference3d, spacing, S):
    """The voxels of the full check (setting limitTail off): the RTDOSE above tailFloorPct of its maximum, and around
    them every voxel the exact searches read for a distance of 3 mm, or of twice the largest distance criterion
    (compare.searchReach: the corners of the search block, 5.2 mm for 3 mm on a 1 mm grid)."""
    from scipy.ndimage import distance_transform_edt
    distance = max(3.0, 2.0 * max([float(c.split(',')[1]) for c in S['gammaCriteria'] or []] or [1.0]))
    reach = compare.searchReach(np.diag(np.asarray(spacing, float)), distance) + 1e-6
    above = reference3d >= S['tailFloorPct'] / 100.0 * reference3d.max()
    return distance_transform_edt(~above, sampling=spacing) <= reach


def nearShots(points, shots, reach):
    """True where a point is within `reach` of a shot's isocentre (a piece of the grid at a time)."""
    near = np.zeros(len(points), bool)
    centres = [np.array(s['isoLeksell'], float) for s in shots]
    for a in range(0, len(points), PIECE):
        p, m = points[a:a + PIECE], near[a:a + PIECE]
        if not len(p):
            continue
        # the distance column by column in two kept arrays, sqrt((x2 + y2) + z2): the numbers of
        # np.linalg.norm(p - centre, axis=1) without its (n, 3) copies; a shot farther than `reach` from the piece's
        # box (and a millimetre more) has none of its points
        x, y, z = (np.ascontiguousarray(p[:, k], float) for k in range(3))
        lo, hi = p.min(axis=0), p.max(axis=0)
        d, acc = np.empty(len(p)), np.empty(len(p))
        for c in centres:
            if np.any(c < lo - (reach + 1.0)) or np.any(c > hi + (reach + 1.0)):
                continue
            np.subtract(x, c[0], out=d); np.multiply(d, d, out=acc)
            np.subtract(y, c[1], out=d); np.multiply(d, d, out=d); acc += d
            np.subtract(z, c[2], out=d); np.multiply(d, d, out=d); acc += d
            np.sqrt(acc, out=acc)
            m |= acc <= reach
    return near


class Work:
    """The largest arrays of one plan (grid points, each shot's dose) in temporary files beside its output, for the
    memory setting 'low': the same values as in memory, read back by the system as needed; removed when the plan ends."""

    def __init__(self, folder):
        self.folder, self.arrays = folder, []
        shutil.rmtree(folder, ignore_errors=True)
        os.makedirs(folder, exist_ok=True)

    def zeros(self, name, shape, dtype=np.float64):
        a = np.lib.format.open_memmap(os.path.join(self.folder, name + '.npy'), mode='w+', dtype=dtype, shape=tuple(shape))
        self.arrays.append(a)
        return a

    def close(self, log=print):
        import gc
        self.arrays.clear(); gc.collect()
        shutil.rmtree(self.folder, ignore_errors=True)
        if os.path.isdir(self.folder):            # a file still open (Windows): say so rather than leave GB unseen
            log(f'  temporary files left in {self.folder}: remove the folder when the plan is not running')


REGISTRATION_WAIT_MAX_S = 1800     # the longest a plan waits for a registration's memory; then it goes on


def waitForRegistration(outDir, needGb, log, poll=5.0, most=REGISTRATION_WAIT_MAX_S):
    """Before a plan takes its memory: while an image registration is computing for this output folder and the free
    memory is short of what the plan needs, the plan waits (the registration does not).  No wait when the memory is
    enough or no registration runs; at most `most` seconds, and not past a safe stop."""
    from . import coreg
    waited = None
    while True:
        busy = coreg.registrationBusy(outDir)
        free = availableMemoryGb()
        if busy is None or free is None or free >= needGb:
            if waited is not None:
                log(f'  memory: continuing after {awakeSeconds() - waited:.0f} s')
            return
        if waited is not None and (stopRequested(outDir) or awakeSeconds() - waited > most):
            log(f'  memory: no longer waiting for the registration ({awakeSeconds() - waited:.0f} s'
                + (', a safe stop asked' if stopRequested(outDir) else '') + f'); {free:.1f} GB free')
            return
        if waited is None:
            waited = awakeSeconds()
            log(f'  waiting for the registration (memory): {free:.1f} GB free, the plan needs about {needGb:g} GB')
        time.sleep(poll)


def boxPoints(plan, spacing, margin):
    """A regular Leksell box around the isocentres: (points, shape, origin)."""
    iso = np.array([s['isoLeksell'] for s in plan['shots']], float)
    lo = np.floor((iso.min(axis=0) - margin) / spacing) * spacing
    hi = np.ceil((iso.max(axis=0) + margin) / spacing) * spacing
    X, Y, Z = np.meshgrid(*[np.arange(a, b + spacing / 2, spacing) for a, b in zip(lo, hi)], indexing='ij')
    return np.stack([X.ravel(), Y.ravel(), Z.ravel()], 1), X.shape, lo


_MASKS = {}


def planMasks(row, plan, withRtss):
    """(the RTSTRUCT's masks, the archive's masks) of a plan, built once for the plan in hand (autoSpacing and
    planStructures ask for the same ones; building an archive mask counts its volume slice by slice)."""
    key = (row.get('rtstruct') if withRtss else None,)
    if _MASKS.get('plan') is not plan or _MASKS.get('key') != key:
        rtss = dicomrt.structureMasks(row['rtstruct'], skipStar=False) if withRtss else {}
        _MASKS.clear(); _MASKS.update(plan=plan, key=key, masks=(rtss, dicomrt.archiveMasks(plan)))
    return _MASKS['masks']


def autoSpacing(row, plan, outDir, L2D):
    """(voxel size in mm, smallest target volume in cm3 or None) of the Leksell grid for spacing 'auto':
    FINE_SPACING_MM when the plan's smallest target (role target; its contour's volume) is below SMALL_TARGET_CM3,
    else SETTINGS_SPACING_MM.  A 1 mm grid counts a target of a few cm3 and its minimum dose a few per cent off
    (the voxel centres at its edge)."""
    rtss, lgpMasks = planMasks(row, plan, bool(row.get('rtstruct')) and L2D is not None)
    listed = row.get('structures') or structures.combined(
        structures.fromRtstruct([(n, '') for n in rtss]), structures.fromArchive(plan['volumes'], set(plan['registrations'])),
        plan.get('targets'))
    volumes = []
    for s in structures.resolved(inventory.planId(row), listed, outDir):
        mask = (rtss if s['key'].startswith('rtss:') else lgpMasks).get(s['name'])
        if s['role'] == 'target' and mask is not None and getattr(mask, 'volumeMm3', 0) > 0:
            volumes.append(mask.volumeMm3 / 1000.0)
    smallest = min(volumes) if volumes else None
    return (FINE_SPACING_MM if smallest is not None and smallest < SMALL_TARGET_CM3 else SETTINGS_SPACING_MM), smallest


_profileCache = {}


def _cachedProfile(profileName):
    """The profile of a worker job: its path, or (path, build-up on) for a table profile with the build-up option, or
    (path, build-up, 'outer') for the TPS-imitation form outside its box (tps.outerProfile)."""
    if profileName not in _profileCache:
        path, bu, form = (profileName + (None,))[:3] if isinstance(profileName, tuple) else (profileName, False, None)
        p = profiles.load(path)
        if form == 'outer':
            from . import tps
            p = tps.outerProfile(p)
        p.buildup = bool(bu) or bool(getattr(p, 'buildup', False))     # the option, or the profile's own (physicsTmr10, microDiamondDerived, filmDerived)
        _profileCache[profileName] = p
    return _profileCache[profileName]


def _cpuChunk(job):
    points, iso, sectors, rate, surface, profileName, gamma, fast = job[:8]
    _cachedProfile(profileName)
    if len(job) > 8:                                   # the one-pass forms: the profile, physicsTps, its outer form
        forms = [_cachedProfile(x) for x in (profileName,) + tuple(job[8])]
        return dose.shotDoseForms(np.asarray(points, dtype='float32' if fast else 'float64'), iso, sectors, rate, surface,
                                  forms, gammaDeg=gamma, fast=fast).astype(np.float32)
    return dose.shotDose(np.asarray(points, dtype='float32' if fast else 'float64'), iso, sectors, rate, surface,
                         _profileCache[profileName], gammaDeg=gamma, fast=fast).astype(np.float32)


def _cpuSectorPiece(job):
    """One sector of one shot on one piece, beam by beam (dose.sectorBeams)."""
    points, iso, sectors, sector, rate, surface, profileName, gamma, fast = job[:9]
    _cachedProfile(profileName)
    if len(job) > 9:
        forms = [_cachedProfile(x) for x in (profileName,) + tuple(job[9])]
        return dose.sectorBeamsForms(np.asarray(points, dtype='float32' if fast else 'float64'), iso, sectors, sector, rate,
                                     surface, forms, gamma, fast)
    return dose.sectorBeams(np.asarray(points, dtype='float32' if fast else 'float64'), iso, sectors, sector, rate, surface,
                            _profileCache[profileName], gamma, fast)


def packageVersions():
    """The versions of Python and of the packages the numbers come from (summary.json 'packages'): numpy, scipy, pydicom,
    and wgpu / CuPy when loaded (the GPU paths)."""
    import platform
    import sys
    out = dict(python=platform.python_version())
    for name in ('numpy', 'scipy', 'pydicom', 'wgpu', 'cupy'):
        m = sys.modules.get(name)
        if m is None and name in ('numpy', 'scipy', 'pydicom'):
            m = __import__(name)
        if m is not None:
            out[name] = str(getattr(m, '__version__', '?'))
    return out


def cpuName(S):
    """'CPU' or, in the fast mode, 'CPU (fast: single precision, 2 mm skull entry grid)', for the log and summary.json."""
    return f'CPU (fast: single precision, {dose.FAST_ENTRY_GRID_MM:g} mm skull entry grid)' if S.get('cpuMode') == 'fast' else 'CPU'


def gpuName(profile=None):
    """'GPU: <card> (<backend>)' for the log; PKS names its own device (CuPy on NVIDIA, else WebGPU, else the CPU)."""
    if getattr(profile, 'engine', None) == 'pks':
        from . import pks
        return pks.deviceName()
    from . import wgpuEngine
    return f'GPU: {wgpuEngine.adapterName()}'


def _gpuChunk(job, profile, forms=None):
    """One shot on a piece of the points on the GPU (wgpuEngine: WebGPU, every vendor), (3, n) float32 in Gy/min;
    with forms (len(forms), 3, n)."""
    points, iso, sectors, rate, surface, _, gamma = job[:7]
    if getattr(profile, 'engine', None) == 'pks':     # PKS: its own engine (bedmap/pks.py), no WebGPU adapter needed
        return dose.shotDose(points, iso, sectors, rate, surface, profile, 1.0, None, gamma)
    from . import wgpuEngine
    return wgpuEngine.engine().shotDose(points, iso, sectors, rate, surface, profile, gamma, forms=forms)


_POOL = {}


def cpuPool(workers):
    """One process pool for the CPU dose, kept while the process lives (not started again for every grid; the program
    runs each plan in a process of its own, so a plan's pool and its workers' tables are its own).  Its
    workers use one thread each for the linear algebra: as many busy threads as cores (several threads per worker
    only wait on one another); the numbers are the same bit for bit."""
    if _POOL.get('workers') != workers:
        if _POOL.get('pool') is not None:
            _POOL['pool'].shutdown()
        os.environ.update({k: '1' for k in THREAD_VARS})   # read by each worker as it starts (this process has its own)
        import multiprocessing
        _POOL.update(workers=workers, pool=ProcessPoolExecutor(max_workers=workers, mp_context=multiprocessing.get_context('spawn'),
                                                               initializer=exitWithParent))
    return _POOL['pool']


def tissueOf(item, S):
    """The tissue of a structure: the name of its BED constants among S['tissues'], '' for the run's own; its own choice
    (the structure table), else its role's (targetTissue, oarTissue)."""
    name = item.get('tissue') or (S['targetTissue'] if item['role'] == 'target' else S['oarTissue'] if item['role'] == 'oar' else '')
    return name if name in S['tissues'] else ''


def tissueMapName(name):
    """The map (and far.npz array) of a tissue's BED."""
    return 'bed_tissue_' + safeName(name)


def tissueConstants(S, name):
    """The BED constants of a tissue ('' the run's own) as bedmod.constants gives them."""
    return bedmod.constants(S if not name else S['tissues'][name])


def engineTables(profile):
    """The SHA-256 (12 hex) of the PKS beam tables' index for a "pks" profile (it holds every table's own checksum),
    else None: with profileSha the run names every input of its dose."""
    if getattr(profile, 'engine', None) != 'pks':
        return None
    import hashlib
    from . import pks
    return hashlib.sha256(readBytes(os.path.join(pks.TABLES, 'index.json'))).hexdigest()[:12]


def shotKey(row, S, profile, grid, shape, plan, L2D, skullNote):
    """What each shot's dose depends on (shots.json): a recomputation from saved doses needs all of it unchanged."""
    key = dict(plan=inventory.planId(row), profile=profile.name, profileSha=profiles.digest(profile.path)[:8], version=__version__,
               grid=grid, shape=[int(x) for x in shape], skull=skullNote, headModel=skull.headModelKey(), nShots=len(plan['shots']),
               frame=None if L2D is None else np.round(np.asarray(L2D, float), 4).tolist(),
               rate=round(float(treatmentDayRate(plan)), 6), pksRoiBoxes=S.get('pksRoiResolved') or [],   # (pksRoi.prepare)
               **{k: S[k] for k in ('reach', 'spacing', 'margin', 'limitTail',
                                                                                 'tailFloorPct', 'cpuMode', 'buildup',
                                                                                 'pksOutputFactors', 'tpsCoarseExport')})
    return json.loads(json.dumps(key))


def saveShots(od, level, doses, near, hasBed, farShots, nearDose, key):
    """Each shot's dose (one fraction) into the run folder (shots.npy, shotIndex.npy, shots.json): level 'shots' every computed voxel and the 2 mm
    head grid, 'shotsBed' the voxels with BED and the summed dose of every computed voxel."""
    nearIdx = np.flatnonzero(near).astype(np.int64 if len(near) >= 2 ** 31 else np.int32)
    if level == 'shots':
        if getattr(doses, 'filename', None) and os.path.exists(doses.filename):      # memory 'low': the file as it is
            doses.flush(); shutil.copyfile(doses.filename, os.path.join(od, 'shots.npy'))
        else:
            np.save(os.path.join(od, 'shots.npy'), doses)
        np.save(os.path.join(od, 'shotIndex.npy'), nearIdx)
        np.save(os.path.join(od, 'farShots.npy'), np.asarray(farShots, np.float32))
    else:
        cols = np.flatnonzero(hasBed[near])
        np.save(os.path.join(od, 'shots.npy'), np.asarray(doses[:, cols], np.float32))
        np.save(os.path.join(od, 'shotIndex.npy'), nearIdx[cols])
        np.save(os.path.join(od, 'nearDose.npy'), np.asarray(nearDose, np.float32))
    with open(os.path.join(od, 'shots.json'), 'w', encoding='utf-8') as f:
        json.dump(dict(level=level, key=key, nearCount=len(nearIdx), nShots=int(doses.shape[0])), f, indent=1)


def loadShots(folder, key, near):
    """The saved doses of a run folder for a recomputation: dict(level, columns (into the near voxels), shots, and far
    (level 'shots') or nearDose (level 'shotsBed')); RuntimeError when there are none or they belong to other settings."""
    def path(name):
        return os.path.join(folder, name)
    if not os.path.exists(path('shots.json')):
        raise RuntimeError('no saved dose of each shot in the run folder: run with the engine, with the output shots or shotsBed')
    meta = readJson(path('shots.json'), encoding='utf-8')
    differ = [k for k in key if meta['key'].get(k) != key[k]]
    nearIdx = np.flatnonzero(near)
    if differ or meta['nearCount'] != len(nearIdx):
        raise RuntimeError('the saved doses were computed with other settings (' + ', '.join(differ or ['computed voxels'])
                           + '): run with the engine')
    idx = np.load(path('shotIndex.npy'))
    pos = np.searchsorted(nearIdx, idx)
    if np.any(pos >= len(nearIdx)) or np.any(nearIdx[np.minimum(pos, len(nearIdx) - 1)] != idx):
        raise RuntimeError('the saved doses do not match the computed voxels: run with the engine')
    out = dict(level=meta['level'], columns=pos, shots=np.load(path('shots.npy')))
    if meta['level'] == 'shots':
        out['far'] = np.load(path('farShots.npy'))
    else:
        out['nearDose'] = np.load(path('nearDose.npy'))
    return out


def shotDoses(plan, points, profile, surface, gpu, workers=None, chunk=200000, progress=None, out=None, fast=False, tpsInside=None):
    """Dose of every shot at every point (Gy): float32 array (nShots, nPoints), archive order (into `out` when given,
    zeros of that shape).  GPU in single precision, CPU in double precision spread over processes (each shot's
    collimators summed in float32); `fast`: the CPU in the fast mode of dose.beams.  progress(done, total): called as
    the pieces finish (about every tenth).  tpsInside (a ray profile): a bool per point, the points inside the
    calculation cubes; returns (out, the physicsTps doses from the same pass: the profile without its size table
    inside, P(r) alone outside; on the GPU dose.FORM_NO_SIZE / FORM_FOCAL, on the CPU physicsTps and its outer form
    beside the profile in one pass over the beams, dose.shotDoseForms), the same bits as physicsTps's own pass."""
    rate = treatmentDayRate(plan)
    n = len(plan['shots'])
    out = np.zeros((n, len(points)), np.float32) if out is None else out
    if gpu:
        chunk = max(chunk, 1000000)
    if getattr(profile, 'engine', None) == 'pks':                   # PKS: every beam once per shot, all points at once,
        chunk, gpu = max(len(points), 1), True                       # in this process (its own GPU code, bedmap/pks.py)
    forms = cpuForms = None
    if tpsInside is not None:
        if getattr(profile, 'engine', None) == 'pks':
            raise ValueError('the one-pass forms run with a ray profile')
        if gpu:
            forms = (dose.FORM_FULL | (dose.FORM_BUILDUP if getattr(profile, 'buildup', False) else 0), dose.FORM_NO_SIZE,
                     dose.FORM_FOCAL)                                 # physicsTps: no build-up (as the TPS)
        else:                                                         # the profiles themselves, as their own runs name them
            rider = profile.path if getattr(profile, 'tps', None) else profiles.load(RIDER).path
            cpuForms = (rider, (rider, False, 'outer'))
        alongside = np.zeros((n, len(points)), np.float32)
    jobs = [(i, a) for i in range(n) for a in range(0, len(points), chunk)]
    args = [(points[a:a + chunk], np.array(plan['shots'][i]['isoLeksell'], float), plan['shots'][i]['sectors'], rate, surface,
             (profile.path, bool(getattr(profile, 'buildup', False)), 'outer') if getattr(profile, 'tpsOuter', False) else
             (profile.path, True) if getattr(profile, 'buildup', False) else profile.path,
             plan['shots'][i].get('gamma', 90.0), bool(fast) and not gpu) + ((cpuForms,) if cpuForms else ()) for i, a in jobs]
    if not gpu:
        workers = workers or max(1, (os.cpu_count() or 2) - 1)
        if len(jobs) < workers:
            return bySector(plan, args, jobs, out, chunk, workers, progress, (tpsInside, alongside) if cpuForms else None)
    step, said = max(1, len(jobs) // 10), [0]

    def tell(k):
        if progress and (k - said[0] >= step or k == len(jobs)) and k:
            said[0] = k; progress(k, len(jobs))
    if gpu:
        results = (_gpuChunk(x, profile, forms) for x in args)
    else:
        results = cpuPool(workers).map(_cpuChunk, args, chunksize=1) if workers > 1 and len(jobs) > 1 else map(_cpuChunk, args)
    for k, ((i, a), r) in enumerate(zip(jobs, results), start=1):   # each piece into place as it comes
        if forms is not None or cpuForms:
            q = np.where(tpsInside[a:a + chunk][None, :], r[1], r[2]) * plan['shots'][i]['minutes']
            alongside[i, a:a + chunk] = (q[0] + q[1]) + q[2]
            r = r[0]
        p = r * plan['shots'][i]['minutes']                      # (3 collimators, points), float32
        out[i, a:a + chunk] = (p[0] + p[1]) + p[2]
        tell(k)
    return (out, alongside) if forms is not None or cpuForms else out


def bySector(plan, args, jobs, out, chunk, workers, progress=None, forms=None):
    """shotDoses on the CPU when there are fewer pieces than cores (a plan of few shots): each piece split again by
    sector, its beams sent back one by one and added in the order and the precision one process would add them (float32
    in the fast mode), then the skin table of a profile with the build-up, as dose.shotDose: the dose is the same to the
    last bit and every core has work.  forms: (tpsInside, alongside) of the one-pass forms (shotDoses): each piece's
    physicsTps doses into alongside, combined as shotDoses combines them; returns (out, alongside) then."""
    from . import geometry
    parts = [(n, k) for n, (i, a) in enumerate(jobs) for k in geometry.SECTOR_ORDER if int(plan['shots'][i]['sectors'][k - 1])]
    sub = [args[n][:3] + (k,) + args[n][3:] for n, k in parts]
    nf = 1 + len(args[0][8]) if forms is not None else 0                # the profile and its forms
    step, said = max(1, len(sub) // 10), [0]
    last = {n: m for m, (n, k) in enumerate(parts)}          # the place of each piece's last sector
    acc = None
    # the sectors come back in the order sent (piece by piece, SECTOR_ORDER within): each is added as it comes and let
    # go.  Each collimator has its own sum, so its beams are added in SECTOR_ORDER, as one process adds them
    for m, ((n, k), r) in enumerate(zip(parts, cpuPool(workers).map(_cpuSectorPiece, sub, chunksize=1))):
        i, a = jobs[n]
        fast = bool(args[n][7])
        if acc is None:
            acc = np.zeros(((nf,) if nf else ()) + (3, len(args[n][0])), np.float32 if fast else np.float64)
        ci = geometry.COLLIMATORS.index(int(plan['shots'][i]['sectors'][k - 1]))
        if nf:
            for f in range(nf):
                for row in r[f]:
                    acc[f, ci] += row
        else:
            for row in r:
                acc[ci] += row
        del r
        if last[n] == m:
            specs = (args[n][5],) + (tuple(args[n][8]) if nf else ())
            pts = np.asarray(args[n][0], dtype='float32' if fast else 'float64')
            for f, spec in enumerate(specs):
                if _cachedProfile(spec).buildup:                    # the skin table, as dose.shotDose applies it
                    skin = dose.skinFactor(args[n][4], pts, acc.dtype)[None, :]
                    if nf:
                        acc[f] *= skin
                    else:
                        acc *= skin
            minutes = plan['shots'][i]['minutes']
            if nf:                                                  # combined as shotDoses combines a piece of forms
                r3 = acc.astype(np.float32)
                q = np.where(forms[0][a:a + chunk][None, :], r3[1], r3[2]) * minutes
                forms[1][i, a:a + chunk] = (q[0] + q[1]) + q[2]
                p = r3[0] * minutes
            else:
                p = acc.astype(np.float32) * minutes
            out[i, a:a + chunk] = (p[0] + p[1]) + p[2]
            acc = None
        if progress and (m + 1 - said[0] >= step or m + 1 == len(sub)):
            said[0] = m + 1; progress(m + 1, len(sub))
    return (out, forms[1]) if nf else out


def archiveDigest(plan):
    """What the Output tab reads from the archive (dose rates, output factors, the shots' times and sectors), kept in
    summary.json so that a folder computed on another computer shows it without the data."""
    keys = ('minutes', 'minutesAtCalibration', 'collimator', 'blocked')
    return dict(calibrationGyPerMin=plan.get('calibrationGyPerMin'), outputFactor4=plan.get('outputFactor4'),
                outputFactor8=plan.get('outputFactor8'), shots=[{k: s.get(k) for k in keys} for s in plan['shots']])


def exportedSkull(rtstructPath, leksellToDicom):
    """The *Skull structure carried into the Leksell frame, as a RadialSurface; its `cranialZ` is the Leksell z of
    the cranial-most contour plane (z grows caudally)."""
    cs = skull.headContours(pydicom.dcmread(rtstructPath))
    D2L = np.linalg.inv(leksellToDicom)
    csL = [c @ D2L[:3, :3].T + D2L[:3, 3] for c in cs]
    pts = np.concatenate(csL)
    centre = np.array([pts[:, 0].mean(), pts[:, 1].mean(), 0.5 * (pts[:, 2].min() + pts[:, 2].max())])
    surface = skull.RadialSurface.fromContours(csL, centre=centre)
    surface.cranialZ = min(float(c[:, 2].mean()) for c in csL)
    return surface


SKULL_BEYOND_SHARE = 0.01     # skull 'auto': the share of the beam weight at the foci that may enter cranial of the
SKULL_BEYOND_MARGIN_MM = 1.0  # exported *Skull's last contour plane (more than this beyond it) before the SSI radii
                              # are taken instead.  The export holds the TPS's head only on the slices of the image
                              # stack; above them the surface is filled in, so the depths of the beams entering there
                              # are less certain.


def beyondContours(plan, surface):
    """Share of the shots' beam weight at their own foci (shot time x output factor x attenuation x inverse square)
    whose entry on the exported *Skull lies more than SKULL_BEYOND_MARGIN_MM cranial of its cranial-most contour
    plane, where the surface is filled in rather than read from the export; 0 for a surface without `cranialZ`."""
    zTop = getattr(surface, 'cranialZ', None)
    if zTop is None:
        return 0.0
    num = den = 0.0
    for s in plan['shots']:
        iso = np.array(s['isoLeksell'], float)
        S, B, _, W, _, V, M = dose.beamList(iso, s['sectors'], 1.0, s['gamma'])
        if not len(S):
            continue
        t = np.linalg.norm(iso - S, axis=1)
        t0 = np.array([float(surface.entryDistance(S[j], iso[None])[0]) for j in range(len(S))])
        w = float(s['minutes']) * W * np.exp(-M * (t - t0)) * (V / t) ** 2
        num += float(w[(S + t0[:, None] * B)[:, 2] < zTop - SKULL_BEYOND_MARGIN_MM].sum()); den += float(w.sum())
    return num / den if den > 0 else 0.0


def farBox(surface):
    """(lo, hi) per axis (mm, on the 2 mm lattice) of the coarse head grid: the head surface's own extent and a voxel
    more; FAR_BOX on every axis for a surface that gives none (the SSI sphere and cylinder), and never beyond FAR_REACH
    of the frame centre.  The head of a plan reaches below z = 210 (+z is inferior), so the box follows the surface."""
    if hasattr(surface, 'r') and hasattr(surface, 'theta'):
        T, P = np.meshgrid(np.radians(surface.theta), np.radians(surface.phi), indexing='ij')
        d = np.stack([np.sin(T) * np.cos(P), np.sin(T) * np.sin(P), np.cos(T)], -1)
        pts = surface.centre + surface.r[..., None] * d
        lo, hi = pts.reshape(-1, 3).min(axis=0) - FAR_SPACING, pts.reshape(-1, 3).max(axis=0) + FAR_SPACING
    else:
        lo, hi = np.full(3, FAR_BOX[0]), np.full(3, FAR_BOX[1])
    centre = skull.FRAME_CENTRE
    lo, hi = np.maximum(lo, centre - FAR_REACH), np.minimum(hi, centre + FAR_REACH)
    return np.floor(lo / FAR_SPACING) * FAR_SPACING, np.ceil(hi / FAR_SPACING) * FAR_SPACING


def headGrid(surface):
    """(lo, shape, head, points) of the 2 mm Leksell grid over the head (farBox): its corner, shape, the flat indices
    of its points inside the head and those points."""
    lo, hi = farBox(surface)
    axes = [np.arange(lo[k], hi[k] + FAR_SPACING / 2, FAR_SPACING) for k in range(3)]
    shape = tuple(len(a) for a in axes)
    X, Y, Z = np.meshgrid(*axes, indexing='ij')
    pts = np.stack([X.ravel(), Y.ravel(), Z.ravel()], 1)
    del X, Y, Z
    head = np.flatnonzero(np.asarray(surface.inside(pts), bool))
    return lo, shape, head, pts[head]


def courseBed(d, T, P, stretch, constants):
    """The BED of a course at points: d each shot's dose of one fraction (shots, points) in delivery order, T their
    times (h) on the plan's day, P the pauses; stretch: each fraction's times against the plan's day (fractionDays).
    float64."""
    return sum(stretch.count(f) * np.asarray(bedmod.bed(d, T * f, P, **constants), np.float64) for f in sorted(set(stretch)))


def farField(plan, surface, profile, gpu, S, order, covered, log, saved=None, tissues=None, grid=None, shared=None, rider=None,
             stretch=(1.0,)):
    """Dose and BED on a 2 mm Leksell grid over the head, where the fine grid has no dose of the floor or more
    (`covered(points)`: True where it has): structure statistics take these places from here.  Returns
    dict(origin, spacing, shape, head (flat indices inside the head), fine (bool per head point: taken from the fine
    grid), dose, bed (per head point; filled only where not fine), shots (each shot's dose at the points not fine; from
    `saved` when it holds them), tissueBed {name: BED per head point with the constants of tissues[name]}); grid: the
    headGrid of the surface when already made.  The doses are computed at every head point and the points not fine
    taken (which points the fine grid covers depends on the profile; a dose at a point never does).  The dose is one
    fraction's, the BED the course's (stretch: each fraction's shot times, fractionDays).  rider: physicsTps
    riding on this profile's pass (alongsideTps): its far form (P(r) alone) at the head points from the same pass, kept
    in `shared` for its run, which takes it from there."""
    lo, shape, head, pts = grid or headGrid(surface)
    fine = covered(pts)
    todo = ~fine
    dose_ = np.zeros(len(pts)); bed_ = np.zeros(len(pts))
    t1 = awakeSeconds()
    d32 = np.zeros((len(plan['shots']), 0), np.float32)
    keep = ('tpsFarAlongside', getattr(profile, 'path', None), len(pts))
    got = shared.store.pop(keep, None) if shared is not None and getattr(profile, 'tpsOuter', False) else None
    if saved is not None and saved.shape == (len(plan['shots']), int(todo.sum())):
        d32 = saved
        log('  7 head grid: the saved dose of each shot')
    elif got is not None:
        d32 = got[:, todo]
        log('  7 head grid: from the pass of the profile it rides on')
    elif todo.any():
        tell = lambda k, n: log(f'  7 head grid: dose {100 * k // n} %')   # noqa: E731
        if rider is not None:
            allPts, alongside = shotDoses(plan, pts, profile, surface, gpu, S['workers'], fast=S['cpuMode'] == 'fast',
                                          progress=tell, tpsInside=np.zeros(len(pts), bool))
            shared.store[('tpsFarAlongside', rider.path, len(pts))] = alongside
        else:
            allPts = shotDoses(plan, pts, profile, surface, gpu, S['workers'], fast=S['cpuMode'] == 'fast', progress=tell)
        d32 = np.ascontiguousarray(allPts[:, todo])
        del allPts
    if todo.any():
        d = d32.astype(np.float64)
        shots = [plan['shots'][i] for i in order]
        T = np.array([s['minutes'] for s in shots]) / 60.0
        P = delivery.pauses(shots, S['pauseModel'], S['intervalSeconds'], S['couchOverheadSeconds'], S['couchSpeed'])
        dose_[todo] = d.sum(axis=0)
        d = d[order]                                   # in delivery order, once for every tissue
        bed_[todo] = courseBed(d, T, P, list(stretch), bedmod.constants(S))
    tissueBed = {n: np.zeros(len(pts)) for n in tissues or {}}
    for n, c in (tissues or {}).items():
        if todo.any():
            tissueBed[n][todo] = courseBed(d, T, P, list(stretch), c)
    log(f'  7 below {S["doseFloor"]:g} Gy and outside the fine grid: {todo.sum()} points of a {FAR_SPACING:g} mm grid over '
        f'the head ({len(pts) * FAR_SPACING ** 3 / 1000:.0f} cm3) in {awakeSeconds() - t1:.0f} s')
    return dict(origin=np.asarray(lo, float), spacing=FAR_SPACING, shape=shape, head=head, fine=fine, dose=dose_,
                bed=bed_, points=pts, shots=d32, tissueBed=tissueBed)


def voxelsInside(masks, points, piece=PIECE, within=None):
    """For each of `masks` the indices of the points inside it (mask.inside, sorted), a piece of the points at a time:
    each piece is made once and tested against every mask (points made a piece at a time, planrun.Rows, cost more than
    most tests).  within (bool per point): only those points are tested (a test is point by point, so
    the points found are those of the whole test that lie within)."""
    found = [[np.zeros(0, np.intp)] for _ in masks]
    for a in range(0, len(points), piece):
        sel = None
        if within is not None:
            sel = np.flatnonzero(within[a:a + piece])
            if not len(sel):
                continue
        p = points[a:a + piece]
        if sel is not None:
            p = p[sel]
        for f, mask in zip(found, masks):
            hit = np.flatnonzero(np.asarray(mask.inside(p), bool))
            if len(hit):
                f.append(a + (hit if sel is None else sel[hit]))
    return [np.concatenate(f) for f in found]


def structureVoxels(items, points, pointsDicom):
    """{place in items: the fine-grid voxels inside the structure} for every structure but the skull: the masks of one
    frame together, so the grid's points are made once per frame and not once per structure."""
    out = {}
    for frame, pts in (('dicom', pointsDicom), ('leksell', points)):
        which = [i for i, (s, m, f) in enumerate(items) if s['role'] != 'skull' and f == frame]
        if which:
            out.update(zip(which, voxelsInside([items[i][1] for i in which], pts)))
    return {i: out[i] for i in sorted(out)}


def planFolder(row, inv, outputName, profileName):
    """<output>/plans/<plan>__<profile>.  <plan>: the pseudonym and plan key, or (outputName 'archive') the name of the
    .lgp file, with the plan key added when the archive holds more than one plan."""
    if outputName == 'archive' and row.get('archive'):
        stem = os.path.splitext(row['archive'])[0]
        same = [r for r in inv['plans'] if r.get('archive') == row['archive']]
        name = stem if len(same) < 2 else f"{stem}_{row['key']}"
    else:
        name = f"{row['pseudonym']}_{row['key']}"
    return safeName(f'{name}__{profileName}')


REPLACED = '.replaced'          # <plans>/.replaced: old results moved aside, removed once the new one is in place


def replaceFolder(tmp, od, log):
    """Put the finished output of a plan in place of the previous one; the previous one stays until this point, so
    a stopped run never leaves a half-written folder under the final name.  The previous one is moved aside whole first
    (a rename; it fails as a whole when a file of it is open) and removed after; it is never removed in part under the
    final name."""
    if os.path.isdir(od):
        aside = os.path.join(os.path.dirname(od), REPLACED, os.path.basename(od) + time.strftime('_%Y%m%d-%H%M%S'))
        try:
            os.makedirs(os.path.dirname(aside), exist_ok=True)
            os.replace(od, aside)
        except OSError as e:         # a file of the old result is open (e.g. in the window): keep the new one beside it
            alt = od + time.strftime('_%Y%m%d-%H%M%S')
            os.replace(tmp, alt)
            log(f'  could not replace {od} ({e.strerror}); the new result is in {alt}')
            return alt
        shutil.rmtree(aside, ignore_errors=True)
        if os.path.isdir(aside):
            log(f'  the previous result could not be removed entirely: {aside}')
    for attempt in range(3):         # Windows: the removed folder can linger a moment (pending delete, an indexer)
        try:
            os.replace(tmp, od)
            return od
        except OSError:
            if attempt == 2:
                raise
            time.sleep(0.5)
    return od


def planFrame(plan, rtplanShots, res, log):
    """Step 1: (L2D, note), the Leksell -> DICOM affine of a plan from a registered image stack, checked against and if
    need be replaced by the RTPLAN shot positions; (None, '') without either.  Adds frameCheckMm and a flag to res."""
    L2D, note = None, ''
    if plan.get('source') == 'dicom':                # no archive: the frame of the sectors table (dicomplan.buildPlan)
        L2D, note = np.array(plan['leksellToDicom'], float), plan['frameNote']
        res['frameSource'] = plan['frameSource']
    elif plan['registrations']:
        try:
            L2D = lgp.leksellToDicom(plan); note = 'registration of ' + lgp.defaultStack(plan)
        except ValueError as e:              # only single-slice stacks are registered: no frame from the images
            log(f'  1 frame: {e}; the RTPLAN shot positions give the frame')
    if rtplanShots and plan.get('source') == 'dicom':
        res['frameCheckMm'] = float(plan['frameResidualMm'])
        if plan['frameResidualMm'] > FRAME_TOLERANCE_MM:
            res['flags'].append(f"frame: the Leksell x, y, z of the sectors table meet the RTPLAN isocentres to {plan['frameResidualMm']:.2f} mm")
    if plan.get('source') == 'dicom' and plan['frameSource'] == 'aligned':
        res['flags'].append('frame aligned with the image axes (no confirmed indicator rods, the shots do not fix its rotation): '
                            'the beams lean by the tilt of the frame in the scanner, often 1-2 degrees')
    elif rtplanShots:
        fromShots, residual = lgp.affineFromShots(plan, rtplanShots)
        if L2D is None:
            L2D, note = fromShots, f'RTPLAN shot positions (residual {residual:.2f} mm)'
        else:
            pair = delivery.pairByTime(plan['shots'], rtplanShots)

            def isoError(M):
                if not np.all(np.isfinite(M)):
                    return np.inf
                return max(np.linalg.norm(M[:3, :3] @ np.array(s['isoLeksell']) + M[:3, 3] - rtplanShots[j]['isoDicom'])
                           for s, j in zip(plan['shots'], pair, strict=True))
            err = isoError(L2D)
            if err > FRAME_TOLERANCE_MM:         # another registered stack, fused ones too, may hold the export's DICOM frame
                for stack, r in plan['registrations'].items():
                    if len(r.get('sopInstanceUids') or []) < 2:
                        continue                 # a single slice has no frame of its own
                    try:
                        with np.errstate(all='ignore'):
                            M = lgp.leksellToDicom(plan, stack)
                    except Exception as e:  # noqa: BLE001  (a stack that gives no frame: the next one)
                        log(f'  1 frame: registration of {stack} not usable ({e!r})'); continue
                    if np.all(np.isfinite(M)) and isoError(M) < err:
                        L2D, err, note = M, isoError(M), 'registration of ' + stack
            if err > FRAME_TOLERANCE_MM and isoError(fromShots) < err:  # no stack fits: the RTPLAN shot positions
                L2D, err, note = fromShots, isoError(fromShots), f'RTPLAN shot positions (residual {residual:.2f} mm)'
            note += f'; RTPLAN isocentres reproduced to {err:.2f} mm'
            res['frameCheckMm'] = float(err)
            if err > 0.5:
                res['flags'].append(f'frame: RTPLAN isocentres off by {err:.2f} mm')
    log(f'  1 frame: {note or "none (Leksell box only)"}')
    return L2D, note


def planSkull(row, plan, L2D, S):
    """Step 2: (surface, note): as the setting `skull` asks, the exported *Skull or the skull-scaling instrument's
    radii; (None, why) when the one asked for is not there.  'auto': the exported *Skull when the beams enter where
    its contours are (beyondContours at most SKULL_BEYOND_SHARE), else the SSI radii when the plan has them, else the
    *Skull with its filled-in part said.  An exported surface carries its `beyondShare`."""
    hasExport = bool(row['rtstruct'] and row.get('skullStructure') and L2D is not None)
    hasSsi = bool(plan['skullRadii'])
    mode = S['skull'] if S['skull'] != 'auto' else ('export' if hasExport else 'ssi')
    if mode == 'export' and hasExport:
        surface = exportedSkull(row['rtstruct'], L2D)
        surface.beyondShare = share = beyondContours(plan, surface)
        if share <= SKULL_BEYOND_SHARE:
            return surface, 'exported *Skull (RTSTRUCT)'
        beyond = (f'{100 * share:.1f} % of the beam weight at the foci enters cranial of its last contour, where the '
                  f'surface is filled in')
        if S['skull'] == 'auto' and hasSsi:
            ssi, note = skull.ssiSkull(plan['skullRadii'])
            return ssi, f'{note} (auto: the exported *Skull ends below the beams: {beyond})'
        return surface, f"exported *Skull (RTSTRUCT); {beyond}" + ('' if hasSsi else ' (no SSI radii to take instead)')
    if mode == 'ssi' and hasSsi:
        return skull.ssiSkull(plan['skullRadii'])
    return None, (f"skull {S['skull']} not available (SSI radii: {'yes' if plan['skullRadii'] else 'no'}, "
                  f"exported *Skull: {'yes' if hasExport else 'no'})")


def calibrationFromSettings(S):
    """(dose rate Gy/min, date YYYY-MM-DD) of the unit's calibration from the settings, or None when not given; both or
    neither must be there."""
    rate, day = S.get('calibrationGyPerMin'), str(S.get('calibrationDate') or '').strip()
    if rate in (None, '') and not day:
        return None
    try:
        rate = float(rate)
        date.fromisoformat(day)
    except (TypeError, ValueError):
        raise ValueError(f'calibration: give the dose rate (Gy/min) and its date (YYYY-MM-DD), not {rate!r} and {day!r}') from None
    if rate <= 0:
        raise ValueError(f'calibration: the dose rate must be above 0 Gy/min, not {rate:g}')
    return rate, day


def unitFocusRates(plan, surface, profile):
    """The engine's dose rate at each shot's focus at a calibration of 1 Gy/min (the engine is linear in it)."""
    return np.array([dose.focusDoseRate(np.array(s['isoLeksell'], float), s['sectors'], 1.0, surface, profile,
                                        gammaDeg=s['gamma']) for s in plan['shots']])


def tpsOuterOf(profile):
    """The profile for doses outside the fine grid: a TPS-imitation profile's form outside its box, else the profile."""
    if getattr(profile, 'tps', None):
        from . import tps
        return tps.outerProfile(profile)
    return profile


def alongsideTps(profile, S, work):
    """The physicsTps profile whose doses this profile's pass gives too (dose.FORM_NO_SIZE / FORM_FOCAL), when the run
    has physicsTps after it, with the arrays in memory (on the GPU or the CPU) and physicsTps rides on this profile
    (tps.ridesOn); else None.  Its coarse form takes from the pass only P(r) at the voxels outside the cubes (its nodes apart)."""
    if RIDER not in (S.get('alongside') or ()) or S['profile'] == RIDER:
        return None
    if work is not None or getattr(profile, 'engine', None) is not None or getattr(profile, 'tps', None):
        return None
    from . import tps
    try:
        rider = profiles.load(RIDER)
    except KeyError:
        return None
    if getattr(rider, 'buildup', False) or not tps.ridesOn(rider, profile):
        return None
    return rider


def tpsCubes(plan, profile, points, near, shape, grid, reference, spacing, coarse=None):
    """physicsTps's calculation cubes for the voxels `near`: (member: the cube of each voxel, -1 outside every cube;
    a namespace of the rest tpsForm uses).  coarse: the export form given (True coarse, False fine), or None: measured
    from the RTDOSE when the dose is on its grid (tps.exportedCoarsely), else fine."""
    from types import SimpleNamespace
    from . import tps
    sp = np.asarray(spacing, float)
    axes = (0, 1, 2)                                        # every axis of the grid (the RTDOSE's slices, rows, columns)
    periods = [max(1, int(round(float(profile.tps['coarseMm']) / float(sp[ax])))) for ax in axes]
    G = reference.reshape(shape).astype(float) if (grid == 'rtdose' and reference is not None) else None
    found = tps.findCubes(G) if G is not None else []
    phases = [tps.nodePhase(G, found[0], ax, per) if found else 0 for ax, per in zip(axes, periods)]
    nearIdx = np.asarray(near) if np.asarray(near).dtype != bool else np.flatnonzero(near)
    Pn = np.asarray(points[near], float)                    # Leksell mm of the voxels of `near`
    archive = tps.archiveCubes(plan)
    lattices = grids = None
    if archive:
        # cubes in Leksell space: (centre, side); a voxel is in the first cube whose box holds it
        source = 'the archive (each target\'s centre and side)'
        member = np.full(len(nearIdx), -1, int)
        for k, (c, w) in enumerate(archive):
            hit = (member < 0) & np.all(np.abs(Pn - c) <= w / 2, axis=1)
            member[hit] = k
        lattices = [[c[a] - w / 2 + w / (tps.NODES - 1) * np.arange(tps.NODES) for a in range(3)] for c, w in archive]
        measured = ['archive'] * len(archive)
        sizes = [[round(w, 1)] * 3 for _, w in archive]
        spacingMm = [round(w / (tps.NODES - 1), 3) for _, w in archive]
        ijk = np.array(np.unravel_index(nearIdx, shape)).T
        spans = [(ijk[member == k].min(axis=0), ijk[member == k].max(axis=0)) if (member == k).any() else
                 (np.zeros(3, int), np.zeros(3, int)) for k in range(len(archive))]
    else:
        cubes = found
        source = 'the RTDOSE'
        if not cubes:                                 # each isocentre's voxel from the grid's affine (not a search)
            row = lambda k: np.asarray(points[k:k + 1], float)[0]  # noqa: E731  (points may be made a piece at a time: Rows)
            p0 = row(0)
            A = np.stack([row(int(np.ravel_multi_index(tuple(1 if a == ax else 0 for a in range(3)), shape))) - p0 for ax in range(3)], axis=1)
            isoIdx = np.array([np.clip(np.rint(np.linalg.solve(A, np.asarray(s['isoLeksell'], float) - p0)), 0, np.asarray(shape) - 1)
                               for s in plan['shots']], float)
            cubes = [tps.cubic(tps.defaultBox(shape, isoIdx, sp), shape)]
            source = f'about the shots ({tps.BOX_MARGIN_MM:g} mm beyond them)' + ('' if G is None else '; none found in the RTDOSE')
        # the cube found's own nodes; the coarse form measures each cube's lattice after the pass (tpsForm,
        # tps.measureLattice), within the same voxels
        grids = [(tps.cubeNodes(c), c) for c in cubes]
        spans = [span for _, span in grids]
        member = np.full(len(nearIdx), -1, int)
        for k, span in enumerate(spans):
            member[(member < 0) & tps.boxMask(shape, span).ravel()[nearIdx]] = k
        measured = [False] * len(cubes)
        sizes = [((np.asarray(c[1]) - np.asarray(c[0]) + 1) * sp).round(1).tolist() for c in spans]
        spacingMm = [round(float(n[0][1] - n[0][0]) * float(sp[0]), 3) for n, _ in grids]
    if coarse is not None:
        exportForm, score = bool(coarse), None
    elif G is not None:
        cubesG = [((np.asarray(sp_[0]), np.asarray(sp_[1]))) for sp_ in spans] if spans else found
        exportForm, score = tps.exportedCoarsely(G, cubesG, float(np.median(periods)))
    else:
        exportForm, score = False, None
    return member, SimpleNamespace(coarse=exportForm, coarseScore=score, coarseGiven=coarse is not None,
                                   axes=axes, periods=periods, phases=phases, nearIdx=nearIdx, Pn=Pn, archive=archive,
                                   lattices=lattices, grids=grids, source=source, measured=measured, sizes=sizes,
                                   spacingMm=spacingMm, spans=spans, sp=sp)


def tpsFineRes(plan, C, coarse=False):
    """The summary's 'tps' entry of the fine export form."""
    return dict(cubesLo=[[int(x) for x in c[0]] for c in C.spans], cubesHi=[[int(x) for x in c[1]] for c in C.spans],
                cubesMm=C.sizes, cubesFrom=C.source, coarseExport=coarse, coarseExportFrom='given' if C.coarseGiven else 'measured',
                coarseExportScore=C.coarseScore, highDoseResolution=plan.get('highDoseResolution'))


def ownPass(plan, profile, Pn, inn, surface, gpu, S):
    """physicsTps by itself: its forms over every voxel of `near` in one pass, as the pass it rides on gives them (the
    skull entry, on the GPU and on the CPU, is solved for the points of a call: the same points, the same bits whichever
    profiles run together); the full tables inside the cubes (`inn`), P(r) alone outside."""
    if getattr(profile, 'engine', None) is not None:
        return None
    return shotDoses(plan, Pn, profile, surface, gpu, S['workers'], fast=S['cpuMode'] == 'fast', tpsInside=inn)[1]


def tpsForm(plan, profile, points, near, shape, grid, reference, spacing, surface, gpu, S, doses, res, log, shared=None):
    """Step 4 of a profile with "tps" (bedmap/tps.py): inside the calculation cubes the full tables, outside them the
    profile without its depth table (P(r) alone), at every voxel (an RTDOSE exported on the fine grid).  With
    S['tpsCoarseExport'] (an RTDOSE exported coarsely) computed where the planning system computes: inside the cubes
    each shot's dose at the cubes' 31 x 31 x 31 nodes, filled in trilinearly; outside them P(r) alone at the voxels the
    coarse grid reads (tps.coarseSupport), then on the coarse grid (its phase from the RTDOSE, else 0).  The cubes
    from the archive when it gives them (each target's centre and side, tps.archiveCubes), else from the RTDOSE when
    the dose is on its grid, else a cube about the shots.  `doses` (shots, voxels of `near`, zeros) in place."""
    from scipy import ndimage
    from . import tps
    member, C = tpsCubes(plan, profile, points, near, shape, grid, reference, spacing, S.get('tpsCoarseExport'))
    axes, periods, phases, nearIdx, Pn, archive = C.axes, C.periods, C.phases, C.nearIdx, C.Pn, C.archive
    log(f"  4 TPS export form: {'coarse' if C.coarse else 'fine'} outside the cubes ("
        + ('given' if C.coarseGiven else f'measured in the RTDOSE, node pattern {C.coarseScore:.2f}' if C.coarseScore is not None
           else 'no RTDOSE grid: fine') + ')')
    lattices, grids, source, measured, sizes, spacingMm, spans = C.lattices, C.grids, C.source, C.measured, C.sizes, C.spacingMm, C.spans
    inn = member >= 0
    if not C.coarse:
        # an RTDOSE exported on the fine grid: the full tables at every voxel inside the cubes, P(r) alone at every
        # voxel outside them; taken from the pass of the profile it rides on when that ran first (runRow)
        got = shared.store.get(('tpsAlongside', profile.path, grid, len(nearIdx))) if shared is not None else None
        if got is not None:
            doses[:] = got
            res['tps'] = tpsFineRes(plan, C)
            res['tps']['fromPassOf'] = TPS_CHECK_PROFILE
            log(f'  4 TPS form (fine export): {len(spans)} cube(s) {sizes} mm ({source}); from the {TPS_CHECK_PROFILE} pass '
                '(its tables without the size table inside, P(r) alone outside)')
            shared.store.pop(('tpsAlongside', profile.path, grid, len(nearIdx)), None)
            return doses
        onePass = ownPass(plan, profile, Pn, inn, surface, gpu, S)
        if onePass is not None:
            doses[:] = onePass
        else:
            for sel, prof in ((np.flatnonzero(inn), profile), (np.flatnonzero(~inn), tps.outerProfile(profile))):
                if len(sel):
                    doses[:, sel] = shotDoses(plan, Pn[sel], prof, surface, gpu, S['workers'], fast=S['cpuMode'] == 'fast')
        doses[:, ~np.asarray(surface.inside(Pn), bool)] = 0.0
        res['tps'] = tpsFineRes(plan, C)
        log(f'  4 TPS form (fine export): {len(spans)} cube(s) {sizes} mm ({source}); the full tables at every voxel '
            'inside them, P(r) alone at every voxel outside')
        return doses
    inside = np.zeros(int(np.prod(shape)), bool); inside[nearIdx[inn]] = True; inside = inside.reshape(shape)
    # outside the cubes: only the voxels the coarse grid reads (the rest is replaced by the coarse grid); P(r) alone
    # there from the pass of the profile it rides on when that ran first (runRow), the same bits as computed here
    out = np.flatnonzero(~inn & tps.coarseSupport(shape, axes, phases, periods).ravel()[nearIdx])
    got = shared.store.pop(('tpsAlongside', profile.path, grid, len(nearIdx)), None) if shared is not None else None
    # the pass's doses (the cube's own form inside the cubes, P(r) alone outside): from the profile it rides on, else
    # its own pass (GPU); the lattice of a cube found in the RTDOSE is measured on them
    passDoses = got if got is not None else (ownPass(plan, profile, Pn, inn, surface, gpu, S)
                                             if len(out) or (not archive and reference is not None) else None)
    if passDoses is not None:
        doses[:, out] = passDoses[:, out]
    elif len(out):
        doses[:, out] = shotDoses(plan, Pn[out], tps.outerProfile(profile), surface, gpu, S['workers'], fast=S['cpuMode'] == 'fast')
    # the planning system has no dose outside the head; its coarse nodes count as inside up to tps.INSIDE_MARGIN_MM
    # beyond the exported surface (radially from the head's centre)
    outsideHead = ~np.asarray(surface.inside(tps.towardsCentre(Pn, surface, tps.INSIDE_MARGIN_MM)), bool)
    doses[:, outsideHead] = 0.0
    # the cubes: the doses at their nodes, filled in trilinearly
    if archive:
        for k, lat in enumerate(lattices):
            xx, yy, zz = np.meshgrid(*lat, indexing='ij')
            Pk = np.c_[xx.ravel(), yy.ravel(), zz.ravel()]
            nd = shotDoses(plan, Pk, profile, surface, gpu, S['workers'], fast=S['cpuMode'] == 'fast').astype(np.float64)
            nd[:, ~np.asarray(surface.inside(Pk), bool)] = 0.0
            sel = np.flatnonzero(member == k)
            coords = [(Pn[sel, a] - lat[a][0]) / (lat[a][1] - lat[a][0]) for a in range(3)]
            for r in range(len(doses)):
                doses[r, sel] = ndimage.map_coordinates(nd[r].reshape(xx.shape), coords, order=1, mode='nearest')
    else:
        row = lambda k: np.asarray(points[k:k + 1], float)[0]  # noqa: E731  (points may be made a piece at a time: Rows)
        p0 = row(0)
        steps = [row(int(np.ravel_multi_index(tuple(1 if a == ax else 0 for a in range(3)), shape))) - p0 for ax in range(3)]
        ijk = np.array(np.unravel_index(nearIdx, shape)).T
        G = reference.reshape(shape).astype(float) if (grid == 'rtdose' and reference is not None) else None
        measured, spacingMm = list(measured), list(spacingMm)
        for k, (nodes, cube) in enumerate(grids):
            sel = np.flatnonzero(member == k)
            # the cube's own form at its voxels (the pass, else computed here): the lattice is measured on it, and a
            # voxel of the cube beyond the lattice's nodes keeps it
            own = passDoses[:, sel] if passDoses is not None else \
                shotDoses(plan, Pn[sel], profile, surface, gpu, S['workers'], fast=S['cpuMode'] == 'fast')
            own = np.asarray(own, np.float64)
            own[:, outsideHead[sel]] = 0.0
            if G is not None:
                Ecube = np.zeros(int(np.prod(shape))); Ecube[nearIdx[sel]] = own.sum(axis=0)
                m = tps.measureLattice(G, Ecube.reshape(shape), cube, C.sp)
                if m is not None:
                    nodes = m[0]; measured[k] = True
                    spacingMm[k] = round(float(nodes[0][1] - nodes[0][0]) * float(C.sp[0]), 3)
            kk, ii, jj = np.meshgrid(*nodes, indexing='ij')
            Pk = p0 + kk.reshape(-1, 1) * steps[0] + ii.reshape(-1, 1) * steps[1] + jj.reshape(-1, 1) * steps[2]
            nd = shotDoses(plan, Pk, profile, surface, gpu, S['workers'], fast=S['cpuMode'] == 'fast').astype(np.float64)
            nd[:, ~np.asarray(surface.inside(Pk), bool)] = 0.0
            q = ijk[sel].astype(float)
            within = np.all([(q[:, a] >= nodes[a][0]) & (q[:, a] <= nodes[a][-1]) for a in range(3)], axis=0)
            coords = [(q[within, a] - nodes[a][0]) / (nodes[a][1] - nodes[a][0]) for a in range(3)]
            for r in range(len(doses)):
                doses[r, sel[~within]] = own[r, ~within]
                doses[r, sel[within]] = ndimage.map_coordinates(nd[r].reshape(kk.shape), coords, order=1, mode='nearest')
    tps.emulate(doses, near, shape, inside, axes, phases, periods)
    res['tps'] = dict(cubesLo=[[int(x) for x in c[0]] for c in spans], cubesHi=[[int(x) for x in c[1]] for c in spans],
                      cubesMm=sizes, nodes=tps.NODES, nodeSpacingMm=spacingMm, measured=measured,
                      cubesFrom=source, axes=list(axes), phases=phases, periodVoxels=periods,
                      highDoseResolution=plan.get('highDoseResolution'), outsideVoxelsComputed=int(len(out)), coarseExport=True,
                      coarseExportFrom='given' if C.coarseGiven else 'measured', coarseExportScore=C.coarseScore)
    if got is not None:
        res['tps']['fromPassOf'] = TPS_CHECK_PROFILE
    log(f'  4 TPS form (coarse export): {len(spans)} cube(s) {sizes} mm ({source}), {tps.NODES} nodes a side every {spacingMm} mm '
        f'(nodes: {measured}); outside them P(r) alone at {len(out)} voxels read by a grid of {periods} voxels along '
        f'axes {list(axes)} (phases {phases})' + (f'; P(r) from the {TPS_CHECK_PROFILE} pass' if got is not None else ''))
    return doses


def rateFromRtplan(plan, rtplanShots, unit):
    """The treatment-day dose rate (Gy/min) of a plan without its archive: the median over the shots of the RTPLAN focus
    dose rate over the engine's at 1 Gy/min (`unit`, unitFocusRates)."""
    pair = delivery.pairByTime(plan['shots'], rtplanShots)
    return float(np.median([rtplanShots[j]['rateAtFocus'] / u for u, j in zip(unit, pair, strict=True)]))


def focusCheck(plan, rtplanShots, unit, rate, res, log):
    """Step 3: the engine's dose rate at each shot's focus (`unit` x the dose rate) against the RTPLAN's (DoseRateSet)
    and the archive's (single-shot targets), into res and the log."""
    focus = rate * unit
    lines = []
    if rtplanShots:
        pair = delivery.pairByTime(plan['shots'], rtplanShots)
        e = 100 * (focus / np.array([rtplanShots[j]['rateAtFocus'] for j in pair]) - 1)
        res['focusVsRtplanPct'] = dict(median=float(np.median(e)), min=float(e.min()), max=float(e.max()))
        lines.append(f'against RTPLAN DoseRateSet median {np.median(e):+.2f} % ({e.min():+.2f} to {e.max():+.2f})')
    single = [(f, s['rateAtFocus']) for f, s in zip(focus, plan['shots'], strict=True) if s.get('rateAtFocus')]
    if single:
        e2 = np.array([100 * (f / r - 1) for f, r in single])
        res['focusVsArchivePct'] = float(np.median(e2))
        lines.append(f'against the archive (single-shot targets, n={len(single)}) median {np.median(e2):+.2f} %')
    log('  3 focus: ' + ('; '.join(lines) if lines else 'no reference'))


def run(row, inv, settings, outDir, log=print, shared=None):
    """Run one inventory row; returns the summary dict (None when the plan cannot be run).  shared: the PlanShare of
    the row's profile runs (runRow), else one of its own."""
    S = dict(copy.deepcopy(SETTINGS), **checkSettings(settings))          # the defaults' lists are this run's own
    t0 = awakeSeconds()
    od = os.path.join(outDir, 'plans', planFolder(row, inv, S['outputName'], S['profile']))
    if S['skipDone'] and isDone(outDir, row, inv, S['outputName'], S['profile']):
        log(f"{inventory.planId(row)} profile {S['profile']}: already computed, skipped ({od})")
        with open(os.path.join(od, 'summary.json'), encoding='utf-8') as f:
            return json.load(f)
    marker = od + '.running'                          # while the plan runs (removed at the end, also on an error)
    os.makedirs(os.path.dirname(od), exist_ok=True)
    holder = readJson(marker, encoding='utf-8') if os.path.isfile(marker) else None
    if holder and holder.get('pid') != os.getpid() and processAlive(holder.get('pid')):
        log(f"not run: {inventory.planId(row)} profile {S['profile']} is running in another process (pid {holder.get('pid')}, "
            f"started {holder.get('started')}) into the same output folder")      # its work files and folder are its own
        return None
    with open(marker, 'w', encoding='utf-8') as f:
        json.dump(dict(started=time.strftime('%Y-%m-%d %H:%M:%S'), pid=os.getpid()), f)
    work = Work(od + '.work') if memoryMode(S['memory']) == 'low' and S['profile'] != profiles.GP_PROFILE else None
    try:
        return runInside(row, inv, S, outDir, od, t0, log, work, shared or PlanShare())
    except BaseException as e:
        traceback.clear_frames(e.__traceback__)   # let go of the frame's arrays: the files of `work` must close
        raise
    finally:
        try:
            os.remove(marker)
        except OSError:
            pass
        if work is not None:
            work.close(log)
        import sys
        pksMod = sys.modules.get(__package__ + '.pks')
        if pksMod is not None and pksMod._PHYSICS is not None:
            pksMod.releaseGpu()                           # PKS ran here: the card back for the next profile or plan


def runInside(row, inv, S, outDir, od, t0, log, work=None, shared=None):
    """One plan (`row` of the inventory `inv`) with the settings S (planrun.SETTINGS) into the folder `od`; returns the
    summary, also written to summary.json, or None when the plan cannot run.  The steps, numbered as in the log:

      1 frame       L2D: the Leksell -> DICOM affine (4 x 4), from a registered image stack or the RTPLAN shot positions
      2 skull       surface: the exported *Skull, else the skull-scaling instrument's radii
      3 focus       the engine's dose rate at each shot's focus against the RTPLAN and the archive
      4 dose        points: the voxel centres in Leksell mm (the RTDOSE grid, or a Leksell box); pointsDicom: the same
                    voxels in DICOM mm, made a piece at a time; near: within `reach` of a shot or 0.25 Gy or more in
                    the RTDOSE; doses: each shot's dose on the near voxels (shots x voxels, float32); total: their sum
      5 check       the engine against the RTDOSE: bands, Dice, best scale, gamma
      6 BED         orders: the delivery orders (archive, shortest, nearest, and rtplan and table when there), `chosen`
                    the one used; sel: the voxels at
                    or above the dose floor, where bedMap and sfedMap are computed; the other orders give
                    orderSensitivityPct
      7 structures  far: a 2 mm grid over the head, below the floor; per structure the dose, BED and SFED statistics,
                    the DVH and the voxels of regions.npz
      outputs       written to <od>.partial and moved into place at the end

    gpMode (the profile 'TPS values'): the RTDOSE read as it is, no engine and no BED.  res: the summary being
    built; log: one line at a time; work: memory 'low', the largest arrays in temporary files; shared: what the profile
    runs of the row have in common (PlanShare)."""
    shared = shared or PlanShare()
    plan = copy.deepcopy(shared.get('plan', lambda: inventory.planFor(row, inv)))
    gpMode = S['profile'] == profiles.GP_PROFILE      # The TPS's RTDOSE read as it is: no engine, no BED
    dicomOnly = plan.get('source') == 'dicom'
    profile = None if gpMode else profiles.load(S['profile'])
    if profile is not None and getattr(profile, 'engine', None) == 'pks':
        if S.get('pksOutputFactors', 'own') not in ('own', 'published'):
            raise ValueError(f"pksOutputFactors {S.get('pksOutputFactors')!r}: 'own' or 'published'")
        profile.pksOutputFactors = S.get('pksOutputFactors', 'own')
        log('  PKS ring output factors: ' + ("the engine's own" if profile.pksOutputFactors == 'own'
                                             else "the published ones (Yuan 2016), imposed"))
    if profile is not None and S.get('buildup'):     # the option changes only a profile without a build-up of its own
        applied = False
        if getattr(profile, 'engine', None) == 'pks':
            log('  build-up: PKS has its own (every beam on the head); the option changes nothing here')
        elif getattr(profile, 'tps', None):
            log('  build-up: not in the TPS-imitation form (the exported doses show none); the option changes nothing here')
        elif getattr(profile, 'buildup', False):
            log('  build-up: the profile has it already; the option changes nothing here')
        else:
            profile.buildup = True
            applied = True
        if not applied:                               # a run the option did not change is the standard run (DICOM RT agreement, saved doses)
            S['buildup'] = False
    if profile is not None and getattr(profile, 'buildup', False):
        log('  build-up below the skin: on (each beam times B(depth), 0-5 mm, Rogers & Bielajew 1985; the skin table, dose.SKIN_TABLE)')
    profileName = S['profile'] if gpMode else profile.name
    gpu = False if gpMode else gpuAvailable() if S['gpu'] is None else bool(S['gpu'])
    if not gpu and not gpMode:
        from . import wgpuEngine
        if wgpuEngine.whyNot():
            log(f'  no GPU ({wgpuEngine.whyNot()}): the dose is computed on the CPU')
    tag = inventory.planId(row)
    log('=' * 78)
    log(f"{tag}  plan {plan['planName']}, {len(plan['shots'])} shots, {row['collimators']} mm, gamma {row['gamma']}, "
        f"treated {plan['treatmentDate']}; profile {profileName}")
    if not plan['shots']:
        log('  not run: the plan has no shots with beam-on time'); return None
    if plan.get('rodState') == 'computed':
        log('  not run: the frame rods of the planning MR wait for a look (Data tab, Check frames; or '
            '`bedmap.py frames --out OUTPUT --confirmAll`)'); return None
    res = dict(plan=tag, pseudonym=row['pseudonym'], key=row['key'], nShots=len(plan['shots']), flags=[])
    res['archivePlan'] = archiveDigest(plan)
    rtplanDs = shared.get('rtplanDs', lambda: pydicom.dcmread(row['rtplan']) if row['rtplan'] else None)
    rtplanShots = copy.deepcopy(shared.get('rtplanShots', lambda: dicomrt.readShots(rtplanDs) if rtplanDs is not None else None))
    if dicomOnly:
        res['source'] = 'dicom'
        res['tables'] = {k: os.path.basename(plan[k]) for k in ('sectorsTable', 'ssiTable') if plan.get(k)}
        res['flags'].append('no archive: sectors' + (', SSI radii' if plan.get('ssiTable') else '')
                            + (' and delivery order' if plan.get('tableOrder') else '') + ' from the tables beside the export')
        if plan.get('treatmentDate') and plan.get('treatmentDateFrom') not in (None, 'RTPlanDate'):
            res['flags'].append(f"treatment date {plan['treatmentDate']} from the RTPLAN's {plan['treatmentDateFrom']} (no RTPlanDate): "
                                "the source's decay is reckoned to it")
        assumed = [s['beam'] for s in rtplanShots or [] if not s.get('gammaGiven', True)]
        if assumed:
            res['flags'].append(f"no gamma angle in the RTPLAN for beam(s) {', '.join(map(str, assumed))}: 90 degrees taken")
    elif S['tables'] == 'use' and (row.get('sectorsTable') or row.get('ssiTable')):
        replaced = dicomplan.applyTables(plan, row, rtplanShots, log)
        if replaced:
            res['tablesUsed'] = replaced
            res['flags'].append(f"{', '.join(replaced)} from the tables beside the export, in place of the archive's (setting tables 'use')")
            log(f"  tables: {', '.join(replaced)} from the tables beside the export, in place of the archive's")
    if not dicomOnly:                                  # the delivery order from <archive name>.order.csv, when given
        orderTable = delivery.orderTablePath(plan.get('archivePath'))
        if orderTable:
            plan['tableOrder'] = delivery.readOrderTable(orderTable, plan)
            res['tables'] = dict(res.get('tables') or {}, orderTable=os.path.basename(orderTable))
            log(f"  delivery order from {os.path.basename(orderTable)}: "
                + ' '.join(delivery.shotName(plan['shots'][i]) for i in plan['tableOrder']))
    res['rtplanUid'] = str(getattr(rtplanDs, 'SOPInstanceUID', '')) or None
    res['rtplanApproval'] = str(getattr(rtplanDs, 'ApprovalStatus', '')) or None if rtplanDs is not None else None
    res['planStatus'] = inventory.planStatus(plan, res['rtplanApproval'])
    if inventory.suspect(res['planStatus']):           # a draft must never pass for the treated plan
        res['flags'].append(f"{res['planStatus']}: may be a draft; check it is the treated plan")

    # 1 frame
    L2D, note = shared.replay('frame', lambda r, lg: planFrame(plan, rtplanShots, r, lg), res, log)
    if gpMode and not (row['rtdose'] and L2D is not None):
        log('  not run: the TPS values need the RTDOSE export and a frame (an image stack or the RTPLAN)'); return None
    if not dicomOnly:
        res['frameSource'] = 'archive' if plan['registrations'] and note.startswith('registration') else 'rtplan' if L2D is not None else None

    # 2 skull: the exported *Skull (the image-based head the TPS computes with when it is defined), else the SSI radii
    surface, note = shared.get('skull', lambda: planSkull(row, plan, L2D, S))
    if surface is None:
        log(f'  not run: {note}'); return None
    res['skull'] = note
    if getattr(surface, 'beyondShare', None) is not None:
        res['skullBeyondContoursPct'] = round(100 * surface.beyondShare, 2)
        if surface.beyondShare > SKULL_BEYOND_SHARE:
            res['flags'].append(f"the exported *Skull ends below the beams: {100 * surface.beyondShare:.1f} % of the beam "
                                "weight at the foci enters where its surface is filled in (depths there not from the export)")
    log(f'  2 skull: {note}')

    # 3 focus.  PKS: the focus is computed in the same pass as the dose (step 4, pks.EXTRA) and checked after it: the
    # same model as the dose (its surface change included), without a pass of its own.  When the dose rate comes from
    # the RTPLAN's focus dose rates (deferRate), the pass runs at 1 Gy/min and its doses take the rate after it (the
    # engine is linear in it)
    settingsRate = bool(calibrationFromSettings(S) and plan.get('treatmentDate'))
    rateFromFocus = dicomOnly and not gpMode and not settingsRate and bool(rtplanShots)
    deferFocus = getattr(profile, 'engine', None) == 'pks' and not gpMode and not S['fromSaved']
    deferRate = deferFocus and rateFromFocus
    if getattr(profile, 'engine', None) == 'pks':
        from . import pks
        pks.BEYOND.clear()                                 # this plan's shots whose head reaches past the beam grids
    unit = None if gpMode or deferFocus else unitFocusRates(plan, surface, profile)
    if not dicomOnly:
        rate = treatmentDayRate(plan)
        res['calibrationSource'] = 'archive calibration dose rate, decayed to the treatment date'
        if rate is not None and plan.get('calibrationGyPerMin') is not None:
            log(f"  3 calibration: {plan['calibrationGyPerMin']:.4f} Gy/min on {plan['calibrationDate']} (archive), "
                f"{rate:.4f} Gy/min on the treatment day {plan['treatmentDate']}")
    elif gpMode:
        rate = None
    elif calibrationFromSettings(S) and plan.get('treatmentDate'):   # no archive: the unit's calibration from the settings
        plan['calibrationGyPerMin'], plan['calibrationDate'] = calibrationFromSettings(S)
        rate = treatmentDayRate(plan)
        res['calibrationSource'] = 'calibration dose rate of the settings, decayed to the treatment date'
        log(f"  3 calibration: {plan['calibrationGyPerMin']:.4f} Gy/min on {plan['calibrationDate']} (settings), "
            f"{rate:.4f} Gy/min on the treatment day {plan['treatmentDate']}")
        if rtplanShots and unit is not None:          # the RTPLAN's focus dose rates, as a check of the calibration
            res['rtplanCalibrationGyPerMin'] = fromRtplan = rateFromRtplan(plan, rtplanShots, unit)
            log(f'    the RTPLAN focus dose rates give {fromRtplan:.4f} Gy/min ({100 * (fromRtplan / rate - 1):+.2f} %)')
    elif not rtplanShots:
        rate = None
    elif deferRate:                                   # the RTPLAN's focus dose rates, from PKS's dose pass (below)
        rate = plan['treatmentDayGyPerMin'] = 1.0
        res['calibrationSource'] = 'RTPLAN focus dose rates (median)'
        log('  3 calibration: from the RTPLAN focus dose rates, after the dose (PKS: the focus in the same pass)')
    else:                                             # no archive, no calibration: the RTPLAN's focus dose rates
        rate = plan['treatmentDayGyPerMin'] = rateFromRtplan(plan, rtplanShots, unit)
        res['calibrationSource'] = 'RTPLAN focus dose rates (median)'
        log(f'  3 calibration: {rate:.4f} Gy/min on the treatment day, from the RTPLAN focus dose rates (median over the shots)')
    res.update(calibrationGyPerMin=plan['calibrationGyPerMin'], calibrationDate=plan['calibrationDate'],
               treatmentDate=plan['treatmentDate'], treatmentDayGyPerMin=rate)
    if gpMode:
        log('  3 focus: skipped (TPS values, no engine)')
    elif deferFocus:                                  # checked after the dose (step 4)
        if not deferRate:
            log('  3 focus: after the dose (PKS: the focus in the same pass as the dose)')
    else:
        focusCheck(plan, rtplanShots, unit, rate, res, log)

    # 4 dose
    waitForRegistration(outDir, PLAN_MEMORY_GB['low' if work is not None or gpMode else 'normal'], log)
    grid = 'rtdose' if gpMode else S['grid'] if S['grid'] != 'auto' else ('rtdose' if row['rtdose'] and L2D is not None else 'leksell')
    if grid == 'leksell' and S['spacing'] == 'auto':  # the voxel size of the Leksell grid by the smallest target
        spacingMm, smallest = autoSpacing(row, plan, outDir, L2D)
        S = dict(S, spacing=spacingMm)
        log(f'  4 grid: Leksell, {spacingMm:g} mm voxels (spacing auto: '
            + (f'smallest target {smallest:.2f} cm3' if smallest is not None else 'no target volume') + ')')
    elif S['spacing'] == 'auto':
        S = dict(S, spacing=SETTINGS_SPACING_MM)
    S = dict(S, spacing=float(S['spacing']))
    reference = None

    def workArray(name, shape, dtype=np.float64):
        """memory 'low': the largest arrays in files (Work); else None, and the caller allocates in memory."""
        return work.zeros(name, shape, dtype) if work is not None else None
    if grid == 'rtdose':
        reference, origin, M, _ = shared.get('rtdose', lambda: dicomrt.readDose(row['rtdose']))
        reference.setflags(write=False)              # one array for every profile run of the plan: read, never written
        shape = reference.shape
        reference = reference.ravel()
        voxel, spacing = abs(np.linalg.det(M)), np.linalg.norm(M, axis=0)
        pointsDicom = Rows(reference.size, lambda a, b: dicomrt.gridRows(shape, origin, M, a, b))
        Linv = np.linalg.inv(L2D)                    # Leksell mm, made where they are used (a full float64 copy is large)
        points = Rows(reference.size, lambda a, b: transformed(pointsDicom[a:b], Linv))
    else:
        points, shape, origin = boxPoints(plan, S['spacing'], S['margin'])
        voxel, spacing, M = S['spacing'] ** 3, np.array([S['spacing']] * 3), None
        pointsDicom = Rows(len(points), lambda a, b: points[a:b] @ L2D[:3, :3].T + L2D[:3, 3]) if L2D is not None else None
    def nearVoxels():
        near = nearShots(points, plan['shots'], S['reach'])
        if reference is not None:
            near |= reference >= NEAR_REFERENCE_GY
            if not S['limitTail']:                   # the full check: every voxel above the floor, and the gamma search
                near |= tailVoxels(reference.reshape(shape), spacing, S).ravel()     # around it
        return near
    near = shared.get(('near', grid), nearVoxels).copy()
    siblings, reference = fractionOf(inv, outDir, row, plan, rtplanDs, reference, res, log)
    # the ROI boxes of PKS (setting pksRoiBoxes; bedmap/pksRoi.py): set in the engine, or cleared for a run without
    from . import pksRoi
    roiBoxes = [] if gpMode else pksRoi.prepare(S, profile, lambda: planStructures(
        row, plan, outDir, surface, res['skull'], L2D, pointsDicom, dict(flags=[]), lambda *a: None), L2D, res, log)
    t1 = awakeSeconds()
    saved = None
    if gpMode:
        doses, total = None, reference                     # readDose gives float64
        log(f'  4 dose: TPS RTDOSE {"x".join(map(str, shape))} as it is (no engine); maximum {total.max():.2f} Gy')
    elif S['fromSaved']:                              # each shot's dose as an earlier run saved it (shotKey the same)
        saved = loadShots(od, shotKey(row, S, profile, grid, shape, plan, L2D, res['skull']), near)
        doses = workArray('shots', (len(plan['shots']), int(near.sum())), np.float32)
        doses = np.zeros((len(plan['shots']), int(near.sum())), np.float32) if doses is None else doses
        doses[:, saved['columns']] = saved['shots']
        known = np.zeros(int(near.sum()), bool); known[saved['columns']] = True
        total = np.zeros(len(points), np.float32)
        total[near] = doses.sum(axis=0) if known.all() else saved['nearDose']
        log(f"  4 dose: the saved dose of each shot ({saved['level']}, {known.sum()} of {near.sum()} voxels); maximum "
            f"{total.max():.2f} Gy")
    else:
        if getattr(profile, 'engine', None) == 'pks':                # PKS: the head grid of step 7 in the same pass
            from . import pks
            head = headGrid(surface)[3]
            pks.densityFor(surface)                        # the head's density first: a new head clears EXTRA
            pks.EXTRA['points'] = head if not deferFocus else np.vstack(
                [head, np.array([s['isoLeksell'] for s in plan['shots']], float)])          # and every shot's focus
        if getattr(profile, 'tps', None):                     # the TPS-imitation form (bedmap/tps.py): where the TPS computes
            doses = workArray('shots', (len(plan['shots']), int(near.sum())), np.float32)     # zeros (Work) or None
            doses = np.zeros((len(plan['shots']), int(near.sum())), np.float32) if doses is None else doses
            doses = tpsForm(plan, profile, points, near, shape, grid, reference, spacing, surface, gpu, S, doses, res, log, shared)
        else:
            rider = alongsideTps(profile, S, work)
            if rider is not None:                         # physicsTps comes next: its doses from this same pass
                member, C = tpsCubes(plan, rider, points, near, shape, grid, reference, spacing, S.get('tpsCoarseExport'))
                doses, dTps = shotDoses(plan, points[near], profile, surface, gpu, S['workers'], fast=S['cpuMode'] == 'fast',
                                        progress=lambda k, n: log(f'  4 dose {100 * k // n} % ({awakeSeconds() - t1:.0f} s)'),
                                        tpsInside=member >= 0)
                if not C.coarse:                              # the coarse form: the head's edge with its margin, in tpsForm
                    dTps[:, ~np.asarray(surface.inside(C.Pn), bool)] = 0.0
                shared.store[('tpsAlongside', rider.path, grid, len(C.nearIdx))] = dTps
                log(f'  4 {rider.name} from the same pass (kept for its run): {len(C.spans)} cube(s) {C.sizes} mm ({C.source})')
            else:
                doses = shotDoses(plan, points[near], profile, surface, gpu, S['workers'], fast=S['cpuMode'] == 'fast',  # (shots, voxels), float32
                                  progress=lambda k, n: log(f'  4 dose {100 * k // n} % ({awakeSeconds() - t1:.0f} s)'),
                                  out=workArray('shots', (len(plan['shots']), int(near.sum())), np.float32))
        total = np.zeros(len(points), np.float32)             # float32: the sum over shots; any sum over voxels in float64
        total[near] = doses.sum(axis=0)
        log(f'  4 dose: {grid} grid {"x".join(map(str, shape))}, {near.sum()} voxels in {awakeSeconds() - t1:.0f} s '
            f'({gpuName(profile) if gpu else cpuName(S)}); maximum {total.max():.2f} Gy' + (' at 1 Gy/min (the rate below)' if deferRate else ''))
        if deferFocus:                                     # step 3's check, the focus from the dose pass (pks._MEMO)
            unit = unitFocusRates(plan, surface, profile)
            if deferRate:                                  # the rate from the RTPLAN's focus dose rates; the doses take it
                rate = plan['treatmentDayGyPerMin'] = rateFromRtplan(plan, rtplanShots, unit)
                doses *= np.float32(rate)
                total[near] = doses.sum(axis=0)
                res['treatmentDayGyPerMin'] = rate
                log(f'  3 calibration: {rate:.4f} Gy/min on the treatment day, from the RTPLAN focus dose rates (median over the shots)')
            if settingsRate and dicomOnly and rtplanShots:
                res['rtplanCalibrationGyPerMin'] = fromRtplan = rateFromRtplan(plan, rtplanShots, unit)
                log(f'  3 the RTPLAN focus dose rates give {fromRtplan:.4f} Gy/min ({100 * (fromRtplan / rate - 1):+.2f} %)')
            focusCheck(plan, rtplanShots, unit, rate, res, log)
    if getattr(profile, 'engine', None) == 'pks':
        from . import pks
        beyond = pks.beyondNote(len(plan['shots']))
        if beyond:
            res['flags'].append(beyond); log(f'  4 {beyond}')

    total, nFx, stretch = fractionDays(plan, row, outDir, siblings, gpMode, total, res, log)

    # 5 check
    if reference is not None and not gpMode:
        doseCheck(total, reference, shape, spacing, voxel, S, res, log, gpu, computed=near)
    elif not gpMode:
        log('  5 check: left out (no RTDOSE of this plan)')

    # the structures (step 7) found here: on their voxels (the skull's aside) the BED also below the floor, so that they
    # stay on the fine grid where it has a dose (a cochlea at the edge of the dose)
    items = shared.replay(('structures', grid), lambda r, lg: planStructures(row, plan, outDir, surface, res['skull'], L2D,
                                                                               pointsDicom, r, lg), res, log)
    structInside = shared.get(('structInside', grid), lambda: structureVoxels(items, points, pointsDicom))
    alsoBed = None
    if structInside and not gpMode:
        alsoBed = np.zeros(len(total), bool)
        for f in structInside.values():
            alsoBed[f] = True
    if saved is not None:                             # BED voxels the saved file does not hold (another floor): the engine
        need = total >= np.float64(S['doseFloor'])
        if alsoBed is not None:
            need |= alsoBed
        missing = np.flatnonzero(need[near] & ~known)
        if len(missing):
            log(f'  4 dose: {len(missing)} voxels with BED not in the saved file, from the engine')
            doses[:, missing] = shotDoses(plan, points[near][missing], profile, surface, gpu, S['workers'],
                                          fast=S['cpuMode'] == 'fast')
            known[missing] = True
        if 'shots' in S['outputs'] and not known.all():      # every voxel's shots asked for, the file holds the BED
            rest = np.flatnonzero(~known)                   # voxels only: the others from the engine, so that the
            log(f'  4 dose: {len(rest)} voxels without BED for the shots output, from the engine')     # file written is whole
            doses[:, rest] = shotDoses(plan, points[near][rest], profile, surface, gpu, S['workers'],
                                       fast=S['cpuMode'] == 'fast')
            known[rest] = True

    # the structures with the BED constants of another tissue (S['tissues']): their voxels, per tissue
    tissueVoxels = {}
    for i, (s, m, frame) in enumerate(items):
        name = tissueOf(s, S)
        if (s.get('tissue') or '') not in ('', name):
            res['flags'].append(f"{s['label']}: the tissue {s['tissue']} is not among the tissues of the settings; the run's own BED "
                                f"constants are used")
        if name and i in structInside and not gpMode:
            tissueVoxels.setdefault(name, np.zeros(len(total), bool))[structInside[i]] = True

    # 6 BED
    check = None if gpMode else bedmod.requireBedrock(S, S['bedrockPath'])
    for name in tissueVoxels:                         # each tissue's constants against BEDROCK too
        bedmod.requireBedrock(dict(S, **tissueConstants(S, name)), S['bedrockPath'])
    bedMap, sfedMap, orders, chosen, others, tissueMaps = planBed(
        plan, rtplanShots, doses, total, near, nFx, stretch, gpMode, S, res, log, alsoBed,
        {n: (tissueConstants(S, n), w) for n, w in tissueVoxels.items()})
    if others:
        res['orderMaps'] = sorted(others)                # bed_order_<order>, written with the outputs

    # 7 structures: rtss:<name> from the RTSTRUCT export, lgp:<name> from the archive for volumes the export does not
    # hold (or all, without an export); roles and names as the user defined them (structures.py).  Two grids: voxels
    # of the fine grid with a dose of the floor or more, and below the floor (or beyond the fine grid) a 2 mm grid
    hasBed = np.ones(len(total), bool) if gpMode else total >= np.float64(S['doseFloor'])
    if alsoBed is not None:
        hasBed |= alsoBed & near
    fineIndex = fineLookup(grid, origin, M, L2D, S)
    farProfile = tpsOuterOf(profile)                  # the TPS-imitation form: beyond the fine grid outside its box
    far = farGrid(plan, surface, farProfile, gpu, S, orders[chosen], nFx, gpMode, fineIndex, shape, total, bedMap, hasBed, log,
                  None if saved is None else saved.get('far'), {n: tissueConstants(S, n) for n in tissueMaps}, tissueMaps,
                  None if gpMode else shared.get('headGrid', lambda: headGrid(surface)), shared,
                  None if gpMode or S['fromSaved'] else alongsideTps(profile, S, work), stretch=stretch)
    rim = rimOf(shape)
    table, dvh, histograms, regionMeta, regionArrays, targets, cut = structureStats(
        items, plan, far, points, pointsDicom, L2D, total, bedMap, voxel, nFx, S, gpMode, rim, log, structInside, hasBed,
        tissueMaps, shared.get(('insideOf', grid), dict), near)
    if S.get('fineSlots'):                            # chosen slots on a 0.25 mm grid of points (fineSampling)
        from . import fineSampling

        def constantsOf(item):
            c = tissueConstants(S, tissueOf(item, S))
            return c, c['alphaBeta']

        def doseAt(P):
            if getattr(profile, 'engine', None) == 'pks':  # the points alone, not the head grid again (as pksRoi)
                from . import pks
                kept, pks.EXTRA['points'] = pks.EXTRA['points'], None
                try:
                    return shotDoses(plan, P, profile, surface, gpu, S['workers'])
                finally:
                    pks.EXTRA['points'] = kept
            return shotDoses(plan, P, profile, surface, gpu, S['workers'], fast=S['cpuMode'] == 'fast')
        fine, fineFlags = fineSampling.rows(items, S['fineSlots'], plan, L2D, orders[chosen], nFx, stretch, S, doseAt,
                                            row['rtdose'] if gpMode else None, constantsOf, log,
                                            rtdoseDivisor=res.get('rtdoseDivisor', 1))
        table += fine
        res['flags'] += fineFlags
        if fine:
            res['fineSampled'] = [r['structure'] for r in fine]
    res['structures'] = table
    res['structureSlots'] = {i['label']: i['slot'] for i, _, _ in items if i.get('slot')}   # colours (structColours)
    res['targetStructures'] = [i['label'] for i, _, _ in items if i['role'] == 'target']
    if not gpMode:
        rxSurfaceBed(items, structInside, plan, points, total, shape, spacing, profile, surface, gpu, orders[chosen], nFx,
                     stretch, S, res, log)
    volumeSummary(total, bedMap, sfedMap, targets, voxel, grid, regionMeta, rim, cut, S, gpMode, res, log)

    # outputs, written to <folder>.partial and moved into place at the end
    final, od = od, od + '.partial'
    shutil.rmtree(od, ignore_errors=True); os.makedirs(od, exist_ok=True)
    pksRoi.write(od, roiBoxes, lambda P: shotDoses(plan, P, profile, surface, gpu, S['workers']), nFx, L2D, S, res, log)
    ref = S.get('referenceCheck')
    if ref and ref.get('check') and profileName != ref.get('profile') and not gpMode:
        res['checkReference'] = ref
    if tissueMaps:
        res['tissues'] = {n: tissueConstants(S, n) for n in tissueMaps}
    res.update(settings={k: S[k] for k in ('alphaBeta', 'partition', 'fastHalfLife', 'slowHalfLife')}, intervalSeconds=S['intervalSeconds'],
               profile=profileName, profileSha=None if gpMode else profiles.digest(profile.path)[:8], engineTables=engineTables(profile),
               bedrock=None if gpMode else bedmod.stamp(check), seconds=round(awakeSeconds() - t0, 1), grid=grid, version=__version__,
               packages=packageVersions(), device=None if gpMode else (gpuName(profile) if gpu else cpuName(S)),
               doseSettings={k: S[k] for k in ('skull', 'reach', 'doseFloor', 'spacing', 'margin', 'gammaCriteria', 'limitTail',
                                               'tailFloorPct', 'compareOrders', 'buildup', 'pksOutputFactors', 'pksRoiBoxes', 'tpsCoarseExport',
                                               'tables', 'cpuMode')},
               finished=time.strftime('%Y-%m-%d %H:%M'))
    with open(os.path.join(od, 'summary.json'), 'w', encoding='utf-8') as f:
        json.dump(res, f, indent=1, default=float)
    for suffix in (FAILED_SUFFIX, NOTRUN_SUFFIX):     # an earlier failure or skip of this run, now done
        if os.path.exists(od + suffix):
            os.remove(od + suffix)
    if table:
        with open(os.path.join(od, 'structures.csv'), 'w', newline='', encoding='utf-8') as f:
            writer = csv.DictWriter(f, fieldnames=list(dict.fromkeys(k for r in table for k in r)))   # fine rows: two more
            writer.writeheader(); writer.writerows(table)
    writeText(os.path.join(od, 'dvh.csv'), '\n'.join(dvh) + '\n')
    if not gpMode:                                     # TPS values: no shots, no BED
        maps.save(od, 'bed', bedMap.astype(np.float32, copy=False), S['sparseMaps'])
        for name, m in others.items():                 # the other delivery orders (setting compareOrders)
            maps.save(od, f'bed_order_{name}', m.astype(np.float32, copy=False), S['sparseMaps'])
        for name, m in tissueMaps.items():             # the BED of another tissue, on its structures only
            maps.save(od, tissueMapName(name), m, S['sparseMaps'])
    level = 'shots' if 'shots' in S['outputs'] else 'shotsBed' if 'shotsBed' in S['outputs'] else \
        saved['level'] if saved is not None else None    # a recomputation keeps what it was given
    if level and not gpMode:                           # each shot's dose: large; a recomputation reads it (fromSaved)
        saveShots(od, level, doses, near, hasBed, far['shots'], np.asarray(total[near], np.float32) / nFx,
                  shotKey(row, S, profile, grid, shape, plan, L2D, res['skull']))
    maps.save(od, 'dose', total.astype(np.float32, copy=False), S['sparseMaps'])
    np.savez_compressed(os.path.join(od, 'far.npz'), origin=far['origin'], spacing=far['spacing'], shape=far['shape'],
                        head=far['head'], fine=far['fine'], dose=far['dose'].astype(np.float32), bed=far['bed'].astype(np.float32),
                        coveredBits=far.get('coveredBits', np.zeros(len(far['fine']), np.uint32)),
                        **{tissueMapName(n): b.astype(np.float32) for n, b in far.get('tissueBed', {}).items()})
    writeRegions(od, regionMeta, regionArrays, voxel, FAR_SPACING ** 3, 'far.npz')
    geo = dict(mode=grid, shape=list(shape), leksellToDicom=None if L2D is None else L2D.tolist())
    if grid == 'rtdose':
        geo.update(dicomOrigin=origin.tolist(), dicomAxes=M.tolist())
    else:
        geo.update(leksellOrigin=np.asarray(origin).tolist(), spacing=S['spacing'])
    with open(os.path.join(od, 'grid.json'), 'w', encoding='utf-8') as f:
        json.dump(geo, f, indent=1)
    if not gpMode:                                     # the RTDOSE is already there; the report needs the BED
        writeVolumes(od, row, plan, S, grid, shape, origin, M, L2D, total, bedMap, chosen, res, log, sfedMap)
    if 'html' in S['outputs'] and not gpMode:
        res['generated'] = time.strftime('%Y-%m-%d %H:%M')
        report.write(os.path.join(od, 'report.html'), dict(res, order=chosen, pauseModel=S['pauseModel'],
                                                            structColours=S['structColours']), table, histograms,
                     S['reportLanguage'])
    od = replaceFolder(od, final, log)
    log(f'  [{awakeSeconds() - t0:.0f} s] -> {od}')
    return res


def fractionOf(inv, outDir, row, plan, rtplanDs, reference, res, log):
    """A fraction in an archive of its own (sessions.fractionSiblings): (the other fractions, the RTDOSE as one fraction of
    the course it holds); ([], reference) for any other plan."""
    from . import sessions
    siblings = sessions.fractionSiblings(inv, outDir, row)            # fractions in archives of their own: one fraction each
    if siblings:
        rtplanFx = dicomrt.fractionsPlanned(rtplanDs) if rtplanDs is not None else 1
        res['fractionOf'] = dict(archive=int(plan.get('nFractions', 1) or 1), rtplan=rtplanFx, others=siblings)
        res['flags'].append(f"one fraction of a course (fractions in archives of their own, with {', '.join(siblings)}): dose and "
                            f"BED of this fraction; the session sum gives the course")
        if reference is not None and rtplanFx > 1:          # the export of a fraction holds the course: one fraction of it
            reference = reference / rtplanFx
            res['rtdoseDivisor'] = rtplanFx
            log(f'  4 one fraction of a course: the RTDOSE (the course of {rtplanFx} fractions) divided by {rtplanFx}')
        n = int(plan.get('nFractions', 1) or 1)               # the archive's prescription is the course's: one fraction of it
        if n > 1:                                             # (the run's own copy of the plan; the indices, the
            plan['targets'] = [dict(t, prescriptionGy=float(t['prescriptionGy']) / n) if t.get('prescriptionGy') is not None
                               else t for t in plan['targets']]      # prescription surface and structures.csv take it)
            log(f'  4 one fraction of a course: the prescription (the course of {n} fractions) divided by {n}')
    return siblings, reference


def fractionDays(plan, row, outDir, siblings, gpMode, total, res, log):
    """(total, nFx, stretch): the dose of the course, its number of fractions and each fraction's shot times against the
    plan's (the source decays between the treatment date and the day of the fraction)."""
    from . import sessions
    # the RTDOSE of a gp run is the course already; a fraction in an archive of its own is one fraction
    nFx = 1 if gpMode or siblings else int(plan.get('nFractions', 1) or 1)
    if gpMode and not siblings and int(plan.get('nFractions', 1) or 1) > 1:
        res['nFractions'] = int(plan['nFractions'])                    # told, not applied: the RTDOSE is the course
    # each fraction on its own day: the same doses, the shot times of that day (the source decays); a fraction
    # whose day the archive does not tell takes the times of the plan (its treatment date)
    stretch = [1.0] * nFx
    if nFx > 1:                                       # the shots of one fraction, delivered n times: the course
        total = total.astype(np.float64) * nFx            # the course, scaled in double precision
        res['nFractions'] = nFx
        days = lgp.fractionDates(plan)[:nFx]
        if days:
            start = date.fromisoformat(plan['treatmentDate'][:10])
            stretch[:len(days)] = [2.0 ** ((d - start).days / CO60_HALF_LIFE_DAYS) for d in days]
        res['fractionDates'] = [d.isoformat() for d in days]
        told = (f"on {', '.join(res['fractionDates'])} (CBCT dates), each with the shot times of its day"
                if len(days) == nFx else
                f"{len(days)} of their days in the archive (CBCT dates); the others with the shot times of the treatment date")
        res['flags'].append(f'{nFx} fractions {told}: dose and BED are the totals of the course (BED with full repair '
                            f'between fractions)')
        log(f'  4 {nFx} fractions {told}; maximum {total.max():.2f} Gy')
    elif siblings and not gpMode:                     # one fraction of its own: its day is the f-th CBCT date of its archive
        f = sessions.placeOf(row, sessions.loadPlaces(outDir))['f']
        days = lgp.fractionDates(plan)
        if 1 <= f <= len(days):
            day = days[f - 1]
            stretch = [2.0 ** ((day - date.fromisoformat(plan['treatmentDate'][:10])).days / CO60_HALF_LIFE_DAYS)]
            res['deliveryDate'] = day.isoformat()
            res['flags'].append(f'fraction {f} on {res["deliveryDate"]} (CBCT dates of the archive), with the shot times of that day')
            log(f'  4 fraction {f} on {res["deliveryDate"]} (CBCT dates), with the shot times of that day')
    return total, nFx, stretch


def doseCheck(total, reference, shape, spacing, voxel, S, res, log, gpu=False, computed=None):
    """Step 5: the engine's dose `total` against the RTDOSE `reference` (both flat), into res['check']; gpu: the exact
    gamma on the GPU too (bedmap.wgpuSearch), as the dose.  computed (flat bool): the voxels the engine computed; the
    gamma searches read the others as not computed (NaN), not as a dose of 0 (a search around a voxel at the edge of
    the computed region would otherwise find a false 0 there)."""
    hi = reference > 0.1 * reference.max()
    th = total[hi].astype(np.float64)              # sums over many voxels in double precision
    k = float(th @ reference[hi] / max(th @ th, 1e-12))
    del th
    c = res['check'] = dict(bands=compare.bands(total, reference), bandsScaled=compare.bands(total, reference, scale=k), bestScalar=k,
                            levels=compare.levelBands(total, reference), dice50=compare.dice(total, reference),
                            maxGy=dict(engine=float(total.max()), rtdose=float(reference.max())))
    c['v50Mm3'] = float((reference >= 0.5 * reference.max()).sum() * voxel)
    c['diceShiftMm'] = compare.equivalentShift(c['dice50'], c['v50Mm3'])
    criteria = [tuple(map(float, crit.split(','))) for crit in S['gammaCriteria'] or []]
    evaluated = total if computed is None or computed.all() else np.where(computed, total, np.float32(np.nan)).astype(np.float32)
    if S['limitTail']:
        found = compare.gammaIndices(evaluated.reshape(shape), reference.reshape(shape), spacing, criteria, gpu=gpu) if criteria else {}
    else:                                         # the full check: also per band down to the floor, global and local
        bands = compare.tailBands(S['tailFloorPct'])
        found = compare.gammaIndices(evaluated.reshape(shape), reference.reshape(shape), spacing, criteria, bands=bands,
                                     local=True, floor=S['tailFloorPct'] / 100.0, gpu=gpu) if criteria else {}
        c['tail'] = dict(floorPct=S['tailFloorPct'], bands=compare.bandTable(total, reference, bands))
    c['gamma'] = {f'{dp:g}%/{dta:g}mm': found[(dp, dta)] for dp, dta in criteria}
    log(f"  5 check: bands 50/25/10 % {c['bands'][0.5] * 100:.2f}/{c['bands'][0.25] * 100:.2f}/{c['bands'][0.1] * 100:.2f} %, "
        f"Dice50 {c['dice50']:.3f} (equivalent shift {c['diceShiftMm']:.2f} mm), best scale {k:.4f}" + ''.join(f"; gamma {g} pass {v['passRate'] * 100:.1f} %" for g, v in c['gamma'].items()))
    if 'tail' in c:
        for g, v in c['gamma'].items():
            log(f"    full check to {S['tailFloorPct']:g} % of the maximum, gamma {g} per band (global / local): "
                + ', '.join(f"{b} % {100 * v['bands'][b]:.1f}/{100 * v['local']['bands'][b]:.1f}" for b in v['bands']))


def planBed(plan, rtplanShots, doses, total, near, nFx, stretch, gpMode, S, res, log, alsoBed=None, tissues=None):
    """Step 6: (bedMap, sfedMap, orders, chosen, others, tissueMaps), the BED and SFED of the course on every voxel (flat,
    as `total`) at or above the dose floor and on alsoBed (the structures' voxels), the delivery orders and the one used;
    tissueMaps {name: map}: the BED of the course with the constants of another tissue on the voxels given for it
    (tissues {name: (constants, voxels)}); with the setting compareOrders the other orders too: their BED maps
    of the course (others: {order: map}) and res['orderSensitivityPct']."""
    orders = {}
    if plan.get('source') != 'dicom':                 # the archive's shot list (no archive: the RTPLAN order is that list)
        orders['archive'] = delivery.deliveryOrder(plan, 'archive')
    orders['shortest'] = delivery.deliveryOrder(plan, 'shortest')
    orders['nearest'] = delivery.deliveryOrder(plan, 'nearest')
    if plan.get('tableOrder'):
        orders['table'] = delivery.deliveryOrder(plan, 'table')
    if rtplanShots:
        orders['rtplan'] = delivery.deliveryOrder(plan, 'rtplan', rtplanShots)
        ties = delivery.tiedTimes(plan['shots'], rtplanShots)
        if ties:
            res['flags'].append(f'{ties} shots share their beam-on time with another: paired with the RTPLAN beams by list '
                                f'position, their delivery order may be crossed')
    chosen = S['order'] if S['order'] != 'auto' else ('table' if 'table' in orders else 'rtplan' if rtplanShots else 'nearest')
    if chosen not in orders:
        raise ValueError(f"order '{chosen}' is not available for {res['plan']}")
    if chosen in ('nearest', 'shortest'):
        res['flags'].append('delivery order rebuilt (no RTPLAN and no order table): '
                            + ('from the lowest shot to the nearest' if chosen == 'nearest' else 'the shortest path'))
    # the floor on the course: with n fractions `total` is their sum, so 1/n of the floor per fraction (double precision,
    # also against float32 maps)
    mask = total >= np.float64(S['doseFloor'])
    if alsoBed is not None:
        mask |= alsoBed
    sel = mask & near                                 # outside `near` the dose (and so the BED) is 0
    selNear = sel[near]

    def bedOf(order, stretch=1.0, constants=None, where=None):
        w = sel if where is None else where & sel
        shots = [plan['shots'][i] for i in order]
        T = np.array([s['minutes'] for s in shots]) / 60.0 * stretch
        P = delivery.pauses(shots, S['pauseModel'], S['intervalSeconds'], S['couchOverheadSeconds'], S['couchSpeed'])
        cols = np.flatnonzero(selNear if where is None else w[near])
        values = np.empty(len(cols))
        for a in range(0, len(cols), BED_PIECE):     # a piece of the voxels at a time; each voxel's shots contiguous
            values[a:a + BED_PIECE] = bedmod.bed(np.asfortranarray(doses[np.ix_(order, cols[a:a + BED_PIECE])]), T, P,
                                                 **(constants or bedmod.constants(S)))   # float32 doses: single products, double sums
        b = np.zeros(len(total), np.float32)
        b[w] = values
        return b
    bedMap = np.full(len(total), np.nan, np.float32) if gpMode else bedOf(orders[chosen])
    courseBed = None
    if nFx > 1 and not gpMode:                        # the course: the fractions' BEDs, each with the times of its day
        course, peak = np.zeros(len(total), np.float64), {}
        for f in sorted(set(stretch)):
            b = bedMap if f == 1.0 else bedOf(orders[chosen], f)
            course += stretch.count(f) * b.astype(np.float64); peak[f] = float(b.max())
            del b
        courseBed = course
        res['fractions'] = [dict(fraction=k + 1, date=(res['fractionDates'][k] if k < len(res['fractionDates']) else None),
                                 maxBed=peak[f]) for k, f in enumerate(stretch)]
    elif nFx == 1 and not gpMode and stretch[0] != 1.0:   # one fraction of its own, on a later day than its plan
        bedMap = bedOf(orders[chosen], stretch[0])
    def courseOf(order, constants=None, where=None):
        """The BED map of the course in `order`, made as the chosen order's map is."""
        if nFx > 1:
            course = np.zeros(len(total), np.float64)
            for f in sorted(set(stretch)):
                course += stretch.count(f) * bedOf(order, f, constants, where).astype(np.float64)
            return course
        return bedOf(order, stretch[0], constants, where)
    tissueMaps = {} if gpMode else {name: courseOf(orders[chosen], c, w).astype(np.float32)
                                    for name, (c, w) in (tissues or {}).items()}
    sensitivity, others = {}, {}
    for name, order in orders.items():                # the other orders, when asked: their maps, and the median change
        if name != chosen and not gpMode and S['compareOrders']:      # of one fraction against one fraction
            b = bedOf(order, stretch[0] if nFx == 1 else 1.0)          # the times of the chosen order's map
            sensitivity[name] = float(np.median(100 * (b[sel] / np.maximum(bedMap[sel], 1e-9) - 1)))
            others[name] = b if nFx == 1 else courseOf(order)
            del b
    if nFx > 1:
        bedMap = courseBed if courseBed is not None else bedMap.astype(np.float64) * nFx
    sfedMap = np.empty(len(bedMap), np.float32)           # the dose that, given at once, has the voxel's BED
    for a in range(0, len(bedMap), PIECE):                # computed in double precision, kept in float32
        sfedMap[a:a + PIECE] = bedmod.sfed(bedMap[a:a + PIECE].astype(np.float64), S['alphaBeta'])
    res.update(order=chosen, pauseModel=S['pauseModel'], beamOnMin=float(sum(s['minutes'] for s in plan['shots'])),
               maxDose=float(total.max()), maxBed=float(bedMap.max()), maxSfed=float(sfedMap.max()))
    res['orderSensitivityPct'] = sensitivity
    shots = [plan['shots'][i] for i in orders[chosen]]           # beam-on time plus the modelled pauses between shots
    res['treatMin'] = res['beamOnMin'] + 60 * float(delivery.pauses(shots, S['pauseModel'], S['intervalSeconds'],
                                                                      S['couchOverheadSeconds'], S['couchSpeed'])[:-1].sum())
    if gpMode:
        log(f"  6 BED: not computed (TPS values: the RTDOSE holds the total dose, not the dose of each shot); "
            f"order {chosen} for the treatment time")
    else:
        log(f"  6 BED: order {chosen}, pauses {S['pauseModel']}; maximum {bedMap.max():.0f} Gy{S['alphaBeta']:g}" +
            ('; other orders (median voxel): ' + ', '.join(f'{n} {v:+.2f} %' for n, v in sensitivity.items()) if sensitivity else ''))
        for name, m in tissueMaps.items():
            log(f"  6 BED of the tissue {name} (alpha/beta {tissues[name][0]['alphaBeta']:g}) on its structures: maximum {m.max():.0f}")
    return bedMap, sfedMap, orders, chosen, others, tissueMaps


def rxSurfaceBed(items, structInside, plan, points, total, shape, spacing, profile, surface, gpu, order, nFx, stretch,
                 S, res, log):
    """The voxel BED on each target's prescription isodose surface (bedmap.rxsurface) into res['rxSurface'], with the
    delivery order, beam-on times, pauses and BED constants of the plan's BED (the target's tissue)."""
    if getattr(profile, 'engine', None) == 'pks' and os.environ.get('BEDMAP_PKS_RX_SURFACE') != '1':
        log('  7 prescription surface: left out for PKS (every beam again for its points; BEDMAP_PKS_RX_SURFACE=1 computes it)')
        return
    shots = [plan['shots'][i] for i in order]
    P = delivery.pauses(shots, S['pauseModel'], S['intervalSeconds'], S['couchOverheadSeconds'], S['couchSpeed'])
    wanted = []                                       # (label, Rx, the target's voxels or None, tissue)
    for i, (item, _, _) in enumerate(items):
        if item['role'] == 'target' and i in structInside:
            rx, _ = structures.prescription(item, plan['targets'])
            if rx:
                inside = np.zeros(len(total), bool); inside[structInside[i]] = True
                wanted.append((item['label'], rx, inside, tissueOf(item, S)))
    rxs = {float(t['prescriptionGy']) for t in plan['targets'] if t.get('prescriptionGy')}
    if not wanted and len(rxs) == 1:                 # no target structure, one prescription: the whole surface
        name = '; '.join(str(t.get('name') or '') for t in plan['targets'] if t.get('prescriptionGy')) or 'plan'
        wanted.append((name, rxs.pop(), None, S['targetTissue'] if S['targetTissue'] in S['tissues'] else ''))
    rows = []
    for label, rx, inside, tissue in wanted:
        found = rxsurface.surfacePoints(total, shape, spacing, inside, rx)
        if found is None or len(found[2]) < 10:
            log(f"  7 prescription surface of {label}: fewer than 10 points, not evaluated"); continue
        i0, i1, t, w, area = found
        u = np.unique(np.concatenate([i0, i1]))
        mask = np.zeros(len(total), bool); mask[u] = True
        xyz = np.asarray(points[mask], np.float64)
        a, b = xyz[np.searchsorted(u, i0)], xyz[np.searchsorted(u, i1)]
        at = a * (1 - t)[:, None] + b * t[:, None]
        doses = shotDoses(plan, at, profile, surface, gpu, S['workers'], fast=S['cpuMode'] == 'fast')
        constants = tissueConstants(S, tissue)

        def bedOf(d, f=1.0):
            T = np.array([s['minutes'] for s in shots]) / 60.0 * f
            return bedmod.bed(np.asfortranarray(np.asarray(d, np.float64)[order]), T, P, **constants)

        def courseBed(d):
            if nFx > 1:
                return sum(stretch.count(f) * np.asarray(bedOf(d, f), np.float64) for f in sorted(set(stretch)))
            return bedOf(d, stretch[0])
        r = dict(target=label, wholeSurface=inside is None, rxGy=float(rx),
                 **rxsurface.summarise(doses, w, area, courseBed, nFx, rx))
        rows.append(r)
        log(f"  7 prescription surface of {r['target']} ({rx:g} Gy, {r['points']} points, {area / 100:.2f} cm2): BED "
            f"{r['bedP5']:.1f} / {r['bedMedian']:.1f} / {r['bedP95']:.1f} (P5 / P50 / P95), spread {r['spreadPct']:.1f} %, "
            f"mean against the BED of the mean dose {r['meanGapPct']:+.1f} %, mean dose / Rx {r['doseCheckPct']:+.2f} %")
    if rows:
        res['rxSurface'] = rows


def rimOf(shape):
    """The voxels on the faces of a grid of `shape`, as a flat mask."""
    rim = np.zeros(shape, bool); rim[[0, -1], :, :] = rim[:, [0, -1], :] = rim[:, :, [0, -1]] = True
    return rim.ravel()


def fineLookup(grid, origin, M, L2D, S):
    """fineIndex(L): the index (i, j, k) on the fine grid of points L in Leksell mm (n x 3)."""
    if grid == 'rtdose':
        Minv = np.linalg.inv(M)

        def fineIndex(L):
            P = L @ L2D[:3, :3].T + L2D[:3, 3]
            return np.rint((P - origin) @ Minv.T).astype(int)
    else:
        def fineIndex(L):
            return np.rint((L - np.asarray(origin, float)) / S['spacing']).astype(int)
    return fineIndex


def farGrid(plan, surface, profile, gpu, S, order, nFx, gpMode, fineIndex, shape, total, bedMap, hasBed, log, saved=None,
            tissues=None, tissueMaps=None, grid=None, shared=None, rider=None, stretch=None):
    """The 2 mm grid over the head (farField) complete, with the fine values where the fine grid has its BED (hasBed: the
    floor or more, and the structures' voxels; session sums read it); TPS values: an empty grid, only what the
    RTDOSE covers."""
    full = np.uint32(2 ** len(COVER_OFFSETS) - 1)

    def coveredBits(L):
        """Which of the COVER_SUB^3 sub-points of each 2 mm head-grid cell (centred on L) fine voxels with BED cover,
        as bits (uint32): a structure takes from a cell the fine voxels cover in part only its own uncovered part."""
        out = np.zeros(len(L), np.uint32)
        weights = np.uint32(1) << np.arange(len(COVER_OFFSETS), dtype=np.uint32)
        for a in range(0, len(L), 200000):
            P = (L[a:a + 200000, None, :] + COVER_OFFSETS[None, :, :]).reshape(-1, 3)
            k = fineIndex(P)
            ok = np.all((k >= 0) & (k < np.array(shape)), axis=1)
            c = np.zeros(len(P), bool)
            c[ok] = hasBed[np.ravel_multi_index(k[ok].T, shape)]
            out[a:a + 200000] = (c.reshape(-1, len(COVER_OFFSETS)) * weights).sum(axis=1, dtype=np.uint32)
        return out

    def covered(L):                                   # the fine grid stands for the whole cell
        return coveredBits(L) == full
    if gpMode:
        n = len(np.arange(FAR_BOX[0], FAR_BOX[1] + FAR_SPACING / 2, FAR_SPACING))
        far = dict(origin=np.array([FAR_BOX[0]] * 3), spacing=FAR_SPACING, shape=(n, n, n), head=np.zeros(0, int),
                   fine=np.zeros(0, bool), dose=np.zeros(0), bed=np.zeros(0), points=np.zeros((0, 3)))
    else:
        far = farField(plan, surface, profile, gpu, S, order, covered, log, saved, tissues, grid, shared, rider,
                       stretch=stretch or [1.0] * nFx)    # the BED of the course, each fraction with its own times
        if nFx > 1:                                   # one fraction's dose there: the course
            far['dose'] = far['dose'] * nFx
    # the sub-points of each head-grid cell the fine voxels with BED cover (those voxels count themselves); a
    # structure takes from a cell covered in part its own uncovered sub-points (cellShares)
    far['coveredBits'] = coveredBits(far['points']) if len(far['points']) else np.zeros(0, np.uint32)
    flat = np.ravel_multi_index(fineIndex(far['points'][far['fine']]).T, shape)
    far['dose'][far['fine']], far['bed'][far['fine']] = total[flat], bedMap[flat]
    for n, b in far.get('tissueBed', {}).items():
        b[far['fine']] = tissueMaps[n][flat]
    return far


def planStructures(row, plan, outDir, surface, skullNote, L2D, pointsDicom, res, log):
    """The structures of the plan with a mask: (structure, mask, 'dicom' | 'leksell'), in the order of its list, without
    those of role exclude; the head the dose was computed with stands for the skull when no *Skull was exported."""
    planId = inventory.planId(row)
    rtssMasks, lgpMasks = planMasks(row, plan, bool(row['rtstruct']) and pointsDicom is not None)
    listed = row.get('structures') or structures.combined(
        structures.fromRtstruct([(n, '') for n in rtssMasks]), structures.fromArchive(plan['volumes'], set(plan['registrations'])),
        plan.get('targets'))
    if not any(s['role'] == 'skull' for s in listed):
        listed = listed + [dict(name='Skull', key='lgp:Skull', source='skull model', type=skullNote, role='skull')]
        lgpMasks = dict(lgpMasks, Skull=surface)
    from . import coreg, extra
    unread = []
    extraMasks = extra.masks(outDir, planId, L2D, coreg.Store(outDir), unread)     # drawn or imported after the plan
    for name, why in unread:
        res['flags'].append(f'extra structure {name} could not be read ({why}); it is not in the results')
        log(f'  7 extra structure {name} could not be read ({why})')
    from . import structColours
    items, every = [], structures.resolved(planId, listed, outDir)
    for s, slot in zip(every, structColours.slotsOf(every)):   # slots over the whole list: as the GUI numbers them
        mask = (rtssMasks if s['key'].startswith('rtss:') else extraMasks if s['key'].startswith('extra:') else lgpMasks).get(s['name'])
        if s['role'] != 'exclude' and mask is not None:
            items.append((dict(s, slot=slot), mask, 'dicom' if s['key'].startswith('rtss:') else 'leksell'))
    return items


def cellShares(centres, centreIn, bits, test, lo=-np.inf, hi=np.inf):
    """The share of each 2 mm cell (centred on `centres`) a structure's statistics take from the 2 mm grid: a cell the
    fine voxels cover in part (bits: which of its COVER_SUB^3 sub-points they cover) and near the structure ([lo, hi])
    takes the share of its sub-points inside the structure (test: points -> bool) that they do not cover; any other
    cell 1 where its centre is inside (centreIn), else 0."""
    bits = np.asarray(bits, np.uint32)
    w = np.where(bits != 0, 0.0, np.asarray(centreIn, float))
    k = np.flatnonzero((bits != 0) & np.all((centres >= np.asarray(lo) - FAR_SPACING)
                                            & (centres <= np.asarray(hi) + FAR_SPACING), axis=1))
    if len(k):
        sub = (centres[k, None, :] + COVER_OFFSETS[None, :, :]).reshape(-1, 3)
        inside = np.asarray(test(sub), bool).reshape(len(k), -1)
        free = ((bits[k, None] >> np.arange(len(COVER_OFFSETS), dtype=np.uint32)) & 1) == 0
        w[k] = (inside & free).mean(axis=1)
    return w


def structureStats(items, plan, far, points, pointsDicom, L2D, total, bedMap, voxel, nFx, S, gpMode, rim, log, structInside,
                   hasBed, tissueMaps=None, insideOf=None, near=None):
    """Each structure's dose, BED and SFED statistics, on the fine grid where it has its BED (hasBed) and on the 2 mm grid
    elsewhere (structInside: the voxels of the structures other than the skull, found before step 6); a structure of
    another tissue (tissueOf) with that tissue's BED (tissueMaps, far['tissueBed']) and alpha/beta:
    (table, dvh lines, histograms, regionMeta, regionArrays, targets, cut), with targets the fine voxels of the
    targets and cut the structures the RTDOSE grid ends inside (TPS values).  insideOf: a dict that keeps each
    structure's inside test on the fine grid (the skull) and on all the head grid's points, for the next profile run
    (PlanShare); a test is point by point, so the head grid's points not fine are those of the whole test.  near: the
    voxels the dose was computed on; when every voxel with BED is among them (hasBed), the skull is tested there only
    (its voxels elsewhere are not used: the 2 mm grid stands for them), kept apart from a test of the whole grid."""
    insideOf = {} if insideOf is None else insideOf
    onlyNear = near is not None and not gpMode and not (hasBed & ~near).any()
    allFar = far['points']
    allFarDicom = (allFar @ L2D[:3, :3].T + L2D[:3, 3]) if L2D is not None else None
    farPts = allFar[~far['fine']]
    farDose, farBed = far['dose'][~far['fine']], far['bed'][~far['fine']]
    fineOk = hasBed
    table, dvh, histograms, cut = [], ['structure,metric,level,volume_mm3'], {}, []
    targets = np.zeros(len(points), bool)
    notFine = np.flatnonzero(~far['fine'])                 # far points in the structure statistics: indices into far.npz
    farBits = np.asarray(far.get('coveredBits', np.zeros(len(far['fine']), np.uint32)))[~far['fine']]
    regionMeta, regionArrays = [], {}                       # every structure's voxels, for the Output tab (regions.npz)
    for i, (item, m, frame) in enumerate(items):
        name = item['label']
        if i in structInside:
            inside = np.zeros(len(points), bool); inside[structInside[i]] = True
        else:
            key = ('near', i) if onlyNear and ('fine', i) not in insideOf else ('fine', i)
            if key not in insideOf:
                insideOf[key] = voxelsInside([m], pointsDicom if frame == 'dicom' else points,
                                             within=near if key[0] == 'near' else None)[0]
            inside = np.zeros(len(points), bool); inside[insideOf[key]] = True
        if item['role'] == 'target':
            targets |= inside
        if len(farPts) and (frame != 'dicom' or allFarDicom is not None):
            if ('far', i) not in insideOf:
                insideOf[('far', i)] = np.asarray(m.inside(allFarDicom if frame == 'dicom' else allFar), bool)
            farIn = insideOf[('far', i)][~far['fine']]
        else:
            farIn = np.zeros(len(farPts), bool)
        if gpMode and (inside & rim).any():           # the RTDOSE grid ends inside the structure
            cut.append(name)
        share = np.zeros(len(farPts))
        if len(farPts):
            ext = np.concatenate([points[inside], farPts[farIn]])
            if len(ext):
                test = ((lambda P, m=m: m.inside(P @ L2D[:3, :3].T + L2D[:3, 3])) if frame == 'dicom'
                        else (lambda P, m=m: m.inside(P)))
                share = cellShares(farPts, farIn, farBits, test, ext.min(axis=0), ext.max(axis=0))
        farIn = share > 0
        cw = FAR_SPACING ** 3 * share[farIn]
        inside = inside & fineOk                         # without BED (below the floor) the 2 mm grid stands for it
        rx, rxIso = structures.prescription(item, plan['targets']) if item['role'] == 'target' else (None, None)
        tissue = tissueOf(item, S)
        tissue = tissue if (tissueMaps or {}).get(tissue) is not None else ''
        ab = tissueConstants(S, tissue)['alphaBeta']
        regionArrays[f'f{len(regionMeta)}'], regionArrays[f'c{len(regionMeta)}'] = np.flatnonzero(inside), notFine[farIn]
        regionArrays[f'w{len(regionMeta)}'] = share[farIn].astype(np.float32)     # each cell's share (cellShares)
        regionMeta.append(dict(label=name, name=item['name'], role=item['role'], key=item['key'], source=item['source'],
                               contourMm3=float(getattr(m, 'volumeMm3', np.nan)), rx=rx, rxIso=rxIso,
                               **({'tissue': tissue, 'tissueConstants': tissueConstants(S, tissue)} if tissue else {}),
                               **({'cutByGrid': name in cut} if gpMode else {})))
        if not inside.any() and not farIn.any():
            log(f'  7 {name}: no voxel inside'); continue
        d = np.concatenate([total[inside], farDose[farIn]])
        if tissue:
            b = np.concatenate([tissueMaps[tissue][inside], far['tissueBed'][tissue][~far['fine']][farIn]])
        else:
            b = np.concatenate([bedMap[inside], farBed[farIn]])
        bi = bedmod.bedInstant(d, ab, nFx); sf = bedmod.sfed(b, ab)
        w = np.concatenate([np.full(inside.sum(), voxel), cw])
        r = dicomrt.structureRow(name, item['role'], item['source'], getattr(m, 'volumeMm3', np.nan), d, b, sf, w, int(inside.sum()),
                                 float(b.mean() / max(bi.mean(), 1e-9)) if not farIn.any() else float('nan'), tissue=tissue, alphaBeta=ab)
        table.append(r)
        if not gpMode:
            histograms[name] = dict(dose=report.curves(d, w), bed=report.curves(b, w), sfed=report.curves(sf, w),
                                    contourCc=r['contourMm3'] / 1000)
        for metric, values in (('dose', d),) if gpMode else (('dose', d), ('bed', b), ('sfed', sf)):
            dvh += report.dvhLines(name, metric, values, w)
        log(f"  7 {name:28s} {r['volumeMm3']:9.1f} mm3 | D {r['Dmin']:.1f}/{r['Dmean']:.1f}/{r['Dmax']:.1f} Gy | "
            f"BED {r['BEDmin']:.0f}/{r['BEDmean']:.0f}/{r['BEDmax']:.0f} | V12 {r['V12mm3'] / 1000:.2f} cc | protraction {r['protraction']:.3f}")
    return table, dvh, histograms, regionMeta, regionArrays, targets, cut


def volumeSummary(total, bedMap, sfedMap, targets, voxel, grid, regionMeta, rim, cut, S, gpMode, res, log):
    """The plan's volumes into res: V12, V(BED of 12 Gy) and the SFED volumes, all and outside the targets; flags where
    an isodose reaches the edge of the grid."""
    if not res['targetStructures']:
        res['flags'].append('no structure is defined as a target: V12 outside targets = V12')
    bedOf12 = 12.0 + 144.0 / S['alphaBeta']
    res.update(V12totalMm3=float((total >= 12).sum() * voxel), V12minusTargetsMm3=float(((total >= 12) & ~targets).sum() * voxel),
               bedOf12=bedOf12, VbedOf12totalMm3=float((bedMap >= np.float64(bedOf12)).sum() * voxel),
               VbedOf12minusTargetsMm3=float(((bedMap >= np.float64(bedOf12)) & ~targets).sum() * voxel))
    for lv in SFED_LEVELS:                                  # volumes above an SFED level, all and outside the targets
        above = sfedMap >= lv
        res[f'Vsfed{lv}totalMm3'] = float(above.sum() * voxel)
        res[f'Vsfed{lv}minusTargetsMm3'] = float((above & ~targets).sum() * voxel)
    level = min([12.0] + [m['rx'] / 2 for m in regionMeta if m.get('rx')])   # V12 and PIV50 need their isodoses whole
    if grid == 'leksell':
        if (total[rim] >= level).any():
            res['flags'].append(f'the {level:g} Gy isodose reaches the edge of the box: increase the margin')
    elif not gpMode:                                     # the RTDOSE grid ends where the TPS's export box ends
        cutAt = [f'{level:g} Gy'] if (total[rim] >= level).any() else []
        cutAt += [f'SFED {min(SFED_LEVELS)} Gy'] if (sfedMap[rim] >= min(SFED_LEVELS)).any() else []
        if cutAt:
            res['flags'].append(f"the {' and the '.join(cutAt)} {'isodose reaches' if len(cutAt) == 1 else 'isodoses reach'} the "
                                f"edge of the RTDOSE grid: the volumes above (PIV50, V12, the SFED volumes) are too small")
    if gpMode:
        for k in list(res):
            if k.startswith(('Vbed', 'Vsfed')):
                res[k] = float('nan')
        res['engine'] = 'none'
        res['flags'].append('TPS values: the RTDOSE export as it is (no engine, no BED); only the RTDOSE grid is covered')
        if (total[rim] >= level).any():
            res['flags'].append(f'TPS values: the {level:g} Gy isodose reaches the edge of the RTDOSE grid (PIV50, V12 too small)')
        if cut:
            res['flags'].append('cut by the RTDOSE grid (their values left empty in the Output tab): ' + ', '.join(cut))
    log(f"  7 V12 {res['V12totalMm3'] / 1000:.2f} cc (outside targets {res['V12minusTargetsMm3'] / 1000:.2f})" + ('' if gpMode else
        f"; V(BED >= {bedOf12:.1f}) {res['VbedOf12totalMm3'] / 1000:.2f} cc; "
        + ', '.join(f"V(SFED >= {lv}) {res[f'Vsfed{lv}totalMm3'] / 1000:.2f} cc (outside {res[f'Vsfed{lv}minusTargetsMm3'] / 1000:.2f})"
                    for lv in SFED_LEVELS)))


def writeRegions(od, meta, arrays, fineMm3, coarseMm3, coarseFile):
    """regions.json and regions.npz: each structure (in the order of the plan's list) with its voxels, f<i> on the fine
    grid (flat indices into the dose map) and c<i> on the coarse grid (indices into the arrays of `coarseFile`)."""
    np.savez_compressed(os.path.join(od, 'regions.npz'), **arrays)
    with open(os.path.join(od, 'regions.json'), 'w', encoding='utf-8') as f:
        json.dump(dict(fineMm3=float(fineMm3), coarseMm3=float(coarseMm3), coarse=coarseFile, structures=meta), f, indent=1, default=float)


_LOG_QUEUE = None


def workerInit(q):
    """In a plan's worker process: send the log lines to the parent through `q`; end with the parent (a run stopped
    from outside leaves no worker holding memory or the GPU)."""
    global _LOG_QUEUE
    _LOG_QUEUE = q
    from .arrays import exitWithParent
    exitWithParent()


STOP_FILE = 'stop.request'      # in the output folder: no further plan starts (a safe stop); removed when a run starts
STOPPED_CODE = 3                # the exit code of a run stopped on request


def stopRequested(outDir):
    """True when a safe stop of the run writing into outDir is asked for (STOP_FILE there)."""
    return os.path.exists(os.path.join(outDir, STOP_FILE))


def runRow(row, inv, settings, names, outDir, skullChoice=None, prefix=False):
    """Every profile of one plan, the TPS-check profile first (its RTDOSE check goes to the others; physicsTmr10 before
    it when both run, as physicsTps rides on its pass, its summary given the reference's check after).  Run in a worker
    process when several plans run at once; then every log line starts with the plan, so the lines stay readable.
    Returns (plan, number of profiles that failed)."""
    tag = inventory.planId(row)
    if stopRequested(outDir):                         # a safe stop: the plans not started stay so (resume: skipDone)
        return f'{tag} (not started: stop asked)', 0

    def log(line=''):
        now = time.strftime('%H:%M:%S')
        text = '\n'.join(f'{now} [{tag}] {x}' if prefix else f'{now} {x}' for x in str(line).split('\n'))
        if _LOG_QUEUE is not None:
            _LOG_QUEUE.put(text)
        else:
            print(text, flush=True)
    ref, failed = None, 0
    shared = PlanShare()                              # what the profiles of the plan have in common, made once
    host = HOST if TPS_CHECK_PROFILE == RIDER and RIDER in names else None
    names = sorted(names, key=lambda n: (n != host, n != TPS_CHECK_PROFILE, n == RIDER))   # the rider after the pass it rides on
    before = []                                       # profiles run before the reference: its check added to them after
    for name in names:
        why = []                                      # the reason of a profile that does not run ('  not run: ...')

        def logRun(line='', why=why):
            if str(line).lstrip().startswith('not run:'):
                why.append(str(line).strip()[len('not run:'):].strip())
            log(line)
        try:
            res = run(row, inv, dict(settings, profile=name, referenceCheck=ref, alongside=tuple(names),
                                     **({'skull': skullChoice} if skullChoice else {})), outDir, logRun, shared)
            if res is None and why:                   # on record, as a failure is (runs.md lists it)
                os.makedirs(os.path.join(outDir, 'plans'), exist_ok=True)
                writeJson(dict(plan=tag, profile=name, reason=why[-1], finished=time.strftime('%Y-%m-%d %H:%M')),
                          os.path.join(outDir, 'plans', planFolder(row, inv, settings.get('outputName', 'pseudonym'), name) + NOTRUN_SUFFIX),
                          indent=1)
            if name == TPS_CHECK_PROFILE and res and res.get('check'):
                ref = dict(profile=name, check=res['check'])
                for folder in before:
                    try:                              # a finished run stays finished whatever happens here
                        addReferenceCheck(folder, ref)
                    except (OSError, ValueError) as e:
                        log(f'  {tag}: the reference check could not be added to {os.path.basename(folder)} ({e!r})')
            elif ref is None and res:
                before.append(os.path.join(outDir, 'plans', planFolder(row, inv, settings.get('outputName', 'pseudonym'), name)))
        except bedmod.BedrockError:
            raise
        except Exception as e:  # noqa: BLE001  (one plan failing does not stop the others)
            log(f'  {tag} profile {name}: ERROR {e!r}'); log(traceback.format_exc()); failed += 1
            try:                                      # the failure on record (the DICOM RT agreement counts it; a later success removes it)
                os.makedirs(os.path.join(outDir, 'plans'), exist_ok=True)
                writeJson(dict(plan=tag, profile=name, error=repr(e)[:1000], finished=time.strftime('%Y-%m-%d %H:%M')),
                          os.path.join(outDir, 'plans', planFolder(row, inv, settings.get('outputName', 'pseudonym'), name) + FAILED_SUFFIX),
                          indent=1)
            except OSError:
                pass
    return tag, failed


def isDone(outDir, row, inv, outputName, profileName):
    """True when the plan has a finished run of the profile in the output folder (its summary written): what skipDone
    keeps and what the window's Resume counts."""
    return os.path.exists(os.path.join(outDir, 'plans', planFolder(row, inv, outputName, profileName), 'summary.json'))


def addReferenceCheck(folder, ref):
    """The TPS-check profile's check into the summary.json of a profile of the same plan run before it."""
    path = os.path.join(folder, 'summary.json')
    if not os.path.exists(path):
        return
    with open(path, encoding='utf-8') as f:
        s = json.load(f)
    if s.get('checkReference') == json.loads(json.dumps(ref)):
        return                                        # already there (a resumed run): the file and its time stay
    s['checkReference'] = ref
    with files.atomic(path, 'w', encoding='utf-8') as f:      # replaced when no reader holds it (files.replace)
        json.dump(s, f, indent=1)


def writeVolumes(od, row, plan, S, grid, shape, origin, M, L2D, total, bedMap, chosen, res, log, sfedMap=None):
    """The dose, BED and SFED volumes as DICOM RTDOSE and/or NRRD, in the frame of the plan's images."""
    wanted = [o for o in S['outputs'] if o in ('rtdose', 'nrrd')]
    if not wanted:
        return
    if grid == 'rtdose':
        source, order, o, A = pydicom.dcmread(row['rtdose'], stop_before_pixels=True), (0, 1, 2), origin, M
    elif L2D is not None:
        geo = export.leksellGrid(origin, S['spacing'], L2D)
        if geo is None:
            res['flags'].append('dose and BED volumes not written: the Leksell -> DICOM transform is not a rotation'); return
        order, o, A = geo
        source = pydicom.dcmread(row['rtplan'], stop_before_pixels=True) if row['rtplan'] else lgp.stackHeader(plan)
    else:
        res['flags'].append('dose and BED volumes not written: no image stack or RTPLAN gives a DICOM frame'); return
    dose3, bed3 = total.reshape(shape).transpose(order), bedMap.reshape(shape).transpose(order)
    ab = f"{S['alphaBeta']:g}"
    doseText = f"Physical dose, BEDMAP {__version__}, profile {S['profile']}"
    bedText = (f"BED, not physical dose, alpha/beta {ab} Gy (Gy{ab}); delivery order {chosen}, pauses {S['pauseModel']}. "
               f"BEDMAP {__version__}, profile {S['profile']}")
    tag = f"ab{ab.replace('.', 'p')}"
    sfedText = (f"SFED, single-fraction equivalent dose: the dose that given at once has the BED (alpha/beta {ab} Gy); "
                f"not the delivered dose. BEDMAP {__version__}, profile {S['profile']}")
    sfed3 = None if sfedMap is None else sfedMap.reshape(shape).transpose(order)
    if 'rtdose' in wanted:
        kw = dict(source=source, patient=S['dicomPatient'], pseudonym=row['pseudonym'], rtplanUid=res.get('rtplanUid'))
        export.writeRtdose(os.path.join(od, 'RTDOSE_dose.dcm'), dose3, o, A, description='BEDMAP dose', comment=doseText, **kw)
        export.writeRtdose(os.path.join(od, f'RTDOSE_BED_{tag}.dcm'), bed3, o, A, description=f'BEDMAP BED ab{ab} NOT PHYSICAL DOSE',
                           comment=bedText, effective=True, **kw)
        if sfed3 is not None:
            export.writeRtdose(os.path.join(od, f'RTDOSE_SFED_{tag}.dcm'), sfed3, o, A, description=f'BEDMAP SFED ab{ab} NOT DELIVERED DOSE',
                               comment=sfedText, effective=True, series=903, **kw)
    if 'nrrd' in wanted:
        compare.writeNrrd(os.path.join(od, 'dose.nrrd'), dose3, o, A, doseText + ' (Gy)')
        compare.writeNrrd(os.path.join(od, f'BED_{tag}.nrrd'), bed3, o, A, bedText)
        if sfed3 is not None:
            compare.writeNrrd(os.path.join(od, f'SFED_{tag}.nrrd'), sfed3, o, A, sfedText + ' (Gy)')
    log(f"  8 volumes: {', '.join(wanted)} ({'TPS RTDOSE grid' if grid == 'rtdose' else 'Leksell box'}, DICOM frame of "
        f"{'the RTDOSE' if grid == 'rtdose' else 'the RTPLAN' if row['rtplan'] else 'the image stack'})")


def volumesOfRun(folder, outDir, outputs=('rtdose',), dicomPatient='pseudonym', log=print):
    """The volumes of a finished run (outputs: 'rtdose' and/or 'nrrd') written into its folder from its saved maps, as
    the run would have written them: no rerun.  The maps are kept in single precision, so where a run held a map in
    double precision (a course of several fractions) a value can differ from the run's own file by a step of the
    stored integer.  Returns the files written."""
    res = readJson(os.path.join(folder, 'summary.json'), encoding='utf-8')
    if res.get('engine') == 'none':
        raise ValueError(f"{os.path.basename(folder)}: TPS values, the RTDOSE export is the dose itself")
    total, bedMap = maps.load(folder, 'dose', mmap=False), maps.load(folder, 'bed', mmap=False)
    if total is None or bedMap is None:
        raise ValueError(f"{os.path.basename(folder)}: no dose or BED map")
    geo = readJson(os.path.join(folder, 'grid.json'), encoding='utf-8')
    inv = inventory.load(outDir)
    row = next((r for r in inv['plans'] if inventory.planId(r) == res['plan']), None)
    if row is None:
        raise ValueError(f"{res['plan']}: not in the inventory of {outDir}")
    shape, L2D = tuple(geo['shape']), None if geo.get('leksellToDicom') is None else np.array(geo['leksellToDicom'], float)
    if geo['mode'] == 'rtdose':
        grid, origin, M = 'rtdose', np.array(geo['dicomOrigin'], float), np.array(geo['dicomAxes'], float)
    else:
        grid, origin, M = 'leksell', np.array(geo['leksellOrigin'], float), None
    plan = inventory.planFor(row, inv) if grid == 'leksell' and not row['rtplan'] else None
    S = dict(outputs=list(outputs), spacing=geo.get('spacing'), alphaBeta=res['settings']['alphaBeta'], profile=res['profile'],
             pauseModel=res.get('pauseModel'), dicomPatient=dicomPatient)
    sfedMap = np.empty(len(bedMap), np.float32)
    for a in range(0, len(bedMap), PIECE):
        sfedMap[a:a + PIECE] = bedmod.sfed(bedMap[a:a + PIECE].astype(np.float64), S['alphaBeta'])
    before = set(os.listdir(folder))
    res['flags'] = []
    writeVolumes(folder, row, plan, S, grid, shape, origin, M, L2D, total, bedMap, res.get('order'), res, log, sfedMap)
    for flag in res['flags']:
        log(f'  {flag}')
    return sorted(set(os.listdir(folder)) - before) or sorted(f for f in os.listdir(folder) if f.endswith(('.dcm', '.nrrd')))


def summarise(outDir):
    """<output>/runs.csv and runs.md over every plan run so far."""
    rows = [r for _, _, r in runSummaries(outDir) if r.get('kind') != SUM_KIND]   # session sums have their own folders and table
    if not rows:
        return
    flat = []
    for r in rows:
        c = r.get('check', {}); b = c.get('bands', {})
        flat.append(dict(plan=r['plan'], nShots=r['nShots'], skull=r['skull'], order=r['order'], profile=r.get('profile'),
                         version=r.get('version'), profileSha=r.get('profileSha'),
                         focusRtplanMedianPct=r.get('focusVsRtplanPct', {}).get('median'),
                         band50=b.get('0.5'), band25=b.get('0.25'), band10=b.get('0.1'), dice50=c.get('dice50'), diceShiftMm=c.get('diceShiftMm'), bestScalar=c.get('bestScalar'),
                         **{f'gamma{k}': v['passRate'] for k, v in c.get('gamma', {}).items()},
                         maxDose=r['maxDose'], maxBed=r['maxBed'], maxSfed=r.get('maxSfed'), beamOnMin=r['beamOnMin'],
                         V12cc=r.get('V12totalMm3', np.nan) / 1000, V12outsideTargetsCc=r.get('V12minusTargetsMm3', np.nan) / 1000,
                         VbedOf12cc=r.get('VbedOf12totalMm3', np.nan) / 1000,
                         **{f'Vsfed{lv}{k}cc': r.get(f'Vsfed{lv}{m}Mm3', np.nan) / 1000
                            for lv in SFED_LEVELS for k, m in (('', 'total'), ('outsideTargets', 'minusTargets'))},
                         flags=' | '.join(r['flags'])))
    keys = list(dict.fromkeys(k for r in flat for k in r))
    with open(os.path.join(outDir, 'runs.csv'), 'w', newline='', encoding='utf-8') as f:
        w = csv.DictWriter(f, fieldnames=keys); w.writeheader(); w.writerows(flat)
    fmt = lambda v, p=100, d=2: '-' if v is None else f'{v * p:.{d}f}'   # noqa: E731
    md = ['# Plans run', '', '| plan | shots | profile | skull | focus vs RTPLAN % | bands 50/25/10 % | Dice50 | max D (Gy) | max BED | flags |',
          '|---|---|---|---|---|---|---|---|---|---|']
    for r in flat:
        fr = '-' if r['focusRtplanMedianPct'] is None else f"{r['focusRtplanMedianPct']:+.2f}"
        md.append(f"| {r['plan']} | {r['nShots']} | {r['profile']} | {r['skull'][:30]} | {fr} | {fmt(r['band50'])}/{fmt(r['band25'])}/{fmt(r['band10'])} | "
                  f"{fmt(r['dice50'], 1, 3)} | {r['maxDose']:.1f} | {r['maxBed']:.0f} | {r['flags'] or '-'} |")
    skipped = failedRuns(outDir, NOTRUN_SUFFIX)
    if skipped:
        md += ['', '## Not run', ''] + [f"- {r.get('plan')} {r.get('profile')}: {r.get('reason')}" for r in skipped]
    writeText(os.path.join(outDir, 'runs.md'), '\n'.join(md) + '\n')
