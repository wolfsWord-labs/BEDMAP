# Copyright (C) 2026 Alperen Sözer
# SPDX-License-Identifier: AGPL-3.0-or-later
# Free software under the GNU Affero General Public License, version 3 or later (LICENSE); commercial licence: COMMERCIAL.md.
"""Other image series of a patient (follow-up MR, the images of another treatment session) registered to the planning
images of a plan.  Every registration is shown to the user and used only once confirmed
(unless confirmation without checking is on).

A registration maps the moving series' DICOM patient coordinates to the plan's Leksell coordinates (4x4 affine).  Ways
to get one, in this order:
  archive      the series is one of the plan's own archive stacks: the TPS registered it (no computation)
  sharedStack  the series is a stack of another plan's archive, and that archive holds an image stack this plan's
               archive holds too (same images): the two TPS registrations composed (no computation)
  mutualInfo   otherwise, only when SimpleITK is installed: rigid (Euler 3D) registration of the series to the planning
               stack, Mattes mutual information (32 bins, 20 % random sampling), regular-step gradient descent, three
               levels (shrink 4/2/1, smoothing 2/1/0 mm) on 2 mm isotropic copies; start: identity when the two series
               share a frame of reference, else the centres of the two image volumes aligned; when the result is worse
               than the start by the same metric (all voxels), the start is kept
Records: <output>/registrations/registrations.json, one per (plan, source); states: queued, computing, computed
(awaiting confirmation), confirmed, rejected, failed.  The sources the user picked for a plan: <output>/registrations/
selected.json.
"""
import json
import os
import threading
import time

import numpy as np
from scipy.ndimage import map_coordinates

from .arrays import awakeSeconds
from .files import readJson, readJsonShared
from . import dicomrt, files, lgp

MI = dict(bins=32, sampling=0.20, mm=2.0, shrink=[4, 2, 1], smoothing=[2, 1, 0], iterations=300, minStep=1e-4)
MIN_SLICES = 20                     # fewer slices: not a volume (DSA, scout, single slices)
FOLDER = 'registrations'
STATES = ('queued', 'computing', 'computed', 'confirmed', 'rejected', 'failed')


def sitkAvailable():
    try:
        import SimpleITK  # noqa: F401
        return True
    except ImportError:
        return False


# ---------------------------------------------------------------------------------------------- image volumes
class Volume:
    """An image series as a volume (slice, row, column) with its pixel -> DICOM patient affine (index order column,
    row, slice)."""

    def __init__(self, array, pixelToPatient, frameUid='', note=''):
        self.array = array.astype(np.float32)
        self.pixelToPatient = np.asarray(pixelToPatient, float)
        self.patientToPixel = np.linalg.inv(self.pixelToPatient)
        self.frameUid, self.note = frameUid, note
        pos = self.array[self.array > 0]
        lo, hi = np.percentile(pos, [1, 99.5]) if pos.size else (0, 1)
        self.window = (float(lo), float(hi))

    @classmethod
    def fromDatasets(cls, ds):
        ds = [d for d in ds if 'PixelData' in d and 'ImagePositionPatient' in d and 'ImageOrientationPatient' in d]
        if len(ds) < 2:
            raise ValueError('fewer than two image slices')
        iop = np.array([float(v) for v in ds[0].ImageOrientationPatient])
        R, C = iop[:3], iop[3:]; N = np.cross(R, C)
        ds = [d for d in ds if np.allclose([float(v) for v in d.ImageOrientationPatient], iop, atol=1e-3)]
        if len(ds) < 2:
            raise ValueError('fewer than two image slices with one orientation')
        pos = np.array([[float(v) for v in d.ImagePositionPatient] for d in ds])
        order = np.argsort(pos @ N)
        ds, pos = [ds[i] for i in order], pos[order]
        depth = pos @ N
        if len(np.unique(np.round(depth, 3))) < len(depth):
            raise ValueError('several images at one position (a 4D or multi-echo series)')
        steps = np.diff(depth)
        if steps.max() - steps.min() > 0.1 * abs(steps.mean()) + 1e-3:
            raise ValueError('uneven slice spacing')
        ps = [float(v) for v in ds[0].PixelSpacing]
        M = np.eye(4)
        M[:3, 0] = ps[1] * R; M[:3, 1] = ps[0] * C; M[:3, 2] = (pos[-1] - pos[0]) / (len(ds) - 1); M[:3, 3] = pos[0]
        arr = np.stack([dicomrt.pixels(d).astype(np.float32) * float(getattr(d, 'RescaleSlope', 1) or 1)
                        + float(getattr(d, 'RescaleIntercept', 0) or 0) for d in ds])
        return cls(arr, M, str(ds[0].get('FrameOfReferenceUID', '')))

    @classmethod
    def fromFiles(cls, files):
        import pydicom
        return cls.fromDatasets([pydicom.dcmread(f, force=True) for f in files])

    @classmethod
    def fromStack(cls, plan, stack):
        return cls.fromDatasets(lgp.readImageStack(plan, stack))

    def samplePatient(self, points):
        p = np.asarray(points, float) @ self.patientToPixel[:3, :3].T + self.patientToPixel[:3, 3]
        return map_coordinates(self.array, [p[:, 2], p[:, 1], p[:, 0]], order=1, mode='constant', cval=np.nan)

    def centre(self):
        n = np.array(self.array.shape[::-1], float) - 1
        return self.pixelToPatient[:3, :3] @ (n / 2) + self.pixelToPatient[:3, 3]


# ------------------------------------------------------------------------------------- mutual information (SimpleITK)
def toSitk(vol):
    import SimpleITK as sitk
    img = sitk.GetImageFromArray(vol.array)
    M = vol.pixelToPatient[:3, :3]
    sp = np.linalg.norm(M, axis=0)
    img.SetSpacing(tuple(float(x) for x in sp))
    img.SetOrigin(tuple(float(x) for x in vol.pixelToPatient[:3, 3]))
    img.SetDirection(tuple((M / sp).flatten().astype(float)))           # row-major of the column matrix [R C N]
    return img


def prep(img, mm):
    """Isotropic copy at `mm` with intensities rescaled to 0..255 (as the registration sees it)."""
    import SimpleITK as sitk
    sp, sz = img.GetSpacing(), img.GetSize()
    rf = sitk.ResampleImageFilter(); rf.SetOutputSpacing((mm, mm, mm))
    rf.SetSize([max(8, int(round(sz[i] * sp[i] / mm))) for i in range(3)])
    rf.SetOutputOrigin(img.GetOrigin()); rf.SetOutputDirection(img.GetDirection()); rf.SetInterpolator(sitk.sitkLinear)
    return sitk.Cast(sitk.RescaleIntensity(rf.Execute(img)), sitk.sitkFloat32)


def mattes(fx, mv, tf):
    """Mattes mutual information of the two images under `tf` (all voxels, the registration's bins); higher = better
    aligned (SimpleITK reports it negated)."""
    import SimpleITK as sitk
    r = sitk.ImageRegistrationMethod()
    r.SetMetricAsMattesMutualInformation(numberOfHistogramBins=MI['bins']); r.SetMetricSamplingStrategy(r.NONE)
    r.SetInterpolator(sitk.sitkLinear); r.SetInitialTransform(tf, inPlace=False)
    return -float(r.MetricEvaluate(fx, mv))


def asMatrix(tf):
    """A SimpleITK transform (fixed point -> moving point) as a 4x4 affine."""
    o = np.array(tf.TransformPoint((0.0, 0.0, 0.0)))
    A = np.column_stack([np.array(tf.TransformPoint(tuple(float(v) for v in e))) - o for e in np.eye(3)])
    M = np.eye(4); M[:3, :3] = A; M[:3, 3] = o
    return M


def registerMi(fixed, moving, threads=None):
    """Rigid registration of `moving` to `fixed` (Volumes); returns dict(fixedToMoving 4x4 in patient coordinates, init,
    mi0, mi1, rotationDeg, translationMm, seconds)."""
    import SimpleITK as sitk
    if threads:
        sitk.ProcessObject.SetGlobalDefaultNumberOfThreads(int(threads))
    t0 = awakeSeconds()
    fx, mv = prep(toSitk(fixed), MI['mm']), prep(toSitk(moving), MI['mm'])
    same = bool(fixed.frameUid) and fixed.frameUid == moving.frameUid
    init = 'identity' if same else 'centres'
    T0 = sitk.Euler3DTransform() if same else sitk.CenteredTransformInitializer(
        fx, mv, sitk.Euler3DTransform(), sitk.CenteredTransformInitializerFilter.GEOMETRY)
    r = sitk.ImageRegistrationMethod()
    r.SetMetricAsMattesMutualInformation(numberOfHistogramBins=MI['bins'])
    r.SetMetricSamplingStrategy(r.RANDOM); r.SetMetricSamplingPercentage(MI['sampling'], seed=7)
    r.SetInterpolator(sitk.sitkLinear)
    r.SetOptimizerAsRegularStepGradientDescent(learningRate=1.0 if same else 2.0, minStep=MI['minStep'],
                                               numberOfIterations=MI['iterations'], gradientMagnitudeTolerance=1e-8)
    r.SetOptimizerScalesFromPhysicalShift()
    r.SetShrinkFactorsPerLevel(MI['shrink']); r.SetSmoothingSigmasPerLevel(MI['smoothing'])
    r.SmoothingSigmasAreSpecifiedInPhysicalUnitsOn()
    r.SetInitialTransform(T0, inPlace=False)
    T = r.Execute(fx, mv)
    mi0, mi1 = mattes(fx, mv, T0), mattes(fx, mv, T)
    kept = mi1 < mi0                                  # the optimum found is worse than the start: keep the start
    if kept:
        T, mi1 = T0, mi0
    M = asMatrix(T); c = fixed.centre()
    U, _, Vt = np.linalg.svd(M[:3, :3]); Rm = U @ Vt
    angle = float(np.degrees(np.arccos(np.clip((np.trace(Rm) - 1) / 2, -1, 1))))
    return dict(fixedToMoving=M.tolist(), init=init, mi0=mi0, mi1=mi1, startKept=kept, rotationDeg=angle, seconds=round(awakeSeconds() - t0, 1),
                shiftMm=float(np.linalg.norm(M[:3, :3] @ c + M[:3, 3] - c)))      # how far the centre of the fixed volume moves


# ---------------------------------------------------------------------------------------------------- sources
def stackKey(planId, stack):
    return f'stack:{planId}:{stack}'


def splitStack(inv, rest):
    """(plan id, stack) of the part after 'stack:' of a source key: the plan id is the inventory's plan that the key
    starts with (a stack name may hold ':', as an image series' description does); else up to the last ':'."""
    from .inventory import planId
    known = {planId(r) for r in inv.get('plans', [])}
    head, _, tail = rest.rpartition(':')
    if head in known:
        return head, tail
    for i, ch in enumerate(rest):
        if ch == ':' and rest[:i] in known:
            return rest[:i], rest[i + 1:]
    return head, tail


def seriesKey(uid):
    return f'series:{uid}'


def candidates(inv, row):
    """Series that can be registered to the plan of inventory row `row`: the patient's image series in the data folder
    (not the plan's own archive images) and the volume stacks of the patient's other plans; follow-up MR (m in the
    folder name) first, then by date.  Each: dict(key, kind, date, description, n, after (taken after the treatment),
    followUp (the m number, 0 for a bare m, None), detail)."""
    from . import inventory
    planId = inventory.planId(row)
    out = []
    for s in inv.get('series', []):
        if s['pseudonym'] != row['pseudonym'] or s['n'] < MIN_SLICES or planId in s.get('inArchive', {}):
            continue
        out.append(dict(key=seriesKey(s['uid']), kind='series', date=s.get('date', ''), description=s.get('description', ''),
                        n=s['n'], modality=s['modality'], detail=os.path.dirname(s['files'][0]) if s.get('files') else '',
                        followUp=s.get('followUp')))
    for other in inv['plans']:
        oid = inventory.planId(other)
        if other['pseudonym'] != row['pseudonym'] or oid == planId:
            continue
        for st, n in (other.get('stackSlices') or {}).items():
            if n >= MIN_SLICES:
                out.append(dict(key=stackKey(oid, st), kind='stack', date=other.get('treatmentDate', ''), description=f'{oid} {st}',
                                n=n, modality='MR', detail=other['archive'], followUp=None))
    for c in out:
        c['after'] = bool(c['date'] and row.get('treatmentDate') and c['date'] > row['treatmentDate'])
    return sorted(out, key=lambda c: (c['followUp'] is None, c['date'] or ''))


# ------------------------------------------------------------------------------------------------------- store
_LOCKS, _LOCKS_GUARD = {}, threading.Lock()


class Store:
    """registrations.json and selected.json of an output folder.  Every Store of one folder in this process shares
    one lock, so the window, the worker thread and the sums never interleave a read-modify-write of the files.  Two
    processes on one folder (the window and `bedmap.py register`) are not locked against each other: run one."""

    def __init__(self, outDir):
        self.dir = os.path.join(outDir, FOLDER)
        key = os.path.normcase(os.path.abspath(self.dir))
        with _LOCKS_GUARD:
            self.lock = _LOCKS.setdefault(key, threading.RLock())

    def path(self, name):
        return os.path.join(self.dir, name)

    def _read(self, name, shared=False):
        """The file's records; shared: the parsed object kept while the file is unchanged (files.readJsonShared), for
        reading only."""
        try:
            return (readJsonShared if shared else readJson)(self.path(name), encoding='utf-8')
        except (OSError, ValueError):
            return {}

    def _write(self, name, data):
        os.makedirs(self.dir, exist_ok=True)
        with files.atomic(self.path(name), 'w', encoding='utf-8') as f:
            json.dump(data, f, indent=1)

    def records(self):
        """Every registration record (a new dict of the shared records: read them, change them through put)."""
        with self.lock:
            return dict(self._read('registrations.json', shared=True))

    def get(self, rid):
        return self.records().get(rid)

    def put(self, rid, **fields):
        with self.lock:
            data = self._read('registrations.json')
            data.setdefault(rid, {}).update(fields)
            self._write('registrations.json', data)
            return data[rid]

    def selected(self):
        with self.lock:
            return self._read('selected.json')

    def select(self, planId, keys):
        with self.lock:
            data = self._read('selected.json')
            data[planId] = list(keys)
            if not data[planId]:
                data.pop(planId)
            self._write('selected.json', data)

    def byState(self, *states):
        return {k: r for k, r in self.records().items() if r.get('state') in states}

    def confirmAll(self):
        """Confirm every registration waiting for a look, without one: marked unchecked (check them later in the
        window, 'Check registrations').  Returns their ids."""
        out = []
        for rid in self.byState('computed'):
            self.put(rid, state='confirmed', decided=time.strftime('%Y-%m-%d %H:%M'), unchecked=True); out.append(rid)
        return out

    def confirmed(self, planId):
        return {k: r for k, r in self.records().items() if r.get('plan') == planId and r.get('state') == 'confirmed'}

    def queue(self, planIds=None):
        """Queue every selected source of the plans (all plans when None) that has no record yet or failed; returns
        the record ids queued."""
        out = []
        recs = self.records()
        for planId, keys in self.selected().items():
            if planIds is not None and planId not in planIds:
                continue
            for k in keys:
                rid = recordId(planId, k)
                if recs.get(rid, {}).get('state') in (None, 'failed'):
                    self.put(rid, plan=planId, source=k, state='queued', queued=time.strftime('%Y-%m-%d %H:%M'))
                    out.append(rid)
        return out


def recordId(planId, source):
    return f'{planId}|{source}'


# ----------------------------------------------------------------------------------------------------- compute
def planOf(inv, planId):
    from . import inventory
    row = next((r for r in inv['plans'] if inventory.planId(r) == planId), None)
    if row is None:
        raise ValueError(f'{planId}: not in the inventory (rebuild it)')
    return row, inventory.planFor(row, inv)


def patientToLeksell(plan, stack):
    return np.linalg.inv(lgp.leksellToDicom(plan, stack))


def sharedStacks(planA, planB):
    """Pairs (stack of A, stack of B) holding the same images."""
    sopsB = {st: set(r['sopInstanceUids']) for st, r in planB['registrations'].items()}
    out = []
    for st, r in planA['registrations'].items():
        a = set(r['sopInstanceUids'])
        for stB, b in sopsB.items():
            if len(a) >= MIN_SLICES and a == b:
                out.append((st, stB))
    return out


def seriesOf(inv, uid):
    """The inventory's record of an image series, or ValueError (a series removed since the registration was asked)."""
    s = next((x for x in inv.get('series', []) if x['uid'] == uid), None)
    if s is None:
        raise ValueError(f'series {uid}: not in the inventory (rebuild it)')
    return s


def movingVolume(inv, source):
    """(Volume, its plan and stack when it comes from an archive) of a source key."""
    kind, _, rest = source.partition(':')
    if kind == 'series':
        s = seriesOf(inv, rest)
        return Volume.fromFiles(s['files']), None, None, s
    pid, stack = splitStack(inv, rest)
    _, plan = planOf(inv, pid)
    return Volume.fromStack(plan, stack), plan, stack, None


def compute(inv, planId, source, threads=None):
    """The registration of `source` to the plan: dict(method, movingToLeksell, fixedStack, ... ) or raises."""
    _, plan = planOf(inv, planId)
    fixedStack = lgp.defaultStack(plan)
    P2L = patientToLeksell(plan, fixedStack)
    kind, _, rest = source.partition(':')
    if kind == 'series':
        s = seriesOf(inv, rest)
        own = (s.get('inArchive') or {}).get(planId)
        if own:                                               # one of the plan's own stacks: the TPS's registration
            return dict(method='archive', fixedStack=fixedStack, movingToLeksell=patientToLeksell(plan, own).tolist(),
                        note=f'archive stack {own}')
        for oid, st in (s.get('inArchive') or {}).items():     # a stack of another archive sharing images with this one
            _, other = planOf(inv, oid)
            pairs = sharedStacks(plan, other)
            if pairs:
                a, b = pairs[0]
                M = np.linalg.inv(lgp.leksellToDicom(plan, a)) @ lgp.leksellToDicom(other, b) @ patientToLeksell(other, st)
                return dict(method='sharedStack', fixedStack=fixedStack, movingToLeksell=M.tolist(),
                            note=f'{oid} stack {st}; shared stack {a} / {b}')
    else:
        oid, st = splitStack(inv, rest)
        _, other = planOf(inv, oid)
        pairs = sharedStacks(plan, other)
        if pairs:
            a, b = pairs[0]
            M = np.linalg.inv(lgp.leksellToDicom(plan, a)) @ lgp.leksellToDicom(other, b) @ patientToLeksell(other, st)
            return dict(method='sharedStack', fixedStack=fixedStack, movingToLeksell=M.tolist(),
                        note=f'shared stack {a} / {b}')
    if not sitkAvailable():
        raise RuntimeError('no TPS registration links this series to the plan, and SimpleITK is not installed '
                           '(pip install SimpleITK) for a registration of its own')
    fixed = Volume.fromStack(plan, fixedStack)
    moving = movingVolume(inv, source)[0]
    r = registerMi(fixed, moving, threads)
    M = P2L @ np.linalg.inv(np.array(r.pop('fixedToMoving')))
    return dict(method='mutualInfo', fixedStack=fixedStack, movingToLeksell=M.tolist(), parameters=MI, **r)


BUSY = 'computing.json'       # in the registrations folder while a registration computes: {pid, rid, started}


def setBusy(outDir, rid):
    """Tell plan runs (planrun.waitForRegistration) that a registration is computing in this process."""
    folder = os.path.join(outDir, FOLDER)
    os.makedirs(folder, exist_ok=True)
    tmp = os.path.join(folder, BUSY + f'.{os.getpid()}.tmp')
    with open(tmp, 'w', encoding='utf-8') as f:
        json.dump(dict(pid=os.getpid(), rid=rid, started=time.strftime('%Y-%m-%d %H:%M:%S')), f)
    for _ in range(20):                                # a plan may be reading the file this moment
        try:
            os.replace(tmp, os.path.join(folder, BUSY)); return
        except PermissionError:
            time.sleep(0.05)
    os.remove(tmp)                                     # could not be placed: no flag, and no stray file


def clearBusy(outDir):
    for _ in range(20):
        try:
            os.remove(os.path.join(outDir, FOLDER, BUSY)); return
        except FileNotFoundError:
            return
        except PermissionError:
            time.sleep(0.05)


def registrationBusy(outDir):
    """{pid, rid, started} while a registration computes for this output folder (its process still running), else None."""
    from .arrays import processAlive
    try:
        with open(os.path.join(outDir, FOLDER, BUSY), encoding='utf-8') as f:
            info = json.load(f)
    except (OSError, ValueError):
        return None
    return info if processAlive(info.get('pid')) else None


class Worker:
    """Computes queued registrations one at a time in a background thread; `onChange(rid, record)` is called (from
    that thread) after each state change."""

    def __init__(self, outDir, inv, onChange, threads=None):
        self.store, self.inv, self.onChange, self.threads = Store(outDir), inv, onChange, threads
        self.thread = None
        self.stopping = False

    def busy(self):
        return self.thread is not None and self.thread.is_alive()

    def start(self):
        if not self.busy():
            self.stopping = False
            self.thread = threading.Thread(target=self.loop, daemon=True); self.thread.start()

    def loop(self):
        while not self.stopping:
            queued = self.store.byState('queued')
            if not queued:
                return
            rid, rec = sorted(queued.items(), key=lambda x: x[1].get('queued', ''))[0]
            self.onChange(rid, self.store.put(rid, state='computing'))
            setBusy(os.path.dirname(self.store.dir), rid)
            try:
                res = compute(self.inv, rec['plan'], rec['source'], self.threads)
                rec = self.store.put(rid, state='computed', computed=time.strftime('%Y-%m-%d %H:%M'), error=None, **res)
            except Exception as e:  # noqa: BLE001  (one registration failing does not stop the queue; its trace kept)
                import traceback
                rec = self.store.put(rid, state='failed', error=f'{type(e).__name__}: {e}', trace=traceback.format_exc()[-4000:])
            finally:
                clearBusy(os.path.dirname(self.store.dir))
            self.onChange(rid, rec)


# ------------------------------------------------------------------------------------------------- confirmation
PLANES = (('axial', 2), ('coronal', 1), ('sagittal', 0))        # the Leksell axis held constant


def previewPlanes(fixed, fixedP2L, moving, movingP2L, centre, halfMm=75.0, step=1.0):
    """The fixed and the moved image on the three planes through `centre` (Leksell mm): [(name, fixed2D, moved2D,
    extent, (row axis, column axis))].  Both sampled at the same Leksell points: moved = moving series at movingToLeksell^-1 of each point."""
    L2Pf, L2Pm = np.linalg.inv(fixedP2L), np.linalg.inv(movingP2L)
    t = np.arange(-halfMm, halfMm + step / 2, step)
    out = []
    for name, ax in PLANES:
        a, b = [k for k in range(3) if k != ax]
        U, V = np.meshgrid(t, t)
        P = np.tile(np.asarray(centre, float), (U.size, 1)); P[:, a] += U.ravel(); P[:, b] += V.ravel()
        f = fixed.samplePatient(P @ L2Pf[:3, :3].T + L2Pf[:3, 3]).reshape(U.shape)
        m = moving.samplePatient(P @ L2Pm[:3, :3].T + L2Pm[:3, 3]).reshape(U.shape)
        out.append((name, f, m, (centre[a] - halfMm, centre[a] + halfMm, centre[b] + halfMm, centre[b] - halfMm), (a, b)))
    return out
