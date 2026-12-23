# Copyright (C) 2026 Alperen Sözer
# SPDX-License-Identifier: AGPL-3.0-or-later
# Free software under the GNU Affero General Public License, version 3 or later (LICENSE); commercial licence: COMMERCIAL.md.
"""PKS (point-kernel superposition): every beam of a shot computed in its own frame on the head's density (water
inside the head), the TERMA of each Co-60 line convolved with that line's EGSnrc (EDKnrc) energy-deposition kernel:
the short range on a fine grid about the focus, the whole kernel on a coarse grid over the head.

Per beam (axis u towards the source; beam frame z along u, y = e2, x = e1):
    TERMA_E = Psi_E(z, rho) dens exp(-mu_E depth),  depth = the density summed from the source side down to the voxel
              (rays parallel to the axis: the beam is narrow), Psi_E the beam's TERMA with no water in the way
    D = coarse(TERMA_E) * K_inner_E + coarse4(TERMA_E) * K_outer_E  outside the fine box, with the short kernel
        inside it from the fine grid in place of the coarse: K_inner the short kernel and the long one within
        LONG_SPLIT_MM of its centre on the 2 mm grid, K_outer the long kernel beyond on a 4 mm grid (coarse4: the
        TERMA's 2 x 2 x 2 block sums; the kernel the mean over a block of the dose of TERMA spread evenly over the
        source block; the dose read between the blocks' centres)
Calibration: kappa per (collimator, ring) so that one beam gives 1 at the focus of the 80 mm water sphere (the
condition of the output factors); a shot is sum of_ring / sum(of) kappa D, with the ring output factors of the engine's
own beams (ownOutputFactors), or the published ones (Yuan 2016) when asked (setting pksOutputFactors).

The tables (bedmap/data/pks/, index.json with their SHA-256): per (collimator, ring) Psi and its effective attenuation
on (z, rho) for both grids, the change of Psi when the capsule's tilt lies in the beam's latitude plane (a sparse list
on the beam grid), and the voxel kernels.  They were computed from the sources, the collimator and EDKnrc kernels in
water; only the tables are part of BEDMAP.  The kernels are polyenergetic: a line's TERMA includes photons scattered
in the source capsule and the collimator (9-11 % of it below the line), so each line's kernel is the EDKnrc kernels of
0.25, 0.475, 0.70, 0.875 and 1.025 MeV and of the line(s) weighted by the TERMA shares of the photons at those
energies, per collimator (index.json 'spectrum'; from the phase spaces of the collimator's 5 beams; Physics.select).
The scatter beyond the head's surface: pksBoundary.py (BOUNDARY).

Where it runs (backend()): on an NVIDIA GPU through CuPy (cupy, cupyx) when there is one, else on any GPU through
WebGPU (bedmap/pksWgpu.py: wgpu, the same physics in compute shaders), else on the CPU (numpy, scipy; much slower).
The environment variable BEDMAP_PKS_BACKEND = cupy | wgpu | numpy asks for one of them (an error when it is not there).

ROI boxes (setRoiBoxes; none unless asked): boxes with their sides along the axes of the points' frame (the program's:
Leksell mm).  For a point inside a box, a beam's short-range dose comes from a grid of ROI_STEP (0.25 mm) in place of
the fine box's 0.5 mm: the beam's own grid about the box (the sphere around the box in the beam's frame plus the short
kernel's reach, its nodes on the fine box's and half-way between them), Psi from the radial tables (0.25 mm in the
radius; linear between the fine box's planes along the beam; the capsule tilt's part as the fine box has it, linear
between its nodes), the depth continued from the fine box's at the grid's source-side face, and the EDKnrc short
kernel on 0.25 mm voxels (data/pks/kernelsRoi.npz, named in roi.json; the same polyenergetic kernel as the 0.5 mm
one).  Everything else, and every point outside the boxes, as without them (the same bits); the focus (beamFocus, the
calibration, a shot's focus) never uses them.  roiVram: the GPU memory a box needs.
"""
import json
import hashlib
import os
import time
from types import SimpleNamespace

import numpy as np

from .files import readBytes, readJson

TABLES = os.path.join(os.path.dirname(os.path.abspath(__file__)), 'data', 'pks')
FINE_HALF, FINE_STEP = 20.0, 0.5            # mm
COARSE_STEP = 2.0                           # mm
COARSE_HALF = 208.0                         # mm: the beam grid's half width (the head within 206 mm of every focus)
MASK_STEP = 1.0                             # mm: the patient-frame density grid
HEAD_EXTENT = 1.6                           # a head of one radius R (sphere and cylinder): its box reaches HEAD_EXTENT R
SUB = 4                                     # sub-samples across each coarse voxel when laying Psi (narrow beams)
KERNEL_MIN_HALF = 176.0                     # mm: the long kernel cropped to max(this, the beam grid's half-width)
LONG_SPLIT_MM = 30.0                        # mm: the long kernel within this on the 2 mm grid, beyond it on the 4 mm one
KAPPA_METHOD = 'inner2mm-outer4mm-30'       # kappa.json holds kappas of this way of computing a beam (else recomputed)
PSI_RADIUS = 212.0                          # mm from the focus: Psi there and 0 beyond
PSI_GPU_BUDGET = 1.6e9                      # bytes of laid Psi kept on the GPU at least (psiLaid; least recently used out);
PSI_GPU_WORKING = 4.4e9                     # on a larger card the card's memory less this (one shot's other arrays, and room),
PSI_GPU_SHARE = 0.6                         # at most this share of the card
ROI_STEP = 0.25                             # mm: the short-range grid inside an ROI box (setRoiBoxes)
ROI = {'boxes': []}                         # the boxes: (low corner, high corner) in the frame of the points
BOUNDARY = {'on': True}                     # the change for the scatter beyond the head's surface (pksBoundary); off to compare
SKIN = {'on': True}                         # the skin correction (SKIN_FACTOR); off to compare
# The skin correction: the water kernels assume water beyond the head's surface, which near the skin moves dose outwards
# (too much in the outer 0.25 mm, too little below it).  Monte Carlo (Geant4, the same sources and collimators) over this
# engine in an 80 mm water sphere, a centred shot of 4, 8 and 16 mm alike within the Monte Carlo's noise: their mean per
# 0.25 mm of depth under the surface (along the radius from the head's centre), smoothed over three bins, relative to
# 5-10 mm; 1 from 3 mm on.  Tested on an oblique shot and on the head of VS-SEG-034 (TCIA;
# Monte Carlo there too): within 1-3 %.
SKIN_EDGES_MM = np.arange(0.0, 3.0001, 0.25)
SKIN_FACTOR = np.array([0.898, 1.003, 1.023, 1.033, 1.037, 1.034, 1.028, 1.022, 1.018, 1.019, 1.020, 1.012])
ELECTRONS = {'on': True}                    # the collimators' electrons (ELECTRON_FACTOR); off: photons alone
# The collimators' electrons (the phase space's electrons and positrons, ~0.15 % of its energy, ~0.6 MeV) give dose in
# the outer millimetres that PKS's photon beams do not: Monte Carlo with them over PKS (with its skin correction) for a
# 16 mm shot 40 mm off the centre of an 80 mm water sphere, per 0.25 mm of depth, smoothed over three bins, relative to
# 5-10 mm; 1 from 4 mm on.  Tested on the head of VS-SEG-034 (TCIA; Monte Carlo there too): within 3 % at
# every depth.
ELECTRON_EDGES_MM = np.arange(0.0, 4.0001, 0.25)
ELECTRON_FACTOR = np.array([1.158, 1.127, 1.106, 1.085, 1.073, 1.054, 1.048, 1.045, 1.045, 1.033, 1.026, 1.020, 1.025,
                            1.022, 1.013, 1.003])
TIMES = {}                                  # seconds per step, for profiling (pksWgpu.PROFILE); the program does not read it


BACKENDS = ('cupy', 'wgpu', 'numpy')
_BACKEND = {}


def _cupy():
    try:
        import cupy
        cupy.cuda.runtime.getDeviceCount()
        return cupy
    except Exception as e:  # noqa: BLE001  (no CuPy, no CUDA device)
        _BACKEND['whyNot cupy'] = f'{type(e).__name__}: {e}'
        return None


def _wgpu():
    from . import wgpuEngine
    if wgpuEngine.available():
        return True
    _BACKEND['whyNot wgpu'] = wgpuEngine.whyNot()
    return False


def backend():
    """'cupy' (an NVIDIA GPU through CUDA), 'wgpu' (any GPU through WebGPU, bedmap/pksWgpu.py) or 'numpy' (the CPU):
    the one asked for by BEDMAP_PKS_BACKEND or setBackend (an error when it is not there), else the first there is."""
    if 'name' not in _BACKEND:
        asked = _BACKEND.get('asked') or os.environ.get('BEDMAP_PKS_BACKEND', '').strip().lower()
        if asked and asked not in BACKENDS:
            raise ValueError(f'BEDMAP_PKS_BACKEND = {asked!r}: one of {", ".join(BACKENDS)}')
        if asked == 'cupy' and _cupy() is None:
            raise RuntimeError(f"PKS backend 'cupy' asked: {_BACKEND['whyNot cupy']}")
        if asked == 'wgpu' and not _wgpu():
            raise RuntimeError(f"PKS backend 'wgpu' asked: {_BACKEND['whyNot wgpu']}")
        _BACKEND['name'] = asked or ('cupy' if _cupy() is not None else 'wgpu' if _wgpu() else 'numpy')
    return _BACKEND['name']


def setBackend(name=None):
    """Ask for a backend ('cupy', 'wgpu', 'numpy'; None: BEDMAP_PKS_BACKEND or the first there is) and forget what was
    kept on the earlier one: the calibration, the densities (densityFor / Density anew) and the kept doses.  Psi laid
    on the beam grids stays (on the CPU, the same for every backend)."""
    global _PHYSICS
    if name is not None and name not in BACKENDS:
        raise ValueError(f'PKS backend {name!r}: one of {", ".join(BACKENDS)}')
    lay = _PHYSICS._lay if _PHYSICS is not None else None
    was = _BACKEND.get('name')
    _PHYSICS = None
    _KAPPA.clear(); _DENSITY.clear(); _MEMO.clear(); _REACH.clear(); EXTRA['points'] = None
    if was == 'cupy':                                      # its memory back to the GPU
        cp = _cupy()
        cp.fft.config.get_plan_cache().clear()
        cp.get_default_memory_pool().free_all_blocks()
    _BACKEND.clear()
    if name:
        _BACKEND['asked'] = name
    name = backend()
    if lay is not None:
        physics()._lay = lay
    return name


def setRoiBoxes(boxes=()):
    """The ROI boxes: [(low corner, high corner), ...] in the frame of the points given to shotDose / beamDose (mm; the
    program's: Leksell), sides along that frame's axes; () for none.  The kept doses of the earlier boxes are dropped."""
    out = []
    for lo, hi in boxes or ():
        lo, hi = np.asarray(lo, float).reshape(3), np.asarray(hi, float).reshape(3)
        if not (np.all(np.isfinite(lo)) and np.all(np.isfinite(hi)) and np.all(hi > lo)):
            raise ValueError(f'ROI box {lo.tolist()} .. {hi.tolist()}: the high corner must lie beyond the low one')
        out.append((lo, hi))
    if out:
        physics().roiKernel(physics().wb.LINES[0][0])     # the tables are there (an error now, not in the run)
    ROI['boxes'] = out
    _MEMO.clear()
    return out


def roiFlags(pts):
    """Per point the number of the first ROI box that holds it (1, 2, ...; 0: none), float32 (n,)."""
    pts = np.asarray(pts, float)
    flag = np.zeros(len(pts), np.float32)
    for k in range(len(ROI['boxes']) - 1, -1, -1):
        lo, hi = ROI['boxes'][k]
        flag[np.all((pts >= lo) & (pts <= hi), axis=1)] = k + 1
    return flag


def roiShape(size):
    """The 0.25 mm grid of a box with sides `size` (mm), the same for every beam: (nz, ny, nx) nodes and the padded
    (Nz, Ny, Nx) of its convolution.  Along the beam the sphere around the box plus the short kernel's reach (and one
    fine step, the grid starting on a fine node); across it the same, at most the fine box's width."""
    from scipy.fft import next_fast_len
    wb = physics().wb
    R = 0.5 * float(np.linalg.norm(np.asarray(size, float)))
    H = np.ceil((R + wb.CUT) / FINE_STEP) * FINE_STEP + FINE_STEP
    HL = min(H, FINE_HALF + wb.CUT)
    n = (int(round(2 * H / ROI_STEP)) + 1,) + (int(round(2 * HL / ROI_STEP)) + 1,) * 2
    half = int(round(wb.CUT / ROI_STEP))
    return n, tuple(next_fast_len(k + half, real=True) for k in n)


def roiWindow(box, iso, u, e2, e1, h):
    """The first node (z, y, x; mm in the beam's frame) of a box's 0.25 mm grid for one beam, or None when no point of
    the box can lie in that beam's fine box (the beam then leaves the box's points as they are)."""
    wb = physics().wb
    lo, hi = box
    R = 0.5 * float(np.linalg.norm(hi - lo))
    qc = np.array([u, e2, e1]) @ (0.5 * (lo + hi) - np.asarray(iso, float))
    if abs(qc[1]) - R > FINE_HALF or abs(qc[2]) - R > FINE_HALF or abs(qc[0]) - R > h:
        return None
    n, _ = roiShape(hi - lo)
    H = 0.5 * (n[0] - 1) * ROI_STEP; HL = 0.5 * (n[1] - 1) * ROI_STEP
    snap = lambda v: np.round(v / FINE_STEP) * FINE_STEP
    lim = FINE_HALF + wb.CUT - HL
    return (float(snap(qc[0]) - H), float(np.clip(snap(qc[1]), -lim, lim) - HL), float(np.clip(snap(qc[2]), -lim, lim) - HL))


ROI_VRAM = {'cupy': (37.0, 27.0), 'wgpu': (0.0, 24.0)}    # bytes per grid node and per padded node of a box's grid


def roiVram(size, name=None, tilt=True):
    """The GPU memory (bytes) the 0.25 mm grid of one box with sides `size` (mm) adds on backend `name` (the one in
    use): a x nodes + b x padded nodes (roiShape, ROI_VRAM), and with `tilt` 8 bytes per node of the fine box's whole
    grid (83 MB): the capsule tilt's part of Psi, which only shots with 8 or 16 mm sectors load.
      wgpu: b = 24, exactly the buffers made: the two complex grids of the convolution (2 x 8 bytes per padded node)
        and the transforms of the two lines' kernels (8); nothing per node.
      CuPy: a = 37, b = 27, fitted to the memory pool's growth while one beam's box is computed (three box sizes,
        within 11 %): the density, the depth, Psi, mu and the TERMA on the grid, the padded TERMA, the transforms and
        their sum, the kernels' transforms, the result and cuFFT's work space on the padded grid.  Part of it is
        memory the beam held before and has let go, so less than this is added to what PKS uses without boxes.
    Several boxes share these arrays: the largest box counts.  0 on the CPU."""
    name = name or backend()
    if name not in ROI_VRAM:
        return 0
    n, N = roiShape(size)
    a, b = ROI_VRAM[name]
    ph = physics()
    fine = 8.0 * len(ph.axfZ) * len(ph.axf) ** 2 if tilt else 0.0
    return int(a * np.prod(n, dtype=float) + b * np.prod(N, dtype=float) + fine)


def freeVram():
    """The free memory (bytes) of the GPU PKS runs on, or None where it cannot be read.  CuPy: the device's free
    memory and the free blocks of CuPy's own pool.  wgpu: WebGPU has no such figure; for an NVIDIA card nvidia-smi's
    (the first card's), else None.  None on the CPU."""
    name = backend()
    try:
        if name == 'cupy':
            cp = _cupy()
            return int(cp.cuda.Device().mem_info[0] + cp.get_default_memory_pool().free_bytes())
        if name == 'wgpu':
            import subprocess
            from . import wgpuEngine
            if 'nvidia' not in str(wgpuEngine.engine().adapter.info.get('vendor', '')).lower():
                return None
            out = subprocess.run(['nvidia-smi', '--query-gpu=memory.free', '--format=csv,noheader,nounits'],
                                 capture_output=True, text=True, timeout=10).stdout.split()
            return int(out[0]) * 2 ** 20
    except Exception:  # noqa: BLE001  (no nvidia-smi, an odd answer: not known)
        return None
    return None


def _xp():
    """cupy on the CuPy backend; numpy on the others (wgpu keeps the tables on the CPU and sends what a beam needs)."""
    return _cupy() if backend() == 'cupy' else np


def _ndi():
    """cupyx.scipy.ndimage on the GPU, scipy.ndimage on the CPU."""
    if physics().xp is np:
        import scipy.ndimage
        return scipy.ndimage
    import cupyx.scipy.ndimage
    return cupyx.scipy.ndimage


def deviceName():
    """'GPU: <card> (CUDA, CuPy)', 'GPU: <card> (<Vulkan / Metal / D3D12>, WebGPU, wgpu)' or 'CPU (numpy, scipy)':
    where PKS runs, for the log."""
    if backend() == 'wgpu':
        from . import wgpuEngine
        info = wgpuEngine.engine().adapter.info
        return f"GPU: {info.get('device', '?')} ({info.get('backend_type', '?')}, WebGPU, wgpu)"
    xp = physics().xp
    if xp is np:
        return 'CPU (numpy, scipy)'
    props = xp.cuda.runtime.getDeviceProperties(xp.cuda.Device().id)
    name = props['name'].decode() if isinstance(props['name'], bytes) else props['name']
    return f'GPU: {name} (CUDA, CuPy)'


def releaseGpu():
    """Let go of what PKS keeps on the GPU (laid Psi, kernels and their transforms, the tilt) and return CuPy's pool to
    the card: another engine in the same process (the next profile of a plan) then has the whole card."""
    p = _PHYSICS
    if p is not None:
        p._psiGpu.clear(); p._wfft.clear(); p._onGpu.clear()
        for k in [k for k, v in p._kfft.items() if not isinstance(v, (tuple, dict, np.ndarray))]:
            del p._kfft[k]                         # the GPU kernels (coarseK, flip); the CPU tables stay
    try:
        import cupy
        cupy.get_default_memory_pool().free_all_blocks()
        cupy.get_default_pinned_memory_pool().free_all_blocks()
    except Exception:  # noqa: BLE001  (no CuPy: nothing held)
        pass


_BUDGET = {}


def psiBudget(xp):
    """Bytes of laid Psi kept on the GPU: the card's memory less PSI_GPU_WORKING, at least PSI_GPU_BUDGET, at most
    PSI_GPU_SHARE of the card (CuPy; PSI_GPU_BUDGET when the card's size is not known)."""
    if 'b' not in _BUDGET:
        total = None
        if xp is not np:
            try:
                total = float(xp.cuda.runtime.memGetInfo()[1])
            except Exception:  # noqa: BLE001  (not a CUDA device: the floor)
                total = None
        _BUDGET['b'] = PSI_GPU_BUDGET if total is None else max(PSI_GPU_BUDGET, min(total - PSI_GPU_WORKING, PSI_GPU_SHARE * total))
    return _BUDGET['b']


def _host(a):
    return a.get() if hasattr(a, 'get') else np.asarray(a)


_PINNED = {'on': True}


def _pinned(a):
    """a in page-locked CPU memory (CuPy), so its uploads run at the bus's speed (pageable: ~1.6 GB/s measured); the
    same values.  When the memory cannot be locked: a once, with a warning (only slower)."""
    if _PINNED['on']:
        import cupyx
        try:
            p = cupyx.empty_pinned(a.shape, a.dtype)
            p[...] = a
            return p
        except Exception as e:  # noqa: BLE001  (CUDA's allocation error)
            import warnings
            _PINNED['on'] = False
            warnings.warn(f'PKS: page-locked memory for the laid Psi not available ({type(e).__name__}); uploads run '
                          'from ordinary memory (the same doses, slower)')
    return a


def _tick(name, t0):
    TIMES[name] = TIMES.get(name, 0.0) + time.perf_counter() - t0


def _laid(xp, T2, rho, ax, sub=1):
    """TERMA on (z, rho) laid on the 3-D grid (z, y, x) of axis `ax` about the beam axis, linear in the radius; sub > 1:
    each voxel the mean over sub x sub points of its cross-section (a coarse grid keeps the beam's TERMA)."""
    step = ax[1] - ax[0]
    out = None
    offs = ((np.arange(sub) + 0.5) / sub - 0.5) * step if sub > 1 else [0.0]
    for dy in offs:
        for dx in offs:
            X, Y = np.meshgrid(ax + dx, ax + dy, indexing='xy')
            r = xp.asarray(np.hypot(X, Y))
            idx = r / (rho[1] - rho[0]); i0 = xp.floor(idx).astype(int); f = idx - i0
            i0 = xp.minimum(i0, len(rho) - 2)
            part = T2[:, i0] * (1 - f) + T2[:, i0 + 1] * f
            out = part if out is None else out + part
    return out / (len(offs) ** 2)


def _laidCpu(T2, rho, ax, sub=1):
    """_laid on the CPU (float64): the same sum as one sparse matrix (voxel of the cross-section <- radius knots)
    times the table, instead of sub x sub gathers of the whole grid."""
    import scipy.sparse
    step = ax[1] - ax[0]
    offs = ((np.arange(sub) + 0.5) / sub - 0.5) * step if sub > 1 else [0.0]
    n = len(ax) * len(ax)
    rows, cols, vals = [], [], []
    for dy in offs:
        for dx in offs:
            X, Y = np.meshgrid(ax + dx, ax + dy, indexing='xy')
            idx = np.hypot(X, Y).ravel() / (rho[1] - rho[0]); i0 = np.floor(idx).astype(int); f = idx - i0
            i0 = np.minimum(i0, len(rho) - 2)
            rows += [np.arange(n), np.arange(n)]; cols += [i0, i0 + 1]; vals += [1 - f, f]
    W = scipy.sparse.csr_matrix((np.concatenate(vals), (np.concatenate(rows), np.concatenate(cols))), shape=(n, len(rho)))
    out = (W @ np.asarray(T2, np.float64).T).T / (len(offs) ** 2)
    return out.reshape(len(T2), len(ax), len(ax))


class Physics:
    """The tables, read once: the beam grids, Psi laid on them per (collimator, ring), the kernels and their FFTs."""

    def __init__(self, folder=TABLES):
        self.folder = folder
        index = readJson(os.path.join(folder, 'index.json'))
        for k, v in (('coarseStep', COARSE_STEP), ('coarseHalf', COARSE_HALF), ('fineStep', FINE_STEP),
                     ('fineHalf', FINE_HALF), ('sub', SUB), ('psiRadius', PSI_RADIUS)):
            if abs(float(index[k]) - v) > 1e-12:
                raise ValueError(f'PKS tables made for {k} = {index[k]}, this module has {v}')
        self.index = index
        self.wb = SimpleNamespace(LINES=tuple((float(E), float(s)) for E, s in index['lines']), CUT=float(index['cut']),
                                  COARSE_RHO=float(index['coarseRho']))
        self.xp = _xp()
        self.axc = np.arange(-COARSE_HALF, COARSE_HALF + 1e-9, COARSE_STEP)
        fh = FINE_HALF + self.wb.CUT
        self.axfZ = np.arange(-COARSE_HALF, COARSE_HALF + 1e-9, FINE_STEP)
        self.axf = np.arange(-fh, fh + 1e-9, FINE_STEP)
        nb = int(round((FINE_HALF + self.wb.CUT) / COARSE_STEP)) + 1
        self.axb = COARSE_STEP * np.arange(-nb, nb + 1)
        self._lay, self._kfft, self._onGpu, self._wfft, self._psiGpu = {}, {}, {}, {}, {}
        from . import geometry
        with np.load(self._file('kernels')) as z:             # per collimator: each line's kernel over its beams' photons
            self.KsC = {c: {g: {E: z[f'short_{g}_c{c}_{E:.4f}'] for E, _ in self.wb.LINES} for g in ('coarse', 'fine')}
                        for c in geometry.COLLIMATORS}
            self.KlC = {c: {E: z[f'long_coarse_c{c}_{E:.4f}'] for E, _ in self.wb.LINES} for c in geometry.COLLIMATORS}
        self.select(geometry.COLLIMATORS[0])

    def select(self, c):
        """The kernels of collimator c's beams as Ks, Kl (every kernel cache keyed by it)."""
        self._kc, self.Ks, self.Kl = c, self.KsC[c], self.KlC[c]

    def _file(self, key):
        f = self.index['files'][key]
        path = os.path.join(self.folder, f['name'])
        digest = hashlib.sha256(readBytes(path)).hexdigest()
        if digest != f['sha256']:
            raise ValueError(f'{path}: SHA-256 {digest[:12]}..., the index has {f["sha256"][:12]}...')
        return path

    def psiLaid(self, c, ring, grid):
        """{E: Psi laid on the beam grid 'coarse' / 'fine' (z, y, x)} on the GPU; kept on the CPU per (collimator,
        ring), on the GPU the most recently used up to PSI_GPU_BUDGET."""
        key = (c, ring, grid, True)
        if key not in self._lay:
            wb = self.wb
            axZ, axL = (self.axc, self.axc) if grid == 'coarse' else (self.axfZ, self.axf)
            with np.load(self._file(f'{c}_{ring}')) as z:
                rho = z[f'{grid}_rho']
                P = {E: z[f'{grid}_psi_{E:.4f}'] for E, _ in wb.LINES}
                M = {E: z[f'{grid}_mu_{E:.4f}'] for E, _ in wb.LINES}
                orient = ({E: (z[f'{grid}_orientIdx_{E:.4f}'], z[f'{grid}_orientVal_{E:.4f}']) for E, _ in wb.LINES}
                          if f'{grid}_orientIdx_{wb.LINES[0][0]:.4f}' in z.files else None)
            if grid == 'coarse':
                laid = (lambda T: _laidCpu(T, rho, axL, sub=SUB)) if self.xp is np else (lambda T: _host(_laid(self.xp, self.xp.asarray(T), rho, axL, sub=SUB)))
                lay = {E: np.asarray(laid(P[E]), np.float32) for E, _ in wb.LINES}
                lay.update({('mu', E): np.asarray(laid(M[E]), np.float32) for E, _ in wb.LINES})
            else:
                lay = {E: _layAcross(P[E], rho, axL) for E, _ in wb.LINES}
                lay.update({('mu', E): _layAcross(M[E], rho, axL) for E, _ in wb.LINES})
            if orient is not None:                          # the capsule tilt in the latitude plane
                shape = (len(axZ), len(axL), len(axL))
                for E, _ in wb.LINES:
                    dl = np.zeros(int(np.prod(shape)), np.float32)
                    dl[orient[E][0]] = orient[E][1]
                    lay[E] = (lay[E] + dl.reshape(shape)).astype(np.float32)
            if self.xp is not np:                           # pinned: uploaded several times a plan, at the bus's speed
                lay = {E: _pinned(v) for E, v in lay.items()}
            self._lay[key] = lay
        if self.xp is np:
            return self._lay[key]
        got = self._psiGpu.get(key)                        # kept on the GPU up to PSI_GPU_BUDGET (least recently used out)
        if got is None:
            got = {E: self.xp.asarray(v) for E, v in self._lay[key].items()}
            self._psiGpu[key] = got
            while len(self._psiGpu) > 1 and sum(a.nbytes for d in self._psiGpu.values() for a in d.values()) > psiBudget(self.xp):
                self._psiGpu.pop(next(iter(self._psiGpu)))
        else:
            self._psiGpu[key] = self._psiGpu.pop(key)       # most recently used last
        return got

    def roiKernel(self, E):
        """The short kernel of line E on voxels of ROI_STEP (kernelsRoi.npz, its checksum in roi.json), float32."""
        if 'roi' not in self._kfft:
            meta = readJson(os.path.join(self.folder, 'roi.json'))
            if abs(float(meta['roiStep']) - ROI_STEP) > 1e-12 or abs(float(meta['cut']) - self.wb.CUT) > 1e-12:
                raise ValueError(f"PKS ROI tables made for step {meta['roiStep']}, cut {meta['cut']}")
            f = meta['files']['kernels']
            path = os.path.join(self.folder, f['name'])
            digest = hashlib.sha256(readBytes(path)).hexdigest()
            if digest != f['sha256']:
                raise ValueError(f'{path}: SHA-256 {digest[:12]}..., roi.json has {f["sha256"][:12]}...')
            with np.load(path) as z:
                self._kfft['roi'] = {(c, e): z[f'short_roi_c{c}_{e:.4f}'] for c in self.KsC for e, _ in self.wb.LINES}
        return self._kfft['roi'][(self._kc, E)]

    def radial(self, c, ring):
        """The fine grid's radial tables of (collimator, ring), on the CPU: rho, {E: Psi(z, rho)}, {E: mu(z, rho)} on
        the fine box's planes, and the capsule tilt's part of Psi on the fine box's nodes ({E: (indices, values)} or
        None); the last two (collimator, ring) kept."""
        key = ('radial', c, ring)
        if key not in self._kfft:
            for old in [k for k in self._kfft if isinstance(k, tuple) and k[0] == 'radial'][:-1]:
                del self._kfft[old]
            wb = self.wb
            with np.load(self._file(f'{c}_{ring}')) as z:
                orient = ({E: (z[f'fine_orientIdx_{E:.4f}'], z[f'fine_orientVal_{E:.4f}']) for E, _ in wb.LINES}
                          if f'fine_orientIdx_{wb.LINES[0][0]:.4f}' in z.files else None)
                self._kfft[key] = (z['fine_rho'], {E: z[f'fine_psi_{E:.4f}'] for E, _ in wb.LINES},
                                   {E: z[f'fine_mu_{E:.4f}'] for E, _ in wb.LINES}, orient)
        return self._kfft[key]

    def roiTilt(self, c, ring):
        """{E: the capsule tilt's part of Psi on the fine box's nodes (z, y, x), float32 on the GPU}, or None for a
        (collimator, ring) without it; one (collimator, ring) kept."""
        orient = self.radial(c, ring)[3]
        if orient is None:
            return None
        held = self._onGpu.get('tilt')
        if held is None or held[0] != (c, ring):
            self._onGpu.pop('tilt', None)
            shape = (len(self.axfZ), len(self.axf), len(self.axf))
            out = {}
            for E, (idx, val) in orient.items():
                d = np.zeros(int(np.prod(shape)), np.float32)
                d[idx] = val
                out[E] = self.xp.asarray(d.reshape(shape))
            self._onGpu['tilt'] = held = ((c, ring), out)
        return held[1]

    def roiPlanes(self, c, ring, z0, nz):
        """Psi and mu of both lines on the radius, at the nz planes of a 0.25 mm grid from z0 (mm; linear between the
        fine box's planes, zero beyond them): float32 (4, nz, nrho) in the order Psi1, mu1, Psi2, mu2; and rho."""
        rho, P, M, _ = self.radial(c, ring)
        fz = (z0 + ROI_STEP * np.arange(nz) - self.axfZ[0]) / FINE_STEP
        ok = (fz >= 0) & (fz <= len(self.axfZ) - 1)
        k = np.clip(np.floor(fz).astype(int), 0, len(self.axfZ) - 2)
        w = np.where(ok, fz - k, 0.0)[:, None]
        rows = [np.where(ok[:, None], (1 - w) * T[E][k] + w * T[E][k + 1], 0.0) for E, _ in self.wb.LINES for T in (P, M)]
        return np.asarray(rows, np.float32), rho

    def wrappedFft(self, key, K, shape):
        """rfftn of kernel K (odd sizes, centre at K.shape // 2) laid circularly for a grid of `shape`: offset d at
        index d mod N, N >= shape + K.shape // 2 per axis (next fast length), so that the circular convolution of a
        grid of `shape` equals the linear one within the kernel's reach.  Cached by (key, N); a few kept."""
        from scipy.fft import next_fast_len
        xp = self.xp
        N = tuple(next_fast_len(a + k // 2, real=True) for a, k in zip(shape, K.shape))
        full = (self._kc, key, N)
        if full not in self._wfft:
            while len(self._wfft) >= WFFT_KEPT + 2 * len(ROI['boxes']):
                self._wfft.pop(next(iter(self._wfft)))
            W = xp.zeros(N, dtype=xp.float32)
            Kg = xp.asarray(K, dtype=xp.float32)
            W[:K.shape[0], :K.shape[1], :K.shape[2]] = Kg
            W = xp.roll(W, tuple(-(k // 2) for k in K.shape), axis=(0, 1, 2))
            self._wfft[full] = xp.fft.rfftn(W)
        return self._wfft[full], N

    def innerKernel(self, E):
        """The 2 mm kernel of line E (float32, host): the short one and the long one within LONG_SPLIT_MM of the
        centre, cropped to the long one's reach there."""
        key = ('innerK', self._kc, E)
        if key not in self._kfft:
            m = int(np.ceil(LONG_SPLIT_MM / COARSE_STEP)) + 1
            Kl = np.asarray(cropCentre(self.Kl[E], m), np.float64)
            K = np.where(_radiusGrid(Kl.shape[0]) < LONG_SPLIT_MM, Kl, 0.0)
            Ks = np.asarray(self.Ks['coarse'][E], np.float64)
            o = (K.shape[0] - Ks.shape[0]) // 2
            K[o:o + Ks.shape[0], o:o + Ks.shape[1], o:o + Ks.shape[2]] += Ks
            self._kfft[key] = K.astype(np.float32)
        return self._kfft[key]

    def outerKernel4(self, E, half=COARSE_HALF):
        """The long kernel of line E beyond LONG_SPLIT_MM (cropped to +-half) on 4 mm blocks (float32, host): the mean
        over a block of the dose of TERMA spread evenly over the source block, K4[d] = sum_s w(s) K2[2 d + s] / 64
        with w = (1, 2, 1) along each axis; the centre on a block's centre."""
        key = ('outerK4', self._kc, E, float(half))
        if key not in self._kfft:
            K = np.asarray(cropCentre(self.Kl[E], int(round(half / COARSE_STEP))), np.float64)
            K = np.where(_radiusGrid(K.shape[0]) < LONG_SPLIT_MM, 0.0, K)
            from scipy.ndimage import convolve1d
            for a in range(3):
                K = convolve1d(K, [1.0, 2.0, 1.0], axis=a, mode='constant')
            c = (K.shape[0] - 1) // 2
            idx = np.r_[np.arange(c, -1, -2)[::-1], np.arange(c + 2, K.shape[0], 2)]
            self._kfft[key] = (K[np.ix_(idx, idx, idx)] / 64.0).astype(np.float32)
        return self._kfft[key]


_PHYSICS = None


def physics():
    """The tables, read once."""
    global _PHYSICS
    if _PHYSICS is None:
        _PHYSICS = Physics()
    return _PHYSICS


def latFrame(u, zAxis=(0.0, 0.0, 1.0)):
    """(e1, e2) across u: e1 the direction of increasing latitude (the machine's -z, zAxis after the gamma / frame
    rotation, made perpendicular to u), as Geant4's beam frame x; e2 = u x e1."""
    from .profiles import latitudeAxis                     # the ray engine's (one definition)
    u = np.asarray(u, float)
    e1 = latitudeAxis(u, zAxis)
    return e1, np.cross(u, e1)


def beamFrame(u, zAxis=None):
    """The beam grid's (e1, e2): latFrame (the tables hold the capsule's tilt in the latitude plane)."""
    return latFrame(u, (0.0, 0.0, 1.0) if zAxis is None else zAxis)


class Density:
    """The patient's relative density on a patient-frame grid (on the GPU): water mode = 1 inside the head."""

    def __init__(self, values, origin, step):
        ph = physics()
        self.xp = ph.xp
        self.values = self.xp.asarray(values, dtype=self.xp.float32)
        self.origin, self.step = np.asarray(origin, float), float(step)
        v = np.asarray(values)
        idx = np.argwhere(v[::2, ::2, ::2] > 0.01) * 2              # where there is matter (every 2nd voxel)
        self.matter = self.origin + idx * self.step

    def reach(self, iso):
        """The farthest matter from `iso` (mm)."""
        return float(np.sqrt(((self.matter - np.asarray(iso, float)) ** 2).sum(axis=1).max())) if len(self.matter) else 0.0

    @classmethod
    def water(cls, head, step=MASK_STEP, margin=4.0):
        """Water inside `head` (a surface with .inside and .centre): the head's box from its radii."""
        c = np.asarray(head.centre, float)
        if hasattr(head, 'r'):                               # a radial surface: its largest radius (the flat bottom too)
            rmax = float(np.max(head.r))
        else:                                                # one radius R: HEAD_EXTENT R, and down to the flat bottom
            from .skull import BOTTOM_Z
            rmax = max(HEAD_EXTENT * float(getattr(head, 'R', 100.0)), BOTTOM_Z - float(c[2]))
        lo = c - rmax - margin; n = int(np.ceil(2 * (rmax + margin) / step)) + 1
        ax = [lo[k] + step * np.arange(n) for k in range(3)]
        out = np.zeros((n, n, n), np.float32)
        for i in range(n):                                   # slab by slab (memory)
            X, Y = np.meshgrid(ax[1], ax[2], indexing='ij')
            P = np.column_stack([np.full(X.size, ax[0][i]), X.ravel(), Y.ravel()])
            out[i] = head.inside(P).reshape(X.shape)
        d = cls(out, lo, step)
        d.head = head                                        # its surface: the skin correction's depth (skinFactor)
        return d

    def sampleGrid(self, iso, u, e1, e2, axZ, axY, axX, host=False):
        """Trilinear on a beam grid (z along u, y along e2, x along e1; regular axes), 0 outside: one affine map.
        host: on the CPU (scipy) whatever the backend, for a result that does not depend on it (pksBoundary)."""
        if host:
            from scipy.ndimage import affine_transform
            xp = np
            if getattr(self, '_hostValues', None) is None:   # the head's density on the CPU, copied once
                self._hostValues = np.asarray(_host(self.values))
            values = self._hostValues
        else:
            affine_transform = _ndi().affine_transform
            xp = self.xp
            values = self.values
        st = [axZ[1] - axZ[0], axY[1] - axY[0], axX[1] - axX[0]]
        M = np.column_stack([np.asarray(u, float) * st[0], np.asarray(e2, float) * st[1], np.asarray(e1, float) * st[2]]) / self.step
        off = (np.asarray(iso, float) - self.origin + np.asarray(u) * axZ[0] + np.asarray(e2) * axY[0] + np.asarray(e1) * axX[0]) / self.step
        # the offset as host numbers of float32's values (the same numbers the device array gave, without a
        # device-to-host read per element in cupyx's argument check)
        offset = tuple(float(x) for x in np.asarray(off, np.float32)) if xp is not np else np.asarray(off, np.float32)
        return affine_transform(values, xp.asarray(M, dtype=xp.float32), offset=offset,
                                output_shape=(len(axZ), len(axY), len(axX)), order=1, mode='constant', cval=0.0)



def beamFocus(c, ring, dens, iso, u, zAxis=None):
    """One beam's dose (uncalibrated) at the focus alone: the focus is a node of every beam grid (their centres), so the
    convolutions there are sums over the grids (no FFT); the same quantity as beamDose at the focus.  On wgpu: the
    convolution read at the focus."""
    if backend() == 'wgpu':
        from . import pksWgpu
        return pksWgpu.beamFocus(c, ring, dens, iso, u, zAxis)
    ph = physics(); wb, xp = ph.wb, ph.xp
    ph.select(c)
    e1, e2 = beamFrame(u, zAxis)
    axc, axf, axfZ, axb = ph.axc, ph.axf, ph.axfZ, ph.axb
    dc = dens.sampleGrid(iso, u, e1, e2, axc, axc, axc)
    depthC = _depthAbove(xp, dc, COARSE_STEP)
    df = dens.sampleGrid(iso, u, e1, e2, axfZ, axf, axf)
    depthF = _depthAbove(xp, df, FINE_STEP)
    nb = len(axb); i0 = int(round((axb[0] - axc[0]) / COARSE_STEP))
    Lc, Lf = ph.psiLaid(c, ring, 'coarse'), ph.psiLaid(c, ring, 'fine')
    cz, cb = (len(axc) - 1) // 2, (nb - 1) // 2
    fz, fl = (len(axfZ) - 1) // 2, (len(axf) - 1) // 2
    total = 0.0
    for E, _ in wb.LINES:
        Tc = Lc[E] * dc * xp.exp(-Lc[('mu', E)] * depthC)
        Ki = xp.asarray(ph.innerKernel(E))[::-1, ::-1, ::-1]
        hi = Ki.shape[0] // 2
        inner = float((Tc[cz - hi:cz + hi + 1, cz - hi:cz + hi + 1, cz - hi:cz + hi + 1] * Ki).sum())
        # the 4 mm part at the focus: between the centres of the blocks about it (the focus at 2 mm index cz, even)
        T4 = _blocks(xp, Tc)
        Kf = xp.asarray(np.pad(ph.outerKernel4(E, COARSE_HALF), 2))[::-1, ::-1, ::-1]   # D4[I] = sum_J T4[J] K4[I - J]
        S = Kf.shape[0]; c4 = S // 2; g = T4.shape[0]
        f4 = (cz - 0.5) / 2.0; b0 = int(np.floor(f4)); fr = f4 - b0
        outer = 0.0
        for a in (0, 1):
            for b in (0, 1):
                for d in (0, 1):
                    s0 = [S - 1 - c4 - (b0 + x) for x in (a, b, d)]
                    win = Kf[s0[0]:s0[0] + g, s0[1]:s0[1] + g, s0[2]:s0[2] + g]
                    wgt = (fr if a else 1 - fr) * (fr if b else 1 - fr) * (fr if d else 1 - fr)
                    outer += wgt * float((T4 * win).sum())
        Ks = xp.asarray(ph.Ks['coarse'][E], dtype=xp.float32)[::-1, ::-1, ::-1]
        h = Ks.shape[0] // 2
        Tb = Tc[:, i0:i0 + nb, i0:i0 + nb]
        Tf = Lf[E] * df * xp.exp(-Lf[('mu', E)] * depthF)
        Kf = xp.asarray(ph.Ks['fine'][E], dtype=xp.float32)[::-1, ::-1, ::-1]
        g = Kf.shape[0] // 2
        total += inner + outer - float((Tb[cz - h:cz + h + 1, cb - h:cb + h + 1, cb - h:cb + h + 1] * Ks).sum())             + float((Tf[fz - g:fz + g + 1, fl - g:fl + g + 1, fl - g:fl + g + 1] * Kf).sum())
    return total


CROP_STEP = 16.0                            # mm: the cropped half-width rounded up to this (few kernel FFT shapes)
FINE_CROP_PLANES = 64                       # the fine box's planes along the beam: a multiple of this (32 mm)
WFFT_KEPT = 24                              # kernel transforms kept on the GPU: four kinds, two lines, three collimators
_REACH = {}


def _reach(dens, iso):
    """The farthest matter from `iso` (mm), kept per (density, iso)."""
    key = (id(dens), dens.values.shape, np.asarray(iso, float).tobytes())
    if key not in _REACH:
        if len(_REACH) > 64:
            _REACH.clear()
        _REACH[key] = dens.reach(iso)
    return _REACH[key]


def _twice(xp, A):
    """A on a grid of half its step (linear between the nodes), along every axis: 2 n - 1 nodes."""
    for axis in range(3):
        A = xp.moveaxis(A, axis, 0)
        B = xp.empty((2 * A.shape[0] - 1,) + A.shape[1:], dtype=A.dtype)
        B[0::2] = A
        B[1::2] = 0.5 * (A[:-1] + A[1:])
        A = xp.moveaxis(B, 0, axis)
    return A


def _roiDose(c, ring, dens, iso, u, e1, e2, first, n, depthF, azf, at):
    """The short-range dose of one beam on a box's 0.25 mm grid (first node `first`, n nodes; roiWindow, roiShape) read
    at the grid positions `at` (3, m): the density on the grid, the depth from the fine box's at the grid's
    source-side face on, Psi and mu from the radial tables (roiPlanes) with the capsule tilt's part, the TERMA of
    both lines, their transforms times the 0.25 mm short kernel's, one inverse."""
    map_coordinates = _ndi().map_coordinates
    ph = physics(); wb, xp = ph.wb, ph.xp
    axes = [first[k] + ROI_STEP * np.arange(n[k]) for k in range(3)]
    dr = dens.sampleGrid(iso, u, e1, e2, *axes)
    kt = int(round((axes[0][-1] - azf[0]) / FINE_STEP))                 # the fine plane of the grid's source-side face
    depth = xp.cumsum(dr[::-1], axis=0)[::-1]
    depth -= 0.5 * dr; depth -= 0.5 * dr[-1][None]
    depth *= np.float32(ROI_STEP)
    if 0 <= kt < len(azf):                                             # beyond the fine box: nothing above
        Y, X = np.meshgrid((axes[1] - ph.axf[0]) / FINE_STEP, (axes[2] - ph.axf[0]) / FINE_STEP, indexing='ij')
        depth += map_coordinates(depthF[kt], xp.asarray(np.stack([Y, X]), dtype=xp.float32), order=1, mode='nearest')[None]
    planes, rho = ph.roiPlanes(c, ring, first[0], n[0])
    Y, X = np.meshgrid(axes[1], axes[2], indexing='ij')
    r = np.hypot(Y, X)
    i = np.clip((r / (rho[1] - rho[0])).astype(int), 0, len(rho) - 2)
    f = xp.asarray((r - rho[i]) / (rho[1] - rho[0]), dtype=xp.float32)[None]
    i = xp.asarray(i)
    planes = xp.asarray(planes)
    orient = ph.roiTilt(c, ring)
    S = None
    for k, (E, _) in enumerate(wb.LINES):
        T = planes[2 * k + 1][:, i] * (1 - f) + planes[2 * k + 1][:, i + 1] * f      # mu
        T *= depth; xp.negative(T, out=T); xp.exp(T, out=T)
        T *= dr
        psi = planes[2 * k][:, i] * (1 - f) + planes[2 * k][:, i + 1] * f
        if orient is not None:                                         # the tilt's part: the fine box's, linear between
            k0 = [int(round((first[0] - ph.axfZ[0]) / FINE_STEP)), int(round((first[1] - ph.axf[0]) / FINE_STEP)),
                  int(round((first[2] - ph.axf[0]) / FINE_STEP))]
            m = [(n[a] + 1) // 2 for a in range(3)]
            lo, hi = max(k0[0], 0), min(k0[0] + m[0], orient[E].shape[0])
            block = xp.zeros(m, dtype=xp.float32)
            if hi > lo:
                block[lo - k0[0]:hi - k0[0]] = orient[E][lo:hi, k0[1]:k0[1] + m[1], k0[2]:k0[2] + m[2]]
            psi += _twice(xp, block)
        T *= psi
        del psi
        K, N = ph.wrappedFft(('roi', E), ph.roiKernel(E), T.shape)
        part = xp.fft.rfftn(T, N)
        del T
        part *= K
        S = part if S is None else S + part
        del part
    D = xp.fft.irfftn(S, N)[:n[0], :n[1], :n[2]]
    return map_coordinates(D, at, order=1, mode='nearest')


_TERMA = {}


_WALK = {'back': False}                     # shotDose: the direction its next shot walks the (collimator, ring) groups
_DEPTH = {}
_DEPTH_CUDA = r"""
extern "C" __global__ void pksDepthAbove(const float* d, float* out, const int nz, const long long nyx, const float step) {
    long long i = (long long)blockIdx.x * blockDim.x + threadIdx.x;
    if (i >= nyx) return;
    float cum = 0.0f;
    for (int z = nz - 1; z >= 0; --z) {
        float v = d[(long long)z * nyx + i];
        cum = cum + v;
        out[(long long)z * nyx + i] = (cum - 0.5f * v) * step;
    }
}
"""


def _depthAbove(xp, d, step):
    """The density above each voxel of a beam grid (z along the beam, the source at +z), in mm of water: the sum from
    the source side down to the voxel, half the voxel's own, times the step; float32, summed one column at a time
    from the source side (as numpy's cumsum and the WebGPU engine sum it)."""
    if not hasattr(xp, 'RawKernel'):
        return (np.cumsum(d[::-1], axis=0)[::-1] - np.float32(0.5) * d) * np.float32(step)
    if 'k' not in _DEPTH:
        _DEPTH['k'] = xp.RawKernel(_DEPTH_CUDA, 'pksDepthAbove')
    d = xp.ascontiguousarray(d, dtype=xp.float32)
    out = xp.empty_like(d)
    nyx = int(np.prod(d.shape[1:]))
    _DEPTH['k'](((nyx + 255) // 256,), (256,), (d, out, np.int32(d.shape[0]), np.int64(nyx), np.float32(step)))
    return out


def _terma(xp):
    """psi * d * exp(-mu * depth): on CuPy in one pass over the grid, on numpy as the expression (the products in
    the order of the expression on both)."""
    if not hasattr(xp, 'ElementwiseKernel'):
        return lambda psi, d, mu, depth: (psi * d) * xp.exp(-(mu * depth))
    if 'k' not in _TERMA:
        _TERMA['k'] = xp.ElementwiseKernel('float32 psi, float32 d, float32 mu, float32 depth', 'float32 t',
                                           't = (psi * d) * exp(-(mu * depth))', 'pksTerma')
    return _TERMA['k']


def beamDose(c, ring, dens, iso, u, pts, wG=None, zAxis=None, roi=None):
    """One beam's dose (uncalibrated) at the points pts (n, 3), on density `dens`; wG: pts - iso already on the GPU
    (float32), as shotDose passes it for all its beams.  The beam grids are cropped to +-h about the focus, h the
    farthest matter or asked point (rounded up to CROP_STEP), and the convolutions are circular on N >= the grid +
    the kernel's half-width: the linear convolution within the kernel's reach, as on the full grids.  roi: the points'
    ROI box numbers (roiFlags; on the GPU for CuPy), None: found here, False: no ROI boxes for this call."""
    if roi is None:
        roi = roiFlags(pts) if ROI['boxes'] else False
    if backend() == 'wgpu':
        from . import pksWgpu
        return pksWgpu.beamDose(c, ring, dens, iso, u, pts, zAxis, roi)
    map_coordinates = _ndi().map_coordinates
    ph = physics(); wb, xp = ph.wb, ph.xp
    ph.select(c)
    e1, e2 = beamFrame(u, zAxis)
    axc, axf, axb, axfZ = ph.axc, ph.axf, ph.axb, ph.axfZ
    if wG is None:
        wG = xp.asarray(np.asarray(pts, float) - iso, dtype=xp.float32)
    q = xp.asarray(np.stack([u, e2, e1]), dtype=xp.float32) @ wG.T                 # (z, y, x) in the beam's frame
    far = max(_reach(dens, iso), float(xp.abs(q).max()) if q.size else 0.0)
    h = min(COARSE_HALF, max(FINE_HALF + ph.wb.CUT + 2 * COARSE_STEP, np.ceil((far + 2 * COARSE_STEP) / CROP_STEP) * CROP_STEP))
    kc = (len(axc) - 1) // 2; m = int(round(h / COARSE_STEP)); sc = slice(kc - m, kc + m + 1)
    kf = (len(axfZ) - 1) // 2; mf = int(round(h / FINE_STEP)); sf = slice(kf - mf, kf + mf + 1)
    ax, azf = axc[sc], axfZ[sf]
    t0 = time.perf_counter()
    dc = dens.sampleGrid(iso, u, e1, e2, ax, ax, ax)
    depthC = _depthAbove(xp, dc, COARSE_STEP)                                       # density above each voxel
    df = dens.sampleGrid(iso, u, e1, e2, azf, axf, axf)
    depthF = _depthAbove(xp, df, FINE_STEP)                                         # the box runs the beam's length
    nb = len(axb); i0 = int(round((axb[0] - ax[0]) / COARSE_STEP))
    _tick('density', t0)
    idx = xp.nonzero((xp.abs(q[1]) <= FINE_HALF) & (xp.abs(q[2]) <= FINE_HALF) & (xp.abs(q[0]) <= h))[0]
    atC = (q - np.float32(ax[0])) / np.float32(COARSE_STEP)
    if idx.size:
        qb = q[:, idx]
        # the fine box's planes along the beam: those of its points and the short kernel's reach beyond them (the
        # linear convolution there is the same), FINE_CROP_PLANES at a time (few kernel transform shapes)
        zr = xp.stack([qb[0].min(), qb[0].max()]).get() if hasattr(xp, 'cuda') else np.array([qb[0].min(), qb[0].max()])
        k0 = max(0, int(np.floor((float(zr[0]) - ph.wb.CUT - azf[0]) / FINE_STEP)) - 2)
        k1 = min(len(azf) - 1, int(np.ceil((float(zr[1]) + ph.wb.CUT - azf[0]) / FINE_STEP)) + 2)
        span = -(-(k1 - k0 + 1) // FINE_CROP_PLANES) * FINE_CROP_PLANES
        if span >= len(azf):
            k0, k1 = 0, len(azf) - 1
        else:
            k0 = min(k0, len(azf) - span); k1 = k0 + span - 1
        sz = slice(k0, k1 + 1)
        atB = xp.stack([(qb[0] - np.float32(ax[0])) / np.float32(COARSE_STEP), (qb[1] - np.float32(axb[0])) / np.float32(COARSE_STEP),
                        (qb[2] - np.float32(axb[0])) / np.float32(COARSE_STEP)])
        atF = xp.stack([(qb[0] - np.float32(azf[k0])) / np.float32(FINE_STEP), (qb[1] - np.float32(axf[0])) / np.float32(FINE_STEP),
                        (qb[2] - np.float32(axf[0])) / np.float32(FINE_STEP)])
    Lc, Lf = ph.psiLaid(c, ring, 'coarse'), ph.psiLaid(c, ring, 'fine')
    # the two lines summed in frequency space: one inverse FFT per grid
    t0 = time.perf_counter()
    Sc = S4 = Sb = Sf = None
    terma = _terma(xp)
    for E, _ in wb.LINES:
        Tc = terma(Lc[E][sc, sc, sc], dc, Lc[('mu', E)][sc, sc, sc], depthC)
        kh = max(KERNEL_MIN_HALF, h)                  # the long kernel no wider than the grid needs (at least as before)
        Kc, n = ph.wrappedFft(('inner', E), ph.innerKernel(E), Tc.shape)
        part = xp.fft.rfftn(Tc, n); part *= Kc
        if Sc is None:
            Sc = part
        else:
            Sc += part
        T4 = _blocks(xp, Tc)
        K4, n4 = ph.wrappedFft(('outer4', E, kh), ph.outerKernel4(E, kh), T4.shape)
        part = xp.fft.rfftn(T4, n4); part *= K4
        if S4 is None:
            S4 = part
        else:
            S4 += part
        if idx.size:
            Tb = Tc[:, i0:i0 + nb, i0:i0 + nb]
            Kb, nB = ph.wrappedFft(('short', E, 'coarse'), ph.Ks['coarse'][E], Tb.shape)
            part = xp.fft.rfftn(Tb, nB); part *= Kb
            if Sb is None:
                Sb = part
            else:
                Sb += part
            Tf = terma(Lf[E][sf][sz], df[sz], Lf[('mu', E)][sf][sz], depthF[sz])
            Kf, nF = ph.wrappedFft(('short', E, 'fine'), ph.Ks['fine'][E], Tf.shape)
            part = xp.fft.rfftn(Tf, nF); part *= Kf
            if Sf is None:
                Sf = part
            else:
                Sf += part
    D = xp.fft.irfftn(Sc, n)[:Tc.shape[0], :Tc.shape[1], :Tc.shape[2]]
    D4 = xp.fft.irfftn(S4, n4)[:T4.shape[0], :T4.shape[1], :T4.shape[2]]
    _tick('coarse conv', t0); t0 = time.perf_counter()
    out = map_coordinates(D, atC, order=1, mode='nearest')
    out += map_coordinates(D4, (atC - np.float32(0.5)) * np.float32(0.5), order=1, mode='nearest')   # the blocks' centres
    if idx.size:
        # inside the fine box: the coarse short range out, the fine short range in
        Db = xp.fft.irfftn(Sb, nB)[:Tb.shape[0], :Tb.shape[1], :Tb.shape[2]]
        Df = xp.fft.irfftn(Sf, nF)[:Tf.shape[0], :Tf.shape[1], :Tf.shape[2]]
        base = out[idx] - map_coordinates(Db, atB, order=1, mode='nearest')
        fine = base + map_coordinates(Df, atF, order=1, mode='nearest')
        _tick('fine box + sampling', t0); t0 = time.perf_counter()
        if roi is not False:                               # the points of an ROI box: its 0.25 mm grid in the fine box's place
            del D, Db, Df, Sc, Sb, Sf, part
            flag = xp.asarray(roi)[idx]
            for k, box in enumerate(ROI['boxes']):
                sel = xp.nonzero(flag == k + 1)[0]
                first = roiWindow(box, iso, u, e2, e1, h) if sel.size else None
                if first is not None:
                    n = roiShape(box[1] - box[0])[0]
                    at = (qb[:, sel] - xp.asarray(first, dtype=xp.float32)[:, None]) / np.float32(ROI_STEP)
                    fine[sel] = base[sel] + _roiDose(c, ring, dens, iso, u, e1, e2, first, n, depthF, azf, at)
            _tick('ROI boxes', t0)
        out[idx] = fine
    else:
        _tick('fine box + sampling', t0)
    return out


def _radiusGrid(n):
    """The distance (mm) of each voxel of a cube of n (odd) 2 mm voxels from its centre."""
    g = (np.arange(n) - (n - 1) // 2) * COARSE_STEP
    return np.sqrt(g[:, None, None] ** 2 + g[None, :, None] ** 2 + g[None, None, :] ** 2)


def _blocks(xp, T):
    """The 2 x 2 x 2 block sums of a grid (its sides padded with zeros to even)."""
    s = [(a + 1) // 2 for a in T.shape]
    if any(2 * a != b for a, b in zip(s, T.shape)):
        P = xp.zeros(tuple(2 * a for a in s), dtype=T.dtype)
        P[:T.shape[0], :T.shape[1], :T.shape[2]] = T
        T = P
    return T.reshape(s[0], 2, s[1], 2, s[2], 2).sum(axis=(1, 3, 5))


def cropCentre(K, m):
    """The centre (2 m + 1)^3 of a cubic array of odd side (the whole array when it is no larger)."""
    c = (K.shape[0] - 1) // 2
    if m >= c:
        return K
    return K[c - m:c + m + 1, c - m:c + m + 1, c - m:c + m + 1]


def _layAcross(T2, rho, ax):
    """(nz, nrho) laid on (z, y, x), y and x on `ax`, linear in the radius (float32, CPU)."""
    Y, X = np.meshgrid(ax, ax, indexing='ij')
    r = np.hypot(Y, X).ravel()
    dr = rho[1] - rho[0]
    i = np.clip((r / dr).astype(int), 0, len(rho) - 2); f = (r - rho[i]) / dr
    T2 = np.asarray(T2, np.float64)
    out = T2[:, i] * (1 - f) + T2[:, i + 1] * f
    return out.reshape(len(T2), len(ax), len(ax)).astype(np.float32)


_KAPPA = {}


KAPPA_FILE = 'kappa.json'                   # beside the tables: kappa per (collimator, ring), with the tables' digest


def _kappaFile():
    """{'c_ring': kappa} from KAPPA_FILE when it was made from these tables (index.json's digest) by this way of computing
    a beam (KAPPA_METHOD), else {}."""
    import hashlib
    folder = physics().folder
    path = os.path.join(folder, KAPPA_FILE)
    if not os.path.exists(path):
        return {}
    digest = hashlib.sha256(readBytes(os.path.join(folder, 'index.json'))).hexdigest()
    rec = readJson(path)
    return rec.get('kappa', {}) if rec.get('tables') == digest and rec.get('method') == KAPPA_METHOD else {}


def writeKappaFile():
    """Every (collimator, ring)'s kappa computed here, into KAPPA_FILE beside the tables (with their digest).  A
    maintenance step, not called by a run: after the beam tables or KAPPA_METHOD change (a run then computes kappa
    itself, as the file no longer matches), `python -c "from bedmap import pks; pks.writeKappaFile()"`."""
    import hashlib
    from . import geometry
    folder = physics().folder
    digest = hashlib.sha256(readBytes(os.path.join(folder, 'index.json'))).hexdigest()
    _KAPPA.clear(); _KAPPA['fromFile'] = {}
    k = {f'{c}_{ring}': float(kappa(c, ring)) for c in geometry.COLLIMATORS for ring in range(1, 6)}
    with open(os.path.join(folder, KAPPA_FILE), 'w', encoding='utf-8') as f:
        json.dump(dict(tables=digest, method=KAPPA_METHOD, backend=backend(), kappa=k), f, indent=1)
    return k


def kappa(c, ring):
    """1 / (one beam's dose at the focus of the 80 mm water sphere), this engine on the sphere's water density; from
    KAPPA_FILE when it was made from these tables (computed once there: the same numbers on every backend)."""
    if 'fromFile' not in _KAPPA:
        _KAPPA['fromFile'] = _kappaFile()
    f = _KAPPA['fromFile'].get(f'{c}_{ring}')
    if f is not None:
        return f
    if (c, ring) not in _KAPPA:
        from . import geometry, skull as skullmod
        if 'sphere' not in _KAPPA:
            sphere = skullmod.SphereCylinder(geometry.PHANTOM_RADIUS_MM, lowestRingDeg=90.0)
            sphere.r = np.array([geometry.PHANTOM_RADIUS_MM])
            _KAPPA['sphere'] = (Density.water(sphere), np.asarray(sphere.centre, float))
        dens, iso = _KAPPA['sphere']
        src = geometry.sources(c)
        j = int(np.flatnonzero(src['ring'] == ring)[0])
        _KAPPA[(c, ring)] = 1.0 / beamFocus(c, ring, dens, iso, src['direction'][j])
    return _KAPPA[(c, ring)]


BEYOND = {}                  # focus -> the head past its beam grids (beyondGrids), for the plan's flags (beyondNote)


def beyondGrids(dens, iso, sectors, gammaDeg, frameRotation, lim):
    """The head reaches farther than the beam grids (`lim` mm from the focus): a long head closed below its last
    contour.  Allowed only when every open beam enters the head within `lim`: its whole path to the focus then lies in
    the grids, and what the grids leave out is off the beams or downstream of the focus, the least that can be left out
    (nothing nearer the focus than `lim`, the prescription isodose untouched); its volume goes to BEYOND.  Else
    ValueError: a beam's path through the head would be cut."""
    from . import dose
    reach = dens.reach(iso)
    head = getattr(dens, 'head', None)
    if head is None or not hasattr(head, 'entryDistance'):
        raise ValueError(f'matter {reach:.0f} mm from the focus: the beam grids reach {lim:.0f} mm')
    S = dose.beamList(iso, sectors, 1.0, 90.0 if gammaDeg is None else gammaDeg, frameRotation)[0]
    enter = 0.0
    for s in S:                                            # the entry's distance from the focus, beam by beam
        enter = max(enter, float(np.linalg.norm(iso - s) - head.entryDistance(s, iso[None])[0]))
    if enter > lim:
        raise ValueError(f'a beam enters the head {enter:.0f} mm from the focus, farther than the beam grids reach '
                         f'({lim:.0f} mm): its path through the head cannot be computed')
    far = np.sqrt(((dens.matter - iso) ** 2).sum(axis=1)) > lim
    BEYOND[iso.tobytes()] = dict(reach=reach, lim=lim, enter=enter, cm3=float(far.sum()) * (2.0 * dens.step) ** 3 / 1000.0)


def beyondNote(nShots):
    """The flag of a plan whose head reached past the beam grids (BEYOND), else None."""
    if not BEYOND:
        return None
    v = list(BEYOND.values())
    return (f'PKS: the head reaches {max(x["reach"] for x in v):.0f} mm from the focus of {len(v)} of {nShots} shots, '
            f'farther than the beam grids ({v[0]["lim"]:.0f} mm); up to {max(x["cm3"] for x in v):.1f} cm3 of it, off the '
            f'beams or downstream of the focus, left out (every beam enters within {max(x["enter"] for x in v):.0f} mm)')


# The module keeps state between calls (EXTRA, _MEMO, _DENSITY, BEYOND, ROI, _WALK): one plan at a time per process.
# The program runs each plan in a process of its own (its pool: max_tasks_per_child=1); a caller running two PKS plans
# in one process starts each with densityFor (a new head clears EXTRA and the memo) and setRoiBoxes.
EXTRA = {'points': None}     # points the program will ask later (its head grid): computed in the same pass and kept
_MEMO = {}                   # shot -> (sorted point keys, their order, dose (3, m) per unit calibration)
_DENSITY = {}


def densityFor(skull):
    """The water density of `skull` (one head at a time; a new head clears the kept doses)."""
    key = id(skull)
    if key not in _DENSITY:
        _DENSITY.clear(); _MEMO.clear(); _REACH.clear(); EXTRA['points'] = None
        _DENSITY[key] = (skull, Density.water(skull))
    return _DENSITY[key][1]


def _rowKeys(P):
    return np.ascontiguousarray(np.asarray(P, np.float64)).view(np.dtype((np.void, 24))).ravel()


def _beams(sectors, rotation):
    from . import geometry
    rows = []                                          # the open beams, by (collimator, ring): one Psi on the GPU
    for c in sorted({int(s) for s in sectors if int(s)}, key=geometry.COLLIMATORS.index):
        src = geometry.sources(c)
        U = src['direction'] @ rotation.T
        for sec in geometry.SECTOR_ORDER:
            if int(sectors[sec - 1]) == c:
                rows += [(c, int(src['ring'][j]), j, U[j]) for j in np.flatnonzero(src['sector'] == sec)]
    rows.sort(key=lambda r: (geometry.COLLIMATORS.index(r[0]), r[1], r[2]))
    return rows


def ownOutputFactors():
    """{ring: {collimator: factor}}: each ring's single-beam focus dose in the 80 mm water sphere over that of a 16 mm
    ring 2 beam, from this engine's own beams (kappa), nothing imposed (against the published ones, Yuan 2016: within 1 %
    for 8 and 16 mm, 0.7-1.7 % above them for the 4 mm rings)."""
    from . import geometry
    ref = kappa(16, 2)
    return {ring: {c: ref / kappa(c, ring) for c in geometry.COLLIMATORS} for ring in range(1, 6)}


def skinFactor(dens, points):
    """The skin correction (SKIN_FACTOR) times the collimators' electrons (ELECTRON_FACTOR) at each point: by its depth
    under the head's surface along the radius from the surface's centre; 1 deeper than the tables, outside the head,
    with SKIN / ELECTRONS off, or for a head without radii."""
    from . import dose
    head = getattr(dens, 'head', None)
    P = np.asarray(points, float)
    depth = dose.skinDepth(head, P) if head is not None and len(P) else None
    f = np.ones(len(P), np.float32)
    if SKIN['on']:
        f *= np.asarray(dose.depthTable(depth, SKIN_EDGES_MM, SKIN_FACTOR, len(P)), np.float32)
    if ELECTRONS['on']:                                    # the collimators' electrons (ELECTRON_FACTOR)
        f *= np.asarray(dose.depthTable(depth, ELECTRON_EDGES_MM, ELECTRON_FACTOR, len(P)), np.float32)
    return f


def shotDose(points, iso, sectors, calibration, dens, frameRotation=None, gammaDeg=90.0, rof='own'):
    """(3, n) float32 dose rate of one shot per unit calibration: every open beam, the ring output factors `rof`: 'own'
    (the engine's own, ownOutputFactors) or 'published' (the published ones, Yuan 2016, for comparison).  The focus alone by
    beamFocus; points kept from an earlier pass of the same shot (EXTRA) without the beams again."""
    from . import dose, geometry
    pts = np.asarray(points, float); iso = np.asarray(iso, float)
    rotation = dose.shotRotation(gammaDeg, frameRotation)
    if rof not in ('own', 'published'):
        raise ValueError(f"PKS ring output factors {rof!r}: 'own' or 'published' (Yuan 2016)")
    table = ownOutputFactors() if rof == 'own' else geometry.RING_OUTPUT_FACTOR
    den = sum(geometry.SECTORS * geometry.SOURCES_PER_RING[ring] * table[ring][16] for ring in range(1, 6))
    xp = physics().xp
    lim = min(PSI_RADIUS, COARSE_HALF) - 2.0
    if dens.reach(iso) > lim:
        beyondGrids(dens, iso, sectors, gammaDeg, frameRotation, lim)
    rows = _beams(sectors, rotation)
    zAxis = rotation[:, 2]                                 # the machine's z after the gamma / frame rotation
    w = lambda c, ring: of(c, ring) / den * kappa(c, ring)
    of = lambda c, ring: table[ring][c]
    onWgpu = backend() == 'wgpu'                           # every beam of the shot in one pass on the GPU
    if onWgpu:
        from . import pksWgpu
        shot = lambda P, roi: pksWgpu.runner().beams([(c, ring, u, np.float32(w(c, ring))) for c, ring, j, u in rows], dens, iso, P,
                                                     zAxis, roi)
    key = (iso.tobytes(), tuple(int(x) for x in sectors), rotation.tobytes(), id(dens), rof)
    hit = _MEMO.get(key)                                   # points of an earlier pass of the same shot (EXTRA), the
    if hit is not None:                                    # focus among them when the program put it there
        keys, order, D = hit
        q = _rowKeys(pts)
        i = np.minimum(np.searchsorted(keys, q), len(keys) - 1)
        if np.all(keys[i] == q):
            return np.float32(calibration) * D[:, order[i]]
    # the focus alone: sums, no FFT, no ROI boxes, no surface change; nor the boundary change (pksBoundary) and the skin
    # factor a dose pass gives it (from _MEMO above): those move the focus by at most 1.5e-4 (one shot in an 80 mm
    # sphere-and-cylinder head, at the centre and 30 mm off it, 4 / 8 / 16 mm and mixed)
    if len(pts) == 1 and np.array_equal(pts[0], iso):
        if onWgpu:
            return np.float32(calibration) * shot(pts, False)
        out = np.zeros((3, 1), np.float32)
        for c, ring, j, u in rows:
            out[geometry.COLLIMATORS.index(c), 0] += np.float32(w(c, ring) * beamFocus(c, ring, dens, iso, u, zAxis))
        return np.float32(calibration) * out
    extra = EXTRA['points']
    allPts = pts if extra is None else np.vstack([pts, np.asarray(extra, float)])
    roi = roiFlags(allPts) if ROI['boxes'] else False
    if roi is not False and not roi.any():
        roi = False
    change = ex = None
    if BOUNDARY['on']:                                     # the scatter the head does not give (pksBoundary): on the CPU,
        from concurrent.futures import ThreadPoolExecutor  # in a thread of its own while the GPU computes the beams
        from . import pksBoundary
        for c, ring, j, u in rows:
            w(c, ring)                                     # kappa read here, before the thread shares it
        ex = ThreadPoolExecutor(max_workers=1)
        change = ex.submit(pksBoundary.change, rows, w, dens, iso, zAxis, allPts)
    try:
        if onWgpu:
            out = shot(allPts, roi)
        else:
            out = xp.zeros((3, len(allPts)), dtype=xp.float32)
            wG = xp.asarray(allPts - iso, dtype=xp.float32)
            roiG = roi if roi is False else xp.asarray(roi)
            # the (collimator, ring) groups one shot forwards, the next backwards: the last groups' Psi still on the
            # GPU begin the next shot (psiLaid keeps the most recent); each group's sum apart, the groups added in
            # their order, so the dose does not depend on the direction
            groups = list(dict.fromkeys((c, ring) for c, ring, j, u in rows))
            walk = groups[::-1] if _WALK['back'] else groups
            _WALK['back'] = not _WALK['back']
            part = {}
            for g in walk:
                acc = xp.zeros(len(allPts), dtype=xp.float32)
                for c, ring, j, u in rows:
                    if (c, ring) == g:
                        acc += np.float32(w(c, ring)) * beamDose(c, ring, dens, iso, u, allPts, wG, zAxis, roiG)
                part[g] = acc
            for g in groups:
                out[geometry.COLLIMATORS.index(g[0])] += part.pop(g)
            out = _host(out)
        if change is not None:
            out = out + change.result()
    finally:
        if ex is not None:
            ex.shutdown(wait=True)
    out = out * skinFactor(dens, allPts)[None, :]           # the skin correction and the collimators' electrons
    if extra is not None:
        kept = allPts[len(pts):]
        k = _rowKeys(kept); order = np.argsort(k, kind='stable')
        _MEMO[key] = (k[order], order, out[:, len(pts):])
    return np.float32(calibration) * out[:, :len(pts)]
