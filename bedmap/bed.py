# Copyright (C) 2026 Alperen Sözer
# SPDX-License-Identifier: AGPL-3.0-or-later
# Free software under the GNU Affero General Public License, version 3 or later (LICENSE); commercial licence: COMMERCIAL.md.
"""Voxel biologically effective dose of a sequence of protracted shots: Millar & Canney 1993, eq. 21.

    BED = D + (1/(alpha/beta)) * phi * sum_j d_j^2

D the total dose of a voxel, d_j its dose from shot j.  phi is the repair factor of the whole sequence, the mean of
a fast and a slow repair component weighted 1 : c,

    phi = (phi(mu_fast) + c phi(mu_slow)) / (1 + c),   mu = ln 2 / repair half-life

and for one component, with shots of duration T_j starting at s_j,

    phi(mu) = (2/mu) [ sum_j d_j^2 (T_j - (1 - exp(-mu T_j))/mu) / T_j^2
                     + sum_{i<j} d_i d_j exp(-mu (s_j - s_i - T_i)) (1 - exp(-mu T_i))(1 - exp(-mu T_j)) / (mu T_i T_j) ]
              / sum_j d_j^2

The first sum is the repair during each shot, the second the repair between shots.  Defaults: alpha/beta 2.47 Gy,
repair half-lives 0.19 and 2.16 h, c 0.98 (Pop et al., Radiother Oncol 2000;55:301), 3.5 s between shots.

BEDMAP needs BEDROCK (Biologically Effective Dose Research & Open Computation Kit), which holds the reference
implementation of the equation (bedrockVoxel.calculateBed, one voxel at a time).  BEDMAP evaluates the same equation
for all voxels at once and, before any BED is computed, checks the two against each other on random shot sequences
(requireBedrock).  Without BEDROCK, or if the two disagree, no BED is computed.  BEDROCK is found through the
setting `bedrockPath`, the environment variable BEDROCK_HOME, or a folder named BEDROCK next to this repository.

Precision: the voxel maps take the products of each term in single precision and add them up in double precision
(two to three times faster than double throughout; within 1e-7 of it, also with a hundred shots: the running sums do
not lose digits as terms pile up).  The check is made twice: the equation in double precision against BEDROCK to
TOLERANCE, the form the maps use to TOLERANCE_SINGLE.
"""
import hashlib
import importlib.util
import os

import numpy as np

DEFAULTS = dict(alphaBeta=2.47, partition=0.98, fastHalfLife=0.19, slowHalfLife=2.16, intervalSeconds=3.5)
TOLERANCE = 1e-9                # the equation, in double precision, against BEDROCK (its phi: ~1e-10 on NumPy 2, ~3e-10 older)
TOLERANCE_SINGLE = 1e-6         # the voxel maps' form (single-precision products, double sums) against BEDROCK
SHORT_CASES = 20                # conformance cases with one shot of 0 to 12 s, on top of the random ones


def extremeCases():
    """Fixed conformance cases beyond the random ones, (dose Gy, duration h, interval h): a long course with 3 h
    between shots, shots back to back, a day between shots, a shot of 0 s before one of 2 h, equal doses."""
    def case(dose, minutes, gapHours):
        n = len(dose)
        return np.asarray(dose, float), np.broadcast_to(np.asarray(minutes, float) / 60.0, (n,)).copy(), np.full(n, float(gapHours))
    return [case(np.linspace(0.5, 30.0, 150), 2.0, 3.0), case(np.linspace(1.0, 40.0, 60), np.linspace(0.5, 30.0, 60), 0.0),
            case(np.linspace(2.0, 20.0, 40), 10.0, 24.0), case([5.0, 25.0], [0.0, 120.0], 6.0 / 3600.0),
            case(np.full(12, 5.0), 10.0, 6.0 / 3600.0)]


def startTimes(duration, interval):
    """Start of each shot (hours); interval[i] is the pause after shot i."""
    t = np.zeros(len(duration))
    for i in range(1, len(duration)):
        t[i] = t[i - 1] + duration[i - 1] + interval[i - 1]
    return t


SERIES_BELOW = 1e-3             # below this mu T the closed forms lose digits to cancellation; their series instead (as BEDROCK)
# (the series are the same terms as BEDROCK's, so the check against BEDROCK does not test them independently for shots
# that short; BEDROCK's own tests do: its phi is held exact to 3e-10 for any exposure, in exact arithmetic)


def phiSeries(x):
    """(2 / x) (1 - (1 - exp(-x)) / x) for a small x = mu T; 1 at x = 0, the instantaneous limit."""
    return 1 - x / 3 + x ** 2 / 12 - x ** 3 / 60 + x ** 4 / 360


def meanDecaySeries(x):
    """(1 - exp(-x)) / x for a small x = mu T; 1 at x = 0."""
    return 1 - x / 2 + x ** 2 / 6 - x ** 3 / 24 + x ** 4 / 120


def repairFactors(doses, duration, interval, mus):
    """([phi(mu) for mu in mus], sum of d_j^2): phi(mu) of eq. 21 for every voxel, for several repair constants in one
    pass over the shots.  doses (nShots, nVoxels) in Gy, duration and interval per shot in hours.  float64 doses: double
    precision throughout.  float32 doses: each dose times its per-shot constant in single precision, the sums in double
    precision.

    The pair sum is taken in one pass over the shots: exp(-mu (s_j - s_i - T_i)) = exp(-mu (s_j - s_{j-1}))
    exp(-mu (s_{j-1} - s_i - T_i)), so the earlier shots' share, carried from shot to shot and decayed over each step,
    gives all the pair terms of shot j at once (every exponent negative).  A shot shorter than SERIES_BELOW / mu (about
    11 s for the slow component) takes the series forms, so a zero-length shot is the instantaneous limit.

    Each shot's dose and its square are taken once for all constants, from a row-ordered copy when the doses came
    with each voxel's shots contiguous (Fortran order; a row of that is a stride through all of it); the sum of the
    squares over the shots is taken on the doses as they came, and once; the operations and their order per voxel
    are the same for every constant."""
    starts = startTimes(duration, interval)
    n = len(duration)
    f = doses.dtype.type
    rows = np.ascontiguousarray(doses)           # the doses themselves unless they came in another order
    m = doses.shape[1]
    within = [np.zeros(m) for _ in mus]
    between = [np.zeros(m) for _ in mus]
    carried = [np.zeros(m) for _ in mus]         # at shot j: sum over i < j of d_i (1 - exp(-mu T_i)) / T_i exp(-mu (s_j - s_i - T_i))
    for j in range(n):
        d = rows[j]
        square = d * d
        for k, mu in enumerate(mus):
            x = mu * duration[j]
            if x < SERIES_BELOW:                 # short or zero shot: the series of the same terms
                meanDecay = meanDecaySeries(x)
                inShot, perHour = mu / 2 * phiSeries(x), mu * meanDecay
            else:
                ramp = 1 - np.exp(-x)
                inShot, meanDecay, perHour = (duration[j] - ramp / mu) / duration[j] ** 2, ramp / (mu * duration[j]), ramp / duration[j]
            within[k] += square * f(inShot)
            if j:
                between[k] += d * f(meanDecay) * carried[k]
            if j + 1 < n:
                carried[k] *= np.exp(-mu * (starts[j + 1] - starts[j]))
                carried[k] += d * f(perHour * np.exp(-mu * (starts[j + 1] - starts[j] - duration[j])))
    sumSquares = (doses * doses).sum(axis=0, dtype=np.float64)
    phis = []
    for k, mu in enumerate(mus):
        out = np.zeros_like(sumSquares)
        np.divide((2 / mu) * (within[k] + between[k]), sumSquares, out=out, where=sumSquares > 0)
        phis.append(out)
    return phis, sumSquares


def bed(doses, duration, interval, alphaBeta=DEFAULTS['alphaBeta'], partition=DEFAULTS['partition'],
        fastHalfLife=DEFAULTS['fastHalfLife'], slowHalfLife=DEFAULTS['slowHalfLife']):
    """BED (Gy, at the given alpha/beta) of every voxel, float64.  doses: (nShots, nVoxels) in delivery order, float64
    (double precision throughout) or float32 (single-precision products, double sums: the voxel maps); duration and
    interval per shot in hours (interval[i] = pause after shot i)."""
    doses = np.asarray(doses)
    if doses.dtype not in (np.float32, np.float64):
        doses = doses.astype(np.float64)
    muFast, muSlow = np.log(2) / fastHalfLife, np.log(2) / slowHalfLife
    (fast, slow), sumSquares = repairFactors(doses, duration, interval, (muFast, muSlow))
    phi = (fast + partition * slow) / (1 + partition)
    return doses.sum(axis=0, dtype=np.float64) + (1 / alphaBeta) * phi * sumSquares


def bedInstant(dose, alphaBeta=DEFAULTS['alphaBeta'], fractions=1):
    """BED of the same dose given at once (no repair); in `fractions` equal fractions with full repair between them,
    n (d/n + (d/n)^2 / (alpha/beta))."""
    if fractions == 1:
        return dose + dose ** 2 / alphaBeta
    d = dose / fractions
    return fractions * (d + d ** 2 / alphaBeta)


def sfed(bed, alphaBeta=DEFAULTS['alphaBeta']):
    """Single-fraction equivalent dose (Gy): the physical dose that, given at once, has this BED - the inverse of
    bedInstant, D = (alpha/beta) / 2 (sqrt(1 + 4 BED / (alpha/beta)) - 1).  The linear-quadratic form of the SFED of
    Park et al. 2008 (Int J Radiat Oncol Biol Phys 70:847, doi:10.1016/j.ijrobp.2007.10.059, which uses the universal
    survival curve above its transition dose)."""
    return 0.5 * alphaBeta * (np.sqrt(1.0 + 4.0 * np.maximum(bed, 0.0) / alphaBeta) - 1.0)


def constants(settings):
    """The four radiobiological constants of a settings dict (None: DEFAULTS), as keyword arguments of bed()."""
    settings = DEFAULTS if settings is None else settings
    return {k: float(settings[k]) for k in ('alphaBeta', 'partition', 'fastHalfLife', 'slowHalfLife')}


def bedrockCandidates(bedrockPath=None):
    """The folders searched for BEDROCK, in order: `bedrockPath`, BEDROCK_HOME, then folders named BEDROCK,
    BEDROCK-main or bedrock in the folder that holds this repository and in the one above it (empty entries when not
    set)."""
    here = os.path.dirname(os.path.abspath(__file__))
    candidates = [bedrockPath or '', os.environ.get('BEDROCK_HOME', '')]
    for up in (os.path.join(here, '..', '..'), os.path.join(here, '..', '..', '..')):
        candidates += [os.path.join(up, name) for name in ('BEDROCK', 'BEDROCK-main', 'bedrock')]
    return candidates


def findBedrock(bedrockPath=None, name='bedrockVoxel'):
    """A BEDROCK module (bedrockVoxel, or bedrockApproximatedBed / bedrockSingleShot for the _BR columns) and its path,
    from the folders of bedrockCandidates.  (None, None) if absent; a module found that cannot be loaded is a
    BedrockError naming its file."""
    for folder in bedrockCandidates(bedrockPath):
        for path in (os.path.join(folder, f'{name}.py'), os.path.join(folder, 'core', f'{name}.py')):
            if folder and os.path.isfile(path):
                spec = importlib.util.spec_from_file_location(name, path)
                module = importlib.util.module_from_spec(spec)
                try:
                    spec.loader.exec_module(module)
                except Exception as e:  # noqa: BLE001  (any error of BEDROCK's own import: one error class here)
                    raise BedrockError(f'BEDROCK found at {path} but it cannot be loaded: {type(e).__name__}: {e}') from e
                if hasattr(module, 'calculateBed'):
                    return module, path
    return None, None


_MODULES = {}


def bedrockModule(name, bedrockPath=None):
    """findBedrock, loaded once per module and path."""
    key = (name, bedrockPath or None)
    if key not in _MODULES:
        _MODULES[key] = findBedrock(bedrockPath, name)
    return _MODULES[key]


def conformance(settings=None, cases=200, seed=0, bedrockPath=None):
    """Compare bed() with BEDROCK on random shot sequences (shot count, doses, durations, gaps and, in half the cases,
    the constants themselves; SHORT_CASES more with one shot of 0 to 12 s; the fixed extremeCases with the run's
    constants): the double form to TOLERANCE, the form of
    the voxel maps (float32 doses) to TOLERANCE_SINGLE, and the SFED of each BED (sfed against BEDROCK's sfed) to TOLERANCE.  Returns {'status': 'agrees'
    | 'diverged' | 'missing', 'maxRelative', 'maxRelativeMaps', 'maxRelativeSfed', 'where', 'version' (BEDROCK's),
    'sha256' (the first 12 digits of the module file's)}."""
    module, where = findBedrock(bedrockPath)
    if module is None:
        return dict(status='missing', maxRelative=None, maxRelativeMaps=None, maxRelativeSfed=None, where=None, cases=0)
    import pandas as pd
    rng = np.random.default_rng(seed)
    worst = worstMaps = worstSfed = 0.0
    short = np.random.default_rng(seed + 1)
    extreme = extremeCases()
    for k in range(cases + SHORT_CASES + len(extreme)):
        if k == cases:
            rng = short
        s = constants(settings)
        if k >= cases + SHORT_CASES:
            dose, duration, interval = extreme[k - cases - SHORT_CASES]
            n = len(dose)
        else:
            n = int(rng.integers(1, 25))
            dose = rng.uniform(0.05, 60.0, n)
            duration = rng.uniform(0.2, 90.0, n) / 60.0
            if k >= cases:                       # one shot from 0 to 12 s (0 in the first): the series forms
                duration[rng.integers(0, n)] = 0.0 if k == cases else rng.uniform(0.0, 12.0) / 3600.0
            interval = rng.uniform(1.0, 3600.0, n) / 3600.0
        if k < cases + SHORT_CASES and rng.random() < 0.5:
            s = dict(alphaBeta=rng.uniform(1.2, 12.0), partition=rng.uniform(0.0, 3.0),
                     fastHalfLife=rng.uniform(0.05, 1.0), slowHalfLife=rng.uniform(0.8, 8.0))
        reference = module.calculateBed(pd.DataFrame({'doseFraction': dose, 'timeFraction': duration, 'interval': interval}),
                                        dict(alphaBetaRatio=s['alphaBeta'], partitionCoefficient=s['partition'],
                                             fastRepairHalfLife=s['fastHalfLife'], slowRepairHalfLife=s['slowHalfLife']))
        mine = float(bed(dose.reshape(n, 1), duration, interval, **s)[0])
        maps = float(bed(dose.reshape(n, 1).astype(np.float32), duration, interval, **s)[0])
        worst = max(worst, abs(mine - reference) / max(abs(reference), 1e-30))
        worstMaps = max(worstMaps, abs(maps - reference) / max(abs(reference), 1e-30))
        theirs = float(module.sfed(reference, s['alphaBeta']))
        worstSfed = max(worstSfed, abs(float(sfed(reference, s['alphaBeta'])) - theirs) / max(abs(theirs), 1e-30))
    ok = worst <= TOLERANCE and worstMaps <= TOLERANCE_SINGLE and worstSfed <= TOLERANCE
    with open(where, 'rb') as f:
        sha = hashlib.sha256(f.read()).hexdigest()[:12]
    return dict(status='agrees' if ok else 'diverged', maxRelative=worst, maxRelativeMaps=worstMaps, maxRelativeSfed=worstSfed,
                where=where, cases=cases + SHORT_CASES + len(extreme),
                version=str(getattr(module, '__version__', '?')), sha256=sha)


class BedrockError(RuntimeError):
    pass


_CHECKS = {}


def requireBedrock(settings=None, bedrockPath=None):
    """Run the conformance check and stop unless BEDMAP and BEDROCK agree.  Returns the check result.  An agreeing
    check is kept for the rest of the process (per constants, BEDROCK folder and module file), so many plans in one
    run check once."""
    files = [p for folder in bedrockCandidates(bedrockPath) if folder
             for p in (os.path.join(folder, 'bedrockVoxel.py'), os.path.join(folder, 'core', 'bedrockVoxel.py')) if os.path.isfile(p)]
    key = (tuple(sorted(constants(settings).items())), bedrockPath or None, tuple((p, os.path.getmtime(p)) for p in files))
    if key in _CHECKS:
        return _CHECKS[key]
    result = conformance(settings, bedrockPath=bedrockPath)
    if result['status'] == 'missing':
        raise BedrockError('BEDROCK was not found. BEDMAP computes BED only after checking its equation against '
                           'BEDROCK. Install BEDROCK (README.md, "Installation") and point BEDMAP to it with the setting '
                           '"bedrockPath" or the environment variable BEDROCK_HOME.')
    if result['status'] == 'diverged':
        raise BedrockError(f"BEDMAP and BEDROCK disagree (largest relative difference {result['maxRelative']:.2e}, limit "
                           f"{TOLERANCE:.0e}; voxel maps {result['maxRelativeMaps']:.2e}, limit {TOLERANCE_SINGLE:.0e}; "
                           f"SFED {result['maxRelativeSfed']:.2e}, limit {TOLERANCE:.0e}); "
                           'no BED is computed until the two are reconciled.')
    _CHECKS[key] = result
    return result


def stamp(result):
    """One line for logs and output headers."""
    if result['status'] == 'agrees':
        return (f"BED agrees with BEDROCK ({result['cases']} cases, largest relative difference {result['maxRelative']:.1e}; "
                f"voxel maps {result.get('maxRelativeMaps') or 0:.1e}; SFED {result.get('maxRelativeSfed') or 0:.1e}; "
                f"BEDROCK {result['version']}, "
                f"{os.path.basename(result['where'])} sha256 {result['sha256']})")
    if result['status'] == 'diverged':
        return (f"WARNING: BED differs from BEDROCK (largest relative difference {result['maxRelative']:.1e}, limit "
                f"{TOLERANCE:.0e}; voxel maps {result.get('maxRelativeMaps') or 0:.1e}, limit {TOLERANCE_SINGLE:.0e}; "
                f"SFED {result.get('maxRelativeSfed') or 0:.1e}, limit {TOLERANCE:.0e})")
    return 'BED not computed: BEDROCK not found'
