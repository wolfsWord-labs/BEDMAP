# Copyright (C) 2026 Alperen Sözer
# SPDX-License-Identifier: AGPL-3.0-or-later
# Free software under the GNU Affero General Public License, version 3 or later (LICENSE); commercial licence: COMMERCIAL.md.
"""The Output tab's table: one row per plan run (or session sum), one column per quantity of the catalogue (metrics.py),
chosen by name.  Values are taken from what a run writes; region quantities from its regions.npz: the
voxels of every structure on the fine grid (the dose and BED maps) and on the coarse grid below the dose floor (far.npz of
a plan run, coarse.npz of a session sum), each weighted by its volume, so unions of structures (all targets, all organs
at risk, the head outside the targets) are formed voxel by voxel.  Runs without regions.npz give region columns empty.

Conventions (as the run's own structure statistics): D<x>pct is the dose that x % of the region receives or more;
D<x>cc the dose the hottest x cm3 receive or more (empty when the region is smaller); volumes in cm3; integrals in Gy*L.
Prescription quantities: Rx from the archive target of the same name (else the plan's only prescription); PIV and PIV50
over the whole head, as in the literature; the ...split quantities take them over the voxels nearer to that target than
to any other (the same for one target).
"""
import csv
import json
import os
import threading

import numpy as np

from .files import readJson, runOrder, runSummaries
from .inventory import planId
from . import bed as bedmod
from . import dicomrt, lgp
from . import maps
from . import metrics
from .profiles import GP_PROFILE

COLUMNS_FILE = 'outputColumns.json'
DEFAULT_COLUMNS = ['patient', 'plan', 'planStatus', 'profile', 'treatDate', 'nShots', 'beamOnMin', 'Vol_tgt1', 'Rx_tgt1', 'CIpaddick_tgt1',
                   'GIpaddick_tgt1', 'BEDmean_tgt1', 'Dmean_head', 'IntBED_head', 'V12Gy_nontgt', 'bedmapVersion', 'profileSha']
from .files import SUM_KIND  # noqa: E402  (one definition)
BEDROCK_PATH = None        # the bedrockPath setting (the GUI sets it); else BEDROCK_HOME or a BEDROCK folder nearby
BR_MODULES = {'BRa9': 'bedrockApproximatedBed', 'BRss': 'bedrockSingleShot'}     # + 'SFED': the SFED of that BED
BED_KEYS = ('BEDmin', 'BEDmean', 'BEDmax', 'BED{x}pct', 'BED{x}cc', 'VBED{x}', 'VBED{x}Pct', 'IntBED', 'SFEDmin', 'SFEDmean',
            'SFEDmax', 'SFED{x}pct', 'VSFED{x}', 'VSFED{x}Pct', 'BEDcoverage')     # the quantities a _t<k> can take


def loadColumns(outDir):
    try:
        cols = readJson(os.path.join(outDir, COLUMNS_FILE), encoding='utf-8')
        cols = [c for c in cols if isinstance(c, str)] or list(DEFAULT_COLUMNS)
    except (OSError, ValueError):
        return list(DEFAULT_COLUMNS)
    if 'planStatus' not in cols:                       # always shown: a draft must not pass for the treated plan
        cols.insert(cols.index('plan') + 1 if 'plan' in cols else 0, 'planStatus')
    return cols


CACHE_FILE = 'outputCache.json'


def loadCache(outDir):
    """The Output tab's computed cells: {(run folder, stamp, column): value}; empty when absent, unreadable or written by
    another version (the quantities may have changed)."""
    from . import __version__
    try:
        d = readJson(os.path.join(outDir, CACHE_FILE), encoding='utf-8')
    except (OSError, ValueError):
        return {}
    if d.get('version') != __version__:
        return {}
    return {(f, tuple(s), c): v for f, s, c, v in d.get('cells', [])}


def saveCache(outDir, cache):
    from . import __version__
    cells = [[f, list(s), c, v] for (f, s, c), v in cache.items()]
    from . import files
    with files.atomic(os.path.join(outDir, CACHE_FILE), encoding='utf-8') as fh:
        json.dump(dict(version=__version__, cells=cells), fh, default=lambda o: o.item() if hasattr(o, 'item') else str(o))


def clearCache(outDir):
    try:
        os.remove(os.path.join(outDir, CACHE_FILE))
    except OSError:
        pass


def saveColumns(outDir, columns):
    from . import files
    with files.atomic(os.path.join(outDir, COLUMNS_FILE), encoding='utf-8') as f:
        json.dump(list(columns), f, indent=1)


_SUMMARIES = {}
CACHE_LIMIT = 5000                 # summaries kept in memory at most
_CACHE_LOCK = threading.Lock()     # the caches here are shared by the window and its worker threads


def summary(path):
    """A run's summary.json, read again only when its time or size has changed (the Output tab reads every run's at
    each visit)."""
    st = os.stat(path)
    stamp = (st.st_mtime_ns, st.st_size)
    hit = _SUMMARIES.get(path)
    if hit is None or hit[0] != stamp:
        hit = (stamp, readJson(path, encoding='utf-8'))
        with _CACHE_LOCK:
            while len(_SUMMARIES) >= CACHE_LIMIT:        # a long session: the oldest let go
                _SUMMARIES.pop(next(iter(_SUMMARIES)), None)
            _SUMMARIES[path] = hit
    return hit[1]


def runs(outDir, profile=None, sums=True):
    """The finished runs of the output folder, the latest per plan and profile (`profile` None: every profile), and the
    session sums: [Run], plans first (by plan), then sums."""
    best = {}
    for d, p, res in runSummaries(outDir, read=summary):
        if profile and res.get('profile') != profile or (res.get('kind') == SUM_KIND and not sums):
            continue
        key = (res.get('kind') == SUM_KIND, res.get('plan'), res.get('profile'))
        t = runOrder(res, p)                          # its finish time (files.runOrder)
        if key not in best or t > best[key][0]:
            best[key] = (t, d, res)
    return [Run(outDir, d, res) for _, (t, d, res) in sorted(best.items(), key=lambda x: (x[0][0], str(x[0][1]), str(x[0][2])))]


class Run:
    """One run folder, read as needed."""

    def __init__(self, outDir, folder, res=None, inv=None):
        self.outDir, self.folder, self.inv = outDir, folder, inv
        self.path = os.path.join(outDir, 'plans', folder)
        self.res = res if res is not None else readJson(os.path.join(self.path, 'summary.json'), encoding='utf-8')
        self.isSum = self.res.get('kind') == SUM_KIND
        self.isGp = self.res.get('profile') == GP_PROFILE      # TPS values: the RTDOSE, no BED
        self._cache = {}

    def close(self):
        """Let go of the arrays (memory maps hold their files open on Windows)."""
        self._cache.clear()

    # ------------------------------------------------------------------------------------------- what the run wrote
    def cached(self, key, make):
        if key not in self._cache:
            self._cache[key] = make()
        return self._cache[key]

    def array(self, name):
        """The voxel map `name` ('dose.npy', 'bed.npy', 'bed_t1.npy' ...) in either of its forms (maps.py), or None."""
        return self.cached(name, lambda: maps.load(self.path, name[:-4] if name.endswith('.npy') else name))

    def geo(self):
        return self.cached('geo', lambda: readJson(os.path.join(self.path, 'grid.json'), encoding='utf-8'))

    def meta(self):
        p = os.path.join(self.path, 'regions.json')
        return self.cached('meta', lambda: readJson(p, encoding='utf-8') if os.path.exists(p) else None)

    def coarse(self):
        def make():
            m = self.meta()
            z = np.load(os.path.join(self.path, m['coarse']))
            return {k: z[k] for k in z.files}
        return self.cached('coarse', make)

    def indices(self, i):
        z = self.cached('regionsNpz', lambda: np.load(os.path.join(self.path, 'regions.npz')))
        return z[f'f{i}'], z[f'c{i}'], np.asarray(z[f'w{i}'], float)      # w: each cell's share

    def plans(self):
        """The archive plan of a run, or the plans of a sum's sessions (read once).  Without the archive (a folder
        computed elsewhere, the data not here): what the runs kept of it in summary.json (planrun.archiveDigest)."""
        def kept():
            res = [memberRes(self, m) for m in self.res.get('members') or []] if self.isSum else [self.res]
            out = [r.get('archivePlan') for r in res]
            return out if out and all(out) else []

        def make():
            from . import inventory
            try:
                inv = self.inventory()
            except (OSError, ValueError):
                return kept()
            ids = [m['plan'] for m in self.res.get('members') or []] if self.isSum else [self.res.get('plan')]
            rows = {planId(r): r for r in inv['plans']}
            out = []
            for i in ids:
                if i in rows:
                    try:
                        out.append(self.cached(('archivePlan', i), lambda i=i: inventory.planFor(rows[i], inv)))
                    except (OSError, ValueError, KeyError):
                        return kept()
            return out or kept()
        return self.cached('plans', make)

    def plan(self):
        p = self.plans()
        return p[0] if p and not self.isSum else None

    def fractions(self):
        """Fractions of the course (dose and BED of a run are its totals); 1 for a sum and single sessions."""
        return 1 if self.isSum else int(self.res.get('nFractions', 1) or 1)

    def alphaBeta(self, token=None):
        """alpha/beta of the run, or of the tissue of a region whose structures share one (regionTissue)."""
        tissue = self.regionTissue(token) if token else None
        return float(tissue[1]['alphaBeta'] if tissue else (self.res.get('settings') or {}).get('alphaBeta', bedmod.DEFAULTS['alphaBeta']))

    def regionTissue(self, token):
        """(name, constants) when every structure of a region (a union) has the same tissue of its own BED constants
        (planrun.tissueOf), else None: the run's constants."""
        how, st = self.regionIndex(token), self.structures()
        if not how or how[0] != 'union' or not st:
            return None
        names = {st[i].get('tissue') or '' for i in how[1]}
        if len(names) != 1 or '' in names:
            return None
        return next(iter(names)), st[how[1][0]]['tissueConstants']

    def inventory(self):
        """The inventory of the output folder, read once (the table gives every run the one it read)."""
        if self.inv is None:
            from . import inventory
            self.inv = inventory.load(self.outDir)
        return self.inv

    def inventoryRow(self):
        def make():
            try:
                inv = self.inventory()
            except (OSError, ValueError):
                return None
            return next((r for r in inv['plans'] if planId(r) == self.res.get('plan')), None)
        return None if self.isSum else self.cached('row', make)

    def label(self):
        return f"{self.res.get('pseudonym')}:sessions" if self.isSum else self.res.get('plan')

    # ------------------------------------------------------------------------------------------------------ regions
    def structures(self):
        """The run's structures with the roles, names and target numbers set now (structureRoles.json), so a role
        changed after the run needs no new run here; a structure left out at the run has no voxels and stays out."""
        m = self.meta()
        if not m:
            return None

        def make():
            from . import structures as stmod
            roles = stmod.loadRoles(self.outDir)
            out = []
            for s in m['structures']:
                u = roles.get(s.get('plan') or self.res.get('plan'), {}).get(s.get('key'), {})
                role = u.get('role', s['role'])
                out.append(dict(s, role=role if role in stmod.ROLES else s['role'], target=u.get('target') if role == 'target' else None,
                                roleAtRun=s['role']))
            return out
        return self.cached('structures', make)

    def targetGroups(self):
        """{number: [structure indices]} of the targets: the numbers the user gave (Data tab, structures), the free ones in
        list order; a session sum keeps the order of its sessions."""
        def make():
            from .structures import targetNumbers
            st = self.structures()
            idx = [i for i, s in enumerate(st) if s['role'] == 'target']
            nums = targetNumbers([None if self.isSum else st[i].get('target') for i in idx])
            groups = {}
            for i, n in zip(idx, nums):
                groups.setdefault(n, []).append(i)
            return groups
        return self.cached('targetGroups', make)

    def cutByGrid(self, token):
        """True when a structure of the region runs past the edge of the dose grid (TPS values: the RTDOSE grid
        only, so the region's values would be partial)."""
        how, st = self.regionIndex(token), self.structures()
        if how is None or st is None:
            return False
        idx = how[1] if how[0] == 'union' else [how[1]] + list(how[2])
        return any(st[i].get('cutByGrid') for i in idx)

    def regionIndex(self, token):
        """Indices (into structures()) of the structures making up a region token, and how they combine: ('union',
        [i]) or ('minus', head, [targets]); None when the plan has no such region."""
        st = self.structures()
        if st is None:
            return None
        byRole = {r: [i for i, s in enumerate(st) if s['role'] == r] for r in ('target', 'oar', 'skull')}
        if token == 'head':
            return ('union', byRole['skull'][:1]) if byRole['skull'] else None
        if token == 'nontgt':
            return ('minus', byRole['skull'][0], byRole['target']) if byRole['skull'] else None
        for prefix, role in (('tgt', 'target'), ('oar', 'oar')):
            if token == prefix:
                return ('union', byRole[role]) if byRole[role] else None
            if token.startswith(prefix) and token[len(prefix):].isdigit():
                k = int(token[len(prefix):])
                if role == 'target':
                    g = self.targetGroups().get(k)
                    return ('union', g) if g else None
                return ('union', [byRole[role][k - 1]]) if 1 <= k <= len(byRole[role]) else None
        return None

    def region(self, token):
        """(fine indices, coarse indices, the coarse cells' shares) of a region, or None."""
        def make():
            how = self.regionIndex(token)
            if how is None:
                return None
            if how[0] == 'union':
                parts = [self.indices(i) for i in how[1]]
                if not parts:
                    return None
                c, k = np.unique(np.concatenate([p[1] for p in parts]), return_inverse=True)
                w = np.zeros(len(c)); np.maximum.at(w, k, np.concatenate([p[2] for p in parts]))
                return np.unique(np.concatenate([p[0] for p in parts])), c, w
            f, c, w = self.indices(how[1])
            for i in how[2]:
                tf, tc, _ = self.indices(i)
                keep = ~np.isin(c, tc)
                f, c, w = np.setdiff1d(f, tf, assume_unique=False), c[keep], w[keep]
            return f, c, w
        return self.cached(('region', token), make)

    def values(self, token, treatment=None):
        """dict(dose, bed, w (mm3), fine (bool per value)) over the region; bed of treatment k alone in a sum; None."""
        def make():
            reg = self.region(token)
            if reg is None:
                return None
            f, c, wc = reg
            m = self.meta(); co = self.coarse()
            bedName = 'bed.npy' if treatment is None else f'bed_t{treatment}.npy'
            tissue = self.regionTissue(token) if treatment is None and not self.isSum else None
            if tissue:                                       # the structures' own tissue: its BED map and head grid
                from .planrun import tissueMapName
                bedName = tissueMapName(tissue[0]) + '.npy'
            bedFine, doseFine = self.array(bedName), self.array('dose.npy')
            if doseFine is None or bedFine is None and not self.isGp:
                return None
            bedF = np.full(len(f), np.nan) if bedFine is None else np.asarray(bedFine[f], float)   # TPS values: no BED
            coarseBed = co.get(bedName[:-4]) if tissue else co['bed'] if treatment is None else co.get(f'bed_t{treatment}')
            if coarseBed is None:
                return None
            return dict(dose=np.concatenate([np.asarray(doseFine[f], float), np.asarray(co['dose'][c], float)]),
                        bed=np.concatenate([bedF, np.asarray(coarseBed[c], float)]),
                        w=np.concatenate([np.full(len(f), m['fineMm3']),
                                          m['coarseMm3'] * wc]),
                        fine=np.concatenate([np.ones(len(f), bool), np.zeros(len(c), bool)]))
        return self.cached(('values', token, treatment), make)

    def prescription(self, token):
        """(Rx, isodose) of a target token: tgtN its own; tgt the lowest of the targets.  Read from the archive (the
        plan of the structure), else as the run wrote it."""
        st = self.structures()
        how = self.regionIndex(token)
        if st is None or how is None or how[0] != 'union':
            return None, None
        rx = [r for r in (self.structureRx(i) for i in how[1]) if r[0] is not None]
        return min(rx, key=lambda r: r[0]) if rx else (None, None)

    def structureRx(self, i):
        s = self.structures()[i]

        def make():
            from . import structures
            try:
                pid = s.get('plan') or self.res.get('plan')
                rx, iso = structures.prescription(s, self.archivePlan(pid)['targets'])
            except (OSError, ValueError, KeyError, StopIteration):
                return s.get('rx'), s.get('rxIso')
            n = int((self.res.get('fractionOf') or {}).get('archive') or 1)
            return (rx / n if rx is not None and n > 1 else rx), iso   # one fraction of a course: its share of the course's
        return self.cached(('rx', i), make)

    def archivePlan(self, pid):
        """The archive plan `pid` (lgp.readPlans, parsed once per run; the inventory given to the run or loaded once)."""
        from . import inventory

        def make():
            inv = self.inventory()
            row = next(r for r in inv['plans'] if planId(r) == pid)
            return inventory.planFor(row, inv)
        return self.cached(('archivePlan', pid), make)

    def leksellPoints(self, flat):
        from .sessions import gridLeksell
        return gridLeksell(self.geo(), flat)

    def isodoseVolume(self, token, level, split=False):
        """cm3 with a dose of `level` or more (fine grid: `level` is at least the dose floor); with `split`, in the part of
        the grid nearer to target `token` than to any other target when the plan has several."""
        dose = self.array('dose.npy')
        hot = np.flatnonzero(np.asarray(dose) >= np.float64(level))      # as the region values: in double precision
        m = self.meta()
        how = self.regionIndex(token)
        targets = self.regionIndex('tgt')
        if split and token != 'tgt' and targets and len(targets[1]) > 1 and len(hot):
            from scipy.spatial import cKDTree
            pts = self.leksellPoints(hot)
            dist = []
            for i in targets[1]:
                f = self.indices(i)[0]
                dist.append(cKDTree(self.leksellPoints(f)).query(pts)[0] if len(f) else np.full(len(hot), np.inf))
            mine = [targets[1].index(i) for i in how[1]]               # a target of several structures: any of them
            hot = hot[np.isin(np.argmin(np.stack(dist), axis=0), mine)]
        return len(hot) * m['fineMm3'] / 1000.0


# ------------------------------------------------------------------------------------------------ the quantities
def atLeast(v, w, frac):
    """The value at least a fraction `frac` of the volume receives (dicomrt.atLeast)."""
    return dicomrt.atLeast(v, w, frac)


def hottest(v, w, cc):
    """The value the hottest `cc` cm3 receive or more; None when the region is smaller."""
    if w.sum() < cc * 1000 - 1e-9:
        return None
    order = np.argsort(v)[::-1]
    cw = np.cumsum(w[order])
    return float(v[order][min(np.searchsorted(cw, cc * 1000 - 1e-9), len(cw) - 1)])


def regionValue(key, x, v, w):
    """A statistic of the values `v` (weights w, mm3) for the catalogue key family of `key` (D, BED or SFED)."""
    if key.endswith('min'):
        return float(v.min())
    if key.endswith('mean'):
        return float((v * w).sum() / w.sum())
    if key.endswith('max'):
        return float(v.max())
    if key.endswith('{x}pct'):
        return atLeast(v, w, x / 100.0)
    if key.endswith('{x}cc'):
        return hottest(v, w, x)
    if key.endswith('Pct'):
        return float(100 * w[v >= x].sum() / w.sum())
    if key.startswith('V'):
        return float(w[v >= x].sum() / 1000.0)
    if key.startswith('Int'):
        return float((v * w).sum() / 1e6)
    raise ValueError(key)


def value(run, column, inv=None):
    """The value of one column for one run (number, text, or None when it does not apply or cannot be had);
    ValueError for a name that is not in the catalogue."""
    p = metrics.parse(column)
    c, x, region, t = p['entry'], p['x'], p['region'], p['treatment']
    key = c['key']
    if p['bedrock']:                                     # a dose column turned into a BED by BEDROCK
        return bedrockValue(run, p['bedrock'], value(run, column[:-len(p['bedrock']) - 1], inv))
    if p['source'] == 'gp':                              # the same quantity from the plan's TPS-values run
        gp = gpRun(run)
        return None if gp is None else value(gp, column[:-len('_gp')], inv)
    if run.isGp:
        if 'BED' in key or 'SFED' in key or key in ('Protraction', 'orderSensPct'):
            return None                                  # the RTDOSE holds the total dose only
        if c['regions'] is not None and run.cutByGrid(region):
            return None                                  # the RTDOSE grid ends inside the region: partial
    if t is not None:
        if key not in BED_KEYS:
            raise ValueError(f'{column}: _t<k> goes only with BED and SFED quantities')
        if not run.isSum or t not in (run.res.get('treatments') or []):
            return None
    if c['regions'] is None:
        return planValue(run, key, x, inv)
    if key in ('Rx', 'RxIso', 'PIV', 'PIV50', 'TVPIV', 'Coverage', 'Selectivity', 'CIpaddick', 'CIrtog', 'GIpaddick', 'CGI',
               'HIicru', 'HIrtog', 'QoC', 'BEDRx', 'BEDcoverage') + SPLIT:
        return targetValue(run, key, region, t)
    vals = run.values(region, t)
    if vals is None or not len(vals['w']):
        return None
    d, b, w = vals['dose'], vals['bed'], vals['w']
    ab = run.alphaBeta(region)
    if key == 'Vol':
        return float(w.sum() / 1000.0)
    if key == 'Protraction':
        if not vals['fine'].all() or run.isSum:      # a sum: no single exposure to set its BED against (as sessions.py)
            return None
        return float(b.mean() / max(bedmod.bedInstant(d, ab, run.fractions()).mean(), 1e-9))
    if key.startswith('SFED') or key.startswith('VSFED'):
        return regionValue(key.replace('SFED', 'X'), x, bedmod.sfed(b, ab), w)
    if 'BED' in key:
        return regionValue(key.replace('BED', 'X'), x, b, w)
    return regionValue(key, x, d, w)


SPLIT = ('PIVsplit', 'PIV50split', 'SelectivitySplit', 'CIpaddickSplit', 'CIrtogSplit', 'GIpaddickSplit', 'CGIsplit')


def targetValue(run, key, region, t):
    """A prescription quantity of a target region (Rx, PIV, the conformity and gradient indices, homogeneity, BEDRx,
    BEDcoverage), or None; the ...split quantities with the isodose volumes split between targets."""
    split = key in SPLIT
    if split:
        key = key[:-len('split')] if key.endswith('split') else key[:-len('Split')]
    rx, rxIso = run.prescription(region)
    if key == 'Rx':
        return rx
    if key == 'RxIso':
        return rxIso
    if rx is None or (run.isSum and key in ('BEDRx', 'BEDcoverage')):
        return None                     # a sum of sessions: no one course whose prescription its BED would be
    ab = run.alphaBeta(region)
    rxBed = rx + rx * rx / ab if run.fractions() == 1 else float(bedmod.bedInstant(rx, ab, run.fractions()))
    if key == 'BEDRx':
        return rxBed
    vals = run.values(region, t)
    if vals is None or not len(vals['w']):
        return None
    d, b, w = vals['dose'], vals['bed'], vals['w']
    vol = w.sum() / 1000.0
    if key == 'BEDcoverage':
        return float(w[b >= rxBed].sum() / w.sum())
    if key == 'HIicru':
        return (atLeast(d, w, 0.02) - atLeast(d, w, 0.98)) / max(atLeast(d, w, 0.5), 1e-9)
    if key == 'HIrtog':
        return float(d.max() / rx)
    if key == 'QoC':
        return float(d.min() / rx)
    tvpiv = float(w[d >= rx].sum() / 1000.0)
    if key == 'TVPIV':
        return tvpiv
    if key == 'Coverage':
        return tvpiv / vol
    piv = run.cached(('piv', region, 1.0, split), lambda: run.isodoseVolume(region, rx, split))
    if key == 'PIV':
        return piv
    if key == 'Selectivity':
        return tvpiv / piv if piv else None
    if key == 'CIpaddick':
        return tvpiv * tvpiv / (vol * piv) if piv else None
    if key == 'CIrtog':
        return piv / vol
    piv50 = run.cached(('piv', region, 0.5, split), lambda: run.isodoseVolume(region, rx / 2, split))
    if key == 'PIV50':
        return piv50
    if key == 'GIpaddick':
        return piv50 / piv if piv else None
    if key == 'CGI':                                  # Wagner 2003: mean of the conformity and the gradient score
        if not piv:
            return None
        reff = lambda v: (3 * v / (4 * np.pi)) ** (1 / 3)          # noqa: E731  (cm, from cm3)
        return float((100 * vol / piv + 100 - 100 * ((reff(piv50) - reff(piv)) - 0.3)) / 2)
    raise ValueError(key)


def planValue(run, key, x, inv=None):
    res, row = run.res, run.inventoryRow()
    s = res.get('settings') or {}
    c = res.get('check') or {}
    g = c.get('gamma') or {}

    def fromRow(k):
        return row.get(k) if row else None
    if key == 'patient':
        return res.get('pseudonym')
    if key == 'plan':
        return run.label()
    if key == 'archive':
        return fromRow('archive')
    if key == 'planName':
        return fromRow('planName')
    if key == 'planStatus':
        if run.isSum:
            parts = [memberRes(run, m).get('planStatus') or '?' for m in res.get('members', [])]
            return 'Exported' if parts and all(p == 'Exported' for p in parts) else ('; '.join(parts) or None)
        return res.get('planStatus') or fromRow('planStatus')
    if key == 'rtplanApproval':
        return res.get('rtplanApproval') or fromRow('rtplanApproval')
    if key in ('sessT', 'sessS', 'sessF'):
        if row is None:
            return None
        from . import sessions
        return sessions.placeOf(row, sessions.loadPlaces(run.outDir))[key[-1].lower()]
    if key == 'treatDate':
        return None if run.isSum else res.get('treatmentDate')
    if key == 'gpVersion':
        return fromRow('gammaPlanVersion')
    if key == 'gpAlgorithm':
        return fromRow('doseEngine')
    if key in ('nTargets', 'nOars'):
        st = run.structures()
        if st is not None:
            if key == 'nTargets':
                return len(run.targetGroups())
            return sum(x_['role'] == 'oar' for x_ in st)
        return len(res.get('targetStructures') or []) if key == 'nTargets' else None
    if key == 'nShots':
        return res.get('nShots')
    if key == 'nFractions':
        return None if run.isSum else run.fractions()
    if key == 'TDR':
        key, x = 'TDR{x}', 16
    if key in ('CDR', 'TDR{x}'):
        if run.isSum:
            return None
        plan = run.plan()
        if plan is None:
            return None
        if key == 'CDR':
            return plan.get('calibrationGyPerMin')
        if not float(x).is_integer() or int(x) not in (4, 8, 16):
            raise ValueError(f'TDR{x:g}: the collimator is 4, 8 or 16')
        # The TPS's own decay: the shots' beam-on time at the calibration date (the whole course, in the archive)
        # against their time on the treatment date (one fraction); older archives without those times decay
        # the calibration rate with the half-life the TPS uses
        at = [s.get('minutesAtCalibration') for s in plan['shots']]
        if at and None not in at and sum(at) > 0:
            tdr = plan['calibrationGyPerMin'] * sum(at) / (sum(s['minutes'] for s in plan['shots']) * plan.get('nFractions', 1))
        else:
            try:
                tdr = lgp.decayedRate(plan['calibrationGyPerMin'], plan['calibrationDate'], plan['treatmentDate'])
            except (KeyError, TypeError, ValueError):
                tdr = None
        of = {4: plan.get('outputFactor4'), 8: plan.get('outputFactor8'), 16: 1.0}[int(x)]
        return None if of is None or tdr is None else tdr * of
    if key in ('nSect{x}', 'nSectBlocked', 'SectBlockedPct', 'Sect{x}Pct', 'Sect{x}OpenPct'):
        if x is not None and (not float(x).is_integer() or int(x) not in (4, 8, 16)):
            raise ValueError(f"{key.replace('{x}', f'{x:g}')}: the collimator is 4, 8 or 16")
        plans = run.plans()
        if not plans:
            return None
        coll = [c for p in plans for s in p['shots'] for c, b in zip(s['collimator'], s['blocked'], strict=True) if not b]
        allSect = 8 * sum(len(p['shots']) for p in plans)
        blocked = allSect - len(coll)
        if key == 'nSectBlocked':
            return blocked
        if key == 'SectBlockedPct':
            return 100.0 * blocked / allSect if allSect else None
        n = sum(1 for c in coll if c == int(x))
        if key == 'nSect{x}':
            return n
        if key == 'Sect{x}Pct':
            return 100.0 * n / allSect if allSect else None
        return 100.0 * n / len(coll) if coll else None
    if key == 'collimators':
        return fromRow('collimators')
    if key == 'nMixedShots':
        return fromRow('mixedShots')
    if key == 'nBlockedShots':
        return fromRow('blockedShots')
    if key == 'gammaAngles':
        return fromRow('gamma')
    if key == 'beamOnMin':
        return res.get('beamOnMin')
    if key == 'treatMin':
        if run.isSum:
            parts = [memberRes(run, m).get('treatMin') for m in res.get('members', [])]
            return sum(parts) if parts and None not in parts else None
        return res.get('treatMin')
    simple = dict(doseRate='treatmentDayGyPerMin', calibDate='calibrationDate', skullModel='skull', frameSource='frameSource',
                  profile='profile', deliveryOrder='order', pauseModel='pauseModel', bedmapVersion='version',
                  profileSha='profileSha', analysedDate='finished',
                  IsoCheckMm='frameCheckMm')
    if key in simple:
        v = res.get(simple[key])
        return None if v == '' else v
    if key == 'alphaBeta':
        return s.get('alphaBeta')
    if key == 'repairFastH':
        return s.get('fastHalfLife')
    if key == 'repairSlowH':
        return s.get('slowHalfLife')
    if key == 'repairFastShare':
        c = s.get('partition')
        return None if c is None else 1 / (1 + c)
    if key == 'flags':
        flags = list(res.get('flags') or [])
        st = run.structures() or []
        if any(s['role'] != s['roleAtRun'] for s in st):
            flags.append('roles changed after the run: this table uses the new ones, the run\'s report the old ones')
        return ' | '.join(flags)
    if key == 'BED12Gy':
        return 12 + 144 / run.alphaBeta()
    if key == 'orderSensPct':
        o = res.get('orderSensitivityPct') or {}
        return max(o.values(), key=abs) if o else None
    if key in ('Gamma2pc1mm', 'Gamma3pc1mm'):
        v = (g.get('2%/1mm' if key == 'Gamma2pc1mm' else '3%/1mm') or {}).get('passRate')
        return None if v is None else 100 * v
    if key in ('Band50', 'Band25', 'Band10'):
        v = (c.get('bands') or {}).get({'Band50': '0.5', 'Band25': '0.25', 'Band10': '0.1'}[key])
        return None if v is None else 100 * v
    if key == 'Dice50':
        return c.get('dice50')
    if key == 'DiceShiftMm':
        return c.get('diceShiftMm')
    if key == 'V50Rtdose':
        return None if c.get('v50Mm3') is None else c['v50Mm3'] / 1000
    if key == 'BestScale':
        return c.get('bestScalar')
    if key == 'FocusVsRtplanPct':
        return (res.get('focusVsRtplanPct') or {}).get('median')
    if key in ('IsoCheckDice', 'IsoCheckShiftMm'):
        c = res.get('isodoseChecks') or []                   # the worst of the sum's isodose checks
        if not c:
            return None
        worst = max(c, key=lambda r: r['shiftMm'] if r['shiftMm'] == r['shiftMm'] else 1e9)
        return worst['dice'] if key == 'IsoCheckDice' else worst['shiftMm']
    if key == 'nSessions':
        return len(res.get('members') or []) if run.isSum else None
    if key == 'nTreatments':
        return len(res.get('treatments') or []) if run.isSum else None
    if key == 'IntervalDays':
        dates = sorted(m.get('treatmentDate') for m in res.get('members') or [] if m.get('treatmentDate'))
        return days(dates[0], dates[-1]) if run.isSum and dates else None
    if key in ('nFollowups', 'FollowupDays{x}'):
        f = followUps(run, inv)
        if key == 'nFollowups':
            return len(f)
        k = int(x)
        return days(lastDate(run), f[k - 1]) if 1 <= k <= len(f) and lastDate(run) else None
    raise ValueError(key)


class _OneFraction:
    """A run seen as one of its fractions (bedrockValue: n times the BED of dose / n)."""

    def __init__(self, run):
        self.res, self.isSum, self._run = run.res, False, run

    def fractions(self):
        return 1

    def alphaBeta(self, token=None):
        return self._run.alphaBeta(token)


def bedrockValue(run, method, dose):
    """BED (Gy_ab) of `dose` (Gy) by BEDROCK's own function: 'BRa9' bedrockApproximatedBed.calculateBed (Jones &
    Hopewell 2019, A9: the plan's shots as n equal isocentres; total time = the run's treatment time, beam-on and its
    pauses as the run modelled them, treatMin), 'BRss' bedrockSingleShot.calculateBed (Millar & Canney 1993, eq. 27:
    the whole beam-on time as one continuous exposure); with 'SFED' after either, the SFED of that BED (Gy).  Constants
    from the run.  A plan of n fractions: n times the BED of dose / n (its beam-on time and shots are one fraction's).
    None in a sum of sessions or without beam-on time and shots."""
    if method.endswith('SFED'):
        b = bedrockValue(run, method[:-len('SFED')], dose)
        return None if b is None else float(bedmod.sfed(b, run.alphaBeta()))
    res = run.res
    minutes, n = res.get('beamOnMin'), res.get('nShots')
    if dose is None or run.isSum or not minutes or not n:
        return None
    nFx = run.fractions()               # dose: the course; beam-on time and shots: one fraction
    if nFx > 1:
        one = bedrockValue(_OneFraction(run), method, float(dose) / nFx)
        return None if one is None else nFx * one
    module, _ = bedmod.bedrockModule(BR_MODULES[method], BEDROCK_PATH)
    if module is None:
        raise ValueError(f'_{method}: BEDROCK was not found (setting bedrockPath, BEDROCK_HOME or a BEDROCK folder)')
    s = res.get('settings') or {}
    s = dict(bedmod.DEFAULTS, **s)                     # a summary always holds them; the defaults are the one fallback
    cfg = dict(alphaBetaRatio=float(s['alphaBeta']), partitionCoefficient=float(s['partition']),
               fastRepairHalfLife=float(s['fastHalfLife']), slowRepairHalfLife=float(s['slowHalfLife']))
    hours = float(minutes) / 60.0
    if method == 'BRss':
        return float(module.calculateBed(hours, float(dose), cfg))
    if res.get('treatMin') is not None:                  # the run's treatment time: beam-on and its modelled pauses
        total = float(res['treatMin']) / 60.0
    else:                                                # a run without it: the fixed interval
        total = hours + (int(n) - 1) * float(res.get('intervalSeconds', bedmod.DEFAULTS['intervalSeconds'])) / 3600.0
    return float(module.calculateBed(float(dose), hours, total, int(n), cfg))


_GP_INDEX = {}


def gpRun(run):
    """The TPS-values run (profile gp) of the plan of `run` (itself when it is one), or None."""
    if run.isGp:
        return run
    if run.isSum:
        return None
    folder = os.path.join(run.outDir, 'plans')
    try:
        stamp = os.path.getmtime(folder)
    except OSError:
        return None
    key = os.path.abspath(folder)
    hit = _GP_INDEX.get(key)
    if hit is None or hit[0] != stamp:
        hit = (stamp, {r.res.get('plan'): r for r in runs(run.outDir, GP_PROFILE, sums=False)})
        with _CACHE_LOCK:
            _GP_INDEX[key] = hit
    return hit[1].get(run.res.get('plan'))


def memberRes(run, m):
    try:
        return readJson(os.path.join(run.outDir, 'plans', m['run'], 'summary.json'), encoding='utf-8')
    except (OSError, ValueError, KeyError):
        return {}


def lastDate(run):
    """The treatment date a follow-up is counted from: the plan's; in a sum, its last session's."""
    if run.isSum:
        dates = sorted(m.get('treatmentDate') for m in run.res.get('members') or [] if m.get('treatmentDate'))
        return dates[-1] if dates else None
    return run.res.get('treatmentDate')


def days(a, b):
    from datetime import date
    try:
        return (date.fromisoformat(str(b)[:10]) - date.fromisoformat(str(a)[:10])).days
    except ValueError:
        return None


def followUps(run, inv=None):
    """Dates of the confirmed follow-up MR (m in the folder name) of the plan (a sum: of any of its plans), in order."""
    from . import coreg
    if inv is None:
        try:
            inv = run.inventory()
        except (OSError, ValueError):
            return []
    plans = [m['plan'] for m in run.res.get('members') or []] if run.isSum else [run.res.get('plan')]
    series = {coreg.seriesKey(s['uid']): s for s in inv.get('series', [])}
    st = coreg.Store(run.outDir)
    out = set()
    for p in plans:
        for rec in st.confirmed(p).values():
            s = series.get(rec.get('source'))
            if s and s.get('followUp') is not None and s.get('date'):
                out.add((s['date'], s['uid']))
    return [d for d, _ in sorted(out)]


# ------------------------------------------------------------------------------------------------------- the table
def table(runList, columns, progress=None, unread=None):
    """[[value per column] per run] and {column: error text}: names not in the catalogue, and a cell that could not be
    read (a damaged or locked file of that run, or any other error; the cell is empty, the other runs are computed; a
    quantity that does not apply to a run is None without an error).  unread: a set that gets the columns of every cell
    that raised, not to be cached."""
    errors = {}
    for col in columns:
        try:
            metrics.parse(col)
        except ValueError as e:
            errors[col] = str(e)
    unknown = set(errors)
    invs = {}                                          # the inventory of each output folder, read once
    rows = []
    for n, run in enumerate(runList):
        row = []
        if run.inv is None:
            if run.outDir not in invs:
                try:
                    from . import inventory
                    invs[run.outDir] = inventory.load(run.outDir)
                except (OSError, ValueError):
                    invs[run.outDir] = None
            run.inv = invs[run.outDir]
        for col in columns:
            if col in unknown:
                row.append(None); continue
            try:
                row.append(value(run, col, run.inv))
            except Exception as e:  # noqa: BLE001  (one cell never stops the table)
                row.append(None)
                if unread is not None:
                    unread.add(col)
                errors[col] = f'{run.folder}: {type(e).__name__}: {e}'
        rows.append(row)
        run.close()                                   # the arrays of one run at a time
        gp = gpRun(run)
        if gp is not None:
            gp.close()
        if progress:
            progress(n + 1, len(runList))
    return rows, errors


def text(v, decimals=4):
    """A cell as text: numbers with up to `decimals` significant places after the point, None empty."""
    if v is None:
        return ''
    if isinstance(v, (bool, np.bool_)):
        return str(int(v))
    if isinstance(v, (int, np.integer)):
        return str(int(v))
    if isinstance(v, (float, np.floating)):
        if not np.isfinite(v):
            return ''
        return f'{float(v):.{decimals}g}' if abs(v) >= 1e-3 or v == 0 else f'{float(v):.{max(decimals - 1, 0)}e}'
    return str(v)


def writeXlsx(path, columns, rows):
    """The table as an Excel workbook: numbers as numbers (8 significant digits, as in the CSV), the header frozen."""
    from openpyxl import Workbook
    from openpyxl.styles import Font
    wb = Workbook()
    ws = wb.active
    ws.title = 'BEDMAP'
    ws.append(columns)
    for c in ws[1]:
        c.font = Font(bold=True)
    for r in rows:
        ws.append([float(f'{v:.8g}') if isinstance(v, float) and v == v else
                   (None if v is None or (isinstance(v, float) and v != v) else v) for v in r])
    ws.freeze_panes = 'A2'
    wb.save(path)


def writeCsv(path, columns, rows):
    with open(path, 'w', newline='', encoding='utf-8') as f:
        w = csv.writer(f)
        w.writerow(columns)
        w.writerows([[text(v, 8) for v in r] for r in rows])
