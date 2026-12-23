# Copyright (C) 2026 Alperen Sözer
# SPDX-License-Identifier: AGPL-3.0-or-later
# Free software under the GNU Affero General Public License, version 3 or later (LICENSE); commercial licence: COMMERCIAL.md.
"""The sessions of a patient and their BED summed voxel by voxel.

Tree: patient -> treatment t -> stage s (volume-staged) -> fraction f -> plan.  Each plan's place comes from the name
of its archive (ALPHA-t2-s1-f1.lgp, inventory.parseName) and can be changed in the window (<output>/sessions.json);
an unnamed plan stands alone until it is placed.

The sum: every plan of the patient is run on its own (its BED holds its own delivery, pauses and repair).  Sessions on
different days add: the interaction between two sessions decays with the repair half-times (Millar-Canney; slow
component 2.16 h, so below 1e-3 after a day), and BEDs of separate sessions are summed.  The plans are carried into the
Leksell frame of the first plan (the reference: lowest t, s, f) through registrations the user confirmed (coreg.py:
the planning stack of each other plan registered to the reference plan) and resampled on one Leksell box (0.5 mm) that
covers where any plan gives 1 Gy or more (the BED floor of a run; computed in pieces).  Written per treatment (t1,
t2 ...: the stages and fractions of that treatment) and in total; each structure of every plan is reported under each
treatment's sum and the total.  The total over treatments years apart is an upper bound: the LQ model has no long-term
tissue recovery.  Below a run's dose floor (and outside the box) each plan's 2 mm grid (far.npz) stands in,
as in the run's own structure statistics.

Output: <output>/plans/<pseudonym>__sessions__<profile>/ (the same files as a plan run: the dose and BED maps, grid.json,
summary.json, structures.csv, dvh.csv, report.html; plus the map bed_t<n> per treatment, in the form of the runs'
maps, maps.py), so the window shows it like a plan.
"""
import csv
import json
import os
import re
import time

import numpy as np
from scipy.ndimage import map_coordinates

from .arrays import awakeSeconds
from .files import readJson
from . import bed as bedmod
from . import coreg, dicomrt, files, inventory, lgp, maps, report, skull, structures
from .inventory import planId

FILE = 'sessions.json'
SUM_SPACING, SUM_MARGIN = 0.5, 5.0   # mm: the sum box and its margin around the dose
CROP_GY = 1.0                        # the box covers where any plan gives this dose or more (the BED floor of a run)
CHUNK = 1_000_000                    # voxels per piece
SFED_LEVELS = files.SFED_LEVELS
KIND = files.SUM_KIND


def loadPlaces(outDir):
    try:
        return readJson(os.path.join(outDir, FILE), encoding='utf-8')
    except (OSError, ValueError):
        return {}


def savePlace(outDir, pid, place):
    """place: dict(t, s, f, include) or None (back to the archive name)."""
    data = loadPlaces(outDir)
    if place is None:
        data.pop(pid, None)
    else:
        data[pid] = place
    with files.atomic(os.path.join(outDir, FILE), 'w', encoding='utf-8') as f:
        json.dump(data, f, indent=1)


def placeOf(row, places):
    """dict(t, s, f, include, named) of a plan: the user's choice, else its archive name; unnamed and unplaced: not
    included in a sum."""
    pid = planId(row)
    if pid in places:
        return dict(places[pid], named=bool(row.get('named')), set=True)
    s = row.get('session')
    return dict(t=s['t'], s=s['s'], f=s['f'], include=True, named=True, set=False) if s else \
        dict(t=1, s=1, f=1, include=False, named=False, set=False)


def fractionSiblings(inv, outDir, row):
    """The other included plans of the patient in the same treatment and stage with another fraction number: when
    there are any, each of these plans is one delivered fraction, and the archive's number of fractions is the course
    they make up together (the session sum gives the course)."""
    places = loadPlaces(outDir)
    me = placeOf(row, places)
    if not me['include']:
        return []
    out = []
    for r in inv['plans']:
        if r['pseudonym'] != row['pseudonym'] or r.get('phantom') or planId(r) == planId(row):
            continue
        p = placeOf(r, places)
        if p['include'] and (p['t'], p['s']) == (me['t'], me['s']) and p['f'] != me['f']:
            out.append(planId(r))
    return out


def members(inv, outDir, pseudonym):
    """The included plans of a patient, ordered by (t, s, f, treatment date): [(row, place)]."""
    return _grouped(inv, outDir).get(pseudonym, [])


def _grouped(inv, outDir):
    """{pseudonym: the included plans ordered as members gives them}, the places read once."""
    places = loadPlaces(outDir)
    out = {}
    for r in inv['plans']:
        if not r.get('phantom'):
            p = placeOf(r, places)
            if p['include']:
                out.setdefault(r['pseudonym'], []).append((r, p))
    for rows in out.values():
        rows.sort(key=lambda x: (x[1]['t'], x[1]['s'], x[1]['f'], x[0].get('treatmentDate') or ''))
    return out


def patients(inv, outDir):
    """Patients with two or more included plans: {pseudonym: [(row, place)]}."""
    return {p: m for p, m in _grouped(inv, outDir).items() if len(m) >= 2}


def tree(inv, outDir):
    """{pseudonym: {t: {s: {f: [planId]}}}} of every plan (included or not, see placeOf)."""
    places = loadPlaces(outDir)
    out = {}
    for r in inv['plans']:
        p = placeOf(r, places)
        out.setdefault(r['pseudonym'], {}).setdefault(p['t'], {}).setdefault(p['s'], {}).setdefault(p['f'], []).append(planId(r))
    return out


_STACKS = {}


def frameStack(row, inv):
    """The planning image stack of a row's archive plan that a sum is registered through (lgp.defaultStack), or None
    when it has no registered stack.  The archive is parsed once per file version."""
    rel = row.get('archiveRel') or row.get('rtplanRel') or ''          # a plan without its archive: its RTPLAN file
    path = os.path.join(inv.get('root') or '', rel)
    stamp = (os.path.getmtime(path), os.path.getsize(path)) if rel and os.path.isfile(path) else None
    key = (path, stamp, row['archive'], row.get('planKey', row['key']))
    if stamp is None or key not in _STACKS:
        plan = inventory.planFor(row, inv)
        value = lgp.defaultStack(plan) if lgp.hasFrame(plan) else None
        if stamp is None:
            return value
        _STACKS[key] = value
    return _STACKS[key]


def registrationKeys(inv, outDir, pseudonym):
    """The registrations a sum needs: (reference plan, source key of each other plan's planning stack).  A plan without
    a registered image stack has none and cannot be carried into the reference frame (status: noStack)."""
    m = members(inv, outDir, pseudonym)
    if len(m) < 2:
        return []
    ref = planId(m[0][0])
    out = []
    for row, _ in m[1:]:
        stack = frameStack(row, inv)
        if stack is not None:
            out.append((ref, coreg.stackKey(planId(row), stack)))
    return out


def requestRegistrations(inv, outDir, pseudonyms=None):
    """Add the registrations every sum needs to the plans' chosen sources (they are then queued like any other)."""
    st = coreg.Store(outDir)
    sel = st.selected()
    for p, m in patients(inv, outDir).items():
        if pseudonyms is not None and p not in pseudonyms:
            continue
        for ref, key in registrationKeys(inv, outDir, p):
            if key not in sel.get(ref, []):
                st.select(ref, sel.get(ref, []) + [key]); sel = st.selected()


def dateFlags(parts):
    """Flags of the members' delivery days: sessions on the same day or on consecutive days (possibly less than a day
    apart: their repair overlap is not in the sum), members without a date; every fraction of a fractionated member
    counts with its own day."""
    from datetime import date
    days, undated = [], []
    for p in parts:
        name = p['res'].get('plan') or p['row'].get('key') or '?'
        ds = p['res'].get('fractionDates') or [p['res'].get('deliveryDate') or p['row'].get('treatmentDate')]
        for d in ds:
            try:
                days.append((date.fromisoformat(str(d)[:10]), name))
            except (TypeError, ValueError):
                undated.append(name)
    out = []
    byDay = {}
    for d, n in days:
        byDay.setdefault(d, []).append(n)
    same = sorted(d.isoformat() for d, ns in byDay.items() if len(ns) > 1)
    if same:
        out.append('sessions on the same day (' + ', '.join(same) + '): their repair overlap is not in the sum')
    seq = sorted(byDay)
    near = [f'{a.isoformat()} and {b.isoformat()}' for a, b in zip(seq, seq[1:]) if (b - a).days == 1]
    if near:
        out.append('sessions on consecutive days (' + '; '.join(near) + '): less than a day apart their repair overlap '
                   '(above 0.1 % within a day) is not in the sum')
    if undated:
        out.append('no delivery date for ' + ', '.join(sorted(set(undated))) + ': how far apart the sessions were is not known')
    return out


def runIndex(outDir):
    """{(plan, profile): folder of its latest finished run} over the run folders of an output folder (one scan)."""
    best = {}
    for _, p, r in files.runSummaries(outDir, ordered=False):
        if r.get('kind') != KIND:
            key, t = (r.get('plan'), r.get('profile')), files.runOrder(r, p)
            if key not in best or t > best[key][0]:
                best[key] = (t, os.path.dirname(p))
    return {k: v[1] for k, v in best.items()}


def runFolder(outDir, pid, profile, index=None):
    """The finished run of plan `pid` with `profile` (latest), or None; index: a runIndex of outDir, to look up many."""
    return (runIndex(outDir) if index is None else index).get((pid, profile))


def profilesRun(outDir, pids):
    """The profiles the plans `pids` were run with (any of them)."""
    out = {r.get('profile') for _, _, r in files.runSummaries(outDir, ordered=False) if r.get('kind') != KIND and r.get('plan') in pids}
    from .profiles import GP_PROFILE
    return sorted(out - {None, GP_PROFILE})                # TPS values: no BED to sum


def status(inv, outDir, pseudonym, profile, index=None):
    """What a sum still needs: dict(ready, runs (plans not run with the profile), registrations (not confirmed:
    {source: state}), rejected, noStack (plans without a registered image stack: they cannot be summed)).  index: a
    runIndex of outDir, when many patients are looked at."""
    m = members(inv, outDir, pseudonym)
    index = runIndex(outDir) if index is None else index
    runs = [planId(r) for r, _ in m if runFolder(outDir, planId(r), profile, index) is None]
    st = coreg.Store(outDir)
    regs, rejected = {}, []
    keys = registrationKeys(inv, outDir, pseudonym)
    linked = {coreg.splitStack(inv, k.split(':', 1)[1])[0] for _, k in keys}
    noStack = [planId(r) for r, _ in m[1:] if planId(r) not in linked]      # no image stack: no registration possible
    for ref, key in keys:
        rec = st.get(coreg.recordId(ref, key)) or {}
        if rec.get('state') == 'rejected':
            rejected.append(key)
        elif rec.get('state') != 'confirmed':
            regs[key] = rec.get('state') or 'not queued'
    return dict(ready=len(m) >= 2 and not runs and not regs and not rejected and not noStack, runs=runs, registrations=regs,
                rejected=rejected, noStack=noStack)


# ------------------------------------------------------------------------------------------------------ the sum
def gridLeksell(geo, flat):
    """Leksell points (the plan's own frame) of the voxels `flat` (indices into the grid's flat order)."""
    idx = np.stack(np.unravel_index(np.asarray(flat), tuple(geo['shape'])), 1).astype(float)
    return indexLeksell(geo, idx)[0]


def indexLeksell(geo, idx, leksellToDicom=None):
    """(Leksell points, DICOM points) of the grid indices `idx` (n, 3) of a run's grid (grid.json).  A DICOM grid: its
    DICOM points carried into the Leksell frame by its leksellToDicom (else the one given; no Leksell points without
    either).  A Leksell grid: its origin and spacing, DICOM points None."""
    if geo.get('dicomAxes'):
        P = np.array(geo['dicomOrigin'], float) + idx @ np.array(geo['dicomAxes'], float).T
        L2D = geo.get('leksellToDicom') or leksellToDicom
        if L2D is None:
            return None, P
        D2L = np.linalg.inv(np.array(L2D, float))
        return P @ D2L[:3, :3].T + D2L[:3, 3], P
    return np.array(geo['leksellOrigin'], float) + idx * float(geo.get('spacing', 1.0)), None


def sampleGrid(geo, values, pointsLeksell):
    """Values of a plan's grid (flat, grid order) at Leksell points of that plan's frame; 0 outside the grid."""
    shape = tuple(geo['shape'])
    if geo.get('dicomAxes'):
        L2D = np.array(geo['leksellToDicom'], float)
        P = pointsLeksell @ L2D[:3, :3].T + L2D[:3, 3]
        idx = (P - np.array(geo['dicomOrigin'], float)) @ np.linalg.inv(np.array(geo['dicomAxes'], float)).T
    else:
        idx = (pointsLeksell - np.array(geo['leksellOrigin'], float)) / float(geo['spacing'])
    return map_coordinates(np.asarray(values).reshape(shape), idx.T, order=1, mode='constant', cval=0.0)


def loadFar(folder):
    """The 2 mm grid of a run (far.npz) as full arrays: dict(origin, spacing, shape, dose, bed), or None."""
    path = os.path.join(folder, 'far.npz')
    if not os.path.exists(path):
        return None
    z = np.load(path)
    shape = tuple(int(x) for x in z['shape'])
    full = {}
    for k in ('dose', 'bed'):
        a = np.zeros(int(np.prod(shape)), np.float32)
        a[z['head']] = z[k]
        full[k] = a.reshape(shape)
    return dict(origin=np.asarray(z['origin'], float), spacing=float(z['spacing']), shape=shape, head=z['head'], **full)


def farOutside(parts, lo, hi, treatments, voxelMm=0.0):
    """Points of the reference plan's 2 mm grid in the head whose cells reach outside the box's voxels (centres lo..hi
    at voxelMm, reference Leksell frame), with every plan's dose and BED there from its own 2 mm grid and which of each
    cell's sub-points the box covers (planrun.cellShares): dict(points, dose, bedT {t: BED}, spacing, bits).  A plan
    folder without far.npz is not whole (a run writes it): FileNotFoundError naming it."""
    fars = [p.get('far') or loadFar(p['folder']) for p in parts]
    for p, f in zip(parts, fars):
        if f is None:
            raise FileNotFoundError(f"{p['folder']}: no far.npz (the folder is not a whole run: run the plan again)")
    ref = fars[0]
    pts = ref['origin'] + np.stack(np.unravel_index(ref['head'], ref['shape']), 1) * ref['spacing']
    from .planrun import COVER_OFFSETS
    a, b = np.asarray(lo, float) - voxelMm / 2.0, np.asarray(hi, float) + voxelMm / 2.0
    sub = pts[:, None, :] + COVER_OFFSETS[None, :, :]                # the box's voxels cover a sub-point inside them
    inBox = np.all((sub >= a) & (sub <= b), axis=2)
    bits = (inBox * (np.uint32(1) << np.arange(len(COVER_OFFSETS), dtype=np.uint32))).sum(axis=1, dtype=np.uint32)
    keep = ~inBox.all(axis=1)
    pts, bits = pts[keep], bits[keep]
    dose = np.zeros(len(pts)); bedT = {t: np.zeros(len(pts)) for t in treatments}
    for p, f in zip(parts, fars):
        own = pts @ p['Ainv'][:3, :3].T + p['Ainv'][:3, 3]
        idx = ((own - f['origin']) / f['spacing']).T
        dose += map_coordinates(f['dose'], idx, order=1, mode='constant', cval=0.0)
        bedT[p['place']['t']] += map_coordinates(f['bed'], idx, order=1, mode='constant', cval=0.0)
    return dict(points=pts, dose=dose, bedT=bedT, spacing=ref['spacing'], bits=bits)


def toReference(inv, outDir, ref, row):
    """4x4 Leksell (plan `row`) -> Leksell (reference plan), from the confirmed registration; identity for the reference."""
    if planId(row) == ref:
        return np.eye(4), 'reference'
    plan = inventory.planFor(row, inv)
    stack = lgp.defaultStack(plan)
    rec = coreg.Store(outDir).get(coreg.recordId(ref, coreg.stackKey(planId(row), stack)))
    if not rec or rec.get('state') != 'confirmed':
        raise RuntimeError(f'{planId(row)}: its registration to {ref} is not confirmed')
    return np.array(rec['movingToLeksell'], float) @ lgp.leksellToDicom(plan, stack), rec['method']


ISODOSE_NAME = re.compile(r'^\*?(?P<plan>.+?)_(?P<target>[^_]+)_(?P<gy>\d+(?:\.\d+)?)Gy@(?P<pct>\d+(?:\.\d+)?)%$')


def isodoseChecks(tests, parts):
    """Isodose surfaces the TPS carried from an earlier session into a later one ('*Plan1_TgtA_18.0Gy@50%' in the
    later plan's RTSTRUCT, through the TPS's own registration): each against that earlier plan's dose at the same level,
    carried by BEDMAP's registration.  [dict(test, source part, level)]; the source is the other session whose plan has
    that name, else the only earlier session."""
    out = []
    for x in tests:
        m = ISODOSE_NAME.match(x['item']['name'])
        if not m:
            continue
        others = [p for p in parts if p is not x['part']]
        named = [p for p in others if p['planName'] == m.group('plan')]
        earlier = [p for p in others if parts.index(p) < parts.index(x['part'])]
        source = named[0] if len(named) == 1 else earlier[0] if len(earlier) == 1 else None
        if source is not None:
            out.append(dict(test=x, source=source, level=float(m.group('gy')), both=0, ours=0, theirs=0))
    return out


def compute(inv, outDir, pseudonym, profile, log=print, language='en'):
    """Sum the BED (and dose) of the patient's sessions; returns the output folder.  The steps:

      members      m: the patient's runs with their place (treatment t, stage s, fraction f); ref: the first, whose
                   Leksell frame is the frame of the sum; per run A: its frame -> the reference frame (toReference)
      box          lo, hi, shape: one Leksell box at SUM_SPACING around where any run gives CROP_GY or more
      structures   tests: every structure of every run (the skull of the reference run only), each tested in its own
                   run's frame (L2D for RTSTRUCT contours)
      sum          a piece of the box at a time: each run's dose and BED sampled there (below its dose floor, its 2 mm
                   grid), added to dose and to bedT[t] (the BED of treatment t); total = sum over t, sfed from total;
                   the TPS's isodose surfaces carried into a later session checked against our dose (checks)
      statistics   per structure, the box and (outside it) the runs' 2 mm grids (coarse), as a plan run does
      outputs      written to <folder>.partial and moved into place"""
    t0 = awakeSeconds()
    m = members(inv, outDir, pseudonym)
    index = runIndex(outDir)                                     # the run folders scanned once for every member
    s = status(inv, outDir, pseudonym, profile, index)
    if not s['ready']:
        raise RuntimeError(f'{pseudonym}: not ready ({s})')
    ref = planId(m[0][0])
    log('=' * 78)
    log(f'{pseudonym}  sessions: ' + ', '.join(f"{planId(r)} (t{p['t']} s{p['s']} f{p['f']})" for r, p in m) + f'; profile {profile}')
    parts, settings = [], None
    for row, place in m:
        folder = runFolder(outDir, planId(row), profile, index)
        res = readJson(os.path.join(folder, 'summary.json'), encoding='utf-8')
        if settings is None:
            settings = res.get('settings')
        elif res.get('settings') != settings:
            raise RuntimeError(f"{planId(row)}: BED constants differ from {ref} ({res.get('settings')} vs {settings})")
        geo = readJson(os.path.join(folder, 'grid.json'), encoding='utf-8')
        A, method = toReference(inv, outDir, ref, row)
        d = maps.load(folder, 'dose')
        where = np.flatnonzero(d >= CROP_GY)                      # where this plan gives a dose worth summing
        if not where.size:
            where = np.array([0, d.size - 1])
        own = gridLeksell(geo, where) @ A[:3, :3].T + A[:3, 3]
        parts.append(dict(row=row, place=place, folder=folder, res=res, geo=geo, A=A, Ainv=np.linalg.inv(A), method=method,
                          lo=own.min(axis=0), hi=own.max(axis=0), planName=row.get('planName')))
        del own, where, d
        log(f"  {planId(row)}: t{place['t']} s{place['s']} f{place['f']}, treated {row.get('treatmentDate')}, {method}, "
            f"grid {'x'.join(map(str, geo['shape']))}")
    ab = settings['alphaBeta']
    # one Leksell box (reference frame) around the region where any plan gives CROP_GY or more, at SUM_SPACING
    lo = np.floor((np.min([p['lo'] for p in parts], axis=0) - SUM_MARGIN) / SUM_SPACING) * SUM_SPACING
    hi = np.ceil((np.max([p['hi'] for p in parts], axis=0) + SUM_MARGIN) / SUM_SPACING) * SUM_SPACING
    shape = tuple(int(round((b - a) / SUM_SPACING)) + 1 for a, b in zip(lo, hi))
    n, voxel = int(np.prod(shape)), SUM_SPACING ** 3
    log(f"  box {'x'.join(map(str, shape))} at {SUM_SPACING:g} mm in the Leksell frame of {ref} (where a plan gives "
        f"{CROP_GY:g} Gy or more, +{SUM_MARGIN:g} mm)")
    treatments = sorted({p['place']['t'] for p in parts})
    dose = np.zeros(n, np.float32)
    bedT = {t: np.zeros(n, np.float32) for t in treatments}
    # structures of every plan (the skull of the reference plan only), tested in each plan's own frame
    L2Dref, tests = None, []
    for p in parts:
        row, plan = p['row'], inventory.planFor(p['row'], inv)
        L2D = np.array(p['geo']['leksellToDicom'], float) if p['geo'].get('leksellToDicom') else \
            (lgp.leksellToDicom(plan) if lgp.hasFrame(plan) else None)
        if L2Dref is None:
            L2Dref = L2D
        rtss = dicomrt.structureMasks(row['rtstruct'], skipStar=False) if row.get('rtstruct') and L2D is not None else {}
        arch = dicomrt.archiveMasks(plan)
        from . import extra
        p['unreadExtra'] = unread = []                            # extra structures that could not be read: flagged
        arch = dict(arch, **{'extra:' + k: m for k, m in extra.masks(outDir, planId(row), L2D, coreg.Store(outDir), unread).items()})
        tag = f"t{p['place']['t']}s{p['place']['s']}f{p['place']['f']}"
        listed = row.get('structures') or []
        if p is parts[0] and not any(s['role'] == 'skull' for s in listed) and plan.get('skullRadii'):
            surface, note = skull.ssiSkull(plan['skullRadii'])     # no exported *Skull: the head the run used, as there
            listed = listed + [dict(name='Skull', key='lgp:Skull', source='skull model', type=note, role='skull')]
            arch['Skull'] = surface
        for it in structures.resolved(planId(row), listed, outDir):
            if it['role'] == 'exclude' or (it['role'] == 'skull' and p is not parts[0]):
                continue
            mask = rtss.get(it['name']) if it['key'].startswith('rtss:') else arch.get(it['key'] if it['key'].startswith('extra:') else it['name'])
            if mask is not None:
                rx = structures.prescription(it, plan['targets']) if it['role'] == 'target' else (None, None)
                tests.append(dict(part=p, item=it, mask=mask, L2D=L2D if it['key'].startswith('rtss:') else None,
                                  name=f"{tag} {it['label']}", pieces=[], rx=rx))
    arrays = [(p, maps.load(p['folder'], 'dose'), maps.load(p['folder'], 'bed')) for p in parts]
    checks = isodoseChecks(tests, parts)
    sources = {id(c['source']) for c in checks}
    for p, d, b in arrays:            # a run's fine maps hold BED at or above its dose floor and on its structures' voxels
        p['far'] = loadFar(p['folder'])
        p['full'] = (np.asarray(b) > 0).astype(np.float32)          # 1 where the fine voxel has its BED
    for a in range(0, n, CHUNK):                                  # in pieces: the box can hold tens of millions of voxels
        k = np.arange(a, min(a + CHUNK, n))
        box = lo + np.stack(np.unravel_index(k, shape), 1) * SUM_SPACING
        pieceDose = {}
        for p, d, b in arrays:
            own = box @ p['Ainv'][:3, :3].T + p['Ainv'][:3, 3]          # the piece in this plan's Leksell frame
            dq, bq = sampleGrid(p['geo'], d, own), sampleGrid(p['geo'], b, own)
            # as in the run: where a point reads a fine voxel without BED (below the floor), the 2 mm grid
            low = sampleGrid(p['geo'], p['full'], own) < 1 - 1e-6 if p['far'] is not None else None
            if low is not None and low.any():
                f = p['far']
                idx = ((own[low] - f['origin']) / f['spacing']).T
                dq[low] = map_coordinates(f['dose'], idx, order=1, mode='constant', cval=0.0)
                bq[low] = map_coordinates(f['bed'], idx, order=1, mode='constant', cval=0.0)
            dose[k] += dq
            bedT[p['place']['t']][k] += bq
            if id(p) in sources:
                pieceDose[id(p)] = dq
            for x in tests:
                if x['part'] is p:
                    q = own if x['L2D'] is None else own @ x['L2D'][:3, :3].T + x['L2D'][:3, 3]
                    x['hit'] = np.asarray(x['mask'].inside(q), bool)          # this piece's voxels in the structure
                    x['pieces'].append(k[x['hit']])
        for c in checks:                                          # the TPS's isodose against ours, voxel by voxel
            theirs, ours = c['test']['hit'], pieceDose[id(c['source'])] >= c['level']
            c['both'] += int((theirs & ours).sum()); c['ours'] += int(ours.sum()); c['theirs'] += int(theirs.sum())
    del arrays
    for p in parts:
        p.pop('full', None)
    for x in tests:                     # each structure's box voxels as ascending indices (a box-sized mask each: GB)
        pieces = x.pop('pieces')
        x['inside'] = np.concatenate(pieces) if pieces else np.zeros(0, np.int64)
        x.pop('hit', None)
    d = b = None                                              # the last run's maps: let their files go (Windows)
    total = sum(bedT.values())
    sfed = bedmod.sfed(total, ab).astype(np.float32)
    # dates: sessions on the same day interact (repair), which the sum leaves out
    flags = ['the total over treatments is an upper bound: the LQ model has no long-term tissue recovery'] if len(treatments) > 1 else []
    flags += dateFlags(parts)
    for p in parts:
        for name, why in p.get('unreadExtra') or []:
            flags.append(f"{p['res'].get('plan') or '?'}: the extra structure {name} is left out ({why})")
    tissues = sorted({n for p in parts for n in (p['res'].get('tissues') or {})})
    if tissues:                                       # the runs' maps of other tissues are not summed
        flags.append(f"structures with the BED constants of another tissue ({', '.join(tissues)}) are summed with the "
                     f"run's own constants")
    from .compare import equivalentShift
    isoChecks = []
    for c in checks:
        dice = 2 * c['both'] / max(c['ours'] + c['theirs'], 1)
        r = dict(structure=c['test']['name'], fromPlan=planId(c['source']['row']), levelGy=c['level'], dice=dice,
                 shiftMm=equivalentShift(dice, c['theirs'] * voxel), oursCc=c['ours'] * voxel / 1000,
                 gammaPlanCc=c['theirs'] * voxel / 1000)
        isoChecks.append(r)
        log(f"  check: {r['structure']} (the TPS's {r['levelGy']:g} Gy of {r['fromPlan']}) against ours: Dice {dice:.3f}, "
            f"equivalent shift {r['shiftMm']:.2f} mm, {r['oursCc']:.2f} / {r['gammaPlanCc']:.2f} cc")
        if not r['shiftMm'] <= 1.0:
            flags.append(f"{r['structure']}: our {r['levelGy']:g} Gy of {r['fromPlan']} is {r['shiftMm']:.1f} mm (equivalent "
                         f"shift) from the TPS's; check the registration")
    # outside the box (every plan below CROP_GY there) the structures take the plans' own 2 mm grids (far.npz of a run)
    coarse = farOutside(parts, lo, hi, treatments, SUM_SPACING)
    cTotal = sum(coarse['bedT'].values())
    cSfed = bedmod.sfed(cTotal, ab)
    cVoxel = coarse['spacing'] ** 3
    targets = np.zeros(n, bool)
    table, dvh, histograms = [], ['structure,metric,level,volume_mm3'], {}
    regionMeta, regionArrays = [], {}                    # every structure's voxels, for the Output tab (regions.npz)
    for x in tests:
        inside, it, name, mask = x['inside'], x['item'], x['name'], x['mask']
        p = x['part']
        own = coarse['points'] @ p['Ainv'][:3, :3].T + p['Ainv'][:3, 3]
        if x['L2D'] is not None:
            own = own @ x['L2D'][:3, :3].T + x['L2D'][:3, 3]
        cin = np.asarray(mask.inside(own), bool) if len(own) else np.zeros(0, bool)
        A = p['Ainv'][:3, :3].T if x['L2D'] is None else p['Ainv'][:3, :3].T @ x['L2D'][:3, :3].T
        c0 = p['Ainv'][:3, 3] if x['L2D'] is None else p['Ainv'][:3, 3] @ x['L2D'][:3, :3].T + x['L2D'][:3, 3]
        from .planrun import cellShares
        share = (cellShares(coarse['points'], cin, coarse['bits'], lambda P: mask.inside(P @ A + c0))
                 if len(own) else np.zeros(0))                              # a cell the box covers in part: its share
        cin = share > 0
        regionArrays[f'f{len(regionMeta)}'], regionArrays[f'c{len(regionMeta)}'] = inside, np.flatnonzero(cin)
        regionArrays[f'w{len(regionMeta)}'] = share[cin].astype(np.float32)
        regionMeta.append(dict(label=name, name=it['name'], role=it['role'], key=it['key'], source=it['source'],
                               contourMm3=float(getattr(mask, 'volumeMm3', np.nan)), rx=x['rx'][0], rxIso=x['rx'][1],
                               plan=planId(p['row'])))
        if not inside.size and not cin.any():
            continue
        if it['role'] == 'target':
            targets[inside] = True
        w = np.concatenate([np.full(inside.size, voxel), cVoxel * share[cin]])
        b = np.concatenate([total[inside], cTotal[cin]]).astype(np.float64)
        d = np.concatenate([dose[inside], coarse['dose'][cin]]).astype(np.float64)
        sf = np.concatenate([sfed[inside], cSfed[cin]]).astype(np.float64)
        r = dicomrt.structureRow(name, it['role'], it['source'], getattr(mask, 'volumeMm3', np.nan), d, b, sf, w, int(inside.size))
        for t in treatments:
            bt = np.concatenate([bedT[t][inside], coarse['bedT'][t][cin]])
            r[f'BEDmean_t{t}'], r[f'BEDmax_t{t}'] = float((bt * w).sum() / w.sum()), float(bt.max())
        table.append(r)
        histograms[name] = dict(dose=report.curves(d, w), bed=report.curves(b, w), sfed=report.curves(sf, w),
                                contourCc=r['contourMm3'] / 1000)
        for metric, values in (('dose', d), ('bed', b), ('sfed', sf)):
            dvh += report.dvhLines(name, metric, values, w)
        log(f"  {name:34s} BED mean/max {r['BEDmean']:.0f}/{r['BEDmax']:.0f} Gy{ab:g}"
            + ''.join(f" | t{t} {r[f'BEDmean_t{t}']:.0f}/{r[f'BEDmax_t{t}']:.0f}" for t in treatments))
    pid = f'{pseudonym}:sessions'
    res = dict(kind=KIND, plan=ref, pseudonym=pseudonym, key='sessions', profile=profile, settings=settings,
               members=[dict(plan=planId(p['row']), t=p['place']['t'], s=p['place']['s'], f=p['place']['f'],
                             treatmentDate=p['res'].get('deliveryDate') or p['row'].get('treatmentDate'), method=p['method'],
                             run=os.path.basename(p['folder']), maxBed=p['res'].get('maxBed'))
                        for p in parts],
               treatments=treatments, nShots=sum(p['res'].get('nShots', 0) for p in parts),
               beamOnMin=sum(p['res'].get('beamOnMin', 0) for p in parts), maxDose=float(dose.max()), maxBed=float(total.max()),
               maxSfed=float(sfed.max()), **{f'maxBed_t{t}': float(bedT[t].max()) for t in treatments},
               flags=flags, structures=table, **({'isodoseChecks': isoChecks} if isoChecks else {}), targetStructures=[r['structure'] for r in table if r['role'] == 'target'],
               V12totalMm3=float((dose >= 12).sum() * voxel), V12minusTargetsMm3=float(((dose >= 12) & ~targets).sum() * voxel),
               skull='', order='', grid='leksell', seconds=0.0, finished='')
    for lv in SFED_LEVELS:
        res[f'Vsfed{lv}totalMm3'] = float((sfed >= lv).sum() * voxel)
        res[f'Vsfed{lv}minusTargetsMm3'] = float(((sfed >= lv) & ~targets).sum() * voxel)
    from .planrun import safeName
    od = os.path.join(outDir, 'plans', safeName(f'{pseudonym}__sessions__{profile}'))
    tmp = od + '.partial'
    import shutil
    shutil.rmtree(tmp, ignore_errors=True)                 # nothing of a stopped sum comes along
    os.makedirs(tmp, exist_ok=True)
    sparse = all(maps.isSparse(p['folder'], 'dose') for p in parts)        # the sum in the form of its runs
    maps.save(tmp, 'dose', dose, sparse); maps.save(tmp, 'bed', total.astype(np.float32), sparse)
    for t in treatments:
        maps.save(tmp, f'bed_t{t}', bedT[t], sparse)
    with open(os.path.join(tmp, 'grid.json'), 'w', encoding='utf-8') as f:
        json.dump(dict(mode='leksell', shape=list(shape), leksellOrigin=lo.tolist(), spacing=SUM_SPACING,
                       leksellToDicom=None if L2Dref is None else np.asarray(L2Dref).tolist()), f, indent=1)
    if table:
        keys = list(dict.fromkeys(k for r in table for k in r))
        with open(os.path.join(tmp, 'structures.csv'), 'w', newline='', encoding='utf-8') as f:
            writer = csv.DictWriter(f, fieldnames=keys); writer.writeheader(); writer.writerows(table)
    files.writeText(os.path.join(tmp, 'dvh.csv'), '\n'.join(dvh) + '\n')
    np.savez_compressed(os.path.join(tmp, 'coarse.npz'), dose=coarse['dose'].astype(np.float32), bed=cTotal.astype(np.float32),
                        **{f'bed_t{t}': np.asarray(coarse['bedT'][t], np.float32) for t in treatments})
    from .planrun import writeRegions
    writeRegions(tmp, regionMeta, regionArrays, voxel, cVoxel, 'coarse.npz')
    res.update(seconds=round(awakeSeconds() - t0, 1), finished=time.strftime('%Y-%m-%d %H:%M'), generated=time.strftime('%Y-%m-%d %H:%M'))
    with open(os.path.join(tmp, 'summary.json'), 'w', encoding='utf-8') as f:
        json.dump(res, f, indent=1, default=float)
    report.write(os.path.join(tmp, 'report.html'), dict(res, plan=pid), table, histograms, language)
    from .planrun import replaceFolder
    od = replaceFolder(tmp, od, log)
    log(f"  sum: maximum BED {total.max():.0f} Gy{ab:g}" + ''.join(f", t{t} {bedT[t].max():.0f}" for t in treatments)
        + f"; V12 {res['V12totalMm3'] / 1000:.2f} cc; [{res['seconds']:.0f} s] -> {od}")
    return od
