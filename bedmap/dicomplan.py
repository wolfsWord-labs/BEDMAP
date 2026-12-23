# Copyright (C) 2026 Alperen Sözer
# SPDX-License-Identifier: AGPL-3.0-or-later
# Free software under the GNU Affero General Public License, version 3 or later (LICENSE); commercial licence: COMMERCIAL.md.
"""A plan from its DICOM-RT export and small tables beside it, without the TPS archive.

The RTPLAN holds each shot's isocentre (DICOM mm), beam-on time, gamma angle and focus dose rate.  It does not hold
what the archive adds: the collimator of every sector, the shots' Leksell coordinates, the skull-scaling radii and the
calibration.  Those come from CSV tables in the data folder (README, "Running without the archive"):

  sectors table  a file whose name holds 'sectors' (e.g. RP_plan.sectors.csv), one row per shot:
                   beam                 the RTPLAN beam number of the shot
                   sector1 ... sector8  the collimator of sectors 1-8 (the machine's numbering): 4, 8 or 16 mm, 0 for a blocked sector
                   x, y, z              optional: the shot's Leksell coordinates (mm), for every shot
                   order                optional: the shot's place in the delivery (1, 2, ...), for every shot
  SSI table      a file whose name holds 'ssi', one row per measured radius:
                   ring                 0 the vertex, 1-4 the rings from the vertex down
                   column               0-7 around the ring, from Leksell +x towards +y (0 at the vertex)
                   radiusMm             the head radius there (mm); a row left empty: a position not measured

A table belongs to the RTPLAN in its folder (the only one there, or the one whose file name begins the table's
name), or, with a column rtplanUid (the RTPLAN's SOP Instance UID), to that RTPLAN row by row: one table can then
hold a whole cohort.  With an archive the tables replace the archive's values only when the setting `tables` is 'use'.

Without the archive:
  frame        the rotation from the shots when x, y, z are given and the shots are spread enough to fix it (three
               or more; the 0.1 mm of the coordinates turn it by SHOT_ANGLE_DEG at most), else from the rods of the
               MR indicator in the planning series (frameRods.py; used once the user confirmed the fit), else the
               frame aligned with the image axes (Leksell x, y, z along DICOM x, -y, -z).  The position from x, y, z
               (with that rotation), else the frame centred on the shots, so the SSI radii need x, y, z
  calibration  the treatment-day dose rate that makes the engine's focus dose rates meet the RTPLAN's (median over
               the shots); the spread of the shots around it is the focus check
  images       the MR / CT series of the RTPLAN's frame of reference in the data folder, registered through the frame
"""
import csv
import os
import re

import numpy as np
import pydicom

from . import dicomrt, lgp
from .skull import ALIGNED, FRAME_CENTRE

COLLIMATORS = (0, 4, 8, 16)


class TableError(ValueError):
    """A sectors or SSI table that cannot be used as it is (the message says where)."""


def isTable(path, kind):
    """True for a CSV file whose name marks it as a `kind` ('sectors' or 'ssi') table."""
    name = os.path.basename(path).lower()
    return name.endswith('.csv') and kind in re.split(r'[^a-z]+', name)


def readRows(path):
    """The rows of a CSV table with lower-case header names (any of , ; tab as separator)."""
    with open(path, encoding='utf-8-sig', newline='') as f:
        text = f.read()
    try:
        dialect = csv.Sniffer().sniff(text.splitlines()[0] if text else ',', delimiters=',;\t')
    except csv.Error:
        dialect = csv.excel
    rows = list(csv.DictReader(text.splitlines(), dialect=dialect))
    return [{(k or '').strip().lower(): (v or '').strip() for k, v in r.items()} for r in rows if any((v or '').strip() for v in r.values())]


def byPlan(rows, path):
    """{rtplanUid or None: rows}."""
    out = {}
    for r in rows:
        out.setdefault(r.get('rtplanuid') or None, []).append(r)
    if None in out and len(out) > 1:
        raise TableError(f'{os.path.basename(path)}: rtplanUid is empty in some rows')
    return out


def number(r, key, path, line):
    try:
        return float(r[key])
    except (KeyError, ValueError):
        raise TableError(f'{os.path.basename(path)}, row {line}: {key} {r.get(key)!r} is not a number') from None


def integer(r, key, path, line):
    """A whole number of a table row (8.9 is an error, not 8)."""
    v = number(r, key, path, line)
    if v != int(v):
        raise TableError(f'{os.path.basename(path)}, row {line}: {key} {r.get(key)!r} is not a whole number')
    return int(v)


def readSectors(path):
    """{rtplanUid or None: [dict(beam, sectors (the collimator of sectors 1-8), leksell (x, y, z) or None, order or None)]}."""
    out = {}
    for uid, rows in byPlan(readRows(path), path).items():
        shots = []
        for line, r in enumerate(rows, 2):
            missing = [k for k in ['beam'] + [f'sector{s}' for s in range(1, 9)] if k not in r]
            if missing:
                raise TableError(f"{os.path.basename(path)}: no column {', '.join(missing)}")
            sizes = [integer(r, f'sector{s}', path, line) for s in range(1, 9)]
            if any(c not in COLLIMATORS for c in sizes):
                raise TableError(f'{os.path.basename(path)}, row {line}: a sector is not 0, 4, 8 or 16 ({sizes})')
            if not any(sizes):
                raise TableError(f'{os.path.basename(path)}, row {line}: every sector blocked')
            xyz = [str(r.get(k) or '').strip() for k in 'xyz']
            if any(xyz) and not all(xyz):
                raise TableError(f'{os.path.basename(path)}, row {line}: x, y, z: give all three or none')
            shots.append(dict(beam=integer(r, 'beam', path, line), sizes=sizes,
                              leksell=tuple(number(r, k, path, line) for k in 'xyz') if all(xyz) else None,
                              order=integer(r, 'order', path, line) if r.get('order') else None))
        beams = [s['beam'] for s in shots]
        if len(set(beams)) != len(beams):
            raise TableError(f'{os.path.basename(path)}: a beam number appears twice')
        for key, what in (('leksell', 'x, y, z'), ('order', 'order')):
            given = [s[key] is not None for s in shots]
            if any(given) and not all(given):
                raise TableError(f'{os.path.basename(path)}: {what} given for some shots only')
        orders = [s['order'] for s in shots]
        if orders[0] is not None and sorted(orders) != list(range(1, len(shots) + 1)):
            raise TableError(f'{os.path.basename(path)}: order must number the shots 1 to {len(shots)}')
        out[uid] = shots
    return out


def readSsi(path):
    """{rtplanUid or None: {'r00': vertex radius, 'r10' ... 'r47': ring and column}} (the archive's attribute names)."""
    out = {}
    for uid, rows in byPlan(readRows(path), path).items():
        radii = {}
        for line, r in enumerate(rows, 2):
            if not str(r.get('radiusmm') or '').strip():            # a position the instrument does not measure
                continue
            ring, col = integer(r, 'ring', path, line), integer(r, 'column', path, line)
            if not (ring == 0 and col == 0 or 1 <= ring <= 4 and 0 <= col <= 7):
                raise TableError(f'{os.path.basename(path)}, row {line}: ring {ring} column {col} is not a measuring point')
            radii[f'r{ring}{col}'] = number(r, 'radiusmm', path, line)
        if 'r00' not in radii:
            raise TableError(f'{os.path.basename(path)}: no vertex radius (ring 0)')
        out[uid] = radii
    return out


def linkTables(root, rtplans, log=print):
    """{RTPLAN SOP instance UID: dict(sectors=path, ssi=path)} for the tables under `root`; `rtplans`: the RTPLAN rows
    of the inventory (path, sop).  A table without rtplanUid goes to the RTPLAN of its folder.  Tables that fit no
    RTPLAN, or cannot be read, are logged and left out."""
    links, byFolder = {}, {}
    for r in rtplans:
        byFolder.setdefault(os.path.dirname(r['path']), []).append(r)
    for dirpath, _, files in os.walk(root):
        for fn in sorted(files):
            path = os.path.join(dirpath, fn)
            kind = 'sectors' if isTable(path, 'sectors') else 'ssi' if isTable(path, 'ssi') else None
            if kind is None:
                continue
            try:
                found = (readSectors if kind == 'sectors' else readSsi)(path)
            except (TableError, OSError) as e:
                log(f'  table {os.path.relpath(path, root)}: {e}'); continue
            for uid in found:
                if uid is None:
                    here = byFolder.get(dirpath, [])
                    stem = fn.lower()
                    named = [r for r in here if stem.startswith(os.path.splitext(os.path.basename(r['path']))[0].lower())]
                    target = named if len(named) == 1 else here if len(here) == 1 else []
                    if not target:
                        log(f'  table {os.path.relpath(path, root)}: no single RTPLAN in its folder (name the table after its '
                            f'RTPLAN file, or give rtplanUid)')
                        continue
                    uid = target[0]['sop']
                elif not any(r['sop'] == uid for r in rtplans):
                    log(f'  table {os.path.relpath(path, root)}: rtplanUid {uid} matches no RTPLAN'); continue
                old = links.setdefault(uid, {}).get(kind)
                if old and old != path:
                    log(f'  table {os.path.relpath(path, root)}: the RTPLAN already has a {kind} table ({os.path.relpath(old, root)}); '
                        f'this one is left out'); continue
                links[uid][kind] = path
    return links


def tableFor(path, uid, kind):
    """The rows of `uid` (or the table's only plan) in a sectors or SSI table."""
    found = (readSectors if kind == 'sectors' else readSsi)(path)
    return found.get(uid, found.get(None))


SHOT_ROUNDING_MM = 0.1 / np.sqrt(12)           # rms error of coordinates given to 0.1 mm
SHOT_ANGLE_DEG = 0.3                            # the shots give the rotation when it is this sure (else the rods)


def shotAngleError(L):
    """The rotation error (deg) to expect of a frame fitted to shot positions L given to 0.1 mm: the rounding over the
    rms spread of the shots along their second-widest direction; inf with fewer than three shots."""
    L = np.asarray(L, float)
    if len(L) < 3:
        return float('inf')
    s = np.linalg.svd(L - L.mean(axis=0), compute_uv=False)
    return float(np.degrees(SHOT_ROUNDING_MM / max(s[1] / np.sqrt(len(L)), 1e-9)))


def frameOf(isoDicom, leksell, rodRotation=None):
    """(L2D, note, residual mm, source, needsRods) of a plan without its archive: source 'shots', 'rods' or 'aligned'
    (module text); needsRods: the shots do not fix the rotation, so the rods would give it."""
    iso = np.asarray(isoDicom, float)
    L = None if leksell is None else np.asarray(leksell, float)
    if L is not None and shotAngleError(L) <= SHOT_ANGLE_DEG:
        T, residual = lgp.affineFromShots(dict(shots=[dict(isoLeksell=p, minutes=float(k)) for k, p in enumerate(L)]),
                                          [dict(isoDicom=p, minutes=float(k)) for k, p in enumerate(iso)])
        return T, f'Leksell x, y, z of the sectors table onto the RTPLAN isocentres (residual {residual:.2f} mm)', residual, 'shots', False
    R, source = (np.asarray(rodRotation, float), 'rods') if rodRotation is not None else (ALIGNED, 'aligned')
    T = np.eye(4); T[:3, :3] = R
    if L is not None:
        T[:3, 3] = iso.mean(axis=0) - R @ L.mean(axis=0)
        residual = float(np.linalg.norm(L @ R.T + T[:3, 3] - iso, axis=1).max())     # the farthest shot, in mm
        where = f'position from the x, y, z of the sectors table (residual {residual:.2f} mm)'
    else:
        T[:3, 3] = iso.mean(axis=0) - R @ FRAME_CENTRE
        residual, where = 0.0, 'centred on the shots (no x, y, z in the sectors table)'
    why = 'fewer than three shots' if L is not None and len(L) < 3 else 'the shots too close together to fix it' if L is not None else ''
    turn = ('rotation from the MR indicator rods (confirmed)' if source == 'rods' else
            'frame aligned with the image axes' + (f' ({why})' if why else ''))
    return T, f'{turn}; {where}', residual, source, True


def seriesStack(series, frameUid):
    """The planning image series of a frame of reference ({name: dict(files, sopInstanceUids)} in slice order), from the
    inventory's series list; the longest first."""
    out = {}
    for s in sorted((x for x in series if x.get('frameUid') == frameUid and x.get('n', 0) >= 2), key=lambda x: -x['n']):
        heads = [(pydicom.dcmread(f, stop_before_pixels=True, force=True), f) for f in s['files']]
        heads = [(h, f) for h, f in heads if 'ImagePositionPatient' in h and 'ImageOrientationPatient' in h]
        if len(heads) < 2:
            continue
        iop = np.array(heads[0][0].ImageOrientationPatient, float)
        normal = np.cross(iop[:3], iop[3:])
        heads.sort(key=lambda hf: float(np.dot(np.array(hf[0].ImagePositionPatient, float), normal)))
        name, i = (s.get('description') or s['modality']).strip() or s['modality'], 2
        while name in out:
            name = f"{s.get('description') or s['modality']}#{i}"; i += 1
        out[name] = dict(files=[f for _, f in heads], sopInstanceUids=[str(h.SOPInstanceUID) for h, _ in heads], heads=heads,
                         uid=s['uid'], modality=s['modality'])
    return out


def buildPlan(rtplanPath, sectorsPath, ssiPath=None, series=(), patientId=None, rodRotation=None):
    """The plan of an RTPLAN and its tables, as lgp.readPlan gives an archive plan (the same keys), with source 'dicom',
    `tableOrder` (indices of shots in delivery order, or None), the frame (frameOf: frameNote, frameSource, needsRods)
    and `rodSeries` (the MR series the rods are measured on: uid and files, or None).  rodRotation: the Leksell ->
    DICOM rotation of a confirmed rod fit."""
    ds = pydicom.dcmread(rtplanPath)
    uid = str(ds.SOPInstanceUID)
    rtShots = dicomrt.readShots(ds)
    rows = tableFor(sectorsPath, uid, 'sectors')
    if rows is None:
        raise TableError(f'{os.path.basename(sectorsPath)}: no rows for this RTPLAN')
    byBeam = {r['beam']: r for r in rows}
    missing = [s['beam'] for s in rtShots if s['beam'] not in byBeam]
    extra = sorted(set(byBeam) - {s['beam'] for s in rtShots})
    if missing or extra:
        raise TableError(f"{os.path.basename(sectorsPath)}: the RTPLAN's beams with a beam-on time are "
                         f"{[s['beam'] for s in rtShots]}" + (f'; missing {missing}' if missing else '') + (f'; not in the RTPLAN {extra}' if extra else ''))
    radii = tableFor(ssiPath, uid, 'ssi') if ssiPath else None
    iso = np.array([s['isoDicom'] for s in rtShots], float)
    given = [byBeam[s['beam']]['leksell'] for s in rtShots]
    shots = []
    for s, L in zip(rtShots, given, strict=True):
        e = byBeam[s['beam']]['sizes']
        shots.append(dict(target=None, targetIndex=None, shotIndexInTarget=None, prescriptionGy=None, prescriptionIsodose=None,
                          isoLeksell=L, minutes=s['minutes'], minutesAtCalibration=None, rateAtFocus=None,
                          collimator=list(e), blocked=[c == 0 for c in e], sectors=list(e), gamma=s['gamma'],
                          beam=s['beam'], isoDicom=s['isoDicom']))
    if given[0] is None and radii:
        raise TableError(f'{os.path.basename(ssiPath)}: the SSI radii need the Leksell x, y, z of the shots in the sectors table')
    L2D, frameNote, residual, frameSource, needsRods = frameOf(iso, None if given[0] is None else given, rodRotation)
    if given[0] is None:
        D2L = np.linalg.inv(L2D)
        for s, p in zip(shots, iso, strict=True):
            s['isoLeksell'] = tuple(D2L[:3, :3] @ p + D2L[:3, 3])
    order = [byBeam[s['beam']]['order'] for s in rtShots]
    regs, rodSeries = {}, None
    D2L = np.linalg.inv(L2D)
    for name, st in seriesStack(series, str(ds.get('FrameOfReferenceUID', ''))).items():
        if rodSeries is None and st['modality'] == 'MR':
            rodSeries = dict(uid=st['uid'], files=st['files'])
        D = dicomrt.stackMatrix(st['heads'][0][0], st['heads'][-1][0], len(st['files']))
        regs[name] = dict(matrix=(D2L @ D).tolist(), fusedTo=None, sopInstanceUids=st['sopInstanceUids'], files=st['files'])
    fractions = dicomrt.fractionsPlanned(ds)
    targets = [dict(name=str(d.get('DoseReferenceDescription', '') or f'reference {k + 1}'), index=k,
                    prescriptionGy=float(d.TargetPrescriptionDose), prescriptionIsodose=None, weight=None, centerLeksell=None,
                    resolution=None, nShots=None)
               for k, d in enumerate(ds.get('DoseReferenceSequence', [])) if 'TargetPrescriptionDose' in d]
    date, dateFrom = planDateFrom(ds)
    label = str(ds.get('RTPlanLabel', '') or ds.get('RTPlanName', '') or 'plan')
    return dict(source='dicom', case=label, planName=label, treatmentDate=date, treatmentDateFrom=dateFrom, examDate=date,
                calibrationGyPerMin=None, calibrationDate=None, outputFactor4=None, outputFactor8=None, doseEngine=None,
                planState=None, unitType=None, exported=None, approvalTime=None, fractionsPreviouslyDelivered=0,
                nFractions=max(1, fractions), interrupted=False, phantom=False, skullRadii=radii or {}, shots=shots,
                targets=targets, volumes=[], registrations=regs, imageStacks=list(regs),
                gammaPlanVersion=str(ds.get('SoftwareVersions', '') or '') or None, patientId=patientId or str(ds.get('PatientID', '')),
                archivePath=None, rtplanPath=rtplanPath, rtplanUid=uid, sectorsTable=sectorsPath, ssiTable=ssiPath,
                tableOrder=sorted(range(len(shots)), key=lambda i: order[i]) if order[0] is not None else None,
                frameNote=frameNote, frameResidualMm=residual, frameSource=frameSource, needsRods=needsRods, rodSeries=rodSeries,
                leksellToDicom=L2D.tolist())


DATE_TAGS = ('RTPlanDate', 'StudyDate', 'InstanceCreationDate')


def planDateFrom(ds):
    """(the plan's date YYYY-MM-DD, the tag it came from): RTPlanDate, else the study or the instance date (DATE_TAGS);
    ('', None) without one."""
    return next(((d, k) for d, k in ((dicomrt.dicomDate(ds.get(k)), k) for k in DATE_TAGS) if d), ('', None))


def applyTables(plan, row, rtplanShots, log):
    """Setting tables 'use' on an archive plan: the sectors, SSI radii and delivery order of the tables beside its
    export in place of the archive's (an experiment).  Returns the list of what was replaced."""
    from .delivery import pairByTime
    done = []
    uid = row.get('rtplanSop')
    if row.get('sectorsTable') and rtplanShots:
        rows = tableFor(row['sectorsTable'], uid, 'sectors')
        byBeam = {r['beam']: r for r in rows or []}
        pair = pairByTime(plan['shots'], rtplanShots)
        if all(rtplanShots[j]['beam'] in byBeam for j in pair):
            for s, j in zip(plan['shots'], pair, strict=True):
                e = byBeam[rtplanShots[j]['beam']]['sizes']
                s.update(collimator=list(e), blocked=[c == 0 for c in e], sectors=list(e))
            order = [byBeam[rtplanShots[j]['beam']]['order'] for j in pair]
            done.append('sectors')
            if order[0] is not None:
                plan['tableOrder'] = sorted(range(len(order)), key=lambda i: order[i]); done.append('delivery order')
        else:
            log(f"  tables: {os.path.basename(row['sectorsTable'])} does not hold every beam of the RTPLAN; the archive's sectors kept")
    if row.get('ssiTable'):
        radii = tableFor(row['ssiTable'], uid, 'ssi')
        if radii:
            plan['skullRadii'] = radii; done.append('SSI radii')
    return done
