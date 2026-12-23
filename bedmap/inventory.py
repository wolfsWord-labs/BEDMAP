# Copyright (C) 2026 Alperen Sözer
# SPDX-License-Identifier: AGPL-3.0-or-later
# Free software under the GNU Affero General Public License, version 3 or later (LICENSE); commercial licence: COMMERCIAL.md.
"""Inventory of a data folder: every .lgp plan, the DICOM-RT files exported from it, and what each plan needs.

Everything under the folder is read, at any depth: .lgp archives by extension, DICOM files by content.  An RTPLAN
belongs to an archive plan when it has the same beam-on times (stored to 1e-6 min); the RTDOSE and RTSTRUCT that
reference that RTPLAN come with it.  An RTPLAN that belongs to no archive is a plan of its own when a sectors table
gives its sectors (dicomplan.py).  Patients appear only under pseudonyms: P-001, P-002 ... in order of appearance,
or the study ID from a file studyid.csv in the data folder (columns: PatientID, HospitalID, ID or Code, and StudyID).  The table linking
the two is <output>/inventory/pseudonyms.csv (kept up to date by every inventory), and nowhere else; the other
inventory files hold data paths, archive file names, the TPS's free text and DICOM UIDs (README, on `inventory`).

Patients and sessions from file and folder names (a TPS export can give one patient a new ID each time):
  <code>-<tokens>   e.g. ALPHA-t1-s2-f1.lgp, ALPHA_t2.lgp, a folder ALPHA-m1 holding a follow-up MR
  t<n> treatment, s<n> or v<n> stage of a volume-staged treatment, f<n> fraction, m or m<n> follow-up MR
  (separators - _ . or space, any order, any case; missing t, s, f mean 1).  A name follows the scheme when it is a
  single word (ALPHA.lgp, archives only) or a code with at least one token; then the code, not the DICOM patient ID,
  tells the patient.  Image folders need a token (ALPHA-m1, ALPHA-t2): a bare folder name is not taken as a code.
  An image series is a follow-up MR when a folder on its path carries an m token; its date is read from the DICOM.

Output (<output>/inventory/): inventory.json (read by the plan run), plans.csv, inventory.md, pseudonyms.csv.
"""
import collections
import copy
import csv
import glob
import json
import os
import re
import threading

import numpy as np
import pydicom

from . import dicomplan, dicomrt, frameRods, lgp, structures
from .files import atomic as atomicFile, safeName, writeText

DOSE_ENGINE = {'1': 'TMR classic', '2': 'TMR 10', '3': 'Convolution'}


def findArchives(root):
    return sorted(glob.glob(os.path.join(root, '**', '*.lgp'), recursive=True))


def scanDicom(root):
    """One row per DICOM-RT file and one per image series under `root`."""
    rows, series = [], {}
    for dirpath, dirs, files in os.walk(root):
        dirs.sort()                                  # the same order, and so the same pseudonyms, on every system
        for fn in sorted(files):
            if fn.lower().endswith(('.lgp', '.pdf', '.txt', '.csv', '.json', '.md', '.xml', '.zip')):
                continue
            path = os.path.join(dirpath, fn)
            try:
                ds = pydicom.dcmread(path, stop_before_pixels=True, force=True)
                modality = str(ds.get('Modality', ''))
            except Exception:  # noqa: BLE001  (not a DICOM file)
                continue
            if not modality:
                continue
            row = dict(path=path, modality=modality, patientId=str(ds.get('PatientID', '')), sop=str(ds.get('SOPInstanceUID', '')))
            if modality in ('MR', 'CT'):
                uid = str(ds.get('SeriesInstanceUID', ''))
                s = series.setdefault(uid, dict(row, n=0, uid=uid, files=[], sops=[], frameUid=str(ds.get('FrameOfReferenceUID', '')),
                                                name=seriesName(path, root),
                                                date=dicomrt.dicomDate(ds.get('SeriesDate') or ds.get('AcquisitionDate') or ds.get('StudyDate')),
                                                description=str(ds.get('SeriesDescription', '') or ds.get('ProtocolName', '') or '')))
                s['n'] += 1; s['files'].append(path); s['sops'].append(row['sop'])
                continue
            if modality == 'RTPLAN':
                row.update(label=str(ds.get('RTPlanLabel', '')), nBeams=len(ds.get('BeamSequence', [])),
                           approval=str(ds.get('ApprovalStatus', '')) or None,
                           fractions=(ds.FractionGroupSequence[0].get('NumberOfFractionsPlanned')
                                      if ds.get('FractionGroupSequence') else None),
                           structureSet=str(ds.ReferencedStructureSetSequence[0].ReferencedSOPInstanceUID)
                           if 'ReferencedStructureSetSequence' in ds else '')
            elif modality == 'RTDOSE':
                row.update(plan=str(ds.ReferencedRTPlanSequence[0].ReferencedSOPInstanceUID) if 'ReferencedRTPlanSequence' in ds else '')
            elif modality == 'RTSTRUCT':
                types = {int(o.ReferencedROINumber): str(o.get('RTROIInterpretedType', '') or '')
                         for o in ds.get('RTROIObservationsSequence', [])}
                row.update(rois=[str(r.ROIName) for r in ds.get('StructureSetROISequence', [])],
                           roiTypes=[types.get(int(r.ROINumber), '') for r in ds.get('StructureSetROISequence', [])])
            rows.append(row)
    return rows + list(series.values())


def imageSeries(dicomRows, plans, names):
    """The MR and CT series of the data folder for registration: pseudonym, date, description, files, and the archive
    stacks holding the same images ({plan ID: stack})."""
    where = {}
    for p in plans:
        pid = f"{names.get(p['identity'], '?')}:{p.get('rowKey', p['key'])}"
        for st, r in p['registrations'].items():
            for u in r['sopInstanceUids']:
                where.setdefault(u, {})[pid] = st
    out = []
    for r in dicomRows:
        if r['modality'] not in ('MR', 'CT') or 'uid' not in r:
            continue
        inArchive = {}
        for u in r['sops']:
            inArchive.update(where.get(u, {}))
        nm = r.get('name') or {}
        out.append(dict(uid=r['uid'], pseudonym=names.get(identity(nm.get('code'), r['patientId']), '?'), modality=r['modality'],
                        date=r['date'], description=r['description'], frameUid=r['frameUid'], n=r['n'], files=sorted(r['files']),
                        inArchive=inArchive, followUp=nm.get('m'), named=bool(nm)))
    return sorted(out, key=lambda x: (x['pseudonym'], x['date'], x['description']))


def studyIds(root):
    """{patient ID: StudyID} from studyid.csv in the data folder (header names matched loosely)."""
    path = os.path.join(root, 'studyid.csv')
    if not os.path.exists(path):
        return {}
    with open(path, encoding='utf-8-sig') as f:
        rows = list(csv.DictReader(f))
    if not rows:
        return {}
    keys = {k.lower().replace(' ', '').replace('_', ''): k for k in rows[0]}
    sid = keys.get('studyid')
    pid = next((keys[k] for k in ('patientid', 'hospitalid', 'id', 'code') if k in keys), None)
    if not (sid and pid):
        return {}
    return {(r.get(pid) or '').strip(): (r.get(sid) or '').strip() for r in rows
            if (r.get(pid) or '').strip() and (r.get(sid) or '').strip()}


TOKEN = re.compile(r'^(t|s|v|f|m)(\d*)$', re.I)


def parseName(name):
    """The patient code and session tokens of a file or folder name following the naming scheme, else None:
    'ALPHA-v1-f2' -> dict(code='ALPHA', t=1, s=1, f=2, m=None); 'ALPHA-m' -> m=0; 'ALPHA' -> t=s=f=1."""
    stem = re.sub(r'\.(lgp|dcm|zip)$', '', os.path.basename(str(name)), flags=re.I)
    stem = re.sub(r'\.anonymi[sz]ed$', '', stem, flags=re.I)        # the TPS's anonymised export (as matchRtplan)
    parts = [x for x in re.split(r'[-_.\s]+', stem) if x]
    if not parts or TOKEN.match(parts[0]):
        return None
    tokens = {}
    for x in parts[1:]:
        m = TOKEN.match(x)
        if not m:
            return None                               # another word: not the scheme
        k = 's' if m.group(1).lower() == 'v' else m.group(1).lower()
        tokens[k] = int(m.group(2)) if m.group(2) else (0 if k == 'm' else 1)
    return dict(code=parts[0], t=tokens.get('t', 1), s=tokens.get('s', 1), f=tokens.get('f', 1), m=tokens.get('m'),
                explicit=bool(tokens))


def seriesName(path, root):
    """The scheme name on the path of an image file (nearest folder first); a folder with an m token wins."""
    rel = os.path.relpath(os.path.dirname(path), root)
    parts = [] if rel in ('.', '') else rel.replace('\\', '/').split('/')
    found = [n for n in (parseName(x) for x in reversed(parts)) if n and n['explicit']]   # a bare word is no code here
    follow = [n for n in found if n['m'] is not None]
    return follow[0] if follow else (found[0] if found else None)


def identity(code, patientId):
    """Who a plan or series belongs to: the code of its name when it follows the scheme, else the DICOM patient ID."""
    return f'code:{code}' if code else patientId


def pseudonyms(pairs, root, folder):
    """{identity: pseudonym} for (identity, patient ID) pairs, kept stable across runs in <folder>/pseudonyms.csv.  A
    named patient takes over the pseudonym its patient ID already had; its patient ID points to it too, so unnamed
    series of that ID still find it.  A patient ID shared by several codes (an anonymiser giving every patient the same
    ID) is no one's: each code gets a pseudonym of its own, and unnamed series of that ID are not assigned."""
    path = os.path.join(folder, 'pseudonyms.csv')
    table = {}
    if os.path.exists(path):
        with open(path, encoding='utf-8') as f:
            table = {r['patientId']: r['pseudonym'] for r in csv.DictReader(f)}
    given = studyIds(root)
    codesOf = collections.defaultdict(set)
    for ident, pid in pairs:
        if ident.startswith('code:') and pid:
            codesOf[pid].add(ident)
    claimed = {v for k, v in table.items() if k.startswith('code:')}

    def nextName():
        n = [int(v[2:]) for v in table.values() if re.fullmatch(r'P-\d+', v)]
        return f'P-{max(n, default=0) + 1:03d}'
    for ident, pid in pairs:
        code = ident[5:] if ident.startswith('code:') else None
        alone = len(codesOf[pid]) <= 1                    # the patient ID belongs to this code only
        if given.get(code) or given.get(pid if alone else None):
            table[ident] = given.get(code) or given.get(pid)
        elif ident not in table:
            old = table.get(pid) if code is None or (alone and table.get(pid) not in claimed) else None
            table[ident] = old or nextName()
        if code:
            claimed.add(table[ident])
            if pid and alone:
                table.setdefault(pid, table[ident])
    os.makedirs(folder, exist_ok=True)
    with atomicFile(path, newline='', encoding='utf-8') as f:      # the only link to the patients: whole or not at all
        w = csv.writer(f); w.writerow(['patientId', 'pseudonym']); w.writerows(table.items())
    return table


_BEAM_TIMES = {}


UNREADABLE = {}                         # RTPLAN path -> why it could not be read (beamTimes; told in the plans' flags)


def beamTimes(path):
    """The sorted beam-on times (min) of an RTPLAN, read once per file version; None for a file that cannot be read."""
    try:
        key = (path, os.path.getmtime(path))
    except OSError:
        return None
    if key not in _BEAM_TIMES:
        while len(_BEAM_TIMES) >= 20000:                  # a long session: the oldest let go
            _BEAM_TIMES.pop(next(iter(_BEAM_TIMES)))
        try:
            _BEAM_TIMES[key] = sorted(s['minutes'] for s in dicomrt.readShots(pydicom.dcmread(path)))
        except Exception as e:  # noqa: BLE001  (any unreadable file: not a candidate, its reason kept for the flag)
            _BEAM_TIMES[key] = None
            UNREADABLE[path] = f'{type(e).__name__}: {e}'
    return _BEAM_TIMES[key]


def matchRtplan(plan, dicomRows, tolMinutes=1e-5):
    """The RTPLAN exported from an archive plan: same beam-on times (to 1e-5 min: both store them to 1e-6), preferably
    the same patient ID and label.  Returns (row, how) or (None, why); how says when several RTPLANs were equal (the
    first taken, flagged by describe).  Each RTPLAN is read once for all the plans (beamTimes)."""
    times = sorted(s['minutes'] for s in plan['shots'])
    found = []
    for r in dicomRows:
        if r['modality'] != 'RTPLAN' or r.get('nBeams', len(times)) < len(times):
            continue
        t = beamTimes(r['path'])
        if t is None:
            continue
        if len(t) == len(times) and np.allclose(t, times, atol=tolMinutes):
            found.append(((r['patientId'] != plan['patientId']) * 2 + (r.get('label') != plan['planName']), r))
    if not found:
        bad = sorted({UNREADABLE[r['path']].split(':')[0] for r in dicomRows if r['path'] in UNREADABLE})
        n = sum(r['path'] in UNREADABLE for r in dicomRows)  # counted, not named (file names can name a patient)
        return None, 'no RTPLAN with these beam-on times' + (f"; {n} RTPLAN file(s) of the data could not be read "
                                                             f"({', '.join(bad)})" if n else '')
    stem = re.sub(r'\.anonymi[sz]ed$', '', os.path.splitext(os.path.basename(plan['archivePath']))[0], flags=re.I).lower()

    def inFolder(r):                                  # a tie (copies of one export): the folder named like the archive
        return any(stem and stem in part.lower() for part in os.path.normpath(os.path.dirname(r['path'])).split(os.sep))
    found.sort(key=lambda x: (x[0], not inFolder(x[1])))
    rank, r = found[0]
    how = 'beam-on times' + ('' if rank & 1 else ' and label') + (' (patient ID differs)' if rank & 2 else '')
    if len(found) > 1 and found[1][0] == rank:
        how += ' and folder name' if inFolder(r) and not inFolder(found[1][1]) else '; several equal RTPLANs, the first taken'
    return r, how


def linked(rtplanRow, dicomRows):
    dose = [r for r in dicomRows if r['modality'] == 'RTDOSE' and r.get('plan') == rtplanRow['sop']]
    ss = [r for r in dicomRows if r['modality'] == 'RTSTRUCT' and r['sop'] == rtplanRow.get('structureSet')]
    return (dose[0] if dose else None), (ss[0] if ss else None)


def nameOf(plan, root):
    """The naming-scheme reading of a plan: its archive's name, or for a plan without an archive the name of its sectors
    table (with the word 'sectors' left out) or of the nearest folder of its export that follows the scheme."""
    if plan.get('archivePath'):
        return parseName(plan['archivePath'])
    stem = re.sub(r'[-_.\s]*sectors[-_.\s]*', '-', re.sub(r'\.csv$', '', os.path.basename(plan['sectorsTable']), flags=re.I),
                  flags=re.I).strip('-_. ')
    n = parseName(stem) if stem else None
    return n if n and n['explicit'] else seriesName(plan['rtplanPath'], root)


def describe(plan, dicomRows, names, root=''):
    shots = plan['shots']
    used = sorted({c for s in shots for c in s['sectors'] if c})
    gammas = sorted({s['gamma'] for s in shots})
    radii = np.array(list(plan['skullRadii'].values()), float)
    if not len(radii):
        skull = 'none'
    else:
        skull = f'SSI {len(radii)} radii, {radii.min():.1f}-{radii.max():.1f} mm' + (' (equal)' if radii.std() < 0.01 else '')
    dicomOnly = plan.get('source') == 'dicom'
    nm = nameOf(plan, root) or {}
    row = dict(pseudonym=names.get(plan['identity'], '?'), archive='' if dicomOnly else os.path.basename(plan['archivePath']), key=plan['key'],
               source='dicom' if dicomOnly else 'archive',
               named=bool(nm), session=dict(t=nm['t'], s=nm['s'], f=nm['f']) if nm else None,
               planName=plan['planName'], planState=plan['planState'], exported=plan['exported'],
               treatmentDate=plan['treatmentDate'],
               doseEngine='not in the export' if dicomOnly else DOSE_ENGINE.get(plan['doseEngine'], f"code {plan['doseEngine']}"),
               gammaPlanVersion=plan['gammaPlanVersion'],
               phantom=plan['phantom'], nTargets=len(plan['targets']), nShots=len(shots),
               beamOnMin=round(sum(s['minutes'] for s in shots), 2), collimators='/'.join(map(str, used)),
               mixedShots=sum(1 for s in shots if len({c for c in s['sectors'] if c}) > 1),
               blockedShots=sum(1 for s in shots if 0 in s['sectors']), gamma='/'.join(f'{g:g}' for g in gammas),
               prescriptions='; '.join(f"{t['name']}: {t['prescriptionGy']:g} Gy"
                                       + (f" @ {t['prescriptionIsodose']:g}%" if t['prescriptionIsodose'] is not None else '')
                                       for t in plan['targets'] if t['prescriptionGy'] is not None),
               skull=skull, stacks='/'.join(plan['imageStacks']), volumes='; '.join(v['name'] for v in plan['volumes']),
               stackSlices={st: len(r['sopInstanceUids']) for st, r in plan['registrations'].items()})
    flags = []
    if dicomOnly and plan['needsRods'] and plan.get('rodState') in ('computed', None):
        flags.append('frame: ' + ('the indicator rods were measured and wait for a look (Data tab, Check frames): the plan runs '
                                  'once they are confirmed or rejected' if plan.get('rodState') == 'computed' else
                                  'no MR series of the plan in the data folder for the indicator rods'))
    elif dicomOnly and plan['needsRods'] and plan.get('rodState') in ('rejected', 'notFound'):
        flags.append('frame: the indicator rods were ' + ('rejected' if plan['rodState'] == 'rejected' else 'not found')
                     + '; the frame is taken aligned with the image axes')
    if dicomOnly:
        flags.append(f"no archive: sectors from {os.path.basename(plan['sectorsTable'])}"
                     + (f", SSI radii from {os.path.basename(plan['ssiTable'])}" if plan.get('ssiTable') else '')
                     + f"; frame: {plan['frameNote']}; calibration from the RTPLAN focus dose rates "
                     "unless the unit's dose rate is set")
    elif plan['doseEngine'] != '2':
        flags.append(f"dose engine {row['doseEngine']}: BEDMAP is a TMR (water) engine; Convolution plans differ")
    if plan['fractionsPreviouslyDelivered'] or plan['interrupted']:
        flags.append('fractionated or interrupted plan: BED per session')
    if not plan['registrations'] and not plan['phantom']:
        flags.append('no registered image stack: frame transform from the RTPLAN shot positions only' if not dicomOnly
                     else 'no planning images of the RTPLAN in the data folder: no image registration for follow-up MR')
    if dicomOnly:
        rp, how = next(r for r in dicomRows if r['modality'] == 'RTPLAN' and r['sop'] == plan['rtplanUid']), 'the plan is its export'
    else:
        rp, how = matchRtplan(plan, dicomRows)
    row['needsRods'] = bool(dicomOnly and plan['needsRods'] and plan.get('rodSeries'))
    row.update(rtplan=rp['path'] if rp else '', rtplanMatch=how, rtdose='', rtstruct='', skullStructure='',
               rtplanSop=rp['sop'] if rp else '', sectorsTable=plan.get('sectorsTable') or '', ssiTable=plan.get('ssiTable') or '')
    if rp and 'several equal RTPLANs' in how:
        flags.append('several RTPLANs with these beam-on times and label: the first taken (check the export)')
    row.update(rtplanApproval=rp.get('approval') if rp else None, nFractions=plan.get('nFractions', 1))
    if rp and rp.get('fractions') and int(rp['fractions']) != row['nFractions']:
        flags.append(f"fractions: {row['nFractions']} in the archive, {rp['fractions']} in the RTPLAN; the archive's are used")
    if row['nFractions'] > 1:
        flags.append(f"{row['nFractions']} fractions: dose and BED are the totals (n x one fraction, full repair between them)")
    row['planStatus'] = planStatus(plan, row['rtplanApproval'])
    if suspect(row['planStatus']):
        flags.append(f"{row['planStatus']}: may be a draft; check it is the treated plan")
    if rp is None:
        flags.append('no RTPLAN export: no check against the RTDOSE; delivery order rebuilt')
    else:
        dose, ss = linked(rp, dicomRows)
        row['rtdose'] = dose['path'] if dose else ''
        row['rtstruct'] = ss['path'] if ss else ''
        row['skullStructure'] = '*Skull' if ss and '*Skull' in ss['rois'] else ''
        if dose is None:
            flags.append('RTPLAN without RTDOSE: no check against the RTDOSE')
    # the plan's structures: rtss:<name> from the RTSTRUCT, lgp:<name> for archive volumes the export does not hold
    archive = structures.fromArchive(plan['volumes'], set(plan['registrations']))
    rtss = structures.fromRtstruct(list(zip(ss['rois'], ss.get('roiTypes') or [''] * len(ss['rois'])))) if row['rtstruct'] else []
    row['structures'] = structures.combined(rtss, archive, plan.get('targets'))
    if skull == 'none' and not row['skullStructure']:
        flags.append(f"no SSI {'table' if dicomOnly else 'radii'} and no exported *Skull: the plan cannot be run")
    row['flags'] = ' | '.join(flags)
    return row


def build(root, outDir, log=print):
    """Inventory of `root`; writes <outDir>/inventory/ and returns the inventory dict."""
    root = os.path.abspath(root)                     # every path in the inventory absolute (it is read from other folders)
    archives = findArchives(root)
    log(f'{len(archives)} archive(s) under {root}; reading DICOM ...')
    dicomRows = scanDicom(root)
    count = collections.Counter(r['modality'] for r in dicomRows)
    log('  DICOM: ' + (', '.join(f'{k} {v}' for k, v in sorted(count.items())) or 'none'))
    rtplans = [r for r in dicomRows if r['modality'] == 'RTPLAN']
    tables = dicomplan.linkTables(root, rtplans, log)
    if not archives and not tables:
        raise FileNotFoundError(f'no .lgp archive and no sectors table under {root}')
    plans = []
    for path in archives:
        try:
            plans += lgp.readPlans(path)
        except Exception as e:  # noqa: BLE001
            log(f'  {os.path.basename(path)}: cannot be read ({e})')
    taken = {(matchRtplan(p, dicomRows)[0] or {}).get('sop') for p in plans}
    series = [r for r in dicomRows if r['modality'] in ('MR', 'CT') and 'uid' in r]
    for r in rtplans:                                # an export without its archive: run from the tables beside it
        t = tables.get(r['sop'], {})
        if r['sop'] in taken or not t.get('sectors'):
            continue
        try:
            p = dicomplan.buildPlan(r['path'], t['sectors'], t.get('ssi'), series, r['patientId'])
        except (dicomplan.TableError, ValueError, OSError) as e:
            log(f"  {os.path.relpath(r['path'], root)}: not taken ({e})"); continue
        p['key'] = p['planName']
        plans.append(p)
    alone = [r for r in rtplans if r['sop'] not in taken and not tables.get(r['sop'], {}).get('sectors')]
    if alone:
        log(f"  {len(alone)} RTPLAN(s) with neither an archive nor a sectors table: not taken as plans (README, "
            f"'Running without the archive')")
    folder = os.path.join(outDir, 'inventory')
    for p in plans:
        p['identity'] = identity((nameOf(p, root) or {}).get('code'), p['patientId'])
    seenKeys = collections.Counter()
    for p in plans:                                  # plans without an archive: their label, numbered when repeated
        if p.get('source') == 'dicom':
            seenKeys[(p['identity'], p['key'])] += 1
            if seenKeys[(p['identity'], p['key'])] > 1:
                p['key'] = f"{p['key']}#{seenKeys[(p['identity'], p['key'])]}"
    pairs = [(p['identity'], p['patientId']) for p in plans]
    pairs += [(identity(r['name']['code'], r['patientId']), r['patientId']) for r in dicomRows if r.get('name')]
    names = pseudonyms(list(dict.fromkeys(pairs)), root, folder)
    rows = [describe(p, dicomRows, names, root) for p in plans]
    described = [r['flags'] for r in rows]           # the flags of the plan itself (the renaming below adds its own)
    for p, r in zip(plans, rows):                    # the archive itself (two folders can hold archives of one name)
        if p.get('source') == 'dicom':
            r['rtplanRel'] = os.path.relpath(p['rtplanPath'], root)
            continue
        r['archiveRel'] = os.path.relpath(p['archivePath'], root)
        t = tables.get(r.get('rtplanSop'), {})     # tables beside an archive plan's export: used with setting tables 'use'
        if t:
            r.update(sectorsTable=t.get('sectors', ''), ssiTable=t.get('ssi', ''))
            r['flags'] = ' | '.join([x for x in r['flags'].split(' | ') if x] + [
                'tables beside the export (' + ', '.join(os.path.basename(v) for v in t.values()) + "): used only with the setting tables 'use'"])
    seen = collections.Counter((r['pseudonym'], r['key']) for r in rows)
    taken = {(r['pseudonym'], r['key']) for r in rows if seen[(r['pseudonym'], r['key'])] == 1}
    for p, r in zip(plans, rows):                    # one patient, one plan name in several archives (anonymised exports)
        if seen[(r['pseudonym'], r['key'])] > 1:
            stem = re.sub(r'\.(lgp|dcm)$', '', r['archive'] or os.path.basename(r['rtplan']), flags=re.I)
            key, n = f"{stem}.{r['key']}", 2
            while (r['pseudonym'], key) in taken:      # archives of one name in two folders: numbered
                key, n = f"{stem}.{r['key']}.{n}", n + 1
            taken.add((r['pseudonym'], key))
            r['planKey'], r['key'] = r['key'], key
            p['rowKey'] = r['key']
    folders = set()                                    # keys that give one folder name (Plan ö, Plan ü; case on Windows)
    for p, r in zip(plans, rows):
        key, n = r['key'], 2
        while safeName(planId(r)).lower() in folders:
            r['key'] = f"{key}.{n}"; n += 1
        if r['key'] != key:
            r.setdefault('planKey', key)
            p['rowKey'] = r['key']
            r['flags'] = ' | '.join([x for x in r['flags'].split(' | ') if x] + [
                f"plan key {key} gives the folder name of another plan's: numbered {r['key']}"])
        folders.add(safeName(planId(r)).lower())
    for i, p in enumerate(plans):                    # no archive, the shots do not fix the rotation: the indicator rods,
        if p.get('source') == 'dicom' and p['needsRods'] and p['rodSeries']:     # recorded under the plan's final id
            r = rows[i]
            q = withRods(p, planId(r), outDir, series, log)
            q.update({k: p[k] for k in ('rowKey',) if k in p})
            r2 = describe(q, dicomRows, names, root)
            own = set(described[i].split(' | '))         # the plan's flags again (the rods' state now), the renaming's kept
            r2['flags'] = ' | '.join([x for x in r2['flags'].split(' | ') if x]
                                     + [x for x in r['flags'].split(' | ') if x and x not in own])
            r2.update({k: r[k] for k in ('key', 'planKey', 'rtplanRel') if k in r})
            plans[i], rows[i] = q, r2
    bySop = collections.defaultdict(list)              # one RTPLAN for two archive plans (fractions a day apart ...)
    for r in rows:
        if r.get('rtplanSop') and r.get('archiveRel'):
            bySop[r['rtplanSop']].append(r)
    for same in bySop.values():
        for r in same if len(same) > 1 else ():
            others = ', '.join(planId(x) for x in same if x is not r)
            r['flags'] = ' | '.join([x for x in r['flags'].split(' | ') if x] + [
                f'the same RTPLAN as {others}: its RTDOSE and RTSTRUCT may be of the other plan (check the export)'])
    groups = collections.defaultdict(set)              # fractions in archives of their own (ALPHA-t1-f1, -f2 ...)
    for r in rows:
        if r.get('session'):
            groups[(r['pseudonym'], r['session']['t'], r['session']['s'])].add(r['session']['f'])
    for r in rows:
        if r.get('session') and len(groups[(r['pseudonym'], r['session']['t'], r['session']['s'])]) > 1:
            course = f"{r['nFractions']} fractions: dose and BED are the totals (n x one fraction, full repair between them)"
            one = 'one fraction in an archive of its own: dose and BED of this fraction, the session sum gives the course'
            r['flags'] = ' | '.join(one if x == course else x for x in r['flags'].split(' | ')) if course in r['flags'] \
                else ' | '.join([x for x in r['flags'].split(' | ') if x] + [one])
    inv = dict(root=root, plans=rows, series=imageSeries(dicomRows, plans, names))
    with atomicFile(os.path.join(folder, 'inventory.json'), encoding='utf-8') as f:
        json.dump(inv, f, indent=1)
    inv['outDir'] = outDir                           # not written: the output folder can move
    if rows:
        with open(os.path.join(folder, 'plans.csv'), 'w', newline='', encoding='utf-8') as f:
            flat = [{k: v for k, v in dict(r, structures=structures.summary(r.get('structures', []))).items() if k != 'archiveRel'}
                    for r in rows]
            w = csv.DictWriter(f, fieldnames=list(dict.fromkeys(k for r in flat for k in r))); w.writeheader(); w.writerows(flat)
    nPatients = len({r['pseudonym'] for r in rows})
    md = ['# Inventory', '', f'{len(archives)} archives, {len(rows)} plans, {nPatients} patients; DICOM '
          + ', '.join(f'{k} {v}' for k, v in sorted(count.items())), '',
          '| patient | plan | state | date | engine | shots | collimators | mixed / blocked | gamma | skull | RTDOSE | flags |',
          '|---|---|---|---|---|---|---|---|---|---|---|---|']
    md += [f"| {r['pseudonym']} | {r['key']} | {r['planState']} | {r['treatmentDate']} | {r['doseEngine']} | {r['nShots']} | "
           f"{r['collimators']} | {r['mixedShots']} / {r['blockedShots']} | {r['gamma']} | {r['skull']} | "
           f"{'yes' if r['rtdose'] else '-'} | {r['flags'] or '-'} |" for r in rows]
    lines, warnings = namingReport(rows, inv['series'])
    md += ['', '## What the names say', '', 'Patients, sessions (t treatment, s stage, f fraction) and follow-up MR (m) as read '
           'from the file and folder names (README "Naming files and folders").', ''] + lines
    md += ['', '### To check', ''] + ([f'- {w}' for w in warnings] or ['- nothing'])
    writeText(os.path.join(folder, 'inventory.md'), '\n'.join(md) + '\n')
    for r in rows:
        log(f"  {r['pseudonym']} {r['key']:24s} {r['nShots']:3d} shots {r['collimators']:8s} {r['skull']:30s} "
            f"RTDOSE {'yes' if r['rtdose'] else '-'}")
    log('names:')
    for line in lines:
        log('  ' + line[2:].replace('**', ''))
    for w in warnings:
        log('  CHECK: ' + w)
    log(f'written {folder}')
    return inv


def planStatus(plan, rtplanApproval=None):
    """BEDMAP reads plan state 5 as 'Exported' (the archive then holds an export ID and a treatment number) and state 2
    as 'Draft/Anonymized (RTPLAN approved | not-approved | missing)' (no export in the archive), which is what a
    draft and an anonymised copy of a treated plan both look like; the RTPLAN tells them apart (the TPS exports a
    draft as UNAPPROVED).  Other states: 'State N (RTPLAN ...)'."""
    if plan.get('source') == 'dicom':
        return f"DICOM-RT export ({'RTPLAN approved' if rtplanApproval == 'APPROVED' else 'RTPLAN not-approved'})"
    state = str(plan.get('planState'))
    if state == '5':
        return 'Exported'
    rt = 'RTPLAN missing' if not rtplanApproval else 'RTPLAN approved' if rtplanApproval == 'APPROVED' else 'RTPLAN not-approved'
    return f"{'Draft/Anonymized' if state == '2' else 'State ' + state} ({rt})"


def suspect(status):
    """A status that may be a draft: no approved RTPLAN to show otherwise."""
    return bool(status) and status != 'Exported' and 'RTPLAN approved' not in status


def namingReport(rows, series):
    """What the names say, per patient: its plans with their place (t, s, f), its follow-up MR (m) and its other image
    series; and what to check (two plans in one place, an unnamed plan beside named ones, a follow-up MR with no plan of
    its patient, too few slices, taken before the treatment).  Pseudonyms only."""
    from .coreg import MIN_SLICES
    lines, warn = [], []
    byPatient = collections.defaultdict(lambda: dict(plans=[], follow=[], other=[]))
    for r in rows:
        if not r.get('phantom'):
            byPatient[r['pseudonym']]['plans'].append(r)
    for x in series:
        if x.get('inArchive'):
            continue                                       # the planning images of an archive
        byPatient[x['pseudonym']]['follow' if x.get('followUp') is not None else 'other'].append(x)

    def place(r):
        s_ = r.get('session') or {}
        return (s_.get('t', 99), s_.get('s', 99), s_.get('f', 99), r.get('treatmentDate') or '')
    for p in sorted(byPatient):
        d = byPatient[p]
        if p == '?':
            if d['follow'] or d['other']:
                warn.append(f"{len(d['follow']) + len(d['other'])} image series belong to no patient: their folder carries no "
                            f"code and their patient ID matches no archive")
            continue
        named = [r for r in d['plans'] if r.get('session')]
        parts = [f"t{r['session']['t']} s{r['session']['s']} f{r['session']['f']} {r['archive']} ({r['treatmentDate']})"
                 if r.get('session') else f"{r['archive']} ({r['treatmentDate']}, unnamed)" for r in sorted(d['plans'], key=place)]
        follow = [f"m{x['followUp'] or ''} {x['date'] or 'no date'} ({x['n']} slices)" for x in sorted(d['follow'], key=lambda x: x['date'] or '')]
        lines.append(f"- **{p}**: " + ('; '.join(parts) or 'no plan')
                     + (f" | follow-up MR: {', '.join(follow)}" if follow else '')
                     + (f" | {len(d['other'])} other image series" if d['other'] else ''))
        places = collections.Counter((r['session']['t'], r['session']['s'], r['session']['f']) for r in named)
        for (t, s_, f), n in places.items():
            if n > 1:
                warn.append(f'{p}: {n} plans named t{t} s{s_} f{f}; give each its own place (in the name or the Session column)')
        if named and len(named) < len(d['plans']):
            warn.append(f'{p}: {len(d["plans"]) - len(named)} plan(s) without a session in the name: not in the sum until placed')
        if d['follow'] and not d['plans']:
            warn.append(f'{p}: follow-up MR but no plan of this patient (does the code match an archive name?)')
        first = min((r['treatmentDate'] for r in d['plans'] if r.get('treatmentDate')), default=None)
        for x in d['follow']:
            if x['n'] < MIN_SLICES:
                warn.append(f"{p}: follow-up MR m{x['followUp'] or ''} has {x['n']} slices (fewer than {MIN_SLICES}): not registered")
            if first and x.get('date') and x['date'] < first:
                warn.append(f"{p}: follow-up MR m{x['followUp'] or ''} ({x['date']}) is dated before the first treatment ({first})")
    return lines, warn


REBASE_FILE = 'dataRoot.json'


def load(outDir):
    """The inventory of an output folder.  When the folder was computed on another computer (or the data moved), the
    data folder given there with setDataRoot() takes the place of the recorded one in every path."""
    with open(os.path.join(outDir, 'inventory', 'inventory.json'), encoding='utf-8') as f:
        inv = json.load(f)
    here = dataRootOf(outDir)
    if here and here != inv.get('root'):
        inv = rebased(inv, inv['root'], here)
    inv['outDir'] = outDir
    return inv


def dataRootOf(outDir):
    """The data folder set for this output folder on this computer, or None."""
    p = os.path.join(outDir, 'inventory', REBASE_FILE)
    try:
        with open(p, encoding='utf-8') as f:
            return json.load(f).get('root')
    except (OSError, ValueError):
        return None


def setDataRoot(outDir, root):
    """Records where the data folder of this output folder is on this computer (None: back to the recorded one)."""
    p = os.path.join(outDir, 'inventory', REBASE_FILE)
    if root is None:
        if os.path.exists(p):
            os.remove(p)
        return
    with open(p, 'w', encoding='utf-8') as f:
        json.dump(dict(root=os.path.abspath(root)), f, indent=1)


def dataMissing(outDir):
    """True when the inventory's data folder cannot be found here (moved, or another computer)."""
    try:
        return not os.path.isdir(load(outDir)['root'])
    except (OSError, ValueError, KeyError):
        return False


def rebased(x, old, new):
    """Every path under `old` moved under `new`, also from Windows to macOS / Linux and back (separators)."""
    if isinstance(x, dict):
        return {k: rebased(v, old, new) for k, v in x.items()}
    if isinstance(x, list):
        return [rebased(v, old, new) for v in x]
    if isinstance(x, str) and old:
        a, b = x.replace('\\', '/'), old.replace('\\', '/').rstrip('/')
        if a == b or a.lower().startswith(b.lower() + '/'):
            rest = a[len(b):].lstrip('/')
            return os.path.join(new, *rest.split('/')) if rest else new
    return x


def planId(row):
    """The id of an inventory row's plan, as the window and the command line name it: <pseudonym>:<key>."""
    return f"{row['pseudonym']}:{row['key']}"


def withRods(plan, planId, outDir, series, log=print):
    """A plan without its archive whose shots do not fix the frame's rotation: the rod fit of its planning MR measured
    (once) and recorded for the user's look (frameRods.Store); rebuilt with the fit's rotation once confirmed.  Adds
    rodState (computed, confirmed, rejected, notFound)."""
    store = frameRods.Store(outDir)
    store.measure(planId, plan['rodSeries']['uid'], plan['rodSeries']['files'], log)
    fit, state = store.fitFor(planId, plan['rodSeries']['uid'])
    if fit is not None:
        kept = {k: plan[k] for k in ('key', 'identity') if k in plan}     # given by the inventory, not by the plan's files
        plan = dicomplan.buildPlan(plan['rtplanPath'], plan['sectorsTable'], plan.get('ssiTable'), series, plan['patientId'],
                                   rodRotation=frameRods.leksellRotation(fit))
        plan.update(kept)
    plan['rodState'] = state
    return plan


ARCHIVES_KEPT = 4                  # archives whose parsed plans planFor keeps (unchanged files are not parsed again)
_ARCHIVES = collections.OrderedDict()
_ARCHIVES_LOCK = threading.Lock()


def archivePlans(path):
    """lgp.readPlans of an archive, parsed again only when the file changed (the last ARCHIVES_KEPT kept); shared:
    planFor hands out copies."""
    st = os.stat(path)
    key, stamp = os.path.normcase(os.path.abspath(path)), (st.st_mtime_ns, st.st_size)
    with _ARCHIVES_LOCK:
        hit = _ARCHIVES.get(key)
        if hit is not None and hit[0] == stamp:
            _ARCHIVES.move_to_end(key)
            return hit[1]
    plans = lgp.readPlans(path)
    with _ARCHIVES_LOCK:
        _ARCHIVES[key] = (stamp, plans)
        _ARCHIVES.move_to_end(key)
        while len(_ARCHIVES) > ARCHIVES_KEPT:
            _ARCHIVES.popitem(last=False)
    return plans


def planFor(row, inv):
    """The plan of an inventory row: from its archive (a copy of its own: archivePlans), or for a plan without one
    from its export and tables."""
    if row.get('source') == 'dicom':
        path = os.path.join(inv['root'], row['rtplanRel']) if row.get('rtplanRel') else row['rtplan']
        series = [dict(s, modality=s.get('modality', 'MR')) for s in inv.get('series', [])]
        plan = dicomplan.buildPlan(path, row['sectorsTable'], row.get('ssiTable') or None, series)
        plan['key'] = row.get('planKey', row['key'])
        if plan['needsRods'] and plan['rodSeries'] and inv.get('outDir'):
            plan = withRods(plan, planId(row), inv['outDir'], series)
        return plan
    rel = row.get('archiveRel')
    paths = [os.path.join(inv['root'], rel)] if rel and os.path.exists(os.path.join(inv['root'], rel)) else findArchives(inv['root'])
    for path in paths:
        if os.path.basename(path) == row['archive']:
            for plan in archivePlans(path):
                if plan['key'] == row.get('planKey', row['key']):
                    return copy.deepcopy(plan)
    raise KeyError(f"{row['archive']}: plan {row['key']} not found")
