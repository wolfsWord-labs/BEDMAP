# Copyright (C) 2026 Alperen Sözer
# SPDX-License-Identifier: AGPL-3.0-or-later
# Free software under the GNU Affero General Public License, version 3 or later (LICENSE); commercial licence: COMMERCIAL.md.
"""Read a TPS patient archive (.lgp).

An .lgp archive is a ZIP file; the plan description (PatInfo.xml) and the planning images are read
from it directly.  Per shot the archive holds what the DICOM-RT export leaves out: the collimator and the plug of
every sector, the isocentre in Leksell coordinates, the gamma angle and the beam-on time.  Per examination it holds
the 24 skull-scaling radii, the target contours and the registration of every image stack to the frame.

The archive holds no delivery order (shots come in creation order) and no dose grid.
"""
import io
import zipfile
import xml.etree.ElementTree as ET

import numpy as np

CO60_HALF_LIFE_DAYS = 5.26 * 365.25    # the TPS's: the decay of its shot times and of its treatment dose rate


def decayedRate(rate, since, day):
    """A dose rate measured on the date `since` (YYYY-MM-DD...) decayed to the date `day`, Gy/min."""
    from datetime import date
    days = (date.fromisoformat(day[:10]) - date.fromisoformat(since[:10])).days
    return rate * 0.5 ** (days / CO60_HALF_LIFE_DAYS)


MAX_MEMBER_BYTES = 1 << 30                  # an archive member larger than this (1 GB, uncompressed) is not read


def member(z, name):
    """One member of an archive (zipfile), read after its uncompressed size is checked (no member inflates past
    MAX_MEMBER_BYTES)."""
    size = z.getinfo(name).file_size
    if size > MAX_MEMBER_BYTES:
        raise ValueError(f'{name}: {size >> 20} MB uncompressed in the archive, more than {MAX_MEMBER_BYTES >> 20} MB: not read')
    return z.read(name)


def planDescription(path):
    """PatInfo.xml of the archive as an ElementTree root (XML in older archives, a length-prefixed text in newer ones)."""
    with zipfile.ZipFile(path) as z:
        raw = member(z, 'PatInfo.xml')
    if raw.lstrip()[:14] == b'<los_dump_info':
        return parseTextDump(raw)
    return ET.parse(io.BytesIO(raw)).getroot()


def parseTextDump(raw):
    """The newer text form -> the same element tree as the XML.  Records: '<tag' opens an element, '>tag'
    closes it, '#key=n:value' and '*key=n:value' are attributes whose value is exactly n bytes, '+=n:id' is the
    element id, '!=n:value' a checksum (not used here)."""
    root = ET.Element('los')
    stack = [root]
    i, n = 0, len(raw)
    while i < n:
        c = raw[i:i + 1]
        if c in (b'\n', b'\r'):
            i += 1
        elif c in (b'<', b'>'):
            j = raw.find(b'\n', i)
            j = n if j < 0 else j
            tag = raw[i + 1:j].decode().strip()
            if c == b'<':
                stack.append(ET.SubElement(stack[-1], tag))
            elif stack[-1].tag != tag:
                raise ValueError(f'closes {tag!r} but {stack[-1].tag!r} is open (byte {i})')
            else:
                stack.pop()
            i = j + 1
        elif c in (b'#', b'*', b'+', b'!'):
            eq = raw.index(b'=', i)
            colon = raw.index(b':', eq)
            size = int(raw[eq + 1:colon])
            key = 'xml_tmp_id' if c == b'+' else raw[i + 1:eq].decode()
            value = raw[colon + 1:colon + 1 + size]
            i = colon + 1 + size
            if c != b'!':
                stack[-1].set(key, value.decode('utf-8', 'replace'))
        else:
            raise ValueError(f'unexpected {raw[i:i + 30]!r} at byte {i}')
    return root


def number(el, name, default=None):
    """An XML attribute as a float, or `default` when it is missing or empty; a value that is not a number stops the
    reading (ValueError naming it): a shot whose beam-on time or gamma angle cannot be read is not left out or turned to
    90 degrees unsaid."""
    v = el.get(name) if el is not None else None
    if v in (None, ''):
        return default
    try:
        return float(v)
    except ValueError:
        raise ValueError(f'{el.tag} {name}={v!r} is not a number') from None


def readPlans(path):
    """Every treatment plan of the archive, in document order.  Each plan gets a unique `key`: the examination
    comment when it holds the only plan of that comment, else 'comment/planName' (with #2, #3 for repeats)."""
    root = planDescription(path)
    infoEl = root.find('los_dump_info')
    info = infoEl.attrib if infoEl is not None else {}
    schema = info.get('schema_version') or (
        f"{info['schema_major_version']}.{info.get('schema_minor_version', '0')}" if 'schema_major_version' in info else None)
    plans = []
    for patient in root.findall('patients'):
        for ei, exam in enumerate(patient.findall('examinations')):
            for pi, tp in enumerate(exam.findall('treatment_plans')):
                plan = readPlan(exam, tp, info, patient)
                plan.update(archivePath=path, examIndex=ei, planIndex=pi, schemaVersion=schema)
                plans.append(plan)
    byComment = {}
    for plan in plans:
        byComment.setdefault(plan['case'] or '', []).append(plan)
    seen = set()
    for plan in plans:
        c = plan['case'] or ''
        key = c if (c and len(byComment[c]) == 1) else f"{c or 'exam' + str(plan['examIndex'])}/{plan['planName']}"
        k, i = key, 2
        while k in seen:
            k = f'{key}#{i}'; i += 1
        seen.add(k); plan['key'] = k
    return plans


def registrations(exam):
    """({stack name: {'matrix' (pixel -> Leksell mm, 4x4), 'fusedTo', 'sopInstanceUids'}}, the stacks' XML elements).  A fused stack's matrix maps
    to the reference stack's pixels; it is composed here with the reference stack's frame registration."""
    stacks = {st.get('xml_tmp_id'): st for st in exam.findall('image_stacks')}
    raw = {}
    for r in exam.findall('registrations'):
        st = stacks.get(r.get('stack_ref'))
        if st is None:
            continue
        M = np.array([[float(r.get(f'm{i}{j}')) for j in range(4)] for i in range(4)])
        ref = r.get('reference_stack_ref')
        raw[r.get('stack_ref')] = (st, M, ref if ref not in (None, '', '0') else None)
    out = {}
    for st, M, ref in raw.values():
        fusedTo = None
        if ref is not None:
            if ref not in raw or raw[ref][2] is not None:
                continue
            M = raw[ref][1] @ M
            fusedTo = raw[ref][0].get('name')
        name, i = st.get('name'), 2
        while name in out:
            name = f"{st.get('name')}#{i}"; i += 1
        out[name] = dict(matrix=M.tolist(), fusedTo=fusedTo, sopInstanceUids=[im.get('sop_instance_uid') for im in st.findall('images')])
    return out, stacks


def readPlan(exam, tp, info, patient):
    """One treatment plan of an archive as a dict: its targets (prescription, isodose, weight) and their shots
    (position in Leksell mm, beam-on minutes, the collimator of each sector with the blocked ones, gamma angle),
    the calibration, the skull-scaling radii, the volumes, the image registrations and the dates."""
    regs, stacks = registrations(exam)
    shots, targets = [], []
    for ti, tg in enumerate(tp.findall('targets')):
        tgShots = tg.findall('shots')
        weight = number(tg, 'weight', 0.0)
        targets.append(dict(name=tg.get('name'), index=ti, prescriptionGy=number(tg, 'prescription_dose'),
                            prescriptionIsodose=number(tg, 'prescription_isodose'), weight=weight,
                            centerLeksell=(number(tg, 'center_x'), number(tg, 'center_y'), number(tg, 'center_z')),
                            resolution=number(tg, 'resolution'), widthMm=number(tg, 'width'), nShots=len(tgShots)))
        for si, sh in enumerate(tgShots):
            minutes = number(sh, 'shot_time', 0.0)
            collimator = [int(sh.get(f'c_sector_{i}', '0') or 0) for i in range(1, 9)]
            blocked = [sh.get(f'p_sector_{i}') == '1' for i in range(1, 9)]
            shots.append(dict(
                target=tg.get('name'), targetIndex=ti, shotIndexInTarget=si,
                prescriptionGy=targets[-1]['prescriptionGy'], prescriptionIsodose=targets[-1]['prescriptionIsodose'],
                isoLeksell=(number(sh, 'x'), number(sh, 'y'), number(sh, 'z')), minutes=minutes,
                minutesAtCalibration=number(sh, 'total_time_at_calibration_date'),   # the TPS's own decay
                rateAtFocus=(weight / minutes) if len(tgShots) == 1 and minutes > 0 else None,   # single-shot targets only
                collimator=collimator, blocked=blocked,
                sectors=[0 if b else c for c, b in zip(collimator, blocked, strict=True)],      # sectors 1-8
                gamma=number(sh, 'gamma', 90.0)))
    shots = [s for s in shots if s['minutes'] > 0]
    volumes = []
    for v in exam.findall('volumes'):
        st = stacks.get(v.get('image_stack_ref'))
        regions = [dict(slice=int(rg.get('z')), vertices=[(float(vt.get('x')), float(vt.get('y'))) for vt in rg.findall('vertices')])
                   for rg in v.findall('regions')]
        volumes.append(dict(name=v.get('name'), stack=st.get('name') if st is not None else None,
                            regions=[r for r in regions if len(r['vertices']) >= 3], classification=v.get('classification')))
    skull = exam.find('ssi_skulls')
    return dict(
        case=exam.get('comment'), planName=tp.get('name'), treatmentDate=tp.get('treatment_date'), examDate=exam.get('date'),
        calibrationGyPerMin=number(tp, 'gk_calibration_dose_rate'), calibrationDate=tp.get('gk_calibration_date'),
        outputFactor4=number(tp, 'gk_calibration_of4'), outputFactor8=number(tp, 'gk_calibration_of8'),
        doseEngine=tp.get('dose_engine_type'), planState=tp.get('state'), unitType=tp.get('treatment_unit_type'),
        highDoseResolution=tp.get('high_dose_resolution') == '1',
        exported=bool(tp.get('export_id') or tp.get('treatment_number')), approvalTime=tp.get('approval_time') or None,
        fractionsPreviouslyDelivered=int(number(tp, 'number_of_previously_delivered_fractions', 0)),
        nFractions=max(1, int(number(tp, 'number_of_fractions', 1) or 1)),
        interrupted=bool(tp.get('interrupted_plan_reference')), phantom=exam.get('dosimetry_phantom') == '1',
        skullRadii={k: float(v) for k, v in skull.attrib.items() if k[:1] == 'r' and k[1:].isdigit()} if skull is not None else {},
        shots=shots, targets=targets, volumes=volumes, registrations=regs,
        imageStacks=[st.get('name') for st in exam.findall('image_stacks')],
        gammaPlanVersion=info.get('app_version'), patientId=patient.get('id'))


def fractionDates(plan):
    """The days of the CBCT stacks in the archive, from the treatment date on, in order: with several fractions in one
    archive, a cone-beam CT is taken on every treatment day (the stack names start with 'CBCT')."""
    from datetime import date
    days = set()
    for name, reg in plan['registrations'].items():
        if not str(name).upper().startswith('CBCT') or not reg.get('sopInstanceUids'):
            continue
        try:
            h = stackHeader(plan, name)
            d = str(h.get('AcquisitionDate') or h.get('SeriesDate') or h.get('StudyDate') or '')
            days.add(date(int(d[:4]), int(d[4:6]), int(d[6:8])))
        except (KeyError, OSError, ValueError):
            continue
    if not days or not plan.get('treatmentDate'):
        return []
    start = date.fromisoformat(plan['treatmentDate'][:10])
    return sorted(d for d in days if d >= start)


def hasFrame(plan):
    """True when a registered image stack of the plan can give the Leksell -> DICOM frame (two slices or more)."""
    return any(len(r.get('sopInstanceUids') or []) >= 2 for r in plan['registrations'].values())


def defaultStack(plan):
    """The image stack the frame transform is taken from: 't1' if present, else the stack of the first target
    contour, else the first frame-registered stack; stacks of a single slice (projection images) have no frame."""
    regs = plan['registrations']
    direct = [k for k, r in regs.items() if not r.get('fusedTo') and len(r.get('sopInstanceUids') or []) >= 2]
    if 't1' in direct:
        return 't1'
    for v in plan['volumes']:
        if v['stack'] in direct:
            return v['stack']
    if direct:
        return direct[0]
    multi = [k for k, r in regs.items() if len(r.get('sopInstanceUids') or []) >= 2]
    if multi:
        return multi[0]
    if regs:
        return next(iter(regs))
    raise KeyError(f"{plan.get('key', plan['case'])}: no registered image stack")


def sliceHeader(plan, reg, i):
    """The DICOM header (no pixels) of slice i of a registered stack: from the archive, or from the image file when the
    stack is a DICOM series beside an export (a plan without its archive, dicomplan.py)."""
    import pydicom
    if reg.get('files'):
        return pydicom.dcmread(reg['files'][i], stop_before_pixels=True, force=True)
    with zipfile.ZipFile(plan['archivePath']) as z:
        return pydicom.dcmread(io.BytesIO(member(z, reg['sopInstanceUids'][i])), stop_before_pixels=True, force=True)


def leksellToDicom(plan, stack=None):
    """The 4x4 Leksell -> DICOM patient affine: the stack's frame registration composed with its DICOM geometry (read
    from the slices stored in the archive)."""
    stack = stack or defaultStack(plan)
    reg = plan['registrations'][stack]
    uids = reg['sopInstanceUids']
    if len(uids) < 2:
        raise ValueError(f'stack {stack}: a single slice has no frame of its own')
    from . import dicomrt
    D = dicomrt.stackMatrix(sliceHeader(plan, reg, 0), sliceHeader(plan, reg, len(uids) - 1), len(uids))
    return D @ np.linalg.inv(np.array(reg['matrix'], float))


def stackHeader(plan, stack=None):
    """The DICOM header (no pixels) of the first slice of an image stack in the archive: its study and frame of
    reference are those of the plan's images."""
    stack = stack or defaultStack(plan)
    return sliceHeader(plan, plan['registrations'][stack], 0)


def affineFromShots(plan, dicomShots):
    """Leksell -> DICOM affine from the shot positions alone (plans without a registered image stack): shots paired
    by beam-on time; the rotation fitted when there are three or more non-collinear shots, otherwise the aligned
    frame diag(1, -1, -1).  Returns (4x4, largest residual in mm)."""
    L = np.array([s['isoLeksell'] for s in plan['shots']], float)
    D = np.array([s['isoDicom'] for s in dicomShots], float)
    if len(L) != len(D):
        raise ValueError(f'{len(L)} archive shots vs {len(D)} RTPLAN beams')
    from .delivery import pairByTime
    D = D[pairByTime(plan['shots'], dicomShots)]
    R = np.diag([1.0, -1.0, -1.0])
    if len(L) >= 3 and np.linalg.matrix_rank(L - L.mean(axis=0), tol=1.0) >= 2:
        U, _, Vt = np.linalg.svd((L - L.mean(axis=0)).T @ (D - D.mean(axis=0)))
        R = Vt.T @ np.diag([1, 1, np.sign(np.linalg.det(Vt.T @ U.T))]) @ U.T
    t = D.mean(axis=0) - L.mean(axis=0) @ R.T
    T = np.eye(4); T[:3, :3] = R; T[:3, 3] = t
    return T, float(np.linalg.norm(L @ R.T + t - D, axis=1).max())       # the farthest shot, in mm


def readImageStack(plan, stack=None):
    """The slices of an image stack from the archive, as pydicom datasets in stack order."""
    import pydicom
    from pydicom.uid import ExplicitVRLittleEndian, ImplicitVRLittleEndian
    stack = stack or defaultStack(plan)
    reg = plan['registrations'][stack]
    if reg.get('files'):                                 # a DICOM series beside the export (dicomplan.py)
        return [pydicom.dcmread(f, force=True) for f in reg['files']]
    out = []
    with zipfile.ZipFile(plan['archivePath']) as z:
        for uid in reg['sopInstanceUids']:
            ds = pydicom.dcmread(io.BytesIO(member(z, uid)), force=True)
            if 'TransferSyntaxUID' not in getattr(ds, 'file_meta', {}):        # datasets are stored without file meta
                ds.file_meta = getattr(ds, 'file_meta', None) or pydicom.dataset.FileMetaDataset()
                ds.file_meta.TransferSyntaxUID = ImplicitVRLittleEndian if ds.is_implicit_VR else ExplicitVRLittleEndian
            out.append(ds)
    return out
