# Copyright (C) 2026 Alperen Sözer
# SPDX-License-Identifier: AGPL-3.0-or-later
# Free software under the GNU Affero General Public License, version 3 or later (LICENSE); commercial licence: COMMERCIAL.md.
"""The structures of a plan: where they come from, what they are, and the user's corrections.

Every structure is named with its source: rtss:<name> from the RTSTRUCT export (the planning system's own form, used
whenever the plan has one), lgp:<name> from the archive (dicomrt.VolumeMask, undrawn slices filled by shape-based
interpolation) for a volume the export does not hold, or for every volume when there is no export.  Archive objects
drawn on a single slice (markers on a projection image) are not structures.

Every structure has a role:
  target   a treated volume (V12 outside targets leaves these out)
  oar      an organ at risk
  skull    the head outline (the TPS's *Skull); its DVH gives the head volume above a dose
  other    drawn but not defined (shown, so that the user can define it)
  exclude  left out of the results
The default comes from the source: the RTSTRUCT interpreted type (PTV, GTV, CTV -> target; ORGAN, AVOIDANCE -> oar;
EXTERNAL -> skull) or the archive classification (2 -> target, 1 -> oar), and the name '*Skull'.  The user can change
the role and the shown name of every structure (typing errors of the planning system, a target drawn as another
type): <output>/structureRoles.json, {plan id: {structure key (rtss:<name> or lgp:<name>): {"role": ..., "label": ...,
"target": ..., "tissue": ...}}} (target: the structure is a target for the plan indices; tissue: its BED constants by
name, --tissue), written by the window, read by every run.
"""
import json
import os
import re

from .files import readJson
from . import files

ROLES = ('target', 'oar', 'skull', 'other', 'exclude')
ROLES_FILE = 'structureRoles.json'
TARGET_TYPES = {'PTV', 'GTV', 'CTV', 'TREATED_VOLUME', 'IRRAD_VOLUME'}
OAR_TYPES = {'ORGAN', 'AVOIDANCE', 'CAVITY'}


def defaultRole(name, rtType=None, archiveClass=None):
    if name.lower().lstrip('*') == 'skull' or (rtType or '').upper() in ('EXTERNAL', 'BODY'):
        return 'skull'
    t = (rtType or '').upper()
    if t in TARGET_TYPES or archiveClass == '2':
        return 'target'
    if t in OAR_TYPES or archiveClass == '1':
        return 'oar'
    return 'other'


def fromRtstruct(rois):
    """rois: [(name, interpreted type)] of an RTSTRUCT."""
    return [dict(name=n, key=f'rtss:{n}', source='RTSTRUCT', type=t, role=defaultRole(n, rtType=t)) for n, t in rois]


def fromArchive(volumes, registered):
    """volumes: the archive's volume dicts (name, classification, stack, regions); registered: the registered stacks.
    Only volumes drawn on two or more slices of a registered image series: single-slice objects (markers drawn on a
    projection image, e.g. on the angiogram of an AVM plan) are not structures and are not listed."""
    out = []
    for v in volumes:
        if v.get('stack') in registered and len({r['slice'] for r in v['regions']}) >= 2:
            out.append(dict(name=v['name'], key=f"lgp:{v['name']}", source='archive', type=v.get('classification') or '',
                            role=defaultRole(v['name'], archiveClass=v.get('classification'))))
    return out


def prescription(item, targets):
    """(Rx in Gy, prescription isodose in %) of a target structure: the archive target of the same name (case and
    the TPS's letter prefix ignored), else the plan's only prescription; (None, None) when it cannot be told."""
    rx = [t for t in targets if t.get('prescriptionGy') is not None]

    name = plainName(item.get('name'))               # the TPS names its targets 'A:<volume>', 'B:<volume>' ...
    same = [t for t in rx if plainName(t.get('name')) == name]
    t = same[0] if same else rx[0] if len(rx) == 1 else None
    return (None, None) if t is None else (float(t['prescriptionGy']), t.get('prescriptionIsodose'))


def plainName(n):
    """A structure's or target's name without the TPS's target letter prefix ('A:avm' -> 'avm'), lower case."""
    return re.sub(r'^[A-Z]{1,2}:', '', str(n or '').strip()).lower()


def combined(rtss, archive, targets=()):
    """The RTSTRUCT structures and the archive volumes the export does not hold (by name, case ignored).  A structure
    named as one of the plan's prescribed targets (targets: the plan's target dicts; the TPS's letter prefix ignored)
    is a target whatever its type or classification says (a volume drawn as an organ, or exported without a type, and
    then prescribed to); the skull and excluded ones keep their role."""
    exported = {s['name'].lower() for s in rtss}
    out = list(rtss) + [a for a in archive if a['name'].lower() not in exported]
    prescribed = {plainName(t.get('name')) for t in targets or () if t.get('prescriptionGy') is not None}
    return [dict(s, role='target') if plainName(s['name']) in prescribed and s['role'] not in ('skull', 'exclude', 'target')
            else s for s in out]


def loadRoles(outDir):
    try:
        return readJson(os.path.join(outDir, ROLES_FILE), encoding='utf-8')
    except (OSError, ValueError):
        return {}


def saveRoles(outDir, roles):
    """Written to a temporary file and moved into place, so a run reading it meanwhile never sees half a file."""
    os.makedirs(outDir, exist_ok=True)
    path = os.path.join(outDir, ROLES_FILE)
    with files.atomic(path, 'w', encoding='utf-8') as f:
        json.dump(roles, f, indent=1, ensure_ascii=False)


def targetNumbers(numbers):
    """Target numbers (tgt1, tgt2 ...) of the targets of a plan, in list order: `numbers` holds the number the user gave
    each (None: none given).  Given numbers stay; the others take the free numbers from 1 up, in list order (with none
    given: 1, 2, 3 ... as listed).  Targets with the same number make one target."""
    taken = {n for n in numbers if n}
    out, nxt = [], 1
    for n in numbers:
        if n:
            out.append(int(n)); continue
        while nxt in taken:
            nxt += 1
        out.append(nxt); taken.add(nxt)
    return out


def resolved(planId, listed, outDir, roles=None):
    """The plan's structures with the user's role and label over the defaults: [{name, label, role, source, ...}]; the
    structures drawn or imported later (extra.py) follow the plan's own.  roles: loadRoles(outDir), when already read."""
    from . import extra
    own = (loadRoles(outDir) if roles is None else roles).get(planId, {})
    out = []
    keys = {s.get('key') or s['name'] for s in listed}
    for s in list(listed) + [x for x in extra.listed(outDir, planId) if x['key'] not in keys]:
        key = s.get('key') or s['name']
        u = own.get(key, {})
        role = u.get('role', s['role'])
        prefix = key.split(':', 1)[0] + ':' if ':' in key else ''
        name = u.get('label') or s['name']
        out.append(dict(s, key=key, role=role if role in ROLES else s['role'], label=prefix + name, shownName=name,
                        target=u.get('target'), tissue=u.get('tissue') or ''))
    return out


def summary(items):
    """'T: a, b | OaR: c | Skull: *Skull | ?: d' for a list of resolved structures."""
    parts = []
    for role, tag in (('target', 'T'), ('oar', 'OaR'), ('skull', 'Skull'), ('other', '?')):
        names = [s.get('label') or s.get('key') or s['name'] for s in items if s['role'] == role]
        if names:
            parts.append(f"{tag}: {', '.join(names)}")
    return ' | '.join(parts) or '-'
