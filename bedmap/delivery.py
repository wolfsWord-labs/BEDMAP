# Copyright (C) 2026 Alperen Sözer
# SPDX-License-Identifier: AGPL-3.0-or-later
# Free software under the GNU Affero General Public License, version 3 or later (LICENSE); commercial licence: COMMERCIAL.md.
"""Delivery order of the shots and the pauses between them: what the BED needs beyond the dose.

Orders
  'auto'      'table' when the plan has one, else 'rtplan' when the RTPLAN exists, else 'nearest'.
  'table'     a delivery order given in a table: the order column of the sectors table beside a DICOM-RT export (plans
              without an archive), or <archive name>.order.csv beside an archive (columns shot, order; plan when the
              archive holds several plans; tools/tablesTemplate.py writes an empty one).  The protocol's Run-Step list.
  'rtplan'    the BeamNumber order of the DICOM RTPLAN, taken as the delivery order (the protocol's Run-Step list;
              paired with the archive shots by name, A1, A2 ..., else by beam-on time).  Use it whenever the export exists.
  'nearest'   from the shot of the lowest z on to the nearest shot not yet given: a stand-in when neither a table nor
              the RTPLAN gives the order.
  'archive'   the order of the shots in the .lgp archive (creation order; not necessarily the delivery order).
  'shortest'  the shortest open path through the isocentres (exact up to 8 shots, otherwise nearest neighbour
              followed by 2-opt from every start).

Pauses
  'fixed'     the same pause after every shot (setting intervalSeconds, default 3.5 s: the couch and the collimators
              move at the same time between shots, 2.4-6 s on Perfexion and ICON).
  'couch'     a fixed overhead plus the couch travel between isocentres (largest axis distance) at a given speed.
"""
import itertools
import os

import numpy as np


def distances(points, metric='euclid'):
    d = points[:, None, :] - points[None, :, :]
    if metric == 'chebyshev':
        return np.abs(d).max(-1)
    return np.sqrt((d ** 2).sum(-1))


def pathLength(C, order):
    return float(sum(C[a, b] for a, b in zip(order[:-1], order[1:])))


def shortestOpenPath(points):
    """The order of the points (shot positions) with the shortest path through all of them, open at both ends: every
    order for up to 8 points; beyond, from each starting point the nearest neighbour after nearest neighbour, then
    2-opt (reversing a stretch while that shortens the path), and the shortest of those."""
    P = np.asarray(points, float); n = len(P)
    if n <= 2:
        return list(range(n))
    C = distances(P)
    if n <= 8:
        return list(min(itertools.permutations(range(n)), key=lambda p: pathLength(C, p)))
    best = None
    for start in range(n):
        left = set(range(n)) - {start}; order = [start]
        while left:
            nxt = min(left, key=lambda k: (C[order[-1], k], k)); order.append(nxt); left.remove(nxt)
        improved = True
        while improved:
            improved = False
            for i in range(1, n - 1):
                for j in range(i + 1, n):
                    # reversing order[i..j] changes only the edges at its two ends; a change that clearly does not
                    # shorten the path is skipped, the others are decided on the whole length as before
                    change = C[order[i - 1], order[j]] - C[order[i - 1], order[i]]
                    if j + 1 < n:
                        change += C[order[i], order[j + 1]] - C[order[j], order[j + 1]]
                    if change > -1e-9 + 1e-6:
                        continue
                    candidate = order[:i] + order[i:j + 1][::-1] + order[j + 1:]
                    if pathLength(C, candidate) < pathLength(C, order) - 1e-9:
                        order = candidate; improved = True
        if best is None or pathLength(C, order) < pathLength(C, best):
            best = order
    return best


def shotName(shot):
    """The TPS's name of an archive shot: its target's letter and its number in the target (A1, A2 ... B1), as the
    RTPLAN's beam names and the protocol's shot column give it; None for a shot without them (a plan from the export)."""
    if shot.get('targetIndex') is None or shot.get('shotIndexInTarget') is None:
        return None
    return f"{chr(ord('A') + int(shot['targetIndex']))}{int(shot['shotIndexInTarget']) + 1}"


def pairByName(archiveShots, rtplanShots):
    """For each archive shot the index of the RTPLAN beam of the same name (A1, A2 ...), or None when the names do
    not pair every shot with exactly one beam."""
    names = [shotName(s) for s in archiveShots]
    beams = {}
    for j, b in enumerate(rtplanShots):
        beams.setdefault(str(b.get('name', '')).strip(), []).append(j)
    if None in names or len(set(names)) != len(names) or any(len(beams.get(n, [])) != 1 for n in names):
        return None
    return [beams[n][0] for n in names]


def pairByTime(archiveShots, rtplanShots):
    """For each archive shot the index of its RTPLAN beam: by name when the names pair every shot (pairByName), else
    the beam with the same beam-on time."""
    byName = pairByName(archiveShots, rtplanShots)
    if byName is not None:
        return byName
    if len(archiveShots) != len(rtplanShots):
        raise ValueError(f'{len(archiveShots)} shots in the archive, {len(rtplanShots)} beams in the RTPLAN: they cannot be paired')
    free, out = list(range(len(rtplanShots))), []
    for s in archiveShots:
        j = min(free, key=lambda j: abs(rtplanShots[j]['minutes'] - s['minutes']))
        out.append(j); free.remove(j)
    return out


def tiedTimes(archiveShots, rtplanShots, tol=1e-6):
    """How many archive shots have more than one RTPLAN beam with their beam-on time, when the pairing goes by time
    (pairByName found no pairing): those are paired by list position, so their RTPLAN order (and the frame fit's
    pairing) may be crossed.  0 when the names pair them."""
    if pairByName(archiveShots, rtplanShots) is not None:
        return 0
    minutes = np.array([b['minutes'] for b in rtplanShots], float)
    return int(sum(np.sum(np.abs(minutes - s['minutes']) <= np.abs(minutes - s['minutes']).min() + tol) > 1 for s in archiveShots))


def nearestFromLowest(points):
    """The order of the shot positions (Leksell mm) that starts at the lowest z (the first in the list on a tie) and
    goes on to the nearest shot not yet given (Euclidean; the first in the list on a tie): a stand-in for the TPS's
    delivery order, whose exact rule is not published."""
    P = np.asarray(points, float); n = len(P)
    if n == 0:
        return []
    order = [int(np.lexsort((np.arange(n), P[:, 2]))[0])]
    left = set(range(n)) - {order[0]}
    while left:
        cur = P[order[-1]]
        nxt = min(left, key=lambda k: (float(np.sqrt(((P[k] - cur) ** 2).sum())), k))
        order.append(nxt); left.remove(nxt)
    return order


ORDER_TABLE_SUFFIX = '.order.csv'


def orderTablePath(archivePath):
    """<archive name>.order.csv beside the archive, or None when there is none."""
    if not archivePath:
        return None
    p = os.path.splitext(archivePath)[0] + ORDER_TABLE_SUFFIX
    return p if os.path.exists(p) else None


def readOrderTable(path, plan):
    """The delivery order of the plan's shots (indices of plan['shots']) from an order table: columns shot (the TPS's
    name, A1, A2 ...) and order (1, 2 ...), and plan (the plan's name) when the archive holds more than one plan; rows
    of other plans are skipped.  Every shot of the plan once, the orders 1..n once each; anything else is an error."""
    import csv
    with open(path, newline='', encoding='utf-8-sig') as f:
        rows = [{(k or '').strip().lower(): (v or '').strip() for k, v in r.items()} for r in csv.DictReader(f)]
    if not rows or 'shot' not in rows[0] or 'order' not in rows[0]:
        raise ValueError(f'{os.path.basename(path)}: needs the columns shot and order (and plan for an archive of several plans)')
    if 'plan' in rows[0]:
        rows = [r for r in rows if r['plan'] in ('', plan.get('planName'))]
    names = [shotName(s) for s in plan['shots']]
    index = {n: i for i, n in enumerate(names)}
    given = {}
    for r in rows:
        if not r['shot'] and not r['order']:
            continue
        if r['shot'] not in index:
            raise ValueError(f"{os.path.basename(path)}: shot {r['shot']!r} is not a shot of plan {plan.get('planName')} "
                             f"({', '.join(n for n in names if n)})")
        try:
            k = int(r['order'])
        except ValueError:
            raise ValueError(f"{os.path.basename(path)}: shot {r['shot']}: order {r['order']!r} is not a whole number") from None
        if r['shot'] in given:
            raise ValueError(f"{os.path.basename(path)}: shot {r['shot']} is listed twice")
        given[r['shot']] = k
    if sorted(given.values()) != list(range(1, len(names) + 1)) or len(given) != len(names):
        missing = [n for n in names if n not in given]
        raise ValueError(f"{os.path.basename(path)}: plan {plan.get('planName')} has {len(names)} shots; the table must give "
                         f"each one order, 1 to {len(names)} once each" + (f" (missing: {', '.join(missing)})" if missing else ''))
    return sorted(range(len(names)), key=lambda i: given[names[i]])


def deliveryOrder(plan, mode, rtplanShots=None):
    """Indices of plan['shots'] in delivery order."""
    n = len(plan['shots'])
    if mode == 'archive':
        return list(range(n))
    if mode == 'rtplan':
        if rtplanShots is None:
            raise ValueError("order 'rtplan' needs the RTPLAN")
        beamOf = pairByTime(plan['shots'], rtplanShots)
        return sorted(range(n), key=lambda i: beamOf[i])
    if mode == 'shortest':
        return shortestOpenPath([s['isoLeksell'] for s in plan['shots']])
    if mode == 'nearest':
        return nearestFromLowest([s['isoLeksell'] for s in plan['shots']])
    if mode == 'table':
        if not plan.get('tableOrder'):
            raise ValueError("order 'table' needs a sectors table with an order column")
        return list(plan['tableOrder'])
    raise ValueError(f'unknown order {mode!r}')


def pauses(shots, model='fixed', seconds=None, overheadSeconds=3.0, couchSpeed=10.0):
    """Pause after each shot, in hours (the last one is not used); seconds: the fixed pause [bed.DEFAULTS'
    intervalSeconds]."""
    if seconds is None:
        from .bed import DEFAULTS
        seconds = DEFAULTS['intervalSeconds']
    n = len(shots)
    if model == 'fixed':
        return np.full(n, seconds / 3600.0)
    P = np.array([s['isoLeksell'] for s in shots], float)
    travel = np.r_[np.abs(np.diff(P, axis=0)).max(axis=1), 0.0]     # Chebyshev: the couch moves its axes together
    return (overheadSeconds + travel / couchSpeed) / 3600.0
