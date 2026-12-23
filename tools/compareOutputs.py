# Copyright (C) 2026 Alperen Sözer
# SPDX-License-Identifier: AGPL-3.0-or-later
# Free software under the GNU Affero General Public License, version 3 or later (LICENSE); commercial licence: COMMERCIAL.md.
"""Compare two BEDMAP output folders computed from the same data, e.g. on two computers (another GPU, another system).

    python tools/compareOutputs.py OUTPUT_A OUTPUT_B [--report FILE.md]

Runs are matched by their RTPLAN UID and profile (sums of sessions by the UIDs of their plans), not by pseudonym, so
two inventories may number the patients differently.  For every run in both: the summary values (gamma pass rates,
best scale, Dice shift, V12, maxima), every structure value, and the dose and BED maps voxel by voxel: the relative
difference where the first is 10 % of its maximum or more, with the share of those voxels within 2 % (all of them
within 2 % means a local 2 %/1 mm gamma of 100 % without any search), and the largest absolute difference anywhere on
the head grid where both have dose.  Prints a table and the largest differences; nothing is written into either
folder.
"""
import argparse
import csv
import json
import os
import sys

import numpy as np

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..'))

SUMMARY = (('gamma 2/1 %', lambda s: 100 * s['check']['gamma']['2%/1mm']['passRate']),
           ('best scale', lambda s: s['check']['bestScalar']),
           ('Dice shift mm', lambda s: s['check']['diceShiftMm']),
           ('V12 cc', lambda s: s['V12totalMm3'] / 1000),
           ('max dose Gy', lambda s: s['maxDose']),
           ('max BED', lambda s: s['maxBed']))


def runs(out):
    """{(UID or UIDs, profile): run folder} of an output folder."""
    root = os.path.join(out, 'plans')
    found, uids = {}, {}
    for d in sorted(os.listdir(root)) if os.path.isdir(root) else []:
        p = os.path.join(root, d)
        try:
            with open(os.path.join(p, 'summary.json'), encoding='utf-8') as f:
                s = json.load(f)
        except (OSError, ValueError):
            continue
        if s.get('kind') != 'sessionSum' and s.get('rtplanUid'):
            uids[s.get('plan')] = s['rtplanUid']
        found[d] = s
    out_ = {}
    for d, s in found.items():
        if s.get('kind') == 'sessionSum':
            key = ('sum', tuple(sorted(uids.get(m['plan'], m['plan']) for m in s.get('members', []))), s.get('profile'))
        else:
            key = (s.get('rtplanUid') or s.get('plan'), s.get('profile'))
        out_[key] = (os.path.join(root, d), s)
    return out_


def value(f, s):
    try:
        return float(f(s))
    except (KeyError, TypeError, ValueError):
        return None


def mapDiff(a, b, name):
    from bedmap import maps
    x, y = maps.load(a, name[:-4]), maps.load(b, name[:-4])
    if x is None or y is None:
        return None
    if x.shape != y.shape:
        return 'grid differs'
    x, y = np.asarray(x, float), np.asarray(y, float)
    m = x >= 0.1 * x.max() if x.size and x.max() > 0 else np.zeros(x.shape, bool)
    if not m.any():
        return None
    r = 100 * (y[m] - x[m]) / x[m]
    both = (x > 0) & (y > 0)                     # where both have a value (the BED is computed from 1 Gy up: at that edge one may be 0)
    return r.mean(), r.std(), np.abs(r).max(), np.abs(y - x)[both].max(), 100 * np.mean(np.abs(r) <= 2)


def structures(p):
    f = os.path.join(p, 'structures.csv')
    if not os.path.exists(f):
        return {}
    with open(f, encoding='utf-8') as h:
        return {r['structure']: r for r in csv.DictReader(h)}


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument('a'); ap.add_argument('b'); ap.add_argument('--report')
    a = ap.parse_args(argv)
    A, B = runs(a.a), runs(a.b)
    both = [k for k in A if k in B]
    lines = [f'# {os.path.abspath(a.a)} vs {os.path.abspath(a.b)}', '',
             f'{len(both)} runs in both; only in the first {len(set(A) - set(B))}, only in the second {len(set(B) - set(A))}.', '']
    devices = sorted({str(s.get('device')) for _, s in A.values()}), sorted({str(s.get('device')) for _, s in B.values()})
    lines += [f'Devices: first {", ".join(devices[0])}; second {", ".join(devices[1])}.', '',
              '| run | dose % (mean / sd / max) | BED % (mean / sd / max) | dose, BED: largest absolute difference | '
              'dose, BED: voxels within 2 % | ' + ' | '.join(n for n, _ in SUMMARY) + ' |',
              '|---|---|---|---|---|' + '---|' * len(SUMMARY)]
    worst = {}
    for k in sorted(both, key=str):
        (pa, sa), (pb, sb) = A[k], B[k]
        cells, extra = [], [[], []]
        for name in ('dose.npy', 'bed.npy'):
            d = mapDiff(pa, pb, name)
            cells.append('-' if d is None else d if isinstance(d, str) else f'{d[0]:+.6f} / {d[1]:.6f} / {d[2]:.4f}')
            extra[0].append(f'{d[3]:.3g}' if isinstance(d, tuple) else '-')
            extra[1].append(f'{d[4]:.2f}' if isinstance(d, tuple) else '-')
            if isinstance(d, tuple) and d[2] > worst.get(name, (0,))[0]:
                worst[name] = (d[2], os.path.basename(pa))
            if isinstance(d, tuple) and d[3] > worst.get(name + ' absolute', (0,))[0]:
                worst[name + ' absolute'] = (d[3], os.path.basename(pa))
        cells += [' / '.join(extra[0]), ' / '.join(extra[1])]
        for n, f in SUMMARY:
            x, y = value(f, sa), value(f, sb)
            cells.append('-' if x is None or y is None else (f'{x:.6g}' if abs(x - y) <= 1e-9 * max(1, abs(x)) else f'{x:.6g} / {y:.6g}'))
            if x is not None and y is not None and abs(x - y) > worst.get(n, (0,))[0]:
                worst[n] = (abs(x - y), os.path.basename(pa))
        ra, rb = structures(pa), structures(pb)
        for st, r in ra.items():
            for col, v in r.items():
                try:
                    dv = abs(float(rb[st][col]) - float(v))
                except (KeyError, TypeError, ValueError):
                    continue
                if dv == dv and dv > worst.get('structures ' + col, (0,))[0]:
                    worst['structures ' + col] = (dv, f'{os.path.basename(pa)} {st}')
        lines.append(f'| {os.path.basename(pa)} | ' + ' | '.join(cells) + ' |')
    lines += ['', 'Largest differences (absolute; maps: largest relative difference in %, and "absolute" in Gy and Gy of the BED):', '']
    lines += [f'- {n}: {d:.6g} ({where})' for n, (d, where) in sorted(worst.items())]
    text = '\n'.join(lines) + '\n'
    print(text)
    if a.report:
        with open(a.report, 'w', encoding='utf-8') as f:
            f.write(text)


if __name__ == '__main__':
    sys.exit(main())
