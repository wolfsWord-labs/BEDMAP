# Copyright (C) 2026 Alperen Sözer
# SPDX-License-Identifier: AGPL-3.0-or-later
# Free software under the GNU Affero General Public License, version 3 or later (LICENSE); commercial licence: COMMERCIAL.md.
"""Empty sectors and SSI tables for a plan run without the archive (bedmap/dicomplan.py), or an empty delivery-order
table for an archive, to fill in from the planning system's printout.

    python tools/tablesTemplate.py RTPLAN.dcm [--out FOLDER]
    python tools/tablesTemplate.py ARCHIVE.lgp

An archive (.lgp) holds no delivery order (bedmap/delivery.py).  For one: <archive name>.order.csv beside it, columns
plan, shot (the TPS's names, A1, A2 ...), order (empty): fill in the order from the protocol's Run-Step list (1 for
Run-Step 1-1, ...).  Without it and without an RTPLAN, the run takes the shots from the lowest one to the nearest.

Writes <RTPLAN name>.sectors.csv (one row per shot of the RTPLAN: its beam number, sector1 ... sector8 empty, x, y, z
and order empty) and <RTPLAN name>.ssi.csv (ring 0 column 0, rings 1-4 columns 0-7, radiusMm empty) next to the RTPLAN
or in FOLDER.  Fill in the collimators (4, 8, 16, 0 for blocked) in the machine's sector numbers; x, y, z and order are
optional (all shots or none); delete the SSI file if the skull comes from an exported *Skull structure.  An existing
file is never overwritten.
"""
import argparse
import csv
import os
import sys

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..'))
import pydicom  # noqa: E402

from bedmap import dicomrt  # noqa: E402


def main():
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument('rtplan', help='an RTPLAN (sectors and SSI tables) or an .lgp archive (delivery-order table)')
    ap.add_argument('--out')
    a = ap.parse_args()
    if a.rtplan.lower().endswith('.lgp'):
        return orderTemplate(a.rtplan)
    ds = pydicom.dcmread(a.rtplan)
    shots = dicomrt.readShots(ds)
    folder = a.out or os.path.dirname(os.path.abspath(a.rtplan))
    stem = os.path.splitext(os.path.basename(a.rtplan))[0]
    sectors, ssi = os.path.join(folder, stem + '.sectors.csv'), os.path.join(folder, stem + '.ssi.csv')
    for p in (sectors, ssi):
        if os.path.exists(p):
            raise SystemExit(f'{p} exists: not overwritten')
    os.makedirs(folder, exist_ok=True)
    with open(sectors, 'w', newline='', encoding='utf-8') as f:
        w = csv.writer(f)
        w.writerow(['beam'] + [f'sector{s}' for s in range(1, 9)] + ['x', 'y', 'z', 'order'])
        for s in shots:
            w.writerow([s['beam']] + [''] * 12)
    with open(ssi, 'w', newline='', encoding='utf-8') as f:
        w = csv.writer(f)
        w.writerow(['ring', 'column', 'radiusMm'])
        w.writerow([0, 0, ''])
        for ring in range(1, 5):
            for col in range(8):
                w.writerow([ring, col, ''])
    print(f'{len(shots)} shots -> {sectors}\nSSI (the vertex and the 32 positions of rings 1-4: fill the measured ones, '
          f'leave the others empty) -> {ssi}')


def orderTemplate(archive):
    """<archive name>.order.csv beside the archive: every shot of every plan, the order column empty."""
    from bedmap import delivery, lgp
    path = os.path.splitext(archive)[0] + delivery.ORDER_TABLE_SUFFIX
    if os.path.exists(path):
        raise SystemExit(f'{path} exists: not overwritten')
    plans = lgp.readPlans(archive)
    with open(path, 'w', newline='', encoding='utf-8') as f:
        w = csv.writer(f)
        w.writerow(['plan', 'shot', 'order'])
        for plan in plans:
            for s in plan['shots']:
                w.writerow([plan['planName'], delivery.shotName(s), ''])
    print(f"{sum(len(p['shots']) for p in plans)} shots of {len(plans)} plan(s) -> {path}")


if __name__ == '__main__':
    main()
