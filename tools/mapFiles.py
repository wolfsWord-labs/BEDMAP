# Copyright (C) 2026 Alperen Sözer
# SPDX-License-Identifier: AGPL-3.0-or-later
# Free software under the GNU Affero General Public License, version 3 or later (LICENSE); commercial licence: COMMERCIAL.md.
"""The dose and BED maps of an output folder (or of one run folder) from one form into the other: full grids (dose.npy,
bed.npy, bed_t<n>.npy) or compact (*.sparse.npz, only the voxels with a dose).  The numbers stay the same to the last
bit; BEDMAP reads either form.

    python tools/mapFiles.py full OUTPUT           every run of OUTPUT/plans as full grids (for numpy or other software)
    python tools/mapFiles.py sparse OUTPUT         back to the compact form
    python tools/mapFiles.py full OUTPUT/plans/P-001_x__physicsTmr10     one run folder
"""
import argparse
import os
import sys

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..'))
from bedmap import maps  # noqa: E402


def runFolders(where):
    """The run folders under `where`: itself when it holds a summary.json, else those of where/plans or where."""
    if os.path.exists(os.path.join(where, 'summary.json')):
        return [where]
    base = os.path.join(where, 'plans') if os.path.isdir(os.path.join(where, 'plans')) else where
    return [os.path.join(base, d) for d in sorted(os.listdir(base)) if os.path.exists(os.path.join(base, d, 'summary.json'))]


def main():
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument('form', choices=['full', 'sparse']); ap.add_argument('where')
    a = ap.parse_args()
    folders = runFolders(a.where)
    if not folders:
        raise SystemExit(f'no run folder (with summary.json) in {a.where}')
    for f in folders:
        done = maps.convert(f, a.form == 'sparse')
        print(f"{os.path.basename(f)}: {', '.join(done) if done else 'already ' + a.form}")


if __name__ == '__main__':
    main()
