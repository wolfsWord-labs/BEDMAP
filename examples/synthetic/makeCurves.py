# Copyright (C) 2026 Alperen Sözer
# SPDX-License-Identifier: AGPL-3.0-or-later
# Free software under the GNU Affero General Public License, version 3 or later (LICENSE); commercial licence: COMMERCIAL.md.
"""Make the synthetic example: single-shot profiles computed by the engine from a known profile, with noise.

    python examples/synthetic/makeCurves.py [--profile examples/synthetic/knownProfile.json] [--noise 0.01]
        [--step 0.5] [--axes xyz] [--out examples/synthetic/syntheticShots.csv]

Computes from the known profile (knownProfile.json: an analytic profile, so the fit can give it back), in the 80 mm
sphere of tools/fitProfile.py, the dose of one shot with all eight sectors on 4, 8 and 16 mm
along the given axes (x, y and z every 0.5 mm to +-30 mm unless told otherwise), normalises each curve to its maximum
and adds Gaussian noise of the given fraction of the maximum (seeded, so the file is the same every time).  Fitting
these curves with tools/fitProfile.py should give back the profile they were made from.
"""
import argparse
import os
import sys

import numpy as np
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, '..', '..', 'tools'))
import fitProfile as fp   # noqa: E402


def main():
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument('--profile', default=os.path.join(HERE, 'knownProfile.json')); ap.add_argument('--noise', type=float, default=0.01)
    ap.add_argument('--step', type=float, default=0.5, help='mm between the points of a curve')
    ap.add_argument('--axes', default='xyz', help='the axes scanned, e.g. xz')
    ap.add_argument('--out', default=os.path.join(HERE, 'syntheticShots.csv'))
    a = ap.parse_args()
    profile = fp.profiles.load(a.profile)
    rng = np.random.default_rng(0)
    pos = np.arange(-30.0, 30.0001, a.step)
    rows = []
    for c in fp.profiles.COLLIMATORS:
        P = profile[c](fp.KNOTS)
        for axis in a.axes:
            f = np.interp(pos, fp.FINE, fp.curveDesign(axis, c, None, False) @ P)
            y = f / f.max() + rng.normal(0.0, a.noise, len(pos))
            rows += [dict(collimator=c, axis=axis, series='synthetic', posMm=float(p), relDose=float(v)) for p, v in zip(pos, y)]
    out = a.out
    pd.DataFrame(rows).to_csv(out, index=False, float_format='%.5f')
    print(f'{len(rows)} points from profile {a.profile} with {100 * a.noise:g} % noise -> {out}')


if __name__ == '__main__':
    main()
