# Copyright (C) 2026 Alperen Sözer
# SPDX-License-Identifier: AGPL-3.0-or-later
# Free software under the GNU Affero General Public License, version 3 or later (LICENSE); commercial licence: COMMERCIAL.md.
"""Source geometry of the Leksell Gamma Knife Perfexion (also Icon and Esprit, which share its radiation unit).

192 Co-60 sources sit in 8 sectors of 24, the sectors 45 degrees apart about the z axis.  Inside a sector the
sources lie on 5 rings.  A sector selects its collimator (4, 8 or 16 mm) by sliding along z, or blocks its beams.

Sources: latitude (phi, from the plane through the focus) and azimuth (theta) of every source, per collimator,
from Table I of Cho Y-B et al., Med Phys 2010;37:1325, doi:10.1118/1.3327458.  The azimuth runs the opposite way
round the z axis from the Leksell frame used here, so it enters with a minus sign.

Source-to-focus distance per ring and collimator: the scaling distances of the TPS's beam model, Table 1 of Hur BI
et al., J Korean Neurosurg Soc 2021;64(1):13-22, doi:10.3340/jkns.2020.0186 (384-443 mm; the sources lie 374-433 mm
from the focus, Lindquist & Paddick, Neurosurgery 2007;61 Suppl:130).  They place the sources and scale the distance
from the beam axis to the focal plane.  The inverse square takes the beam model's source-to-focus distance of the same
table (405-545 mm, beyond the physical 374-433 mm: a virtual source; eq. 4 of Hur et al.).

Ring output factors: Table 1 of Yuan J et al., JACMP 2016;17(4):190, doi:10.1120/jacmp.v17i4.6196.

Attenuation, as in TMR 10 (Chagas Saraiva et al., PLoS ONE 2020;15:e0225638, eq. 8, after Elekta's 2011 description):
mu0 = 0.00633 /mm on the depth along the ray, and the beam's own coefficient mu_i (Hur et al. 2021, Table 1) on the
point's distance from the focus along the beam axis.
"""
import functools

import numpy as np

MU_WATER = 0.00633                 # 1/mm, mu0 of TMR 10
CALIBRATION_DEPTH = 80.0           # mm, radius of the calibration phantom (the 80 mm water sphere of the output factors)
PHANTOM_RADIUS_MM = CALIBRATION_DEPTH
SECTORS = 8
SECTOR_STEP_DEG = 45.0
# The machine's sector numbers in the order the sources are laid out (slot k at azimuth k x 45 deg about z, from Leksell +x
# towards +y): sector 1 along +y (anterior), 3 along +x (the patient's left), 5 along -y (posterior), 7 along -x (the
# patient's right), numbered clockwise seen from the patient's feet, as in the TPS's dose.
SECTOR_ORDER = (3, 2, 1, 8, 7, 6, 5, 4)
COLLIMATORS = (4, 8, 16)

# Cho et al. 2010, Table I: source id -> (phi, theta) in degrees at the 4, 8 and 16 mm positions
CHO_TABLE_I = {
    1: (7.250, 21.700, 11.570, 22.097, 3.000, 21.317),
    2: (7.250, 14.000, 11.570, 14.260, 3.000, 13.749),
    3: (7.250, 6.600, 11.570, 6.724, 3.000, 6.481),
    4: (7.250, 0.000, 11.570, 0.000, 3.000, 0.000),
    5: (7.250, -6.600, 11.570, -6.724, 3.000, -6.481),
    6: (7.250, -13.200, 11.570, -13.445, 3.000, -12.964),
    7: (17.000, 17.300, 21.310, 17.634, 12.650, 16.978),
    8: (17.000, 3.500, 21.310, 3.569, 12.650, 3.434),
    9: (17.000, -3.500, 21.310, -3.569, 12.650, -3.434),
    10: (17.000, -10.100, 21.310, -10.297, 12.650, -9.910),
    11: (23.600, 20.400, 27.770, 20.802, 19.320, 20.013),
    12: (23.600, 6.800, 27.770, 6.937, 19.320, 6.669),
    13: (23.600, 0.000, 27.770, 0.000, 19.320, 0.000),
    14: (23.600, -6.800, 27.770, -6.937, 19.320, -6.669),
    15: (23.600, -13.600, 27.770, -13.872, 19.320, -13.339),
    16: (32.980, 15.800, 36.780, 16.128, 29.000, 15.485),
    17: (32.980, 3.500, 36.780, 3.574, 29.000, 3.429),
    18: (32.980, -3.500, 36.780, -3.574, 29.000, -3.429),
    19: (32.980, -10.500, 36.780, -10.720, 29.000, -10.289),
    20: (39.000, 19.400, 42.470, 19.813, 35.320, 19.003),
    21: (39.000, 7.000, 42.470, 7.152, 35.320, 6.855),
    22: (39.000, 0.000, 42.470, 0.000, 35.320, 0.000),
    23: (39.000, -7.000, 42.470, -7.152, 35.320, -6.855),
    24: (39.000, -14.000, 42.470, -14.301, 35.320, -13.711),
}
RING_OF_SOURCE = {i: ring for ring, ids in {1: range(1, 7), 2: range(7, 11), 3: range(11, 16),
                                             4: range(16, 20), 5: range(20, 25)}.items() for i in ids}
SOURCES_PER_RING = {1: 6, 2: 4, 3: 5, 4: 4, 5: 5}

# Yuan et al. 2016, Table 1: ring -> collimator -> output factor (ring 2 at 16 mm = 1)
RING_OUTPUT_FACTOR = {
    1: {4: 0.812, 8: 0.934, 16: 0.961},
    2: {4: 0.823, 8: 0.919, 16: 1.000},
    3: {4: 0.795, 8: 0.874, 16: 0.981},
    4: {4: 0.726, 8: 0.782, 16: 0.914},
    5: {4: 0.664, 8: 0.708, 16: 0.847},
}


def sourceAngles(collimator):
    """(phi, theta) in radians of the 24 sources of a sector at one collimator position."""
    k = {4: 0, 8: 2, 16: 4}[collimator]
    phi = np.radians([CHO_TABLE_I[i][k] for i in range(1, 25)])
    theta = np.radians([CHO_TABLE_I[i][k + 1] for i in range(1, 25)])
    return phi, theta


# Hur et al. 2021, Table 1: ring -> collimator -> scaling distance (mm)
RING_DISTANCE = {
    1: {4: 387.0, 8: 384.0, 16: 391.0},
    2: {4: 390.0, 8: 392.0, 16: 389.0},
    3: {4: 397.0, 8: 404.0, 16: 393.0},
    4: {4: 408.0, 8: 418.0, 16: 399.0},
    5: {4: 430.0, 8: 443.0, 16: 419.0},
}


# Hur et al. 2021, Table 1: ring -> collimator -> source-to-focus distance of the beam model (mm), for the inverse square
VIRTUAL_DISTANCE = {
    1: {4: 482.0, 8: 405.0, 16: 467.0},
    2: {4: 474.0, 8: 411.0, 16: 449.0},
    3: {4: 489.0, 8: 424.0, 16: 453.0},
    4: {4: 521.0, 8: 459.0, 16: 485.0},
    5: {4: 545.0, 8: 475.0, 16: 518.0},
}

# Hur et al. 2021, Table 1: ring -> collimator -> the beam's attenuation coefficient mu_i (1/mm), on the axial distance
BEAM_MU = {
    1: {4: 0.00685, 8: 0.00652, 16: 0.00695},
    2: {4: 0.00682, 8: 0.00656, 16: 0.00688},
    3: {4: 0.00688, 8: 0.00658, 16: 0.00689},
    4: {4: 0.00693, 8: 0.00666, 16: 0.00701},
    5: {4: 0.00689, 8: 0.00658, 16: 0.00707},
}


@functools.lru_cache(maxsize=None)
def sources(collimator):
    """All 192 sources with every sector at one collimator, in the Leksell frame (cone towards -z, the vertex).

    Returns arrays of length 192: 'direction' (unit vector focus -> source), 'distance' (mm), 'virtualDistance' (mm, of
    the inverse square), 'mu' (1/mm, the beam's coefficient on the axial distance), 'ring', 'sector' (the machine's
    sector number, 1-8; SECTOR_ORDER) and
    'outputFactor' (read-only: computed once per collimator)."""
    phi, theta = sourceAngles(collimator)
    theta = -theta
    distance = RING_DISTANCE
    rows = []
    for k in range(SECTORS):
        start = np.radians(k * SECTOR_STEP_DEG)
        for i in range(24):
            ring = RING_OF_SOURCE[i + 1]
            a = theta[i] + start
            rows.append(([np.cos(phi[i]) * np.cos(a), np.cos(phi[i]) * np.sin(a), -np.sin(phi[i])],
                         distance[ring][collimator], VIRTUAL_DISTANCE[ring][collimator], BEAM_MU[ring][collimator], ring,
                         SECTOR_ORDER[k], RING_OUTPUT_FACTOR[ring][collimator]))
    direction, dist, virtual, mu, ring, sector, of = zip(*rows)
    out = dict(direction=np.array(direction), distance=np.array(dist), virtualDistance=np.array(virtual), mu=np.array(mu),
               ring=np.array(ring), sector=np.array(sector), outputFactor=np.array(of))
    for v in out.values():
        v.setflags(write=False)                      # computed once (lru_cache) and shared: read only
    return out


def outputFactorSum(collimator=16):
    """Sum of the ring output factors over all 192 sources at a collimator (16 mm: the denominator of the per-source
    dose rate)."""
    return sum(SECTORS * SOURCES_PER_RING[ring] * RING_OUTPUT_FACTOR[ring][collimator] for ring in range(1, 6))


def shotOutputFactor(collimator):
    """The output factor of a shot of all eight sectors at a collimator, relative to 16 mm, that the ring output
    factors give (the dose at the focus of the 80 mm water sphere, P(0) = 1)."""
    return outputFactorSum(collimator) / outputFactorSum(16)
