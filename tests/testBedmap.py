# Copyright (C) 2026 Alperen Sözer
# SPDX-License-Identifier: AGPL-3.0-or-later
# Free software under the GNU Affero General Public License, version 3 or later (LICENSE); commercial licence: COMMERCIAL.md.
"""Checks that need no patient data.

    python -m unittest discover tests        (from the repository folder)

Skipped when the computer lacks them: the BEDROCK conformance test (BEDROCK), the WebGPU engine tests (a GPU wgpu
can use; the comparison of PKS on WebGPU with PKS on CuPy also needs an NVIDIA GPU with CuPy), the mutual-information registration test (SimpleITK) and the window tests (tkinter); set
BEDMAP_REQUIRE_ALL=1 to fail instead.
"""
import importlib.util
import json
import os
import re
import sys
import tempfile
import unittest

import numpy as np

REQUIRE_ALL = os.environ.get('BEDMAP_REQUIRE_ALL') == '1'      # a missing GPU, BEDROCK, SimpleITK or tkinter fails, not skips


def missing(test, what):
    if REQUIRE_ALL:
        test.fail(what)
    test.skipTest(what)


def noCupy(test):
    """The CuPy comparisons: missing (a failure with BEDMAP_REQUIRE_ALL) where an NVIDIA card is there to run CuPy,
    a plain skip on a computer without one (CuPy cannot run there)."""
    import shutil
    if shutil.which('nvidia-smi'):
        missing(test, 'no CuPy on this computer with an NVIDIA card: nothing to compare the WebGPU engine with')
    test.skipTest('no NVIDIA card: CuPy cannot run here, nothing to compare the WebGPU engine with')


def guiModule(test):
    """bedmap.gui, or a skip on a Python without tkinter."""
    if importlib.util.find_spec('tkinter') is None:
        missing(test, 'tkinter not installed')
    from bedmap import gui
    return gui


sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..'))
from bedmap.files import writeJson  # noqa: E402
from bedmap import bed, compare, coreg, delivery, dicomrt, dose, geometry, inventory, lgp, metrics, output, profiles, agreement, report, sessions, skull   # noqa: E402


class Geometry(unittest.TestCase):
    def testSourceCount(self):
        for c in geometry.COLLIMATORS:
            src = geometry.sources(c)
            self.assertEqual(len(src['direction']), 192)
            self.assertTrue(np.allclose(np.linalg.norm(src['direction'], axis=1), 1.0))
            self.assertEqual(sorted(set(src['sector'])), list(range(1, 9)))

    def testSectorPlacement(self):
        # sector 1 along Leksell +y (anterior), 3 along +x (the patient's left), 5 along -y, 7 along -x
        src = geometry.sources(8)
        for s, axis in ((1, (0, 1)), (3, (1, 0)), (5, (0, -1)), (7, (-1, 0))):
            m = src['direction'][src['sector'] == s, :2].mean(axis=0)
            self.assertGreater(float(np.dot(m / np.linalg.norm(m), axis)), 0.99)


SYNTHETIC_FIT = os.path.join(os.path.dirname(os.path.abspath(__file__)), 'data', 'syntheticFit.json')   # the analytic
# form (tools/fitProfile.py on examples/synthetic, as examples/README.md runs it)


def withShares(arrays):
    """Region arrays of a test with the shares a run writes (w<i>: each coarse cell's share, here whole)."""
    out = dict(arrays)
    for k in [k for k in arrays if k.startswith('c')]:
        out.setdefault('w' + k[1:], np.ones(len(arrays[k]), np.float32))
    return out


class Profiles(unittest.TestCase):
    def testShippedProfiles(self):
        names = profiles.available()
        self.assertEqual(sorted(names), sorted(['physicsTmr10', 'physicsTps', 'pksTmr10', 'microDiamondDerived', 'filmDerived']))
        for name in ('physicsTmr10', 'physicsTps', 'microDiamondDerived', 'filmDerived', SYNTHETIC_FIT):
            p = profiles.load(name)
            with open(p.path, encoding='utf-8') as f:
                scale = profiles.shotScale(json.load(f))           # 1 but for measured shot output factors
            for c in profiles.COLLIMATORS:
                v = p[c](np.array([0.0, c / 2.0, 60.0]))
                self.assertAlmostEqual(float(v[0]), scale[c], places=6)
                self.assertTrue(v[0] > v[1] > v[2] >= 0.0)

    def testShotOutputFactors(self):
        """A profile with measured shot output factors gives them for the shot of all eight sectors at the focus of the
        80 mm water sphere (relative to 16 mm); one without gives those of the ring output factors."""
        sphere, C = skull.SphereCylinder(80.0, lowestRingDeg=90.0), skull.FRAME_CENTRE
        for name, want in (('microDiamondDerived', {4: 0.829, 8: 0.897}), ('filmDerived', {4: 0.830, 8: 0.9225}),
                           ('physicsTmr10', {c: geometry.shotOutputFactor(c) for c in (4, 8)})):
            p = profiles.load(name)
            focus = {c: float(np.asarray(dose.shotDose(C[None, :], C, [c] * 8, 1.0, sphere, p), float).sum()) for c in (4, 8, 16)}
            for c in (4, 8):
                self.assertAlmostEqual(focus[c] / focus[16], want[c], places=6, msg=f'{name} {c} mm')
        self.assertAlmostEqual(geometry.shotOutputFactor(4), 0.8139, places=4)
        self.assertAlmostEqual(geometry.shotOutputFactor(8), 0.9005, places=4)

    def testTpsFormRidesOnItsProfile(self):
        """physicsTps is physicsTmr10 without its size table (tps.ridesOn): computed in physicsTmr10's pass, with the
        tables kept beside the files read back (profiles.readFile); not on another profile."""
        from bedmap import tps
        self.assertTrue(tps.ridesOn(profiles.load('physicsTps'), profiles.load('physicsTmr10')))
        self.assertFalse(tps.ridesOn(profiles.load('physicsTps'), profiles.load('microDiamondDerived')))

    def testDigestCoversWhatTheEngineTakes(self):
        """The digest changes with the shot output factors and the TPS form, not with a description, nor with the
        table of the PKS engine (which does not read it), nor with where the tables are kept (profiles.readFile)."""
        with tempfile.TemporaryDirectory() as tmp:
            def digestOf(name, change):
                d = profiles.readFile(profiles.load(name).path)          # its tables back in place, written whole
                change(d)
                path = os.path.join(tmp, f'{name}.json')
                with open(path, 'w', encoding='utf-8') as f:
                    json.dump(d, f)
                return profiles.digest(path)
            same = lambda d: None  # noqa: E731
            base = digestOf('microDiamondDerived', same)
            self.assertEqual(base, profiles.digest(profiles.load('microDiamondDerived').path))   # tables beside it or in it
            self.assertEqual(base, digestOf('microDiamondDerived', lambda d: d.update(description='other')))
            self.assertNotEqual(base, digestOf('microDiamondDerived', lambda d: d['shotOutputFactors'].update({'4': 0.83})))
            tps = digestOf('physicsTps', same)
            self.assertNotEqual(tps, digestOf('physicsTps', lambda d: d['tps'].update(coarseMm=2.0)))
            pk = digestOf('pksTmr10', same)
            self.assertEqual(pk, digestOf('pksTmr10', lambda d: d['table'].update({'4': [0.0] * len(d['table']['4'])})))

    def testProfileIsTheFunction(self):
        # between any knots, not only on them: the fine table follows the function (form x correction, scatter tail).
        # Linear interpolation on 0.005 mm knots is off by at most h^2 / 8 |P''| (the slope's steps are knots of their
        # own); on the steepest edge, 8 mm, P'' near 1.6 /mm^2 gives 5e-6, a relative dose error near 1e-5
        r = np.random.default_rng(0).uniform(0, 119, 20000)
        p = profiles.load(SYNTHETIC_FIT)                                 # the analytic form
        for c in profiles.COLLIMATORS:
            self.assertLess(float(np.max(np.abs(p[c](r) - p[c].value(r)))), 1e-5)
        for name in ('microDiamondDerived', 'filmDerived'):           # table profiles with the depth table
            p = profiles.load(name)
            for c in profiles.COLLIMATORS:
                self.assertIsNotNone(p[c].depth)
                self.assertTrue(np.allclose(p[c](r, np.zeros_like(r)), p[c](r), rtol=1e-12, atol=0))

    def testScatterTailIsTheWaterTail(self):
        # beyond 20 mm a profile of the analytic form is its own value at 20 mm times the beam's scatter in water
        # (tools/scatterTail.json), whatever the curves it was fitted to
        with open(os.path.join(os.path.dirname(profiles.PROFILE_DIR), 'tools', 'scatterTail.json'), encoding='utf-8') as f:
            tail = json.load(f)
        r = np.array([25.0, 40.0, 60.0, 75.0, 100.0])
        p = profiles.load(SYNTHETIC_FIT)
        for c in profiles.COLLIMATORS:
            t = tail[str(c)]
            R = float(tail['fromMm'])
            want = float(p[c].value(np.array([R]))[0]) * profiles.tailShape(r, np.array(t['knotsMm']), np.array(t['shape']), t['beyondMm'])
            np.testing.assert_allclose(p[c].value(r), want, rtol=1e-12)


class Dose(unittest.TestCase):
    def testFocusRateOfAllOpen16(self):
        # all 192 sources open on 16 mm in the 80 mm calibration sphere, at its centre: the calibration dose rate
        phantom = skull.SphereCylinder(80.0, lowestRingDeg=90.0)
        rate = dose.focusDoseRate(skull.FRAME_CENTRE, [16] * 8, 3.0, phantom, profiles.load('physicsTmr10'))
        self.assertAlmostEqual(rate, 3.0, delta=3.0 * 1e-6)

    def testAxialAttenuation(self):
        # along one beam's axis in the 80 mm sphere: the inverse square about the virtual source, and the attenuation
        # mu0 on the depth and the beam's own mu_i on the distance from the focus (1 at the focus)
        phantom = skull.SphereCylinder(80.0, lowestRingDeg=90.0)
        src = geometry.sources(8)
        u = src['direction'][0]; vsd = src['virtualDistance'][0]; mu = src['mu'][0]
        z = np.array([-40.0, 0.0, 40.0])                                  # from the focus, away from the source positive
        pts = skull.FRAME_CENTRE - z[:, None] * u[None, :]
        w = next(dose.beams(pts, skull.FRAME_CENTRE, [8] * 8, 1.0, phantom))[0]
        isl = (vsd / (vsd + z)) ** 2
        att = np.exp(-geometry.MU_WATER * ((80.0 + z) - 80.0) - (mu - geometry.MU_WATER) * z)
        np.testing.assert_allclose(w / w[1], isl * att, rtol=1e-12)
        self.assertGreater(mu, geometry.MU_WATER)

    def testCollimatorOrder(self):
        phantom = skull.SphereCylinder(80.0, lowestRingDeg=90.0)
        p = profiles.load('physicsTmr10')
        r = [dose.focusDoseRate(skull.FRAME_CENTRE, [c] * 8, 1.0, phantom, p) for c in geometry.COLLIMATORS]
        self.assertTrue(r[0] < r[1] < r[2])


def bumpHead():
    """A sphere of 80 mm with a 'nose' (100 mm over a 10 x 10 degree patch): rays that pass the nose enter early."""
    theta, phi = np.linspace(0, 180, 181), -180 + np.arange(360.0)
    r = np.full((181, 360), 80.0)
    r[80:91, 180:191] = 100.0
    return skull.RadialSurface(theta, phi, r, skull.FRAME_CENTRE.copy())


def denseEntry(surf, S, dirs, samples=64, iterations=24):
    """Every sample of every ray at once: the reference the block scan is held to."""
    C = surf.centre
    lo0, hi0 = surf._bracket(S)
    ts = np.linspace(lo0, hi0, samples)
    P = S + ts[:, None, None] * dirs[None, :, :]
    d = (P - C).reshape(-1, 3); rho = np.sqrt((d * d).sum(axis=1))
    inside = (rho - surf.radius(d / np.maximum(rho, 1e-9)[:, None])).reshape(samples, len(dirs)) < 0
    first = np.argmax(inside, axis=0)
    hit = inside.any(axis=0) & (first > 0)
    return surf._bisect(S, dirs, ts[np.maximum(first - 1, 0)], ts[first], hit, iterations)


class CpuEntry(unittest.TestCase):
    """The CPU entry distance: the block scan gives the dense search's numbers, the 1 mm grid follows each ray's own
    entry away from a surface step; a shot split by sector gives the same bits as in one piece."""

    def setUp(self):
        self.surf = bumpHead()
        self.S = skull.FRAME_CENTRE + np.array([400.0, 30.0, -20.0])
        rng = np.random.default_rng(5)
        self.pts = skull.FRAME_CENTRE + rng.uniform(-75, 75, (40000, 3))
        self.pts = self.pts[np.asarray(self.surf.inside(self.pts), bool)]

    def exact(self, pts):
        w = pts - self.S; t = np.linalg.norm(w, axis=1)
        e = denseEntry(self.surf, self.S, w / t[:, None])
        return np.where(np.isnan(e) | (e > t), t, e), t

    def testScanIsDenseSearch(self):
        w = self.pts - self.S
        d = w / np.linalg.norm(w, axis=1)[:, None]
        self.assertTrue(np.array_equal(self.surf._entryCpu(self.S, d), denseEntry(self.surf, self.S, d), equal_nan=True))

    def testGridAgainstOwnRays(self):
        """The 1 mm grid reproduces each point's own ray: to 0.01 mm in the median, and behind the nose's step too, where
        the four nodes around a point disagree and its own ray is solved (skull.ENTRY_MAX_CHANGE_MM)."""
        ex, t = self.exact(self.pts)
        inside = ex < t - 1e-6
        grid = self.surf.entryDistance(self.S, self.pts)
        err = abs(grid - ex)[inside]
        self.assertLess(np.median(err), 0.01)
        self.assertLess(err.max(), 0.2)

    def testSectorPathEqualsPiecePath(self):
        """A shot split by sector (planrun.bySector) gives the bits of one piece (planrun._cpuChunk, dose.shotDose), in
        the head and in the outer 3 mm where the skin table of a profile with the build-up applies, in the reference and
        the fast mode."""
        from bedmap import planrun
        p = profiles.load('physicsTmr10')
        self.assertTrue(p.buildup)
        inner = skull.FRAME_CENTRE + np.stack(np.meshgrid(*[np.arange(-6.0, 7.0, 2.0)] * 3, indexing='ij'), -1).reshape(-1, 3)
        u = np.random.default_rng(7).normal(size=(60, 3)); u /= np.linalg.norm(u, axis=1)[:, None]
        u = u[u[:, 2] < 0.3]                                         # the vault and the sides, above the flat bottom
        depth = np.tile([0.1, 0.5, 1.0, 2.0, 3.0], len(u))
        U = np.repeat(u, 5, axis=0)
        skin = np.asarray(self.surf.centre, float) + U * (self.surf.radius(U) - depth)[:, None]
        pts = np.vstack([inner, skin])
        self.assertLess(np.abs(dose.skinDepth(self.surf, skin) - depth).max(), 1e-6)
        plan = dict(calibrationGyPerMin=3.0, calibrationDate='2020-01-01', treatmentDate='2020-01-01',
                    shots=[dict(isoLeksell=list(skull.FRAME_CENTRE), sectors=[16, 8, 4, 0, 16, 8, 4, 16], minutes=2.0)])
        for fast in (False, True):
            piece = planrun._cpuChunk((pts, skull.FRAME_CENTRE, plan['shots'][0]['sectors'], 3.0, self.surf, (p.path, True), 90.0, fast))
            q = piece * 2.0
            one = (q[0] + q[1]) + q[2]
            self.assertTrue(np.array_equal(planrun.shotDoses(plan, pts, p, self.surf, False, workers=1, fast=fast)[0], one), fast)
            bySector = planrun.shotDoses(plan, pts, p, self.surf, False, workers=3, fast=fast)[0]
            self.assertTrue(np.array_equal(bySector, one), f'fast={fast}: largest ratio '
                            f'{np.max(bySector[one > 0] / one[one > 0]):.4f}')


    def testFormsOnTheCpu(self):
        """physicsTps riding on physicsTmr10's pass on the CPU (shotDoses with tpsInside): the profile's own doses and
        physicsTps's (its tables inside, P(r) alone outside) the bits each run alone gives on the same points: in one
        piece a shot in the reference mode, split by sector in the fast mode."""
        from bedmap import planrun, tps
        host, rider = profiles.load('physicsTmr10'), profiles.load('physicsTps')
        self.assertTrue(tps.ridesOn(rider, host))
        pts = self.pts[::200]
        inside = np.linalg.norm(pts - skull.FRAME_CENTRE, axis=1) < 30.0
        plan = dict(calibrationGyPerMin=3.0, calibrationDate='2020-01-01', treatmentDate='2020-01-01',
                    shots=[dict(isoLeksell=list(skull.FRAME_CENTRE), sectors=[16, 8, 4, 0, 16, 8, 4, 16], minutes=2.0),
                           dict(isoLeksell=list(skull.FRAME_CENTRE + 5.0), sectors=[4] * 8, minutes=1.0)])
        for fast, workers in ((False, 1), (True, 5)):                 # one piece a shot; split by sector
            out, along = planrun.shotDoses(plan, pts, host, self.surf, False, workers=workers, fast=fast, tpsInside=inside)
            self.assertTrue(np.array_equal(out, planrun.shotDoses(plan, pts, host, self.surf, False, workers=workers, fast=fast)))
            full = planrun.shotDoses(plan, pts, rider, self.surf, False, workers=workers, fast=fast)
            outer = planrun.shotDoses(plan, pts, tps.outerProfile(rider), self.surf, False, workers=workers, fast=fast)
            self.assertTrue(np.array_equal(along[:, inside], full[:, inside]), (fast, workers))
            self.assertTrue(np.array_equal(along[:, ~inside], outer[:, ~inside]), (fast, workers))
            own = planrun.shotDoses(plan, pts, rider, self.surf, False, workers=workers, fast=fast, tpsInside=inside)[1]
            self.assertTrue(np.array_equal(own, along), (fast, workers))


class ExtraStructures(unittest.TestCase):
    """Structures added after the plan: an STL sphere, a label volume (.mgz), contours drawn on two slices."""

    def testStlSphere(self):
        from bedmap import extra
        th, ph = np.meshgrid(np.linspace(0, np.pi, 41), np.linspace(0, 2 * np.pi, 81), indexing='ij')
        V = np.stack([np.sin(th) * np.cos(ph), np.sin(th) * np.sin(ph), np.cos(th)], -1) * 10.0
        tri = np.array([t for i in range(40) for j in range(80)
                        for t in ((V[i, j], V[i + 1, j], V[i + 1, j + 1]), (V[i, j], V[i + 1, j + 1], V[i, j + 1]))])
        planes = extra.meshPlanes(tri)
        m = extra.PlaneMask(planes, extra.PLANE_MM, np.eye(4))
        self.assertAlmostEqual(m.volumeMm3 / (4 / 3 * np.pi * 1000), 1.0, delta=0.02)
        self.assertTrue(m.inside(np.array([[0.0, 0.0, 0.0], [0.0, 0.0, 9.0]])).all())
        self.assertFalse(m.inside(np.array([[0.0, 0.0, 10.6], [8.0, 8.0, 0.0]])).any())

    def testMgzLabels(self):
        import gzip
        import struct
        import tempfile
        from bedmap import extra
        lab = np.zeros((20, 20, 20), np.uint8); lab[5:8, 10:12, 2:3] = 17
        hdr = struct.pack('>7i', 1, 20, 20, 20, 1, 0, 1) + struct.pack('>h', 1) + struct.pack('>3f', 1, 1, 1)
        hdr += struct.pack('>9f', -1, 0, 0, 0, 0, -1, 0, 1, 0) + struct.pack('>3f', 0, 0, 0)
        with tempfile.TemporaryDirectory() as d:
            p = os.path.join(d, 'aseg.mgz')
            with gzip.open(p, 'wb') as f:
                f.write(hdr + b'\0' * (284 - len(hdr)) + lab.tobytes(order='F'))
            labels, v2p = extra.readLabels(p)
            self.assertEqual(extra.labelsIn(p), [(17, 'Left-Hippocampus', 6)])
        self.assertTrue((labels == lab).all())
        # FreeSurfer's LIA axes: voxel (i, j, k) -> RAS (-i, k, -j) about the centre; LPS negates x and y
        ras = np.array([-(6 - 10), (2 - 10), -(11 - 10)])
        self.assertTrue(np.allclose(v2p @ [6, 11, 2, 1], [-ras[0], -ras[1], ras[2], 1]))
        m = extra.LabelMask(labels == 17, v2p, np.eye(4))
        self.assertTrue(m.inside((v2p @ [6, 11, 2, 1])[None, :3]).all())
        self.assertEqual(m.volumeMm3, 6.0)

    def testDrawnBetweenSlices(self):
        import tempfile
        from bedmap import extra
        geo = dict(mode='leksell', shape=[20, 20, 20], leksellOrigin=[90.0, 90.0, 90.0], spacing=1.0, leksellToDicom=None)
        sq = [[5, 5], [10, 5], [10, 10], [5, 10]]
        with tempfile.TemporaryDirectory() as d:
            name = extra.saveDrawn(d, 'P-1:a', 'box', geo, 2, {4: [sq], 8: [sq]})
            m = extra.masks(d, 'P-1:a')[name]
            self.assertEqual(extra.listed(d, 'P-1:a')[0]['key'], 'extra:box')
        idx = extra.gridInside(m, geo)
        k = np.unravel_index(idx, (20, 20, 20))[2]
        self.assertEqual(sorted(set(k.tolist())), [4, 5, 6, 7, 8])            # the slices between are filled
        self.assertEqual(len(idx), 6 * 6 * 5)

    def testMovedFolderKeepsArchiveValues(self):
        import tempfile
        with tempfile.TemporaryDirectory() as d:
            run = os.path.join(d, 'plans', 'P-1_a__physicsTmr10'); os.makedirs(run)
            res = dict(plan='P-1:a', pseudonym='P-1', key='a', profile='physicsTmr10', treatmentDayGyPerMin=2.0,
                       archivePlan=dict(calibrationGyPerMin=3.0, outputFactor4=0.8, outputFactor8=0.9,
                                        shots=[dict(minutes=2.0, minutesAtCalibration=1.0, collimator=[8] * 8, blocked=[0] * 8)]))
            writeJson(res, os.path.join(run, 'summary.json'))
            r = output.runs(d)[0]
            self.assertAlmostEqual(output.value(r, 'CDR'), 3.0)                  # as the archive holds it
            self.assertAlmostEqual(output.value(r, 'TDR8'), 1.35)                 # decayed as the TPS does, x OF8
            self.assertEqual(output.value(r, 'nSect8'), 8)
            res['archivePlan'].update(nFractions=3, shots=[dict(minutes=2.0, minutesAtCalibration=3.0, collimator=[8] * 8,
                                                                blocked=[0] * 8)])   # times at calibration: the course
            writeJson(res, os.path.join(run, 'summary.json'))
            self.assertAlmostEqual(output.value(output.runs(d)[0], 'TDR16'), 1.5)


class WithoutGpu(unittest.TestCase):
    """What the GPU classes hold that needs no GPU."""

    def testOneFractionOfACourseTakesItsShareOfTheRx(self):
        """A fraction in an archive of its own (its siblings the other fractions): the archive's prescription is the
        course's, so the run's targets take Rx / n (the indices, the prescription surface and structures.csv)."""
        from unittest import mock
        from bedmap import planrun, sessions
        plan = dict(nFractions=3, targets=[dict(name='A:target', prescriptionGy=27.0, prescriptionIsodose=56.0), dict(name='B')])
        res = dict(flags=[])
        with mock.patch.object(sessions, 'fractionSiblings', return_value=['P-1:f2', 'P-1:f3']):
            planrun.fractionOf({}, 'out', {}, plan, None, None, res, log=lambda *a: None)
        self.assertEqual(plan['targets'][0]['prescriptionGy'], 9.0)
        self.assertEqual(plan['targets'][0]['prescriptionIsodose'], 56.0)
        self.assertNotIn('prescriptionGy', plan['targets'][1])
        self.assertEqual(res['fractionOf']['archive'], 3)
        alone = dict(nFractions=3, targets=[dict(name='A:target', prescriptionGy=27.0)])
        with mock.patch.object(sessions, 'fractionSiblings', return_value=[]):
            planrun.fractionOf({}, 'out', {}, alone, None, None, dict(flags=[]), log=lambda *a: None)
        self.assertEqual(alone['targets'][0]['prescriptionGy'], 27.0)          # the course in one archive: the whole Rx

    def testConfirmedRodsKeepIdentity(self):
        """An inventory built again over a confirmed rod fit: the plan rebuilt with the fit's rotation keeps the
        inventory's identity and key (a second Build inventory in the same output folder)."""
        from unittest import mock
        from bedmap import frameRods, inventory
        store = mock.Mock(); store.fitFor.return_value = ('fit', 'confirmed')
        plan = dict(key='Plan1#2', identity='abc', rtplanPath='x', sectorsTable='t', patientId='p',
                    rodSeries=dict(uid='u', files=[]))
        with mock.patch.object(frameRods, 'Store', return_value=store), \
                mock.patch.object(frameRods, 'leksellRotation', return_value=np.eye(3)), \
                mock.patch.object(inventory.dicomplan, 'buildPlan', return_value=dict(key='Plan1', source='dicom')):
            got = inventory.withRods(plan, 'P-1:Plan1', 'out', {}, log=lambda *a: None)
        self.assertEqual((got['identity'], got['key'], got['rodState']), ('abc', 'Plan1#2', 'confirmed'))

    def testPksHeadPastTheBeamGrids(self):
        """A head reaching past PKS's beam grids: allowed, its volume there noted, when every beam enters within them;
        a beam entering farther: an error."""
        from types import SimpleNamespace
        from bedmap import pks
        iso = np.asarray(skull.FRAME_CENTRE, float)
        lim = min(pks.PSI_RADIUS, pks.COARSE_HALF) - 2.0
        z = iso[2] + np.arange(0.0, 260.0, 2.0)                          # a long neck below the focus (caudal +z)
        matter = np.column_stack([np.full_like(z, iso[0]), np.full_like(z, iso[1]), z])
        for enterMm, ok in ((100.0, True), (lim + 5.0, False)):
            head = SimpleNamespace(entryDistance=lambda s, p, e=enterMm: np.array([np.linalg.norm(p[0] - s) - e]))
            dens = SimpleNamespace(head=head, matter=matter, step=1.0, reach=lambda c: float(np.linalg.norm(matter - c, axis=1).max()))
            pks.BEYOND.clear()
            if ok:
                pks.beyondGrids(dens, iso, [4] * 8, 90.0, None, lim)
                self.assertIn('every beam enters within 100 mm', pks.beyondNote(3))
                self.assertAlmostEqual(list(pks.BEYOND.values())[0]['cm3'], 8e-3 * int((z - iso[2] > lim).sum()))
            else:
                with self.assertRaisesRegex(ValueError, 'a beam enters the head'):
                    pks.beyondGrids(dens, iso, [4] * 8, 90.0, None, lim)
        pks.BEYOND.clear()

    def testBuildupProfiles(self):
        """The build-up below the skin: on in the physical ray profiles, off in the TPS's form (physicsTps)."""
        for name, on in (('physicsTmr10', True), ('microDiamondDerived', True), ('filmDerived', True),
                         ('physicsTps', False)):
            self.assertEqual(profiles.load(name).buildup, on, name)

    def testQcStandardIsTheDefault(self):
        """The DICOM RT agreement's standard dose settings are the run's defaults (one place to change them: both)."""
        from bedmap import planrun
        for k, v in agreement.STANDARD.items():
            self.assertEqual(float(planrun.SETTINGS[k]), v, k)
        self.assertEqual(agreement.stats([0.2, 0.3, float('nan'), 0.4])['nan'], 1)     # counted, not left out unsaid

    def testGammaReadsUncomputedAsUncomputed(self):
        """Step 5 (planrun.doseCheck): the gamma search reads the voxels the engine did not compute as not computed, not
        as a dose of 0.  The RTDOSE 10 Gy everywhere, the engine 13 Gy where it computed: every voxel fails 3 %/1 mm.
        Read as 0, the voxels beside the uncomputed ones would pass (13 Gy to 0 crosses 10 Gy within 0.3 mm)."""
        from bedmap import planrun
        shape = (10, 10, 10)
        reference = np.full(int(np.prod(shape)), 10.0)
        computed = np.zeros(shape, bool); computed[:, :, :5] = True; computed = computed.ravel()
        total = np.where(computed, 13.0, 0.0).astype(np.float32)
        S = dict(gammaCriteria=['3,1'], limitTail=True)
        passes = {}
        for name, mask in (('marked', computed), ('as zeros', None)):
            res = {}
            planrun.doseCheck(total, reference, shape, np.ones(3), 1.0, S, res, lambda *a: None, gpu=False, computed=mask)
            passes[name] = res['check']['gamma']['3%/1mm']['passRate']
        self.assertEqual(passes['marked'], 0.0)
        self.assertGreater(passes['as zeros'], 0.0)              # the false passes the marking removes

    def testDoseAtVolume(self):
        """D98 / D50 / D2 of 100 equal voxels 1..100: 3, 51, 99 (the largest dose at least that share receives)."""
        v, w = np.arange(1, 101.0), np.ones(100)
        self.assertEqual([dicomrt.atLeast(v, w, f) for f in (0.98, 0.5, 0.02)], [3.0, 51.0, 99.0])
        self.assertEqual(dicomrt.weightedStats(v, w)['D98'], 3.0)
        self.assertEqual(output.atLeast(v, w, 0.98), 3.0)

    def testWindowSettingsReachTheRun(self):
        """The window's settings, turned into the run's options (gui.runArguments) and read back by the command line
        (bedmap.runSettings), arrive as they were set, and only as settings the plan run knows."""
        gui = guiModule(self)
        import importlib.util
        from bedmap import guiCommon, planrun
        spec = importlib.util.spec_from_file_location('bedmapCli', os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'bedmap.py'))
        cli = importlib.util.module_from_spec(spec); spec.loader.exec_module(cli)
        met = dict(alphaBeta=10.0, partition=0.98, fastHalfLife=0.19, slowHalfLife=2.16)
        c = dict(guiCommon.DEFAULTS, alphaBeta=3.1, partition=0.9, fastHalfLife=0.2, slowHalfLife=2.0, intervalSeconds=7.0, reach=25.0,
                 couchSpeed=11.0, couchOverheadSeconds=2.0, pauseModel='couch', order='shortest', grid='leksell', tables='use',
                 calibrationGyPerMin='3,4', calibrationDate='2020-01-02', gpu=False, jobs=2, memory='low', cpuMode='fast', gamma=True,
                 gammaCriteria='2,1 3,2', fullTail=True, tailFloorPct=2.0, buildup=True, pksOutputFactors='published', compareOrders=True,
                 sparseMaps=False, dicomPatient='pseudonym', outputName='archive', skipDone=True, tissues=dict(met=met), targetTissue='met',
                 outRtdose=True, outHtml=False, outNrrd=True, outShots='bed', profiles=['physicsTmr10'], bedrockPath='')
        s, names = cli.runSettings(cli.parser().parse_args(gui.runArguments(c, ['P-001:x'], 'OUT', {}, False, 'tr')))
        self.assertEqual(names, ['physicsTmr10'])
        want = dict(alphaBeta=3.1, partition=0.9, fastHalfLife=0.2, slowHalfLife=2.0, intervalSeconds=7.0, reach=25.0, couchSpeed=11.0,
                    couchOverheadSeconds=2.0, pauseModel='couch', order='shortest', grid='leksell', tables='use', calibrationGyPerMin=3.4,
                    calibrationDate='2020-01-02', gpu=False, memory='low', cpuMode='fast', gammaCriteria=['2,1', '3,2'], limitTail=False,
                    tailFloorPct=2.0, buildup=True, pksOutputFactors='published', compareOrders=True, sparseMaps=False,
                    dicomPatient='pseudonym', outputName='archive', skipDone=True, tissues=dict(met=met), targetTissue='met',
                    outputs=['rtdose', 'nrrd', 'shotsBed'], reportLanguage='tr')
        self.assertEqual({k: s.get(k) for k in want}, want)
        self.assertEqual([k for k in s if k not in planrun.SETTINGS], [])

    def testGridIndexToLeksellAgree(self):
        """A run grid's index -> Leksell: the session sums' function (sessions.indexLeksell, also the Slices tab) and the
        extra structures' matrix (extra.gridIndexToLeksell) give the same points, on a DICOM grid and a Leksell grid."""
        from bedmap import extra
        rng = np.random.default_rng(4)
        R = np.linalg.qr(rng.normal(size=(3, 3)))[0]
        L2D = np.eye(4); L2D[:3, :3] = R; L2D[:3, 3] = rng.normal(0, 50, 3)
        idx = rng.uniform(0, 60, (50, 3))
        for geo in (dict(shape=[60, 60, 60], dicomOrigin=list(rng.normal(0, 80, 3)), dicomAxes=(np.diag([0.5, 0.7, 0.9]) @ R).tolist(),
                         leksellToDicom=L2D.tolist()),
                    dict(shape=[60, 60, 60], leksellOrigin=[70.0, 71.0, 72.0], spacing=1.5)):
            A = extra.gridIndexToLeksell(geo)
            np.testing.assert_allclose(sessions.indexLeksell(geo, idx)[0], idx @ A[:3, :3].T + A[:3, 3], atol=1e-9)

    def testFftSizes(self):
        """The WGSL FFT's padded sizes (bedmap/wgpuFft.py): those of scipy, factored into its radices."""
        from scipy.fft import next_fast_len
        from bedmap import wgpuFft
        self.assertTrue(all(wgpuFft.nextFast(n) == next_fast_len(n, real=True) for n in range(1, 1200)))
        self.assertEqual(wgpuFft.factors(600), [25, 24])
        self.assertEqual(wgpuFft.factors(1), [])
        with self.assertRaises(ValueError):
            wgpuFft.factors(2 * 37)


class GpuEngine(unittest.TestCase):
    """The WebGPU engine (skipped without a GPU): against the CPU loop, and one skull after another in one process
    (the cache is keyed by content, so a later skull is never taken for an earlier one that had the same Python id)."""

    def setUp(self):
        from bedmap import wgpuEngine
        if not wgpuEngine.available():
            missing(self, 'no GPU: ' + wgpuEngine.whyNot())
        self.engine = wgpuEngine.engine()
        self.prof = profiles.load('physicsTmr10')

    def head(self, radius):
        th, ph = np.linspace(0, 180, 181), -180 + np.arange(360.0)
        return skull.RadialSurface(th, ph, np.full((181, 360), float(radius)), skull.FRAME_CENTRE.copy())

    def testProfileAfterTheCacheMoved(self):
        """A profile used, then ten skulls (the cache keeps a few and destroys the oldest buffers), then the profile
        again: its tables are made again where the cache let them go, the dose the same bit for bit."""
        pts = skull.FRAME_CENTRE + np.random.default_rng(9).uniform(-30, 30, (500, 3))
        args = (skull.FRAME_CENTRE, [8] * 8, 3.0)
        first = self.engine.shotDose(pts, *args, self.head(80.0), self.prof)
        for r in range(70, 80):
            self.engine.shotDose(pts, *args, self.head(float(r)), self.prof)
        again = self.engine.shotDose(pts, *args, self.head(80.0), self.prof)
        self.assertEqual(first.tobytes(), again.tobytes())

    def testFormsOnePass(self):
        """Forms in one pass (physicsTmr10: whole with its build-up, without its size table and build-up, P(r) alone)
        equal each profile alone, bit for bit: physicsTps inside and outside its cubes from the physicsTmr10 pass."""
        from bedmap import tps
        tmr, tpsP = profiles.load('physicsTmr10'), profiles.load('physicsTps')
        self.assertTrue(tmr.buildup); self.assertFalse(tpsP.buildup)
        pts = skull.FRAME_CENTRE + np.random.default_rng(8).uniform(-60, 60, (6000, 3))
        surf = self.head(82.0)
        sectors = [16, 8, 4, 0, 16, 8, 4, 16]
        f = self.engine.shotDose(pts, skull.FRAME_CENTRE + 5.0, sectors, 3.0, surf, tmr,
                                 forms=(dose.FORM_FULL | dose.FORM_BUILDUP, dose.FORM_NO_SIZE, dose.FORM_FOCAL))
        alone = [self.engine.shotDose(pts, skull.FRAME_CENTRE + 5.0, sectors, 3.0, surf, p)
                 for p in (tmr, tpsP, tps.outerProfile(tpsP))]
        for k in range(3):
            self.assertTrue(np.array_equal(f[k], alone[k]), f'form {k}: max {np.abs(f[k] - alone[k]).max()}')
        self.assertGreater(np.abs(f[0] - f[1]).max(), 0)           # the size table does something here

    def testAgainstCpuAndSkullAfterSkull(self):
        pts = skull.FRAME_CENTRE + np.random.default_rng(6).uniform(-40, 40, (5000, 3))
        sectors = [16, 8, 4, 0, 16, 8, 4, 16]
        doses = []
        for radius in (70.0, 85.0, 70.0):
            surf = self.head(radius)
            doses.append(self.engine.shotDose(pts, skull.FRAME_CENTRE, sectors, 3.0, surf, self.prof).sum(0))
            cpu = dose.shotDose(pts, skull.FRAME_CENTRE, sectors, 3.0, surf, self.prof).sum(0)
            self.assertLess(np.abs(doses[-1] / cpu - 1).max(), 1e-3)
            del surf
        self.assertGreater(np.abs(doses[1] / doses[0] - 1).max(), 0.01)          # another skull, another dose
        self.assertTrue(np.allclose(doses[2], doses[0], rtol=0, atol=0))         # the first skull again, the same bits

    def testBuildupAgainstExactEntry(self):
        """The build-up below the skin (dose.BUILDUP_MM / BUILDUP_F, the shader's table made from them) in the outer 5 mm
        of a sphere, against the dose with the exact (closed-form) entry: the GPU within 1e-3 everywhere; the CPU, its
        entry interpolated between node rays where they agree within skull.ENTRY_MAX_CHANGE_MM (grazing rays: their own),
        within 2 % in the outer 0.25 mm (the curve's steepest part) and 3e-3 below; with the build-up the dose (the skin
        table, dose.SKIN_TABLE, included) is at most the table's largest factor over the dose without it, and markedly
        lower where beams enter (most of a skin point's dose comes from beams entering far away)."""
        C = skull.FRAME_CENTRE.copy()
        surf = self.head(80.0)
        rng = np.random.default_rng(12)
        u = rng.normal(size=(3000, 3)); u /= np.linalg.norm(u, axis=1)[:, None]
        depth = rng.uniform(0.02, 5.0, 3000)
        pts = C + u * (80.0 - depth)[:, None]
        sectors = [16, 8, 4, 0, 16, 8, 4, 16]
        prof = profiles.load('physicsTmr10'); self.assertTrue(prof.buildup)
        gpu = self.engine.shotDose(pts, C, sectors, 3.0, surf, prof).sum(0)
        cpu = dose.shotDose(pts, C, sectors, 3.0, surf, prof).sum(0)

        def exact(head, s, p, fast=False):
            s = np.asarray(s, float); w = np.asarray(p, float) - s; v = w / np.linalg.norm(w, axis=1)[:, None]
            oc = s - C; b = (v * oc).sum(axis=1); c = (oc * oc).sum() - 80.0 ** 2
            return -b - np.sqrt(np.maximum(b * b - c, 0.0))
        orig = dose.entryDistance
        dose.entryDistance = exact
        try:
            ref = dose.shotDose(pts, C, sectors, 3.0, surf, prof).sum(0)
        finally:
            dose.entryDistance = orig
        self.assertLess(np.abs(gpu / ref - 1).max(), 1e-3)
        skin = depth < 0.25
        self.assertLess(np.abs(cpu / ref - 1)[skin].max(), 0.02)
        self.assertLess(np.abs(cpu / ref - 1)[~skin].max(), 3e-3)
        prof.buildup = False
        plain = self.engine.shotDose(pts, C, sectors, 3.0, surf, prof).sum(0)
        self.assertLessEqual((gpu / plain).max(), float(dose.SKIN_TABLE.max()) + 1e-6)
        self.assertLess((gpu / plain)[skin].min(), 0.95)

    def testEntryMaps(self):
        """The entry into the head read from the beams' entry maps against every point on its own ray, on an uneven head
        with a block standing 12 mm proud, at every point of the head up to its surface, and against the CPU loop
        inside it; the maps taken by themselves for many points, every ray solved for few."""
        from bedmap import wgpuEngine
        th, ph = np.linspace(0, 180, 181), -180 + np.arange(360.0)
        T, P = np.meshgrid(np.radians(th), np.radians(ph), indexing='ij')
        r = 85 + 8 * np.cos(T) + 4 * np.sin(2 * P)
        r[(T > 1.2) & (T < 1.6) & (P > 0.3) & (P < 0.8)] += 12.0
        surf = skull.RadialSurface(th, ph, r, skull.FRAME_CENTRE.copy())
        prof = profiles.load(profiles.DEFAULT_PROFILE)
        prof.buildup = False            # the entry geometry alone (the build-up turns 0.01 mm at the skin into ~1 %)
        sectors, iso, gamma = [16, 8, 4, 0, 16, 8, 4, 16], skull.FRAME_CENTRE + np.array([20.0, 15.0, -25.0]), 110.0
        pts = skull.FRAME_CENTRE + np.random.default_rng(8).uniform(-110, 110, (400000, 3))
        pts = pts[surf.inside(pts)]
        ray = self.engine.shotDose(pts, iso, sectors, 3.0, surf, prof, gamma, entryMap=False).sum(0)
        maps = self.engine.shotDose(pts, iso, sectors, 3.0, surf, prof, gamma, entryMap=True).sum(0)
        self.assertFalse(np.array_equal(maps, ray))
        self.assertLess(np.abs(maps / ray - 1).max(), 1e-3)
        self.assertLess(np.median(np.abs(maps / ray - 1)), 5e-5)
        nodes = wgpuEngine.entryMapGrid(pts, *dose.beamList(iso, sectors, 3.0, gamma)[:3])[0]
        self.assertGreater(len(pts), nodes * nodes)
        self.assertTrue(np.array_equal(self.engine.shotDose(pts, iso, sectors, 3.0, surf, prof, gamma).sum(0), maps))
        few = pts[:500]
        self.assertTrue(np.array_equal(self.engine.shotDose(few, iso, sectors, 3.0, surf, prof, gamma).sum(0),
                                       self.engine.shotDose(few, iso, sectors, 3.0, surf, prof, gamma, entryMap=False).sum(0)))
        inner = skull.FRAME_CENTRE + np.random.default_rng(9).uniform(-40, 40, (3000, 3))
        cpu = dose.shotDose(inner, iso, sectors, 3.0, surf, prof, gammaDeg=gamma).sum(0)
        gpu = self.engine.shotDose(inner, iso, sectors, 3.0, surf, prof, gamma, entryMap=True).sum(0)
        self.assertLess(np.abs(gpu / cpu - 1).max(), 1e-3)

    def testCrossSectionAgainstCpu(self):
        """The beam's cross-section (cos1 / cos2 of the default profile) on the GPU against the CPU loop, at a gamma
        angle and in a rotated frame, points about the beams' edges; and it is there: the round profile differs."""
        import copy
        prof = profiles.load(profiles.DEFAULT_PROFILE)
        self.assertIsNotNone(prof[16].aniso)
        round_ = copy.deepcopy(prof)
        for c in (8, 16):
            round_[c].aniso = None
        surf = self.head(75.0)
        iso = skull.FRAME_CENTRE + np.array([6.0, -9.0, 12.0])
        pts = iso + np.random.default_rng(11).uniform(-30, 30, (20000, 3))
        th = np.radians(25.0)
        turn = np.array([[np.cos(th), -np.sin(th), 0.0], [np.sin(th), np.cos(th), 0.0], [0.0, 0.0, 1.0]])
        for sectors, gamma, frame in (([16, 0, 8, 0, 0, 0, 4, 0], 110.0, turn), ([8, 16, 0, 0, 16, 0, 0, 8], 90.0, None)):
            gpu = self.engine.shotDose(pts, iso, sectors, 3.0, surf, prof, gamma, frame).sum(0)
            cpu = dose.shotDose(pts, iso, sectors, 3.0, surf, prof, 1.0, frame, gamma).sum(0)
            self.assertLess(np.abs(gpu / cpu - 1).max(), 1e-3)
            self.assertLess(np.median(np.abs(gpu / cpu - 1)), 2e-5)
            plain = self.engine.shotDose(pts, iso, sectors, 3.0, surf, round_, gamma, frame).sum(0)
            self.assertGreater(np.abs(gpu / plain - 1).max(), 0.02)
            self.assertLess(np.abs(plain / dose.shotDose(pts, iso, sectors, 3.0, surf, round_, 1.0, frame, gamma).sum(0) - 1).max(), 1e-3)

    def testDepthProfileAgainstCpu(self):
        """The default profile's depth table P(r, s) on the GPU against the CPU loop, inside the head."""
        prof = profiles.load(profiles.DEFAULT_PROFILE)
        self.assertIsNotNone(prof[16].depth)
        surf = self.head(70.0)
        pts = skull.FRAME_CENTRE + np.random.default_rng(7).uniform(-80, 80, (12000, 3))
        pts = pts[np.linalg.norm(pts - skull.FRAME_CENTRE, axis=1) < 68.0]
        sectors = [16, 8, 4, 0, 16, 8, 4, 16]
        gpu = self.engine.shotDose(pts, skull.FRAME_CENTRE, sectors, 3.0, surf, prof).sum(0)
        cpu = dose.shotDose(pts, skull.FRAME_CENTRE, sectors, 3.0, surf, prof).sum(0)
        self.assertLess(np.abs(gpu / cpu - 1).max(), 1e-3)

    def testManyProfilesOnOneSkull(self):
        """More profiles on one skull than the engine keeps buffers for: the skull's buffer stays while the call that
        uses it makes room for a profile, and the first profile gives the same bits afterwards."""
        import copy
        pts = skull.FRAME_CENTRE + np.random.default_rng(8).uniform(-40, 40, (3000, 3))
        sectors = [16, 8, 4, 0, 16, 8, 4, 16]
        surf = self.head(80.0)
        first = self.engine.shotDose(pts, skull.FRAME_CENTRE, sectors, 3.0, surf, self.prof)
        for k in range(1, 11):
            prof = copy.deepcopy(self.prof)
            for c in profiles.COLLIMATORS:
                prof[c].values = prof[c].values * (1.0 + 0.01 * k)
            d = self.engine.shotDose(pts, skull.FRAME_CENTRE, sectors, 3.0, surf, prof)
            self.assertTrue(np.allclose(d, first * np.float32(1.0 + 0.01 * k), rtol=1e-5, atol=0))
        self.assertLessEqual(len(self.engine.cache), 8)
        self.assertTrue(np.array_equal(self.engine.shotDose(pts, skull.FRAME_CENTRE, sectors, 3.0, surf, self.prof), first))


class WgpuFft(unittest.TestCase):
    """The WGSL FFT (bedmap/wgpuFft.py; skipped without a GPU) against numpy.fft in double precision: every radix, the
    padded sizes PKS uses (coarse cubes, the part inside the fine box, fine boxes), single-precision tolerance."""

    def setUp(self):
        from bedmap import wgpuEngine, wgpuFft
        if not wgpuEngine.available():
            missing(self, 'no GPU: ' + wgpuEngine.whyNot())
        self.fft = wgpuFft

    def check(self, shape, seed=0):
        rng = np.random.default_rng(seed)
        x = (rng.standard_normal(shape) + 1j * rng.standard_normal(shape)).astype(np.complex64)
        ref = np.fft.fftn(x.astype(np.complex128))
        self.assertLess(np.abs(self.fft.fftn(x) - ref).max() / np.abs(ref).max(), 2e-6, shape)
        ref = np.fft.ifftn(x.astype(np.complex128)) * x.size
        self.assertLess(np.abs(self.fft.fftn(x, inverse=True) - ref).max() / np.abs(ref).max(), 2e-6, shape)

    def testRadices(self):
        for shape in ((1, 2, 4), (8, 9, 25), (7, 11, 13), (30, 32, 36), (5, 1, 49), (34, 64, 54), (62, 3, 928)):
            self.check(shape)

    def testPksSizes(self):
        for shape in ((192, 192, 192), (108, 40, 40), (405, 144, 144), (588, 144, 144), (270, 270, 270)):
            self.check(shape)

    def testTwoRealArrays(self):
        """Two real arrays as the real and the imaginary part of one transform: (Z(k) +- conj Z(-k)) / 2."""
        rng = np.random.default_rng(1)
        a, b = rng.standard_normal((2, 12, 10, 18)).astype(np.float32)
        Z = self.fft.fftn(a + 1j * b)
        M = np.conj(np.roll(Z[::-1, ::-1, ::-1], 1, axis=(0, 1, 2)))            # conj Z(-k)
        scale = np.abs(Z).max()
        self.assertLess(np.abs((Z + M) / 2 - np.fft.fftn(a)).max() / scale, 2e-6)
        self.assertLess(np.abs((Z - M) / 2j - np.fft.fftn(b)).max() / scale, 2e-6)



ROI_VRAM_PROBE = """
import sys
import numpy as np
sys.path.insert(0, {root!r})
import cupy
from bedmap import pks, skull, geometry
pks.setBackend('cupy')
sphere = skull.SphereCylinder(80.0, lowestRingDeg=90.0); sphere.r = np.array([80.0])
dens = pks.Density.water(sphere); iso = np.asarray(sphere.centre, float)
src = geometry.sources(4); u = src['direction'][30]; ring = int(src['ring'][30])
side = {side}
pts = iso + np.random.default_rng(1).uniform(-side / 2, side / 2, (500, 3))
pks.beamDose(4, ring, dens, iso, u, pts)
pool, inner, taken = cupy.get_default_memory_pool(), pks._roiDose, {{}}
def measured(*a, **k):
    pool.free_all_blocks(); used = pool.used_bytes()
    out = inner(*a, **k)
    taken['bytes'] = pool.total_bytes() - used
    return out
pks._roiDose = measured
pks.setRoiBoxes([(iso - side / 2, iso + side / 2)])
pks._host(pks.beamDose(4, ring, dens, iso, u, pts))
print(taken['bytes'])
"""

class Pks(unittest.TestCase):
    """PKS (bedmap/pks.py; skipped without a GPU: CuPy and a CUDA device, or one wgpu can use): one 16 mm shot in the
    80 mm water sphere gives the calibration at the focus (each beam normalised there, the published ring output factors
    summing to one), and the cropped convolution (beamDose) agrees with the focus sums (beamFocus) at the focus; the
    WebGPU engine (bedmap/pksWgpu.py) the same, and against the CuPy engine where both run.  ROI boxes: nothing
    changes outside them, the 4 mm z half-widths inside, the memory estimate, the two engines."""

    def setUp(self):
        from bedmap import pks
        if pks.backend() == 'numpy':
            missing(self, 'no CuPy / CUDA device and no GPU for wgpu: PKS runs on the CPU only (slow)')
        self.pks = pks

    def tearDown(self):
        if hasattr(self, 'pks'):
            self.pks.setRoiBoxes(())
            if self.pks._BACKEND.get('asked'):
                self.pks.setBackend(None)

    def testRoiBox(self):
        self.roiBox()

    def testRoiBoxWgpu(self):
        self.wgpu()
        self.roiBox()

    def roiBox(self):
        """An ROI box (0.25 mm short-range grid) about the focus of a 4 mm shot in the 80 mm water sphere: every point
        outside the box keeps its dose to the bit, the focus is computed without it, and inside the z half-widths
        at 20, 10 and 5 % move down by about 0.026, 0.038 and 0.047 mm, onto the physics engine's own single-beam
        tables at 0.25 mm with the same polyenergetic kernels, every beam summed (3.342, 3.899, 4.472 mm), on bins of
        0.2 mm along z and 2 x 2 mm across, the levels over the mean within 1 mm; without boxes again, the first dose
        comes back."""
        pks = self.pks
        sphere = skull.SphereCylinder(80.0, lowestRingDeg=90.0); sphere.r = np.array([80.0])
        dens = pks.densityFor(sphere)
        iso = np.asarray(sphere.centre, float)
        box = (iso - 6.0, iso + 6.0)
        rng = np.random.default_rng(12)
        far = rng.uniform(-1, 1, (4000, 3)); far = iso + 78.0 * far[np.linalg.norm(far, axis=1) < 1]
        zc = np.arange(-5.9, 5.91, 0.2)
        o = np.array([-2 / 3, 0.0, 2 / 3])
        prof = iso + np.array([[x, y, z] for z in zc for y in o for x in o])
        pts = np.vstack([far, iso + rng.uniform(-9, 9, (1500, 3)), prof])
        inside = np.all((pts >= box[0]) & (pts <= box[1]), axis=1)
        self.assertGreater((~inside).sum(), 2000)

        def halfWidths(d):
            zp = d[-len(prof):].reshape(len(zc), 9).mean(axis=1)
            zp = zp / zp[np.abs(zc) < 1.0].mean()
            out = []
            for level in (0.2, 0.1, 0.05):
                sides = []
                for sgn in (1, -1):
                    m = zc * sgn > 0
                    z, v = (zc[m] * sgn), zp[m]
                    k = np.argsort(z); z, v = z[k], v[k]
                    j = np.flatnonzero(v < level)[0]
                    sides.append(np.interp(level, [v[j], v[j - 1]], [z[j], z[j - 1]]))
                out.append(np.mean(sides))
            return np.array(out)
        sectors = [4] * 8
        plain = pks.shotDose(pts, iso, sectors, 1.0, dens).sum(0)
        focus = pks.shotDose(iso[None, :], iso, sectors, 1.0, dens)
        pks.setRoiBoxes([box])
        boxed = pks.shotDose(pts, iso, sectors, 1.0, dens).sum(0)
        self.assertTrue(np.array_equal(pks.shotDose(iso[None, :], iso, sectors, 1.0, dens), focus))
        self.assertTrue(np.array_equal(boxed[~inside], plain[~inside]))
        self.assertTrue(np.all(boxed[inside] != plain[inside]) or (boxed[inside] != plain[inside]).mean() > 0.99)
        self.assertLess(np.abs(boxed[inside] - plain[inside]).max() / plain.max(), 0.03)
        w0, w1 = halfWidths(plain), halfWidths(boxed)
        self.assertTrue(np.allclose(w1 - w0, [-0.026, -0.038, -0.047], rtol=0, atol=0.012), (w0, w1))
        self.assertTrue(np.allclose(w1, [3.342, 3.899, 4.472], rtol=0, atol=0.03), w1)
        pks.setRoiBoxes(())
        self.assertTrue(np.array_equal(pks.shotDose(pts, iso, sectors, 1.0, dens).sum(0), plain))

    def testRoiBoxWgpuAgainstCupy(self):
        """Single beams (4 mm; 16 mm with the capsule tilt's table) with an ROI box off the focus: the WebGPU engine
        within 1e-3 of the CuPy engine inside the box too, and on each the points outside the box unchanged."""
        pks = self.pks
        if pks._cupy() is None:
            noCupy(self)
        from bedmap import geometry
        sphere = skull.SphereCylinder(80.0, lowestRingDeg=90.0); sphere.r = np.array([80.0])
        iso = np.asarray(sphere.centre, float)
        centre = iso + np.array([1.5, -2.0, 1.0])
        box = (centre - np.array([4.0, 5.0, 3.5]), centre + np.array([4.0, 5.0, 3.5]))
        pts = iso + np.random.default_rng(3).uniform(-12, 12, (4000, 3))
        inside = np.all((pts >= box[0]) & (pts <= box[1]), axis=1)
        beams = [(c, int(geometry.sources(c)['ring'][j]), geometry.sources(c)['direction'][j]) for c, j in ((4, 30), (16, 5))]
        got = {}
        for name in ('cupy', 'wgpu'):
            if name == 'wgpu':
                self.wgpu()
            else:
                pks.setBackend(name)
            dens = pks.Density.water(sphere)
            got[name] = []
            for c, ring, u in beams:
                pks.setRoiBoxes(())
                a = np.asarray(pks._host(pks.beamDose(c, ring, dens, iso, u, pts)))
                pks.setRoiBoxes([box])
                b = np.asarray(pks._host(pks.beamDose(c, ring, dens, iso, u, pts)))
                self.assertTrue(np.array_equal(a[~inside], b[~inside]))
                self.assertGreater(np.abs(a[inside] - b[inside]).max() / a.max(), 1e-3)
                got[name].append(b)
        for a, b in zip(got['cupy'], got['wgpu']):
            ok = a >= 0.01 * a.max()
            self.assertGreater((ok & inside).sum(), 50)
            self.assertLess(np.abs(b[ok] / a[ok] - 1).max(), 1e-3)

    def testRoiVram(self):
        self.roiVram()

    def testRoiVramWgpu(self):
        self.wgpu()
        self.roiVram()

    def roiVram(self):
        """The GPU memory an ROI box needs (pks.roiVram) within 20 % of what one beam's box takes: on wgpu the
        buffers made for it, on CuPy the growth of the memory pool while the box is computed.  A 4 mm beam (no
        capsule-tilt table), boxes of 8 and 14 mm."""
        pks = self.pks
        from bedmap import geometry
        sphere = skull.SphereCylinder(80.0, lowestRingDeg=90.0); sphere.r = np.array([80.0])
        dens = pks.Density.water(sphere)
        iso = np.asarray(sphere.centre, float)
        src = geometry.sources(4); u = src['direction'][30]; ring = int(src['ring'][30])
        self.assertEqual(pks.roiVram([10.0] * 3, 'numpy'), 0)
        self.assertGreater(pks.roiVram([12.0] * 3), pks.roiVram([6.0] * 3))
        self.assertGreater(pks.roiVram([8.0] * 3, tilt=True), pks.roiVram([8.0] * 3, tilt=False))
        for side in (8.0, 14.0):
            pts = iso + np.random.default_rng(1).uniform(-side / 2, side / 2, (500, 3))
            pks.setRoiBoxes(())
            pks.beamDose(4, ring, dens, iso, u, pts)
            taken = {}
            if pks.backend() == 'wgpu':
                from bedmap import pksWgpu
                r = pksWgpu.runner()
                if r.workRoi is not None:                    # from nothing for every size
                    r.eng.release(r.workRoi[1], r.workRoi[2]); r.workRoi = None
                for key in [k for k in r.kernels if k[0] == 'roi']:
                    r.eng.release(r.kernels.pop(key)[:2])
                before = r.bytes()
            else:                                            # in a process of its own: what earlier calls left in
                import subprocess                            # CuPy's pool (other collimators' kernels, pieces of its
                probe = ROI_VRAM_PROBE.format(root=os.path.join(os.path.dirname(os.path.abspath(__file__)), '..'),
                                              side=side)     # blocks) would count as the box's
                run = subprocess.run([sys.executable, '-c', probe], capture_output=True, text=True, timeout=600)
                self.assertEqual(run.returncode, 0, run.stderr[-2000:])
                taken['bytes'] = int(run.stdout.split()[-1])
            if pks.backend() == 'wgpu':
                try:
                    pks.setRoiBoxes([(iso - side / 2, iso + side / 2)])
                    pks._host(pks.beamDose(4, ring, dens, iso, u, pts))
                finally:
                    pks.setRoiBoxes(())
            got = (r.bytes() - before) if pks.backend() == 'wgpu' else taken['bytes']
            self.assertLess(abs(pks.roiVram([side] * 3, tilt=False) / got - 1), 0.20, (side, got))

    def wgpu(self):
        from bedmap import wgpuEngine
        if not wgpuEngine.available():
            missing(self, 'no GPU: ' + wgpuEngine.whyNot())
        self.pks.setBackend('wgpu')

    def testFocus(self):
        self.focus()

    def testFocusWgpu(self):
        self.wgpu()
        self.assertIn('wgpu', self.pks.deviceName())
        self.focus()

    def testWgpuAgainstCupy(self):
        """Single beams and a shot of a 16 mm and a 4 mm sector in the 80 mm water sphere: the WebGPU engine within
        1e-3 of the CuPy engine wherever the dose is at least 1 % of the dose at the focus (the two differ by the
        rounding of single-precision FFTs: about 1e-6 in the median)."""
        pks = self.pks
        if pks._cupy() is None:
            noCupy(self)
        from bedmap import geometry
        sphere = skull.SphereCylinder(80.0, lowestRingDeg=90.0); sphere.r = np.array([80.0])
        iso = np.asarray(sphere.centre, float)
        P = np.random.default_rng(5).uniform(-1, 1, (6000, 3))
        P = P[np.linalg.norm(P, axis=1) < 1] * 78.0
        P[:1000] *= 0.15
        pts = np.vstack([iso[None, :], iso + P])
        beams = [(c, int(geometry.sources(c)['ring'][j]), geometry.sources(c)['direction'][j]) for c, j in ((16, 0), (4, 17))]
        sectors, at = [16, 0, 4, 0, 0, 0, 0, 0], iso + np.array([10.0, -6.0, 12.0])
        shotPts = np.vstack([at[None, :], pts[sphere.inside(pts)]])
        got = {}
        for name in ('cupy', 'wgpu'):
            if name == 'wgpu':
                self.wgpu()
            else:
                pks.setBackend(name)
            dens = pks.Density.water(sphere)
            got[name] = [np.asarray(pks._host(pks.beamDose(c, ring, dens, iso, u, pts))) for c, ring, u in beams]
            got[name].append(pks.shotDose(shotPts, at, sectors, 1.0, dens).sum(0))
        for a, b in zip(got['cupy'], got['wgpu']):
            ok = a >= 0.01 * a[0]
            self.assertGreater(ok.sum(), 50)
            self.assertLess(np.abs(b[ok] / a[ok] - 1).max(), 1e-3)
            self.assertLess(np.median(np.abs(b[ok] / a[ok] - 1)), 2e-5)

    def focus(self):
        pks = self.pks
        sphere = skull.SphereCylinder(80.0, lowestRingDeg=90.0); sphere.r = np.array([80.0])
        dens = pks.densityFor(sphere)
        iso = np.asarray(sphere.centre, float)
        d = pks.shotDose(iso[None, :], iso, [16] * 8, 1.0, dens).sum()
        self.assertAlmostEqual(float(d), 1.0, delta=5e-4)   # float32 sums of 192 beams
        from bedmap import geometry
        src = geometry.sources(16)
        u = src['direction'][0]; ring = int(src['ring'][0])
        a = float(pks._host(pks.beamDose(16, ring, dens, iso, u, iso[None, :] + 1e-3))[0])
        b = pks.beamFocus(16, ring, dens, iso, u)
        self.assertLess(abs(a / b - 1), 2e-3)


class PksRoi(unittest.TestCase):
    """The program's side of the PKS ROI boxes (bedmap/pksRoi.py; no GPU needed): the box forms, the box around a
    structure, the box's own 0.25 mm grid and its file, a run that is not standard for the DICOM RT agreement."""

    def testForms(self):
        from bedmap import pksRoi
        for text, box in (('Thalamus L:3', dict(structure='Thalamus L', marginMm=3.0)), ('VIM', dict(structure='VIM', marginMm=2.0)),
                          ('100,101.5,99,8,8,10', dict(centre=[100.0, 101.5, 99.0], size=[8.0, 8.0, 10.0]))):
            self.assertEqual(pksRoi.parse(text), box)
            self.assertEqual(pksRoi.parse(pksRoi.text(box)), box)
        for bad in ('', '1,2,3,4,5,60', '1,2,3,0,1,1', 'VIM:-1'):
            with self.assertRaises(ValueError):
                pksRoi.checked(pksRoi.parse(bad))
        with self.assertRaises(ValueError):
            pksRoi.resolved([dict(centre=[0, 0, 0], size=[1, 1, 1])] * (pksRoi.MAX_BOXES + 1), lambda: [], None)

    def testStructureBox(self):
        from bedmap import pksRoi
        square = lambda z: np.array([[10.0, 20, z], [14, 20, z], [14, 26, z], [10, 26, z]])
        mask = dicomrt.ContourMask([square(z) for z in (30.0, 31.0, 32.0)], 'N')
        L2D = np.array([[-1.0, 0, 0, 100], [0, -1, 0, 100], [0, 0, 1, -50], [0, 0, 0, 1]])   # Leksell -> DICOM: two flips, a shift
        lo, hi = pksRoi.structureBox(mask, 'dicom', L2D)
        self.assertTrue(np.allclose(lo, [86.0, 74.0, 80.0], atol=0.01) and np.allclose(hi, [90.0, 80.0, 82.0], atol=0.01), (lo, hi))   # ends at its planes
        items = lambda: [(dict(label='N', name='N', key='rtss:N', role='target'), mask, 'dicom')]
        got = pksRoi.resolved([dict(structure='N', marginMm=1.5), dict(centre=[100, 100, 100], size=[6, 6, 8])], items, L2D)
        self.assertTrue(np.allclose(got[0]['low'], lo - 1.5) and np.allclose(got[0]['high'], hi + 1.5))
        self.assertEqual((got[1]['low'], got[1]['high']), ([97.0, 97.0, 96.0], [103.0, 103.0, 104.0]))
        with self.assertRaises(ValueError):
            pksRoi.resolved([dict(structure='absent')], items, L2D)
        with self.assertRaises(ValueError):
            pksRoi.structureBox(mask, 'dicom', None)

    def testGridFileAndRun(self):
        import tempfile
        from types import SimpleNamespace
        from bedmap import pksRoi
        pts, shape, origin = pksRoi.subGrid([1.0, 2.0, 3.0], [2.0, 2.6, 3.25], 0.25)
        self.assertEqual(shape, (5, 3, 2))
        self.assertTrue(np.allclose(pts[0], [1, 2, 3]) and np.allclose(pts[-1], [2.0, 2.5, 3.25]))
        box = dict(label='box', low=[1.0, 2.0, 3.0], high=[2.0, 2.6, 3.25])
        res, lines = dict(flags=[]), []
        with tempfile.TemporaryDirectory() as tmp:
            pksRoi.write(tmp, [box], lambda P: np.stack([P[:, 0], 2 * P[:, 2]]).astype(np.float32), 3, None,
                         dict(outputs=['html']), res, lines.append)
            with np.load(os.path.join(tmp, 'roiBox1.npz')) as z:
                self.assertEqual(z['dose'].shape, (5, 3, 2))
                self.assertAlmostEqual(float(z['dose'][4, 0, 1]), 3 * (2.0 + 2 * 3.25), places=5)
                self.assertEqual((float(z['spacing']), str(z['frame'])), (0.25, 'leksell'))
        self.assertEqual(box['file'], 'roiBox1.npz')
        S, said = dict(pksRoiBoxes=[dict(centre=[100, 100, 100], size=[6, 6, 6])]), []
        self.assertEqual(pksRoi.prepare(S, SimpleNamespace(name='physicsTmr10', engine=None), lambda: [], None, res, said.append), [])
        self.assertIn('PKS', said[0]); self.assertEqual(S['pksRoiResolved'], [])
        from bedmap import planrun
        self.assertEqual(planrun.SETTINGS['pksRoiBoxes'], [])
        self.assertTrue(any('ROI' in w for w in agreement.notStandard(dict(profileSha='x', grid='rtdose', check=dict(gamma={'2%/1mm': 1}),
                                                               doseSettings=dict(pksRoiBoxes=S['pksRoiBoxes'])), 'x')))


class DepthProfile(unittest.TestCase):
    """A profile with a depth table: P(r, 0) is the focal-plane table, P(0, s) = 1 (the axis keeps the TMR formalism),
    the off-axis dose grows downstream; the default profile is physicsTmr10.  Its
    cross-section (cos1 / cos2): mean 1 about the axis, mirror symmetry, the direction of the latitude."""

    def testDepthTable(self):
        prof = profiles.load('physicsTmr10')
        self.assertEqual(profiles.DEFAULT_PROFILE, 'physicsTmr10')
        r = np.linspace(0, 60, 241)
        for c in (4, 8, 16):
            p = prof[c]
            self.assertTrue(np.allclose(p(r, np.zeros_like(r)), p(r), rtol=1e-12, atol=0))
            self.assertTrue(np.allclose(p(np.zeros(5), np.linspace(-60, 60, 5)), p(np.zeros(5)), rtol=1e-6, atol=0))
            far = np.full(3, 30.0)
            up, down = p(far, np.full(3, -40.0)), p(far, np.full(3, 40.0))
            self.assertTrue(np.all(down > p(far)) and np.all(up < p(far)))
        names = list(profiles.available())                    # the profile list (the window's, without tkinter)
        self.assertIn('physicsTmr10', names)

    def testCrossSection(self):
        """cos1 / cos2 of a depth table: the factor 1 + a1 cos phi + a2 cos 2 phi has the mean 1 over phi and is 1 on
        the axis; the 4 mm beam is round; a file without them reads as before (a round beam)."""
        import tempfile
        for name in ('physicsTmr10', 'microDiamondDerived', 'filmDerived'):
            prof = profiles.load(name)
            self.assertIsNone(prof[4].aniso)
            for c in (8, 16):
                p = prof[c]
                self.assertEqual(p.aniso[0].shape, p.depth[2].shape)
                self.assertTrue(np.all(p.aniso[0][:, 0] == 0) and np.all(p.aniso[1][:, 0] == 0))
                self.assertGreater(np.abs(p.aniso[0]).max(), 0.1)          # the beam's edge: tens of per cent
                rng = np.random.default_rng(c)
                r, z = rng.uniform(0, 60, 400), rng.uniform(-55, 55, 400)
                phi = 2 * np.pi * np.arange(72) / 72
                A = profiles.anisoFactor(p.depth, p.aniso, r[:, None] + 0 * phi, z[:, None] + 0 * phi, np.cos(phi)[None, :] + 0 * r[:, None])
                self.assertTrue(np.allclose(A.mean(axis=1), 1.0, rtol=0, atol=1e-12))
                self.assertGreater(np.ptp(A, axis=1).max(), 0.05)
                self.assertTrue(np.all(A > 0))
                self.assertTrue(np.array_equal(p(r, z, np.zeros_like(r)) * 0 + p(r, z), p(r, z)))
                on = p(np.zeros(4), np.linspace(-40, 40, 4), np.array([1.0, -1.0, 0.3, 0.0]))
                self.assertTrue(np.array_equal(on, p(np.zeros(4), np.linspace(-40, 40, 4))))
        d = profiles.readFile(profiles.available()['physicsTmr10'])      # whole, its tables back in place
        del d['table']['depth']['cos1'], d['table']['depth']['cos2']
        with tempfile.TemporaryDirectory() as tmp:
            path = os.path.join(tmp, 'round.json')
            with open(path, 'w', encoding='utf-8') as f:
                json.dump(d, f)
            old = profiles.load(path)
            self.assertTrue(all(old[c].aniso is None and old[c].depth is not None for c in (4, 8, 16)))
            self.assertNotEqual(profiles.digest(path), profiles.digest(profiles.available()['physicsTmr10']))

    def testCrossSectionOfABeam(self):
        """One 16 mm beam on the CPU: mirror points about the plane of the beam axis and the latitude direction get the
        same dose; along the latitude direction the two sides of the beam's edge differ by 2 a1; the round profile
        gives their mean; the direction follows the gamma angle and the frame rotation."""
        import copy
        prof = profiles.load('physicsTmr10')
        round_ = copy.deepcopy(prof)
        for c in (8, 16):
            round_[c].aniso = None
        phantom = skull.SphereCylinder(80.0, lowestRingDeg=90.0)
        iso = skull.FRAME_CENTRE.copy()
        th = np.radians(25.0)
        turn = np.array([[np.cos(th), -np.sin(th), 0.0], [np.sin(th), np.cos(th), 0.0], [0.0, 0.0, 1.0]])
        for gamma, frame in ((90.0, None), (70.0, turn)):
            c, U, D, of, V, M, E1 = next(dose.openSectors([16] + [0] * 7, gamma, frame))
            u, e1 = U[0], E1[0]
            rotation = (np.eye(3) if frame is None else frame) @ (dose.gammaRotation(gamma) if gamma != 90.0 else np.eye(3))
            self.assertAlmostEqual(float(e1 @ u), 0.0, places=12)
            self.assertLess(float(e1 @ rotation[:, 2]), 0.0)                 # towards higher latitude: the machine's -z
            e2 = np.cross(u, e1)
            rho = 9.0
            pts = iso + np.array([rho * e1, -rho * e1, rho * (0.6 * e1 + 0.8 * e2), rho * (0.6 * e1 - 0.8 * e2)])
            one = lambda pr: np.stack([w * dose.profileAt(pr, cc, r, s, cph) for k, (w, r, s, cph, cc) in enumerate(
                dose.beams(pts, iso, [16] + [0] * 7, 1.0, phantom, frame, gamma, downstream=True, azimuth=True)) if k == 0])[0]
            d, d0 = one(prof), one(round_)
            self.assertAlmostEqual(float(d[2] / d[3]), 1.0, places=9)        # mirror points
            a1, a2 = profiles.depthFactor((prof[16].depth[0], prof[16].depth[1], prof[16].aniso), np.array([rho]), np.array([0.0]))
            self.assertGreater(float(a1[0]), 0.1)
            self.assertAlmostEqual(float(d[0] / d0[0]), 1 + float(a1[0]) + float(a2[0]), places=5)
            self.assertAlmostEqual(float(d[1] / d0[1]), 1 - float(a1[0]) + float(a2[0]), places=5)


class GpuSearch(unittest.TestCase):
    """The exact searches on the GPU (wgpuSearch, single precision) against the CPU (compare, double precision; skipped
    without a GPU): a steep edge shifted and scaled down to its 1 % tail, where the local criterion makes dose /
    tolerance large (the case the normal equations could not carry), with a strip of doses not computed."""

    def setUp(self):
        from bedmap import wgpuSearch
        if not wgpuSearch.available():
            missing(self, 'no GPU for the searches')
        x = np.arange(-12, 13.0); X, Y, Z = np.meshgrid(x, x, x, indexing='ij')
        R = np.sqrt(X ** 2 + 0.7 * Y ** 2 + 1.3 * Z ** 2)
        self.G = 100 / (1 + np.exp((R - 6) / 0.9))
        self.E = 0.97 * 100 / (1 + np.exp((R - 6.4) / 0.8))
        self.E[:, :, -2:] = np.nan                                  # not computed there
        self.M = np.diag([1.0, 1.0, 1.25])
        self.ref = np.array(np.nonzero(self.G > 1))
        self.g0 = self.G[tuple(self.ref)]

    def tearDown(self):
        compare.searchOnGpu(False)

    def testGammaAndDistance(self):
        crit, norms = [(0.02, 1.0), (0.03, 2.0), (0.02, 1.0)], [100.0, 100.0, self.g0]
        cpu = compare.gammaExact(self.E, self.G, self.M, self.ref, crit, norms, gpu=False)
        gpu = compare.gammaExact(self.E, self.G, self.M, self.ref, crit, norms, gpu=True)
        flags = compare.gammaExact(self.E, self.G, self.M, self.ref, crit, norms, gpu=True, passOnly=True)
        for a, b, f in zip(cpu, gpu, flags):
            other = (a <= 1) != (b <= 1)
            self.assertTrue(np.all(np.abs(a[other] - 1) < 1e-4))           # only at the pass boundary
            low = np.isfinite(a) & (a < 4)
            self.assertLess(np.abs(np.sqrt(b[low]) - np.sqrt(a[low])).max(), 1e-4)
            self.assertTrue(np.array_equal(f <= 1, b <= 1))
        compare.searchOnGpu(False)
        dc = compare.distanceToAgreement(self.E, self.G, self.M, self.ref, reach=3.0, atVoxel=0.005)
        compare.searchOnGpu(True)
        dg = compare.distanceToAgreement(self.E, self.G, self.M, self.ref, reach=3.0, atVoxel=0.005)
        self.assertTrue(np.array_equal(np.isfinite(dc), np.isfinite(dg)))
        fin = np.isfinite(dc)
        self.assertLess(np.abs(dc[fin] - dg[fin]).max(), 1e-4)

    def testBisection(self):
        """wgpuSearch.bisection takes the same halvings as a bisection of gammaExact on the CPU."""
        from bedmap import wgpuSearch
        take = self.ref[:, ::7]; g0 = self.G[tuple(take)]
        top, steps = 0.10, 8
        lo, hi = np.zeros(len(g0)), np.full(len(g0), top)
        ok = compare.gammaExact(self.E, self.G, self.M, take, [(1.0, 1.0)], [hi * g0], gpu=False)[0] <= 1
        for _ in range(steps):
            mid = 0.5 * (lo + hi)
            passed = compare.gammaExact(self.E, self.G, self.M, take, [(1.0, 1.0)], [mid * g0], gpu=False)[0] <= 1
            hi = np.where(passed, mid, hi); lo = np.where(passed, lo, mid)
        k = wgpuSearch.bisection(self.E, self.M, take, g0, g0, 1.0, 1, top, steps)
        self.assertTrue(np.array_equal(k >= 0, ok))
        self.assertLessEqual(np.sum(np.abs(np.where(ok, hi, 0) - np.where(k >= 0, k * top / 2 ** steps, 0)) > 1e-12), 2)


class CompressedImages(unittest.TestCase):
    """A JPEG Lossless slice that pydicom cannot open by itself is opened through imagecodecs, signed values too."""

    def testJpegLosslessWithoutPlugin(self):
        try:
            import imagecodecs
        except ImportError:
            missing(self, 'imagecodecs not installed')
        from pydicom.dataset import Dataset, FileMetaDataset
        from pydicom.encaps import encapsulate

        class NoPlugin(Dataset):
            @property
            def pixel_array(self):
                raise RuntimeError('no plugin for this transfer syntax')
        rng = np.random.default_rng(4)
        for signed in (0, 1):
            img = rng.integers(-2000 if signed else 0, 4000, (64, 48)).astype(np.int16 if signed else np.uint16)
            ds = NoPlugin()
            ds.file_meta = FileMetaDataset(); ds.file_meta.TransferSyntaxUID = '1.2.840.10008.1.2.4.70'
            ds.Rows, ds.Columns, ds.BitsAllocated, ds.BitsStored, ds.HighBit = 64, 48, 16, 16, 15
            ds.PixelRepresentation, ds.SamplesPerPixel = signed, 1
            ds.PixelData = encapsulate([imagecodecs.ljpeg_encode(img.view(np.uint16))])
            got = dicomrt.pixels(ds)
            self.assertEqual(got.dtype, img.dtype)
            self.assertTrue(np.array_equal(got, img))


class Portability(unittest.TestCase):
    """An output folder opened on another computer: paths rebased on the data folder given there; update check."""

    def testRebase(self):
        inv = dict(root='C:\\data\\gk', plans=[dict(rtdose='C:\\data\\gk\\a\\RTDOSE.dcm', other='C:\\elsewhere\\x')])
        r = inventory.rebased(inv, inv['root'], '/Users/me/gk')
        self.assertEqual(r['root'], '/Users/me/gk')
        self.assertEqual(r['plans'][0]['rtdose'].replace('\\', '/'), '/Users/me/gk/a/RTDOSE.dcm')
        self.assertEqual(r['plans'][0]['other'], 'C:\\elsewhere\\x')

    def testDataRootFile(self):
        import tempfile
        with tempfile.TemporaryDirectory() as d:
            os.makedirs(os.path.join(d, 'inventory'))
            writeJson(dict(root='Z:\\gone', plans=[dict(rtstruct='Z:\\gone\\p\\RTSS.dcm')], series=[]), os.path.join(d, 'inventory', 'inventory.json'))
            self.assertTrue(inventory.dataMissing(d))
            inventory.setDataRoot(d, d)
            self.assertFalse(inventory.dataMissing(d))
            self.assertEqual(inventory.load(d)['plans'][0]['rtstruct'], os.path.join(d, 'p', 'RTSS.dcm'))
            inventory.setDataRoot(d, None)
            self.assertTrue(inventory.dataMissing(d))

    def testUpdateVersions(self):
        from bedmap import updates
        self.assertEqual(updates.repoPath('https://github.com/someone/bedmap.git'), 'someone/bedmap')
        self.assertIsNone(updates.repoPath(''))
        self.assertTrue(updates.newer('1.9.1', 'v1.10.0') and not updates.newer('1.9.1', 'v1.9.1') and not updates.newer('2.0', '1.9.9'))


class Memory(unittest.TestCase):
    """The memory savings give the same numbers: the grid in pieces, arrays in files (memory 'low'); a plan waits only
    while a registration computes and the memory is short."""

    def testPiecesBitForBit(self):
        from bedmap import planrun
        rng = np.random.default_rng(3)
        shape, origin = (23, 31, 17), rng.uniform(-100, 100, 3)
        M = np.linalg.qr(rng.normal(size=(3, 3)))[0] * 0.9
        kk, ii, jj = np.meshgrid(*[np.arange(s) for s in shape], indexing='ij')
        whole = dicomrt.gridPoints(shape, origin, M, piece=10 ** 9)
        np.testing.assert_allclose(whole, origin + np.stack([kk.ravel(), ii.ravel(), jj.ravel()], 1) @ M.T, rtol=0, atol=1e-12)
        self.assertEqual(dicomrt.gridPoints(shape, origin, M, piece=1000).tobytes(), whole.tobytes())
        A = np.vstack([np.c_[M.T, origin], [0, 0, 0, 1]])
        keep = planrun.PIECE
        try:
            planrun.PIECE = 777
            once = dicomrt.affine(whole[:, 0], whole[:, 1], whole[:, 2], A[:3, :3], A[:3, 3])
            self.assertEqual(planrun.transformed(whole, A).tobytes(), once.tobytes())
            np.testing.assert_allclose(once, whole @ A[:3, :3].T + A[:3, 3], rtol=0, atol=1e-12)
            shots = [dict(isoLeksell=list(whole[100])), dict(isoLeksell=list(whole[9000]))]
            near = np.zeros(len(whole), bool)
            for s in shots:
                near |= np.linalg.norm(whole - np.array(s['isoLeksell']), axis=1) <= 6.0
            self.assertTrue(np.array_equal(planrun.nearShots(whole, shots, 6.0), near))
        finally:
            planrun.PIECE = keep

    def testBedPiecesAsTheRunComputesThem(self):
        """The BED in pieces of voxels, each a float32 Fortran-ordered copy as planrun makes it, equals the BED of all the
        voxels at once to the last bit: each voxel is computed on its own."""
        rng = np.random.default_rng(5)
        n, N = 15, 30011
        d = (rng.gamma(1.0, 2.0, (n, N)) * (rng.random((n, N)) > 0.2)).astype(np.float32)
        T, P = rng.uniform(0.5, 6, n) / 60, rng.uniform(0.05, 0.2, n) / 60
        order, sel = rng.permutation(n), rng.random(N) > 0.3
        cols = np.flatnonzero(sel)
        whole = bed.bed(np.asfortranarray(d[:, cols][order]), T, P)
        parts = np.empty(len(cols))
        for a in range(0, len(cols), 4001):
            parts[a:a + 4001] = bed.bed(np.asfortranarray(d[:, cols[a:a + 4001]][order]), T, P)
        self.assertEqual(whole.tobytes(), parts.tobytes())

    def testWorkFiles(self):
        import tempfile
        from bedmap import planrun
        with tempfile.TemporaryDirectory() as d:
            w = planrun.Work(os.path.join(d, 'x.work'))
            a = w.zeros('a', (5, 3))
            self.assertEqual(float(np.abs(a).sum()), 0.0)
            a[:] = np.arange(15).reshape(5, 3)
            self.assertEqual(float(a.sum()), 105.0)
            del a
            w.close()
            self.assertFalse(os.path.exists(os.path.join(d, 'x.work')))

    def testModesAndWait(self):
        import tempfile
        from bedmap import arrays, planrun
        self.assertEqual(arrays.memoryMode('low'), 'low')
        self.assertEqual(arrays.memoryMode('normal'), 'normal')
        self.assertIn(arrays.memoryMode('auto'), ('low', 'normal'))
        self.assertTrue(arrays.processAlive(os.getpid()))
        with tempfile.TemporaryDirectory() as d:
            lines = []
            planrun.waitForRegistration(d, 1e9, lines.append, poll=0.01)       # no registration: no wait
            self.assertEqual(lines, [])
            coreg.setBusy(d, 'P-001:x|y')
            self.assertEqual(coreg.registrationBusy(d)['rid'], 'P-001:x|y')
            planrun.waitForRegistration(d, 0.0, lines.append, poll=0.01)       # memory enough: no wait
            self.assertEqual(lines, [])
            import threading
            threading.Timer(0.2, coreg.clearBusy, (d,)).start()
            planrun.waitForRegistration(d, 1e9, lines.append, poll=0.02)       # short of memory: waits for it
            self.assertEqual(len(lines), 2)
            self.assertIn('waiting for the registration', lines[0])
            self.assertIsNone(coreg.registrationBusy(d))
            writeJson(dict(pid=2 ** 30, rid='gone'), os.path.join(d, coreg.FOLDER, coreg.BUSY))
            self.assertIsNone(coreg.registrationBusy(d))                       # its process has ended


class Bed(unittest.TestCase):
    def testOneContinuousShot(self):
        # one continuous shot: phi(mu) = 2 (mu T - 1 + exp(-mu T)) / (mu T)^2 for each repair component
        D, T = 20.0, 0.5
        phi = lambda h: 2 * ((np.log(2) / h) * T - 1 + np.exp(-(np.log(2) / h) * T)) / ((np.log(2) / h) * T) ** 2
        expected = D + D ** 2 / 2.47 * (phi(0.19) + 0.98 * phi(2.16)) / 1.98
        b = float(bed.bed(np.array([[D]]), np.array([T]), np.array([0.0]))[0])
        self.assertAlmostEqual(b, expected, places=9)

    def testShortAndZeroShots(self):
        # below SERIES_BELOW / mu the series forms: a zero-length shot is the instantaneous BED, a 1 ms one next to it
        D = np.array([[12.0], [8.0]]); P = np.array([0.1, 0.0])
        instant = float(bed.bed(D[:1], np.array([0.0]), P[:1])[0])
        self.assertAlmostEqual(instant, 12.0 + 12.0 ** 2 / 2.47, places=12)
        zero = float(bed.bed(D, np.array([0.0, 0.2]), P)[0])
        ms = float(bed.bed(D, np.array([1e-3 / 3600, 0.2]), P)[0])
        self.assertTrue(np.isfinite(zero))
        self.assertLess(abs(ms - zero) / zero, 1e-6)
        self.assertLess(ms, zero)

    def testProtractionLowersBed(self):
        d = np.array([[10.0], [10.0]])
        fast = float(bed.bed(d, np.array([0.05, 0.05]), np.array([0.0, 0.0]))[0])
        slow = float(bed.bed(d, np.array([0.5, 0.5]), np.array([0.5, 0.0]))[0])
        self.assertLess(slow, fast)

    def testBedrockConformance(self):
        result = bed.conformance()
        if result['status'] == 'missing':
            missing(self, 'BEDROCK not installed')
        self.assertEqual(result['status'], 'agrees')
        self.assertLessEqual(result['maxRelative'], bed.TOLERANCE)
        self.assertLessEqual(result['maxRelativeMaps'], bed.TOLERANCE_SINGLE)
        self.assertLessEqual(result['maxRelativeSfed'], bed.TOLERANCE)

    def testStampsTranslate(self):
        gui = guiModule(self)
        ok = dict(status='agrees', cases=200, maxRelative=6e-13, maxRelativeMaps=9.9e-8, maxRelativeSfed=1e-16, version='1.0.0',
                  where='core/bedrockVoxel.py', sha256='0123456789ab')
        for result in (ok, dict(ok, status='diverged')):
            self.assertNotEqual(gui.engineText(bed.stamp(result), 'tr'), bed.stamp(result))      # the window shows it in Turkish too

    def testMapsFormDoesNotDrift(self):
        """The voxel maps' form (float32 doses: single products, double sums) stays within 1e-6 of the double form
        however many shots pile up, with doses over six decades in one voxel and extreme repair constants."""
        rng = np.random.default_rng(3)
        for n in (1, 30, 400):
            d = (10.0 ** rng.uniform(-4, 1.9, (n, 500))).astype(np.float32)
            T = 10.0 ** rng.uniform(-3.5, 0.3, n); P = rng.choice([0.0, 6 / 3600, 1.0, 24.0], n)
            k = dict(alphaBeta=0.5, partition=8.0, fastHalfLife=1 / 60, slowHalfLife=20.0)
            ref = bed.bed(d.astype(np.float64), T, P, **k)
            maps = bed.bed(np.asfortranarray(d), T, P, **k)
            self.assertEqual(maps.dtype, np.float64)
            self.assertLess(np.max(np.abs(maps - ref) / ref), 1e-6)


class Sfed(unittest.TestCase):
    def testInverseOfInstantBed(self):
        from bedmap import bed
        d = np.array([0.0, 1.0, 12.0, 18.0, 30.0])
        np.testing.assert_allclose(bed.sfed(bed.bedInstant(d, 2.47), 2.47), d, atol=1e-12)


class QualityControl(unittest.TestCase):
    """Only standard runs count, each plan once (its latest run); exclusions are kept apart, not dropped."""

    def run_(self, out, folder, uid, gamma=0.999, profile='physicsTmr10', sha=None, reach=30.0, when=0):
        import time
        d = os.path.join(out, 'plans', folder); os.makedirs(d)
        res = dict(plan=folder, profile=profile, profileSha=sha or agreement.profileSha(profile), grid='rtdose', rtplanUid=uid,
                   treatmentDate='2022-01-01', nShots=3, doseSettings=dict(reach=reach, doseFloor=1.0),
                   check=dict(gamma={'2%/1mm': dict(passRate=gamma)}, dice50=0.98, diceShiftMm=0.2, bestScalar=0.99))
        p = os.path.join(d, 'summary.json'); writeJson(res, p)
        os.utime(p, (time.time() + when, time.time() + when))

    def testSelection(self):
        import tempfile
        with tempfile.TemporaryDirectory() as out:
            self.run_(out, 'a__physicsTmr10', '1.2.3.4.1')
            self.run_(out, 'a2__physicsTmr10', '1.2.3.4.1', gamma=0.5, when=10)          # newer run of the same plan
            self.run_(out, 'b__physicsTmr10', '1.2.3.4.2', sha='changed')                # changed profile file
            self.run_(out, 'c__physicsTmr10', '1.2.3.4.3', reach=15.0)                   # other dose setting
            self.run_(out, 'd__physicsTmr10', '1.2.3.4.4')
            self.run_(out, 'a__filmDerived', '1.2.3.4.1', profile='filmDerived')             # another profile
            agreement.setExcludedMany(out, [('d__physicsTmr10', 'phantom', None)])
            rows, other, older = agreement.gather([out], 'physicsTmr10')
            self.assertEqual(sorted(r['folder'] for r in rows), ['a2__physicsTmr10', 'd__physicsTmr10'])
            self.assertEqual(len(other), 2); self.assertEqual([r['folder'] for r in older], ['a__physicsTmr10'])
            st = dict(agreement.summary(rows))['gamma21']
            self.assertEqual(st['n'], 1); self.assertAlmostEqual(st['median'], 0.5)
            self.assertEqual([r['folder'] for r in agreement.gather([out], 'filmDerived')[0]], ['a__filmDerived'])
            os.makedirs(os.path.join(out, 'plans', 'broken'))
            with open(os.path.join(out, 'plans', 'broken', 'summary.json'), 'w') as f:
                f.write('{')
            self.assertEqual(len(agreement.gather([out], 'physicsTmr10')[0]), 2)                              # a damaged summary is skipped
            agreement.setExcludedMany(out, [('1.2.3.4.1', 'test plan', None)])                              # an RTPLAN UID counts everywhere
            self.assertTrue(all(r['excluded'] for r in agreement.gather([out], 'physicsTmr10')[0]))

    def testRunArguments(self):
        """`agreement --run` hands `run` every option it reads: the run gets as far as choosing the plans."""
        import tempfile
        spec = importlib.util.spec_from_file_location('bedmapCli', os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'bedmap.py'))
        cli = importlib.util.module_from_spec(spec); spec.loader.exec_module(cli)
        with tempfile.TemporaryDirectory() as out:
            os.makedirs(os.path.join(out, 'inventory'))
            writeJson(dict(root=out, plans=[]), os.path.join(out, 'inventory', 'inventory.json'))
            a = cli.agreementRunArguments(out, ['P:1'], jobs=2)
            self.assertEqual((a.profile, a.outputs, a.jobs, a.skipDone), ([agreement.TPS_CHECK_PROFILE], ['html'], 2, True))
            with self.assertRaisesRegex(SystemExit, 'no plan of the inventory is P:1'):
                cli.runPlans(a)


class Registration(unittest.TestCase):
    """The preview samples both series at the same Leksell points; the own registration finds a known shift."""

    @staticmethod
    def phantom(origin, frame='f'):
        z, y, x = np.mgrid[0:40, 0:64, 0:64].astype(float)
        a = (100 * np.exp(-((x - 30) ** 2 + (y - 36) ** 2 + ((z - 18) * 2) ** 2) / 200)
             + 60 * np.exp(-((x - 42) ** 2 + (y - 22) ** 2 + ((z - 24) * 2) ** 2) / 60) + 40 * ((x - 32) ** 2 + (y - 32) ** 2 < 700))
        M = np.diag([1.0, 1.0, 2.0, 1.0]); M[:3, 3] = origin
        return coreg.Volume(a, M, frame)

    def testPreviewIdentity(self):
        v = self.phantom([0, 0, 0])
        for name, f, m, extent, axes in coreg.previewPlanes(v, np.eye(4), v, np.eye(4), [32, 32, 40], halfMm=20):
            self.assertTrue(np.allclose(np.nan_to_num(f), np.nan_to_num(m)))

    def testKnownShift(self):
        if not coreg.sitkAvailable():
            missing(self, 'SimpleITK not installed')
        fixed = self.phantom([0, 0, 0]); moving = self.phantom([4.0, -3.0, 2.0])     # same image, 4/-3/2 mm along
        r = coreg.registerMi(fixed, moving)
        M = np.array(r['fixedToMoving'])
        self.assertLess(np.abs(M[:3, 3] - [4.0, -3.0, 2.0]).max(), 0.5)
        self.assertGreater(r['mi1'], r['mi0'])


class Naming(unittest.TestCase):
    """Patient code and session tokens from file and folder names."""

    def testParse(self):
        p = inventory.parseName
        self.assertEqual(p('ALPHA-v2-f3-t1.lgp'), dict(code='ALPHA', t=1, s=2, f=3, m=None, explicit=True))
        self.assertEqual(p('ALPHA_T2.lgp')['t'], 2)
        self.assertEqual(p('ALPHA-m')['m'], 0)
        self.assertEqual(p('1231313-m1')['m'], 1)
        self.assertEqual(p('7484871.lgp'), dict(code='7484871', t=1, s=1, f=1, m=None, explicit=False))
        self.assertIsNone(p('Plan export 2022.lgp'))
        self.assertIsNone(p('t1-ALPHA'))

    def testSharedPatientId(self):
        # an anonymiser that gives every patient one ID must not join two codes into one patient
        import tempfile
        with tempfile.TemporaryDirectory() as d:
            t = inventory.pseudonyms([('code:A', 'ANON'), ('code:B', 'ANON')], d, d)
            self.assertNotEqual(t['code:A'], t['code:B'])
            self.assertNotIn('ANON', t)
        with tempfile.TemporaryDirectory() as d:                     # renamed later: the code keeps the old pseudonym
            old = inventory.pseudonyms([('ID7', 'ID7')], d, d)['ID7']
            self.assertEqual(inventory.pseudonyms([('code:X', 'ID7')], d, d)['code:X'], old)

    def testNamingReport(self):
        plan = lambda key, sess, date='2022-01-01', who='P-001': dict(pseudonym=who, key=key, archive=key + '.lgp',   # noqa: E731
                                                                      session=sess, treatmentDate=date, named=bool(sess))
        rows = [plan('a', dict(t=1, s=1, f=1)), plan('b', dict(t=1, s=1, f=1)), plan('c', None)]
        series = [dict(pseudonym='P-001', followUp=1, date='2021-06-01', n=10, inArchive={}),
                  dict(pseudonym='P-002', followUp=0, date='2023-01-01', n=120, inArchive={})]
        lines, warn = inventory.namingReport(rows, series)
        text = ' '.join(warn)
        self.assertIn('2 plans named t1 s1 f1', text)
        self.assertIn('without a session in the name', text)
        self.assertIn('fewer than 20', text); self.assertIn('before the first treatment', text)
        self.assertIn('P-002: follow-up MR but no plan', text)

    def testSeriesFolders(self):
        root = os.path.join('data')
        self.assertEqual(inventory.seriesName(os.path.join(root, 'ALPHA-m2', 'MR', 'IM1'), root)['m'], 2)
        self.assertIsNone(inventory.seriesName(os.path.join(root, 'DICOM', 'series3', 'IM1'), root))


class Sessions(unittest.TestCase):
    """Places from names or the window; a grid sampled at its own voxel centres gives its values back."""

    def testPlaces(self):
        named = dict(pseudonym='P-001', key='a', named=True, session=dict(t=2, s=1, f=3))
        bare = dict(pseudonym='P-001', key='b', named=False, session=None)
        self.assertEqual({k: sessions.placeOf(named, {})[k] for k in 'tsf'}, dict(t=2, s=1, f=3))
        self.assertFalse(sessions.placeOf(bare, {})['include'])
        self.assertTrue(sessions.placeOf(bare, {'P-001:b': dict(t=1, s=2, f=1, include=True)})['include'])

    def testSampleOwnGrid(self):
        geo = dict(shape=[4, 5, 6], leksellOrigin=[90.0, 95.0, 100.0], spacing=1.5)
        v = np.random.default_rng(0).random(4 * 5 * 6).astype(np.float32)
        X, Y, Z = np.meshgrid(*[np.arange(n) for n in geo['shape']], indexing='ij')
        pts = np.array(geo['leksellOrigin']) + np.stack([X.ravel(), Y.ravel(), Z.ravel()], 1) * geo['spacing']
        self.assertTrue(np.allclose(sessions.sampleGrid(geo, v, pts), v, atol=1e-6))
        self.assertEqual(float(sessions.sampleGrid(geo, v, np.array([[0.0, 0.0, 0.0]]))[0]), 0.0)


class TwoGrids(unittest.TestCase):
    """Statistics over values standing for different volumes equal those of the values repeated by volume."""

    def testWeighted(self):
        v = np.array([0.2, 0.5, 3.0, 12.5]); w = np.array([8.0, 8.0, 1.0, 1.0])
        rep = np.repeat(v, w.astype(int))
        st = dicomrt.weightedStats(v, w, levels=(10, 12))
        self.assertAlmostEqual(st['mean'], rep.mean())
        self.assertEqual(st['V12'], 1.0); self.assertEqual(st['volumeMm3'], 18.0)
        lv, cc = report.curves(v, w, points=5)
        self.assertAlmostEqual(cc[0], 0.018); self.assertAlmostEqual(cc[-1], 0.001)


class CsvNames(unittest.TestCase):
    def testCommaInName(self):
        import csv
        import io
        line = report.csvField('PTV, 18 "Gy"') + ',dose,1.0000,2.00000'
        self.assertEqual(next(csv.reader(io.StringIO(line)))[0], 'PTV, 18 "Gy"')
        self.assertEqual(report.csvField('avm'), 'avm')


class OutputTable(unittest.TestCase):
    """Region quantities from regions.npz: unions, the head outside the targets, the two grids, prescription indices."""

    def testA9TakesTheRunsTreatmentTime(self):
        """_BRa9: the total time is the run's treatment time (its pause model); with a fixed pause (the run's, 6 s
        here) that is beam-on + (n - 1) x the pause, and a longer one (couch moves) gives a lower BED."""
        import types
        module, _ = bed.bedrockModule(output.BR_MODULES['BRa9'], output.BEDROCK_PATH)
        if module is None:
            missing(self, 'BEDROCK')
        res = dict(beamOnMin=40.0, nShots=12, intervalSeconds=6.0, settings=dict(alphaBeta=2.47, partition=0.98,
                                                                                 fastHalfLife=0.19, slowHalfLife=2.16))
        run = lambda r: types.SimpleNamespace(res=r, isSum=False, fractions=lambda: 1, alphaBeta=lambda t=None: 2.47)  # noqa: E731
        cfg = dict(alphaBetaRatio=2.47, partitionCoefficient=0.98, fastRepairHalfLife=0.19, slowRepairHalfLife=2.16)
        fixed = module.calculateBed(13.0, 40.0 / 60, 40.0 / 60 + 11 * 6.0 / 3600, 12, cfg)
        self.assertAlmostEqual(output.bedrockValue(run(res), 'BRa9', 13.0), fixed, places=12)            # no treatMin
        self.assertAlmostEqual(output.bedrockValue(run(dict(res, treatMin=40.0 + 11 * 0.1)), 'BRa9', 13.0), fixed, places=12)
        self.assertLess(output.bedrockValue(run(dict(res, treatMin=60.0)), 'BRa9', 13.0), fixed)

    def testRegions(self):
        import tempfile
        from bedmap.planrun import writeRegions
        with tempfile.TemporaryDirectory() as out:
            d = os.path.join(out, 'plans', 'P-001_a__physicsTmr10'); os.makedirs(d)
            x = np.arange(1000, dtype=np.float32)
            dose = np.where(x < 100, 20.0 + x / 100, np.where(x >= 900, 15.0, 2.0)).astype(np.float32)
            np.save(os.path.join(d, 'dose.npy'), dose); np.save(os.path.join(d, 'bed.npy'), 2 * dose)
            writeJson(dict(mode='leksell', shape=[10, 10, 10], leksellOrigin=[95.0, 95.0, 95.0], spacing=1.0), os.path.join(d, 'grid.json'))
            writeJson(dict(plan='P-001:a', pseudonym='P-001', profile='physicsTmr10', settings=dict(alphaBeta=2.47), nShots=1,
                           treatmentDate='2022-01-01'), os.path.join(d, 'summary.json'))
            np.savez(os.path.join(d, 'far.npz'), dose=np.full(20, 0.5, np.float32), bed=np.full(20, 0.6, np.float32))
            meta = [dict(label='rtss:a', name='a', role='target', key='rtss:a', source='', contourMm3=100.0, rx=20.0, rxIso=50.0),
                    dict(label='rtss:b', name='b', role='target', key='rtss:b', source='', contourMm3=100.0, rx=15.0, rxIso=50.0),
                    dict(label='rtss:*Skull', name='*Skull', role='skull', key='rtss:*Skull', source='', contourMm3=np.nan, rx=None, rxIso=None)]
            arrays = dict(f0=np.arange(100), c0=np.zeros(0, int), f1=np.arange(900, 1000), c1=np.zeros(0, int),
                          f2=np.arange(1000), c2=np.arange(10))
            writeRegions(d, meta, withShares(arrays), 1.0, 8.0, 'far.npz')
            run = output.runs(out)[0]
            v = lambda c: output.value(run, c)                                            # noqa: E731
            self.assertAlmostEqual(v('Vol_head'), (1000 + 80) / 1000)
            self.assertAlmostEqual(v('Vol_nontgt'), (800 + 80) / 1000)
            self.assertAlmostEqual(v('Vol_tgt'), 0.2)
            self.assertAlmostEqual(v('Dmean_tgt1'), float(dose[:100].mean()), places=5)
            self.assertAlmostEqual(v('IntDose_head'), float((dose.sum() + 10 * 8 * 0.5) / 1e6), places=9)
            self.assertAlmostEqual(v('D0p01cc_tgt1'), float(np.sort(dose[:100])[-10]), places=5)
            self.assertAlmostEqual(v('BEDmax_tgt2'), 30.0, places=5)
            self.assertEqual(v('nTargets'), 2); self.assertEqual(v('Rx_tgt'), 15.0)
            self.assertAlmostEqual(v('Coverage_tgt1'), 1.0); self.assertAlmostEqual(v('TVPIV_tgt2'), 0.1)
            self.assertAlmostEqual(v('PIV_tgt1'), 0.1)
            self.assertAlmostEqual(v('PIV_tgt'), 0.2)
            self.assertAlmostEqual(v('PIV_tgt2'), 0.2)                                  # b's 15 Gy isodose takes in a's voxels
            self.assertAlmostEqual(v('PIVsplit_tgt2'), 0.1)                             # split: only those nearer to b
            self.assertAlmostEqual(v('CIpaddick_tgt2'), 0.5); self.assertAlmostEqual(v('CIpaddickSplit_tgt2'), 1.0)
            # target a: 100 voxels of 20.00-20.99 Gy (Rx 20); the 10 Gy isodose also takes b's 100 voxels of 15 Gy
            self.assertAlmostEqual(v('PIV50_tgt1'), 0.2); self.assertAlmostEqual(v('GIpaddick_tgt1'), 2.0)
            self.assertAlmostEqual(v('CIrtog_tgt1'), 1.0); self.assertAlmostEqual(v('Selectivity_tgt1'), 1.0)
            self.assertAlmostEqual(v('HIrtog_tgt1'), 20.99 / 20, places=5); self.assertAlmostEqual(v('QoC_tgt1'), 1.0)
            reff = lambda cc: (3 * cc / (4 * np.pi)) ** (1 / 3)                         # noqa: E731  (cm)
            self.assertAlmostEqual(v('CGI_tgt1'), (100 * 0.1 / 0.1 + 100 - 100 * ((reff(0.2) - reff(0.1)) - 0.3)) / 2, places=6)
            self.assertAlmostEqual(v('BEDRx_tgt1'), 20 + 400 / 2.47, places=9)
            self.assertIsNone(v('BEDmean_tgt1_t1'))                                      # _t only in a sum
            self.assertIsNone(v('Protraction_head'))                                      # part of it below the floor
            with self.assertRaises(ValueError):
                output.value(run, 'Dmean_t1')
            run.close()                                                                   # the memory maps (Windows keeps files open)


class TargetNumbers(unittest.TestCase):
    """The user's target numbers: given ones stay, the rest fill the free numbers in list order; one number, one target."""

    def testNumbers(self):
        from bedmap.structures import targetNumbers
        self.assertEqual(targetNumbers([None, None, None]), [1, 2, 3])
        self.assertEqual(targetNumbers([None, 1, None]), [2, 1, 3])
        self.assertEqual(targetNumbers([1, 1, None]), [1, 1, 2])

    def testMergeAndCurrentRoles(self):
        import tempfile
        from bedmap import structures
        from bedmap.planrun import writeRegions
        with tempfile.TemporaryDirectory() as out:
            d = os.path.join(out, 'plans', 'P-001_a__physicsTmr10'); os.makedirs(d)
            dose = np.where(np.arange(1000) < 100, 20.0, np.where(np.arange(1000) >= 900, 15.0, 2.0)).astype(np.float32)
            np.save(os.path.join(d, 'dose.npy'), dose); np.save(os.path.join(d, 'bed.npy'), 2 * dose)
            writeJson(dict(mode='leksell', shape=[10, 10, 10], leksellOrigin=[95.0, 95.0, 95.0], spacing=1.0), os.path.join(d, 'grid.json'))
            writeJson(dict(plan='P-001:a', pseudonym='P-001', profile='physicsTmr10', settings=dict(alphaBeta=2.47), nShots=1), os.path.join(d, 'summary.json'))
            np.savez(os.path.join(d, 'far.npz'), dose=np.zeros(0, np.float32), bed=np.zeros(0, np.float32))
            meta = [dict(label='rtss:a', name='a', role='target', key='rtss:a', source='', contourMm3=100.0, rx=20.0, rxIso=50.0),
                    dict(label='rtss:b', name='b', role='target', key='rtss:b', source='', contourMm3=100.0, rx=15.0, rxIso=50.0),
                    dict(label='rtss:c', name='c', role='other', key='rtss:c', source='', contourMm3=100.0, rx=None, rxIso=None)]
            writeRegions(d, meta, withShares(dict(f0=np.arange(100), c0=np.zeros(0, int), f1=np.arange(900, 1000), c1=np.zeros(0, int),
                                                  f2=np.arange(100, 200), c2=np.zeros(0, int))), 1.0, 8.0, 'far.npz')
            v = lambda c: output.value(output.runs(out)[0], c)                                 # noqa: E731
            self.assertAlmostEqual(v('Vol_tgt1'), 0.1); self.assertAlmostEqual(v('Vol_tgt2'), 0.1); self.assertEqual(v('nTargets'), 2)
            structures.saveRoles(out, {'P-001:a': {'rtss:a': dict(role='target', target=1), 'rtss:b': dict(role='target', target=1),
                                                   'rtss:c': dict(role='oar')}})
            self.assertAlmostEqual(v('Vol_tgt1'), 0.2)                                         # a and b form one target
            self.assertIsNone(v('Vol_tgt2')); self.assertEqual(v('nTargets'), 1)
            self.assertAlmostEqual(v('Vol_oar1'), 0.1)                                         # c became an organ at risk, no new run
            self.assertIn('roles changed after the run', v('flags'))


class TpsValues(unittest.TestCase):
    """_gp columns come from the plan's run with profile gp (the RTDOSE as it is): no BED, nothing of a region the
    RTDOSE grid cuts; and the plan status tells exported, approved and possibly draft plans apart."""

    def testGpColumns(self):
        import tempfile
        from bedmap.planrun import writeRegions
        meta = [dict(label='rtss:a', name='a', role='target', key='rtss:a', source='', contourMm3=100.0, rx=20.0, rxIso=50.0),
                dict(label='rtss:*Skull', name='*Skull', role='skull', key='rtss:*Skull', source='', contourMm3=np.nan, rx=None, rxIso=None)]
        arrays = dict(f0=np.arange(100), c0=np.zeros(0, int), f1=np.arange(1000), c1=np.zeros(0, int))
        with tempfile.TemporaryDirectory() as out:
            for profile, scale in (('physicsTmr10', 1.0), ('gp', 0.9)):
                d = os.path.join(out, 'plans', f'P-001_a__{profile}'); os.makedirs(d)
                dose = (scale * np.where(np.arange(1000) < 100, 20.0, 2.0)).astype(np.float32)
                np.save(os.path.join(d, 'dose.npy'), dose)
                if profile != 'gp':
                    np.save(os.path.join(d, 'bed.npy'), 2 * dose)
                writeJson(dict(mode='leksell', shape=[10, 10, 10], leksellOrigin=[95.0, 95.0, 95.0], spacing=1.0), os.path.join(d, 'grid.json'))
                writeJson(dict(plan='P-001:a', pseudonym='P-001', profile=profile, settings=dict(alphaBeta=2.47), nShots=1,
                               planStatus='Exported'), os.path.join(d, 'summary.json'))
                np.savez(os.path.join(d, 'far.npz'), dose=np.zeros(0, np.float32), bed=np.zeros(0, np.float32))
                m = [dict(x, cutByGrid=(x['role'] == 'skull')) for x in meta] if profile == 'gp' else meta
                writeRegions(d, m, withShares(arrays), 1.0, 8.0, 'far.npz')
            runs = {r.res['profile']: r for r in output.runs(out)}
            v = output.value
            self.assertAlmostEqual(v(runs['physicsTmr10'], 'Dmean_tgt1'), 20.0, places=5)
            self.assertAlmostEqual(v(runs['physicsTmr10'], 'Dmean_tgt1_gp'), 18.0, places=5)
            self.assertAlmostEqual(v(runs['gp'], 'Dmean_tgt1'), 18.0, places=5)
            self.assertIsNone(v(runs['physicsTmr10'], 'BEDmean_tgt1_gp'))                   # the RTDOSE has no BED
            self.assertIsNone(v(runs['physicsTmr10'], 'Dmean_head_gp'))                     # the RTDOSE grid cuts the head
            self.assertAlmostEqual(v(runs['physicsTmr10'], 'Dmean_head'), 3.8, places=5)
            self.assertEqual(v(runs['physicsTmr10'], 'planStatus'), 'Exported')
            with self.assertRaises(ValueError):
                metrics.parse('BEDmean_tgt1_t1_gp')
            if bed.findBedrock(name='bedrockApproximatedBed')[0] is not None:     # BEDROCK's A9 and eq. 27, by hand
                r = runs['physicsTmr10']
                r.res.update(beamOnMin=60.0, nShots=4, intervalSeconds=6.0)
                k, x = 2.47, 1 / 1.98
                mu = np.log(2) / np.array([0.19, 2.16])

                def f(m, t):
                    return (2 / (m * t)) * (1 - (1 - np.exp(-m * t)) / (m * t))
                D, d, T, tt = 18.0, 4.5, 1 + 3 * 6 / 3600, 0.25
                a9 = sum(w * D * (1 + (D - d) / k * f(m, T) + d / k * f(m, tt)) for w, m in zip((x, 1 - x), mu))
                ss = D + D ** 2 / k * (f(mu[0], 1.0) + 0.98 * f(mu[1], 1.0)) / 1.98
                self.assertAlmostEqual(v(r, 'Dmean_tgt1_gp_BRa9'), a9, places=9)
                self.assertAlmostEqual(v(r, 'Dmean_tgt1_gp_BRss'), ss, places=9)
                self.assertAlmostEqual(v(r, 'Dmean_tgt1_gp_BRa9SFED'), 0.5 * k * (np.sqrt(1 + 4 * a9 / k) - 1), places=9)
                self.assertLess(v(r, 'Dmean_tgt1_gp_BRssSFED'), 18.0)                  # protraction: below the dose
                self.assertGreater(v(r, 'Dmean_tgt1_BRa9'), v(r, 'Dmean_tgt1_gp_BRa9'))     # 20 Gy against 18
            for bad in ('Vol_tgt1_BRa9', 'BEDmean_tgt1_BRss', 'Dmean_tgt1_BRa9_gp'):
                with self.assertRaises(ValueError):
                    metrics.parse(bad)
            for r in list(runs.values()) + [output.gpRun(runs['physicsTmr10'])]:
                r.close()

    def testPlanStatus(self):
        from bedmap.inventory import planStatus
        from bedmap.inventory import suspect
        self.assertEqual(planStatus(dict(planState='5'), 'APPROVED'), 'Exported')
        self.assertEqual(planStatus(dict(planState='2'), 'APPROVED'), 'Draft/Anonymized (RTPLAN approved)')
        self.assertEqual(planStatus(dict(planState='2'), 'UNAPPROVED'), 'Draft/Anonymized (RTPLAN not-approved)')
        self.assertEqual(planStatus(dict(planState='2')), 'Draft/Anonymized (RTPLAN missing)')
        self.assertFalse(suspect('Exported') or suspect('Draft/Anonymized (RTPLAN approved)'))
        self.assertTrue(suspect('Draft/Anonymized (RTPLAN missing)'))


class Helpers(unittest.TestCase):
    """Small pieces: the wheel on every platform, the notification modes, the agreement slope, fractions, isodose names."""

    def testComparisonNumbersByHand(self):
        """The step-5 statistics against numbers worked out by hand: Dice of the 50 % isodose, the band medians, the
        equivalent shift of a Dice, the pauses of both models."""
        from bedmap import delivery
        grid = np.zeros(40); grid[0:10] = 1.0                       # the reference's 50 % isodose: voxels 0-9
        engine = np.zeros(40); engine[5:15] = 1.0                   # the engine's: 5-14, five in common
        self.assertAlmostEqual(compare.dice(engine, grid), 2 * 5 / 20)
        g = np.linspace(1.0, 10.0, 50)
        b = compare.bands(1.1 * g, g)
        self.assertTrue(all(abs(v - 0.1) < 1e-12 for v in b.values()), b)
        self.assertTrue(all(abs(v) < 1e-12 for v in compare.bands(1.1 * g, g, scale=1 / 1.1).values()))
        r = 5.0; vol = 4 / 3 * np.pi * r ** 3                       # two spheres of radius r, 2 mm apart: their Dice
        d = 2.0; dice = (4 * r + d) * (2 * r - d) ** 2 / (16 * r ** 3)
        self.assertAlmostEqual(compare.equivalentShift(dice, vol), d, places=9)
        self.assertTrue(np.isnan(compare.equivalentShift(0.0, vol)))
        shots = [dict(isoLeksell=p) for p in ([100, 100, 100], [110, 100, 100], [110, 120, 105])]
        self.assertTrue(np.allclose(delivery.pauses(shots, 'fixed', 6.0), 6.0 / 3600))
        self.assertTrue(np.allclose(delivery.pauses(shots, 'couch', overheadSeconds=3.0, couchSpeed=10.0),
                                    np.array([3 + 10 / 10, 3 + 20 / 10, 3]) / 3600))     # the couch moves its axes together

    def testWheel(self):
        import types
        gui = guiModule(self)
        E = lambda **k: types.SimpleNamespace(**dict(dict(state=0, num='??', delta=0, type='MouseWheel'), **k))   # noqa: E731
        self.assertEqual(gui.wheelSteps(E(delta=-120)), ('y', 1))                 # Windows, one notch down
        self.assertEqual(gui.wheelSteps(E(delta=2)), ('y', -2))                   # macOS, small steps
        self.assertEqual(gui.wheelSteps(E(num=5, type='ButtonPress')), ('y', 1))  # X11
        self.assertEqual(gui.wheelSteps(E(num=4, state=1, type='ButtonPress')), ('x', -1))   # X11 with Shift: sideways

    def testWindowSettingsFile(self):
        import importlib.util
        spec = importlib.util.spec_from_file_location('bedmapCli', os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'bedmap.py'))
        cli = importlib.util.module_from_spec(spec); spec.loader.exec_module(cli)
        s = cli.windowSettings({'gammaCriteria': '2,1 3,1', 'gpu': True, 'outHtml': True, 'outNrrd': False, 'language': 'tr'})
        self.assertEqual(s['gammaCriteria'], ['2,1', '3,1'])
        self.assertIsNone(s['gpu'])                          # a ticked GPU: the GPU when there is one
        self.assertEqual(s['outputs'], ['html'])
        self.assertEqual(s['reportLanguage'], 'tr')
        self.assertEqual(cli.windowSettings({'gamma': False, 'gpu': False})['gammaCriteria'], [])
        self.assertIs(cli.windowSettings({'gpu': False})['gpu'], False)
        from bedmap import guiCommon, planrun
        self.assertEqual(set(guiCommon.DEFAULTS) - set(planrun.SETTINGS), cli.WINDOW_KEYS)     # the window's own keys
        import json
        saved = cli.windowSettings(json.loads(json.dumps(guiCommon.DEFAULTS)))   # the window's file as it saves it runs
        saved.pop('profiles')
        planrun.checkSettings(saved)
        self.assertNotIn('calibrationGyPerMin', saved)                          # an empty field: no calibration
        c = cli.windowSettings({'calibrationGyPerMin': '3,125', 'calibrationDate': ' 2001-02-03 '})
        self.assertEqual((c['calibrationGyPerMin'], c['calibrationDate']), (3.125, '2001-02-03'))
        with self.assertRaises(SystemExit):
            cli.windowSettings({'calibrationGyPerMin': 'x'})

    def testWindowReadsOnlyItsSettings(self):
        """A key of the settings file the window does not have is not read, so not saved again."""
        import json
        from bedmap import gui
        with tempfile.TemporaryDirectory() as d:
            path = os.path.join(d, 'settings.json')
            with open(path, 'w', encoding='utf-8') as f:
                json.dump({'notASetting': 'x', 'alphaBeta': 3.0}, f)
            keep, gui.SETTINGS_FILE = gui.SETTINGS_FILE, path
            try:
                s = gui.loadSettings()
            finally:
                gui.SETTINGS_FILE = keep
        self.assertNotIn('notASetting', s)
        self.assertEqual(s['alphaBeta'], 3.0)

    def testScriptCommandQuoting(self):
        from bedmap import notify
        cmd = notify.scriptCommand(r'C:\dir with spaces\notify me.bat', 'test', 'say "hi"')
        self.assertEqual(cmd, 'cmd /s /c ""C:\\dir with spaces\\notify me.bat" "test" "say \'hi\'""')
        self.assertEqual(notify.scriptCommand('/a b/n.sh', 'done', 'm'), ['sh', '/a b/n.sh', 'done', 'm'])

    def testRunSummaries(self):
        import tempfile
        from bedmap import files
        with tempfile.TemporaryDirectory() as d:
            for name, text in (('A__p', '{"maxDose": 1}'), ('B__p.partial', '{"maxDose": 2}'), ('C__p', '{bad'),
                               ('D__p.running', None)):
                os.makedirs(os.path.join(d, 'plans', name))
                if text is not None:
                    with open(os.path.join(d, 'plans', name, 'summary.json'), 'w', encoding='utf-8') as f:
                        f.write(text)
            got = [(folder, s['maxDose']) for folder, _, s in files.runSummaries(d)]
        self.assertEqual(got, [('A__p', 1)])

    def testNotifyModes(self):
        from bedmap import notify
        self.assertTrue(notify.wanted('verbose', 'plan') and notify.wanted('silent', 'done') and notify.wanted('silent', 'input'))
        self.assertFalse(notify.wanted('silent', 'plan') or notify.wanted('off', 'done'))
        self.assertFalse(notify.send('verbose', 'done', 'x'))                        # no topic, no script: nothing sent
        self.assertEqual(notify.topicUrl('abc'), 'https://ntfy.sh/abc')

    def testSlope(self):
        from bedmap import agreement
        xs = [2020.0, 2021.0, 2022.0, 2023.0, 2024.0]
        s = agreement.slopeStats(xs, [1.0, 2.0, 3.0, 4.0, 5.0])
        self.assertAlmostEqual(s['ols'][0], 1.0); self.assertAlmostEqual(s['ols'][1], 1.0); self.assertAlmostEqual(s['theilSen'][0], 1.0)
        self.assertIsNone(agreement.slopeStats(xs[:2], [1.0, 2.0]))
        self.assertEqual(agreement.outliers(list(zip(xs, [99.0, 99.2, 92.0, 99.1, 99.3], 'abcde')), 'gamma21'), [2])

    def testFractionsAndIsodoseNames(self):
        from bedmap import sessions
        self.assertEqual(bed.bedInstant(18.0, 2.47), 18.0 + 18.0 ** 2 / 2.47)
        self.assertAlmostEqual(bed.bedInstant(27.0, 2.47, 3), 3 * (9.0 + 81.0 / 2.47))
        m = sessions.ISODOSE_NAME.match('*Plan1_TgtA_18.0Gy@50%')
        self.assertEqual((m.group('plan'), m.group('gy')), ('Plan1', '18.0'))
        self.assertIsNone(sessions.ISODOSE_NAME.match('AVM1'))


class EdgeCases(unittest.TestCase):
    """Edge cases that need no patient data: one-slice stacks, shot pairing, prescriptions, quantiles, the clock,
    shared locks, fractions, the shipped catalogue, the wheel, the Linux desktop entry, the window texts in both
    languages."""

    def testSingleSliceStackHasNoFrame(self):
        regs = {'dsa': dict(sopInstanceUids=['1'], matrix=np.eye(4).tolist()),
                't2': dict(sopInstanceUids=['1', '2', '3'], matrix=np.eye(4).tolist())}
        plan = dict(registrations=regs, volumes=[dict(stack='dsa')], key='k', case='c')
        self.assertEqual(lgp.defaultStack(plan), 't2')              # the single slice is never the frame
        plan['registrations'] = {'dsa': regs['dsa']}
        self.assertEqual(lgp.defaultStack(plan), 'dsa')             # the last resort ...
        with self.assertRaises(ValueError):                         # ... which gives no frame: planrun takes the RTPLAN's
            lgp.leksellToDicom(plan)

    def testShotPairingIsOneFunction(self):
        from bedmap import delivery
        rng = np.random.default_rng(2)
        L = rng.uniform(80, 120, (6, 3)); minutes = rng.uniform(1, 5, 6)
        plan = dict(shots=[dict(isoLeksell=list(x), minutes=float(m)) for x, m in zip(L, minutes)])
        perm = rng.permutation(6)
        D = L[perm] * [1, -1, -1] + [10.0, 20.0, 30.0]
        shots = [dict(isoDicom=list(D[i]), minutes=float(minutes[perm][i])) for i in range(6)]
        self.assertEqual(delivery.pairByTime(plan['shots'], shots), [int(np.flatnonzero(perm == i)[0]) for i in range(6)])
        M, residual = lgp.affineFromShots(plan, shots)
        self.assertLess(residual, 1e-6)
        self.assertTrue(np.allclose(M[:3, 3], [10, 20, 30]))

    def testPrescriptionMinWithMissingIsodose(self):
        run = output.Run('x', 'y', res={})
        run.structures = lambda: [{}, {}]
        run.regionIndex = lambda t: ('union', [0, 1])
        run.structureRx = lambda i: [(18.0, None), (18.0, 50.0)][i]
        self.assertEqual(run.prescription('tgt'), (18.0, None))        # the lowest Rx; None beside it is no error

    def testQuantilesStayInsideTheData(self):
        s = agreement.stats([0.99, 1.0])
        self.assertTrue(s['lo'] <= s['q1'] <= s['median'] <= s['q3'] <= s['hi'])
        self.assertAlmostEqual(agreement.year('2024-07-01'), 2024 + 182 / 366)
        self.assertAlmostEqual(agreement.year('2023-07-01'), 2023 + 181 / 365)

    def testAwakeClockRunsWithTheWallClock(self):
        import time
        from bedmap.arrays import awakeSeconds
        a, w = awakeSeconds(), time.time()
        time.sleep(0.3)
        self.assertAlmostEqual(awakeSeconds() - a, time.time() - w, delta=0.05)     # awake: the two agree

    def testStoreLocksAreSharedPerFolder(self):
        import tempfile
        with tempfile.TemporaryDirectory() as d:
            self.assertIs(coreg.Store(d).lock, coreg.Store(os.path.join(d, '.')).lock)
            self.assertIsNot(coreg.Store(d).lock, coreg.Store(os.path.join(d, 'other')).lock)

    def testOrderSensitivityIsPerFraction(self):
        """The sensitivity to the delivery order compares one fraction with one fraction: the course (n x) cancels."""
        rng = np.random.default_rng(1)
        d = rng.gamma(2.0, 2.0, (4, 500)); T = rng.uniform(0.5, 4, 4) / 60; P = np.full(4, 6 / 3600)
        b1 = bed.bed(d, T, P); b2 = bed.bed(d[::-1], T, P)
        one = np.median(100 * (b2 / b1 - 1))
        self.assertLess(abs(one), 5.0)                  # the pipeline's own comparison: EndToEnd (1 and 3 fractions alike)

    def testMetricsMarkdownIsTheShippedFile(self):
        with open(os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'docs', 'metrics.md'), encoding='utf-8') as f:
            self.assertEqual(f.read(), metrics.markdown('en'))

    def testWheelFractionOfANotch(self):
        import types
        gui = guiModule(self)
        root = types.SimpleNamespace(tk=types.SimpleNamespace(call=lambda *a: 'win32'))
        ev = types.SimpleNamespace(type='38', delta=30, num=None, state=0)
        self.assertEqual(gui.wheelKind(ev, root), 'partial')         # a quarter of a notch on a precision touchpad
        self.assertEqual(gui.wheelSteps(ev)[1] * gui.ROWS['partial'], -0.75)
        ev.delta = 120
        self.assertEqual(gui.wheelKind(ev, root), 'notch')

    def testDesktopEntry(self):
        import tempfile
        gui = guiModule(self)
        awkward = '/home/a b/$x `y` "z" 100% \\w/BEDMAP.sh'
        value = gui.desktopExec(awkward).replace('\\\\', '\\')            # undo the string-value escaping
        self.assertTrue(value.startswith('"') and value.endswith('"'))
        inner, out, i = value[1:-1].replace('%%', '%'), '', 0                # then the quoting rules of Exec
        while i < len(inner):
            out += inner[i + 1] if inner[i] == '\\' else inner[i]
            i += 2 if inner[i] == '\\' else 1
        self.assertEqual(out, awkward)
        with tempfile.TemporaryDirectory() as d:
            path = gui.desktopEntry(d)
            with open(path, encoding='utf-8') as f:
                text = f.read()
            self.assertIn('StartupWMClass=Bedmap', text)
            self.assertIn('bedmapMark.png', text)
            stamp = os.path.getmtime(path)
            os.utime(path, (stamp - 100, stamp - 100))
            gui.desktopEntry(d)                                                  # the same text: not written again
            self.assertEqual(os.path.getmtime(path), stamp - 100)
            gui.removeDesktopEntry(d)                                            # the setting turned off
            self.assertFalse(os.path.exists(path))
            with open(path, 'w', encoding='utf-8') as f:                         # a file someone else made stays
                f.write('[Desktop Entry]\nName=BEDMAP\n')
            gui.removeDesktopEntry(d)
            self.assertTrue(os.path.exists(path))

    def testFractionsInArchivesOfTheirOwn(self):
        import tempfile
        row = lambda p, k, f: dict(pseudonym=p, key=k, named=True, session=dict(t=1, s=1, f=f))     # noqa: E731
        inv = dict(plans=[row('P-001', 'a', 1), row('P-002', 'f1', 1), row('P-002', 'f2', 2), row('P-002', 'f3', 3)])
        with tempfile.TemporaryDirectory() as out:
            self.assertEqual(sessions.fractionSiblings(inv, out, inv['plans'][0]), [])      # one archive: the course
            self.assertEqual(sessions.fractionSiblings(inv, out, inv['plans'][2]), ['P-002:f1', 'P-002:f3'])

    def testStartersPython(self):
        import tempfile
        gui = guiModule(self)
        with tempfile.TemporaryDirectory() as d:
            keep = gui.PYTHON_FILE
            gui.PYTHON_FILE = os.path.join(d, 'bedmap', 'python')
            try:
                self.assertEqual(gui.chosenPython(), '')
                self.assertEqual(gui.choosePython(sys.executable), '')
                self.assertEqual(gui.chosenPython(), sys.executable)
                missing = gui.missingPackages(sys.executable)                # this Python runs the tests: nothing core missing
                self.assertIsInstance(missing, list)
                self.assertFalse(set(missing) & {'numpy', 'scipy', 'pandas', 'pydicom', 'tkinter'})
                self.assertIsNone(gui.missingPackages(os.path.join(d, 'no-python')))
                gui.choosePython('')
                self.assertFalse(os.path.exists(gui.PYTHON_FILE))
            finally:
                gui.PYTHON_FILE = keep

    def testContourInsideAContourIsAHole(self):
        square = lambda h, z: np.array([[-h, -h, z], [h, -h, z], [h, h, z], [-h, h, z]], float)     # noqa: E731
        m = dicomrt.ContourMask([square(10, 0), square(4, 0), square(10, 2), square(4, 2)])
        self.assertAlmostEqual(m.volumeMm3, (400 - 64) * 2)                     # the inner square taken away; the planes
                                                                                # 2 mm apart, nothing beyond them
        self.assertEqual(m.inside(np.array([[0, 0, 0], [7, 0, 0], [12, 0, 0]], float)).tolist(), [False, True, False])

    def testOneFrameRtdose(self):
        from pydicom.dataset import Dataset
        ds = Dataset()
        ds.ImageOrientationPatient = [1, 0, 0, 0, 1, 0]; ds.PixelSpacing = [2, 2]; ds.ImagePositionPatient = [0, 0, 0]
        ds.SliceThickness = 2.5
        self.assertAlmostEqual(dicomrt.gridGeometry(ds)[1][2, 0], 2.5)                # no GridFrameOffsetVector at all
        ds.GridFrameOffsetVector = [0]
        self.assertAlmostEqual(dicomrt.gridGeometry(ds)[1][2, 0], 2.5)
        ds.GridFrameOffsetVector = [0, 1, 3]
        with self.assertRaises(ValueError):                                     # frames not evenly spaced
            dicomrt.gridGeometry(ds)

    def testPseudonymDicomHasNoIdentity(self):
        import tempfile
        import pydicom
        from pydicom.dataset import Dataset
        from bedmap import export
        src = Dataset()
        src.PatientName, src.PatientID, src.PatientBirthDate, src.PatientSex = 'Doe^Jane', '12345', '19700101', 'F'
        src.StudyInstanceUID, src.FrameOfReferenceUID = '1.2.3', '1.2.4'
        src.StudyDate, src.StudyTime, src.StudyID, src.AccessionNumber = '20240101', '101010', 'S1', 'A99'
        src.ReferringPhysicianName, src.StudyDescription = 'Smith^John', 'GK head'
        with tempfile.TemporaryDirectory() as d:
            for patient in ('pseudonym', 'source'):
                p = os.path.join(d, patient + '.dcm')
                export.writeRtdose(p, np.ones((2, 3, 4)), np.zeros(3), np.eye(3), src, 'BEDMAP dose', 'Physical dose',
                                   patient=patient, pseudonym='P-001')
                ds = pydicom.dcmread(p)
                self.assertEqual((ds.StudyInstanceUID, ds.FrameOfReferenceUID), ('1.2.3', '1.2.4'))
                self.assertIn('RESEARCH ONLY', ds.SeriesDescription); self.assertIn('RESEARCH ONLY', ds.DoseComment)
                values = [str(ds.get(t, '')) for t in export.PATIENT_TAGS[2:] + export.STUDY_TAGS]
                if patient == 'pseudonym':
                    self.assertEqual((str(ds.PatientName), ds.PatientID), ('P-001', 'P-001'))
                    self.assertEqual(values, [''] * len(values))                # present (type 2) and empty
                else:
                    self.assertEqual((str(ds.PatientName), ds.PatientID, ds.AccessionNumber), ('Doe^Jane', '12345', 'A99'))

    def testWindowTextsInBothLanguages(self):
        gui = guiModule(self)
        self.assertEqual(sorted(set(gui.TEXT['en']) ^ set(gui.TEXT['tr'])), [])

    def testGammaExact(self):
        """Exact gamma (dose linear on tetrahedra) against the closed form for a linear dose shifted along an oblique
        gradient, on an anisotropic grid; and a steep edge shifted by 0.2 mm, which a 0.5 mm lattice fails and the exact
        gamma passes everywhere."""
        x = np.arange(-8, 9.0); X, Y, Z = np.meshgrid(x, x, x, indexing='ij')
        M = np.diag([0.8, 1.0, 1.25])
        G = 50 + 3 * X * 0.8 + 4 * Y                       # 5 Gy/mm along (0.6, 0.8, 0) in mm
        E = G - 5 * 0.3
        ref = np.array(np.nonzero((np.abs(X) < 5) & (np.abs(Y) < 5) & (np.abs(Z) < 5)))
        d = np.linspace(-1, 1, 200001)
        closed = np.min(((1.5 - 5 * d) / 2) ** 2 + d ** 2)  # 2 Gy, 1 mm
        g2 = compare._simplexDistance2(E, M, ref, G[tuple(ref)], np.full(ref.shape[1], 2.0), 1.0, 2, np.array(E.shape))
        self.assertTrue(np.allclose(g2, closed, atol=1e-9))
        self.assertTrue(np.all(compare.gammaExact(E, G, M, ref, [(0.02, 1.0)], [100.0])[0] <= 1.0))
        edge = lambda s: 100 / (1 + np.exp((np.abs(X - s) - 4) / 0.6))     # noqa: E731
        G, E = edge(0.0), edge(0.2)
        ref = np.array(np.nonzero(G > 10)); g0 = G[tuple(ref)]
        lattice = compare.gammaSquares(E, G, np.eye(3), ref, [(0.02, 1.0)], [g0], 2.0, 0.5)[0]
        exact = compare.gammaExact(E, G, np.eye(3), ref, [(0.02, 1.0)], [g0])[0]
        self.assertTrue(np.mean(lattice <= 1) < 0.9 and np.all(exact <= 1.0))

    def testHeadGridCoversTheHead(self):
        """The 2 mm head grid spans the head surface itself, also where it reaches past z = 210."""
        from bedmap import planrun
        theta, phi = np.linspace(0, 180, 37), np.arange(-180, 180, 10.0)
        r = np.full((len(theta), len(phi)), 95.0); r[theta < 60] = 140.0        # a long neck: polar angle from +z, inferior
        lo, hi = planrun.farBox(skull.RadialSurface(theta, phi, r, skull.FRAME_CENTRE.copy()))
        self.assertTrue(np.all(lo <= skull.FRAME_CENTRE - 95) and hi[2] >= skull.FRAME_CENTRE[2] + 140)
        self.assertTrue(np.allclose(np.mod(lo, planrun.FAR_SPACING), 0))

    def testSavedShots(self):
        """Each shot's dose saved at both levels reads back onto the computed voxels; other settings or other voxels are
        refused (a recomputation would mix doses)."""
        import tempfile
        from bedmap import planrun
        rng = np.random.default_rng(3)
        near = rng.random(500) < 0.6
        hasBed = near & (rng.random(500) < 0.3)
        doses = rng.random((4, int(near.sum()))).astype(np.float32)
        far, key = rng.random((4, 7)).astype(np.float32), dict(plan='P-1:a', version='x')
        with tempfile.TemporaryDirectory() as d:
            planrun.saveShots(d, 'shots', doses, near, hasBed, far, doses.sum(axis=0), key)
            got = planrun.loadShots(d, key, near)
            self.assertTrue(np.array_equal(got['shots'], doses) and np.array_equal(got['columns'], np.arange(near.sum())))
            self.assertTrue(np.array_equal(got['far'], far))
            planrun.saveShots(d, 'shotsBed', doses, near, hasBed, far, doses.sum(axis=0), key)
            got = planrun.loadShots(d, key, near)
            self.assertTrue(np.array_equal(got['shots'], doses[:, hasBed[near]]))
            self.assertTrue(np.array_equal(np.flatnonzero(near)[got['columns']], np.flatnonzero(hasBed)))
            self.assertTrue(np.array_equal(got['nearDose'], doses.sum(axis=0)))
            with self.assertRaisesRegex(RuntimeError, 'version'):
                planrun.loadShots(d, dict(key, version='y'), near)
            other = near.copy(); other[np.flatnonzero(~near)[0]] = True
            with self.assertRaisesRegex(RuntimeError, 'computed voxels'):
                planrun.loadShots(d, key, other)

    def testTissues(self):
        """A structure takes its own tissue, else its role's; an unknown name takes the run's constants (the run says so); a
        tissue gives its constants, the run's own the settings'."""
        from bedmap import planrun
        S = dict(planrun.SETTINGS, tissues={'met': dict(alphaBeta=10.0, partition=0.98, fastHalfLife=0.19, slowHalfLife=2.16)},
                 targetTissue='met', oarTissue='')
        self.assertEqual(planrun.tissueOf(dict(role='target'), S), 'met')
        self.assertEqual(planrun.tissueOf(dict(role='oar'), S), '')
        self.assertEqual(planrun.tissueOf(dict(role='oar', tissue='met'), S), 'met')
        self.assertEqual(planrun.tissueOf(dict(role='target', tissue='nerve'), S), '')      # unknown: the run's own (flagged)
        self.assertEqual(planrun.tissueConstants(S, 'met')['alphaBeta'], 10.0)
        self.assertEqual(planrun.tissueConstants(S, '')['alphaBeta'], S['alphaBeta'])
        self.assertEqual(planrun.tissueMapName('met a'), 'bed_tissue_met_a')

    def testTurkishSentences(self):
        """The sentences the inventory, the runs and the sums write (in English, into their files) reach the Turkish
        window in Turkish; every shipped profile has a Turkish title."""
        from bedmap.guiText import engineText
        flags = ['frame: the indicator rods were measured and wait for a look (Data tab, Check frames): the plan runs once '
                 'they are confirmed or rejected',
                 'no archive: sectors from P-1.csv; frame: rotation from the MR indicator rods (confirmed); centred on the '
                 "shots (no x, y, z in the sectors table); calibration from the RTPLAN focus dose rates unless the unit's "
                 'dose rate is set',
                 '3 fractions: dose and BED are the totals (n x one fraction, full repair between them)',
                 'one fraction in an archive of its own: dose and BED of this fraction, the session sum gives the course',
                 'Draft/Anonymized (RTPLAN not-approved): may be a draft; check it is the treated plan',
                 'no archive: sectors, SSI radii and delivery order from the tables beside the export',
                 '3 fractions on 2024-01-01, 2024-01-02, 2024-01-03 (CBCT dates), each with the shot times of its day: dose '
                 'and BED are the totals of the course (BED with full repair between fractions)',
                 'one fraction of a course (fractions in archives of their own, with P-1:a, P-1:b): dose and BED of this '
                 'fraction; the session sum gives the course',
                 'the 12 Gy and the SFED 8 Gy isodoses reach the edge of the RTDOSE grid: the volumes above (PIV50, V12, the '
                 'SFED volumes) are too small',
                 'TPS values: the RTDOSE export as it is (no engine, no BED); only the RTDOSE grid is covered',
                 'the total over treatments is an upper bound: the LQ model has no long-term tissue recovery']
        english = re.compile(r'\b(the|of|and|with|from|to|is|are|no|each|this|its|frame|fractions?|dose|rods|sectors|radii|'
                             r'order|values|archive|draft|check)\b')
        for f in flags:
            self.assertEqual(english.findall(engineText(f, 'tr').replace('*Skull', '')), [], f)
        self.assertEqual(engineText(flags[2], 'en'), flags[2])
        for name in profiles.available():
            p = profiles.load(name)
            self.assertNotEqual(p.titleTr, p.title, name)


class OutputNames(unittest.TestCase):
    """Column names are SPSS variable names and parse back to their quantity, number, region and treatment."""

    def testNames(self):
        keys = [c['key'].replace('{x}', '12') for c in metrics.CATALOG]
        self.assertTrue(all(metrics.validSpss(k) for k in keys))
        self.assertEqual(len({k.upper() for k in keys}), len(keys))          # SPSS ignores case
        for e in metrics.EXAMPLES:
            self.assertTrue(metrics.validSpss(e)); metrics.parse(e)
        r = metrics.parse('D0p03cc_oar2')
        self.assertEqual((r['entry']['key'], r['x'], r['region']), ('D{x}cc', 0.03, 'oar2'))
        self.assertEqual(metrics.parse('BEDmean_tgt1_t2')['treatment'], 2)
        for bad in ('V12Gy', 'D0.1cc_oar1', 'nShots_head', 'Rx_oar1'):
            with self.assertRaises(ValueError):
                metrics.parse(bad)


class Maps(unittest.TestCase):
    def testSparseIsTheFullMap(self):
        """A map written compact reads back bit for bit (zeros, -0, NaN and float32 as they are), and a folder turns
        from one form into the other and back without a change."""
        import tempfile
        from bedmap import maps
        rng = np.random.default_rng(2)
        v = (rng.gamma(1.0, 3.0, 50000) * (rng.random(50000) > 0.8)).astype(np.float32)
        v[[3, 7]] = [-0.0, np.nan]
        with tempfile.TemporaryDirectory() as d:
            maps.save(d, 'dose', v)
            self.assertTrue(maps.isSparse(d, 'dose'))
            self.assertEqual(maps.load(d, 'dose').tobytes(), v.tobytes())
            self.assertEqual(maps.convert(d, False), ['dose'])
            self.assertEqual(sorted(os.listdir(d)), ['dose.npy'])
            self.assertEqual(np.load(os.path.join(d, 'dose.npy')).tobytes(), v.tobytes())
            maps.convert(d, True)
            self.assertEqual(maps.load(d, 'dose').tobytes(), v.tobytes())
            self.assertIsNone(maps.load(d, 'bed'))


GOLDEN = os.path.join(os.path.dirname(os.path.abspath(__file__)), 'golden')


def goldenPlan(engine=None):
    """The numbers of a small synthetic plan: four shots (4, 8 and 16 mm, one with a blocked sector) in an 80 mm sphere,
    on a 24^3 grid of 1.5 mm; each shot's dose (on the CPU, or on `engine`), the BED in a given order, a gamma search
    and weighted statistics."""
    from bedmap import compare
    th, ph = np.linspace(0, 180, 181), -180 + np.arange(360.0)
    head = skull.RadialSurface(th, ph, np.full((181, 360), 80.0), skull.FRAME_CENTRE.copy())
    prof = profiles.load('physicsTmr10')
    n, h = 24, 1.5
    ax = (np.arange(n) - n / 2) * h
    pts = skull.FRAME_CENTRE + np.stack(np.meshgrid(ax, ax, ax, indexing='ij'), -1).reshape(-1, 3)
    shots = [([4] * 8, (0, 0, 0), 1.2), ([8] * 8, (6, -3, 2), 0.8), ([16] * 8, (-5, 4, -4), 0.5),
             ([4, 8, 16, 16, 4, 8, 16, 0], (2, 7, 5), 1.0)]                     # sectors 1-8
    doses = []
    for sectors, off, minutes in shots:
        iso = skull.FRAME_CENTRE + np.array(off, float)
        d = (engine.shotDose(pts, iso, sectors, 3.0, head, prof) * minutes if engine is not None else
             dose.shotDose(pts, iso, sectors, 3.0, head, prof, minutes=minutes))
        doses.append(d.sum(axis=0))
    doses = np.array(doses, np.float32)
    total = doses.sum(axis=0)
    T = np.array([s[2] for s in shots]) / 60.0 * 2.0          # beam-on hours at half the calibration rate
    P = np.full(len(shots), 8.0 / 3600)
    order = np.array([2, 0, 3, 1])
    sel = total >= 0.5
    bedValues = bed.bed(np.asfortranarray(doses[:, sel][order]), T[order], P[order])
    G = total.reshape(n, n, n).astype(float)
    E = np.roll(G, 1, axis=0) * 1.01                          # the 'engine' dose: shifted by a voxel, 1 % higher
    M = np.diag([h] * 3)
    ref = np.array(np.nonzero(G > 0.01 * G.max()))
    g0 = G[tuple(ref)]
    compare.searchOnGpu(False)             # the CPU searches in double precision
    gam =compare.gammaSquares(E, G, M, ref, [(0.03, 2.0), (0.02, 1.0), (0.02, 1.0)], [G.max(), g0, g0], 2.0, 0.5)
    exact = compare.gammaExact(E, G, M, ref, [(0.03, 2.0), (0.02, 1.0), (0.02, 1.0)], [G.max(), g0, g0])
    stats = dicomrt.weightedStats(np.r_[total, total[::7]], np.r_[np.full(len(total), h ** 3), np.full(len(total[::7]), 8.0)],
                                  levels=(10, 12))
    out = dict(doses=doses, bed=bedValues, gamma=np.array(gam), gammaExact=np.array(exact),
               stats=np.array([stats[k] for k in sorted(stats)], float))
    return out


class GoldenValues(unittest.TestCase):
    """The numbers of goldenPlan against tests/golden/*.npz: on the machine that wrote a file (its numpy, system and,
    for the GPU, the card are stored) to the last bit, so that a change meant to leave the numbers as they are must
    pass it; on any other machine within OTHER_MACHINE of the same numbers, never skipped: an unknown CPU or GPU is
    held to them too.  The tolerances come from the cross-platform test with room to spare: CPUs differ by up to
    6.5e-7 (arm64 against x86-64; gamma 3e-5 absolute), GPUs by up to 2.3e-4 of the dose.  A change that alters the
    numbers on purpose writes the files again: BEDMAP_WRITE_GOLDEN=1."""

    OTHER_MACHINE = {'cpu': (1e-5, 1e-4), 'gpu': (1e-3, 1e-3)}      # rtol, atol as a share of the largest value

    def check(self, name, values, device=''):
        path = os.path.join(GOLDEN, name)
        stamp = f'numpy {np.__version__}, {sys.platform}, {device}'
        if os.environ.get('BEDMAP_WRITE_GOLDEN') == '1':
            os.makedirs(GOLDEN, exist_ok=True)
            np.savez_compressed(path, stamp=np.array(stamp), **values)
        with np.load(path) as g:
            exact = str(g['stamp']) == stamp
            rtol, share = self.OTHER_MACHINE['gpu' if device else 'cpu']
            for k, v in values.items():
                with self.subTest(k):
                    if exact:
                        self.assertTrue(np.array_equal(g[k], v, equal_nan=True), f'{k} changed')
                    else:
                        ref = np.asarray(g[k], float)
                        big = float(np.nanmax(np.abs(ref))) if ref.size and np.isfinite(ref).any() else 0.0
                        np.testing.assert_allclose(v, ref, rtol=rtol, atol=share * big, equal_nan=True,
                                                   err_msg=f'{k}: against the values of {g["stamp"]}')

    def testCpu(self):
        self.check('cpu.npz', goldenPlan())

    def testCpuFast(self):
        """The fast CPU mode (single precision, coarser skull entry grid) within 1e-4 of the reference, on a head with
        a grid (RadialSurface) and on the sphere of the golden plan."""
        n, h = 16, 2.0
        ax = (np.arange(n) - n / 2) * h
        pts = skull.FRAME_CENTRE + np.stack(np.meshgrid(ax, ax, ax, indexing='ij'), -1).reshape(-1, 3)
        th, ph = np.linspace(0, 180, 181), -180 + np.arange(360.0)
        r = 78.0 + 4.0 * np.cos(np.radians(th))[:, None] * np.sin(np.radians(2 * ph))[None, :]
        prof = profiles.load('physicsTmr10')
        for head in (skull.RadialSurface(th, ph, r, skull.FRAME_CENTRE.copy()), skull.SphereCylinder(80.0, lowestRingDeg=90.0)):
            for sectors in ([8] * 8, [16, 8, 4, 0, 16, 8, 4, 16]):
                ref = dose.shotDose(pts, skull.FRAME_CENTRE + 3.0, sectors, 3.0, head, prof).sum(axis=0)
                fast = dose.shotDose(pts, skull.FRAME_CENTRE + 3.0, sectors, 3.0, head, prof, fast=True).sum(axis=0)
                m = ref >= 0.1 * ref.max()
                self.assertEqual(fast.dtype, np.float32)
                self.assertLess(np.abs(fast[m] / ref[m] - 1).max(), 1e-4)

    def testGpu(self):
        from bedmap import wgpuEngine
        if not wgpuEngine.available():
            missing(self, 'no GPU: ' + wgpuEngine.whyNot())
        self.check('gpu.npz', {k: v for k, v in goldenPlan(wgpuEngine.engine()).items()}, wgpuEngine.adapterName())


def writeRtplan(path, isoDicom, minutes, uid='1.2.826.0.1.3680043.2.1125.9.1', rates=None, fractions=1):
    """A minimal TPS-like RTPLAN: one beam per shot (isocentre, beam-on minutes, focus dose rate), gamma 90."""
    import pydicom
    from pydicom.dataset import Dataset, FileMetaDataset
    from pydicom.sequence import Sequence
    ds = Dataset()
    ds.file_meta = FileMetaDataset()
    ds.file_meta.MediaStorageSOPClassUID = '1.2.840.10008.5.1.4.1.1.481.5'; ds.file_meta.MediaStorageSOPInstanceUID = uid
    ds.file_meta.TransferSyntaxUID = pydicom.uid.ExplicitVRLittleEndian
    ds.SOPClassUID, ds.SOPInstanceUID, ds.Modality = '1.2.840.10008.5.1.4.1.1.481.5', uid, 'RTPLAN'
    ds.PatientID, ds.RTPlanLabel, ds.RTPlanDate, ds.FrameOfReferenceUID = 'T1', 'Test', '20240102', uid + '.9'
    ds.ApprovalStatus = 'APPROVED'
    beams, refs = [], []
    for n, (iso, m) in enumerate(zip(isoDicom, minutes, strict=True), 1):
        cp = Dataset(); cp.IsocenterPosition = [float(x) for x in iso]; cp.DoseRateSet = float(rates[n - 1] if rates else 3.0)
        b = Dataset(); b.BeamNumber = n; b.FinalCumulativeMetersetWeight = float(m); b.ControlPointSequence = Sequence([cp])
        b.ReferencedPatientSetupNumber = 1
        beams.append(b)
        rb = Dataset(); rb.ReferencedBeamNumber = n; rb.BeamMeterset = float(m); rb.BeamDose = 1.0
        rb.BeamDoseSpecificationPoint = [float(x) for x in iso]
        refs.append(rb)
    ds.BeamSequence = Sequence(beams)
    fg = Dataset(); fg.ReferencedBeamSequence = Sequence(refs); fg.NumberOfFractionsPlanned = int(fractions)
    ds.FractionGroupSequence = Sequence([fg])
    fix = Dataset(); fix.FixationDevicePitchAngle = 90.0
    ps = Dataset(); ps.PatientSetupNumber = 1; ps.FixationDeviceSequence = Sequence([fix])
    ds.PatientSetupSequence = Sequence([ps])
    ds.save_as(path, enforce_file_format=True)
    return uid


class IndependentChecks(unittest.TestCase):
    """Pieces of the engine against independent computations: closed forms, brute force, a numerical integral."""

    def testSsiSurfaceSmoothThroughThePoints(self):
        """The skull from 24 SSI radii passes through every measured radius, has no kinks between them (the second
        difference along a meridian stays small), and is the sphere when the radii are equal (to the spline's own
        departure from a circle through 8 points, under 0.05 mm; equal radii take the exact SphereCylinder)."""
        rng = np.random.default_rng(1)
        radii = {'r00': 95.0, **{f'r{ring}{col}': float(80 + rng.uniform(-8, 8)) for ring in (1, 2, 3, 4) for col in range(8)}}
        m = skull.SsiModel(radii)
        for k, v in radii.items():
            ring, col = int(k[1]), int(k[2])
            self.assertAlmostEqual(float(m.radiusAt(skull.RING_POLAR_DEG[ring] if ring else 0.0, 45.0 * col)), v, places=8)
        t = np.linspace(0.0, skull.RING_POLAR_DEG[4], 500)
        self.assertLess(float(np.abs(np.diff(m.radiusAt(t, np.full_like(t, 10.0)), 2)).max()), 0.05)
        flat = skull.SsiModel({k: 80.0 for k in radii})
        self.assertLess(float(np.abs(flat.radiusAt(t, np.full_like(t, 10.0)) - 80.0).max()), 0.05)

    def testSphereEntryClosedForm(self):
        """The whole-sphere head: the entry of a ray from a source outside is the near root of |S + t b - c| = R."""
        sphere = skull.SphereCylinder(80.0, lowestRingDeg=90.0)
        rng = np.random.default_rng(3)
        S = sphere.centre + np.array([0.0, 380.0, -120.0])
        pts = sphere.centre + rng.uniform(-40, 40, (50, 3))
        t = sphere.entryDistance(S, pts)
        b = (pts - S) / np.linalg.norm(pts - S, axis=1)[:, None]
        sc = S - sphere.centre
        q = b @ sc
        np.testing.assert_allclose(t, -q - np.sqrt(q * q - (sc @ sc - 80.0 ** 2)), rtol=0, atol=1e-9)

    def testGammaRotation(self):
        """Gamma 90 leaves the cone as it is; 70 and 110 turn it about x by -20 and +20 degrees and undo each other."""
        np.testing.assert_allclose(dose.gammaRotation(90.0), np.eye(3), atol=1e-15)
        for g in (70.0, 110.0):
            R = dose.gammaRotation(g)
            np.testing.assert_allclose(R @ R.T, np.eye(3), atol=1e-15)
            np.testing.assert_allclose(R @ [1.0, 0.0, 0.0], [1.0, 0.0, 0.0], atol=1e-15)
            self.assertAlmostEqual(np.degrees(np.arccos(R[1, 1])), 20.0, places=10)
        np.testing.assert_allclose(dose.gammaRotation(70.0) @ dose.gammaRotation(110.0), np.eye(3), atol=1e-15)

    def testShortestPathAgainstEveryOrder(self):
        """Nine shots (beyond the exhaustive search of eight): the heuristic path is the shortest of all 9! orders."""
        import itertools
        from bedmap import delivery
        rng = np.random.default_rng(11)
        for _ in range(3):
            P = rng.uniform(-15, 15, (9, 3))
            length = lambda o: float(np.linalg.norm(np.diff(P[list(o)], axis=0), axis=1).sum())   # noqa: E731
            D = np.linalg.norm(P[:, None] - P[None, :], axis=2)
            best = min(sum(D[a, b] for a, b in zip(o, o[1:])) for o in itertools.permutations(range(9)) if o[0] < o[-1])
            self.assertAlmostEqual(length(delivery.shortestOpenPath(P)), best, places=9)

    def testSearchReach(self):
        """The corners of the exact search block: 3 cubes of 1 mm for 3 mm, one for 1 mm, the longest axis counts."""
        self.assertAlmostEqual(compare.searchReach(np.eye(3), 3.0), 3 * np.sqrt(3), places=12)
        self.assertAlmostEqual(compare.searchReach(np.eye(3), 1.0), np.sqrt(3), places=12)
        self.assertAlmostEqual(compare.searchReach(np.diag([0.5, 0.5, 1.0]), 2.0), np.sqrt(2 * 2.0 ** 2 + 4.0 ** 2), places=12)

    def testDistanceToAgreementSkipsDoseNotComputed(self):
        """E 2 % above G everywhere it is computed: no agreement anywhere; a band of zeros (dose not computed, as a
        TPS grid outside its voxels) makes a false one next to it, NaN does not."""
        G = np.ones((9, 9, 9)); E = 1.02 * G
        ref = np.array([[4], [4], [4]])
        zero, nan = E.copy(), E.copy()
        zero[:, :, 7:] = 0.0; nan[:, :, 7:] = np.nan
        self.assertTrue(np.isinf(compare.distanceToAgreement(E, G, np.eye(3), ref, reach=3.0)[0]))
        self.assertLessEqual(compare.distanceToAgreement(zero, G, np.eye(3), ref, reach=3.0)[0], 3.0)
        self.assertTrue(np.isinf(compare.distanceToAgreement(nan, G, np.eye(3), ref, reach=3.0)[0]))

    def testBedAgainstNumericalIntegral(self):
        """bed() against the Lea-Catcheside integral done numerically on a 0.5 s grid (no code shared with bed.py):
        BED = D + (2 / (alpha/beta)) sum over the components of their weight x integral of Ddot(t) Ddot(s) exp(-mu
        (t - s)) for s < t, the fast component weighted 1 / (1 + c), the slow c / (1 + c)."""
        rng = np.random.default_rng(5)
        dt = 0.5 / 3600.0
        for _ in range(4):
            n = int(rng.integers(2, 6))
            doses = rng.uniform(1.0, 8.0, n); minutes = rng.uniform(1.0, 20.0, n); gaps = rng.uniform(0.0, 600.0, n) / 3600.0
            ab, c, hf, hs = 2.47, 0.98, 0.19, 2.16
            rate = []
            for d, m, g in zip(doses, minutes, gaps):
                k = int(round(m / 60.0 / dt))
                rate += [d / (k * dt)] * k + [0.0] * int(round(g / dt))
            rate = np.array(rate)
            steps = [int(round(m / 60.0 / dt)) * dt for m in minutes]          # the shots as the grid holds them
            q = 0.0
            for mu, w in ((np.log(2) / hf, 1 / (1 + c)), (np.log(2) / hs, c / (1 + c))):
                carried, total, e = 0.0, 0.0, np.exp(-mu * dt)
                for r in rate:                          # trapezoid in s, exact decay over each step
                    total += r * (carried * e + 0.5 * r * dt) * dt
                    carried = carried * e + r * dt
                q += w * total
            expect = doses.sum() + 2.0 / ab * q
            got = float(bed.bed(doses.reshape(n, 1), np.array(steps), gaps, ab, c, hf, hs)[0])
            self.assertLess(abs(got / expect - 1), 2e-4)

    def testPrescriptionSurface(self):
        """rxsurface: the area weights of the crossings of a spherical dose on an anisotropic grid give the sphere's area,
        and two shots with the same dose share everywhere on it give no spread, no gap to the BED of the mean dose and
        the prescription on average."""
        from bedmap import rxsurface
        steps = (0.8, 1.0, 1.3)
        axes = [np.arange(-14.0, 14.0 + 1e-9, h) for h in steps]
        X, Y, Z = np.meshgrid(*axes, indexing='ij')
        R, rx = 8.0, 12.0
        D = rx * np.exp(-(X ** 2 + Y ** 2 + Z ** 2 - R ** 2) / 50.0)        # equal to rx on the sphere of radius R
        i0, i1, t, w, area = rxsurface.surfacePoints(D.ravel(), D.shape, steps, None, rx)
        self.assertLess(abs(area / (4 * np.pi * R ** 2) - 1), 0.01)
        self.assertLessEqual(len(t), rxsurface.MAX_POINTS)
        doses = np.full((2, len(t)), rx / 2.0)
        row = rxsurface.summarise(doses, w, area, lambda d: bed.bed(d, np.array([0.1, 0.1]), np.array([0.0, 0.0]),
                                                                       2.47, 0.98, 0.19, 2.16), 1, rx)
        self.assertAlmostEqual(row['spreadPct'], 0.0, places=9)
        self.assertAlmostEqual(row['meanGapPct'], 0.0, places=9)
        self.assertAlmostEqual(row['doseCheckPct'], 0.0, places=9)


class WithoutArchive(unittest.TestCase):
    """A plan from its DICOM-RT export and the sectors / SSI tables beside it (dicomplan.py)."""

    def testCalibrationSetting(self):
        """The unit's calibration from the settings: both or neither, decayed with the Co-60 half-life."""
        from bedmap import planrun
        self.assertIsNone(planrun.calibrationFromSettings({}))
        self.assertEqual(planrun.calibrationFromSettings(dict(calibrationGyPerMin='3.5', calibrationDate='2020-01-01')),
                         (3.5, '2020-01-01'))
        for bad in (dict(calibrationGyPerMin=3.5), dict(calibrationDate='2020-01-01'), dict(calibrationGyPerMin=3.5, calibrationDate='1.1.2020'),
                    dict(calibrationGyPerMin=0, calibrationDate='2020-01-01')):
            with self.assertRaises(ValueError):
                planrun.calibrationFromSettings(bad)
        plan = dict(calibrationGyPerMin=3.5, calibrationDate='2020-01-01', treatmentDate='2025-04-01')    # 1917 days
        self.assertAlmostEqual(planrun.treatmentDayRate(plan), 3.5 * 0.5 ** (1917 / (5.26 * 365.25)), places=12)
    ISO = [(10.0, -20.0, 5.0), (14.0, -18.0, 2.0), (8.0, -25.0, 9.0)]
    MINUTES = [2.5, 1.25, 3.0]

    def folder(self, d, xyz=True, order=None, sectors=None):
        from bedmap import dicomplan
        writeRtplan(os.path.join(d, 'RP_test.dcm'), self.ISO, self.MINUTES)
        L = np.array(self.ISO) @ dicomplan.ALIGNED + np.array([90.0, 110.0, 95.0])     # an aligned frame, shifted
        rows = sectors or [[16, 16, 0, 8, 8, 8, 8, 8], [4] * 8, [8, 4, 8, 4, 8, 4, 8, 4]]
        with open(os.path.join(d, 'RP_test.sectors.csv'), 'w', encoding='utf-8') as f:
            f.write('beam,' + ','.join(f'sector{s}' for s in range(1, 9)) + (',x,y,z' if xyz else '') + (',order' if order else '') + '\n')
            for n, e in enumerate(rows, 1):
                f.write(f'{n},' + ','.join(map(str, e)) + (',' + ','.join(f'{v:.3f}' for v in L[n - 1]) if xyz else '')
                        + (f',{order[n - 1]}' if order else '') + '\n')
        return L

    def testPlanFromTables(self):
        import tempfile
        from bedmap import delivery, dicomplan
        with tempfile.TemporaryDirectory() as d:
            L = self.folder(d, order=[2, 3, 1])
            plan = dicomplan.buildPlan(os.path.join(d, 'RP_test.dcm'), os.path.join(d, 'RP_test.sectors.csv'))
            self.assertEqual(plan['source'], 'dicom')
            self.assertLess(plan['frameResidualMm'], 1e-6)
            L2D = np.array(plan['leksellToDicom'])
            for s, iso in zip(plan['shots'], self.ISO, strict=True):
                self.assertTrue(np.allclose(L2D[:3, :3] @ np.array(s['isoLeksell']) + L2D[:3, 3], iso, atol=1e-6))
            self.assertTrue(np.allclose(np.array([s['isoLeksell'] for s in plan['shots']]), L, atol=1e-3))
            self.assertEqual(plan['shots'][0]['collimator'], [16, 16, 0, 8, 8, 8, 8, 8])
            self.assertEqual(plan['shots'][0]['sectors'], [16, 16, 0, 8, 8, 8, 8, 8])
            self.assertEqual(delivery.deliveryOrder(plan, 'table'), [2, 0, 1])          # order column 2, 3, 1
            self.assertEqual((plan['treatmentDate'], plan['nFractions']), ('2024-01-02', 1))

    def testAlignedFrameWithoutCoordinates(self):
        import tempfile
        from bedmap import dicomplan
        with tempfile.TemporaryDirectory() as d:
            self.folder(d, xyz=False)
            plan = dicomplan.buildPlan(os.path.join(d, 'RP_test.dcm'), os.path.join(d, 'RP_test.sectors.csv'))
            L2D = np.array(plan['leksellToDicom'])
            self.assertTrue(np.allclose(L2D[:3, :3], dicomplan.ALIGNED))
            self.assertTrue(np.allclose(np.mean([s['isoLeksell'] for s in plan['shots']], axis=0), 100.0))
            with open(os.path.join(d, 'RP_test.ssi.csv'), 'w', encoding='utf-8') as f:
                f.write('ring,column,radiusMm\n0,0,80\n')
            with self.assertRaises(dicomplan.TableError):              # SSI radii need the Leksell coordinates
                dicomplan.buildPlan(os.path.join(d, 'RP_test.dcm'), os.path.join(d, 'RP_test.sectors.csv'),
                                    os.path.join(d, 'RP_test.ssi.csv'))

    def testTableErrors(self):
        import tempfile
        from bedmap import dicomplan
        bad = {'a sector of 6 mm': 'beam,' + ','.join(f'sector{s}' for s in range(1, 9)) + '\n1,6,4,4,4,4,4,4,4\n',
               'a beam twice': 'beam,' + ','.join(f'sector{s}' for s in range(1, 9)) + '\n1,4,4,4,4,4,4,4,4\n1,8,8,8,8,8,8,8,8\n',
               'x, y, z for some shots': 'beam,' + ','.join(f'sector{s}' for s in range(1, 9)) + ',x,y,z\n1,4,4,4,4,4,4,4,4,1,2,3\n2,4,4,4,4,4,4,4,4,,,\n',
               'order not 1..n': 'beam,' + ','.join(f'sector{s}' for s in range(1, 9)) + ',order\n1,4,4,4,4,4,4,4,4,1\n2,4,4,4,4,4,4,4,4,3\n',
               'every sector blocked': 'beam,' + ','.join(f'sector{s}' for s in range(1, 9)) + '\n1,0,0,0,0,0,0,0,0\n',
               'no sector8': 'beam,' + ','.join(f'sector{s}' for s in range(1, 8)) + '\n1,4,4,4,4,4,4,4\n'}
        with tempfile.TemporaryDirectory() as d:
            for what, text in bad.items():
                p = os.path.join(d, 'x.sectors.csv')
                with open(p, 'w', encoding='utf-8') as f:
                    f.write(text)
                with self.assertRaises(dicomplan.TableError, msg=what):
                    dicomplan.readSectors(p)
            p = os.path.join(d, 'x.ssi.csv')
            with open(p, 'w', encoding='utf-8') as f:
                f.write('ring;column;radiusMm\n1;0;80\n')                 # semicolons; no vertex
            with self.assertRaises(dicomplan.TableError):
                dicomplan.readSsi(p)
            with open(p, 'w', encoding='utf-8') as f:
                f.write('ring;column;radiusMm\n0;0;82\n1;3;79.5\n')
            self.assertEqual(dicomplan.readSsi(p), {None: {'r00': 82.0, 'r13': 79.5}})

    def testInventoryAndBeamCheck(self):
        import tempfile
        from bedmap import dicomplan
        with tempfile.TemporaryDirectory() as d:
            data, out = os.path.join(d, 'data'), os.path.join(d, 'out')
            os.makedirs(data)
            self.folder(data)
            inv = inventory.build(data, out, log=lambda *a: None)
            row = inv['plans'][0]
            self.assertEqual((row['source'], row['nShots'], row['archive']), ('dicom', 3, ''))
            self.assertIn('no SSI table and no exported *Skull', row['flags'])
            plan = inventory.planFor(row, inv)
            self.assertEqual(len(plan['shots']), 3)
            with open(os.path.join(data, 'RP_test.sectors.csv'), 'a', encoding='utf-8') as f:
                f.write('7,4,4,4,4,4,4,4,4,1,2,3\n')                      # a beam the RTPLAN does not have
            with self.assertRaises(dicomplan.TableError):
                inventory.planFor(row, inv)

    def testFrameSources(self):
        from bedmap import dicomplan
        iso = np.array(self.ISO)
        L = iso @ dicomplan.ALIGNED + np.array([90.0, 110.0, 95.0])
        self.assertGreater(dicomplan.shotAngleError(L), dicomplan.SHOT_ANGLE_DEG)        # shots a few mm apart: rotation unsure
        T, _, res, src, need = dicomplan.frameOf(iso, L)
        self.assertEqual((src, need), ('aligned', True)); self.assertLess(res, 1e-9)
        a = np.radians(1.5)
        tilt = np.array([[1, 0, 0], [0, np.cos(a), -np.sin(a)], [0, np.sin(a), np.cos(a)]]) @ dicomplan.ALIGNED
        T, note, _, src, _ = dicomplan.frameOf(iso, L, rodRotation=tilt)          # the rods' rotation, the shots' position
        self.assertEqual(src, 'rods'); self.assertTrue(np.allclose(T[:3, :3], tilt))
        self.assertTrue(np.allclose(T[:3, :3] @ L.mean(axis=0) + T[:3, 3], iso.mean(axis=0)))
        wide = np.array([[60.0, 80, 90], [140, 90, 110], [100, 140, 100], [95, 70, 130]])
        D = wide @ tilt.T + np.array([-100.0, 20, 40])
        self.assertLess(dicomplan.shotAngleError(wide), dicomplan.SHOT_ANGLE_DEG)
        T, _, res, src, need = dicomplan.frameOf(D, wide, rodRotation=dicomplan.ALIGNED)   # spread shots win over the rods
        self.assertEqual((src, need), ('shots', False)); self.assertTrue(np.allclose(T[:3, :3], tilt, atol=1e-6))

    def testRodsOfASyntheticIndicator(self):
        """Four vertical rods of an MR indicator, tilted 4 degrees about the DICOM y axis (the largest tilt in VS-SEG), as
        blurred dots on 60 axial slices: the fit finds the tilt and the 190 mm between the plates."""
        import pydicom
        from pydicom.dataset import Dataset, FileMetaDataset
        from bedmap import frameRods
        a = np.radians(4.0); u = np.array([np.sin(a), 0.0, np.cos(a)])          # rod direction
        rods = [np.array([x, y, 0.0]) for x in (-95.0, 95.0) for y in (-60.0, 60.0)]
        slices = []
        for k in range(60):
            z = -60.0 + 2.0 * k
            im = np.zeros((256, 206), np.uint16); im[70:190, 55:151] = 300            # a head; the rods 7.5 mm from the edges
            for p in rods:
                q = p + u * (z - p[2]) / u[2]
                col, row = q[0] + 102.5, q[1] + 127.5
                rr, cc = np.mgrid[int(row) - 3:int(row) + 4, int(col) - 3:int(col) + 4]     # a blurred dot, as in an image
                im[rr, cc] = np.maximum(im[rr, cc], 3000 * np.exp(-((rr - row) ** 2 + (cc - col) ** 2) / (2 * 0.8 ** 2))).astype(np.uint16)
            ds = Dataset(); ds.file_meta = FileMetaDataset(); ds.file_meta.TransferSyntaxUID = pydicom.uid.ExplicitVRLittleEndian
            ds.Rows, ds.Columns, ds.BitsAllocated, ds.BitsStored, ds.HighBit = 256, 206, 16, 16, 15
            ds.PixelRepresentation, ds.SamplesPerPixel, ds.PhotometricInterpretation = 0, 1, 'MONOCHROME2'
            ds.PixelSpacing, ds.ImageOrientationPatient = [1.0, 1.0], [1, 0, 0, 0, 1, 0]
            ds.ImagePositionPatient = [-102.5, -127.5, z]; ds.PixelData = im.tobytes()
            slices.append(ds)
        fit = frameRods.frameOfSeries(slices)
        self.assertIsNotNone(fit)
        self.assertAlmostEqual(fit['angleFromDicomDeg'], 4.0, delta=0.2)
        self.assertAlmostEqual(fit['plateSeparationMm'], 190.0, delta=1.0)
        self.assertEqual(fit['nRods'], 4)

    def testTablesInPlaceOfTheArchive(self):
        import tempfile
        from bedmap import dicomplan
        with tempfile.TemporaryDirectory() as d:
            self.folder(d, order=[3, 1, 2])
            rtShots = dicomrt.readShots(__import__('pydicom').dcmread(os.path.join(d, 'RP_test.dcm')))
            plan = dict(shots=[dict(minutes=m, sectors=[16] * 8, collimator=[16] * 8, blocked=[False] * 8)
                               for m in reversed(self.MINUTES)], skullRadii={'r00': 70.0})
            row = dict(rtplanSop='1.2.826.0.1.3680043.2.1125.9.1', sectorsTable=os.path.join(d, 'RP_test.sectors.csv'), ssiTable='')
            done = dicomplan.applyTables(plan, row, rtShots, log=lambda *a: None)
            self.assertEqual(done, ['sectors', 'delivery order'])
            self.assertEqual(plan['shots'][2]['collimator'], [16, 16, 0, 8, 8, 8, 8, 8])     # paired by beam-on time
            self.assertEqual(plan['skullRadii'], {'r00': 70.0})



class TableSanity(unittest.TestCase):
    """The shipped dose tables against defects a plot would show: PKS's beam tables smooth and falling in the focal
    plane from 60 to 180 mm (no runaway tail), and the ray engine's depth table without steps along the beam near the
    beam edge (one table resolution there)."""

    def testPsiFarTail(self):
        import glob
        folder = os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'bedmap', 'data', 'pks')
        files = sorted(glob.glob(os.path.join(folder, 'psi_c*_r*.npz')))
        self.assertEqual(len(files), 15)
        for f in files:
            with np.load(f) as T:
                r = T['coarse_rho']
                for E in ('1.1732', '1.3325'):
                    p = T[f'coarse_psi_{E}']; v = p[p.shape[0] // 2]
                    bands = np.array([v[(r >= a) & (r < a + 10)].mean() for a in range(60, 180, 10)])
                    self.assertTrue(np.all(bands > 0), f'{os.path.basename(f)} {E}: Psi zero before 180 mm')
                    step = np.maximum(bands[1:] / bands[:-1], bands[:-1] / bands[1:]).max()
                    self.assertLess(step, 2.5, f'{os.path.basename(f)} {E}: Psi jumps x{step:.2f} between 10 mm bands')
                    self.assertLessEqual(bands[-1] / bands[0], 1.5, f'{os.path.basename(f)} {E}: Psi grows outward')

    def testPolyenergeticKernels(self):
        """PKS's kernels per collimator and line: present on every grid, each mix's TERMA weights summing to one with
        the line's own energy carrying 85-95 % of it, the short kernel the same energy on both grids (0.5 %), and the
        whole kernel's energy (short + long within the coarse cube) the same for the three collimators within 2 %."""
        folder = os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'bedmap', 'data', 'pks')
        with open(os.path.join(folder, 'index.json'), encoding='utf-8') as f:
            index = json.load(f)
        with np.load(os.path.join(folder, 'kernels.npz')) as z:
            whole = {}
            for c in (4, 8, 16):
                for E in ('1.1732', '1.3325'):
                    rec = index['spectrum'][f'c{c}_{E}']['energiesWeights']
                    w = np.array([x[1] for x in rec])
                    self.assertAlmostEqual(float(w.sum()), 1.0, places=9)
                    self.assertAlmostEqual(rec[-1][0], float(E), places=4)
                    self.assertTrue(0.85 < w[-1] < 0.95, f'{c} mm {E}: the line carries {w[-1]:.3f}')
                    sc, sf = (float(z[f'short_{g}_c{c}_{E}'].sum(dtype=float)) for g in ('coarse', 'fine'))
                    self.assertLess(abs(sc / sf - 1), 0.005, f'{c} mm {E}: short kernels {sc:.4f} / {sf:.4f}')
                    whole[(c, E)] = sc + float(z[f'long_coarse_c{c}_{E}'].sum(dtype=float))
            for E in ('1.1732', '1.3325'):
                v = [whole[(c, E)] for c in (4, 8, 16)]
                self.assertLess(max(v) / min(v) - 1, 0.02, f'{E}: whole kernels {v}')

    def testDepthTableSmooth(self):
        for name in ('physicsTmr10', 'microDiamondDerived', 'filmDerived'):
            d = profiles.readFile(os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'profiles', name + '.json'))['table']['depth']
            r = np.array(d['rMm'])
            for c in ('4', '8', '16'):
                C = np.array(d[c])[:, r <= 20.0]
                jump = float(np.abs(np.diff(C, axis=0)).max())
                self.assertLess(jump, 0.08, f'{name} {c} mm: C changes by {jump:.3f} between depth rows near the beam edge')


class PksSkin(unittest.TestCase):
    """pks.skinFactor: the skin correction times the electrons' table by the depth under a head's surface, 1 deeper
    than the tables and outside the head, each table off on its own."""

    def testFactor(self):
        from bedmap import pks
        th, ph = np.linspace(0, 180, 181), -180 + np.arange(360.0)
        head = skull.RadialSurface(th, ph, np.full((181, 360), 80.0), skull.FRAME_CENTRE.copy())
        dens = type('D', (), {})(); dens.head = head
        u = np.array([0.0, 0.6, 0.8])
        depth = np.array([0.1, 0.3, 1.1, 2.9, 3.0, 10.0, -1.0])
        P = skull.FRAME_CENTRE + (80.0 - depth)[:, None] * u
        f = pks.skinFactor(dens, P)
        self.assertTrue(np.allclose(f[:4], pks.SKIN_FACTOR[[0, 1, 4, 11]] * pks.ELECTRON_FACTOR[[0, 1, 4, 11]], atol=1e-6))
        self.assertAlmostEqual(float(f[4]), float(pks.ELECTRON_FACTOR[12]), places=6)      # 3.0 mm: electrons only
        self.assertTrue(np.all(f[5:] == 1.0))
        try:
            pks.ELECTRONS['on'] = False
            self.assertTrue(np.allclose(pks.skinFactor(dens, P)[:4], pks.SKIN_FACTOR[[0, 1, 4, 11]], atol=1e-6))
            pks.SKIN['on'] = False
            self.assertTrue(np.all(pks.skinFactor(dens, P) == 1.0))
        finally:
            pks.SKIN['on'] = True; pks.ELECTRONS['on'] = True


class PksBoundary(unittest.TestCase):
    """bedmap/pksBoundary.py on one 16 mm beam in the 80 mm water sphere (skipped without a GPU for PKS): the change
    removes dose only, leaves the focus (the calibration point) within 0.1 %, takes 3 to 15 % off at 70 mm from the
    axis in the focal plane, and gives the same numbers on a second call (its own seed)."""

    def testSphere(self):
        from bedmap import pks, pksBoundary
        if pks.backend() == 'numpy':
            missing(self, 'no CuPy / CUDA device and no GPU for wgpu: PKS runs on the CPU only (slow)')
        sphere = skull.SphereCylinder(80.0, lowestRingDeg=90.0); sphere.r = np.array([80.0])
        dens = pks.densityFor(sphere); iso = np.asarray(sphere.centre, float)
        u = np.array([0.0, -0.9438009515832294, -0.330514392713223]); u /= np.linalg.norm(u)
        e1, e2 = pks.latFrame(u)
        phi = 2 * np.pi * (np.arange(12) + 0.5) / 12
        pts = np.array([iso] + [iso + 70.0 * (np.cos(p) * e1 + np.sin(p) * e2) for p in phi])
        D = np.asarray(pks._host(pks.beamDose(16, 3, dens, iso, u, pts)), float)
        rows = [(16, 3, 0, u)]
        dD = pksBoundary.change(rows, lambda c, r: 1.0, dens, iso, None, pts, nchain=400_000)
        self.assertTrue(np.all(dD <= 0), 'the change adds dose')
        self.assertFalse(dD[[0, 1]].any(), 'the 4 and 8 mm rows change for a 16 mm beam')
        d = dD[2].astype(float)
        self.assertLess(abs(d[0] / D[0]), 1e-3, f'focus changes by {d[0] / D[0]:+.5f}')
        f = 1 + d[1:].mean() / D[1:].mean()
        self.assertTrue(0.85 < f < 0.97, f'70 mm from the axis: factor {f:.3f}')
        again = pksBoundary.change(rows, lambda c, r: 1.0, dens, iso, None, pts, nchain=400_000)
        self.assertTrue(np.array_equal(dD, again), 'a second call differs')

    def testFocusFromTheDosePass(self):
        """With the focus among PKS's kept points (EXTRA), focusDoseRate reads it from the dose pass (the memo), within
        0.1 % of the separate focus sums (they differ by the surface change and the FFT); a new head clears EXTRA, so the
        program makes the density first."""
        from bedmap import pks
        if pks.backend() == 'numpy':
            missing(self, 'no CuPy / CUDA device and no GPU for wgpu: PKS runs on the CPU only (slow)')
        prof = profiles.load('pksTmr10')
        sphere = skull.SphereCylinder(80.0, lowestRingDeg=90.0); sphere.r = np.array([80.0])
        iso = np.asarray(sphere.centre, float) + np.array([4.0, -3.0, 2.0])
        pks.densityFor(sphere)
        pks.EXTRA['points'] = np.vstack([np.asarray(sphere.centre, float)[None], iso[None]])
        try:
            pts = iso + np.array([[0.0, 0.0, 0.0], [10.0, 0.0, 0.0], [0.0, 20.0, 0.0]])
            dose.shotDose(pts, iso, [16, 8, 4, 16, 8, 4, 0, 16], 1.0, sphere, prof)
            t = __import__('time').perf_counter()
            kept = dose.focusDoseRate(iso, [16, 8, 4, 16, 8, 4, 0, 16], 1.0, sphere, prof)
            self.assertLess(__import__('time').perf_counter() - t, 0.5, 'the focus was computed again, not read')
            pks._MEMO.clear()
            sums = dose.focusDoseRate(iso, [16, 8, 4, 16, 8, 4, 0, 16], 1.0, sphere, prof)
            self.assertLess(abs(kept / sums - 1), 1e-3, f'focus from the pass {kept:.6f} against the sums {sums:.6f}')
        finally:
            pks.EXTRA['points'] = None; pks._MEMO.clear()


class TpsForm(unittest.TestCase):
    """bedmap/tps.py: the coarse grid keeps a field that is linear along its axes (away from the grid's ends); the box of
    a synthetic RTDOSE (a Gaussian, outside a box linear between nodes every 3 voxels) is found with the nodes' phase;
    the outer form has no depth table; physicsTps loads with its setting."""

    def testExportForm(self):
        """The export form read from an RTDOSE: a smooth dose is fine; the same filled back linearly from nodes every 3
        voxels along each axis (tps.coarse) is coarse; stored in steps of 1e-4 Gy as an RTDOSE stores them."""
        from bedmap import tps
        g = np.arange(80, dtype=float)
        X, Y, Z = np.meshgrid(g, g, g, indexing='ij')
        r = np.sqrt((X - 40.3) ** 2 + (Y - 38.7) ** 2 + (Z - 41.1) ** 2)
        G = 20.0 * np.exp(-r / 9.0) + 2.0 * np.exp(-r / 30.0)
        C = G.copy()
        for ax in range(3):
            C = tps.coarse(C, ax, 1, 3)
        step = 1e-4
        fine = tps.exportedCoarsely(np.round(G / step) * step, [], 3, step)
        coarse = tps.exportedCoarsely(np.round(C / step) * step, [], 3, step)
        self.assertFalse(fine[0], fine); self.assertTrue(coarse[0], coarse)

    def testCoarseKeepsLinear(self):
        from bedmap import tps
        x = np.arange(40.0)
        D = np.broadcast_to(2.0 + 0.5 * x[None, :, None] + 0.25 * x[None, None, :], (5, 40, 40)).copy()
        C = tps.coarse(tps.coarse(D, 1, 1, 3), 2, 2, 3)
        self.assertLess(np.abs(C - D)[:, 3:-3, 3:-3].max(), 1e-9)
        E = np.broadcast_to(1.0 + 0.3 * x[:, None, None], (40, 6, 6)).copy()
        self.assertLess(np.abs(tps.coarse(E, 0, 0, 3) - E)[3:-3].max(), 1e-9)

    def testBoxAndPhase(self):
        from bedmap import tps
        n = 61; ax = np.arange(n) - 30.0
        Z, Y, X = np.meshgrid(ax, ax, ax, indexing='ij')
        G = 100.0 * np.exp(-(X ** 2 + Y ** 2 + Z ** 2) / (2 * 12.0 ** 2))
        F = G.copy()
        for a, ph in ((0, 1), (1, 2), (2, 0)):              # outside: linear between nodes (phase ph) along each axis
            F = tps.coarse(F, a, ph, 3)
        inner = np.zeros(G.shape, bool); inner[18:43, 18:43, 18:43] = True
        G = np.where(inner, G, F)
        cubes = tps.findCubes(G)
        self.assertTrue(cubes)
        box = cubes[0]                                      # the first cube: grown from the maximum
        lo, hi = box
        self.assertTrue(np.all(np.abs(lo - 18) <= 2) and np.all(np.abs(hi - 42) <= 2), f'box {lo} {hi}')
        self.assertEqual([tps.nodePhase(G, box, a, 3) for a in (0, 1, 2)], [1, 2, 0])

    def testCoarseSupport(self):
        """The coarse grid reads only the voxels of tps.coarseSupport: zeroing every other voxel changes nothing."""
        from bedmap import tps
        rng = np.random.default_rng(3)
        D = rng.random((23, 19, 17))
        for periods, phases in (([3, 3, 3], [1, 2, 0]), ([6, 6, 6], [4, 1, 3])):
            keep = tps.coarseSupport(D.shape, (0, 1, 2), phases, periods)
            a, b = D.copy(), np.where(keep, D, 0.0)
            for ax, ph, per in zip((0, 1, 2), phases, periods):
                a = tps.coarse(a, ax, ph, per); b = tps.coarse(b, ax, ph, per)
            self.assertTrue(np.array_equal(a, b))
            self.assertLess(keep.mean(), 0.40 if periods[0] == 3 else 0.10)          # (the edges add planes on a small grid)

    def testArchiveCubes(self):
        """tps.archiveCubes: a target's centre and side; none without a side."""
        from bedmap import tps
        plan = dict(targets=[dict(centerLeksell=(100.0, 90.0, 80.0), widthMm=45.0), dict(centerLeksell=(1.0, 2.0, 3.0), widthMm=None)])
        cubes = tps.archiveCubes(plan)
        self.assertEqual(len(cubes), 1)
        self.assertTrue(np.allclose(cubes[0][0], [100, 90, 80])); self.assertEqual(cubes[0][1], 45.0)
        self.assertEqual(tps.archiveCubes(dict(targets=[])), [])

    def testCubes(self):
        """One target: one cube, a cube's sides equal; two targets far apart: a cube for each; a cube's 31 nodes from
        a voxel before its first plane to one beyond its last."""
        from bedmap import tps
        n = 101; ax = np.arange(n, dtype=float)
        Z, Y, X = np.meshgrid(ax, ax, ax, indexing='ij')

        def blob(c, s):
            return np.exp(-((Z - c[0]) ** 2 + (Y - c[1]) ** 2 + (X - c[2]) ** 2) / (2 * s ** 2))

        def tpsLike(G, centres):
            F = G.copy()
            for a in range(3):
                F = tps.coarse(F, a, 0, 3)
            inner = np.zeros(G.shape, bool)
            for c in centres:
                inner[c[0] - 14:c[0] + 15, c[1] - 14:c[1] + 15, c[2] - 14:c[2] + 15] = True
            return np.where(inner, G, F)

        one = tpsLike(100 * blob((50, 50, 50), 8.0), [(50, 50, 50)])
        cubes = tps.findCubes(one)
        self.assertEqual(len(cubes), 1)
        side = np.asarray(cubes[0][1]) - np.asarray(cubes[0][0]) + 1
        self.assertEqual(len(set(side.tolist())), 1, f'not a cube: {side}')
        two = tpsLike(100 * blob((50, 25, 50), 6.0) + 90 * blob((50, 75, 50), 6.0), [(50, 25, 50), (50, 75, 50)])
        self.assertEqual(len(tps.findCubes(two)), 2)
        nodes = tps.cubeNodes((np.array([10, 10, 10]), np.array([39, 39, 39])))
        self.assertEqual([len(x) for x in nodes], [tps.NODES] * 3)
        self.assertAlmostEqual(nodes[0][0], 9.0); self.assertAlmostEqual(nodes[0][-1], 40.0)

    def testMeasureLattice(self):
        """A cube filled trilinearly from 31 nodes every 1.3 voxels (1 mm voxels, a 39 mm cube) at an offset, the dose
        compared slightly different from the one filled (2 % wider): measureLattice gives back the spacing and the
        nodes within a tenth of the spacing."""
        from scipy import ndimage
        from bedmap import tps
        n = 81; ax = np.arange(n, dtype=float)
        Z, Y, X = np.meshgrid(ax, ax, ax, indexing='ij')
        c = (40.3, 39.6, 40.1)
        dose = lambda z, y, x, s: 100 * np.exp(-((z - c[0]) ** 2 + (y - c[1]) ** 2 + (x - c[2]) ** 2) / (2 * s ** 2))  # noqa: E731
        h = 1.3; nodes = [40.0 - 15 * h + 0.37 + h * np.arange(tps.NODES) for _ in range(3)]
        NZ, NY, NX = np.meshgrid(*nodes, indexing='ij')
        Gn = dose(NZ, NY, NX, 4.0)
        lo, hi = int(np.ceil(nodes[0][0])), int(np.floor(nodes[0][-1]))
        G = dose(Z, Y, X, 4.0)
        idx = np.arange(lo, hi + 1); q = (idx - nodes[0][0]) / h
        QZ, QY, QX = np.meshgrid(q, q, q, indexing='ij')
        G[lo:hi + 1, lo:hi + 1, lo:hi + 1] = ndimage.map_coordinates(Gn, [QZ, QY, QX], order=1)
        E = dose(Z, Y, X, 4.08)
        m = tps.measureLattice(G, E, (np.array([lo] * 3), np.array([hi] * 3)), (1.0, 1.0, 1.0))
        self.assertIsNotNone(m)
        got, span = m
        for a in range(3):
            self.assertAlmostEqual(got[a][1] - got[a][0], h, places=6)
            d = (got[a][0] - nodes[a][0]) / h
            self.assertLess(abs(d - round(d)), 0.1, (got[a][0], nodes[a][0]))
        self.assertIsNone(tps.measureLattice(np.zeros((20, 20, 20)), np.zeros((20, 20, 20)), (np.array([5] * 3), np.array([14] * 3)),
                                             (1.0, 1.0, 1.0)), 'no band: no lattice')

    def testProfile(self):
        from bedmap import tps
        p = profiles.load('physicsTps')
        self.assertEqual(float(p.tps['coarseMm']), 3.0)
        self.assertFalse(dose.hasSize(p))
        q = tps.outerProfile(p)
        self.assertTrue(all(q[c].depth is None and q[c].aniso is None for c in geometry.COLLIMATORS))
        self.assertTrue(p[16].depth is not None, 'the profile itself must keep its depth table')


class HeadSize(unittest.TestCase):
    """The size table of the ray profiles (profiles.sizeFactor, dose.sizeRadius): in the 80 mm sphere about the focus
    (the tables' own) R_eq is 80 mm and the dose that of the profile without it; a larger head adds dose away from the
    beams and not at the focus; the GPU gives the CPU's numbers."""

    def setUp(self):
        self.prof = profiles.load('physicsTmr10')
        self.assertTrue(dose.hasSize(self.prof), 'physicsTmr10 has lost its size table')
        import copy
        self.bare = copy.deepcopy(self.prof)
        for c in geometry.COLLIMATORS:
            self.bare[c].size = None

    def head(self, R):
        s = skull.SphereCylinder(R, lowestRingDeg=90.0); s.r = np.array([R])
        return s, np.asarray(s.centre, float)

    def testOwnSphere(self):
        sk, c = self.head(80.0)
        rng = np.random.default_rng(3)
        P = c + rng.uniform(-70, 70, (3000, 3)); P = P[np.linalg.norm(P - c, axis=1) < 76]
        req = dose.sizeRadius(sk, c, P)
        self.assertLess(np.abs(req - 80.0).max(), 1.0, f'R_eq in its own sphere {req.min():.2f}-{req.max():.2f} mm')
        a = dose.shotDose(P, c, [16] * 8, 1.0, sk, self.prof).sum(0)
        b = dose.shotDose(P, c, [16] * 8, 1.0, sk, self.bare).sum(0)
        # within the mean-distance grid's interpolation (5 mm nodes; under the surface R_eq is a fraction of a mm off)
        self.assertLess(np.abs(a / b - 1).max(), 5e-3, 'the size table changes the dose in the tables own sphere')

    def testLargerHead(self):
        sk, c = self.head(110.0)
        iso = c + np.array([20.0, 0.0, 0.0])
        P = np.vstack([iso[None], iso + np.array([[0.0, 50.0, 0.0], [0.0, -50.0, 0.0], [0.0, 0.0, 60.0]])])
        a = dose.shotDose(P, iso, [16] * 8, 1.0, sk, self.prof).sum(0)
        b = dose.shotDose(P, iso, [16] * 8, 1.0, sk, self.bare).sum(0)
        self.assertLess(abs(a[0] / b[0] - 1), 2e-3, f'focus changes by {a[0] / b[0] - 1:+.4f}')
        self.assertTrue(np.all(a[1:] / b[1:] > 1.03), f'away from the beams {np.round(a[1:] / b[1:], 3)}')

    def testGpuAgainstCpu(self):
        from bedmap import wgpuEngine
        if not wgpuEngine.available():
            missing(self, 'no GPU for wgpu')
        sk, c = self.head(100.0)
        iso = c + np.array([0.0, 25.0, 10.0])
        rng = np.random.default_rng(5)
        P = c + rng.uniform(-90, 90, (4000, 3)); P = P[np.linalg.norm(P - c, axis=1) < 95]
        cpu = dose.shotDose(P, iso, [16, 8, 4, 16, 0, 8, 4, 16], 1.0, sk, self.prof)
        gpu = wgpuEngine.engine().shotDose(P, iso, [16, 8, 4, 16, 0, 8, 4, 16], 1.0, sk, self.prof)
        tot = cpu.sum(0)
        ok = tot > 1e-3 * tot.max()
        self.assertLess((np.abs(gpu.sum(0) - tot)[ok] / tot[ok]).max(), 1e-4)


class SkinAndFractions(unittest.TestCase):
    def testSphereCylinderSkinDepth(self):
        """The sphere and cylinder of equal SSI radii has radii (dose.skinDepth): physicsTmr10 takes its skin table there
        as on a RadialSurface of the same shape (the top of an 80 mm sphere)."""
        sc = skull.SphereCylinder(80.0)
        th, ph = np.linspace(0, 180, 181), -180 + np.arange(360.0)
        rs = skull.RadialSurface(th, ph, np.full((181, 360), 80.0), skull.FRAME_CENTRE.copy())
        pts = skull.FRAME_CENTRE + np.array([[0.0, 0.0, -79.9], [0.0, 0.0, -79.0], [0.0, 0.0, -77.0], [5.0, 3.0, -78.5]])
        self.assertIsNotNone(dose.skinDepth(sc, pts))
        np.testing.assert_allclose(dose.skinDepth(sc, pts), dose.skinDepth(rs, pts), atol=1e-9)
        prof = profiles.load('physicsTmr10')
        a = dose.shotDose(pts, skull.FRAME_CENTRE, [16] * 8, 3.0, sc, prof).sum(axis=0)
        b = dose.shotDose(pts, skull.FRAME_CENTRE, [16] * 8, 3.0, rs, prof).sum(axis=0)
        np.testing.assert_allclose(a, b, rtol=1.2e-2)          # the entries differ a little (exact sphere, 1-degree grid);
        # without the skin table the sphere's dose would be 1.11-1.13 times lower in the outer 0.75 mm
        self.assertFalse(sc.inside(np.array([[100.0, 100.0, skull.BOTTOM_Z + 1.0]]))[0])     # the flat bottom

    def testPksTermaOnNumpy(self):
        """PKS's TERMA on the numpy backend: the expression itself (the CuPy kernel's arithmetic)."""
        from bedmap import pks
        rng = np.random.default_rng(3)
        psi, d, mu, depth = (rng.uniform(0.1, 2.0, (4, 5, 6)).astype(np.float32) for _ in range(4))
        np.testing.assert_array_equal(pks._terma(np)(psi, d, mu, depth), (psi * d) * np.exp(-(mu * depth)))

    def testBedrockColumnsOfFractions(self):
        """_BRa9 / _BRss of a plan of n fractions: n times BEDROCK's BED of the dose / n with one fraction's beam-on
        time and shots."""
        from bedmap import bed as bedmod, output
        import types
        res = dict(beamOnMin=30.0, nShots=10, nFractions=3, intervalSeconds=6.0, settings={})
        one = types.SimpleNamespace(res=dict(res, nFractions=1), isSum=False, fractions=lambda: 1, alphaBeta=lambda t=None: 2.47)
        three = types.SimpleNamespace(res=res, isSum=False, fractions=lambda: 3, alphaBeta=lambda t=None: 2.47)
        for m in ('BRa9', 'BRss'):
            module, _ = bedmod.bedrockModule(output.BR_MODULES[m], output.BEDROCK_PATH)
            if module is None:
                missing(self, 'BEDROCK')
            self.assertAlmostEqual(output.bedrockValue(three, m, 27.0), 3 * output.bedrockValue(one, m, 9.0), places=10)
            self.assertLess(output.bedrockValue(three, m, 27.0), output.bedrockValue(one, m, 27.0))

class EndToEnd(unittest.TestCase):
    """A synthetic export (RTPLAN, sectors table, equal SSI radii) through the inventory, the plan pipeline on the CPU
    (planrun.run: frame, skull, calibration, dose, BED, head grid, summary) and the Output tab; once as one fraction,
    once as three: the course's dose and BED three times the fraction's, BEDROCK's columns per fraction."""

    def setUp(self):
        from bedmap import planrun
        self.far = planrun.FAR_SPACING
        planrun.FAR_SPACING = 8.0                       # the head grid coarse: seconds, not a minute
        self.addCleanup(setattr, planrun, 'FAR_SPACING', self.far)

    def course(self, tmp, fractions):
        from bedmap import output, planrun
        data, out = os.path.join(tmp, f'data{fractions}'), os.path.join(tmp, f'out{fractions}')
        os.makedirs(data)
        WithoutArchive().folder(data)
        writeRtplan(os.path.join(data, 'RP_test.dcm'), WithoutArchive.ISO, WithoutArchive.MINUTES, fractions=fractions)
        with open(os.path.join(data, 'RP_test.ssi.csv'), 'w', encoding='utf-8') as f:
            f.write('ring,column,radiusMm\n0,0,80\n' + ''.join(f'{r},{c},80\n' for r in (1, 2, 3, 4) for c in range(8)))
        inv = inventory.build(data, out, log=lambda *a: None)
        row = inv['plans'][0]
        self.assertEqual((row['source'], row['nShots'], row['nFractions']), ('dicom', 3, fractions))
        from bedmap import bed as bedmod
        if bedmod.findBedrock()[0] is None:
            missing(self, 'BEDROCK')
        res = planrun.run(row, inv, dict(profile='physicsTmr10', gpu=False, spacing=2.0, margin=10.0, outputs=[],
                                         compareOrders=True, doseFloor=0.0), out, log=lambda *a: None)
        folder = planrun.planFolder(row, inv, planrun.SETTINGS['outputName'], 'physicsTmr10')
        self.assertTrue(os.path.isfile(os.path.join(out, 'plans', folder, 'summary.json')))
        run = output.Run(out, folder)
        self.addCleanup(run.close)
        return res, run, inv

    def testOnePlanAndThreeFractions(self):
        import tempfile
        from bedmap import bed as bedmod, output
        with tempfile.TemporaryDirectory(ignore_cleanup_errors=True) as tmp:
            one, r1, inv1 = self.course(tmp, 1)
            three, r3, inv3 = self.course(tmp, 3)
            self.assertIn('sphere and cylinder', one['skull'])
            self.assertAlmostEqual(one['beamOnMin'], 6.75, places=9)
            self.assertAlmostEqual(one['maxDose'], 14.0256, delta=0.01)          # the pinned numbers (CPU reference)
            self.assertAlmostEqual(one['maxBed'], 88.080, delta=0.05)          # 3.5 s between shots
            self.assertAlmostEqual(three['maxDose'] / one['maxDose'], 3.0, places=5)
            self.assertAlmostEqual(three['maxBed'] / one['maxBed'], 3.0, places=4)
            self.assertTrue(one['orderSensitivityPct'])                       # one fraction against one fraction on
            for k, x in one['orderSensitivityPct'].items():                   # the same voxels (dose floor 0): the course
                # does not enter it
                self.assertAlmostEqual(three['orderSensitivityPct'][k], x, places=9)
            v = lambda run, inv, c: output.value(run, c, inv)
            self.assertEqual((v(r3, inv3, 'nShots'), v(r3, inv3, 'nFractions')), (3, 3))
            self.assertAlmostEqual(v(r1, inv1, 'Dmax_head'), one['maxDose'], places=5)
            self.assertAlmostEqual(v(r1, inv1, 'Vol_head'), 3100.0, delta=40.0)    # the wall from WALL_FROM_DEG
            module, _ = bedmod.bedrockModule(output.BR_MODULES['BRa9'], output.BEDROCK_PATH)
            if module is None:
                missing(self, 'BEDROCK')
            for m in ('BRa9', 'BRss'):
                a, b = v(r3, inv3, f'Dmax_head_{m}'), v(r1, inv1, f'Dmax_head_{m}')
                self.assertAlmostEqual(a / 3.0, b, delta=1e-4 * b)               # n x the BED of one fraction

    def testShotsAfterShotsBed(self):
        """A run that saved the shots of its BED voxels only (shotsBed, dose floor 7 Gy), recomputed from that file asking
        for every voxel's shots, then recomputed again from the file that wrote: the dose map is the first run's
        (the voxels without BED come from the engine, not as zeros)."""
        import tempfile
        from bedmap import bed as bedmod, maps, planrun
        if bedmod.findBedrock()[0] is None:
            missing(self, 'BEDROCK')
        with tempfile.TemporaryDirectory(ignore_cleanup_errors=True) as tmp:
            data, out = os.path.join(tmp, 'data'), os.path.join(tmp, 'out')
            os.makedirs(data)
            WithoutArchive().folder(data)
            writeRtplan(os.path.join(data, 'RP_test.dcm'), WithoutArchive.ISO, WithoutArchive.MINUTES)
            with open(os.path.join(data, 'RP_test.ssi.csv'), 'w', encoding='utf-8') as f:
                f.write('ring,column,radiusMm\n0,0,80\n' + ''.join(f'{r},{c},80\n' for r in (1, 2, 3, 4) for c in range(8)))
            inv = inventory.build(data, out, log=lambda *a: None)
            row = inv['plans'][0]
            S = dict(profile='physicsTmr10', gpu=False, spacing=2.0, margin=10.0, doseFloor=7.0)
            od = os.path.join(out, 'plans', planrun.planFolder(row, inv, planrun.SETTINGS['outputName'], 'physicsTmr10'))
            planrun.run(row, inv, dict(S, outputs=['shotsBed']), out, log=lambda *a: None)
            first = np.asarray(maps.load(od, 'dose'), float)
            partial = len(np.load(os.path.join(od, 'shotIndex.npy')))
            planrun.run(row, inv, dict(S, outputs=['shots'], fromSaved=True), out, log=lambda *a: None)
            whole = len(np.load(os.path.join(od, 'shotIndex.npy')))
            self.assertLess(partial, whole)                                        # the floor left voxels out
            planrun.run(row, inv, dict(S, outputs=[], fromSaved=True), out, log=lambda *a: None)
            again = np.asarray(maps.load(od, 'dose'), float)
            np.testing.assert_allclose(again, first, rtol=1e-5, atol=1e-6 * first.max())

    def testTwoSessionsSummed(self):
        """Two treatments of one patient (folders ALPHA-t1 and ALPHA-t2; one plan, its DICOM isocentres 3 mm apart, the
        same Leksell coordinates in the sectors tables) through the session sum (sessions.compute: box, pieces,
        structures, outputs), the registration taken as the identity: each treatment's BED is its own run's, the total
        dose twice one run's."""
        import csv
        import tempfile
        from unittest import mock
        from bedmap import bed as bedmod, planrun, sessions
        if bedmod.findBedrock()[0] is None:
            missing(self, 'BEDROCK')
        with tempfile.TemporaryDirectory(ignore_cleanup_errors=True) as tmp:
            data, out = os.path.join(tmp, 'data'), os.path.join(tmp, 'out')
            for i in (1, 2):
                d = os.path.join(data, f'ALPHA-t{i}'); os.makedirs(d)
                WithoutArchive().folder(d)
                iso = [(x + 3.0 * (i - 1), y, z) for x, y, z in WithoutArchive.ISO]
                writeRtplan(os.path.join(d, 'RP_test.dcm'), iso, WithoutArchive.MINUTES, uid=f'1.2.826.0.1.3680043.2.1125.9.{i}')
                with open(os.path.join(d, 'RP_test.ssi.csv'), 'w', encoding='utf-8') as f:
                    f.write('ring,column,radiusMm\n0,0,80\n' + ''.join(f'{r},{c},80\n' for r in (1, 2, 3, 4) for c in range(8)))
            inv = inventory.build(data, out, log=lambda *a: None)
            self.assertEqual(len({r['pseudonym'] for r in inv['plans']}), 1)
            runs = [planrun.run(row, inv, dict(profile='physicsTmr10', gpu=False, spacing=2.0, margin=10.0, outputs=[],
                                               doseFloor=0.0), out, log=lambda *a: None) for row in inv['plans']]
            with mock.patch.object(sessions, 'toReference', lambda *a: (np.eye(4), 'identity (test)')), \
                    mock.patch.object(sessions, 'status', lambda *a, **k: dict(ready=True)):
                folder = sessions.compute(inv, out, inv['plans'][0]['pseudonym'], 'physicsTmr10', log=lambda *a: None)
            with open(os.path.join(folder, 'summary.json'), encoding='utf-8') as f:
                res = json.load(f)
            with open(os.path.join(folder, 'structures.csv'), encoding='utf-8') as f:
                skullRow = next(csv.DictReader(f))
            for t, run in zip((1, 2), runs, strict=True):              # each treatment's maximum BED, sampled on the box
                self.assertAlmostEqual(float(skullRow[f'BEDmax_t{t}']), run['maxBed'], delta=0.01 * run['maxBed'])
            self.assertAlmostEqual(res['maxDose'], sum(r['maxDose'] for r in runs), delta=1e-3 * res['maxDose'])
            self.assertEqual(res['kind'], 'sessionSum')


class SkullCoverage(unittest.TestCase):
    """The exported *Skull holds the head only on the image stack's slices (planrun.beyondContours): a sphere's
    contours cut 40 mm below its vertex leave about a third of a central shot's beam weight entering above the last contour,
    the whole sphere none; skull 'auto' then takes the SSI radii where the plan has them, else keeps the *Skull and
    says so."""

    R, C = 80.0, np.array([100.0, 100.0, 100.0])         # Leksell; z grows caudally, the vertex at z 20

    def contours(self, zFrom):
        out = []
        for z in np.arange(zFrom, self.C[2] + self.R - 2, 2.0):
            r = np.sqrt(max(self.R ** 2 - (z - self.C[2]) ** 2, 0.0))
            a = np.linspace(0, 2 * np.pi, 72, endpoint=False)
            out.append(np.column_stack([self.C[0] + r * np.cos(a), self.C[1] + r * np.sin(a), np.full(len(a), z)]))
        return out

    def surface(self, zFrom):
        from bedmap import planrun
        s = skull.RadialSurface.fromContours(self.contours(zFrom), centre=self.C.copy())
        s.cranialZ = float(zFrom)
        return planrun, s

    def plan(self):
        return dict(shots=[dict(isoLeksell=list(self.C), sectors=[8] * 8, gamma=90.0, minutes=5.0)],
                    skullRadii={f'r{i}{j}': 80.0 for i in range(5) for j in range(8)})

    def testShare(self):
        planrun, whole = self.surface(self.C[2] - self.R + 2)
        self.assertLess(planrun.beyondContours(self.plan(), whole), 1e-3, 'the whole sphere: beams beyond its contours')
        planrun, cut = self.surface(60.0)
        share = planrun.beyondContours(self.plan(), cut)
        # the cut at 60 degrees from the vertex: the beams of the upper rings (about a third of the weight) enter above it
        self.assertGreater(share, 0.25, f'cut 40 mm below the vertex: only {share:.2f} of the beam weight above it')
        self.assertLess(share, 0.6, f'cut 40 mm below the vertex: {share:.2f} of the beam weight above it')

    def testAutoTakesSsi(self):
        planrun, cut = self.surface(60.0)
        row = dict(rtstruct='x.dcm', skullStructure='*Skull')
        real = planrun.exportedSkull
        planrun.exportedSkull = lambda path, L2D: cut
        try:
            surf, note = planrun.planSkull(row, self.plan(), np.eye(4), dict(skull='auto'))
            self.assertNotIsInstance(surf, skull.RadialSurface)
            self.assertIn('auto: the exported *Skull ends below the beams', note)
            surf, note = planrun.planSkull(row, dict(self.plan(), skullRadii={}), np.eye(4), dict(skull='auto'))
            self.assertIs(surf, cut)
            self.assertIn('no SSI radii to take instead', note)
            surf, note = planrun.planSkull(row, self.plan(), np.eye(4), dict(skull='export'))
            self.assertIs(surf, cut)
        finally:
            planrun.exportedSkull = real


class ContourGrid(unittest.TestCase):
    """Exported contours have a point every 3-4 mm; the radial grid made from them (RadialSurface.fromContours) must
    not turn that into column-wise streaks: an ellipsoid head cut by planes tilted 8 degrees, a point every 3.5 mm on
    each contour, gives a grid whose cells keep within 0.2 mm of their azimuth neighbours (without sampling the edges:
    0.44 mm here)."""

    def testSparsePointsNoStreaks(self):
        from scipy.ndimage import median_filter
        C = np.array([100.0, 100.0, 100.0]); axes = np.array([75.0, 88.0, 95.0]); t = np.radians(8.0)
        Rx = np.array([[1, 0, 0], [0, np.cos(t), -np.sin(t)], [0, np.sin(t), np.cos(t)]])
        n = np.array([0.0, 0.0, 1.0]) @ Rx.T
        ang = np.linspace(0, 2 * np.pi, 2000, endpoint=False)
        u = np.column_stack([np.cos(ang), np.sin(ang), np.zeros_like(ang)]) @ Rx.T
        cs = []
        for h in np.arange(-90, 90, 1.0):
            p0 = h * n
            A = ((u / axes) ** 2).sum(1); B = 2 * ((p0 * u) / axes ** 2).sum(1); Cq = ((p0 / axes) ** 2).sum() - 1
            disc = B * B - 4 * A * Cq
            if (disc <= 0).any():
                continue
            P = p0 + ((-B + np.sqrt(disc)) / (2 * A))[:, None] * u
            L = np.r_[0, np.cumsum(np.linalg.norm(np.diff(P, axis=0), axis=1))]
            k = np.clip(np.searchsorted(L, np.arange(0, L[-1], 3.5) + h % 3.5), 0, len(P) - 1)
            cs.append(C + P[k])
        s = skull.RadialSurface.fromContours(cs, centre=C.copy())
        rows = (s.theta > 35) & (s.theta < 145)
        dev = s.r - median_filter(s.r, size=(1, 7), mode='wrap')
        self.assertLess(float(np.abs(dev[rows]).max()), 0.2, 'column-wise streaks in the radial grid')


class SsiGrid(unittest.TestCase):
    """The SSI grid's unmeasured cells completed from their neighbours (skull.completeGrid): the usual 24 radii leave A 2/4/6/8,
    B 1/3/5/7 and D 3 (columns counted from 1) to it; a column cell is the mean of the cells above and below, D 3 the mean of
    C 3, D 2 and D 4, not rounded; the surface passes through them."""

    def radii(self):
        rng = np.random.default_rng(7)
        keys = ['r00', 'r10', 'r12', 'r14', 'r16', 'r21', 'r23', 'r25', 'r27'] + [f'r3{c}' for c in range(8)] + \
            [f'r4{c}' for c in (0, 1, 3, 4, 5, 6, 7)]
        return {k: float(rng.integers(70, 115)) for k in keys}

    def testCompleted(self):
        r = self.radii()
        m = skull.SsiModel(r)
        self.assertEqual(sorted(m.filled), [(1, 1), (1, 3), (1, 5), (1, 7), (2, 0), (2, 2), (2, 4), (2, 6), (4, 2)])
        self.assertAlmostEqual(m.filled[(1, 1)], 0.5 * (r['r00'] + r['r21']), places=12)
        self.assertAlmostEqual(m.filled[(2, 4)], 0.5 * (r['r14'] + r['r34']), places=12)
        self.assertAlmostEqual(m.filled[(4, 2)], (r['r32'] + r['r41'] + r['r43']) / 3, places=12)
        for (g, c), v in m.filled.items():
            self.assertAlmostEqual(float(m.radiusAt(np.array(skull.RING_POLAR_DEG[g]), np.array(45.0 * c))), v, places=6)

    def testMeasuredKept(self):
        r = self.radii()
        m = skull.SsiModel(r)
        for k, v in r.items():
            g, c = int(k[1]), int(k[2])
            polar = 0.0 if g == 0 else skull.RING_POLAR_DEG[g]
            self.assertAlmostEqual(float(m.radiusAt(np.array(polar), np.array(45.0 * c if g else 0.0))), v, places=6)


class SettingsChecked(unittest.TestCase):
    """A key that is not a setting, or a value the equations are not defined for, stops the run; a settings file names
    the options as the options do."""

    def testCheckSettings(self):
        from bedmap import planrun
        ok = dict(alphaBeta=3.0, partition=1.0, intervalSeconds=0.0, spacing='auto', tissues={'brain': dict(alphaBeta=2.0)})
        self.assertIs(planrun.checkSettings(ok), ok)
        for bad, word in ((dict(alphabeta=3.0), 'did you mean alphaBeta'), (dict(alphaBeta=-2.0), 'above zero'),
                          (dict(partition=1.5), 'between 0 and 1'), (dict(couchSpeed=0.0), 'above zero'),
                          (dict(fastHalfLife='0.19'), 'a number'), (dict(doseFloor=True), 'a number'),
                          (dict(spacing=0.0), 'above zero'), (dict(calibrationGyPerMin=-1.0), 'above zero'),
                          (dict(tissues={'x': dict(slowHalfLife=0.0)}), 'tissue x')):
            with self.assertRaisesRegex(ValueError, word):
                planrun.checkSettings(bad)

    def testSettingsFileOptions(self):
        spec = importlib.util.spec_from_file_location('bedmapCli', os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'bedmap.py'))
        cli = importlib.util.module_from_spec(spec); spec.loader.exec_module(cli)
        s = cli.windowSettings(dict(fullTail=2.0, fullMaps=True, fineExport=True, noGamma=True, tissue=['brain=3,0.9'],
                                    appearance='dark', jobs=2))
        self.assertEqual((s['limitTail'], s['tailFloorPct'], s['sparseMaps'], s['tpsCoarseExport'], s['gammaCriteria']),
                         (False, 2.0, False, False, []))
        self.assertEqual(s['tissues']['brain']['alphaBeta'], 3.0)
        self.assertEqual(s['tissues']['brain']['partition'], 0.9)
        self.assertNotIn('appearance', s); self.assertNotIn('jobs', s)               # the window's own keys
        self.assertIs(cli.windowSettings(dict(fullTail=True))['limitTail'], False)    # the window's tick
        with self.assertRaises(SystemExit):
            cli.windowSettings(dict(coarseExport=True, fineExport=True))


class ArchiveReader(unittest.TestCase):
    """A synthetic archive (PatInfo.xml in a zip, as XML and as the newer text dump): readPlans gives its plan, shots,
    targets, volumes, registration and skull radii; the two forms read alike.  Decay of a calibration dose rate."""

    def tree(self):
        import xml.etree.ElementTree as ET
        los = ET.Element('los')
        ET.SubElement(los, 'los_dump_info', app_version='11.3.2', schema_version='1.0')
        pat = ET.SubElement(los, 'patients', id='ALPHA')
        ex = ET.SubElement(pat, 'examinations', comment='case A', date='2024-05-02')
        st = ET.SubElement(ex, 'image_stacks', name='t1', xml_tmp_id='7')
        for k in (1, 2):
            ET.SubElement(st, 'images', sop_instance_uid=f'1.2.3.{k}')
        reg = ET.SubElement(ex, 'registrations', stack_ref='7', reference_stack_ref='0')
        M = [[0.5, 0, 0, 90], [0, 0.5, 0, 80], [0, 0, 1.0, 70], [0, 0, 0, 1]]
        for i in range(4):
            for j in range(4):
                reg.set(f'm{i}{j}', str(M[i][j]))
        vol = ET.SubElement(ex, 'volumes', name='nidus', image_stack_ref='7', classification='1')
        for z in (10, 11):
            rg = ET.SubElement(vol, 'regions', z=str(z))
            for x, y in ((0, 0), (8, 0), (8, 8), (0, 8)):
                ET.SubElement(rg, 'vertices', x=str(x), y=str(y))
        ET.SubElement(ex, 'ssi_skulls', r1='80.5', r2='81.0')
        tp = ET.SubElement(ex, 'treatment_plans', name='Plan1', treatment_date='2024-05-03', gk_calibration_dose_rate='3.1',
                           gk_calibration_date='2023-01-01', number_of_fractions='1')
        tg = ET.SubElement(tp, 'targets', name='A', prescription_dose='20', prescription_isodose='50', weight='1.0')
        sectors = dict(c_sector_1='8', c_sector_2='4', c_sector_3='16', c_sector_4='8', c_sector_5='8', c_sector_6='8',
                       c_sector_7='8', c_sector_8='8', p_sector_2='1')
        ET.SubElement(tg, 'shots', x='100', y='101', z='102', shot_time='2.5', gamma='70', **sectors)
        ET.SubElement(tg, 'shots', x='101', y='101', z='102', shot_time='0', **sectors)     # no beam-on time: left out
        return los

    @staticmethod
    def dump(el):
        """The text form of an element tree (lgp.parseTextDump's records)."""
        out = [f'<{el.tag}\n'.encode()]
        for k, v in el.attrib.items():
            b = v.encode()
            out.append((f'+={len(b)}:' if k == 'xml_tmp_id' else f'#{k}={len(b)}:').encode() + b + b'\n')
        for c in el:
            out.append(ArchiveReader.dump(c))
        out.append(f'>{el.tag}\n'.encode())
        return b''.join(out)

    def testBothForms(self):
        import tempfile
        import xml.etree.ElementTree as ET
        import zipfile
        los = self.tree()
        plans = []
        with tempfile.TemporaryDirectory() as d:
            for name, raw in (('x.lgp', ET.tostring(los)), ('t.lgp', b''.join(self.dump(c) for c in los))):
                with zipfile.ZipFile(os.path.join(d, name), 'w') as z:
                    z.writestr('PatInfo.xml', raw)
                plans.append(lgp.readPlans(os.path.join(d, name)))
        for got in plans:
            self.assertEqual(len(got), 1)
            p = got[0]
            self.assertEqual((p['key'], p['planName'], p['case'], p['gammaPlanVersion']), ('case A', 'Plan1', 'case A', '11.3.2'))
            self.assertEqual(len(p['shots']), 1)                                  # the shot without beam-on time left out
            s = p['shots'][0]
            self.assertEqual((s['isoLeksell'], s['minutes'], s['gamma']), ((100.0, 101.0, 102.0), 2.5, 70.0))
            self.assertEqual(s['sectors'], [8, 0, 16, 8, 8, 8, 8, 8])            # sector 2 blocked
            self.assertEqual(s['rateAtFocus'], None)                              # two shots in the target
            self.assertEqual(p['targets'][0]['prescriptionGy'], 20.0)
            self.assertEqual(p['skullRadii'], {'r1': 80.5, 'r2': 81.0})
            self.assertEqual(p['registrations']['t1']['matrix'][0][3], 90.0)
            self.assertEqual([r['slice'] for r in p['volumes'][0]['regions']], [10, 11])
            self.assertEqual(p['calibrationGyPerMin'], 3.1)
        self.assertEqual(plans[0][0]['shots'], plans[1][0]['shots'])

    def testDecay(self):
        self.assertAlmostEqual(lgp.decayedRate(3.0, '2020-01-01', '2020-01-01'), 3.0, places=12)
        half = lgp.decayedRate(3.0, '2020-01-01', '2025-04-05')                    # 1921 days = 5.26 years
        days = (np.datetime64('2025-04-05') - np.datetime64('2020-01-01')).astype(int)
        self.assertAlmostEqual(half, 3.0 * 0.5 ** (days / lgp.CO60_HALF_LIFE_DAYS), places=12)
        self.assertAlmostEqual(lgp.decayedRate(3.0, '2020-01-01', '2025-04-05T10:00'), half, places=12)   # the day only

    def testVersionInCitation(self):
        import bedmap
        with open(os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'CITATION.cff'), encoding='utf-8') as f:
            cff = f.read()
        self.assertIn(f'version: {bedmap.__version__}', cff)


class LoudInputs(unittest.TestCase):
    """Inputs that cannot be used stop with their name, not with a default or an unrelated error."""

    def testArchiveNumber(self):
        import xml.etree.ElementTree as ET
        el = ET.fromstring('<shots shot_time="1.5" gamma="" x="abc"/>')
        self.assertEqual(lgp.number(el, 'shot_time', 0.0), 1.5)
        self.assertEqual(lgp.number(el, 'gamma', 90.0), 90.0)                    # empty: the default
        self.assertEqual(lgp.number(el, 'missing', 7.0), 7.0)
        with self.assertRaisesRegex(ValueError, "x='abc'"):
            lgp.number(el, 'x')

    def testPairingCounts(self):
        shots = [dict(minutes=1.0), dict(minutes=2.0)]
        self.assertEqual(delivery.pairByTime(shots, [dict(minutes=2.0), dict(minutes=1.0)]), [1, 0])
        with self.assertRaisesRegex(ValueError, '2 shots in the archive, 1 beams'):
            delivery.pairByTime(shots, [dict(minutes=1.0)])

    def testPauseDefault(self):
        self.assertEqual(delivery.pauses([{}, {}])[0], bed.DEFAULTS['intervalSeconds'] / 3600.0)

    def testPlanRunningElsewhere(self):
        """A plan whose marker names another live process (here this test's parent, or this process's own pid
        seen from a pretended other one) is not started into the same folder."""
        import tempfile
        from unittest import mock
        from bedmap import planrun
        with tempfile.TemporaryDirectory() as out:
            inv = dict(plans=[], patients={})
            row = dict(pseudonym='P-001', key='Plan1', archive='a', planName='Plan1')
            with mock.patch.object(planrun, 'planFolder', lambda *a: 'P-001_Plan1__physicsTmr10'):
                od = os.path.join(out, 'plans', 'P-001_Plan1__physicsTmr10'); os.makedirs(os.path.dirname(od))
                writeJson(dict(pid=os.getpid(), started='now'), od + '.running')
                lines = []
                with mock.patch.object(planrun.os, 'getpid', lambda: -1):         # the marker's pid is another live one
                    self.assertIsNone(planrun.run(row, inv, dict(gpu=False), out, log=lines.append))
                self.assertIn('running in another process', lines[-1])
                self.assertTrue(os.path.isfile(od + '.running'))                     # left as it was


class OrderTableAndStructureEnds(unittest.TestCase):
    """The delivery order of an archive plan from <archive>.order.csv, the stand-in order (lowest shot, then the
    nearest), the pairing of archive shots with RTPLAN beams by name, and structures that end at their first and last
    contour planes."""

    def shots(self):
        pos = [(100, 100, 104), (100, 100, 100), (130, 100, 101), (101, 101, 103)]
        return [dict(targetIndex=0, shotIndexInTarget=i, isoLeksell=p, minutes=1.0 + i) for i, p in enumerate(pos)]

    def testNearestFromLowest(self):
        P = [s['isoLeksell'] for s in self.shots()]
        self.assertEqual(delivery.nearestFromLowest(P), [1, 3, 0, 2])            # z 100 first, then the nearest each time
        plan = dict(shots=self.shots())
        self.assertEqual(delivery.deliveryOrder(plan, 'nearest'), [1, 3, 0, 2])

    def testPairByName(self):
        arch = self.shots()
        beams = [dict(name='A3', minutes=3.0), dict(name='A1', minutes=1.0), dict(name='A4', minutes=4.0), dict(name='A2', minutes=2.0)]
        self.assertEqual(delivery.pairByTime(arch, beams), [1, 3, 0, 2])        # by name
        tied = [dict(name=f'B{i}', minutes=1.0) for i in range(4)]               # names do not pair: by time
        self.assertIsNone(delivery.pairByName(arch, tied))
        self.assertEqual(sorted(delivery.pairByTime(arch, tied)), [0, 1, 2, 3])
        self.assertEqual(delivery.tiedTimes(arch, beams), 0)

    def testOrderTable(self):
        import tempfile
        plan = dict(planName='Plan1', shots=self.shots())
        with tempfile.TemporaryDirectory() as d:
            archive = os.path.join(d, 'case.lgp'); open(archive, 'wb').close()
            self.assertIsNone(delivery.orderTablePath(archive))
            path = os.path.splitext(archive)[0] + delivery.ORDER_TABLE_SUFFIX
            with open(path, 'w', encoding='utf-8') as f:
                f.write('plan,shot,order\nPlan1,A1,3\nPlan1,A2,1\nPlan1,A3,4\nPlan1,A4,2\nOther,A1,1\n')
            self.assertEqual(delivery.orderTablePath(archive), path)
            self.assertEqual(delivery.readOrderTable(path, plan), [1, 3, 0, 2])
            head = 'plan,shot,order\n'
            for bad in (head + 'Plan1,A1,1\nPlan1,A2,2\nPlan1,A3,3\n',                  # a shot missing
                        head + 'Plan1,A1,1\nPlan1,A1,2\nPlan1,A3,3\nPlan1,A4,4\n',  # one twice
                        head + 'Plan1,A9,1\nPlan1,A2,2\nPlan1,A3,3\nPlan1,A4,4\n',  # not a shot of the plan
                        'shot\nA1\n'):                                                  # no order column
                with open(path, 'w', encoding='utf-8') as f:
                    f.write(bad)
                with self.assertRaises(ValueError):
                    delivery.readOrderTable(path, plan)

    def testContourEndsAtItsPlanes(self):
        square = lambda h, z: np.array([[-h, -h, z], [h, -h, z], [h, h, z], [-h, h, z]], float)     # noqa: E731
        m = dicomrt.ContourMask([square(5, z) for z in (0.0, 1.0, 2.0)])
        self.assertAlmostEqual(m.volumeMm3, 100 * 2)                             # 0 to 2 mm, not -0.5 to 2.5
        z = [-0.3, 0.0, 0.2, 1.7, 2.0, 2.3]
        self.assertEqual(m.inside(np.array([[0, 0, v] for v in z], float)).tolist(), [False, True, True, True, True, False])
        one = dicomrt.ContourMask([square(5, 0.0)])                              # one plane: its slab
        self.assertAlmostEqual(one.volumeMm3, 100 * dicomrt.SINGLE_PLANE_MM)
        self.assertTrue(one.inside(np.array([[0, 0, 0.4]], float)).all())

    def testOnePlaneOnARoundingBoundary(self):
        """Contours of one plane at x.xx5 mm with a little noise (a contour and its hole, then two islands) stay one
        plane: rounding each on its own would put them on two planes 0.01 mm apart."""
        square = lambda h, z, x=0.0: np.array([[x - h, -h, z], [x + h, -h, z], [x + h, h, z], [x - h, h, z]], float)   # noqa: E731
        z0, dz = 12.125, 1.5
        planes = [z0 + k * dz for k in range(4)]
        holes = [c for z in planes for c in (square(5, z - 1e-12), square(2, z + 1e-12))]            # 100 - 16 per plane
        m = dicomrt.ContourMask(holes)
        self.assertEqual(len(m.zs), 4)
        self.assertAlmostEqual(m.spacing, dz)
        self.assertAlmostEqual(m.volumeMm3, 84 * dz * 3)
        self.assertEqual(m.inside(np.array([[0, 0, z0 + 2.0], [4, 0, z0 + 2.0]], float)).tolist(), [False, True])
        islands = [c for z in planes for c in (square(2, z - 1e-12, -5), square(2, z + 1e-12, 5))]   # 2 x 16 per plane
        m = dicomrt.ContourMask(islands)
        self.assertEqual(len(m.zs), 4)
        self.assertAlmostEqual(m.volumeMm3, 32 * dz * 3)
        self.assertEqual(dicomrt.planeKeys([1.0, 1.04, 1.06, 2.0]), [1.0, 1.0, 1.06, 2.0])

    def testPrescribedNameIsATarget(self):
        from bedmap import structures
        rtss = structures.fromRtstruct([('avm', ''), ('*Skull', 'EXTERNAL'), ('Cochlea', 'ORGAN')])
        archive = structures.fromArchive([dict(name='nidus', classification='1', stack='MR', regions=[dict(slice=1), dict(slice=2)])], {'MR'})
        targets = [dict(name='A:avm', prescriptionGy=24.0), dict(name='B:nidus', prescriptionGy=20.0), dict(name='C:x', prescriptionGy=None)]
        roles = {s['name']: s['role'] for s in structures.combined(rtss, archive, targets)}
        self.assertEqual(roles, {'avm': 'target', '*Skull': 'skull', 'Cochlea': 'oar', 'nidus': 'target'})
        self.assertEqual({s['name']: s['role'] for s in structures.combined(rtss, archive)}['avm'], 'other')

    def testArchiveDrawnSliceAsByDistance(self):
        """On a drawn slice the outline test (with the distance near the outline) gives what the signed distance alone
        gives, points on the outline and at its corners included."""
        rng = np.random.default_rng(5)
        ang = np.sort(rng.uniform(0, 2 * np.pi, 9))
        poly = np.c_[20 + 8 * np.cos(ang) * rng.uniform(0.6, 1, 9), 20 + 8 * np.sin(ang) * rng.uniform(0.6, 1, 9)]
        square = [(5.0, 5.0), (12.0, 5.0), (12.0, 12.0), (5.0, 12.0)]
        m = dicomrt.VolumeMask(dict(name='t', regions=[dict(slice=3, vertices=poly), dict(slice=3, vertices=square)]),
                               np.eye(4))
        g = np.stack(np.meshgrid(np.arange(0, 30, 0.5), np.arange(0, 30, 0.5)), -1).reshape(-1, 2)
        edge = np.r_[poly, (poly + np.roll(poly, -1, 0)) / 2, square]               # on the outline exactly
        xy = np.r_[g, edge]
        want = m._signedDistance(3, xy) <= 0
        self.assertEqual(m._insidePixel(xy, np.full(len(xy), 3.0)).tolist(), want.tolist())

    def testArchiveVolumeEndsAtItsSlices(self):
        sq = [(-4.5, -4.5), (4.5, -4.5), (4.5, 4.5), (-4.5, 4.5)]                # pixel centres -4 ... 4 inside: 81
        vol = dict(name='t', regions=[dict(slice=k, vertices=sq) for k in (10, 12)])
        m = dicomrt.VolumeMask(vol, np.diag([1.0, 1.0, 1.0, 1.0]))
        self.assertAlmostEqual(m.volumeMm3, 81 * 2)                              # slices 10, 11, 12: the ends halved
        self.assertEqual(m.inside(np.array([[0, 0, z] for z in (9.6, 10.0, 11.0, 12.0, 12.4)], float)).tolist(),
                         [False, True, True, True, False])


class PoolWorkers(unittest.TestCase):
    """A pool worker ends when the process that started it is killed from outside (arrays.exitWithParent)."""

    def testWorkerEndsWithParent(self):
        import subprocess
        import time
        from bedmap import arrays
        root = os.path.join(os.path.dirname(os.path.abspath(__file__)), '..')
        code = ('import os, sys, time, multiprocessing\n'
                f'sys.path.insert(0, {root!r})\n'
                'from concurrent.futures import ProcessPoolExecutor\n'
                'from bedmap.arrays import exitWithParent\n'
                "if __name__ == '__main__':\n"
                "    pool = ProcessPoolExecutor(1, mp_context=multiprocessing.get_context('spawn'), initializer=exitWithParent)\n"
                '    print(pool.submit(os.getpid).result(), flush=True)\n'
                '    time.sleep(120)\n')
        with tempfile.TemporaryDirectory() as d:
            script = os.path.join(d, 'parent.py')
            with open(script, 'w', encoding='utf-8') as f:
                f.write(code)
            proc = subprocess.Popen([sys.executable, script], stdout=subprocess.PIPE, text=True)
            try:
                worker = int(proc.stdout.readline())
                self.assertTrue(arrays.processAlive(worker))
                proc.kill(); proc.wait(10)
                t0 = time.time()
                while arrays.processAlive(worker) and time.time() - t0 < 20:
                    time.sleep(0.2)
                self.assertFalse(arrays.processAlive(worker), 'the pool worker outlived its killed parent')
            finally:
                if proc.poll() is None:
                    proc.kill()
                proc.stdout.close()


class SlotsAndFineSampling(unittest.TestCase):
    """Structure slots (tgt<n>, oar<n> ...: the same in every plan), their colours, and the 0.25 mm rows of chosen slots."""

    def items(self):
        return [dict(role='oar', key='rtss:lens'), dict(role='target', key='rtss:B', target=2), dict(role='skull', key='rtss:*Skull'),
                dict(role='exclude', key='rtss:x'), dict(role='target', key='rtss:A'), dict(role='oar', key='rtss:cochlea'),
                dict(role='other', key='rtss:Vol')]

    def testSlots(self):
        from bedmap import structColours
        self.assertEqual(structColours.slotsOf(self.items()), ['oar1', 'tgt2', 'skull', None, 'tgt1', 'oar2', 'other1'])

    def testColours(self):
        from bedmap import structColours as sc
        self.assertEqual(sc.colour('tgt1'), sc.DEFAULTS['tgt1'])
        self.assertEqual(sc.colour('oar8'), sc.DEFAULTS['oar2'])                   # past the sixth: the colours again
        self.assertEqual(sc.colour(None), sc.DEFAULTS['other6'])
        self.assertEqual(sc.colour('tgt1', {'tgt1': '#00FF00', 'oar1': 'red'}), '#00ff00')
        self.assertEqual(sc.colour('oar1', {'oar1': 'red'}), sc.DEFAULTS['oar1'])    # not '#rrggbb': the default
        self.assertEqual(sc.parse('TGT2=#ABCDEF'), ('tgt2', '#abcdef'))
        for bad in ('tgt9=#ffffff', 'oar1=red', 'skull'):
            with self.assertRaises(ValueError):
                sc.parse(bad)

    def testFineRows(self):
        """A 2 x 2 x 1 mm box in the contour frame: 256 points of 0.25 mm; a uniform dose gives it back, the BED is that of
        the constants; only the chosen slot gets a row, named '<label> (0.25 mm)', and planStructures' slot is used."""
        from bedmap import fineSampling

        class Box:
            box = (np.zeros(3), np.array([2.0, 2.0, 1.0])); basis = np.eye(3); volumeMm3 = 4.0

            def inside(self, P):
                return np.all((P >= self.box[0]) & (P <= self.box[1]), axis=1)
        k = dict(alphaBeta=2.47, partition=0.98, fastHalfLife=0.19, slowHalfLife=2.16)
        items = [(dict(role='target', label='rtss:T', slot='tgt1'), Box(), 'dicom'),
                 (dict(role='oar', label='rtss:C', slot='oar3'), Box(), 'dicom')]
        plan = dict(shots=[dict(minutes=2.0), dict(minutes=3.0)])
        S = dict(pauseModel='fixed', intervalSeconds=3.5, couchOverheadSeconds=3.0, couchSpeed=10.0)
        doseAt = lambda P: np.full((2, len(P)), 3.0)                                  # noqa: E731
        rows, flags = fineSampling.rows(items, ['OAR3'], plan, np.eye(4), [0, 1], 2, [1, 1], S, doseAt, None,
                                        lambda it: (k, k['alphaBeta']), lambda m: None)
        self.assertEqual(flags, [])
        self.assertEqual([r['structure'] for r in rows], ['rtss:C (0.25 mm)'])
        r = rows[0]
        self.assertEqual((r['slot'], r['finePoints'], r['source']), ('oar3', 256, 'fine sampling'))
        self.assertAlmostEqual(r['Dmean'], 12.0)                                          # 2 shots x 3 Gy x 2 fractions
        T, P_ = np.array([2.0, 3.0]) / 60, delivery.pauses([dict(minutes=2.0), dict(minutes=3.0)], 'fixed', 3.5)
        want = 2 * bed.bed(np.full((2, 1), 3.0), T, P_, **k)[0]
        self.assertAlmostEqual(r['BEDmean'], want, places=9)

    def testReportDataIsValidJson(self):
        """A structure without a contour volume (a skull from the SSI): the page's data still parse as JSON (no NaN)."""
        import json
        import re
        with tempfile.TemporaryDirectory() as d:
            h = {'rtss:*Skull': dict(dose=([0, 1], [1, 0]), bed=([0, 1], [1, 0]), sfed=([0, 1], [1, 0]), contourCc=float('nan'))}
            f = os.path.join(d, 'r.html')
            report.write(f, dict(plan='P', V12totalMm3=0.0, V12minusTargetsMm3=0.0), [], h)
            with open(f, encoding='utf-8') as fh:
                page = fh.read()
        raw = re.search(r'<script[^>]*id="data"[^>]*>(.*?)</script>', page, re.S).group(1)
        data = json.loads(raw, parse_constant=lambda c: self.fail(f'{c} in the page data'))
        self.assertIsNone(data['histograms']['rtss:*Skull']['contourCc'])

    def testReportColours(self):
        """The report's curves take their slots' colours (the user's where set)."""
        from bedmap import structColours
        with tempfile.TemporaryDirectory() as d:
            h = {'rtss:T': dict(dose=([0, 1], [1, 0]), bed=([0, 1], [1, 0]), sfed=([0, 1], [1, 0]), contourCc=1.0)}
            f = os.path.join(d, 'r.html')
            report.write(f, dict(plan='P', V12totalMm3=0.0, V12minusTargetsMm3=0.0, structureSlots={'rtss:T': 'tgt1'}, structColours={'tgt1': '#123456'}), [], h)
            with open(f, encoding='utf-8') as fh:
                page = fh.read()
        self.assertIn('"colours": {"rtss:T": "#123456"}', page)
        self.assertNotIn('#123456', structColours.DEFAULTS.values())


class ReviewFixes(unittest.TestCase):
    """Edge cases of the inputs and the checks."""

    def testRtplanWithoutOptionalTags(self):
        """BeamMeterset (type 3), BeamDose and the dose point missing: the shot's time from the control points."""
        from pydicom.dataset import Dataset
        cp = Dataset(); cp.IsocenterPosition = [1.0, 2.0, 3.0]; cp.DoseRateSet = 3.0
        b = Dataset(); b.BeamNumber = 1; b.FinalCumulativeMetersetWeight = 2.5; b.ControlPointSequence = [cp]
        rb = Dataset(); rb.ReferencedBeamNumber = 1
        fg = Dataset(); fg.ReferencedBeamSequence = [rb]
        ds = Dataset(); ds.BeamSequence = [b]; ds.FractionGroupSequence = [fg]
        shots = dicomrt.readShots(ds)
        self.assertEqual(len(shots), 1)
        self.assertEqual(shots[0]['minutes'], 2.5)
        rb.BeamMeterset = 2.25                                      # given: taken
        self.assertEqual(dicomrt.readShots(ds)[0]['minutes'], 2.25)

    def testFrameResidualIsADistance(self):
        """A shot 0.4 mm off on every axis is 0.69 mm off, not 0.4."""
        L = [np.array([100.0, 100, 100]), np.array([110.0, 100, 100])]
        R = np.diag([1.0, -1.0, -1.0]); off = np.array([0.4, 0.4, 0.4])
        D = [R @ L[0] + 5 + off, R @ L[1] + 5 - off]
        _, res = lgp.affineFromShots(dict(shots=[dict(isoLeksell=x, minutes=k + 1.0) for k, x in enumerate(L)]),
                                     [dict(isoDicom=x, minutes=k + 1.0) for k, x in enumerate(D)])
        self.assertAlmostEqual(res, float(np.linalg.norm(off)), places=9)

    def testStackKeyWithColon(self):
        inv = dict(plans=[dict(pseudonym='P-001', key='Plan2'), dict(pseudonym='P-001', key='Plan1')])
        self.assertEqual(coreg.splitStack(inv, 'P-001:Plan2:AX T1: post Gd'), ('P-001:Plan2', 'AX T1: post Gd'))
        self.assertEqual(coreg.splitStack(inv, 'P-001:Plan1:T1'), ('P-001:Plan1', 'T1'))

    def testFineSamplingLargeBoxNotBuilt(self):
        """A structure past the point limit is flagged without its whole grid being made."""
        from bedmap import fineSampling

        class Big:
            box = (np.zeros(3), np.full(3, 150.0)); basis = np.eye(3); volumeMm3 = 150.0 ** 3

            def inside(self, P):
                return np.ones(len(P), bool)
        self.assertIsNone(fineSampling.contourPoints(Big(), limit=10_000))
        rows, flags = fineSampling.rows([(dict(role='oar', label='rtss:brain', slot='oar1'), Big(), 'dicom')], ['oar1'],
                                        dict(shots=[]), np.eye(4), [], 1, [1.0], {}, None, None, None, lambda m: None)
        self.assertEqual(rows, [])
        self.assertIn('not fine-sampled', flags[0])

    def testFineSamplingRtdoseAsOneFraction(self):
        from bedmap import fineSampling

        class Box:
            box = (np.zeros(3), np.ones(3)); basis = np.eye(3); volumeMm3 = 1.0

            def inside(self, P):
                return np.ones(len(P), bool)
        kept = fineSampling.rtdoseAt
        fineSampling.rtdoseAt = lambda path, P: np.full(len(P), 30.0)
        try:
            rows, _ = fineSampling.rows([(dict(role='oar', label='rtss:c', slot='oar1'), Box(), 'dicom')], ['oar1'], dict(shots=[]),
                                        np.eye(4), [], 1, [1.0], {}, None, 'rtdose.dcm', lambda it: ({}, 2.47), lambda m: None,
                                        rtdoseDivisor=3)
        finally:
            fineSampling.rtdoseAt = kept
        self.assertAlmostEqual(rows[0]['Dmean'], 10.0)

    def testCourseBedWithStretch(self):
        from bedmap import planrun
        d = np.array([[2.0, 4.0], [3.0, 1.0]]); T = np.array([0.05, 0.08]); P = np.array([0.001, 0.0])
        k = dict(alphaBeta=2.47, partition=0.98, fastHalfLife=0.19, slowHalfLife=2.16)
        got = planrun.courseBed(d, T, P, [1.0, 1.1, 1.1], k)
        want = bed.bed(d, T, P, **k) + 2 * bed.bed(d, T * 1.1, P, **k)
        np.testing.assert_allclose(got, want, rtol=0, atol=1e-12)
        np.testing.assert_array_equal(planrun.courseBed(d, T, P, [1.0, 1.0], k), 2 * np.asarray(bed.bed(d, T, P, **k), np.float64))

    def testReplaceFolder(self):
        from bedmap import planrun
        with tempfile.TemporaryDirectory() as d:
            od, tmp = os.path.join(d, 'plans', 'A__p'), os.path.join(d, 'plans', 'A__p.partial')
            for f, text in ((od, 'old'), (tmp, 'new')):
                os.makedirs(f)
                with open(os.path.join(f, 'summary.json'), 'w', encoding='utf-8') as fh:
                    fh.write(text)
            self.assertEqual(planrun.replaceFolder(tmp, od, lambda m: None), od)
            with open(os.path.join(od, 'summary.json'), encoding='utf-8') as fh:
                self.assertEqual(fh.read(), 'new')
            self.assertEqual(os.listdir(os.path.join(d, 'plans', planrun.REPLACED)), [])

    def testRegistrationWaitEnds(self):
        from bedmap import planrun
        kept = (coreg.registrationBusy, planrun.availableMemoryGb)
        coreg.registrationBusy, planrun.availableMemoryGb = (lambda outDir: dict(pid=1)), (lambda: 0.1)
        lines = []
        try:
            with tempfile.TemporaryDirectory() as d:
                planrun.waitForRegistration(d, 8.0, lines.append, poll=0.01, most=0.05)
        finally:
            coreg.registrationBusy, planrun.availableMemoryGb = kept
        self.assertTrue(any('no longer waiting' in x for x in lines))


if __name__ == '__main__':
    unittest.main()
