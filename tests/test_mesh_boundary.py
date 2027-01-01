"""Fixed-mesh regression, analytical geometry and independent decision oracles."""
import copy
import itertools
import math
from pathlib import Path
import sys
import unittest

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT/"bench"))
try:
    import mesh_boundary as mb
    import mesh_margin as mm
finally:
    sys.path.pop(0)


class Integration(unittest.TestCase):
    def test_plane(self):
        p = np.array([[0., 0, 0], [1., 0, 0], [0., 1, 0]])
        f = np.array([[0, 1, 2]])
        xyz = np.array([[0., 0, 0], [.5, .5, 0]])
        # x+y <= 1/2. Mean of x+2y on this corner triangle is 1/2.
        for d in (0, 2, 4):
            acc, levels = mb.integrate(p, f, np.array([0., 1, 2]), xyz, np.ones(2), [0, 1], d)
            self.assertAlmostEqual(acc[0, 0, 0], .125)
            self.assertAlmostEqual(acc[0, 0, 1], .0625)
            self.assertAlmostEqual(acc[:, :, 1].sum(), .5)
            self.assertEqual(levels[-1]["midpoint_mean"], 1.)
            self.assertEqual(mb.estimate(acc[0])["mean_error_bound"], 0.)

    def test_interior_disk(self):
        # 4*(x^2+y^2) <= x^2+y^2+1/4. No vertex belongs to this atom.
        p = np.array([[-2., -2, 0], [2., -2, 0], [0., 2, 0]])
        f = np.array([[0, 1, 2]])
        xyz = np.array([[0., 0, 0], [0., 0, .5]])
        v = 2+p[:, 0]+p[:, 1]
        errors = []
        for depth in (0, 2, 4, 6):
            acc, levels = mb.integrate(p, f, v, xyz, np.array([4., 1.]), [0], depth)
            result = mb.estimate(acc[0])
            errors.append(result["area_error_bound"])
            self.assertLessEqual(abs(result["area"]-math.pi/12), errors[-1]+1e-12)
            if result["mean_error_bound"] is not None:
                self.assertLessEqual(abs(result["mean"]-2.), result["mean_error_bound"]+1e-12)
        self.assertLess(errors[-1], errors[0]/100)
        self.assertIsNotNone(result["mean_error_bound"])
        self.assertAlmostEqual(levels[-1]["midpoint_mean"], 2., delta=.03)

    def test_permutation_and_missing(self):
        x = np.array([[0., 0, 0], [1., 0, 0], [0., 1., 0]])
        a = np.array([[0., 0, 0], [.8, .1, 0], [6., 7., 0]])
        v = np.array([1., 2., -3.])
        inv = np.array([.5, 1., .7])
        f = np.array([[0, 1, 2]])
        first, _ = mb.integrate(x, f, v, a, inv, [0, 2], 3)
        second, _ = mb.integrate(x[::-1]+3, f, v[::-1], a[::-1]+3, inv[::-1], [2, 0], 3)
        np.testing.assert_allclose(first, second, atol=1e-12)
        self.assertIsNone(mb.estimate(first[1])["mean"])
        for ids in ([], [0, 0], [-1], [True]):
            with self.assertRaises(ValueError):
                mb.integrate(x, f, v, a, inv, ids, 0)

    def test_archived_control(self):
        path = ROOT/"fixtures/records/nitrite.json"
        record = mb.study.read(path.read_bytes())
        with np.load(path.with_suffix(".npz")) as data:
            x = mb.analyze(record, data, record["sites"]["reaction_sites"][0]["atoms"], 1)
        for r in x["rules"].values():
            self.assertAlmostEqual(r["subdivision"][0]["midpoint_mean"], r["original"]["mean"])
            self.assertAlmostEqual(sum(t["delta"] for t in r["changes"]),
                                   r["refined"]["mean"]-r["original"]["mean"])
        self.assertFalse(x["claims_allowed"])

    def test_clipped_shifted_zero_does_not_false_tiebreak(self):
        # Unshifted scores strictly favor atom 0 (scores[:, 1] - scores[:, 0] == +0.25),
        # while the outer shift (-0.25) makes d[:, 0] == 0 everywhere. That shifted zero
        # must NOT trigger the atom < j exact tie-break (otherwise shell falsely drops to 0).
        scores = np.array([[0., .25], [0., .25], [0., .25]])
        values = np.array([1., 1., 1.])
        frac, integ, shell = mb.clipped(scores, values, 1, np.array([.5, 1.]), .5)
        self.assertEqual(frac, 0.)
        self.assertEqual(integ, 0.)
        self.assertAlmostEqual(shell, 1.)
        # Converse: unshifted scores strictly favor atom 1 (-0.25), inner shift (+0.25) hits 0.
        scores2 = np.array([[.25, 0.], [.25, 0.], [.25, 0.]])
        frac2, _, shell2 = mb.clipped(scores2, values, 1, np.array([1.5, 1.]), .5)
        self.assertAlmostEqual(frac2, 1.)
        self.assertAlmostEqual(shell2, 0.)
        # Exact unshifted tie (offset == 0) still breaks in favor of lower index (partition of unity).
        tied = np.zeros((3, 2))
        f0, _ = mb.polygon(tied, values, 0, 0.)
        f1, _ = mb.polygon(tied, values, 1, 0.)
        self.assertAlmostEqual(f0, 1.)
        self.assertEqual(f1, 0.)


class Decision(unittest.TestCase):
    def test_corner_oracle(self):
        rng = np.random.default_rng(35)
        for _ in range(24):
            x = rng.normal(size=3)
            sign = 1 if x[0] > x[1] else -1
            e = rng.uniform(0, .2, 3)
            modes = rng.normal(size=(2, 3))
            result = mm.certificate(x.tolist(), e.tolist(), sign, modes.tolist(), .01)
            corners = []
            for z in itertools.product((-1, 1), repeat=5):
                s, n, r = x+(e+.01)*z[:3]+np.array(z[3:])@modes
                corners.append(sign*(s-n)-abs(s-r))
            self.assertAlmostEqual(result["worst"], min(corners))

    def test_shared_bias_and_tie(self):
        means = [1., .5, 1.25]
        out = mm.certificate(means, [0.]*3, modes=[[10., 10., 10.]])
        self.assertEqual(out["worst"], .25)
        self.assertEqual(out["extra_uniform_radius_to_tie"], .0625)
        self.assertFalse(mm.certificate(means, [0.]*3, epsilon=.0625)["strict_pass"])
        self.assertFalse(mm.certificate(means, [0.]*3, modes=[[.125, 0., 0.]])["strict_pass"])
        with self.assertRaises(ValueError):
            mm.certificate(means, [-1., 0., 0.])

    def test_switch_and_cancellation(self):
        inputs = []
        for i, (before, after) in enumerate(((1., 1.4), (.5, .6), (1.25, 1.2))):
            atom = dict(mean=after, area=1., integral=after)
            r = dict(original=dict(mean=before), refined=dict(atom, mean_error_bound=0.),
                     atoms=[atom], changes=[dict(face=i, delta=after-before)], omitted_abs=0.)
            inputs.append(dict(schema="espmap.boundary/1", claims_allowed=False, depth=3,
                               atoms=[0], symbols=["O"], bonds=[], analysis_key="test",
                               inputs=[str(i), str(i)], rules={mb.A: r, mb.B: r}))
        out = mm.assess(inputs, 0.)
        row = out["rules"][mb.A]
        self.assertEqual((row["original_branch"], row["refined_branch"]), (0, 1))
        self.assertAlmostEqual(row["refined_atoms"]["cancellation"]["net"], .6)
        self.assertGreater(row["face_cancellation"]["fraction"], 0.)
        self.assertTrue(out["both_strict"])
        for field, value in (("depth", 1), ("analysis_key", "other"), ("inputs", ["1", "1"])):
            bad = copy.deepcopy(inputs)
            bad[0][field] = value
            with self.assertRaises(ValueError):
                mm.assess(bad, 0.)
