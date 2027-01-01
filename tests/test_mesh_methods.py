"""Independent checks of offline descriptors."""
from io import BytesIO
from pathlib import Path
import sys
from tempfile import TemporaryDirectory
import unittest

import numpy as np
from test_mesh_attribution import synthetic

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT/"bench"))
try:
    import mesh_methods as mm
finally:
    sys.path.pop(0)


class Methods(unittest.TestCase):
    def test_delete(self):
        a, y = np.array([1., 3., 5.]), np.array([4., 2., -8.])
        row = mm.condition(a, y)
        exact = [np.average(np.delete(y, i), weights=np.delete(a, i)) for i in range(3)]
        self.assertAlmostEqual(row["max_delete"], max(abs(np.array(exact)-row["mean"])))
        self.assertIsNone(mm.condition(a[:1], y[:1])["max_delete"])
        self.assertIsNone(mm.condition(a[:0], y[:0])["inverse_area"])

    def test_topology(self):
        # The fourth high face touches only a vertex. The third is below threshold.
        f = np.array([[0, 1, 2], [1, 2, 3], [2, 3, 4], [4, 5, 0]])
        y, a = np.array([6., 4., -9., 5.]), np.ones(4)
        for bias in (0, 50):
            x = mm.connected(f, a, y+bias, 1)
            self.assertEqual(x["count"], 2)
            self.assertAlmostEqual(x["mean"], 5+bias)
            self.assertEqual(mm.connected(f, a, y+bias, -1)["count"], 1)

    def test_fuzzy_and_kitagawa(self):
        d = np.array([[0., 1.], [.4, .6], [.5, .5], [1., 0.]])
        w = mm.soft(d, 1.)
        np.testing.assert_allclose(w+mm.soft(d[:, ::-1], 1.), 1.)
        self.assertTrue(np.all(np.diff(w) < 0))
        self.assertEqual(w[2], .5)
        for bias in (0., -200.):
            a = np.ones(4)
            s = mm.split(a, np.array([2., 2., 2., 6.])+bias, np.array([1., 1., 1., 0.]))
            n = mm.split(a, np.array([1., 4., 4., 4.])+bias, np.array([1., 0., 0., 0.]))
            np.testing.assert_allclose(mm.kitagawa(s, n), [.5, 1., -1.75])
            self.assertIsNone(mm.kitagawa(s, mm.split(a, a, a)))

    def test_vertex_sources(self):
        z = dict(coords=np.diag([2., 3., 4.]), symbols=np.array(["O", "H", "C"]),
                 verts=np.zeros((1, 3)), V=np.array([7.]))
        x = mm.nuclear(z, [0, 1])[0]
        np.testing.assert_allclose(x[:3]/mm.HA2KCAL, [4, 1/3, 1.5])
        self.assertAlmostEqual(x.sum(), 7.)
        z["coords"][0] = 0.
        with self.assertRaisesRegex(ValueError, "nucleus"):
            mm.nuclear(z, [0, 1])

    def test_saved_fixture(self):
        with np.load(ROOT/"fixtures"/"records"/"nitrite.npz") as z:
            g = mm.geometry(z)
            np.testing.assert_array_equal(g[7][mm.B], z["tri_atom_"+mm.B])
            rows = mm.transfer(g)
            self.assertEqual(mm.association(rows)["paired"], 3)
            self.assertIsNone(mm.association(rows[:2])["spearman"])
            rows[0]["shift"] = None
            self.assertEqual(mm.association(rows)["paired"], 2)

    def test_panel(self):
        with TemporaryDirectory() as tmp:
            d, pins = Path(tmp), {}
            for i, role in enumerate(mm.attr.margin.ROLES):
                rec, data = synthetic(i)
                blob = BytesIO()
                np.savez(blob, **data)
                raw = mm.study.stable(rec)
                (d/(role+".json")).write_bytes(raw)
                (d/(role+".npz")).write_bytes(blob.getvalue())
                pins[role] = [mm.study.digest(raw), mm.study.digest(blob.getvalue())]
            result = mm.run(d, pins, 0, 4, 1)
            self.assertTrue(mm.study.stable(result))
            for name in ("primary", "control"):
                for rule, report in result["sites"][name]["results"].items():
                    for key, hard in report["hard"].items():
                        self.assertAlmostEqual(sum(hard["sources"].values()), hard["combined"])
                        self.assertAlmostEqual(report["fuzzy"][key]["combined"], hard["combined"])
                    self.assertAlmostEqual(report["adaptive_bound"]["margin"],
                                           report["adaptive"]["margin"]["combined"])
                    for row in result["sites"][name]["rows"]:
                        self.assertEqual(len(row[rule]["adaptive"]["levels"]), 2)
            pins["singleton"][1] = "tampered"
            with self.assertRaisesRegex(ValueError, "pin"):
                mm.run(d, pins, 0, 4, 1)
