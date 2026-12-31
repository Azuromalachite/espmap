"""CPU-only common path, independent bounds and archive regressions."""
from io import BytesIO
from itertools import product
from pathlib import Path
import sys
from tempfile import TemporaryDirectory
import unittest

import numpy as np

from test_mesh_attribution import synthetic

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT/"bench"))
try:
    import mesh_path as mp
finally:
    sys.path.pop(0)

A, B = mp.study.RULES


def toy(v, times=(-1., .25, .75, 2.), tie=(True,)*4, areas=(1.,)*4):
    return mp.patch(np.array(times), np.array(tie), np.array(areas), np.array(v),
                    np.column_stack((np.arange(4), np.zeros(4, int))))


class Paths(unittest.TestCase):
    def test_hidden_and_minimal(self):
        for bias in (0., 100.):
            a = toy(np.array([2., -2., 5., 3.])+bias)
            b = toy(np.ones(4)+bias)
            d = mp.scan([a, b], A)["contrasts"]["primary"]
            np.testing.assert_allclose(d["endpoints"], [.25, .5])
            self.assertAlmostEqual(d["path"]["low"], -.5)
            self.assertEqual(d["witness"]["changed_faces"], {"0": [[1, 0]], "1": [[1, 0]]})
            self.assertEqual(d["witness"]["count"], 2)
            self.assertAlmostEqual(d["combined"], 1.)

    def test_ties_including_endpoints(self):
        for t in (0., .5, 1.):
            p = toy([1., 2., 3., 4.], (-1., t, t, 2.), (True, False, True, True))
            k, _, m = mp.trace(p, np.array([t-.01, t, t+.01]))
            np.testing.assert_array_equal(k, [1, 2, 3])
            self.assertEqual(m[1], 2.)

    def test_exhaustive_bounds(self):
        rng = np.random.default_rng(333)
        for _ in range(10):
            rows = [toy(rng.normal(size=4), areas=rng.uniform(.01, 3, 4)) for _ in range(3)]
            cases = []
            for p in rows:
                a, v = p["a"], p["v"]
                choices = []
                for x, y in product((False, True), repeat=2):
                    m = np.array([True, x, y, False])
                    choices.append((a[m].sum()/a.sum(), np.average(v[m], weights=a[m])))
                values = [x[1] for x in choices]
                np.testing.assert_allclose(p["info"]["mean_limits"], [min(values), max(values)])
                cases.append(choices)
            for d in mp.scan(rows, B)["contrasts"].values():
                limits = d["arbitrary_band"]
                for s, n, r in product(*cases):
                    term = sum(-w*(s[0]+q[0])*(s[1]-q[1])/2
                               for w, q in zip(d["weights"][1:], [n, r]))
                    self.assertLessEqual(limits["low"]-1e-10, term)
                    self.assertGreaterEqual(limits["high"]+1e-10, term)

    def test_missing_support(self):
        a = toy([1., 2., 3., 4.])
        b = toy([1., 2., 3., 4.], (.2, .3, .4, 2.))
        d = mp.scan([a, a, b], A)["contrasts"]
        self.assertEqual(d["primary"]["path"]["status"], "unresolved")
        self.assertEqual(d["recovery"]["path"]["status"], "unavailable")
        self.assertEqual(d["between"]["arbitrary_band"]["status"], "unavailable")

    def test_pinned_two_sites(self):
        with TemporaryDirectory() as tmp:
            d, pins = Path(tmp), {}
            for i, role in enumerate(mp.attr.margin.ROLES):
                rec, data = synthetic(i)
                blob = BytesIO()
                np.savez(blob, **data)
                raw = mp.study.stable(rec)
                (d/(role+".json")).write_bytes(raw)
                (d/(role+".npz")).write_bytes(blob.getvalue())
                pins[role] = [mp.study.digest(raw), mp.study.digest(blob.getvalue())]
            result = mp.run(d, pins, 0, 4)
            self.assertFalse(result["claims_allowed"])
            self.assertTrue(mp.study.stable(result))
            for site, atom in (("primary", 0), ("control", 4)):
                x = result["sites"][site]
                self.assertEqual(x["frame"][0], atom)
                for rule in (A, B):
                    for level in x["levels"][rule]:
                        c = level["contrasts"]
                        self.assertAlmostEqual(c["margin"]["combined"],
                                               abs(c["primary"]["combined"])-abs(c["recovery"]["combined"]))
            pins["neighbor"][1] = "bad"
            with self.assertRaisesRegex(ValueError, "pin"):
                mp.run(d, pins, 0, 4)

    def test_saved_carbon_witness_and_refinement(self):
        frames, direct = [], []
        for label in ("extended", "folded"):
            path = ROOT/"fixtures"/"records"/("Z3Z13-18OAc_"+label+".npz")
            with np.load(path, allow_pickle=False) as z:
                symbols = z["symbols"].tolist()
                ids = [5, 27, 28]
                frames.append(mp.extract(z, symbols, ids, 2))
                xyz = z["coords"]*mp.BOHR
                c, a, v, owners = mp.attr.mesh.triangle_data(
                    z["verts"]*mp.BOHR, z["faces"], z["V"], xyz, symbols)
                mask = np.isin(owners[B], ids)
                direct.append((np.linalg.norm(c[mask, None]-xyz[ids], axis=2), a[mask], v[mask],
                               np.flatnonzero(mask)))
        r = mp.compare(frames, 2)
        self.assertEqual(r["across_rules_and_depths"]["primary"]["path"]["status"], "unavailable")
        base, first, second = [x["contrasts"]["primary"] for x in r["levels"][B]]
        np.testing.assert_allclose(base["endpoints"], [.00674944335, .42388250862])
        self.assertAlmostEqual(base["path"]["low"], -.00453276322)
        self.assertAlmostEqual(first["path"]["low"], .00254068522)
        self.assertAlmostEqual(second["path"]["low"], .00347265612)
        w = base["witness"]
        terms = []
        for j, (d, a, v, faces) in enumerate(direct):
            radii = np.array([mp.BONDI[k] for k in ("C", "H", "H")])
            selected = (d/radii**w["parameter"]).argmin(axis=1) == 0
            changed = selected != ((d/radii).argmin(axis=1) == 0)
            self.assertEqual(sorted(w["changed_faces"][str(j)]), [[i, 0] for i in faces[changed]])
            terms.append((a[selected].sum()/a.sum(), np.average(v[selected], weights=a[selected])))
        (p, x), (q, y) = terms
        self.assertAlmostEqual(w["value"], (p+q)*(x-y)/2)
        self.assertLess(w["value"], 0.)
