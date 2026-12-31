"""Synthetic controls and existing public records only."""
from pathlib import Path
import sys
import unittest

import numpy as np
from scipy.optimize import linprog

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT/"bench"))
try:
    import mesh_review as mesh
    import mesh_pair
    import mesh_bounds as bounds
finally:
    sys.path.pop(0)

study = mesh.study
A, B = study.RULES


class MeshTests(unittest.TestCase):
    def test_public_replay(self):
        count = 0
        for path in sorted((ROOT/"fixtures/records").glob("*.npz")):
            rec = path.with_suffix(".json")
            x = mesh.replay(rec, study.digest(rec.read_bytes()), path, study.digest(path.read_bytes()))
            self.assertTrue(x["invariant"])
            self.assertFalse(x["claims_allowed"])
            count += len(x["sites"])
            for site in x["sites"]:
                terms = site["overlap"]["nearest_minus_scaled_terms"]
                if terms is not None:
                    self.assertAlmostEqual(sum(terms.values()), site[A]["mean"]-site[B]["mean"])
        self.assertEqual(count, 57)

    def test_refusals(self):
        d = ROOT/"fixtures/records"
        rec = study.read((d/"benzene.json").read_bytes())
        with np.load(d/"benzene.npz", allow_pickle=False) as npz:
            original = dict(npz)
        for k in ("coords", "V", "faces", "tri_atom_radius_scaled", "analysis_key", "units"):
            data = {name: a.copy() for name, a in original.items()}
            if k in ("units", "analysis_key"):
                data[k] = "wrong"
            elif k == "faces":
                data[k][0, 0] = -1
            else:
                data[k].flat[0] += 1
            with self.subTest(k=k), self.assertRaises(ValueError):
                mesh.inspect_mesh(rec, data)
        with self.assertRaisesRegex(ValueError, "pin"):
            mesh.replay(d/"benzene.json", "wrong", d/"benzene.npz", "wrong")

    def test_shared_patch(self):
        a = np.array([3., 1., 2.])
        v = np.array([2., 6., -3.])
        x = mesh.split(a, v, np.array([True, True, False]), np.array([True, False, True]))
        self.assertEqual(x["jaccard"], .5)
        self.assertAlmostEqual(sum(x["nearest_minus_scaled_terms"].values()), 3.)
        empty = np.zeros(3, bool)
        self.assertIsNone(mesh.split(a, v, empty, empty)["jaccard"])

    def test_angular_frame(self):
        xyz = np.array([[0., 0, 0], [0., 0, 1], [1., 0, 0]])
        frame, = mesh.hydroxyls(["O", "H", "C"], [[0, 1, 1], [0, 2, 1]])
        c = np.array([[.1, .1, 2.], [-.2, -.1, -2.], [.1, -.3, .01]])
        weights, values, mask = np.array([2., 1., 4.]), np.array([5., -7., 2.]), np.ones(3, bool)
        x = mesh.direction(c, weights, values, mask, xyz, frame)
        self.assertEqual(x[12]["mean"], 5.)
        self.assertEqual(x[3]["mean"], -7.)
        self.assertEqual(sum(b["integral"] for b in x), 11.)
        q, _ = np.linalg.qr(np.random.default_rng(8).normal(size=(3, 3)))
        self.assertEqual(x, mesh.direction(c@q+2, weights, values, mask, xyz@q+2, frame))
        with self.assertRaisesRegex(ValueError, "azimuth"):
            mesh.direction(c, weights, values, mask, xyz, (0, 1, 1))

    def test_recomposition(self):
        def site(o, h, w):
            return dict(frame=[1, 2, 0], oxygen={A: dict(area=1-w, mean=o)},
                        hydrogen={A: dict(area=w, mean=h)},
                        combined={A: dict(area=1, mean=o*(1-w)+h*w)})
        a, b = site(-2, 4, .5), site(-1, 7, .25)
        result = mesh.oh_change(a, b, A)
        self.assertEqual(result["delta"], 0.)
        self.assertGreater(result["terms"]["area_mix"], 0.)
        self.assertIsNone(mesh.oh_change(a, site(1, 2, 0), A))

    def test_synthetic_hydroxyl(self):
        from espmap.sites import site_report
        from espmap.constants import BOHR
        # Synthetic octahedron, with a terminal OH in the supplied connectivity.
        p = 3*np.vstack([np.eye(3), -np.eye(3)])
        f = np.array([[i, j, k] for i in (0, 3) for j in (1, 4) for k in (2, 5)])
        xyz = np.array([[0., 0., 0.], [0., 0., 1.], [1.4, 0., 0.]])
        symbols, v = ["O", "H", "C"], np.arange(6.)
        sites = site_report(p, f, v, xyz, symbols)
        _, _, _, owners = mesh.triangle_data(p, f, v, xyz, symbols)
        valid = dict(input=True, electronic=True, surface=True, sites=True)
        rec = dict(schema="espmap.record/1", validity=valid, input=dict(structure_verified=True),
                   geometry=dict(sha1="test", symbols=symbols, xyz_angstrom=xyz, bonds=[[0, 1, 1], [0, 2, 1]]),
                   results=dict(n_verts=6, surface=dict(problems=[]), electronic=dict(problems=[])),
                   analysis_key=mesh.record_key({}), key_fields=dict(analysis={}), sites=sites)
        data = dict(verts=p/BOHR, faces=f, V=v, coords=xyz/BOHR, symbols=np.array(symbols),
                    validity=study.stable(valid).decode(), geometry_sha1="test", surface_problems="[]",
                    units="coords, verts: bohr; V, vlim: kcal/mol", analysis_key=rec["analysis_key"],
                    **{"tri_atom_"+k: x for k, x in owners.items()})
        out = mesh.inspect_mesh(rec, data)
        self.assertEqual(len(out["hydroxyls"]), 1)
        self.assertEqual(len(out["hydroxyls"][0]["sectors"][A]), 16)
        other = mesh.inspect_mesh(dict(rec, sites=site_report(p, f, v+1, xyz, symbols)), dict(data, V=v+1))
        out["inputs"], other["inputs"] = ["first"], ["second"]
        pair = mesh_pair.compare(out, other)["hydroxyls"][0]
        self.assertAlmostEqual(pair["first_minus_second"][A]["delta"], -1.)
        self.assertAlmostEqual(sum(pair["contrast_nearest_minus_scaled_terms"].values()), 0.)
        with self.assertRaises(ValueError):
            mesh_pair.compare(out, dict(other, analysis_key="drift"))

    def test_persistence(self):
        faces = np.array([[0, 1, 2], [1, 2, 3]])
        v = np.array([-3., 2., 2., -1.])
        p = mesh.persistence(faces, v, 1)
        self.assertEqual(p["essential"], [0])
        self.assertEqual([x["lifetime"] for x in p["finite"]], [3.])
        self.assertEqual(mesh.persistence(faces, -v, -1)["finite"][0]["lifetime"], 3.)
        self.assertEqual(mesh.persistence(faces, v*0, 1)["finite"], [])
        self.assertEqual(mesh.persistence(3-faces, v[::-1], 1)["finite"][0]["lifetime"], 3.)


class BoundsTests(unittest.TestCase):
    def test_lp_oracle(self):
        rng = np.random.default_rng(12)
        for n in (2, 5, 12):
            p, v = rng.dirichlet(np.ones(n)), rng.normal(size=n)
            ident = np.eye(n)
            constraint = np.vstack((np.c_[ident, -ident], np.c_[-ident, -ident],
                                    np.r_[np.zeros(n), np.ones(n)]))
            for radius in (0., .01, .18, .5, 1.):
                out = bounds.envelope(v.tolist(), p.tolist(), radius)
                for sign, name in ((1, "low"), (-1, "high")):
                    oracle = linprog(np.r_[sign*v, np.zeros(n)], A_ub=constraint,
                                     b_ub=np.r_[p, -p, 2*radius],
                                     A_eq=[np.r_[np.ones(n), np.zeros(n)]], b_eq=[1.])
                    self.assertTrue(oracle.success)
                    self.assertAlmostEqual(out[name]["mean"], sign*oracle.fun)

    def test_same_weights(self):
        plan = dict(support=["a", "b"], weights=[.5, .5], radii=[1.], values={A: [2, 4], B: [1, 3]})
        pair = bounds.sensitivity(plan)["scenarios"][0]["bounds"]["nearest_minus_scaled"]
        self.assertEqual(pair["low"]["mean"], pair["high"]["mean"])
        for bad in ([-1, 2], [.4, .4], [True, False]):
            with self.assertRaises(ValueError):
                bounds.sensitivity(dict(plan, weights=bad))

    def test_design(self):
        protocol = study.read((ROOT/"bench/studies/external_design.json").read_bytes())
        rows = []
        for stratum in protocol["strata"]:
            for split, count in protocol["per_stratum"].items():
                for _ in range(count):
                    i = str(len(rows))
                    rows.append(dict(id=i, parent=i, scaffold=i, source="control", license="control",
                                     stratum=stratum, split=split, charge=int(stratum == "ionic")))
        self.assertEqual(bounds.validate_panel(protocol, rows)["molecules"], 280)
        for key in ("id", "parent", "scaffold", "charge"):
            with self.assertRaises(ValueError):
                bounds.validate_panel(protocol, [dict(rows[0], **{key: rows[-1][key]})]+rows[1:])
        with self.assertRaises(ValueError):
            bounds.validate_panel(protocol, rows[:-1])
