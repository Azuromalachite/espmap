"""Synthetic and archived fixed-mesh controls, no quantum calculations."""
import copy
from io import BytesIO
from pathlib import Path
import sys
from tempfile import TemporaryDirectory
import unittest

import numpy as np
from scipy.spatial import ConvexHull
from espmap.constants import BOHR
from espmap.sites import site_report

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT/"bench"))
try:
    import mesh_attribution as ma
finally:
    sys.path.pop(0)

mesh, study = ma.mesh, ma.study
A, B = study.RULES


def synthetic(i, offset=0., rotation=None):
    rng = np.random.default_rng(51)
    points = rng.normal(size=(650, 3))
    points *= 3/np.linalg.norm(points, axis=1)[:, None]
    faces = ConvexHull(points).simplices
    xyz = np.array([[1.3, 0., 0.], [1.6, .9, .1*i], [.35, -.6, 0.],
                    [-.35, .6, 0.], [-1.3, 0., 0.], [-1.6, -.9, 0.]])
    symbols = ["O", "H", "C", "C", "O", "H"]
    bonds = [[0, 1, 1], [0, 2, 1], [2, 3, 1], [3, 4, 1], [4, 5, 1]]
    v = points[:, 0] + points[:, 1]**2 + (.1+i)*points[:, 2] + offset
    if rotation is not None:
        xyz, points = xyz@rotation+3, points@rotation+3
    sites = site_report(points, faces, v, xyz, symbols)
    owners = mesh.triangle_data(points, faces, v, xyz, symbols)[3]
    valid = dict(input=True, electronic=True, surface=True, sites=True)
    rec = dict(schema="espmap.record/1", validity=valid, input=dict(structure_verified=True),
               geometry=dict(sha1=str(i), symbols=symbols, xyz_angstrom=xyz.tolist(), bonds=bonds),
               results=dict(n_verts=len(points), surface=dict(problems=[]), electronic=dict(problems=[])),
               analysis_key=mesh.record_key({}), key_fields=dict(analysis={}), sites=sites)
    data = dict(verts=points/BOHR, faces=faces, V=v, coords=xyz/BOHR, symbols=np.array(symbols),
                validity=study.stable(valid).decode(), geometry_sha1=str(i), surface_problems="[]",
                units="coords, verts: bohr; V, vlim: kcal/mol", analysis_key=rec["analysis_key"],
                **{"tri_atom_"+k: x for k, x in owners.items()})
    return rec, data


def rows(**kwargs):
    return [ma.frames(*synthetic(i, **kwargs), 0, 4) for i in range(3)]


class Attribution(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.frames = rows()
        cls.result = ma.panel(cls.frames)

    def test_offset_and_proper_motion(self):
        rotation = np.linalg.qr(np.random.default_rng(7).normal(size=(3, 3)))[0]
        self.assertGreater(np.linalg.det(rotation), 0.)
        other = ma.panel(rows(offset=20., rotation=rotation))
        for name in ("primary", "control"):
            for rule in (A, B):
                a, b = [r["sites"][name]["rules"][rule]["contrasts"] for r in (self.result, other)]
                for key in a:
                    for axis in ("bond", "scaffold"):
                        np.testing.assert_allclose(a[key]["angular"][axis]["contributions"],
                                                   b[key]["angular"][axis]["contributions"], atol=1e-10)
                    for term in ma.NAMES:
                        self.assertAlmostEqual(a[key]["native"]["components"][term],
                                               b[key]["native"]["components"][term])

    def test_orthogonal_and_control(self):
        self.assertEqual(np.dot(ma.CONTRASTS["between"], ma.CONTRASTS["within"]), 0.)
        for rule in (A, B):
            a, b = [self.result["sites"][k]["rules"][rule] for k in ("primary", "control")]
            s, n, r = a["means"]
            self.assertAlmostEqual(a["contrasts"]["between"]["value"], (s+r)/2-n)
            self.assertAlmostEqual(a["contrasts"]["margin"]["value"], abs(s-n)-abs(s-r))
            self.assertAlmostEqual(self.result["primary_minus_control"][rule]["within"],
                                   r-s-b["contrasts"]["within"]["value"])
            self.assertNotEqual(a["contrasts"]["primary"]["angular"]["bond"]["contributions"],
                                a["contrasts"]["primary"]["angular"]["scaffold"]["contributions"])

    def test_bounds(self):
        x = self.result["sites"]["primary"]
        for rule in (A, B):
            for c in x["rules"][rule]["contrasts"].values():
                for term in ma.NAMES:
                    bounds = c["independent_range"][term]
                    for v in c["common_internal"].values():
                        self.assertLessEqual(bounds["low"], v["components"][term])
                        self.assertGreaterEqual(bounds["high"], v["components"][term])
        self.assertEqual(ma.span([-1, 1])["status"], "unresolved")
        self.assertEqual(ma.span([1, None])["status"], "unavailable")
        self.assertEqual(ma.span([1, 2])["status"], "positive")

    def test_shifted_area_terms(self):
        def row(w, bias):
            return dict(refined=dict(area=1., mean=2*w+bias),
                        atoms=[dict(area=1-w, mean=bias), dict(area=w, mean=2+bias)])
        out = [ma.margin.atom_terms([row(w, bias) for w in (.3, .6, .2)], np.array([1., -1., 0.]))
               for bias in (0., 20.)]
        self.assertAlmostEqual(out[0]["cancellation"]["fraction"], out[1]["cancellation"]["fraction"])
        self.assertNotEqual(out[0]["offset_sensitive_split"]["fraction"],
                            out[1]["offset_sensitive_split"]["fraction"])

    def test_archived_internal_assignment(self):
        # Fixed carbon + hydrogen patches, independent of the hydroxyl fixture.
        changes = []
        for name in ("extended", "folded"):
            path = ROOT/"fixtures/records"/("Z3Z13-18OAc_"+name+".json")
            rec = study.read(path.read_bytes())
            with np.load(path.with_suffix(".npz")) as a:
                xyz, symbols = a["coords"]*BOHR, rec["geometry"]["symbols"]
                c, ar, v, owners = mesh.triangle_data(a["verts"]*BOHR, a["faces"], a["V"], xyz, symbols)
            for site in rec["sites"]["reaction_sites"]:
                ids = sorted(site["atoms"], key=lambda i: symbols[i] == "H")
                if len(ids) < 2 or any(symbols[i] != "H" for i in ids[1:]):
                    continue
                x = ma.repartition(c, ar, v, xyz, symbols, ids, np.isin(owners[A], ids))
                self.assertAlmostEqual(x[A]["refined"]["mean"], site[A]["V_area_mean_kcal_mol"])
                changes.append(abs(x[A]["atoms"][0]["area"]-x[B]["atoms"][0]["area"]))
        self.assertGreater(max(changes), 0.)

    def test_refuse(self):
        for key in ("geometry", "analysis_key", "symbols", "bonds"):
            bad = copy.deepcopy(self.frames)
            bad[1][key] = bad[0][key] if key == "geometry" else None
            with self.assertRaises(ValueError):
                ma.panel(bad)
        with self.assertRaises(ValueError):
            ma.frames(*synthetic(0), 0, 0)
        bad = copy.deepcopy(self.frames)
        bad[0]["sites"]["primary"]["rules"][A]["internal"][B]["atoms"][1]["mean"] = None
        result = ma.panel(bad)
        self.assertEqual(result["sites"]["primary"]["sign_checks"]["primary"]["all_assignments"]
                         ["hydrogen"]["status"], "unavailable")

    def test_pinned_files(self):
        with TemporaryDirectory() as tmp:
            d, pins = Path(tmp), {}
            for i, role in enumerate(ma.margin.ROLES):
                rec, data = synthetic(i)
                blob = BytesIO()
                np.savez(blob, **data)
                raw = study.stable(rec)
                (d/(role+".json")).write_bytes(raw)
                (d/(role+".npz")).write_bytes(blob.getvalue())
                pins[role] = [study.digest(raw), study.digest(blob.getvalue())]
            self.assertFalse(ma.run(d, pins, 0, 4)["claims_allowed"])
            pins["recovery"][1] = "wrong"
            with self.assertRaisesRegex(ValueError, "pin"):
                ma.run(d, pins, 0, 4)
