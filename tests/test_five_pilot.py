"""Diagnostic protocol tests. No solver runs or private inputs."""
import copy
from pathlib import Path
import sys
import unittest
from tempfile import TemporaryDirectory

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT/"bench"))
try:
    import five_pilot as pilot
finally:
    sys.path.pop(0)


class Pilot(unittest.TestCase):
    def test_pin(self):
        with TemporaryDirectory() as d:
            p = Path(d)/"plan"
            p.write_bytes(b"{}")
            pin = pilot.study.digest(p.read_bytes())
            self.assertEqual(pilot.pinned(p, pin), {})
            p.write_bytes(b"{}\n")
            with self.assertRaisesRegex(ValueError, "pin"):
                pilot.pinned(p, pin)

    def test_source(self):
        group = dict(seed=3, ligand_id="L", conformers=[dict(source_id=1)], minima=[{}, {"i": 1}])
        report = dict(groups=[group], status="quarantined", claims_allowed=False,
                      schema="espmap.basin-coordinates/2")
        self.assertEqual(pilot.select(report, "L", 3, 1), {"i": 1})
        for i in (-1, 0, 2, True):
            with self.assertRaises(ValueError):
                pilot.select(report, "L", 3, i)

    def test_contrasts(self):
        values = {k: dict.fromkeys(pilot.study.RULES, i) for i, k in enumerate(pilot.ROLES)}
        for row in pilot.summarize(values).values():
            self.assertEqual(row, dict(neighbor=-1, donor=-2, recovery=-3, reference=-4))
        del values["donor"]
        with self.assertRaises(ValueError):
            pilot.summarize(values)

    def test_result_guards(self):
        # Adapt a public record in memory solely to exercise the expected schema.
        from espmap.records import record_key
        rec = pilot.study.read((ROOT/"fixtures/records/Z3Z13-18OAc_extended.json").read_bytes())
        rec["key_fields"]["analysis"]["geometry_method"] = "mmff94s"
        rec["analysis_key"] = record_key(rec["key_fields"]["analysis"])
        site = rec["sites"]["reaction_sites"][0]
        site["source"] = "default:index"
        geom = rec["geometry"]
        m = dict(symbols=geom["symbols"], site=site["atoms"])
        xyz = ("n\ntest\n"+"\n".join(s+" "+" ".join(map(str, v)) for s, v in
                                  zip(geom["symbols"], geom["xyz_angstrom"]))).encode()
        self.assertEqual(set(pilot.read_value(rec, m, xyz)), set(pilot.study.RULES))
        for key in ("input", "electronic", "sites", "surface"):
            bad = copy.deepcopy(rec)
            bad["validity"][key] = False
            with self.assertRaises(ValueError):
                pilot.read_value(bad, m, xyz)
        for defect in ("coordinate", "site", "method", "missing", "gpu"):
            bad = copy.deepcopy(rec)
            row = bad["sites"]["reaction_sites"][0]
            if defect == "coordinate":
                bad["geometry"]["xyz_angstrom"][0][0] += .01
            elif defect == "site":
                row["atoms"] = []
            elif defect == "method":
                bad["key_fields"]["analysis"]["spacing_bohr"] = .3
            elif defect == "missing":
                row["radius_scaled"]["area_A2"] = 0.
            else:
                bad["settings"]["gpu"] = True
            with self.subTest(defect=defect), self.assertRaises(ValueError):
                pilot.read_value(bad, m, xyz)
