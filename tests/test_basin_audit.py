"""Tiny CPU-only contracts. Simulated binary identities exercise refusal paths."""
import copy
from pathlib import Path
import sys
import unittest
from unittest.mock import patch

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT/"bench"))
try:
    import basin_audit as audit
finally:
    sys.path.pop(0)

SPEC = dict(smiles="CC[C@H](C)O", center=2, cip="S", methylene=1, anchor=2,
            optional_oh=4, dihedral=[0, 1, 2, 3])
PLAN = dict(draws=2, ligands={"L": SPEC})


class Audit(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.a = audit.capture(PLAN, "L", 42)
        cls.env = dict(cls.a["payload"]["environment"], binaries={"test": "simulated"})
        with patch.object(audit, "build", return_value=cls.env):
            cls.b = audit.capture(PLAN, "L", 42)
            cls.right = audit.row(cls.a, cls.b)
        cls.left = audit.row(cls.a, cls.b)

    def test_square_and_raw(self):
        report = audit.square(self.a, self.b, self.left, self.right)
        self.assertFalse(report["claims_allowed"])
        self.assertTrue(self.a["payload"]["environment"]["binaries"])
        for c in report["payload"]["fixed_input"]:
            self.assertTrue(all(c["equal"].values()))
        stages = self.left["payload"]["cells"][0]["stages"]
        self.assertEqual(stages["raw"], self.a["payload"]["raw"])
        self.assertEqual(len(stages["clusters"]), 2)
        self.assertNotEqual(stages["raw"], stages["minimized"])

    def test_mixed_seed(self):
        with self.assertRaisesRegex(ValueError, "incompatible"):
            audit.row(self.a, audit.capture(PLAN, "L", 41))

    def test_swapped_environment(self):
        with self.assertRaisesRegex(ValueError, "environment"):
            audit.square(self.a, self.b, self.right, self.left)

    def test_stage_drift_after_reseal(self):
        row = copy.deepcopy(self.left["payload"])
        row["cells"][0]["stages"]["kcal_mol"][0] += 1
        with self.assertRaisesRegex(ValueError, "stage drift"):
            audit.square(self.a, self.b, audit.seal("cross-row", row), self.right)

    def test_raw_drift(self):
        obj = copy.deepcopy(self.a)
        obj["payload"]["raw"]["xyz_angstrom"][0][0][0] += .01
        with self.assertRaisesRegex(ValueError, "digest"):
            audit.row(obj, self.b)
        with self.assertRaisesRegex(ValueError, "coordinates drift"):
            audit.minimize(obj["payload"])

    def test_seed_resampling(self):
        rows = [dict(seed=i, embeddings=2, basin=0) for i in (3, 1, 2)]
        rows.append(dict(seed=2, embeddings=1, basin=1))
        result = audit.occupancy(rows)
        self.assertAlmostEqual(result["coverage"][1]["bootstrap_absence"], 8/27)
        self.assertEqual(result["leave_one_seed_out"][1]["missing"], [1])
        self.assertEqual(result["coverage"][1]["retained_draws"], [0, 1, 0])

    def test_omission(self):
        rows = [dict(state="equatorial", embeddings=9, basin=0),
                dict(state="axial", embeddings=1, basin=1)]
        case = audit.sensitivity(rows)["omissions"][1]
        self.assertAlmostEqual(case["delta"]["draw_weighted"], .1)
        self.assertEqual(case["delta"]["equal_basin"], .5)
        self.assertIsNone(audit.sensitivity(rows[:1])["omissions"][0]["delta"])

    def test_ambiguous_linkage(self):
        m = audit.bc.molecule(SPEC)
        points = self.a["payload"]["raw"]["xyz_angstrom"]
        audit.restore(m, points+points[:1])
        with patch.object(audit.rdMolAlign, "GetBestAlignmentTransform",
                          side_effect=[(.1,), (.1,), (.4,)]):
            with self.assertRaisesRegex(ValueError, "non-transitive"):
                audit.partition(m)

    def test_union_and_stereo(self):
        spec = audit.study.stable(PLAN)
        groups = []
        for seed in (42, 43):
            g = dict(seed=seed, ligand_id="L", embedded=2, basins=[],
                     generator_version=audit.rdBase.rdkitVersion,
                     attrition=dict(status="reconciled", mmff_failed=0, cip_failed=0, outside_basins=0))
            identity = dict(inchi_key="BTANRVKWQNVYAZ-BYPYZUCNSA-N", formal_charge=0)
            groups.append(audit.bc.generate(g, identity, SPEC, 2))
        report = dict(schema="espmap.basin-coordinates/1", claims_allowed=False, groups=groups,
                      spec_sha256=audit.study.digest(spec), status="quarantined")
        result = audit.union(report, spec, "L")["payload"]
        self.assertEqual(result["input_status"], "quarantined")
        self.assertTrue(all("4" in x["hydroxyls"] for x in result["members"]))
        groups[0]["conformers"][0]["geometry"]["xyz_angstrom"][0][0] += 1
        with self.assertRaisesRegex(ValueError, "geometry drift"):
            audit.union(report, spec, "L")

    def test_existing_site_omission(self):
        data = (ROOT/"bench/site_partition.jsonl").read_bytes()
        plan = audit.study.read((ROOT/"bench/studies/partition.json").read_bytes())
        output = audit.jackknife(plan, data)["payload"]["equal_weight_delta_kcal_mol"]
        self.assertEqual(len(output), 22)
        for rules in output.values():
            for shifts in rules.values():
                self.assertEqual(len(shifts), 10)
                self.assertAlmostEqual(sum(shifts.values()), 0.)
