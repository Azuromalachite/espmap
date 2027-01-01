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

    def test_semantic_reseal(self):
        for name, bad in (("retained", []), ("clusters", [-1, -1]),
                          ("minimized", dict(xyz_angstrom=[], f64le_sha256="bad"))):
            row = copy.deepcopy(self.left["payload"])
            cell = row["cells"][0]
            cell["stages"][name] = bad
            cell["hashes"][name] = audit.sha(bad)
            with self.subTest(name=name), self.assertRaises(ValueError):
                audit.square(self.a, self.b, audit.seal("cross-row", row), self.right)

    def test_scan(self):
        result = audit.scan(self.a, self.b)["payload"]
        for direction in result["directions"]:
            self.assertEqual(direction["count_changing_draws"], [])
            self.assertEqual(direction["thresholds"][2]["count"], direction["base_count"])
            self.assertAlmostEqual(direction["incoming"][0]["nearest_all"]["all_atom"], 0., places=5)
        self.assertEqual(audit.circular_delta(179, -179), 2)
        self.assertEqual(audit.circular_delta(-179, 179), -2)

    def sample(self):
        raw = audit.study.stable(dict(PLAN, draws=1))
        refs, groups = [], []
        identity = dict(inchi_key="BTANRVKWQNVYAZ-BYPYZUCNSA-N", formal_charge=0)
        for seed in (42, 43):
            g = dict(seed=seed, ligand_id="L", embedded=1, basins=[],
                     generator_version=audit.rdBase.rdkitVersion,
                     attrition=dict(status="reconciled", mmff_failed=0, cip_failed=0, outside_basins=0))
            refs.append(g)
            groups.append(audit.bc.generate(g, identity, SPEC, 1))
        inventory = dict(result=dict(groups=refs, ligands={"L": identity}, level="inventory_only"))
        report = dict(schema="espmap.basin-coordinates/2", claims_allowed=False, groups=groups,
                      level="regenerated", rdkit_build=audit.rdBase.rdkitBuild,
                      implementation_sha256=audit.study.digest(Path(audit.bc.__file__).read_bytes()),
                      rdkit_version=audit.rdBase.rdkitVersion,
                      inventory_sha256=audit.sha(inventory),
                      spec_sha256=audit.study.digest(raw), status="quarantined")
        return report, raw, inventory

    def test_union_and_stereo(self):
        report, spec, inventory = self.sample()
        result = audit.union(report, spec, "L", inventory)["payload"]
        self.assertEqual(result["input_status"], "quarantined")
        self.assertTrue(all("4" in x["hydroxyls"] for x in result["members"]))
        report["groups"][0]["conformers"][0]["geometry"]["xyz_angstrom"][0][0] += 1
        with self.assertRaisesRegex(ValueError, "geometry drift"):
            audit.union(report, spec, "L", inventory)

    def test_inventory_and_quarantine(self):
        original, spec, inventory = self.sample()
        for field in ("status", "missing", "source_id", "seed", "total_basins", "embeddings",
                      "inventory_sha256", "discrepancies", "minima"):
            report = copy.deepcopy(original)
            group = report["groups"][0]
            if field == "status":
                report[field] = "summary_consistent"
            elif field == "missing":
                report["groups"].pop()
            elif field in ("source_id", "embeddings"):
                group["conformers"][0][field] = 999
            elif field == "inventory_sha256":
                report[field] = "wrong"
            elif field in ("minima", "discrepancies"):
                group[field] = []
            else:
                group[field] = -1
            with self.subTest(field=field), self.assertRaises(ValueError):
                audit.union(report, spec, "L", inventory)

    def scenario(self):
        report, spec, inventory = self.sample()
        return audit.union(report, spec, "L", inventory)["payload"]

    def test_conditional_bounds(self):
        rows = [dict(seed=seed, state="axial", embeddings=count, basin=i, heavy_basin=0, source_id=i)
                for seed, counts in [(42, [1, 3]), (43, [3, 1])] for i, count in enumerate(counts)]
        payload = dict(input_status="quarantined", members=rows, draws=4, all_atom=2, heavy_atom=1,
                       coverage=audit.occupancy(rows), seed_tv=audit.seed_tv(rows),
                       stability=[dict(seed=seed, **audit.sensitivity([x for x in rows if x["seed"] == seed]))
                                  for seed in (42, 43)])
        data = (ROOT/"bench/site_partition.jsonl").read_bytes()
        plan = audit.study.read((ROOT/"bench/studies/partition.json").read_bytes())
        result = audit.risk(audit.seal("basin-union", payload), plan, data)
        self.assertFalse(result["claims_allowed"])
        fine, coarse = result["payload"]["joint"]
        self.assertEqual(fine["tv"], dict(draw_weighted=.5, equal_basin=0))
        self.assertEqual(coarse["tv"]["draw_weighted"], 0)
        effects = result["payload"]["effects"]
        bounds = effects[0]["conditional_bounds_kcal_mol"]
        self.assertEqual(len(bounds["equal_basin"]), 22)
        for site, rules in bounds["equal_basin"].items():
            for rule, value in rules.items():
                self.assertAlmostEqual(value, fine["conditional_bounds_kcal_mol"]["draw_weighted"][site][rule])
                self.assertAlmostEqual(value, 2*bounds["draw_weighted"][site][rule])
        payload["stability"][0]["omissions"][0]["lost_mass"]["equal_basin"] = 0
        with self.assertRaisesRegex(ValueError, "omission drift"):
            audit.risk(audit.seal("basin-union", payload), plan, data)

    def challenge(self, kind, payload):
        data = (ROOT/"bench/site_partition.jsonl").read_bytes()
        plan = audit.study.read((ROOT/"bench/studies/partition.json").read_bytes())
        return audit.risk(audit.seal(kind, payload), plan, data)["payload"]

    def test_scan_census(self):
        original = audit.scan(self.a, self.b)["payload"]
        self.assertFalse(self.challenge("draw-scan", original)["effects"])
        for what in ("empty", "duplicate", "overflow", "distance", "target", "bool"):
            payload = copy.deepcopy(original)
            incoming = payload["directions"][0]["incoming"]
            if what == "empty":
                payload["directions"] = []
            elif what == "duplicate":
                incoming.append(incoming[0])
            elif what == "overflow":
                incoming[0]["count"] = 999
            elif what == "distance":
                incoming[0]["nearest_all"]["all_atom"] = -1
            elif what == "target":
                incoming[0]["nearest_heavy"]["target"] = 99
            else:
                incoming[0]["source"] = False
            with self.subTest(what=what), self.assertRaises(ValueError):
                self.challenge("draw-scan", payload)

    def test_unmatched_scenario(self):
        def match(rms):
            return dict(target=0, all_atom=rms, heavy=0., same_all_atom=rms < .25, same_scaffold=True)

        def entry(i, count, rms):
            return dict(source=i, count=count, nearest_all=match(rms), nearest_heavy=match(rms))

        dirs = [dict(incoming=[entry(0, 9, .1), entry(1, 1, .25)], base_count=1, swapped_counts=[1]*10),
                dict(incoming=[entry(0, 10, .1)], base_count=2, swapped_counts=[2]*10)]
        for i, d in enumerate(dirs):
            d["base_members"] = [dict(source=x["source"], count=x["count"]) for x in dirs[1-i]["incoming"]]
            d["count_changing_draws"] = []
        result = self.challenge("draw-scan", dict(directions=dirs))
        self.assertEqual(len(result["effects"]), 1)
        self.assertEqual(result["effects"][0]["lost_mass"], dict(equal_basin=.5, draw_weighted=.1))

    def test_member_guards(self):
        original = self.scenario()
        for key, value in (("embeddings", -1), ("embeddings", True), ("embeddings", 2),
                           ("source_id", -1), ("state", "other"), ("heavy_basin", 99)):
            payload = copy.deepcopy(original)
            payload["members"][0][key] = value
            with self.subTest(key=key, value=value), self.assertRaises(ValueError):
                self.challenge("basin-union", payload)
        original["seed_tv"][0]["basin"]["tv"]["draw_weighted"] = 2.
        with self.assertRaisesRegex(ValueError, "TV drift"):
            self.challenge("basin-union", original)

    def test_energy_chiral_lineage(self):
        contract = self.a["payload"]["contract"]
        original = self.left["payload"]["cells"][0]["stages"]
        for defect in ("energy", "stereocentre", "lineage"):
            stages = copy.deepcopy(original)
            if defect == "energy":
                stages["kcal_mol"][-1] += .5
            elif defect == "stereocentre":
                xyz = stages["minimized"]["xyz_angstrom"]
                for point in xyz[-1]:
                    point[0] *= -1
                m = audit.bc.molecule(SPEC)
                audit.restore(m, xyz)
                stages["minimized"] = audit.frame(m, range(2))
            else:
                stages["raw"] = stages["minimized"]
            with self.subTest(defect=defect), self.assertRaisesRegex(ValueError, defect):
                audit.verify_cell(contract, stages)

    def test_report_energy(self):
        report, spec, inventory = self.sample()
        report["groups"][0]["minima"][0]["kcal_mol"] += .5
        with self.assertRaisesRegex(ValueError, "energy drift"):
            audit.verify_report(report, spec, inventory)

    def test_shift_and_bound(self):
        delta = audit.distribution_change({0: 15, 1: 85}, {0: 14, 1: 85, 2: 1})
        self.assertEqual(delta["tv"]["draw_weighted"], .01)
        self.assertAlmostEqual(delta["tv"]["equal_basin"], 1/3)
        from itertools import product
        for field, weight in (("draw", "draw_weighted"), ("equal", "equal_basin")):
            extremum = max(abs(sum(x[field]*v for x, v in zip(delta["changes"], values)))
                           for values in product((-2., 3.), repeat=3))
            self.assertAlmostEqual(extremum, 5*delta["tv"][weight])

    def test_rescue(self):
        with self.assertRaisesRegex(ValueError, "incompatible rescue"):
            audit.rescue(self.a, self.b, 0)
        donor = audit.capture(PLAN, "L", 41)
        out = audit.rescue(self.a, donor, 0)
        self.assertFalse(out["claims_allowed"])
        self.assertEqual(out["payload"]["seeds"], [42, 41])
        self.assertTrue(out["payload"]["trials"])
        for trial in out["payload"]["trials"]:
            self.assertFalse(trial["nearest"]["same_all_atom"])
            self.assertAlmostEqual(sum(x["draw"] for x in trial["transfer"]["changes"]), 0.)
        stages = self.left["payload"]["cells"][0]["stages"]
        identity = audit.transfer(SPEC, stages, stages)
        self.assertEqual(identity["tv"]["draw_weighted"], 0.)

    def test_existing_site_omission(self):
        data = (ROOT/"bench/site_partition.jsonl").read_bytes()
        plan = audit.study.read((ROOT/"bench/studies/partition.json").read_bytes())
        output = audit.jackknife(plan, data)["payload"]["equal_weight_delta_kcal_mol"]
        self.assertEqual(len(output), 22)
        for rules in output.values():
            for shifts in rules.values():
                self.assertEqual(len(shifts), 10)
                self.assertAlmostEqual(sum(shifts.values()), 0.)
