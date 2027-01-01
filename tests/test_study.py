"""No numerical chemistry dependencies or network required."""
import hashlib
import importlib.util
import json
from pathlib import Path
import subprocess
import sys
import unittest

ROOT = Path(__file__).resolve().parents[1]
SCRIPT = ROOT / "bench/study.py"
spec = importlib.util.spec_from_file_location("study", SCRIPT)
study = importlib.util.module_from_spec(spec)
spec.loader.exec_module(study)
LEGACY = (ROOT / "bench/site_partition.jsonl").read_bytes()
NATIVE = [(ROOT / f"fixtures/records/Z3Z13-18OAc_{k}.json").read_bytes() for k in ("extended", "folded")]
SUMMARY = (b"ligand_id\tinchi_key\tmicrostate\tformal_charge\trdkit_version\tseed\tn_embedded\t"
           b"n_unique_within_3kcal\tn_eq_basins_3kcal\tn_ax_basins_3kcal\n"
           b"L\tAAAAAAAAAAAAAA-BBBBBBBBBB-C\tneutral\t0\t1.2.3\t42\t7\t2\t1\t1\n")
DETAIL = (b"ligand_id\tseed\tbasin_rank\trel_energy_kcal_mol\tembedding_count\tB_ring_state\tevidence_tier\n"
          b"L\t42\t1\t0\t3\tequatorial\tfixture\nL\t42\t2\t2.5\t2\taxial\tfixture\n")


def frozen(kind):
    return study.read((ROOT / f"bench/studies/{kind}.json").read_bytes())


class Study(unittest.TestCase):
    def test_frozen_public_replay(self):
        report = study.replay(frozen("records"), NATIVE)
        self.assertFalse(report["claims_allowed"])
        r = report["result"]
        self.assertEqual(len(r["coordinates"]), 2)
        self.assertEqual(len(r["mapped_sites"]), 21)
        self.assertEqual(r["protocol"]["analysis"]["spacing_bohr"], .26)
        self.assertEqual(r["uncertainty"]["excluded"], [])

    def test_order_and_bytes(self):
        for inputs in (NATIVE[::-1], [NATIVE[0]+b" ", NATIVE[1]], NATIVE[:1]*2):
            with self.assertRaises(ValueError):
                study.replay(frozen("records"), inputs)

    def test_manifest_schema(self):
        with self.assertRaises(ValueError):
            study.replay(dict(frozen("records"), schema="future"), NATIVE)

    def test_strict_json(self):
        for bad in ('{"a":1,"a":2}', '1e400', 'NaN', 'Infinity'):
            with self.assertRaises(ValueError):
                study.read(bad)

    def test_record_semantics_after_refreeze(self):
        def change_basis(r):
            fields = r["key_fields"]["analysis"]
            fields["basis"] = "other"
            r["analysis_key"] = hashlib.sha1(study.stable(fields)).hexdigest()

        for mutate in (change_basis, lambda r: r["geometry"]["xyz_angstrom"][0].append(0),
                       lambda r: r["geometry"]["xyz_angstrom"][0].__setitem__(0, 17),
                       lambda r: r["validity"].update(sites=False),
                       lambda r: r["geometry"].update(spin=2),
                       lambda r: r["provenance"].update(code="unknown"),
                       lambda r: r["sites"]["reaction_sites"][0].update(atoms=[0]),
                       lambda r: r["sites"]["reaction_sites"][0].update(source="index"),
                       lambda r: r["sites"]["reaction_sites"].pop()):
            row = study.read(NATIVE[1])
            mutate(row)
            blobs = [NATIVE[0], study.stable(row)]
            with self.assertRaises(ValueError):
                study.replay(study.plan("records", blobs), blobs)

    def test_label_order_invariance(self):
        row = study.read(NATIVE[1])
        row["sites"]["reaction_sites"].reverse()
        self.assertEqual(study.records(NATIVE), study.records([NATIVE[0], study.stable(row)]))

    def test_independent_evidence_after_refreeze(self):
        for change in (lambda r: r["validity"].update(electronic=False),
                       lambda r: r["validity"].update(surface=False),
                       lambda r: r["validity"].update(input=1),
                       lambda r: r["settings"].update(basis="sto-3g"),
                       lambda r: r["settings"].update(iso=.001),
                       lambda r: r["settings"].update(solvent="water"),
                       lambda r: r["settings"].update(xc="other"),
                       lambda r: r["settings"].update(density_fit=False),
                       lambda r: r["sites"]["atoms"][0].update(atom_map=999),
                       lambda r: r["sites"]["atoms"][0].update(index=1),
                       lambda r: r["sites"]["identity"].update(mapped_match=False),
                       lambda r: r["sites"]["reaction_sites"][0]["nearest_nucleus"].update(area_A2=0),
                       lambda r: r["sites"]["reaction_sites"][0]["radius_scaled"].update(
                           V_area_mean_kcal_mol=100.)):
            row = study.read(NATIVE[1])
            change(row)
            blobs = [NATIVE[0], study.stable(row)]
            with self.assertRaises(ValueError):
                study.replay(study.plan("records", blobs), blobs)

    def test_swapped_atom_maps(self):
        r = study.read(NATIVE[1])
        a, b = r["sites"]["atoms"][:2]
        a["atom_map"], b["atom_map"] = b["atom_map"], a["atom_map"]
        with self.assertRaisesRegex(ValueError, "protocol drift"):
            study.records([NATIVE[0], study.stable(r)])

    def test_attrition(self):
        fields = dict(n_mmff_failed=1, n_cip_failed=1, **{"n_unique_allatom_0.25A": 3})
        self.assertEqual(study.attrition(fields, [1, 2], 5)["outside_embeddings"], 3)
        for missing in (0, 1, 2):
            with self.assertRaises(ValueError):
                study.attrition(fields, [1, 2], missing)
        with self.assertRaises(ValueError):
            study.attrition(dict(n_mmff_failed=1), [1, 2], 0)
        with self.assertRaises(ValueError):
            study.attrition(dict(fields, n_mmff_failed=-1), [1, 2], 4)
        self.assertEqual(study.basins(SUMMARY, DETAIL)["groups"][0]["attrition"]["status"], "unresolved")

    def test_cutoffs_and_weights(self):
        rows = study.basins(SUMMARY, DETAIL.replace(b"2.5", b"2.0"))["groups"][0]
        cuts = rows["cutoffs_kcal_mol"]
        self.assertEqual(cuts["1"]["embeddings"], 3)
        self.assertEqual(cuts["2"]["equal_basin_fraction"], .5)
        self.assertEqual(cuts["2"]["embedding_fraction"], .6)
        self.assertEqual(cuts["2"], cuts["3"])
        with self.assertRaises(ValueError):
            study.basins(SUMMARY.replace(b"1.2.3", b"unknown"), DETAIL)

    def test_missing_surface_counted(self):
        r = study.read(NATIVE[1])
        site = r["sites"]["reaction_sites"][0]
        for i in site["atoms"]:
            r["sites"]["atoms"][i]["nearest_nucleus"].update(area_A2=0, V_area_mean_kcal_mol=None)
        site["nearest_nucleus"].update(area_A2=0, V_area_mean_kcal_mol=None)
        result = study.records([NATIVE[0], study.stable(r)])["uncertainty"]
        self.assertNotIn(site["label"], result["sites"])
        self.assertEqual(result["excluded"], [dict(site=site["label"], missing=[(1, "nearest_nucleus")])])

    def test_repeated_coordinates(self):
        with self.assertRaisesRegex(ValueError, "duplicate geometry"):
            study.records([NATIVE[0], NATIVE[0]+b" "])

    def test_published_budget(self):
        result = study.replay(frozen("partition"), [LEGACY])["result"]
        self.assertAlmostEqual(result["max_grid_shift"], .148601, places=5)
        self.assertEqual(len(result["omitted_rows"]), 17)
        for key, n, spread, count in (("all_conformers", 10, 5.098, 21), ("extended", 8, 2.691, 20)):
            b = result[key]
            self.assertEqual(b["n_conformers"], n)
            self.assertAlmostEqual(b["median_range"]["nearest_nucleus"], spread, places=3)
            self.assertEqual(len(b["sites"]), 22)
            self.assertEqual(sum(s["range_exceeds_shift_both"] for s in b["sites"].values()), count)
        self.assertEqual(result["molecule_sign_flip"]["assignments"], 16)

    def test_control_matching(self):
        rows = LEGACY.splitlines()
        with self.assertRaisesRegex(ValueError, "grid census"):
            study.partition(b"\n".join(rows[1:]))
        bad = dict(study.read(rows[0]), atoms="other")
        with self.assertRaisesRegex(ValueError, "unmatched"):
            study.partition(b"\n".join([study.stable(bad)]+rows[1:]))

    def test_exact_null(self):
        self.assertEqual(study.sign_flip([1, 2, 3, 4])["tail_fraction"], 2/16)
        self.assertEqual(study.sign_flip([1, -1])["tail_fraction"], 1)
        self.assertEqual(study.sign_flip([0]*4)["tail_fraction"], 1)

    def test_inventory(self):
        r = study.basins(SUMMARY, DETAIL)
        self.assertEqual(r["level"], "inventory_only")
        self.assertEqual(r["n_basins"], 2)
        self.assertEqual(r["groups"][0]["unrepresented"], 2)

    def test_seed_local_ranks_and_identity(self):
        summary = SUMMARY + SUMMARY.splitlines(True)[1].replace(b"42", b"43")
        detail = DETAIL + b"".join(DETAIL.splitlines(True)[1:]).replace(b"42", b"43")
        self.assertEqual(study.basins(summary, detail)["n_basins"], 4)
        with self.assertRaisesRegex(ValueError, "microstate drift"):
            study.basins(summary.replace(b"neutral", b"other", 1), detail)

    def test_inventory_refusals(self):
        for bad in (DETAIL.splitlines(True)[0], DETAIL+DETAIL.splitlines(True)[1],
                    DETAIL.replace(b"42", b"43"), DETAIL.replace(b"2.5", b"NaN"),
                    DETAIL.replace(b"2.5", b"3.2"), DETAIL.replace(b"axial", b"other"),
                    DETAIL.replace(b"\t3\t", b"\t9\t")):
            with self.assertRaises(ValueError):
                study.basins(SUMMARY, bad)

    def test_cli_refuses_drift_without_stdout(self):
        cmd = [sys.executable, "-IBS", str(SCRIPT), "replay", str(ROOT/"bench/studies/partition.json"),
               str(SCRIPT)]
        proc = subprocess.run(cmd, capture_output=True)
        self.assertNotEqual(proc.returncode, 0)
        self.assertIn(b"manifest drift", proc.stderr)
        self.assertFalse(proc.stdout)

    def test_canonical_xc_aliases(self):
        for spelling, canonical in (("b3lypg", "b3lyp"), ("m06-2x", "m062x"), ("cam-b3lyp", "camb3lyp")):
            row = study.read(NATIVE[0])
            row["settings"]["xc"] = spelling
            row["key_fields"]["analysis"]["xc"] = canonical
            row["analysis_key"] = hashlib.sha1(study.stable(row["key_fields"]["analysis"])).hexdigest()
            out = study.records([study.stable(row)])
            self.assertEqual(out["protocol"]["analysis"]["xc"], canonical)
        for bad_xc in ("HYB_GGA_XC_B3LYP", "m06_2x"):
            row = study.read(NATIVE[0])
            row["settings"]["xc"] = bad_xc
            with self.assertRaises(ValueError):
                study.records([study.stable(row)])

    def test_replay_validation_guards(self):
        with self.assertRaises(ValueError):
            study.records([])
        with self.assertRaises(ValueError):
            study.records(x for x in ())

        def set_geom_method(r, val):
            r["key_fields"]["analysis"]["geometry_method"] = val
            r["analysis_key"] = hashlib.sha1(study.stable(r["key_fields"]["analysis"])).hexdigest()

        for mutate in (
            lambda r: r["input"].update(computed_smiles=""),
            lambda r: r["input"].update(computed_smiles="   "),
            lambda r: r["input"].update(computed_smiles=123),
            lambda r: set_geom_method(r, ""),
            lambda r: set_geom_method(r, "   "),
            lambda r: set_geom_method(r, ["etkdg_mmff94s"]),
            lambda r: r["geometry"].update(bonds=None),
            lambda r: r["geometry"].update(bonds="0-1"),
            lambda r: r["settings"].update(optimize=1),
            lambda r: r["settings"].update(optimize="false"),
            lambda r: r["provenance"].update(espmap_version=""),
            lambda r: r["provenance"].update(espmap_version="   "),
            lambda r: r["provenance"].update(espmap_version=None),
        ):
            row = study.read(NATIVE[0])
            mutate(row)
            with self.assertRaises(ValueError):
                study.records([study.stable(row)])
