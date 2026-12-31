"""RDKit-only coordinate checks with a small chiral alcohol, no electronic structure."""
import importlib.util
from pathlib import Path
import sys
import unittest

BENCH = Path(__file__).resolve().parents[1] / "bench"
spec = importlib.util.spec_from_file_location("basin_coords", BENCH/"basin_coords.py")
bc = importlib.util.module_from_spec(spec)
sys.path.insert(0, str(BENCH))
try:
    spec.loader.exec_module(bc)
finally:
    sys.path.pop(0)

from rdkit import Chem, rdBase
from rdkit.Chem import AllChem

SPEC = dict(smiles="CC[C@H](C)O", center=2, cip="S", methylene=1, anchor=2, optional_oh=4,
            dihedral=[0, 1, 2, 3])


class Coordinates(unittest.TestCase):
    def setUp(self):
        self.m = Chem.AddHs(Chem.MolFromSmiles(SPEC["smiles"]))
        self.assertEqual(AllChem.EmbedMolecule(self.m, randomSeed=42), 0)

    def test_per_conformer_probe(self):
        x = bc.stereo(self.m, 0, SPEC)
        self.assertEqual(x["hydroxyl"][0], 4)
        self.assertIsNone(bc.stereo(self.m, 0, dict(SPEC, anchor=0, optional_oh=None))["hydroxyl"])
        conf = self.m.GetConformer()
        a, b = x["proR"], x["proS"]
        v, w = conf.GetAtomPosition(a), conf.GetAtomPosition(b)
        conf.SetAtomPosition(a, w)
        conf.SetAtomPosition(b, v)
        y = bc.stereo(self.m, 0, SPEC)
        self.assertEqual((y["proR"], y["proS"]), (b, a))

    def test_inconsistent_sites(self):
        for kw in (dict(cip="R"), dict(optional_oh=None), dict(methylene=0)):
            with self.assertRaises(ValueError):
                bc.stereo(self.m, 0, dict(SPEC, **kw))

    def test_one_draw_and_quarantine(self):
        identity = dict(inchi_key=Chem.MolToInchiKey(self.m), formal_charge=0)
        row = dict(relative_kcal_mol=0., embeddings=1, state="axial")
        group = dict(seed=42, ligand_id="a", embedded=1, basins=[row], generator_version=rdBase.rdkitVersion,
                     attrition=dict(status="reconciled", mmff_failed=0, cip_failed=0, outside_basins=0))
        first = bc.generate(group, identity, SPEC, 1)["conformers"][0]
        row["state"] = first["state"]
        result = bc.generate(group, identity, SPEC, 1)
        self.assertEqual(result["status"], "summary_consistent")
        self.assertEqual(first["geometry_sha256"], result["conformers"][0]["geometry_sha256"])
        row["embeddings"] = 2
        bad = bc.generate(group, identity, SPEC, 1)
        self.assertEqual(bad["status"], "quarantined")
        self.assertEqual(bad["discrepancies"], ["1/embeddings"])
        with self.assertRaises(ValueError):
            bc.generate(dict(group, generator_version="unknown"), identity, SPEC, 1)

    def test_manifest_to_report(self):
        summary = ("ligand_id\tinchi_key\tmicrostate\tformal_charge\trdkit_version\tseed\tn_embedded\t"
                   "n_unique_within_3kcal\tn_eq_basins_3kcal\tn_ax_basins_3kcal\tn_mmff_failed\t"
                   "n_cip_failed\tn_unique_allatom_0.25A\n"
                   f"L\tBTANRVKWQNVYAZ-BYPYZUCNSA-N\tneutral\t0\t{rdBase.rdkitVersion}\t42\t1\t"
                   "1\t0\t1\t0\t0\t1\n").encode()
        detail = (b"ligand_id\tseed\tbasin_rank\trel_energy_kcal_mol\tembedding_count\tB_ring_state\t"
                  b"evidence_tier\tstate_angle_deg\nL\t42\t1\t0\t1\taxial\ttest\t0\n")
        blobs = [summary, detail]
        manifest = bc.study.plan("basins", blobs)
        raw = bc.study.stable(dict(draws=1, ligands={"L": SPEC}))
        result = bc.recover(manifest, blobs, raw)
        self.assertFalse(result["claims_allowed"])
        self.assertEqual(result["status"], "quarantined")
        self.assertIn("1/angle", result["groups"][0]["discrepancies"])
        with self.assertRaisesRegex(ValueError, "manifest drift"):
            bc.recover(manifest, [summary+b" ", detail], raw)
