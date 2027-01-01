"""No solver calls. Variant mutations exercise matching, never calibrate physics."""
from collections import Counter
from io import BytesIO
import json
from pathlib import Path

import jsonschema
import numpy as np
import pytest

from espmap import uncertainty as u
from espmap.records import record_key

ROOT = Path(__file__).resolve().parents[1]
FIX = ROOT/"fixtures"/"records"
C18 = [FIX/("Z3Z13-18OAc_"+x+".json") for x in ("extended", "folded")]
RAW = [p.read_bytes() for p in C18]
SCHEMA = json.loads((ROOT/"docs/uncertainty-schema.json").read_text(encoding="utf-8"))


def variant(axis):
    r = u.read(RAW[axis == "geometry_source"])
    fields, settings = r["key_fields"]["analysis"], r["settings"]
    if axis == "geometry_source":
        fields["geometry_method"] = "mmff94s"
    elif axis == "solvent":
        for part in (fields, settings):
            part.update(solvent="water", solvent_esp="polarised solute only (reaction field excluded)")
    else:
        key = u.AXES[axis][0]
        fields[key] = settings[key] = dict(grid=.16, method="pbe0", basis="def2tzvp")[axis]
    r["analysis_key"] = record_key(fields)
    return u.stable(r)


def test_panel_and_boundary():
    d = u.report(RAW, "C1-H", mesh=C18[0].with_suffix(".npz").read_bytes())
    jsonschema.validate(d, SCHEMA)
    assert sorted(u.AXES) == d["unmeasured"]
    c = d["components"]
    assert c["conformational"]["values"]["nearest_nucleus"] == pytest.approx(2.113418785)
    assert c["partition"]["values"] == pytest.approx([1.788185735, 1.671156620])
    b = c["boundary"]["values"]["rules"]
    assert b["nearest_nucleus"]["shift"] == pytest.approx(-.028661724)
    assert b["radius_scaled"]["mean_error_bound"] == pytest.approx(.024046396)
    assert d["claims_allowed"] is False
    d["claims_allowed"] = True
    with pytest.raises(jsonschema.ValidationError):
        jsonschema.validate(d, SCHEMA)


def test_variants():
    d = u.report(RAW[:1], "C1-H", [(a, variant(a)) for a in u.AXES])
    jsonschema.validate(d, SCHEMA)
    assert d["unmeasured"] == ["boundary", "conformational"]
    for k in u.AXES:
        assert d["components"][k]["status"] == "observed"
    assert d["components"]["geometry_source"]["values"]["nearest_nucleus"] == pytest.approx(2.113418785)


@pytest.mark.parametrize("axis", list(u.AXES))
def test_reject_multiple_changes(axis):
    r = u.read(variant(axis))
    r["settings"]["grids_level"] += 1
    with pytest.raises(ValueError):
        u.report(RAW[:1], "C1-H", [(axis, u.stable(r))])


def test_reject_geometry_and_replicates():
    with pytest.raises(ValueError):
        u.report(RAW, "C1-H", [("grid", variant("basis"))])
    with pytest.raises(ValueError):
        u.report(RAW, "C1-H", [("basis", variant("basis"))]*2)
    with pytest.raises(ValueError):
        u.report(RAW[:1]*2, "C1-H")
    with pytest.raises(ValueError):
        u.report(RAW, "C1-H", [("geometry_source", RAW[1])])
    r = u.read(variant("grid"))
    for k in ("geometry", "input"):
        r[k] = u.read(RAW[1])[k]
    with pytest.raises(ValueError):
        u.report(RAW, "C1-H", [("grid", u.stable(r))])


def test_mesh_identity_and_field():
    with pytest.raises(ValueError):
        u.report(RAW, "C1-H", mesh=C18[1].with_suffix(".npz").read_bytes())
    with np.load(FIX/"benzene.npz") as z:
        bad = dict(z)
    bad["V"][5] += .1
    buf = BytesIO()
    np.savez(buf, **bad)
    with pytest.raises(ValueError, match="mesh"):
        u.report([(FIX/"benzene.json").read_bytes()], "C1", mesh=buf.getvalue())


def test_missing_site_support():
    r = u.read(RAW[0])
    site = r["sites"]["reaction_sites"][0]
    rule = u.RULES[0]
    for i in site["atoms"]:
        r["sites"]["atoms"][i][rule].update(area_A2=0., V_area_mean_kcal_mol=None)
    site[rule] = None
    d = u.report([u.stable(r)], site["label"])
    assert "partition" in d["unmeasured"]
    jsonschema.validate(d, SCHEMA)


def test_archive_and_tamper(tmp_path):
    d = u.archive(ROOT/"bench")
    jsonschema.validate(d, SCHEMA)
    assert Counter(p["axis"] for p in d["pairs"]) == dict(
        method=3, basis=2, grid=65, geometry_source=10, solvent=8)
    assert d["pairs"][0]["delta"] == pytest.approx(-3.472527343)
    anion_settings = {tuple(p["settings"]) for p in d["pairs"] if p["axis"] == "geometry_source"}
    assert ("nitrite|mmff|gas", "nitrite|dft|gas") not in anion_settings
    assert ("enolate|mmff|gas", "enolate|dft|gas") not in anion_settings
    assert ("thiocyanate|mmff|gas", "thiocyanate|dft|gas") in anion_settings
    assert ("nitrite|mmff|water", "nitrite|dft|water") in anion_settings
    solvent_pairs = {p["settings"][1]: p["delta"] for p in d["pairs"] if p["axis"] == "solvent"}
    assert "def2-tzvp water solute only" in solvent_pairs
    assert "def2-tzvp water with reaction field" in solvent_pairs
    assert solvent_pairs["def2-tzvp water with reaction field"] == pytest.approx(0.047967810)
    (tmp_path/"error_budget.jsonl").write_bytes(b"{}")
    with pytest.raises(ValueError, match="digest"):
        u.archive(tmp_path)


def test_cli(tmp_path):
    out = tmp_path/"new.json"
    cmd = [str(FIX/"benzene.json"), "--site", "C1", "--out", str(out)]
    assert u.uncertainty_main(cmd) == 0
    raw = out.read_bytes()
    jsonschema.validate(u.read(raw), SCHEMA)
    for bad in (cmd, cmd+["--archive", str(ROOT/"bench")], cmd+["--depth", "1"], []):
        with pytest.raises(SystemExit) as err:
            u.uncertainty_main(bad)
        assert err.value.code == 2
    assert raw == out.read_bytes()


def test_release_wheel_provenance():
    from espmap.replay import records
    r = u.read(RAW[0])
    r["provenance"].update(code="unknown", espmap_version="0.3.1", installed_distribution_version="0.3.1")
    blob = u.stable(r)
    result = u.report([blob], "C1-H")
    assert result["protocol"]["build"] == "unknown"
    jsonschema.validate(result, SCHEMA)
    with pytest.raises(ValueError):
        records([blob])  # The independently pinned study reader remains strict.
    for change in (dict(code="unknown-dirty"), dict(code="unknown "), dict(code="UNKNOWN"),
                   dict(espmap_version="0.3.2.dev0", installed_distribution_version="0.3.2.dev0"),
                   dict(espmap_version="9.0.0", installed_distribution_version="9.0.0"),
                   dict(installed_distribution_version="0.3.0"), dict(measurement_contract="espmap.numeric/1")):
        bad = u.read(blob)
        bad["provenance"].update(change)
        with pytest.raises(ValueError):
            u.report([u.stable(bad)], "C1-H")
    b = u.read(RAW[1])
    b["provenance"].update(r["provenance"], code="v0.3.1")
    with pytest.raises(ValueError):
        u.report([blob, u.stable(b)], "C1-H")


def test_optimized_reference_accepts_fixed_geometry_variants():
    ref = u.read(RAW[0])
    ref["settings"]["optimize"] = True
    ref["key_fields"]["analysis"]["geometry_method"] = "dft:b3lyp/def2svp"
    ref["analysis_key"] = record_key(ref["key_fields"]["analysis"])
    ref_blob = u.stable(ref)

    variants = []
    for axis in ("method", "basis", "grid", "solvent"):
        v = u.read(ref_blob)
        v["settings"]["optimize"] = False
        fields, settings = v["key_fields"]["analysis"], v["settings"]
        if axis == "solvent":
            for part in (fields, settings):
                part.update(solvent="water", solvent_esp="polarised solute only (reaction field excluded)")
        else:
            key = u.AXES[axis][0]
            fields[key] = settings[key] = dict(grid=.16, method="pbe0", basis="def2tzvp")[axis]
        v["analysis_key"] = record_key(fields)
        variants.append((axis, u.stable(v)))
    d = u.report([ref_blob], "C1-H", variants)
    jsonschema.validate(d, SCHEMA)
    for axis in ("method", "basis", "grid", "solvent"):
        assert d["components"][axis]["status"] == "observed"
    # Negative control: changing geometry_method on a non-geometry variant still fails.
    bad = u.read(variants[1][1])
    bad["key_fields"]["analysis"]["geometry_method"] = "mmff94s"
    bad["analysis_key"] = record_key(bad["key_fields"]["analysis"])
    with pytest.raises(ValueError):
        u.report([ref_blob], "C1-H", [("basis", u.stable(bad))])


@pytest.mark.parametrize("spelling, canonical", [
    ("m06-2x", "m062x"),
    ("M06-2X", "m062x"),
    ("cam-b3lyp", "camb3lyp"),
    ("CAM-B3LYP", "camb3lyp"),
])
def test_canonical_xc_aliases_accepted_as_method_variants(spelling, canonical):
    v = u.read(RAW[0])
    v["settings"]["xc"] = spelling
    v["key_fields"]["analysis"]["xc"] = canonical
    v["analysis_key"] = record_key(v["key_fields"]["analysis"])
    d = u.report(RAW[:1], "C1-H", [("method", u.stable(v))])
    jsonschema.validate(d, SCHEMA)
    assert d["components"]["method"]["status"] == "observed"


def test_b3lypg_accepted_and_unknown_xc_aliases_rejected():
    r = u.read(RAW[0])
    r["settings"]["xc"] = "b3lypg"
    d = u.report([u.stable(r)], "C1-H")
    jsonschema.validate(d, SCHEMA)
    for bad_xc in ("HYB_GGA_XC_B3LYP", "m06_2x"):
        bad = u.read(RAW[0])
        bad["settings"]["xc"] = bad_xc
        with pytest.raises(ValueError):
            u.report([u.stable(bad)], "C1-H")


def test_p2_polish_guards(tmp_path, capsys):
    # --depth has help text
    with pytest.raises(SystemExit) as err:
        u.uncertainty_main(["--help"])
    assert err.value.code == 0
    assert "subdivision" in capsys.readouterr().out

    # missing radius_scaled partition raises clean ValueError
    r = u.read(RAW[0])
    r["sites"]["atoms"][0]["radius_scaled"] = None
    with pytest.raises(ValueError, match="missing radius_scaled partition"):
        u.report([u.stable(r)], "C1-H")

    # surface_problems must be strictly [] (not null or "")
    with np.load(FIX/"benzene.npz") as z:
        bad = dict(z)
    for bad_val in ("null", '""', "{}"):
        bad["surface_problems"] = np.array(bad_val)
        buf = BytesIO()
        np.savez(buf, **bad)
        with pytest.raises(ValueError, match="mesh identity or validity"):
            u.report([(FIX/"benzene.json").read_bytes()], "C1", mesh=buf.getvalue())

    # corrupted zlib stream inside NPZ exits cleanly via CLI (code 2)
    import zipfile
    corrupt = tmp_path / "corrupt.npz"
    with zipfile.ZipFile(corrupt, "w", compression=zipfile.ZIP_DEFLATED) as zf:
        zf.writestr("units.npy", b"x" * 128)
    raw = bytearray(corrupt.read_bytes())
    idx = raw.find(b"units.npy")
    assert idx != -1
    # Corrupt compressed payload right after local file header (30 + filename len)
    payload_start = idx + len(b"units.npy")
    raw[payload_start] ^= 0xFF
    raw[payload_start + 1] ^= 0xFF
    corrupt.write_bytes(bytes(raw))
    with pytest.raises(SystemExit) as err:
        u.uncertainty_main([str(FIX/"benzene.json"), "--site", "C1", "--mesh", str(corrupt)])
    assert err.value.code == 2
