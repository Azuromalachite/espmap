"""Frozen C18 replay plus explicitly constructed negative controls."""
from pathlib import Path

import pytest

from espmap import paired_uncertainty as p
from espmap.records import record_key

ROOT = Path(__file__).resolve().parents[1]
PATHS = [ROOT/"fixtures"/"records"/f"Z3Z13-18OAc_{s}.json" for s in ("extended", "folded")]
A, B = [f.read_bytes() for f in PATHS]
SITE = "C1-H"


def variant(raw, key="basis", value="def2tzvp"):
    r = p.read(raw)
    fields = r["key_fields"]["analysis"]
    fields[key] = r["settings"][key] = value
    r["analysis_key"] = record_key(fields)
    return p.stable(r)


def test_pair_archive_and_swap():
    d = p.paired(A, B, SITE, archive_dir=ROOT/"bench")
    assert d["schema"] == "espmap.paired-uncertainty/1"
    assert d["legacy"]["counts"] == dict(method=3, basis=2, solvent=8, geometry_source=10, grid=65)
    assert d["legacy"]["transferable"] is False
    assert d["claims_allowed"] is False and d["joint_budget"] is None
    assert set(d["coverage"]) == {*p.AXES, "boundary", "partition", "conformational"}
    assert {k for k, c in d["coverage"].items() if c["status"] != "unavailable"} == {"partition"}
    assert all(r["resolved"] is False for r in d["baseline"].values())
    assert not d["attribution"]["atom_identified"]
    assert d["attribution"]["common_support"] == [25, 26]
    row = d["changes"]["partition"][p.NN]
    assert row["before"] == pytest.approx(2.113418785)
    assert row["after"] == pytest.approx(1.99638967)
    assert row["direction"] == "retained"
    reverse = p.paired(B, A, SITE)["changes"]["partition"][p.NN]
    assert reverse["differential"] == pytest.approx(-row["differential"])
    assert reverse["cancelled"] == pytest.approx(row["cancelled"])


def test_saved_boundaries():
    d = p.paired(A, B, SITE, meshes=[f.with_suffix(".npz").read_bytes() for f in PATHS])
    assert d["coverage"]["boundary"]["status"] == "measured"
    r = d["changes"]["boundary"]
    assert r[p.NN]["after"] == pytest.approx(2.183285)
    assert r[p.RS]["after"] == pytest.approx(2.035477)
    assert all(x["direction"] == "retained" for x in r.values())
    assert r[p.NN]["integration_bound"] == 0
    assert d["integration_bounds"]["boundary"] == pytest.approx(.05277494)
    assert abs(d["partition_interactions"]["boundary"]) < d["integration_bounds"]["boundary"]
    assert d["partition_interactions"]["boundary"] == pytest.approx(-.030779, abs=2e-6)


def test_controls_and_rejections():
    v = ("basis", variant(A), variant(B))
    d = p.paired(A, B, SITE, variants=[v], synthetic=True)
    assert d["coverage"]["basis"]["status"] == "synthetic"
    assert d["coverage"]["partition"]["status"] == "synthetic"
    assert d["partition_interactions"]["basis"] == pytest.approx(0)
    assert p.paired(A, B, SITE, variants=[v])["coverage"]["basis"]["status"] == "unverified"
    for bad in ([v, v], [("grid", *v[1:])], [("basis", v[1], variant(B, "xc", "pbe0"))],
                [("basis", v[2], v[1])], [("basis", v[1], v[1])]):
        with pytest.raises(ValueError):
            p.paired(A, B, SITE, variants=bad, synthetic=True)
    with pytest.raises(ValueError):
        p.paired(A, A, SITE)


def test_buried():
    r = p.read(A)
    site = r["sites"]["reaction_sites"][0]
    for i in site["atoms"]:
        r["sites"]["atoms"][i][p.NN].update(area_A2=0., V_area_mean_kcal_mol=None)
    site[p.NN] = None
    d = p.paired(p.stable(r), B, site["label"], synthetic=True)
    assert d["changes"] == {} and not d["attribution"]["site_evaluable"]
    assert d["baseline"][p.NN]["resolved"] is None
    scan = p.partition_scan(p.stable(r), B, synthetic=True)
    assert scan["rows"][-1]["min_abs_delta"] is None
    assert scan["rows"][-1]["direction"] == "unavailable"
    assert scan["rows"][0]["evidence"] == "synthetic"


def test_direction_and_cancellation():
    assert p._change(0, 1, 2, 1)["direction"] == "reversed"
    assert p._change(0, 1, 2, 2)["direction"] == "tie"
    assert p._change(0, 1, 2, 1, 1)["direction"] == "indeterminate"
    row = p._change(0, 1, 5, 6)
    assert row["cancelled"] == 10 and row["differential"] == 0


def test_projection():
    d = p.paired(A, B, SITE)
    pair = dict(name=SITE, atoms_A=[4, 25, 26], atoms_B=[4, 25, 26])
    key = p.read(A)["analysis_key"]
    cmp = dict(analysis_key=key, schema=p.COMPARE_SCHEMA, rule=p.COMPARE_RULE,
               correspondence=dict(by="map", pairs=[pair]),
               inputs={s: dict(kind="single", analysis_key=key, sha256=p.digest(raw), n_members=1)
                       for s, raw in zip("AB", (A, B))},
               sites=[dict(name=SITE, by_rule=d["baseline"], partition=d["baseline"][p.NN]["U"])])
    raw = p.stable(cmp)
    assert p.paired(A, B, SITE, comparison=raw)["comparison_sha256"] == p.digest(raw)
    with pytest.raises(ValueError, match="input mismatch"):
        p.paired(B, A, SITE, comparison=raw)
    for invalid in (True, 1.0):
        cmp["inputs"]["A"]["n_members"] = invalid
        with pytest.raises(ValueError, match="input mismatch"):
            p.paired(A, B, SITE, comparison=p.stable(cmp))
    cmp["inputs"]["A"]["n_members"] = 1
    pair["atoms_A"] = [4., 25, 26]
    with pytest.raises(ValueError, match="site mismatch"):
        p.paired(A, B, SITE, comparison=p.stable(cmp))
    pair["atoms_A"] = [4]
    with pytest.raises(ValueError, match="site mismatch"):
        p.paired(A, B, SITE, comparison=p.stable(cmp))
    pair["atoms_A"] = pair["atoms_B"]
    d["baseline"][p.NN]["resolved"] = True
    with pytest.raises(ValueError, match="value mismatch"):
        p.paired(A, B, SITE, comparison=p.stable(cmp))


def test_real_compare_when_rdkit_installed():
    pytest.importorskip("rdkit")
    from espmap.compare import compare_records
    cmp = compare_records(*PATHS, dict(by="map", pairs=[dict(name=SITE, A="1+H", B="1+H")]))
    assert p.paired(A, B, SITE, comparison=p.stable(cmp))["comparison_sha256"]


def test_cli(capsys, tmp_path):
    args = [*map(str, PATHS), "--site", SITE]
    p.main(args)
    assert "partition | measured | nearest -> scaled" in capsys.readouterr().out
    p.main(args+["--json"])
    assert p.read(capsys.readouterr().out)["schema"] == p.SCHEMA
    broken = tmp_path/"broken.npz"
    broken.write_bytes(b"PK\x03\x04")
    for extra in (["--depth", "1"], ["--depth", "2"], ["--meshes", str(broken), str(broken)]):
        with pytest.raises(SystemExit) as exc:
            p.main(args+extra)
        assert exc.value.code == 2
    scan = [*map(str, PATHS), "--scan"]
    p.main(scan+["--json"])
    data = p.read(capsys.readouterr().out)
    assert data["counts"] == {"retained": 21} and not data["claims_allowed"]
    assert data["rows"][0]["site"] == "head O"
    assert data["rows"][0]["min_abs_delta"] == pytest.approx(.085019262)
    assert "head O | +0.177670 | +0.085019" in p.scan_table(data)
    with pytest.raises(SystemExit):
        p.main(scan+["--archive", str(ROOT/"bench")])


def test_contract_and_saved_site_roster():
    contract = p.read((ROOT/"contracts"/"paired-uncertainty.json").read_bytes())
    sites = p.read(A)["sites"]["reaction_sites"]
    assert len(sites) == 21
    for site in sites:
        d = p.paired(A, B, site["label"])
        for key in ("schema", "contrast", "units", "rule_id", "decision", "claims_allowed", "joint_budget"):
            assert d[key] == contract[key]
        assert sorted(d["coverage"]) == contract["axes"]
        assert all(s["schema"] == contract["side_schema"] for s in d["sides"])
        assert all(c["status"] in contract["statuses"] for c in d["coverage"].values())
        assert d["changes"]["partition"][p.NN]["direction"] == "retained"


def test_documented_cell(monkeypatch):
    monkeypatch.chdir(ROOT)
    guide = (ROOT/"docs"/"release-040.md").read_text(encoding="utf-8")
    cell = guide.split("```python\n")[1].split("```")[0]
    exec(compile(cell, "release-040.md", "exec"), {})
