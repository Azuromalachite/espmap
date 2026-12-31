# AGENTS.md

Multi-agent entry point for `espmap`. The governing engineering contract—architecture, the nine non-regressable physics/gate invariants, the measured error budget, deliberate exclusions, and the `MEASUREMENT_CONTRACT` versioning rule—lives in [`CLAUDE.md`](CLAUDE.md). Read [`CLAUDE.md`](CLAUDE.md) in full before modifying code, fixtures, or documentation.

## Package Layout

- Core modules live in the acyclic layered package `src/espmap/` (`L0` constants/colormaps through `L5` cli + `L6` `__main__`), governed by `contracts/layers.json` and enforced by `tools/check_repo.py`.
- Root `esp_map.py` remains the backwards-compatible facade and CLI entry point (`python esp_map.py ...`, `python -m espmap ...`, and the `espmap` console script).

## Required Verification Gates

Run these checks before opening or merging any pull request:

```bash
# Pure-stdlib repository hygiene (runs on Linux, macOS, and Windows without PySCF)
python -I -X utf8 tools/check_repo.py
python -I -X utf8 tools/check_repo.py --self-test

# Planted-defect mutation gate for core invariants (requires pytest + espmap test env)
python -I -X utf8 tools/check_mutants.py --self-test
python -X utf8 tools/check_mutants.py

# Fast test suite (no SCF)
pytest -q
```

## Non-Negotiable Rules

1. **Preserve the nine invariants in [`CLAUDE.md`](CLAUDE.md).** Any change that alters a measured number under an unchanged `analysis_key` requires a new `MEASUREMENT_CONTRACT` entry and regenerated fixtures (`tests/test_fixtures.py`).
2. **Keep text UTF-8 LF.** All tracked text files must use LF line endings (`.gitattributes`: `* text=auto eol=lf`), zero UTF-8 BOM, and explicit `encoding="utf-8"` on every text file open/read/write in core library and guard modules.
3. **Never silently rewrite measured claims.** Numbers quoted in `README.md`, `CLAUDE.md`, `docs/`, `esp_map.__doc__`, and `notebooks/build_notebook.py` are programmatically reconciled against `bench/` by `tests/test_claims.py`.
4. **Never hand-edit `notebooks/espmap_colab.ipynb`.** Edit `notebooks/build_notebook.py` and regenerate.
