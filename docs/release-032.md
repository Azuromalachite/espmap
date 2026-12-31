# 0.3.2 development review and draft release notes

Status is unreleased. The checkout declares 0.3.2.dev0. The latest tagged
baseline for this review is v0.3.1. No 0.3.2 numerical-contract mapping or
acceptance receipt has been issued.

## Draft maintenance notes

- Ensemble members read their own inputs and empty runs cannot report success.
- The layered package keeps the original facade and console entry point.
  Repository hygiene, mutation checks and cross-platform CI guard the split.
- Frozen strained-ring geometries retain live stereochemistry checks.
  Unstrained cis-cyclooctene still exercises live embedding.
- Wheel metadata uses the MIT SPDX expression and includes LICENSE.
  Building requires setuptools 77.0.3 or newer. Python remains 3.10+.

The separate [uncertainty preview](uncertainty.md) advances the v0.4
roadmap. Decide its release scope explicitly before a maintenance tag.
The new command has its own schema and leaves the existing numerical
contract and comparison decision alone. No calibrated uncertainty claim
is included in these draft notes.

## Repeatable CPU checks

Run from the source root with test dependencies and a current build backend.
Use a fresh directory outside the checkout. The venv below shares installed
dependencies. Both entry points are exercised from a temporary directory
without the checkout on PYTHONPATH.

```sh
python -I -X utf8 tools/check_repo.py
python -I -X utf8 tools/check_repo.py --self-test
python -I -X utf8 tools/check_mutants.py --self-test
python -X utf8 tools/check_mutants.py
python -m pytest -q
python -IBS -m unittest discover -s tests -p test_study.py
W=$(mktemp -d)
python -m pip wheel --no-deps --no-build-isolation -w "$W" .
python -m venv --system-site-packages "$W/venv"
"$W/venv/bin/python" -m pip install --no-index --no-deps --force-reinstall "$W"/*.whl
python bench/release_preview.py --installed "$W/venv/bin/python" "$W/venv/bin/espmap"
```

The preview checks version agreement, installed module and console parity,
public fixture replay and comparison help. It always leaves release
authorization false. For an eventual release, review scope, synchronize
facade, package and citation versions, review the numerical contract and
release mapping, and obtain independent acceptance for that exact code.
The repository's tag gate requires the slow suite and self-contained
ensemble evidence. Those runs are outside this CPU review. Never reuse
v0.3.1 evidence, exploratory reports or pilot receipts for the new tag.
