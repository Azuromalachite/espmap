"""Pytest plugin for the acceptance subprocess. Observe selection and outcomes."""
import json
import os
from pathlib import Path

selected = set()
finished = set()
passed = set()
deselected = 0


def pytest_deselected(items):
    global deselected
    deselected += len(items)


def pytest_collection_finish(session):
    selected.update(item.nodeid for item in session.items)


def pytest_runtest_logreport(report):
    if report.when == "call" and report.passed and not hasattr(report, "wasxfail"):
        passed.add(report.nodeid)
    if report.when == "teardown":
        finished.add(report.nodeid)


def pytest_sessionfinish(session, exitstatus):
    prefix = "tests/test_ensemble_set.py::test_slow_case["
    audit = dict(collected=session.testscollected, selected=len(selected),
                 finished=len(finished), complete=selected == finished,
                 deselected=deselected, release_passed=sorted(
                     x[len(prefix):-1] for x in passed if x.startswith(prefix) and x.endswith("]")))
    with Path(os.environ["ESPMAP_SUITE_AUDIT"]).open("x", encoding="utf-8") as handle:
        json.dump(audit, handle, sort_keys=True)
