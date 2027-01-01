"""Audit a release subprocess, or print a collection-only inventory for review."""
import hashlib
import json
import os
from pathlib import Path


def digest(nodes):
    return hashlib.sha256(json.dumps(sorted(nodes), separators=(",", ":")).encode()).hexdigest()


selected = set()
finished = set()
passed = set()
xfailed = set()
skipped = {}
deselected = 0


def pytest_deselected(items):
    global deselected
    deselected += len(items)


def pytest_collection_finish(session):
    selected.update(item.nodeid for item in session.items)
    if session.config.option.collectonly or os.environ.get("ESPMAP_REQUIRE_CENSUS") == "1":
        expected = [i.nodeid for i in session.items if i.get_closest_marker("xfail")]
        inventory = (len(selected), digest(selected)), (len(expected), digest(expected))
        print("Collected inventory:", *inventory)
        if not session.config.option.collectonly:
            import pytest
            from bench.check_release import CENSUS, XFAIL
            if inventory != (CENSUS, XFAIL) or deselected or len(selected) != len(session.items):
                pytest.exit("unexpected release inventory", returncode=1)


def pytest_runtest_logreport(report):
    # Pytest 9 also emits a report for each unittest subtest.
    if report.when == "call" and not hasattr(report, "context"):
        if report.passed and not hasattr(report, "wasxfail"):
            passed.add(report.nodeid)
        if report.skipped and hasattr(report, "wasxfail"):
            xfailed.add(report.nodeid)
        elif report.skipped and isinstance(report.longrepr, tuple):
            skipped[report.nodeid] = report.longrepr[2]
    if report.when == "teardown":
        finished.add(report.nodeid)


def pytest_sessionfinish(session, exitstatus):
    if session.config.option.collectonly:
        return
    prefix = "tests/test_ensemble_set.py::test_slow_case["
    audit = dict(collected=session.testscollected, selected=len(selected),
                 finished=len(finished), complete=selected == finished == (passed | xfailed | set(skipped))
                 and len(selected) == len(passed) + len(xfailed) + len(skipped) and exitstatus == 0,
                 skips=skipped,
                 census=digest(selected), expected_failures=digest(xfailed),
                 passed=len(passed), xfailed=len(xfailed),
                 deselected=deselected, release_passed=sorted(
                     x[len(prefix):-1] for x in passed if x.startswith(prefix) and x.endswith("]")))
    with Path(os.environ["ESPMAP_SUITE_AUDIT"]).open("x", encoding="utf-8", newline="\n") as handle:
        json.dump(audit, handle, sort_keys=True)
