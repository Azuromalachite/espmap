"""Read-only development and installed-wheel checks. Cannot authorize a tag."""
import argparse
import json
from pathlib import Path
import re
import subprocess
import sys
from tempfile import TemporaryDirectory

ROOT = Path(__file__).resolve().parents[1]


def require(test, message):
    if not test:
        raise ValueError(message)


def preview():
    facade = (ROOT/"esp_map.py").read_text(encoding="utf-8")
    constants = (ROOT/"src/espmap/constants.py").read_text(encoding="utf-8")
    citation = (ROOT/"CITATION.cff").read_text(encoding="utf-8")
    versions = [re.search(r'^__version__ = "([^"]+)"', text, re.M)[1] for text in (facade, constants)]
    versions.append(re.search(r"^version: (.+)$", citation, re.M)[1])
    require(len(set(versions)) == 1, "version drift")
    target = "0.3.2"
    receipt = ROOT/"bench"/f"acceptance_v{target}.json"
    return dict(development_version=versions[0], target=target, receipt_present=receipt.is_file(),
                release_authorized=False, required_gate="bench/check_release.py v"+target)


def installed(python, cli, version):
    """Run outside the checkout with isolated Python and no source PYTHONPATH."""
    import os
    env = dict(os.environ)
    env.pop("PYTHONPATH", None)
    env.pop("PYTHONHOME", None)
    with TemporaryDirectory() as tmp:
        def run(*args):
            return subprocess.check_output(args, cwd=tmp, env=env, text=True, encoding="utf-8")

        code = ("import esp_map, espmap, json, importlib.metadata as m; "
                "print(json.dumps([espmap.__file__, esp_map.__version__, espmap.__version__, "
                "m.version('espmap')]))")
        path, *versions = json.loads(run(python, "-I", "-c", code))
        require(not Path(path).resolve().is_relative_to(ROOT/"src") and versions == [version]*3,
                "expected matching non-editable distribution")
        records = ROOT/"fixtures"/"records"
        args = ["uncertainty", *(records/f"Z3Z13-18OAc_{k}.json" for k in ("extended", "folded")),
                "--site", "C1-H", "--mesh", records/"Z3Z13-18OAc_extended.npz"]
        result = json.loads(run(cli, *args))
        require(result == json.loads(run(python, "-I", "-m", "espmap", *args)), "entry point drift")
        require(result["schema"] == "espmap.uncertainty/1" and result["claims_allowed"] is False
                and result["version"] == version and result["components"]["boundary"]["status"] == "observed"
                and abs(result["components"]["conformational"]["values"]["nearest_nucleus"]-2.113418785) < 1e-7,
                "wheel fixture drift")
        archive = json.loads(run(cli, "uncertainty", "--archive", ROOT/"bench"))
        require(len(archive["pairs"]) == 88 and archive["decision"] == "legacy_only", "archive drift")
        run(cli, "compare", "--help")
        return dict(version=version, site=result["site"], pairs=len(archive["pairs"]))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--installed", nargs=2, type=Path, metavar=("PYTHON", "ESPMAP"))
    args = parser.parse_args()
    report = preview()
    if args.installed:
        report["wheel"] = installed(*(p.absolute() for p in args.installed), report["development_version"])
    print(json.dumps(report, sort_keys=True))
