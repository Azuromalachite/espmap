"""Read-only development and installed-wheel checks. Cannot authorize a tag."""
import argparse
import ast
import json
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory

if __package__:
    from .release_stage import TARGET, assignments, verify
else:
    from release_stage import TARGET, assignments, verify

ROOT = Path(__file__).resolve().parents[1]


def require(test, message):
    if not test:
        raise ValueError(message)


def preview():
    version = ast.literal_eval(assignments(ROOT/"esp_map.py")["__version__"])
    pin = verify(ROOT, version)
    receipt = ROOT/"bench"/f"acceptance_v{TARGET}.json"
    return dict(development_version=version, target=TARGET, receipt_present=receipt.is_file(),
                notebook_pin=pin, release_authorized=False, required_gate="bench/check_release.py v"+TARGET)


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
        # Stamp temporary fixture copies with this installed build's identity.
        # The measured numbers are unchanged and the copies never leave tmp.
        probe = ("import esp_map, json; from espmap.records import code_identity; "
                 "print(json.dumps(code_identity()))")
        identity = json.loads(run(python, "-I", "-c", probe))
        require(identity == dict(code="unknown", espmap_version=version,
                                 installed_distribution_version=version), "wheel identity")
        patched = []
        for src in args[1:3]:
            record = json.loads(src.read_text(encoding="utf-8"))
            record["provenance"].update(identity)
            file = Path(tmp)/src.name
            file.write_text(json.dumps(record), encoding="utf-8")
            patched.append(file)
        for entry in ([cli], [python, "-I", "-m", "espmap"]):
            trial = subprocess.run([*entry, "uncertainty", *patched, *args[3:]], env=env, cwd=tmp,
                                   capture_output=True, text=True, encoding="utf-8")
            if version == TARGET:
                require(trial.returncode == 0, trial.stderr)
                response = json.loads(trial.stdout)
                require(response["protocol"]["build"] == "unknown" and
                        response["protocol"]["version"] == version and
                        response["components"] == result["components"], "installed replay drift")
            else:
                require(trial.returncode == 2 and "unidentified build" in trial.stderr,
                        "development wheel must refuse unidentified inputs")
        return dict(version=version, site=result["site"], pairs=len(archive["pairs"]),
                    installed_identity="accepted" if version == TARGET else "refused")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--installed", nargs=2, type=Path, metavar=("PYTHON", "ESPMAP"))
    args = parser.parse_args()
    report = preview()
    if args.installed:
        report["wheel"] = installed(*(p.absolute() for p in args.installed), report["development_version"])
    print(json.dumps(report, sort_keys=True))
