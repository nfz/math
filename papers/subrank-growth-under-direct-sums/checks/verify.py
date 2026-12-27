"""Recompute the finite checks offline without modifying reference JSON files."""

import argparse
import json
from pathlib import Path
import shutil
import subprocess
import sys


HERE = Path(__file__).resolve().parent
CURRENT = (
    "delay.py", "exact.py", "exterior.py", "field_witness.py", "four.py",
    "extension_fields.py", "completion_controls.py",
    "packing.py", "partial.py", "shift.py", "small_partner.py",
)
EXTRA = ("wdelay.py", "profile.js")
TIMEOUT = 120


def verify(name):
    script = HERE / name
    reference = script.with_suffix(".json")
    expected = reference.read_bytes()
    json.loads(expected)
    if script.suffix == ".js":
        node = shutil.which("node")
        if not node:
            raise RuntimeError("--all needs Node.js on PATH")
        command = [node, str(script)]
    else:
        command = [sys.executable, "-I", "-B", str(script)]
    run = subprocess.run(command, cwd=HERE.parent, capture_output=True, timeout=TIMEOUT)
    if run.returncode:
        detail = run.stderr.decode("utf-8", errors="replace").strip()
        raise RuntimeError(f"exit {run.returncode}\n{detail}")
    if run.stdout.replace(b"\r\n", b"\n") != expected.replace(b"\r\n", b"\n"):
        raise RuntimeError(f"output differs from {reference.name}")
    label = " (legacy Hermite construction)" if name == "wdelay.py" else ""
    print(f"PASS {name} matches {reference.name}{label}", flush=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--all", action="store_true",
                        help="also check the legacy Hermite example and profile.html (Node.js)")
    args = parser.parse_args()
    names = CURRENT + EXTRA if args.all else CURRENT
    for name in names:
        try:
            verify(name)
        except (OSError, ValueError, RuntimeError, subprocess.TimeoutExpired) as exc:
            sys.exit(f"FAIL {name}: {exc}")
    print(f"PASS All {len(names)} checks matched their archived JSON.")


if __name__ == "__main__":
    main()
