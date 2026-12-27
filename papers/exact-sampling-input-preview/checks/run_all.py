"""Finite checks for this paper. Run with Python 3.9 or newer."""
from pathlib import Path
import subprocess
import sys

ROOT = Path(__file__).resolve().parents[1]
PROGRAMS = ('verify', 'verify_local', 'boundary')


def main():
    for program in PROGRAMS:
        print("\n[" + program + ".py]", flush=True)
        cmd = [sys.executable, "-I", "-B", "-O", str(ROOT / "checks" / (program + ".py"))]
        subprocess.run(cmd, cwd=ROOT, check=True)
    print("\nPASS " + str(len(PROGRAMS)) + " checks for P38")


if __name__ == "__main__":
    main()
