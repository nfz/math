"""Run all three checks, optionally against an external results directory."""
import argparse
import importlib
from pathlib import Path
import sys

if __name__ == "__main__":
    base = Path(__file__).resolve().parent
    sys.path.insert(0, str(base))
    from certificate import run
    parser = argparse.ArgumentParser()
    parser.add_argument("directory", nargs="?", type=Path, default=base / "data")
    folder = parser.parse_args().directory
    total = 0
    for name in ("profile_height", "bend", "digit"):
        check = importlib.import_module("verify_" + name)
        total += run(name, check.reconstruct, check.TABLES, check.CORRUPTIONS,
                     folder / (name + ".json"))
    print(f"All three certificates passed with {total} negative controls.")
