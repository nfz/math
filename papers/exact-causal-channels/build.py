"""Rebuild the manuscript outside its source tree with Tectonic."""
import argparse
import hashlib
import os
from pathlib import Path
import shutil
import subprocess
import tempfile

ROOT = Path(__file__).resolve().parent


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--offline", action="store_true", help="use the local TeX cache only")
    parser.add_argument("output", type=Path, help="path for a new PDF")
    args = parser.parse_args()
    target = args.output.resolve()
    if target.suffix.lower() != ".pdf" or target.exists():
        parser.error("choose a new path ending in .pdf")
    compiler = shutil.which("tectonic")
    if not compiler:
        parser.error("install Tectonic to build the manuscript")
    with tempfile.TemporaryDirectory() as tmp:
        command = [compiler, "-Z", "deterministic-mode", "--untrusted", "--keep-logs", "-o", tmp]
        if args.offline:
            command.append("--only-cached")
        command.append("main.tex")
        env = dict(os.environ, SOURCE_DATE_EPOCH="1798329600")
        subprocess.run(command, cwd=ROOT, env=env, check=True)
        log = (Path(tmp) / "main.log").read_text(encoding="utf-8", errors="replace")
        issues = [line for line in log.splitlines() if any(word in line for word in
                  ("undefined references", "undefined citations", "Missing character:",
                   "Overfull ", "multiply defined", "LaTeX Warning: Reference",
                   "LaTeX Warning: Citation"))]
        if issues:
            raise SystemExit("\n".join(issues))
        pdf = (Path(tmp) / "main.pdf").read_bytes()
        target.parent.mkdir(parents=True, exist_ok=True)
        with target.open("xb") as out:
            out.write(pdf)
        print(hashlib.sha256(pdf).hexdigest(), target)


if __name__ == "__main__":
    main()
