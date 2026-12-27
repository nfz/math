"""Rebuild both P03 PDFs in a new directory. Use --offline for cached TeX only."""
import argparse
import hashlib
import os
from pathlib import Path
import shutil
import subprocess
import tempfile

ROOT = Path(__file__).resolve().parent
OUTPUTS = (("main", "P03.pdf"), ("entropy", "P03-entropy.pdf"))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--offline", action="store_true", help="use only the local TeX cache")
    parser.add_argument("output", type=Path, help="new directory outside the source tree")
    args = parser.parse_args()
    dest = args.output.resolve()
    if dest.exists() or ROOT in dest.parents:
        parser.error("choose a new directory outside the source tree")
    compiler = shutil.which("tectonic")
    if not compiler:
        parser.error("install Tectonic to build the manuscripts")
    env = dict(os.environ, SOURCE_DATE_EPOCH="1798416000")
    with tempfile.TemporaryDirectory() as temp:
        tmp = Path(temp)
        command = [compiler, "-Z", "deterministic-mode", "--untrusted", "--keep-logs", "-o", temp]
        if args.offline:
            command.append("--only-cached")
        for stem, name in OUTPUTS:
            subprocess.run(command + [stem + ".tex"], cwd=ROOT, env=env, check=True)
            log = (tmp / (stem + ".log")).read_text(encoding="utf-8", errors="replace")
            issues = [line for line in log.splitlines() if any(word in line for word in
                      ("undefined references", "undefined citations", "Missing character:",
                       "Overfull ", "multiply defined", "LaTeX Warning: Reference",
                       "LaTeX Warning: Citation"))]
            if issues:
                raise SystemExit("\n".join(issues))
        dest.mkdir(parents=True)
        for stem, name in OUTPUTS:
            data = (tmp / (stem + ".pdf")).read_bytes()
            with (dest / name).open("xb") as out:
                out.write(data)
            matched = data == (ROOT / "output" / "pdf" / name).read_bytes()
            print(hashlib.sha256(data).hexdigest(), dest / name,
                  "(byte match)" if matched else "(different bytes)")


if __name__ == "__main__":
    main()
