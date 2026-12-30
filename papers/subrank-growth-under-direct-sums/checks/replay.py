"""Compare the outputs of the nine finite checks with the stored JSON."""
from pathlib import Path
import json
import subprocess
import sys

folder = Path(__file__).resolve().parent
for name in ("u2", "six", "short_binary", "conversion", "exterior", "sparse", "cut_profiles", "column_groups", "prefix"):
    result = subprocess.run([sys.executable, "-B", name+".py"], cwd=folder, check=True,
                            stdout=subprocess.PIPE, stderr=subprocess.PIPE, timeout=120)
    if result.stderr:
        raise RuntimeError(result.stderr.decode())
    if json.loads(result.stdout) != json.loads((folder / (name+".json")).read_text()):
        raise RuntimeError(name+" does not reproduce the recorded values")
    print(name, "PASS", flush=True)
