"""Recheck a single paper from its own directory, with no imports from adjacent papers."""
from pathlib import Path
import subprocess
import sys

base = Path(__file__).resolve().parents[1]
for name in ('verify.py', 'boundary.py', 'ordinary.py', 'classification.py',
             'profiles.py', 'ties.py', 'uniform.py', 'pencil.py', 'entropy.py',
             'joins.py', 'transitions.py'):
    program = base / 'checks' / name
    subprocess.run([sys.executable, '-I', '-B', '-O', str(program)], cwd=base, check=True)
