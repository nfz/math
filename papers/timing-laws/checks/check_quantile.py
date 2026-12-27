"""Check the excerpt and optionally compare the supplied P38 v2.0 source."""
from pathlib import Path
import hashlib
import sys

ROOT = Path(__file__).resolve().parents[1]
SOURCE = "8d8c3f13ea0511290ce6f2f515d4a85138bd2b9a1fec0dd8ee6b5b446f3d8e12"
EXPECTED = "61f2f9cc62d72fea5d584d3e1d8e987924710b3e7c8b1b1b2c56cdd854127cf4"


def extract(path):
    text = path.read_text(encoding="utf-8")
    start = text.index(r"\begin{lemma}\label{lem:quantile}")
    return text[start:text.index(r"\end{proof}", start)+len(r"\end{proof}")]


part = extract(ROOT / "quantile.tex")
if hashlib.sha256(part.encode()).hexdigest() != EXPECTED:
    raise ValueError("quantile lemma or proof differs from the reviewed excerpt")
if len(sys.argv) > 2:
    raise SystemExit("Usage: check_quantile.py [path/to/P38/main.tex]")
if len(sys.argv) == 2:
    p = Path(sys.argv[1])
    if hashlib.sha256(p.read_bytes()).hexdigest() != SOURCE or extract(p) != part:
        raise ValueError("source version or excerpt differs")
    print("PASS P38 source and verbatim comparison")
print("PASS P38 v2.0 Lemma 3.2 and proof | excerpt digest matches")
