# Two regularity thresholds for Gaussian decisions

Kevin Cui · P38c (Regularity) v1.0 · December 28, 2026 · Working paper

[Paper, 41 pages](output/pdf/Regularity.pdf) · [LaTeX](main.tex) · [Scope and checks](SCOPE.md) · [Revision](REVISION.md) · [Citation](CITATION.cff)

The same timing model gives two different criteria for terminal densities. A sum of remaining decision fractions controls boundedness. The sum of their squares controls absolute continuity. The paper proves both directions, extends the results to positive definite matrices in fixed dimension and constructs a singular law whose individual binary digits are fair.

Read Theorem 1.1 for the thresholds and Sections 10–13 for the explicit strategy and short digit blocks.

## Reproduce

From this directory, use Python 3.9 or later with its standard library.

```sh
shasum -a 256 -c SHA256SUMS
python3 -I -B checks/run_all.py
```

The [reference transcript](verification.txt) records 6 checks. The proofs are in the manuscript. Finite calculations can reveal errors in specific instances. They cannot certify the limit theorems.

To build the paper with Tectonic, run `python3 -I -B build.py ../Regularity-rebuilt`. Add `--offline` if the required TeX resources are cached. The destination must be a new directory outside this source tree. The script uses deterministic mode with `SOURCE_DATE_EPOCH=1798416000` and reports whether the new PDF matches the distributed file byte for byte. Different TeX bundles or fonts may change the bytes.

[Text license](LICENSE-PAPER) · [Software license](LICENSE) · [Notice](NOTICE)

AI tools assisted with research, drafting, software and internal review. This edition has not undergone external peer review or formal proof verification. The literature comparisons do not establish priority.
