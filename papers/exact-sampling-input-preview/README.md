# The second-order cost of exact sampling with input preview

Kevin Cui · P38 v2.0 · December 28, 2026 · Working paper

[Paper, 20 pages](output/pdf/P38.pdf) · [LaTeX](main.tex) · [Scope and checks](SCOPE.md) · [Revision](REVISION.md) · [Citation](CITATION.cff)

How much seed entropy can a sampler save by seeing future inputs? For a fixed table the leading excess with full preview is half the sequential square-root term. Section 6 determines the logarithmic correction from the spread of third moments at the extreme standard deviations. If the positive endpoints coincide, those moments decide whether the excess is bounded across all schedules.

Start with Theorem 1.1, then Lemma 3.2 and the matching calculation in Section 6. Section 7 proves strict bounds for a linear window. The companion Timing-Laws develops the limiting price for general schedules.

## Reproduce

From this directory, use Python 3.9 or later with its standard library.

```sh
shasum -a 256 -c SHA256SUMS
python3 -I -B checks/run_all.py
```

The [reference transcript](verification.txt) records 3 checks. The proofs are in the manuscript. Finite calculations can reveal errors in specific instances. They cannot certify the limit theorems.

To build the paper with Tectonic, run `python3 -I -B build.py ../P38-rebuilt`. Add `--offline` if the required TeX resources are cached. The destination must be a new directory outside this source tree. The script uses deterministic mode with `SOURCE_DATE_EPOCH=1798416000` and reports whether the new PDF matches the distributed file byte for byte. Different TeX bundles or fonts may change the bytes.

[Text license](LICENSE-PAPER) · [Software license](LICENSE) · [Notice](NOTICE)

AI tools assisted with research, drafting, software and internal review. This edition has not undergone external peer review or formal proof verification. The literature comparisons do not establish priority.
