# Decision times, attainable martingale laws and exact sampling

Kevin Cui · P38b (Timing-Laws) v1.0 · December 28, 2026 · Working paper

[Paper, 59 pages](output/pdf/Timing-Laws.pdf) · [LaTeX](main.tex) · [Scope and checks](SCOPE.md) · [Revision](REVISION.md) · [Citation](CITATION.cff)

Which features of a decision schedule survive when only the terminal sum can be observed? The paper separates path recovery from terminal recovery, gives a matching formula for the largest directed Wasserstein distance, and derives the second-order cost of exact sampling under general deterministic schedules.

For the Gaussian limit, start with Sections 1–3. For the distance, see Section 6 and the [matching excerpt](distance.tex). For sampling, see Sections 9–13 and the [included P38 lemma](quantile.tex).

## Reproduce

From this directory, use Python 3.9 or later with its standard library.

```sh
shasum -a 256 -c SHA256SUMS
python3 -I -B checks/run_all.py
```

The [reference transcript](verification.txt) records 14 checks. The proofs are in the manuscript. Finite calculations can reveal errors in specific instances. They cannot certify the limit theorems.

To build the paper with Tectonic, run `python3 -I -B build.py ../Timing-Laws-rebuilt`. Add `--offline` if the required TeX resources are cached. The destination must be a new directory outside this source tree. The script uses deterministic mode with `SOURCE_DATE_EPOCH=1798416000` and reports whether the new PDF matches the distributed file byte for byte. Different TeX bundles or fonts may change the bytes.

[Text license](LICENSE-PAPER) · [Software license](LICENSE) · [Notice](NOTICE)

AI tools assisted with research, drafting, software and internal review. This edition has not undergone external peer review or formal proof verification. The literature comparisons do not establish priority.
