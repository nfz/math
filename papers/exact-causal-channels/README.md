# The asymptotic seed entropy of exact causal channel realizations

Kevin Cui · Working paper, version 2 · 27 December 2026

[Paper](output/pdf/Exact-Causal-Channels-v2.pdf) · [LaTeX](main.tex) · [Revision notes](REVISION.md) · [Check output](checks/expected.txt) · [Citation](../../CITATION.cff)

The simulator knows the horizon and draws one seed before the first request. The same seed law must work for every prescribed input word of that length. Each response uses only the observed input prefix. The cost is the Shannon entropy of the seed.

For a finite memoryless channel, the cost per use tends to the largest row entropy. For the two-row channel in [Maniches, Section 10](https://arxiv.org/abs/2612.27484v1), the rate is one bit. The limiting **total** excess above one bit per use lies strictly between 1.0666928 and 1.3656151 bits. Its exact value remains open in this paper.

## Read the proof

- Sections 1 and 2 give the model, the construction and the short proof for the binary channel.
- Section 3 bounds the cost using the information tails of adaptive tests. A one-use example explains why the order of maximization and integration matters.
- Sections 4 and 5 derive the binary bounds. The lower bound uses channel probabilities. The upper bound averages uniformly over output words.
- Section 6 gives exact finite calculations for the interval, then tests the construction at horizons 1 through 5.
- Section 7 gives a sufficient condition for a common rate in a finite public state model.

## Reproduce the calculations

From the unpacked directory, run the following command with Python 3.9 or later. All five checks use only the standard library, require no network connection and leave the manuscript unchanged.

~~~sh
python3 -I -B checks/run.py
~~~

The runner stops on any failed check and also compares all output with [the saved transcript](checks/expected.txt). Running the same command with the additional flag -O exercises the checks with Python assertions disabled.

| Program | What it tests |
| --- | --- |
| [verify.py](checks/verify.py) | Rational bounds, greedy plan selection, tie choices, input labels and all 1,364 probability equations |
| [crosscheck.py](checks/crosscheck.py) | A second calculation, both tables, the one-step seed, selected formulas and printed thresholds in the LaTeX source |
| [test_feedback.py](checks/test_feedback.py) | All deterministic feedback tests through four uses, the one-use example, and 18 truncation choices including levels beyond the horizon |
| [test_mutations.py](checks/test_mutations.py) | Eight deliberately corrupted versions of the primary verifier, each rejected for its intended reason |
| [test_manuscript.py](checks/test_manuscript.py) | One deliberately mislabeled path calculation and sixteen individual changes to the manuscript |

Each program also runs on its own. The two mutation tests substitute fixed fragments in memory. The source comparisons depend on the present notation and layout. After editing the paper, inspect any mismatch before changing those checks. These programs verify finite calculations and selected transcriptions. The mathematical arguments for arbitrary channels and horizons are in the paper.

## Build the paper

~~~sh
tectonic main.tex
~~~

The result is main.pdf. The distributed PDF was built with Tectonic 0.15.0. The first build may fetch standard TeX packages. All tables and references are in [main.tex](main.tex). No bibliography tool or external figures are needed. An online LaTeX editor can use main.tex as the root file.

To check the files as distributed, run the following command before making edits.

~~~sh
shasum -a 256 -c SHA256SUMS
~~~

A rebuild may change the PDF metadata. The manifest identifies the supplied files.

## License and citation

- **Code and verification scripts** (`checks/`): licensed under the [Apache License 2.0](../../LICENSE).
- **Manuscript and PDF** (`main.tex`, `output/pdf/Exact-Causal-Channels-v2.pdf`, `REVISION.md`): licensed under [Creative Commons Attribution 4.0 International (CC BY 4.0)](../../LICENSE-PAPER).
- See [NOTICE](../../NOTICE) for attribution details, [CITATION.cff](../../CITATION.cff) for BibTeX/CFF citation metadata, and [.zenodo.json](../../.zenodo.json) for Zenodo DOI archiving metadata.
