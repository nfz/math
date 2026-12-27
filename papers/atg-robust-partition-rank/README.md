# Robust partition rank of the diagonal tensor and the cost of a common label

Kevin Cui · Working paper P03 · Version 2.0 · December 28, 2026

[Full paper, 92 pages](output/pdf/P03.pdf) · [Section 8, 29 pages](output/pdf/P03-entropy.pdf) · [Scope and reproduction](SCOPE.md) · [Revision history](REVISION.md)

How accurately can a tensor be approximated when each summand may factor across a different cut? For a weighted diagonal tensor the best squared Frobenius error is the spectral tail. Sections 2–5 describe the full set of minimizers at tied weights and give a quantitative stability bound.

For powers of a fixed finite-dimensional complex tensor, Section 8 identifies the first-order threshold at the smallest cut entropy and describes Gaussian fluctuations when several cuts attain it. The proof treats the correlations among these cuts. The reading copy includes the definitions and two auxiliary arguments needed for the examples. It preserves the main theorem numbering and is part of this paper.

- **Uniform labels.** Theorem 7.8 gives the exact error for all budgets at sufficiently large powers under a unique minimum cut. See pp. 30–32 for the elimination argument and the range of the rigidity conclusion.
- **Critical budgets.** Start with Theorems 8.1 and 8.11. For a five-site example with two transitions, see [Figure 1](output/P03-allocation.png) and Theorem 8.24. A general formula at jumps with several flat minimizing spectra remains open.
- **Mixed errors and communication.** Sections 9 onward return to divisibility, entry bounds and network costs. The ordinary error formulas require separate hypotheses in this setting.

## Reproduce

From this directory, run the following with Python 3.9 or later and its standard library.

```
shasum -a 256 -c SHA256SUMS
python3 -I -B checks/run_all.py
python3 -I -B checks/extract_entropy.py --check
python3 -I -B checks/allocation_plot.py --check
```

The [recorded output](verification.txt) covers eleven finite checks. The other two commands compare the reading copy with its source and verify the numerical curves. For a fresh PDF build, run `python3 -I -B build.py ../P03-rebuilt` with Tectonic. Add `--offline` when the required TeX bundle is cached.

[Full TeX](main.tex) · [Reading copy TeX](entropy.tex) · [Citation](CITATION.cff) · [Paper and figure license](LICENSE-PAPER) · [Software license](LICENSE)

AI tools assisted with the research, writing, code and internal review. The paper has not undergone external peer review or formal verification.
