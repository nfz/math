# math

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25680005.svg)](https://doi.org/10.5281/zenodo.25680005)

Independent mathematical working papers and reproducible verification suites by **Kevin Cui**.

Each paper directory under `papers/` is self-contained: standalone LaTeX source (`main.tex`), compiled PDF (`output/pdf/*.pdf`), explicit scope/boundary documentation (`SCOPE.md` / `REVISION.md`), SHA-256 manifest (`SHA256SUMS`), and zero-dependency Python standard-library verification suites (`checks/`).

This curated collection contains **20 papers (218 pages)**: **Track I** prioritizes **Arithmetic Tensor Geometry (ATG)** and the asymptotic spectrum of tensors (10 papers); **Track II** collects **core self-contained works** in probability/Boolean analysis, lattice quantization, information theory, bilinear matrix multiplication complexity, and exact quantum-many-body local certificates (10 papers).

---

## Track I — Arithmetic Tensor Geometry & Asymptotic Tensor Spectrum (10 Papers)

| ID | Ver | Pages | Paper & Main Contribution | Context / Open Problem | Artifacts & Check |
| --- | --- | ---: | --- | --- | --- |
| **P40** | 1.0 | 12 | **[Trees in arithmetic tensor geometry](papers/atg-trees/)**<br>Characterizes minimal normalized shared-label price vectors via a single metric tree, proves modularity of noncrossing upper quantum functionals, and gives exact direct-sum extraction capacity with matching constructions. | OpenAI ATG (Dec 2026); Zhou (`2611.38525`); Vrana–Zuiddam (`2611.34664`) | [PDF](papers/atg-trees/output/pdf/P40.pdf) · [TeX](papers/atg-trees/main.tex) · [Scope](papers/atg-trees/SCOPE.md) · [Check](papers/atg-trees/checks/verify.py) |
| **P03** | 1.1 | 24 | **[Robust partition rank of the diagonal tensor and the cost of a common label](papers/atg-robust-partition-rank/)**<br>Simultaneously handles divisible (modular) and relative Frobenius errors across varying bipartitions; proves partition-rank and border-partition-rank lower bounds with matching dyadic orders. | OpenAI ATG (Dec 2026); Feng (`2612.21913`); Peng (`2611.01470`) | [PDF](papers/atg-robust-partition-rank/output/pdf/P03.pdf) · [TeX](papers/atg-robust-partition-rank/main.tex) · [Scope](papers/atg-robust-partition-rank/SCOPE.md) · [Rev](papers/atg-robust-partition-rank/REVISION.md) · [Check](papers/atg-robust-partition-rank/checks/run_all.py) |
| **P02** | 1.0 | 7 | **[A binary axis in the square test for arithmetic tensor geometry](papers/atg-binary-axis-square-test/)**<br>Reduces crossing values to finite concave sequences via a binary-axis kernel recurrence, resolving the `q = 2` (single binary axis, arbitrary finite second axis) case of Eto's square test. | Eto (`Hexagon 2612.04265v1`, Problem 7.13) | [PDF](papers/atg-binary-axis-square-test/output/pdf/P02.pdf) · [TeX](papers/atg-binary-axis-square-test/main.tex) · [Scope](papers/atg-binary-axis-square-test/SCOPE.md) · [Check](papers/atg-binary-axis-square-test/checks/verify.py) |
| **X01** | 1.1 | 9 | **[Common storage for mutually exclusive paths of linear requests](papers/etg-common-storage-linear-requests/)**<br>Determines minimum common storage over arbitrary nonlinear block codes via a finite linear program and proves the sharp `b/2` worst-case gap over prefix cuts. | OpenAI ETG (Nov 2026); Gray–Wyner; Cornut | [PDF](papers/etg-common-storage-linear-requests/output/pdf/X01.pdf) · [TeX](papers/etg-common-storage-linear-requests/main.tex) · [Scope](papers/etg-common-storage-linear-requests/SCOPE.md) · [Rev](papers/etg-common-storage-linear-requests/REVISION.md) · [Check](papers/etg-common-storage-linear-requests/checks/run_all.py) |
| **P08** | 1.0 | 10 | **[Unbiased joint estimation under an entropy budget](papers/atg-unbiased-joint-estimation/)**<br>Determines the variance exponent under weighted projection entropy budgets, identifies binary-recoverable additive functions, and exhibits opposite-sign joint vs. separate separation at budget `2.70`. | OpenAI ATG (Dec 2026); Gray–Wyner; Yu–Anantharam–Chen | [PDF](papers/atg-unbiased-joint-estimation/output/pdf/P08.pdf) · [TeX](papers/atg-unbiased-joint-estimation/main.tex) · [Scope](papers/atg-unbiased-joint-estimation/SCOPE.md) · [Check](papers/atg-unbiased-joint-estimation/checks/verify.py) |
| **P52b** | 1.0 | 5 | **[Diagonal restrictions of direct sums of the small Coppersmith–Winograd tensor](papers/atg-small-cw-direct-sums/)**<br>Proves over every field that for `d >= 4`, the `r`-fold direct sum of the small Coppersmith–Winograd tensor `U_d` has exact diagonal-restriction subrank `3r`, with equality structure. | OpenAI ATG (Dec 2026); Christandl–Vrana–Zuiddam; Derksen–Makam–Zuiddam | [PDF](papers/atg-small-cw-direct-sums/output/pdf/P52b.pdf) · [TeX](papers/atg-small-cw-direct-sums/main.tex) · [Scope](papers/atg-small-cw-direct-sums/SCOPE.md) · [Check](papers/atg-small-cw-direct-sums/checks/verify.py) |
| **P09** | 1.0 | 9 | **[Heights and position-dependent prices of integral tensor lifts](papers/atg-integral-tensor-lifts/)**<br>Proves the sharp height order `M^3 sqrt(ab(a+b))` for integral lifts preserving three-site prices via matching volume lower bounds and independent rounding upper bounds. | Alman–Li–Pratt (`2604.01386`); Blaschke–Santaló | [PDF](papers/atg-integral-tensor-lifts/output/pdf/P09.pdf) · [TeX](papers/atg-integral-tensor-lifts/main.tex) · [Scope](papers/atg-integral-tensor-lifts/SCOPE.md) · [Check](papers/atg-integral-tensor-lifts/checks/verify.py) |
| **P41** | 1.0 | 9 | **[Local filters at the square in arithmetic tensor geometry](papers/atg-local-filters-square/)**<br>Establishes precision phase thresholds, two-budget growth rates, and radius-bounded mixing bounds for local filters on the four-site square. | OpenAI ATG (Dec 2026); Eto (`2612.04265v1`) | [PDF](papers/atg-local-filters-square/output/pdf/P41.pdf) · [TeX](papers/atg-local-filters-square/main.tex) · [Scope](papers/atg-local-filters-square/SCOPE.md) · [Check](papers/atg-local-filters-square/checks/verify.py) |
| **P43** | 1.0 | 9 | **[Rank-constrained forests and communication reversals in arithmetic tensor geometry](papers/atg-rank-constrained-forests/)**<br>Reduces single-copy binary shared-index pricing to rank-constrained forests and proves local-precision-driven communication-cost reversals (explicit 22-site certificate). | OpenAI ATG (Dec 2026) | [PDF](papers/atg-rank-constrained-forests/output/pdf/P43.pdf) · [TeX](papers/atg-rank-constrained-forests/main.tex) · [Scope](papers/atg-rank-constrained-forests/SCOPE.md) · [Check](papers/atg-rank-constrained-forests/checks/verify.py) |
| **P42** | 1.0 | 9 | **[Precision and cut costs for one shared bit](papers/atg-precision-cut-costs-shared-bit/)**<br>Quantifies the precision gap between satisfying a single cut versus all cuts simultaneously for one shared binary index, with exact finite height exclusions. | OpenAI ATG (Dec 2026) | [PDF](papers/atg-precision-cut-costs-shared-bit/output/pdf/P42.pdf) · [TeX](papers/atg-precision-cut-costs-shared-bit/main.tex) · [Scope](papers/atg-precision-cut-costs-shared-bit/SCOPE.md) · [Check](papers/atg-precision-cut-costs-shared-bit/checks/verify.py) |

---

## Track II — Core Self-Contained Mathematics & Exact Certificates (10 Papers)

| ID | Ver | Pages | Paper & Main Contribution | Domain / Anchor | Artifacts & Check |
| --- | --- | ---: | --- | --- | --- |
| **P36** | 1.0 | 10 | **[Two reflections and odd sign sums](papers/two-reflections-odd-sign-sums/)**<br>Two-interval heat-equation reflection comparison proving exact Gaussian/cosine-modulated, absolute-moment, and odd-majority first-Fourier extremality for odd-variance independent symmetric bounded sums. | Probability / Boolean analysis; Yu (`2608.29703`) | [PDF](papers/two-reflections-odd-sign-sums/output/pdf/P36.pdf) · [TeX](papers/two-reflections-odd-sign-sums/main.tex) · [Scope](papers/two-reflections-odd-sign-sums/SCOPE.md) · [Check](papers/two-reflections-odd-sign-sums/checks/verify.py) |
| **P05** | 1.0 | 15 | **[Arithmetic rigidity at saturation in lattice quantizer prediction](papers/lattice-quantizer-arithmetic-rigidity/)**<br>Proves positivity of the saturation quadratic coefficient iff the lattice admits an orthogonal basis, determines planar typical (`pi`) and badly approximable (`5*pi/4`) constants, and proves residual nonconvergence. | Lattice quantization / Harmonic analysis (companion to `P04`) | [PDF](papers/lattice-quantizer-arithmetic-rigidity/output/pdf/P05.pdf) · [TeX](papers/lattice-quantizer-arithmetic-rigidity/main.tex) · [Scope](papers/lattice-quantizer-arithmetic-rigidity/SCOPE.md) · [Check](papers/lattice-quantizer-arithmetic-rigidity/checks/verify.py) |
| **P04** | 1.1 | 13 | **[Minimax prediction for lattice quantizers with revealed dither](papers/lattice-quantizer-minimax-prediction/)**<br>Proves uniform small-budget minimax optimality of the cubic lattice in every fixed dimension and certifies a unique positive risk crossing between unit-area square and triangular lattices. | Lattice quantization / Information theory (companion to `P05`) | [PDF](papers/lattice-quantizer-minimax-prediction/output/pdf/P04.pdf) · [TeX](papers/lattice-quantizer-minimax-prediction/main.tex) · [Scope](papers/lattice-quantizer-minimax-prediction/SCOPE.md) · [Rev](papers/lattice-quantizer-minimax-prediction/REVISION.md) · [Check](papers/lattice-quantizer-minimax-prediction/checks/run_all.py) |
| **P35** | 1.0 | 8 | **[Powers of overlapping marginals](papers/powers-of-overlapping-marginals/)**<br>Proves non-commutative trace and partial-sum eigenvalue inequalities for powers of overlapping marginals of three-factor PSD operators and determines the sharp pure-state Schatten exponent `2/(2-alpha)`. | Matrix analysis / Quantum information | [PDF](papers/powers-of-overlapping-marginals/output/pdf/P35.pdf) · [TeX](papers/powers-of-overlapping-marginals/main.tex) · [Scope](papers/powers-of-overlapping-marginals/SCOPE.md) · [Check](papers/powers-of-overlapping-marginals/checks/verify.py) |
| **P38** | 1.0 | 9 | **[The second-order cost of exact sampling with input preview](papers/exact-sampling-input-preview/)**<br>Derives the exact `sqrt(n)` second-order seed-entropy coefficient for causal exact sampling: any `o(n)` lookahead retains the sequential coefficient while full preview halves it. | Information theory; Peng–Zhou (`1909.03530`); sequel to `P01` | [PDF](papers/exact-sampling-input-preview/output/pdf/P38.pdf) · [TeX](papers/exact-sampling-input-preview/main.tex) · [Scope](papers/exact-sampling-input-preview/SCOPE.md) · [Check](papers/exact-sampling-input-preview/checks/verify.py) |
| **P01** | 2.0 | 10 | **[The asymptotic seed entropy of exact causal channel realizations](papers/exact-causal-channels/)**<br>Proves `lim C_n(W)/n = max_x H(W_x)` for every finite memoryless channel `W` and bounds the binary-channel limiting total excess strictly in `(1.0666928, 1.3656151)` bits. *(Initially released in `v2026.12.27`, DOI [`10.5281/zenodo.25680006`](https://doi.org/10.5281/zenodo.25680006).)* | Information theory; Maniches (`2612.27484v1`, §10) | [PDF](papers/exact-causal-channels/output/pdf/Exact-Causal-Channels-v2.pdf) · [TeX](papers/exact-causal-channels/main.tex) · [Rev](papers/exact-causal-channels/REVISION.md) · [Check](papers/exact-causal-channels/checks/run.py) |
| **P32** | 1.0 | 15 | **[The price of compression in matrix multiplication](papers/matrix-multiplication-price-of-compression/)**<br>Proves that reducing scalar products in exact real/complex bilinear matrix multiplication forces absolute coefficient mass growth `mu_1 >= (9 - o(1)) G D^2`, with bounded-encoder extensions and matching fractional constructions. | Bilinear complexity / Numerical linear algebra; Dai–Lim (`2207.08769`) | [PDF](papers/matrix-multiplication-price-of-compression/output/pdf/P32.pdf) · [TeX](papers/matrix-multiplication-price-of-compression/main.tex) · [Scope](papers/matrix-multiplication-price-of-compression/SCOPE.md) · [Check](papers/matrix-multiplication-price-of-compression/checks/verify.py) |
| **P33** | 1.0 | 18 | **[Stability and coefficient mass in matrix multiplication](papers/matrix-multiplication-stability-mass/)**<br>Couples absolute coefficient mass and Frobenius growth in exact and approximate bilinear matrix multiplication, proving quantitative tradeoffs and matching fractional endpoint regimes. | Bilinear complexity / Numerical linear algebra (companion to `P32`) | [PDF](papers/matrix-multiplication-stability-mass/output/pdf/P33.pdf) · [TeX](papers/matrix-multiplication-stability-mass/main.tex) · [Scope](papers/matrix-multiplication-stability-mass/SCOPE.md) · [Check](papers/matrix-multiplication-stability-mass/checks/verify.py) |
| **P31** | 1.0 | 10 | **[The exact range of three-vote majority under a quartic penalty](papers/three-vote-majority-quartic-penalty/)**<br>Determines the exact dimension-free optimality interval `[4/13, 64/121]` for three-vote majority under a quartic first-Fourier penalty, including equality classification and stability constants via exact rational polynomial certificates. | Boolean analysis / Extremal combinatorics | [PDF](papers/three-vote-majority-quartic-penalty/output/pdf/P31.pdf) · [TeX](papers/three-vote-majority-quartic-penalty/main.tex) · [Scope](papers/three-vote-majority-quartic-penalty/SCOPE.md) · [Check](papers/three-vote-majority-quartic-penalty/checks/verify.py) |
| **P28** | 1.1 | 7 | **[Exact local certificates for the square-lattice Heisenberg antiferromagnet](papers/heisenberg-antiferromagnet-local-certificates/)**<br>Constructs a standalone, independently verifiable 61-site / 20-Gram-block exact rational operator lower bound (`-105518939833603130582970813 / 154742504910672534362390528` per site) on square tori of side `>= 11` and in the thermodynamic limit. | Mathematical physics / Exact SDP certificates | [PDF](papers/heisenberg-antiferromagnet-local-certificates/output/pdf/P28.pdf) · [TeX](papers/heisenberg-antiferromagnet-local-certificates/main.tex) · [Scope](papers/heisenberg-antiferromagnet-local-certificates/SCOPE.md) · [Rev](papers/heisenberg-antiferromagnet-local-certificates/REVISION.md) · [Check](papers/heisenberg-antiferromagnet-local-certificates/checks/run_all.py) |

---

## Reproduce all checks

Requires Python 3.9+ (standard library only, offline, zero external dependencies):

```sh
# Full verification: all 20 SHA256SUMS manifests + all 20 verification suites (~75 s, ~1.3 GB peak RAM in P04)
python3 -I -B verify_all.py

# Fast verification: all 20 manifests + 19 full suites + P04 boundary suite (~15 s, <100 MB RAM)
python3 -I -B verify_all.py --fast

# Verify only the Arithmetic Tensor Geometry track (10 papers)
python3 -I -B verify_all.py --track atg

# Verify one paper by ID
python3 -I -B verify_all.py --paper P40
```

---

## Versioning, review, and transparency policy

- All manuscripts in this repository are **working papers** that have not undergone external journal peer review unless explicitly noted, and no exhaustive global priority claim is made.
- Executable suites under `papers/*/checks/` verify finite instances, exact rational/integer certificates, and negative/mutation controls. General asymptotic, continuum, and universal-quantifier claims depend on the analytic proofs in `main.tex` and carry no claim of full formal proof-assistant verification.
- Exploration, drafting, verification-script authoring, and two rounds of isolated blind review were conducted with AI assistance under author supervision. Four papers (`P03`, `X01`, `P04`, `P28`) include `v1.1` boundary refinements documented in their `REVISION.md` files; each paper's `SCOPE.md` records explicit assumptions and limitations.
- Track I builds in part on recent December 2026 preprints in Arithmetic Tensor Geometry whose upstream definitions and numbering may continue to evolve.
- Updates and any future retractions are logged chronologically in [HISTORY.md](HISTORY.md). Previously released versions remain archived via Git tags and Zenodo DOIs.

---

## License and citation

This repository uses a dual-license split:

- **Code and verification scripts** (`verify_all.py`, `papers/**/checks/`): [Apache License 2.0](LICENSE).
- **Manuscripts, PDFs, and written documentation** (`papers/**/main.tex`, `papers/**/output/pdf/*.pdf`, `*.md`, `manifest.json`): [Creative Commons Attribution 4.0 International (CC BY 4.0)](LICENSE-PAPER).

See [NOTICE](NOTICE) for attribution details, [CITATION.cff](CITATION.cff) for citation metadata, and [.zenodo.json](.zenodo.json) for Zenodo archiving metadata.
