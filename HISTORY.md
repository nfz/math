# History

This file records additions, revisions, and any retractions in `nfz/math`. For any updated paper, earlier snapshots remain accessible through Git tags and Zenodo release archives.

## December 31, 2026 — Matroid Representability Quartet (4 HexagonMath Preprints), P52c Hexagon v2 Sync & 337-Page Collected Monograph (`v2026.12.31-matroids-monograph`, 71 Unique Papers + 1 Monograph)

### Added — Matroid Representability Quartet (4 HexagonMath Published Preprints, 158 Pages)

- Added the four new HexagonMath preprints on matroid representability via tensor products and ordinary symmetric powers to [`hexagon_papers.json`](hexagon_papers.json) (`batch: "matroids"`, orders `1`–`4`, expanding Track III from 45 to **49 HexagonMath preprints** and the unified catalog from 67 to **71 unique papers**, **1,549 unique pages**):
  - [`hexagon:2612.12964v1`](https://hexagonmath.org/abs/2612.12964) (`54 pp.`, `math.CO`) — **Treewidth thresholds for graphic tests of matroid representability**: proves exact treewidth threshold 3 for division-ring graphic tensor tests on connected matroids and treewidth threshold 2 for field representability when each product admits a full-rank ordinary symmetric square (including disconnected inputs), alongside sharp clique-product grid-minor bounds and flag-splitting criteria.
  - [`hexagon:2612.12959v1`](https://hexagonmath.org/abs/2612.12959) (`40 pp.`, `math.CO` / `math.AG` / `math.AC`) — **Symmetric powers of Latin square matroids and the classification of infinite chains**: proves a Latin square matroid admits all-degree ordinary symmetric powers iff it is cyclic or elementary abelian (with a single-degree cyclicity test under one marked vertex), classifies all infinite labelled chains on noncyclic elementary abelian tables via prime ideals avoiding nonzero affine linear forms, and establishes a homeomorphism to the constructible topology.
  - [`hexagon:2612.12958v1`](https://hexagonmath.org/abs/2612.12958) (`34 pp.`, `math.CO` / `math.AG`) — **Symmetric squares without tensor squares and amalgamation in rank three**: constructs two 13-point and one 14-point simple 3-connected rank-three matroids admitting symmetric squares but no tensor squares (every proper minor field-representable), proves a greatest simultaneous extension theorem in the weak order via rank-six amalgamation, and gives greatest ordered lifts through rank two.
  - [`hexagon:2612.12967v1`](https://hexagonmath.org/abs/2612.12967) (`30 pp.`, `math.CO`) — **Rank-three excluded minors for symmetric powers at every admissible size**: constructs simple rank-three excluded minors for symmetric powers at every size $n \ge 9$ (all proper minors rational-representable for $n \ge 12$) and exponentially many nonisomorphic noncommutative division-ring examples admitting compatible tensor powers in all degrees.

### Updated — P52c Live HexagonMath v2 Synchronization

- Synchronized `2612.10002` (`P52c`) in [`hexagon_papers.json`](hexagon_papers.json) and `README.md` with the live published HexagonMath **`2612.10002v2`** record (`Prescribing Tensor Subrank Growth under Direct Sums`, 33 pp., `2026-12-31`, 4 MSC2020 codes `15A69, 14N07, 68Q17, 68Q15`, 10 subject tags, `has_lean: true` pointing to the 409-module / 1,901-theorem Lean 4 companion archive in `nfz/math`). Both the GitHub `v3.0` flagship and HexagonMath `2612.10002v2` now match identically at 33 pages (`464 + 1,118 - 33 = 1,549` unique pages; **19** unique Lean 4 verified papers).

### Archived — 337-Page Collected Monograph (Separate Archive, Not Double-Counted)

- Archived the 337-page collected monograph **[Matroid Representability through Products and Powers](monographs/matroid-representability/)** (9 Parts, 63 Chapters, 23 finite verification tasks via `python3 anc/run.py`) under `monographs/matroid-representability/` (`Matroid-Representability-Monograph.pdf`, `Matroid-Representability-source.zip`, `README.md`, and `SHA256SUMS`), keeping `papers/` and `manifest.json` strictly scoped to the 23 standalone `verify_all.py` GitHub working papers so there is zero double-counting.
- Rebuilt GitHub Pages (`docs/` via `build_site.py`) with a dedicated monograph landing page ([`docs/monographs/matroid-representability/`](https://nfz.github.io/math/monographs/matroid-representability/)), monograph showcase block on `docs/index.html`, `Matroid Quartet` badges and updated filter counts (`71` All / `30` Featured / `49` HexagonMath / `19` Lean 4), updated `docs/papers.json` (`unique_paper_count: 71`, `hexagon_paper_count: 49`, `monograph_count: 1`), `docs/references.bib` (72 unique entries), `docs/feed.atom` (72 entries), `docs/sitemap.xml`, `README.md`, `.zenodo.json`, and `CITATION.cff`.

## December 31, 2026 — P52c v3.0 Flagship & 45-Paper HexagonMath Unified Portal (`v2026.12.31-hexagon-portal`, 67 Unique Papers)

### Updated

- **P52c** — **[Prescribing Tensor Subrank Growth under Direct Sums](papers/subrank-growth-under-direct-sums/)** (`v2.0` 44 pp. → `v3.0` 33 pp. flagship, Kevin Cui; cross-linked with [`hexagon:2612.10002`](https://hexagonmath.org/abs/2612.10002))
  - Consolidates and elevates the field-dependent integer packing theorem from order $4$ down to **order $3$** over every field simultaneously (Theorem 1.1: $Q_F(Y^{\oplus n}) = nB + P_F(n)$), proves $\mathrm{P}^{\mathrm{NP}}_{\parallel}$-completeness of strict two-copy gain over fixed finite fields (Corollary 8.3), refines field-comparison tests to order $\ge 2$ with explicit priority attribution to Ganz (`2612.02495v1`, Corollary 8.4), exhibits a computable sequence with lower disagreement density $\ge 1/2$ (Theorem 8.5), and adds uniform restriction tests (Theorem 9.1) alongside exact slice-rank common-summand duality.
  - Archives the full **409-module / 1,901-theorem Lean 4 formalization** in `output/lean-verification.zip` (708 KB) with explicit scope boundaries in `LEAN-SCOPE.md`, and streamlines computational verification to 9 independent standard-library suites executed via `checks/replay.py` (31-file `SHA256SUMS`, `verify_all.py --paper P52c` PASS).

### Added — Unified 67-Paper Portal & Track III (45 HexagonMath Published Preprints)

- Added verified machine-readable catalog [`hexagon_papers.json`](hexagon_papers.json) indexing all **45 HexagonMath published preprints** (937 pages; 18 with Lean 4 formalizations):
  - **Batch 2 — Flagship Tier-A Release (15 papers, `2612.12379`–`2612.12422`)**: Oganesyan Fourier concentration conjectures, Fermat curve torsion packets, Bergman–Rubin weighted Chebyshev conjectures, fractional chromatic denominators, channel-simulation noise thresholds, online tight-frame discrepancy, additive code list recovery, random graph union edge insertion, joint Hilbert sum range, finite skew Hilbert cube-root correction, five-subspace quiver flag homology, perturbed 4-tensor subrank minimax order, finite extremal subgraph cores, finite-cover integer specialization, and local-filter precision on the binary square.
  - **Batch 0 — Foundational HexagonMath Releases (5 papers, `2612.10002`–`2612.10540`)**: `P52c` (cross-linked with GitHub `v3.0`), real vs. complex factor-analysis submatrix thresholds (`FA`), matroid representability via tensor/symmetric powers (`S05`), phase-only vs. magnitude-only recovery masks (`ATG-F2`), and symmetric torus degree of AND (`P42`).
  - **Batch 1 — Core & Series Preprints (25 papers, `2612.11426`–`2612.11508`)**: Hopf-action nilpotence, zero-dimensional Abelian integral zeros, iterated algebra subrank, Gray–Wyner cut-set tightness, matrix-product removal, coefficient Bautin bounds, finite-group prefix sums, asymptotic tensor restriction, distributed Rényi sampling, slice/partition rank of 4-APs, mixed characteristic roots, discrete projection rounding, blow-up ranks, polynomial zero-height inverse problems, conic sampling rigidity/certificates, and character generator thresholds.
- Upgraded `build_site.py`, `docs/index.html`, `docs/papers.json`, `docs/references.bib`, `docs/feed.atom`, `docs/sitemap.xml`, `README.md`, `.zenodo.json`, and `CITATION.cff` into a searchable **67-paper unified portal** (1,391 unique pages; 23 GitHub working papers [464 pp.] + 45 HexagonMath preprints [937 pp.], `P52c` cross-linked; 19 papers with Lean 4 formalizations), linking HexagonMath preprints directly to their canonical `hexagonmath.org` URLs without duplicating PDFs.

## December 28, 2026 — P38 Series: Exact Sampling v2.0, Timing-Laws & Gaussian Decision Regularity (`v2026.12.28-p38-series`, 23 Papers)

### Updated

- **P38** — **[The second-order cost of exact sampling with input preview](papers/exact-sampling-input-preview/)** (`v1.0` 9 pp. → `v2.0` 20 pp., Kevin Cui)
  - Adds bounded full-preview remainder $L\sqrt{n} + O_W(1)$, exact sequential logarithmic correction $2L\sqrt{n} + \kappa\ln n + O_W(1)$ determined by the spread of third moments at extreme standard deviations, the equal-variance boundedness criterion ($\Delta_a = 0$ iff uniform boundedness across all schedules when $a = b > 0$), and strict linear-window bounds inside $(L, 2L)$.
  - Expands bibliography to 16 references and expands verification to 3 suites (`checks/run_all.py`: `verify.py`, `verify_local.py`, `boundary.py`), rebuilt deterministically with Tectonic `0.17.0`.

### Added

- **P38b** — **[Decision times, attainable martingale laws and exact sampling](papers/timing-laws/)** (`v1.0`, 59 pp., Kevin Cui)
  - Separates path recovery from terminal recovery for deterministic decision schedules, proves an exact matching formula for the worst directed quadratic Wasserstein distance (plus dimension/action budget bounds), classifies finite terminal laws via cubics, and derives general-schedule second-order exact sampling prices with the certified half-window interval $(0.4194, 0.4821)$.
  - Includes standalone Section 6 reading excerpt (`distance.tex`), verbatim P38 Lemma 3.2 excerpt (`quantile.tex`), 17 references, and 14 standalone verification checks (`checks/run_all.py`, including cross-paper digest check `checks/check_quantile.py`).
- **P38c** — **[Two regularity thresholds for Gaussian decisions](papers/gaussian-decision-regularity/)** (`v1.0`, 41 pp., Kevin Cui)
  - Proves sharp summability ($\sum r_j < \infty \iff$ bounded densities) and square-summability ($\sum r_j^2 < \infty \iff$ absolute continuity) thresholds for controlled Gaussian timing laws, extends both to positive-definite covariance matrices in fixed dimension, and constructs an explicit singular law on $[0,1)$ with fair individual binary digits and normality in every integer base, together with a five-bit threshold for short digit blocks.
  - Includes 16 references and 6 standalone verification checks (`checks/run_all.py`).
- Total collection now comprises **23 papers and 475 main-text pages** (Track I: 11 papers; Track II: 12 papers).

## December 28, 2026 — P03 Version 2.0: Weighted Diagonal Profiles, Cut Entropy & Gaussian Fluctuations (`v2026.12.28-p03-v2`, 21 Papers)

### Updated

- **P03** — **[Robust partition rank of the diagonal tensor and the cost of a common label](papers/atg-robust-partition-rank/)** (`v1.1` 24 pp. → `v2.0` 92 pp., Kevin Cui)
  - Expands from 24 to 92 pages, adding ordinary weighted diagonal Frobenius profiles and tied-minimizer classification (Sections 2–5), sharp unit-weight stability exponents, shared-label contraction profiles (Sections 6–7), and the minimum cut entropy threshold, correlated Gaussian fluctuations, conditional jump laws, and allocation regimes for grouped tensor powers (Section 8).
  - Revises Theorem 7.8 to specify elimination operation order, count full retained weights including singleton footprints, and state the exact budget range for rigidity, backed by a four-vertex regression example in `checks/uniform.py`.
  - Expands the bibliography from 8 to 14 references (Bérczi et al., Yan–Gan, Datta–Leditzky, k-support norm, modular commutators, quantum CLT), adds a standalone 29-page reading copy of Section 8 (`output/pdf/P03-entropy.pdf`) and Figure 1 (`output/P03-allocation.png`), and expands the standalone verification suite to 11 finite checks plus reading-copy and plot verifiers (`checks/run_all.py`, `checks/extract_entropy.py --check`, `checks/allocation_plot.py --check`).
  - Total collection now comprises **21 papers and 364 main-text pages**.

## December 27, 2026 — P01 Version 3.0: Sharp Binary Constant & Uniform-Row Phase Transition (`v2026.12.27-p01-v3`, 21 Papers)

### Updated

- **P01** — **[The asymptotic seed entropy of exact causal channel realizations](papers/exact-causal-channels/)** (`v2.0` 10 pp. → `v3.0` 44 pp., Kevin Cui)
  - Tightens the limiting excess constant for Maniches's binary channel from $(1.0666928, 1.3656151)$ bits to $1.079605930131 \le c_* < 1.204220943369$ bits via nested credits and multi-stage running-minimum barriers.
  - Adds Sections 7–10 establishing universal seed-list characterizations and the complete phase transition near uniform rows ($v_n \to 0$): total excess tends to $0$ iff $nv_n \to 0$ and to $\log_2 e$ iff $nv_n \to \infty$ (with uniform/geometric total-variation limits), leading excess $\sqrt{2/\pi}\,h_n\log_2(1/h_n)$ with a half-normal atom-deficit limit for $h_n = \sqrt{nv_n} \to 0^+$, a universal critical variational curve $\mathcal{F}(\tau)/\ln 2$ strictly exceeding the Gaussian crossing area for $nv_n \to \tau \in (0,\infty)$, and an integer count recursion at fixed binary bias.
  - Expands attribution (Celli et al., Compton), updates `SCOPE.md` and `REVISION.md` (linking to `v2.0` at commit `ff36f37`), and expands the standalone verification suite to **16 checks** (`checks/run.py`, all matching `checks/expected.txt`).

## December 27, 2026 — P52c Version 2.0: Exact All-Copy-Count Subrank Growth (`v2026.12.27-p52c-v2`, 21 Papers)

### Updated

- **P52c** — **[Subrank growth under direct sums of tensors](papers/subrank-growth-under-direct-sums/)** (`v1.0` 36 pp. → `v2.0` 44 pp., Kevin Cui)
  - Adds **Section 11** (one-item-at-a-time recovery and one-sided cut matching in orders $p \ge 4$, Theorem 11.3 & Example 11.4) and **Section 12** (exact three-factor construction for all copy counts $n \ge 1$, Theorem 12.1, infinite-sequence characterization Corollary 12.4, upgraded Main Theorem & Theorem F with exact rational limiting excess $Q_+(Y)-Q(Y)=\rho$, and Corollary 12.6).
  - Retains all `v1.0` fixes (Corollary 8.3 / Example 8.4 numerator $76$ and $R > 152$, full 8-item bibliography, Ganz prior-work attribution, and AI-assistance disclosure).
  - Expands verification suite to **11 default / 13 extended** standalone checks (`checks/exact.py`, upgraded `checks/delay.py`, updated `profile.html` / `checks/profile.js`, all passing and matching archived JSONs), rebuilt cleanly with Tectonic `0.17.0`.

## December 27, 2026 — Subrank Growth Under Direct Sums (`v2026.12.27-p52c`, 21 Papers)

### Added

- **P52c** — **[Subrank growth under direct sums of tensors](papers/subrank-growth-under-direct-sums/)** (`v1.0`, 36 pp., Kevin Cui)
  - Proves exact partner-gain formulas $G(S,T) = \min_{P,b}\{|P|-b : D_b \oplus (T/P) \preceq S\}$ and $\max_X\{Q(T\oplus X)-Q(X)\} = \sup_X\{Q_+(T\oplus X)-Q_+(X)\} = \mathrm{sr}(T)$ for all orders $p \ge 3$ over every field.
  - Realizes every finite superadditive list of nonnegative integers starting at zero as $Q(Y^{\oplus n}) - nQ(Y)$ ($1 \le n \le L$) by a single concise binary tensor $Y$ of any prescribed order $p \ge 3$ over all fields simultaneously, with limiting excess approximating any allowed $\rho$ from above; characterizes uniformly bounded field-dependent lists in order $p \ge 4$ via finite Boolean combinations of polynomial solvability predicates.
  - Gives an alternating-bilinear-map construction separating polynomial solvability from nonsolvability by a uniform positive average-subrank gap at every copy count $n \ge 1$, characterizing $\mathcal{E}(K) \subseteq \mathcal{E}(L)$ via both $Q$ and $Q_+$.
  - Includes 10 standalone standard-library verification scripts (`checks/verify.py`, all 10 passing and matching archived JSON outputs), `SCOPE.md`, `REVISION.md`, interactive `profile.html`, and 47-file `SHA256SUMS` manifest.

## December 27, 2026 — Curated ATG & Core Release (`v2026.12.27-curated`, 20 Papers)

### Added (19 Curated Working Papers)

- **Track I — Arithmetic Tensor Geometry & Asymptotic Tensor Spectrum (10 papers)**:
  - **P40** — [Trees in arithmetic tensor geometry](papers/atg-trees/) (`v1.0`, 12 pp.)
  - **P03** — [Robust partition rank of the diagonal tensor and the cost of a common label](papers/atg-robust-partition-rank/) (`v1.1`, 24 pp.)
  - **P02** — [A binary axis in the square test for arithmetic tensor geometry](papers/atg-binary-axis-square-test/) (`v1.0`, 7 pp.)
  - **X01** — [Common storage for mutually exclusive paths of linear requests](papers/etg-common-storage-linear-requests/) (`v1.1`, 9 pp.)
  - **P08** — [Unbiased joint estimation under an entropy budget](papers/atg-unbiased-joint-estimation/) (`v1.0`, 10 pp.)
  - **P52b** — [Diagonal restrictions of direct sums of the small Coppersmith–Winograd tensor](papers/atg-small-cw-direct-sums/) (`v1.0`, 5 pp.)
  - **P09** — [Heights and position-dependent prices of integral tensor lifts](papers/atg-integral-tensor-lifts/) (`v1.0`, 9 pp.)
  - **P41** — [Local filters at the square in arithmetic tensor geometry](papers/atg-local-filters-square/) (`v1.0`, 9 pp.)
  - **P43** — [Rank-constrained forests and communication reversals in arithmetic tensor geometry](papers/atg-rank-constrained-forests/) (`v1.0`, 9 pp.)
  - **P42** — [Precision and cut costs for one shared bit](papers/atg-precision-cut-costs-shared-bit/) (`v1.0`, 9 pp.)
- **Track II — Core Self-Contained Mathematics & Exact Certificates (9 new papers, joining P01)**:
  - **P36** — [Two reflections and odd sign sums](papers/two-reflections-odd-sign-sums/) (`v1.0`, 10 pp.)
  - **P05** — [Arithmetic rigidity at saturation in lattice quantizer prediction](papers/lattice-quantizer-arithmetic-rigidity/) (`v1.0`, 15 pp.)
  - **P04** — [Minimax prediction for lattice quantizers with revealed dither](papers/lattice-quantizer-minimax-prediction/) (`v1.1`, 13 pp.)
  - **P35** — [Powers of overlapping marginals](papers/powers-of-overlapping-marginals/) (`v1.0`, 8 pp.)
  - **P38** — [The second-order cost of exact sampling with input preview](papers/exact-sampling-input-preview/) (`v1.0`, 9 pp.)
  - **P32** — [The price of compression in matrix multiplication](papers/matrix-multiplication-price-of-compression/) (`v1.0`, 15 pp.)
  - **P33** — [Stability and coefficient mass in matrix multiplication](papers/matrix-multiplication-stability-mass/) (`v1.0`, 18 pp.)
  - **P31** — [The exact range of three-vote majority under a quartic penalty](papers/three-vote-majority-quartic-penalty/) (`v1.0`, 10 pp.)
  - **P28** — [Exact local certificates for the square-lattice Heisenberg antiferromagnet](papers/heisenberg-antiferromagnet-local-certificates/) (`v1.1`, 7 pp.)
- **Repository Infrastructure**:
  - Unified author byline capitalization (`Kevin Cui`) across all 19 newly added TeX sources and freshly recompiled PDFs (Tectonic `0.17.0`), pinned upstream OpenAI `math` commit hashes in `X01` and `P42`, and added top-level `verify_all.py` and `manifest.json`.
  - Left `papers/exact-causal-channels/` (`P01`, `v2026.12.27`) untouched.

## December 27, 2026 — Initial Release (`v2026.12.27`)

### Added

- **[The asymptotic seed entropy of exact causal channel realizations](papers/exact-causal-channels/)** (version 2, Kevin Cui)
  - Proves $nh \le C_n(W) \le nh + 2\sqrt{nv} + \log_2 e$ and $\lim_{n\to\infty} C_n(W)/n = h = \max_x H(W_x)$ for every finite memoryless channel $W$, resolving the asymptotic rate open problem in Maniches (`arXiv:2612.27484v1`, Section 10).
  - Proves $n \le C_n(W_0) \le n + \log_2 e$ and $1.0666928 < c_* < 1.3656151$ for the binary channel $W_0 = ((1/4,3/4),(1/2,1/2))$.
  - Includes finite-state extension (Section 7), revision notes (`REVISION.md`), and five standalone exact-arithmetic & mutation-testing scripts (`checks/run.py`).
  - Release `v2026.12.27` archived on Zenodo: DOI [`10.5281/zenodo.25680006`](https://doi.org/10.5281/zenodo.25680006) (Concept DOI: [`10.5281/zenodo.25680005`](https://doi.org/10.5281/zenodo.25680005)).
