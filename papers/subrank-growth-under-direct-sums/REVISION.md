# Revision notes — P52c

## Version 3.0 · December 30, 2026 (33 pages, Flagship)

Major consolidation and expansion superseding both the earlier 44-page GitHub `v2.0` preprint and the shorter 10-page HexagonMath `2612.10002v1` (`https://hexagonmath.org/abs/2612.10002`), synchronized with HexagonMath `2612.10002v2`:

- **Field-dependent packing lifted to order three (Theorem 1.1, Sections 3–7)**: Replaces the split order-four / order-three constructions of `v2.0` with a single unified alternating-form encoding that proves $\mathrm{Q}_{\mathbb{F}}(Y^{[n]}) = nB + P_{\mathbb{F}}(n)$ simultaneously over every field $\mathbb{F}$ and every $n \ge 1$ already in order $d = 3$ (and all $d \ge 3$), with polynomial construction size in the arithmetic circuit descriptions, weights, and profits.
- **Order-three field-profile classification and $\mathrm{P}^{\mathrm{NP}}_{\parallel}$-completeness (Section 8, Theorem 8.1, Corollary 8.3)**: Resolves the order-three field-dependence question left open in `v2.0`, proving exact Boolean/solvability characterizations in every order $d \ge 3$ and establishing $\mathrm{P}^{\mathrm{FEAS}_{\mathbb{F}}}_{\parallel}$-completeness ($\mathrm{P}^{\mathrm{NP}}_{\parallel}$-completeness over fixed finite fields) of deciding strict two-copy gain $\mathrm{Q}_{\mathbb{F}}(Y\oplus Y) > 2\mathrm{Q}_{\mathbb{F}}(Y)$ on binary three-tensors.
- **Field comparison precision & priority attribution (Corollary 8.4)**: Restricts the enlarged integer-array comparison to orders **at least two** (replacing `"all orders"`), and adds explicit priority attribution noting that the single-copy equivalence $(1)\iff(2)$ for general binary three-tensors also follows from Ganz (`Hexagon 2612.02495v1`), while Corollary 8.4 restricts to concise tensors additive on their own copies over every field and extends the equivalence to direct-sum rates $(3)$.
- **Computable half-density approximation obstruction (Theorem 8.5)**: Constructs a single computable superadditive sequence with every prefix universally realizable over all fields whose disagreement set against any fixed tensor (or any family with $M^d = o(N)$) over any fixed finite field has lower density at least $1/2$.
- **Uniform dimension-independent restriction test (Section 9, Theorem 9.1)**: Introduces an order-$(d+2)$ partner $X$ independent of $S$ and its dimensions such that $\mathrm{Q}((L(S)\oplus X)^{[n]}) = n(N - \sigma(S,T))$ at every copy count $n \ge 1$ and in the direct-sum rate.
- **Five-group quantitative bounds & $6\times 6\times 6$ $W$-partner (Section 10, Proposition 10.1, Proposition 2.6)**: Incorporates the quantitative unconditional construction of `2612.10002v1` ($O(k^2)$ for $h\lfloor n/k\rfloor$, $O(H^2 L^3)$ for bounded prefixes, $(L-1)^{1/d}\le M_d(L)\le O(L^5)$) and the 9-entry $6\times 6\times 6$ binary partner attaining the full slice-rank increment of $W$ over every field.
- **409-module Lean 4 companion & streamlined 9-script Python suite**: Adds `output/lean-verification.zip` (409 Lean 4 modules, 1,901 named theorems/lemmas against Mathlib `v4.37.1`, audited in [LEAN-SCOPE.md](LEAN-SCOPE.md), noting explicitly that running-time and complexity-class identifications remain outside Lean) and replaces the old `v2.0` checks and split TeX files with a single self-contained `main.tex` (`pdfLaTeX`, 33 pages) and 9 stdlib-only Python checks (`checks/replay.py`).

## Version 2.0 · December 27, 2026 (44 pages)

- Upgraded the finite-prefix realization of `v1.0` to exact all-copy-count packing formulas in orders $p \ge 4$ (Section 11) and unconditional order $p = 3$ (Section 12), characterizing supremum-attaining infinite sequences and exact rational limiting excesses.
- Retained the v1.0 fixes, prior-work citations, and 11-check / 13-extended verification suite.

## Version 1.0 · December 27, 2026 (36 pages)

- Established the initial finite-prefix realization theorem with $\varepsilon$-approximation of limiting excess, Theorem A ($\max_X\{\mathrm{Q}(T\oplus X)-\mathrm{Q}(X)\}=\mathrm{sr}(T)$), field-dependent classification in order $p \ge 4$, alternating-bilinear-map separation, and minimal examples.

See [SCOPE.md](SCOPE.md) and [LEAN-SCOPE.md](LEAN-SCOPE.md) for review status and verification boundaries.
