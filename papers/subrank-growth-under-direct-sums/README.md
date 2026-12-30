# Exact Field-Dependent Integer Packing in Order-3 Tensor Subrank: Parallel-NP-Complete Two-Copy Gain, Half-Density Obstructions, and Slice-Rank Duality

**Kevin Cui** · Working paper P52c · Version 3.0 · December 30, 2026 · 33 pages · [HexagonMath 2612.10002](https://hexagonmath.org/abs/2612.10002)

[Read the paper](output/pdf/P52c.pdf) · [LaTeX source](main.tex) · [Lean 4 archive (409 modules)](output/lean-verification.zip) · [Lean scope](LEAN-SCOPE.md) · [Scope](SCOPE.md) · [Revision notes](REVISION.md) · [Verification](verification.txt)

How much can a fixed bilinear map gain from parallel evaluation? Write $\mathrm{Q}_{\mathbb{F}}(T)$ for exact subrank over a field $\mathbb{F}$, $T^{[n]}$ for the $n$-fold direct sum, and $g_{T,\mathbb{F}}(n)=\mathrm{Q}_{\mathbb{F}}(T^{[n]})-n\mathrm{Q}_{\mathbb{F}}(T)$ for the excess subrank on $n$ copies.

**Theorem 1.1 proves that already in order three, a single concise $\{0,1\}$ tensor $Y$ encodes an arbitrary field-dependent unbounded integer packing problem across every copy count simultaneously:**

$$\mathrm{Q}_{\mathbb{F}}(Y^{[n]}) = nB + P_{\mathbb{F}}(n) \qquad \text{for every field } \mathbb{F} \text{ and every } n \ge 1,$$

where $P_{\mathbb{F}}(n)$ maximizes profit over item types whose integer polynomial systems are soluble in $\mathbb{F}$, with polynomial construction size for each fixed order $d \ge 3$.

This expanded 33-page flagship (`v3.0`) consolidates and supersedes both the shorter 10-page [HexagonMath `2612.10002v1`](https://hexagonmath.org/abs/2612.10002) (covering unconditional growth and Section 10) and the earlier 44-page GitHub `v2.0` preprint (lifting field-dependent packing from order four down to order three and adding complexity, half-density obstructions, uniform restriction tests, and a 409-module Lean 4 companion archive).

## Reading guide

| Question | Where to look |
| --- | --- |
| Exact field-dependent packing formula in order $d \ge 3$ | Theorem 1.1, Sections 3–7 |
| Realizable finite & infinite superadditive excess lists over all fields | Corollary 1.2, Section 10 ($O(k^2)$ for $\lfloor n/k\rfloor$, $(L-1)^{1/d}\le M_d(L)\le O(L^5)$) |
| Exact characterization of field-dependent finite profiles | Theorem 8.1 (solvability conditions vs. Boolean combinations) |
| Complexity of deciding strict two-copy gain $\mathrm{Q}_{\mathbb{F}}(Y\oplus Y)>2\mathrm{Q}_{\mathbb{F}}(Y)$ | Corollary 8.3 ($\mathrm{P}^{\mathrm{FEAS}_{\mathbb{F}}}_{\parallel}$-complete; $\mathrm{P}^{\mathrm{NP}}_{\parallel}$-complete over fixed finite fields) |
| Comparing fields via subrank and direct-sum rate | Corollary 8.4 (order $\ge 2$ tests; priority note for Ganz `[7]`) |
| Single computable sequence with $\ge 1/2$ disagreement lower density | Theorem 8.5 (over every fixed finite field and $M^d=o(N)$) |
| Slice rank as maximal single-summand gain & $6\times 6\times 6$ $W$-partner | Theorem 1.3 ($\max_X\{\mathrm{Q}(T\oplus X)-\mathrm{Q}(X)\}=\mathrm{sr}(T)$), Section 2, Proposition 2.6 |
| Dimension-independent uniform restriction test for $\sigma(S,T)$ | Theorem 9.1, Section 9 (order $d+2$, exact at every copy count) |
| Lean 4 formalization index & verified theorem boundaries | Section *Formal verification* (p. 32), [LEAN-SCOPE.md](LEAN-SCOPE.md) |

## Reproduce the verification suite

### 1. Independent Python checks (9 scripts, standard library only)

From this directory, run with Python 3.9 or later (no third-party packages or network required):

~~~sh
python3 -I -B checks/replay.py
~~~

This replays all 9 independent finite verification scripts (`u2.py`, `six.py`, `short_binary.py`, `conversion.py`, `exterior.py`, `sparse.py`, `cut_profiles.py`, `column_groups.py`, `prefix.py`) and checks exact JSON equality against their archived references. See [verification.txt](verification.txt) for the recorded output.

To verify file integrity across the entire directory:

~~~sh
shasum -a 256 -c SHA256SUMS   # macOS
sha256sum -c SHA256SUMS       # Linux
~~~

### 2. Companion Lean 4 archive (409 modules, 1,901 named theorems/lemmas)

The standalone Lean 4 verification archive (`output/lean-verification.zip`, built against Mathlib `v4.37.1`) formalizes all main mathematical constructions and theorems of the paper—including Theorem 1.1, Corollary 1.2, Theorem 1.3, Proposition 2.6, Theorem 8.1, Corollary 8.3 (correctness and polynomial output size bounds), Corollary 8.4, Theorem 8.5, Theorem 9.1, and Proposition 10.1. Running-time bounds and complexity-class identifications remain outside Lean; see [LEAN-SCOPE.md](LEAN-SCOPE.md) for the complete declaration-by-declaration boundary audit.

Unpack `output/lean-verification.zip` and run its bundled verifier against a local Mathlib `v4.37.1` build:

~~~sh
python3 -B verify.py --mathlib /path/to/mathlib --reference verification.json --out reproduced.json
~~~

## Build the PDF

`main.tex` is a single self-contained `pdfLaTeX` file (`amsart`, `lmodern`, `booktabs`, `amsmath`, `amssymb`, `microtype`, `hyperref`) with embedded bibliography and zero external figures:

~~~sh
pdflatex main.tex && pdflatex main.tex && pdflatex main.tex
~~~

The distributed PDF (`output/pdf/P52c.pdf`, 33 pages) was compiled with 3-pass TeX Live 2026 `pdfLaTeX` with zero errors, zero warnings, and zero overfull boxes.

## Citation and status

Kevin Cui. *Exact Field-Dependent Integer Packing in Order-3 Tensor Subrank: Parallel-NP-Complete Two-Copy Gain, Half-Density Obstructions, and Slice-Rank Duality*. Working paper P52c, version 3.0, December 30, 2026. Also posted on HexagonMath at [https://hexagonmath.org/abs/2612.10002](https://hexagonmath.org/abs/2612.10002). [Citation metadata](CITATION.cff)

This paper extends a question motivated by the [earlier small Coppersmith–Winograd paper, P52b](../atg-small-cw-direct-sums) and is completely self-contained. It has not undergone independent external peer review. AI assistance, verification boundaries, and prior-work attribution are documented in [SCOPE.md](SCOPE.md) and [LEAN-SCOPE.md](LEAN-SCOPE.md).

The manuscript, PDF, and documentation are licensed under [CC BY 4.0](LICENSE-PAPER). Code, Lean files, and reference data are licensed under [Apache 2.0](LICENSE).
