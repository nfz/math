# P38 v2.0 · Scope and reproduction

## Assumptions and results

A fixed finite table is used at every horizon. Each schedule is prescribed before play, with index j announced between times 1 and j. One independent discrete seed is drawn before the announcements. Every fixed input word must yield the exact product output law. Costs are Shannon entropies in bits. Tests can choose inputs from past outputs and change with the threshold. This freedom belongs to the proof of the bounds. It does not change the prescribed announcement times.

Let h be the maximum row entropy, a and b the smallest and largest self-information standard deviations among the maximizing rows, and Δ_s the spread of third centered moments of those rows with standard deviation s. Set L = (b − a)/√(2π).

## Results and limits

- The main theorem in Section 1 preserves the original leading coefficients, including 2L for sublinear maximum lookahead. The sharper estimates apply to the two endpoint schedules separately.
- Full preview has excess L√n + O_W(1). Section 3 couples the information quantiles of all words for integration and proves a uniform bound including atoms. The common uniform variable is never used as a seed.
- Sequential announcements have excess 2L√n + κ ln n + O_W(1), with natural logarithm and κ in Theorem 1.1. Section 6 matches one-sided slopes when a > 0. The strip crossing zero uses a curvature inequality. At a = 0 < b a half-line argument handles the identity step separately and κ = 0. Proposition 2.2 covers b = 0. A fixed positive entropy gap controls all nonmaximizing rows when present.
- If a = b > 0, κ = φ(1)Δ_a/(3a²). Uniform boundedness of the excess across all prescribed schedules and horizons is equivalent to Δ_a = 0. The logarithmic coefficient for other schedules can differ.
- For a < b and sliding announcements at max(1, j − w_n) with w_n/n tending to α in (0, 1), Theorem 7.1 places the lower and upper limits of the normalized excess strictly inside (L, 2L). The initial block followed by sequential announcements has its own exact limit H_α. The companion paper Decision times, attainable martingale laws and exact sampling proves existence and strict monotonicity of this limit in Section 12. Maximum lookahead alone does not give the strict upper bound.
- The paper gives no uniform estimate for tables varying with n, no adaptive timing theorem, no general limiting constant for the bounded errors, and no external priority assessment. The changing-family assertion in Proposition 4.1 concerns the original profile limit with its stated moment assumptions.

## What the checks cover

[Original checks](checks/verify.py) cover 112 labeled tree thresholds, seven preview horizons, 50 reflection horizons, 24 four-step schedules for each of two pairs, 92 timing comparisons, Table 1 through 1024 steps and the 580 by 12 matrix with its deletion control.

[Endpoint checks](checks/verify_local.py) reconstruct the rows from cell counts. They verify the two random-walk formulas and a parity gain through 64 steps, compare four schedules at lengths 4, 6, 8 and 10, check a zero step with and without a lower-entropy row, and recompute both logarithmic examples through 1024 steps. Threshold counts and finite costs are integers and fractions. Normal densities, scaled residuals and midpoint integration are numerical diagnostics. Neither these diagnostics nor the finite tests prove the asymptotic results. See [recorded output](verification.txt).

[Boundary controls](checks/boundary.py) independently reconstruct the two equal-variance pairs, test the sign switch in the pointwise cubic maximum, and enumerate the six vertices for uniform rows of sizes two and three. The one-step gap illustrates why a bounded error can still be positive.

## Reproduce

From this directory, use Python 3.9 or later with its standard library.

```sh
shasum -a 256 -c SHA256SUMS
python3 -I -B checks/run_all.py
```

The [reference transcript](verification.txt) records 3 checks. The proofs are in the manuscript. Finite calculations can reveal errors in specific instances. They cannot certify the limit theorems.

To build the paper with Tectonic, run `python3 -I -B build.py ../P38-rebuilt`. Add `--offline` if the required TeX resources are cached. The destination must be a new directory outside this source tree. The script uses deterministic mode with `SOURCE_DATE_EPOCH=1798416000` and reports whether the new PDF matches the distributed file byte for byte. Different TeX bundles or fonts may change the bytes.

AI tools assisted with research, drafting, software and internal review. This edition has not undergone external peer review or formal proof verification. The literature comparisons do not establish priority.
