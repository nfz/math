# Scope and reproduction — P32: The price of compression in matrix multiplication

## Scope and hypotheses

- Establishes asymptotic lower bounds on the absolute coefficient mass `mu_1 >= (9 - o(1)) G D^2` (where `G` is the compression ratio and `D = log G / log log G`) for exact real and complex bilinear matrix multiplication algorithms, together with bounded-encoder error extensions and a certified finite line (denominator 20, intercept `1089/500`).
- Sections 6–8 provide matching constructions for the fractional relaxation, proving the required regularized square-root estimate directly in Section 8.
- Companion joint tradeoffs with Frobenius growth appear in `P33`.

## Boundaries

- Matching asymptotic constants are proved in the fractional relaxation with varying dimensions; integer attainment by an executed algorithm remains open.
- Span conversion in Sections 5 and 9 requires independent protection of product ranges. Correlated cancellation, hardware throughput, and the matrix multiplication exponent `omega` remain outside this paper. No priority claim or formal verification is implied.

## Independent checks

Run from this directory using Python 3.9+ (standard library only):

```sh
OMP_NUM_THREADS=1 CUDA_VISIBLE_DEVICES="" python3 -I -B -O checks/verify.py
```

The checker certifies the polynomial inequalities via exact Bernstein-basis subdivision (bidegrees `(3,3)` and `(6,8)`, 48 terminal cells, 3,567 coefficients, depth <= 8), verifies a negative control shifting the intercept to `217/100`, checks all 64 mixed coefficients of a 7-product `2 × 2` formula, 1,082 signed-majority identities, all 48 signed permutations in a noncommuting trace example (with missing-product and shared-sign negative controls), and rational squared-error bounds for the protected-range example. General theorems are proved in `main.tex`.

To rebuild the PDF from source with Tectonic:

```sh
out=$(mktemp -d)
tectonic --keep-logs -o "$out" main.tex
```
