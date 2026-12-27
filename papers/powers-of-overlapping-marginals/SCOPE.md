# Scope and reproduction — P35: Powers of overlapping marginals

## Scope and hypotheses

- All spaces are finite-dimensional. Theorem 3.1 establishes a non-commutative partial-sum eigenvalue inequality for powers of overlapping marginals of three-factor positive semidefinite operators, with a full-sum equality characterization for nonzero inputs.
- Section 4 characterizes pure-state equality and provides three-label and four-label counterexamples establishing the sharp pure-state Schatten exponent `2 / (2 - alpha)`.
- Theorem 5.1 allows unequal dimensions and two regularization parameters; normalized traces enter from Section 5 onward on positive contractions, with an application to sign compressions.

## Boundaries

- No minimal counterexample dimension claim is made.
- The projection example demonstrates that the mixed perturbation term cannot be omitted.
- No claim about matrix multiplication complexity, device performance, formal verification, or priority is made.

## Independent checks

Run from this directory using Python 3.9+ (standard library only):

```sh
OMP_NUM_THREADS=1 CUDA_VISIBLE_DEVICES="" python3 -I -B -O checks/verify.py
```

The checker uses exact integer square roots and rational enclosures for both exponent-`3/2` failures and three sparse exponent-`7/5` examples, checks two projection equality/missing-term controls, enumerates all 455 `2 × 2` arrays on the denominator-12 probability grid at three powers, and tests deterministic complex purifications (12 full, 30 partial, 20 regularized, 8 sign-average checks, plus 12 wrong-transpose detections, Jacobi tolerance `1e-10`, inequality slack `2e-8`). General arbitrary-dimension theorems are proved in `main.tex`.

To rebuild the PDF from source with Tectonic:

```sh
out=$(mktemp -d)
tectonic --keep-logs -o "$out" main.tex
```
