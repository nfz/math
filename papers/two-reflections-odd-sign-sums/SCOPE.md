# Scope and reproduction — P36: Two reflections and odd sign sums

## Scope and hypotheses

- The main comparison applies to sums `X = sum Y_j` of jointly independent, individually symmetric random variables with `|Y_j| <= 1` and positive odd integer total variance `s = n` (plus signed cosine initial data at arbitrary positive real variance).
- Derived results include the modulated resolvent, all absolute power moments and logarithmic moment, gamma bounds, fourth-power upper corrections, optimal linear constants in the squared maximal weight, exact odd-majority thresholds, and successive optimal quadratic/quartic corrections to first-level Fourier mass for measurable `f : {-1,1}^d -> [-1,1]`.
- Lemma 2.2 establishes strict inequality and characterizes equality even at the frequency endpoints `|y| = pi/2` at positive time. Proposition 3.4 exhibits a strict reversal at every frequency `|y| > pi/2` for each odd integer variance `n`, and Corollary 8.2 shows that the dimension-free supremum falls strictly below the continuous cap curve away from odd integer parameters.

## Boundaries

- The exact supremum and quantitative gap at non-odd-integer cap values remain open.
- Explicit counterexamples show the walk comparison fails at even variance (`s = 2`), when a summand exceeds unit cap, or when independence holds only for triples.
- No priority claim or formal verification is asserted.

## Independent checks

Run from this directory using Python 3.9+ (standard library only):

```sh
OMP_NUM_THREADS=1 CUDA_VISIBLE_DEVICES="" python3 -I -B -O checks/verify.py
```

The checker tests 401 odd-variance configurations (including 16 unit-walk representations) across denominators `2..5`, verifying 2,310 strict interior comparisons, 146 exact endpoint comparisons (using exact `sqrt(2)` / `sqrt(3)` arithmetic), 1,712 finite strict moment comparisons across orders `-3, -1, 1, 3, 4, 6`, and 598 infinite negative moments. Negative controls enforce reversals for even variance, cap > 1, triple-only independence, out-of-range frequency, and altered variance. It also exhausts all 65,536 Boolean functions on `{-1,1}^4` and checks odd-majority thresholds for 1, 3, 5, and 7 votes. General statements for arbitrary laws and dimensions are proved analytically in `main.tex`.

To rebuild the PDF from source with Tectonic:

```sh
out=$(mktemp -d)
tectonic --keep-logs -o "$out" main.tex
```
