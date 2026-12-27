# Scope and reproduction — P08: Unbiased joint estimation under an entropy budget

## Scope and hypotheses

- The paper determines the variance exponent of unbiased joint estimation under a per-realization maximum of weighted projection entropies over arbitrary finite separating projections.
- The statistical theorems depend only on the entropy definition. In Proposition 6.1, the geometric interpretation on a line with a full reader additionally assumes the stated spectral and readable-block hypotheses.
- Retained results include pointwise addition, optimization over marginal laws with type-dependent budgets, recovery by binary observations, both critical budgets, equality for `>= 2` copies of the second input, and strict opposite-sign separation at total budget `2.70` (using direct relative-entropy lower bounds on conditional laws).

## Boundaries

- At the split `(1.16, 1.54)`, both separate risks grow exponentially; for a general positive split summing to `2.70`, only one factor is guaranteed to grow.
- The joint estimator may use the full word pair and preserves mass on each joint type without requiring preservation of all projected marginals on every draw.
- At an interior threshold where the exponent equals zero, variance boundedness remains open.
- No claims are made regarding modular high-multiple variants, bent rays, hardware/optical performance, formal verification, or historical priority.

## Independent checks

Run from this directory using Python 3.9+ (standard library only; reads `checks/cover.tsv`):

```sh
OMP_NUM_THREADS=1 CUDA_VISIBLE_DEVICES="" python3 -I -B -O checks/verify.py
```

The checker enumerates all 120 draws of Example 2.3, verifies both analytic lower witnesses via outward interval arithmetic, and checks the 32, 33, and 5 adjacent closed intervals from `checks/cover.tsv` (exact rational posterior identity at the special endpoint and outward rounding elsewhere). Negative controls verify rejection of an empty cover, missing first interval, uninformative test marginals, and a corrupted equality witness. Analytic reductions and asymptotics are proved in `main.tex`.

To rebuild the PDF from source with Tectonic:

```sh
out=$(mktemp -d)
tectonic --keep-logs -o "$out" main.tex
```
