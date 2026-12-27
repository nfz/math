# Scope and reproduction — X01: Common storage for mutually exclusive paths of linear requests (v1.1)

## Scope and hypotheses

- An initial common cache is freely prepared from the entire source before one of several mutually exclusive request paths is disclosed. Private budgets are path-specific, retained state mediates reuse across rounds, input-dependent metadata consumes capacity, and local computation/within-round scratch space are free.
- Optimal storage is measured per copy over arbitrary positive block lengths at rational rates, requiring simultaneous success on all hypothetical paths for the same source realization. For rational budgets the optimal exponent is attained on multiples of a suitable block length; integral single-copy storage can exceed the normalized optimum.
- See `REVISION.md` for the v1.1 clarification requiring the entire initial state of the single-path theorem to equal the specified observation up to an invertible linear change of basis, while keeping the general cache model unrestricted.

## Boundaries

- No general finite-length zero-error claim is made for arbitrary irrational rates (an explicit complementary irrational-rate example illustrates the distinction).
- Only the Gaussian width test for coordinate requests is evaluated. No general tensor spectral functional, full scenario-tree theorem, random-path law, or hardware/systems benchmark is asserted.
- Storage ratios (such as a factor of 100 at 200 paths) compare abstract information-theoretic storage requirements, not physical bandwidth or latency. No priority claim is made.

## Independent checks

Run from this directory using Python 3.9+ (standard library only):

```sh
OMP_NUM_THREADS=1 CUDA_VISIBLE_DEVICES="" python3 -I -B -O checks/run_all.py
```

`checks/run_all.py` runs both `checks/verify.py` and `checks/boundary.py` (v1.1 controls):

1. Enumerates all 15 partitions of 4 inputs and tests all 170,820 unordered pairs of feasible two-round binary protocols against the prefix-cut lower bound.
2. Computes exact rational upper envelopes for pairwise caches over all 35 triples of distinct binary planes (7 strictly improve on unadjusted pair sums).
3. Row-reduces equal-rank constructions over `F_2` and `F_3` across all 498 nonempty request subsets (sizes 3–8 per field) and verifies that all 12 corrupted families lose full joint rank.
4. Exhausts all 84 triples of binary planes with repetition (56 attain 8 successes, 28 attain 4), plus v1.1 exact 3-bit vs. enlarged 2-bit and `F_5` linear/cubic controls.

General entropy and Gaussian-integration theorems are proved analytically in `main.tex`.

To rebuild the PDF from source with Tectonic:

```sh
out=$(mktemp -d)
tectonic --keep-logs -o "$out" main.tex
```
