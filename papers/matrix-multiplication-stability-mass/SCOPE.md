# Scope and reproduction — P33: Stability and coefficient mass in matrix multiplication

## Scope and hypotheses

- Establishes joint lower bounds coupling absolute coefficient mass and Frobenius growth for exact and approximate real/complex bilinear matrix multiplication decompositions (companion to `P32`), showing that reducing coefficient mass forces Frobenius growth.
- Lower bounds apply both to exact ordinary bilinear decompositions and to the specified clipped fractional relaxation; error integrals are stated for ordinary counts.
- Both endpoint constants are attained in the fractional model in distinct dimension regimes (low-mass construction using freely chosen large dimensions; low-growth construction using square dimension with charged mass `n^{9/4}`).

## Boundaries

- Integer attainment, intermediate-point optimality, the matrix multiplication exponent `omega`, and machine performance remain outside this paper.
- Illustrative throughput and perturbation examples assume stipulated traffic/uncorrelated centered errors; neither assumption enters the finite inequalities. No priority or formal-verification claim is made.

## Independent checks

Run from this directory using Python 3.9+ (standard library only):

```sh
OMP_NUM_THREADS=1 CUDA_VISIBLE_DEVICES="" python3 -I -B -O checks/verify.py
```

Using exact integer square roots and rational arithmetic, the checker verifies all positive cap breakpoints across 3,375 binary triples and 320 signed rectangular samples (extended to all positive scales by concavity), checks signed-rectangle rearrangements, encloses large roots via rational logarithm bounds, and certifies each error-table row. Negative controls tighten the cubic inequality, flip the compensating column sign, reverse clipping order, and raise stated floors. Asymptotic and universal-quantifier theorems are proved in `main.tex`.

To rebuild the PDF from source with Tectonic:

```sh
out=$(mktemp -d)
tectonic --keep-logs -o "$out" main.tex
```
