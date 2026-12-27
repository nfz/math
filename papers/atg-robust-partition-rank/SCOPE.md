# Scope and reproduction — P03: Robust partition rank of the diagonal tensor and the cost of a common label (v1.1)

## Scope and hypotheses

- The object is a single common diagonal in fixed bases. The divisible (modular) error and global Frobenius error may overlap; the grid and entry cap constrain the final sum.
- Lower bounds allow arbitrary integer denominators and moduli; matching constructions use dyadic choices. Order estimates are uniform in the budgets at fixed arity and fixed upper tolerance strictly below one (a missing budget is infinite; exact congruence uses its own convention).
- Cost uses the maximum over branches with unpriced local linear maps, and rate calculations assume a fixed network. Exact restrictions use Vrana–Christandl (Theorem 3); metric subtour identification uses Goemans–Bertsimas's parsimonious property.
- See `REVISION.md` for the v1.1 refinement defining optimal cost via an infimum, proving attainment on fixed finite networks, and exhibiting a three-terminal metric where the infimum is unattained for odd label lengths.

## Boundaries

- Sharp constants in arbitrary arity, a fixed-cap theorem for ordinary higher-order tensor rank, and products of distinct shared labels remain outside this paper.
- Matrix-rank reductions measure algebraic dimension; log-dimension, stream width, and physical throughput are distinct quantities.
- No priority claim or formal proof-assistant verification is implied.

## Independent checks

Run from this directory using Python 3.9+ (standard library only):

```sh
OMP_NUM_THREADS=1 CUDA_VISIBLE_DEVICES="" python3 -I -B -O checks/run_all.py
```

`checks/run_all.py` executes both `checks/verify.py` (original checks) and `checks/boundary.py` (v1.1 infimum/attainment boundary checks):

- All 120 maximal minors in a degree-2 lattice (denominator and modulus 6) giving index 46,656; integer elimination comparing two flags and direct monomial counts for degrees 2–8; a four-point phase-average negative control.
- Exact rational ranks of five Walsh products (up to 288 × 288 of rank 207) plus isolating-subspace and rounding negative controls.
- Exact integer/rational formula checks for the three large parameter sets without materializing large matrices.
- Exhaustive edge-assignment verification of the two-copy triangle restriction and rational inequality checks for the grid threshold.
- Finite checks for `n = 1..5` and six-relay stars verifying the v1.1 odd-`n` attainment boundary.

These finite tests supplement—and do not replace—the asymptotic and filtration proofs in `main.tex`.

To rebuild the PDF from source with Tectonic:

```sh
out=$(mktemp -d)
tectonic --keep-logs -o "$out" main.tex
```
