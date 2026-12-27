# Scope and reproduction — P40: Trees in arithmetic tensor geometry

## Scope and hypotheses

- The direct-sum index is present at every site. The number of sites and alphabet sizes are fixed before taking powers.
- Normalized minimal profiles require positive price on the receiver label.
- Graph operations and diagonal extraction in the lower bound work over the rationals. No assertion of one-copy optimality follows from an asymptotic rate. The distortion ratio theorem lets alphabet sizes vary in its supremum.
- External definitions and theorem inputs (ordinary spectrality, hypergraph splitting-off, integral orthogonal representation, and Gaussian maximum comparison—specifically Mulgund, Corollary 2.7, eq. (17)) are cited in the bibliography. The integer enclosure certifies the numerical values in the comparison assuming that theorem; it does not reprove the Gaussian extremal theorem.

## Boundaries

The following topics remain outside this paper:

- The full selector tradeoff for arbitrary tensors, exponentially growing bit budgets, and independent radices.
- Fixed-period positive-error filtrations, two-terminal second-order corrections, sharp grid thresholds, and coefficient caps.
- Compatibility of systems over all placements in a real tree, crossing cut families, energy and price estimates for residue lifts, and four-site local filtering/mixing (treated separately in `P41`).
- Physical communication rates, implementation speedups, and any claim of formal proof-assistant verification.

## Independent checks

Run from this directory using Python 3.9+ (standard library only):

```sh
OMP_NUM_THREADS=1 CUDA_VISIBLE_DEVICES="" python3 -I -B -O checks/verify.py
```

All checks use explicit exceptions and remain active under `-O`. The suite verifies:

- False congruence test for unsaturated parent generators in Example 2.2.
- All 66 difference cases and 264 intersection/union cases for five marks, plus a four-mark counterexample showing unconditional intersection produces an invalid receiver cut.
- Exhaustive verification over 945 nonempty subset/laminar-support pairs for four marks (shortest tour and prescribed adjacencies).
- Triangle local equations retaining a two-word diagonal among 144 solutions (dropping a local test leaks 30 nonsolutions).
- Direct word sums vs. multinomial counts through power 7 for the three-spoke example.
- Outward rational/integer-sqrt Gaussian width enclosures for 2, 3, 796, 797, and 1024 receivers, including a finite spoke witness above 100.

These finite tests exercise the constructions and numerical steps; the general theorems rely on the proofs in `main.tex`.

To rebuild the PDF from source with Tectonic:

```sh
out=$(mktemp -d)
tectonic --keep-logs -o "$out" main.tex
```
