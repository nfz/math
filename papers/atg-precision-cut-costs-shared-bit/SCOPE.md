# Scope and reproduction — P42: Precision and cut costs for one shared bit

## Scope and hypotheses

- For a single binary diagonal tensor, this paper establishes precision and cut-cost bounds for every number of product blocks: exact output precision thresholds for 2, 3, and 4 blocks, and leading-order terms for any fixed larger block count.
- Geometric formulas assume distinct planar sites, unrestricted local maps, and a single network without relay sites; the rectangle corollary exhibits an interval of aspect ratios where the cut-cost and single-cut optima disagree.
- Joint local-height and output-precision bounds are proved for a unit equilateral triangle at modulus exponents `2..8` under entrywise error, with a separate relative Frobenius argument at exponent 8 (`1%` relative error).

## Boundaries

- Exact least precision for larger finite block counts (`>= 5`) remains undetermined.
- Local lower bounds in Section 7 depend on the accompanying finite exact enumeration.
- No claims regarding machine memory, correction storage, communication time, tensor powers, sums of networks, formal verification, or priority follow from these single-copy results.

## Independent checks

Run from this directory using Python 3.9+ (standard library only):

```sh
OMP_NUM_THREADS=1 CUDA_VISIBLE_DEVICES="" python3 -I -B -O checks/verify.py
```

The checker verifies all enumeration counts across exponents `2..8` (confirming zero surviving height candidates), cross-checks interval search against 14,661 direct lists, exhausts 184 signed first-diagonal and 55 four-entry candidates in the relative Frobenius case, checks 937 diagonal numerators, reconstructs 168 triangle-witness entries, and performs integer elimination on 62,446 cuts of 1,154 set partitions (`2..7` sites). Two mandatory negative controls confirm detection of rank-one cut destruction and residual-bound violation. Supplemental projection integrals/forest lengths use tolerance `1e-12`. General theorems are proved in `main.tex`.

To rebuild the PDF from source with Tectonic:

```sh
out=$(mktemp -d)
tectonic --keep-logs -o "$out" main.tex
```
