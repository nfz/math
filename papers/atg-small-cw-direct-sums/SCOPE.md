# Scope and reproduction — P52b: Diagonal restrictions of direct sums of the small Coppersmith-Winograd tensor

## Scope and hypotheses

- The source tensor is the fixed small Coppersmith–Winograd tensor `U_d` of eq. (1.1). Each summand is transformed by three independent (possibly singular) linear maps and summed in a common target space to equal `D_m` exactly—equivalently, a restriction of a direct sum `U_d^{⊕ r}` to `D_m`.
- Coefficients of `U_d` and the attaining maps are `0` or `1`; the proof holds over every field, including characteristics 2 and 3.
- The main theorem gives the exact minimum `r` for `m = d >= 2` and for every `m >= 1` when `d >= 4` (giving exact subrank `3r` for `r`-fold direct sums when `d >= 4`), together with equality structure and the complex spectral comparison in Section 5.

## Boundaries

- General rectangular direct sums for `d = 2, 3` remain open here (single-copy subrank and `m = d` are resolved).
- The paper makes no claims about tensor powers, border subrank, approximate or modular conversion, or restrictions where the three factor maps must coincide.
- No priority claim or formal proof-assistant verification is made.

## Independent checks

Run from this directory using Python 3.9+ (standard library only):

```sh
OMP_NUM_THREADS=1 CUDA_VISIBLE_DEVICES="" python3 -I -B -O checks/verify.py
```

The checker directly expands integer tensors across 268 source/target sizes (including `d = 1024`), rejects two damaged constructions (missing summand and coordinate-swapped mass-preserving corruption), exhausts 304,992 triples of binary subspaces in dimensions 1–4 (45,762 feasible, 120 attaining equality), checks invertible basis changes over `F_2` in dimensions 2–3, and verifies 4,320 covectors over `F_2, F_3, F_5` plus 15,666 spectral integer inequalities. All-field theorems are proved in `main.tex`.

To rebuild the PDF from source with Tectonic:

```sh
out=$(mktemp -d)
tectonic --keep-logs -o "$out" main.tex
```
