# Scope and reproduction — P04: Minimax prediction for lattice quantizers with revealed dither (v1.1)

## Scope and hypotheses

- The model uses a Euclidean nearest-point lattice quantizer, revealed uniform subtractive dither, an independent displacement (whose law may depend on the chosen predictor and may have atoms or nonzero mean), a total second-moment budget, and squared Euclidean prediction loss without clipping.
- The manuscript proves the projection formula, exact saturation threshold, scalar and rectangular optima, fixed-lattice first variation and coupling representation, cubic rigidity, a uniform small-budget cubic-optimality interval at every fixed dimension, fourth-moment bounds for `D_4`, and a unique positive crossing `0.0781110412 < v* < 0.0781128461` between unit-area square and triangular lattices.
- Optimal predictors are unique a.e. in `L^2` (continuous periodic predictors share the same infimum; attainment can fail at zero budget). See `REVISION.md` for the v1.1 integrability condition in the rank identity.

## Boundaries

- No explicit largest common small-budget interval is established, and the globally optimal lattice at arbitrary intermediate budgets remains open.
- Saturation-limit arithmetic rates are studied separately in `P05`. No claims regarding compression ratios, hardware performance, or priority are made.

## Included mass tables

The three compact orbit-representative files under `checks/mass{72,144,1152}.gz` reconstruct the full `m × m` unsigned little-endian 64-bit integer arrays with the following uncompressed totals and SHA-256 digests:

| `m` | Total mass | Uncompressed array SHA-256 |
|---|---:|---|
| 72 | `99999999999964` | `cfa645320a471fada00c93524326bd5166714cd03b32324fa4151a2072d924d8` |
| 144 | `99999999999961` | `abe47b2c6b362beb577ea9feb008c21769a88ff675546514d27b6839c6715f56` |
| 1152 | `99999999999759` | `202586eeec454c97f649ec5e00e15c7b1e86e4e0a062978bed21a13913f01d3e` |

## Independent checks

Run from this directory using 64-bit CPython 3.9+ (standard library only; single-threaded full run takes ~45–60 s and ~1.3 GB peak RAM):

```sh
OMP_NUM_THREADS=1 CUDA_VISIBLE_DEVICES="" python3 -I -B -O checks/run_all.py
```

`checks/run_all.py` runs both `checks/verify.py` (exact convolutions, chamber partition, rational endpoint enclosures, `D_4` deficit, small-grid widths `1..10`, and negative controls) and `checks/boundary.py` (v1.1 step laws and 12 reciprocal strips). Continuum interpolation, concavity, and geometric theorems are proved in `main.tex`.

To rebuild the PDF from source with Tectonic:

```sh
out=$(mktemp -d)
tectonic --keep-logs -o "$out" main.tex
```
