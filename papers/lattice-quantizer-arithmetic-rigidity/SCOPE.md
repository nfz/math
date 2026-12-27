# Scope and reproduction — P05: Arithmetic rigidity at saturation in lattice quantizer prediction

## Scope and hypotheses

- The model considers a Euclidean nearest-point lattice quantizer with revealed uniform subtractive dither, an independent displacement under a total second-moment budget, and squared Euclidean prediction loss (companion to `P04`).
- The minimax optimum is attained in Haar `L^2`; continuous periodic predictors share the same infimum (with nonattainment possible already at zero budget).
- Main analytic results (Sections 2–8) prove: the spectral quadratic coefficient at saturation is positive if and only if the lattice admits an orthogonal basis; universal planar bounds and finite-order constants; the Lebesgue almost-everywhere planar constant `pi`; the badly approximable wall constant `5*pi/4`; and a dense `G_delta` (residual) set of nonconvergent planar shapes. Section 9 provides six certified two-sided enclosures.

## Boundaries

- All limiting statements hold for a fixed lattice shape; bounds do not supply convergence rates uniform in shape.
- Planar arithmetic statements require a lattice without an orthogonal basis; `5*pi/4` requires a wall parallel to a primitive lattice vector with a badly approximable length ratio (the triangular lattice illustrates why rational direction alone does not suffice).
- No complete classification of all infinite-order shapes or maximality of the cluster interval is claimed. No formal proof-assistant verification of the analytic limits or priority claim is made.

## Independent checks

Run from this directory using Python 3.9+ (standard library only; reads `main.tex`):

```sh
OMP_NUM_THREADS=1 CUDA_VISIBLE_DEVICES="" python3 -I -B -O checks/verify.py
```

The checker enumerates 109 rational shapes of order <= 10 and all 624 nonzero integer frequencies in the coordinate square of radius 12 for each shape, checking wall geometry, visibility, 80 squared-kernel moment identities, and all six table enclosures from scratch via outward integer bounds. Negative controls reject deleting normal frequencies or replacing step 3 by 1. Analytic limits and category theorems are proved in `main.tex`.

To rebuild the PDF from source with Tectonic:

```sh
out=$(mktemp -d)
tectonic --keep-logs -o "$out" main.tex
```
