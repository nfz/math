# Regularity v1.0 · Scope and reproduction

## Model and scope

A fixed joint timing law has a uniform output marginal. Private randomization is independent of Gaussian innovations. The results concern the closure of the finite grid experiments. A singular limit can arise even though each finite experiment has a smooth density.

- **Sections 1–5.** For fixed positive lower and strictly larger upper volatility, write r_j for the fraction of outputs in the last 2⁻ʲ units whose decisions also fall in that interval, excluding its left endpoint. Summability characterizes bounded densities for the entire family. Square summability characterizes absolute continuity for every member. Divergence gives existence of an exceptional policy.
- **Sections 6–10.** The matrix result uses a nonsingleton compact convex set with uniform positive lower and upper spectral bounds in fixed dimension. No common eigenbasis is required. The dimension and entropy assertions concern the stated resolutions and terminal laws. Estimates with an additive constant do not give relative accuracy at a vanishing cost.
- **Sections 11–13.** To pass from vanishing block energy to uniform convergence to fair bits, the skipped prefix must tend to infinity and r_j must tend to zero. See the examples after Theorem 11.1. The five-bit minimum holds for the specified policy and uniform order estimates. Other singular laws and other controllers may have different thresholds.

## What the checks cover

The five inherited programs check small timing laws and matrix bridges, a discrete walk, the fixed policy, a finite digit test and interval enclosures for adjacent pairs. The suite includes 40,320 eight-cell schedules, negative controls and a finite comparison with a quarter-delay family. The additional [boundary test](checks/boundary.py) checks arithmetic in the sparse-band and fixed-prefix examples and the four residue classes of pair starts. The files reserve.py and certificate.py supply local arithmetic routines. The main argument is analytic.

The qualitative existence of singular transition probabilities predates this work. The historical comparison for Fabes–Kenig and Kaufman–Wu relies on abstracts and later accounts, without a direct check of both original proofs.

## Reproduce

From this directory, use Python 3.9 or later with its standard library.

```sh
shasum -a 256 -c SHA256SUMS
python3 -I -B checks/run_all.py
```

The [reference transcript](verification.txt) records 6 checks. The proofs are in the manuscript. Finite calculations can reveal errors in specific instances. They cannot certify the limit theorems.

To build the paper with Tectonic, run `python3 -I -B build.py ../Regularity-rebuilt`. Add `--offline` if the required TeX resources are cached. The destination must be a new directory outside this source tree. The script uses deterministic mode with `SOURCE_DATE_EPOCH=1798416000` and reports whether the new PDF matches the distributed file byte for byte. Different TeX bundles or fonts may change the bytes.

AI tools assisted with research, drafting, software and internal review. This edition has not undergone external peer review or formal proof verification. The literature comparisons do not establish priority.
