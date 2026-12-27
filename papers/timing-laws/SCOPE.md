# Timing-Laws v1.0 · Scope and reproduction

## Model and scope

Each output has a deterministic decision time and a later or concurrent output time. At the decision time the controller knows only outputs strictly earlier than that time, the previous decisions and independent private randomness. A fresh draw at output time follows the chosen conditional kernel. The finite action list consists of bounded centered vector laws. The path limit is for a fixed list and dimension. Singular covariance matrices are permitted. Reconstructing a Gaussian innovation on a kernel requires independent noise.

- **Sections 1–5.** A weak limit of schedules yields a family of attainable laws. Path probes can recover the schedule. Terminal probes only recover the joint distribution of two availability counts. This identification assumes access to a family of optimized tests.
- **Section 6.** The largest directed terminal distance optimizes over finite dimensions and lists with trace at most one. The result for bounded dimension and action count uses separate budgets. The lost-observation fraction alone does not determine the nonzero distance.
- **Sections 7–8.** Finite terminal comparisons, total variation and relative entropy use exact finite observations. Bounds with a fixed number of outcomes and bounds with a fixed number of actions have different optimization domains.
- **Sections 9–15.** The sampling result fixes a probability table and uses bits. Recovering the schedule uses position-specific interventions and, for the limit, a fixed suffix. Strict price ordering requires comparable schedules and distinct variance endpoints. A positive lower variance is required for the improved finite-window rate. At standard deviation endpoints 1 and 2 the certified half-window interval is (0.4194, 0.4821). No general closed-form sliding price or adaptive timing theorem is claimed.

## Included sources and checks

The reading copy [distance.tex](distance.tex) uses the matching and resource arguments of Section 6 with its own setup and numbering. [quantile.tex](quantile.tex) supplies the common-quantile lemma and proof from Kevin Cui, P38 v2.0, Lemma 3.2, CC BY 4.0. Both optional sources compile separately. The finite-horizon rate uses this lemma. The limit does not depend on that estimate.

The suite checks finite decision trees, interventions, terminal classification, permutations, stopping regions, grouped matching, reserve covariances, dimension bounds, the half-window interval and the reversal. It includes controls for a reversed grid refinement, an atom at a grid knot and crossing zero without hitting it. The interval calculations round outwards. Midpoint sums and normal approximations in diagnostics.py are numerical diagnostics.

The extraction check compares the matching note to the current main source. The quantile check verifies the digest of the lemma and proof. To compare the exact source too, use `python3 -I -B checks/check_quantile.py ../exact-sampling-input-preview/main.tex` with the P38 v2.0 source alongside this directory.

## Reproduce

From this directory, use Python 3.9 or later with its standard library.

```sh
shasum -a 256 -c SHA256SUMS
python3 -I -B checks/run_all.py
```

The [reference transcript](verification.txt) records 14 checks. The proofs are in the manuscript. Finite calculations can reveal errors in specific instances. They cannot certify the limit theorems.

To build the paper with Tectonic, run `python3 -I -B build.py ../Timing-Laws-rebuilt`. Add `--offline` if the required TeX resources are cached. The destination must be a new directory outside this source tree. The script uses deterministic mode with `SOURCE_DATE_EPOCH=1798416000` and reports whether the new PDF matches the distributed file byte for byte. Different TeX bundles or fonts may change the bytes.

AI tools assisted with research, drafting, software and internal review. This edition has not undergone external peer review or formal proof verification. The literature comparisons do not establish priority.
