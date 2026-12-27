# Scope and reproduction — P28: Exact local certificates for the square-lattice Heisenberg antiferromagnet (v1.1)

## Scope and hypotheses

- Establishes a rigorous operator lower bound on the per-site ground-state energy of the spin-1/2 nearest-neighbor square-lattice Heisenberg antiferromagnet (exchange 1, bond term `(1/4) sigma_i · sigma_j`) on square tori of side `>= 11` and in the thermodynamic limit (via a boundary-norm estimate).
- The retained rational bound from the included 61-site / 20-Gram-block certificate is `-2999028647361 / 4398046511104` (corrected with the first identity row to `-105518939833603130582970813 / 154742504910672534362390528`, a gain of `~1.38e-12`).
- See `REVISION.md` for the v1.1 refinement distinguishing the side-6 edge partition from an injective embedding of a 25-site operator and counting centers, bonds, and distinct sites separately.

## Included certificate digests

The included 61-site certificate files under `checks/certs/R4_d61_d2_8_3x3all_d13c.*` are pinned by SHA-256 inside `checks/verify.py`:

| File | Bytes | SHA-256 |
|---|---:|---|
| `R4_d61_d2_8_3x3all_d13c.json` | 392,313 | `7a85bea4c5e45cde74ce1ac591cbf05fab997a80fc89c544944a2dd9f0d7f1f5` |
| `R4_d61_d2_8_3x3all_d13c.gram.bin` | 837,152 | `0b15e6e7cd058092fdf6d58825550d703a81188ea31d168ef83ee7e514ee0a28` |
| `R4_d61_d2_8_3x3all_d13c.chol.bin` | 837,160 | `e95cf4479aa411b85f2b30d3b1b751948b0fbe6d9e610729965f27ee639c8543` |

## Boundaries and optional 25-site vector

- No claim is made that this rational bound improves on the sharpest existing numerical/SDP literature lower bounds or matches the exact ground-state energy; it is a standalone, independently verifiable exact certificate.
- The separate nine-star cluster example references an optional 16,343,800-byte integer vector (`2,042,975` little-endian `int64` entries on weight-16 masks of 25 bits, SHA-256 `eed5b6564d9dacb6970fef3e39cf0fb5800d65920c43a5b180acb569ea3ac2cc`), omitted from this distribution due to size; if supplied, `checks/witness.py "$VECTOR"` verifies it independently (~256 MiB RAM). The 61-site diamond theorem and its verification do not depend on that file.
- No formal proof-assistant verification is claimed for the Pauli contractions or limiting argument.

## Independent checks

Run from this directory using Python 3.9+ (standard library only):

```sh
OMP_NUM_THREADS=1 CUDA_VISIBLE_DEVICES="" python3 -I -B -O checks/run_all.py
```

`checks/run_all.py` runs `checks/verify.py` (all 20 Gram-block positivity tests, exact Pauli identity via ordered primitive pairs under lattice symmetries, four post-decode negative controls, and small-cluster star/bond checks) plus `checks/boundary.py` (v1.1 side-6 partition vs. 25-site injective-embedding checks).

To rebuild the PDF from source with Tectonic:

```sh
out=$(mktemp -d)
tectonic --keep-logs -o "$out" main.tex
```
