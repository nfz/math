# Scope and reproduction — P09: Heights and position-dependent prices of integral tensor lifts

## Scope and hypotheses

- The paper takes the rational three-site cut formula as its definition of price (citing its connection to tensor asymptotic-spectrum edge functionals in the introduction); no general spectral uniqueness or scalar extension theorem is assumed in the proofs.
- The main theorem bounds the worst height over all finite index sets at fixed effective endpoint ranks (`M^3 * sqrt(ab(a+b))` optimal order), using every residue matrix as a slice. Equality at an interior position forces the prescribed polygon for universal examples (not necessarily for arbitrary residue data).
- The multi-leaf extension imposes minimum flattening ranks simultaneously without identifying an optimum at arbitrary site configurations.
- Dictionary upper bounds are existence proofs (no explicit decoder is supplied); nonconvexity holds under the stated common-width charge, primitivity, projective distinctness, and radix multipliers.

## Boundaries

- The unrestricted channel question remains open. At modulus 16 with both ranks 128, the bounds leave five fixed digits undecided, and no global minimum-size classification for all moduli is claimed.
- No formal verification of the analytic volume and lifting theorems or priority claim is made.

## Independent checks

Run from this directory using Python 3.9+ (standard library only; reads `checks/data/*.json`):

```sh
OMP_NUM_THREADS=1 CUDA_VISIBLE_DEVICES="" python3 -I -B -O checks/verify.py
```

The checker independently reconstructs and validates all tables and witnesses in `checks/data/{profile_height,bend,digit}.json` using exact integer/rational arithmetic (tolerance `< 1e-14` only for illustrative decimal displays):

| Checker | Finite verification scope | Rejected mutations |
|---|---|---:|
| `verify_profile_height.py` | 64 rectangles, 15 stars, 20,532 signings, 606 witnesses, 197,274 subspace cuts on 177 profiles | 48 |
| `verify_bend.py` | 64 interval classes, two finite-field traversals, two scalar tables, five rational bounds, exact cover volumes | 48 |
| `verify_digit.py` | 4,093 moduli, 41 parameter rows, 24 witnesses, 33 powers, 352 + 3,456 primitive and 125,536 mixed assignments | 54 |

General volume and lifting proofs reside in `main.tex`.

To rebuild the PDF from source with Tectonic:

```sh
out=$(mktemp -d)
tectonic --keep-logs -o "$out" main.tex
```
