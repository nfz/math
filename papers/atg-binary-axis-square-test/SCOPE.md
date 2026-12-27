# Scope and reproduction — P02: A binary axis in the square test for arithmetic tensor geometry

## Scope and hypotheses

- This paper develops the single binary-axis case of the square test in arithmetic tensor geometry (Eto, Hexagon 2612.04265v1, Definitions 3.1–3.2, Proposition 3.10, Problem 7.13, Remark 7.14, and Theorem A.11(c)) as a standalone theorem with a finite two-sided estimate.
- For any rational input with the required two-sided chain, a binary axis (`h = 2`) and any finite positive dimension on the second axis yield full value for every translation-invariant preflat. Identity reduction at a single prime suffices, covering the binary congruence problem.
- The proof allows independent unit directions and positive half-lengths, uses only the cited class-inclusion and translation-invariance laws, and assumes no rotation, homogeneity, or modularity of the functional.
- Common-label lower bounds are derived directly by selecting arithmetic progressions around a cycle and applying chord inequalities to finite concave sequences. Width grows at fixed heights before taking the height infimum; chain lengths grow last.

## Boundaries

- The binary assumption enters via `ker(H ⊗ H -> Sym^2 H)` having dimension `h(h-1)/2 = 1` when `h = 2`. No general conclusion for the square test with both axes of dimension `>= 3` follows from this proof.
- The argument uses translated copies, auxiliary wires, and arbitrarily large tensor powers; equality of asymptotic geometric values does not produce a four-site restriction of a single copy.
- No claim of formal proof-assistant verification of the full preflat derivation is made.

## Independent checks

Run from this directory using Python 3.9+ (standard library only):

```sh
OMP_NUM_THREADS=1 CUDA_VISIBLE_DEVICES="" python3 -I -B -O checks/verify.py
```

The checker counts 55,944 cyclic assignments and 49,664 copying assignments, tests 34,756 interior chord bounds, verifies all 40 intervals of length >= 2 in four five-term rational chains (vertical dimensions 1, 2, 3 and primes 2, 3, 5), and checks the seven operators in the worked example. Negative controls verify that deleting the closing term loses 24 progressions, dropping the level filter admits negative weights, reversing adjacent gates breaks 8 of 16 tested intertwining identities, and the swap example has a rank-one successor. General limit statements are proved analytically in `main.tex`.

To rebuild the PDF from source with Tectonic:

```sh
out=$(mktemp -d)
tectonic --keep-logs -o "$out" main.tex
```
