# Scope and reproduction — P43: Rank-constrained forests and communication reversals in arithmetic tensor geometry

## Scope and hypotheses

- This manuscript studies a single copy of a binary equality tensor on a fixed graph under entrywise modular and absolute errors, analyzing the real CP rank of the raw contraction at minimum price.
- Theorem 1.1 retains the CP-rank constraint; its upper bound assumes sufficient local height while its lower bound holds at every height. Proposition 2.1 requires a positive odd base representative (including empty arms).
- Theorem 4.1 derives precision lower bounds directly from divisibility after slack reduction (retaining the full factor in eq. (4.6)).
- Theorem 5.1 is conditional on fitting every partition at the two indicated group counts (using one extra bit in the amplitude bound uniformly across rank caps); Section 6 proves those fitting assumptions explicitly on a 22-site alternating line using one shared eleven-integer certificate covering both low and high budgets.

## Boundaries

- The results give no implementation throughput and no lower bound for ordinary approximation without the modular correction.
- Whether a different construction attains the same price below 3,460, or the optimum at general small local heights / growing alphabets, remains open.
- No formal proof-assistant verification or priority claim is made.

## Independent checks

Run from this directory using Python 3.9+ (standard library only; reads the eleven integers directly from `main.tex`):

```sh
OMP_NUM_THREADS=1 CUDA_VISIBLE_DEVICES="" python3 -I -B -O checks/verify.py
```

The checker validates the eleven integers parsed from `main.tex`, their product, per-site bounds, exact output grids, and all 10,240 nonzero corners across the three constructions, rejecting damaged multipliers, signs, or precision budgets. It also verifies 7 residue-reduction comparisons, exhaustive forest enumeration across 149 cardinality/rank constraints on five small line metrics, integer elimination on 192 flattenings of three 6-site tensors, and exact DP line costs across all 11 rank thresholds at 22 sites. General lower bounds rely on the proofs in `main.tex`.

To rebuild the PDF from source with Tectonic:

```sh
out=$(mktemp -d)
tectonic --keep-logs -o "$out" main.tex
```
