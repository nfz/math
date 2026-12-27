# Scope and reproduction — P41: Local filters at the square in arithmetic tensor geometry

## Scope and hypotheses

- All proofs in `main.tex` are self-contained for the stated diagonal-selector, two-budget growth, and radius-bounded mixing models at the four-site square.
- Example 2.4 explains why the fixed-period positive-tolerance theorem retains a grid when magnitudes are unbounded.
- For growing periods, the integer exponent multiplier is positive; the two-budget theorem assumes both caps are at least twice the power. The rate statement pairs a lower bound at every fixed linear dyadic height with a matching construction at height at most the power.
- The stability theorem assumes linear dyadic height on each local coefficient and a quantitative post-truncation output error.

## Boundaries

- Infinite-cutoff lower and upper bounds at positive tolerance need not coincide (e.g., period-16 at 16 fractional places is bracketed between 10 and 13 bits), and feasibility at every smaller prescribed height is not established.
- The sufficient radius fraction is not claimed optimal, and no converse is proved for unrestricted dense maps.
- Unlike `P02` (which evaluates ordinary preflats on the square), this paper uses no strip, tree, or geometric-price arguments. No hardware timing, compression guarantee, formal verification, or priority claim is made.

## Independent checks

Run from this directory using Python 3.9+ (standard library only):

```sh
OMP_NUM_THREADS=1 CUDA_VISIBLE_DEVICES="" python3 -I -B -O checks/verify.py
```

Using exact integer and rational arithmetic, the checker verifies 8,645 divisibility thresholds, 42 cube/character-support cases, all finite table bounds, both sides of the entropy transition, 21,824 grouped product word pairs (12,580 with both errors active), 640 one-site entries, mode words through power 5, and 152 full tensor contractions through power 3. Negative controls verify failure when shortening group spacing (256/256 pairs), dropping non-selected fibers (148/152 outputs changed), or reusing the period-16 tag at period 48.

To rebuild the PDF from source with Tectonic:

```sh
out=$(mktemp -d)
tectonic --keep-logs -o "$out" main.tex
```
