# Scope and reproduction — P38: The second-order cost of exact sampling with input preview

## Scope and hypotheses

- The base channel/table is finite and fixed. A single independent discrete random seed is drawn before any announcements; the product distribution is exact for every fixed input word, and announcement times are prescribed independently of the word and outputs.
- When the minimum (`a`) and maximum (`b`) self-information standard deviations among maximum-entropy rows satisfy `b > a`, full input preview halves the leading `sqrt(n)` second-order coefficient above `n * h`, whereas every deterministic schedule with `o(n)` maximum lookahead retains the sequential coefficient.
- Strictly lower-entropy rows are controlled by a fixed drift gap; the zero-variance endpoint (`a = 0`) uses a half-line comparison and boundary-crossing bound; the all-zero endpoint uses a direct exponential moment bound.

## Boundaries

- Equal positive endpoints (`a = b > 0`) yield a zero `sqrt(n)` coefficient without a general bounded-remainder claim.
- General linear-fraction lookahead (`Theta(n)`), adaptive announcement schedules, and growing families of base tables remain open.
- Companion first-order channel results appear separately in `P01`. No formal verification or priority claim is made.

## Independent checks

Run from this directory using Python 3.9+ (standard library only):

```sh
OMP_NUM_THREADS=1 CUDA_VISIBLE_DEVICES="" python3 -I -B -O checks/verify.py
```

The checker verifies 112 small tree thresholds, exhausts preview words and coin outcomes through 7 rounds for two positive variances, checks 50 reflection formulas, traverses all 24 length-4 schedules and 92 single-shift perturbations, recomputes Table 1 from exact integer counts, and verifies the 580 × 12 allowed-action matrix and rank-loss negative control. Asymptotic convergence is proved in `main.tex`.

To rebuild the PDF from source with Tectonic:

```sh
out=$(mktemp -d)
tectonic --keep-logs -o "$out" main.tex
```
