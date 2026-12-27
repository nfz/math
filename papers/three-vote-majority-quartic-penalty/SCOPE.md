# Scope and reproduction — P31: The exact range of three-vote majority under a quartic penalty

## Scope and hypotheses

- Inputs are independent uniform signs; functions are real, measurable, and bounded by 1 in absolute value. The dimension-free optimization allows unused coordinates and extends to the countable product with almost-sure equality classification (attainment in fixed finite dimension requires enough available votes).
- Proves the first two supporting inequalities for first-level Fourier coefficients, all equality cases, the exact optimum for every real penalty `<= 64/121`, the exact optimality interval `[4/13, 64/121]` for three-vote majority (including `21/32` at penalty `1/2`), sharp first-order stability constants on this range, and an explicit small-loss estimate at the upper endpoint.

## Boundaries

- General optimizers for penalties strictly above `64/121` (beyond strict improvement of five-vote over three-vote majority) remain outside this paper.
- The proof is computer-assisted via rational polynomial certificates in `checks/witnesses.json.gz` (SHA-256 `52209aae94b8818ccc941278036995a13f1ac61308d8dcefaf484ec36c92b0e1`). No formal proof-assistant verification or priority determination is claimed.

## Independent checks

Keep `checks/verify.py` and `checks/witnesses.json.gz` together and run from this directory using Python 3.9+ (standard library only):

```sh
OMP_NUM_THREADS=1 CUDA_VISIBLE_DEVICES="" python3 -I -B -O checks/verify.py
```

Using exact integer and rational arithmetic, the verifier checks all 38 endpoint records, 33,823 partition inequalities, 5,041 terminal positivity intervals/rays (least scaled slack floor `42,565,173` at scale `10^12`), the degree-8 auxiliary estimate (30 intervals/rays), majority coefficients, and moment recursions, while rejecting 6 deliberate corruptions (deleted endpoint, perturbed tangent, shifted constants, negative correction, damaged trigonometric majorant). Countable extension, reduction to conditional probabilities, equality characterization, and stability limits are proved in `main.tex`.

To rebuild the PDF from source with Tectonic:

```sh
out=$(mktemp -d)
tectonic --keep-logs -o "$out" main.tex
```
