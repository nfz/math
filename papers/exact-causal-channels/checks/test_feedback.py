"""Exhaustive feedback tests for W0. All leaf masses use denominator 4**n."""

from fractions import Fraction
from itertools import product
from pathlib import Path
from runpy import run_path


def check(actual, expected, label):
    if actual != expected:
        raise ArithmeticError(f"{label}: got {actual}, expected {expected}")


def walk(n):
    """Enumerate biased words. The minimum prefix product gives 2**(n-M_n)."""
    for word in product((1, 3), repeat=n):
        weight = 1
        minimum = 2**n
        for k, factor in enumerate(word, 1):
            weight *= factor
            minimum = min(minimum, weight * 2**(n-k))
        yield minimum, weight


def exhaustive(n, reference):
    # Each internal vertex, in breadth-first order, chooses one channel row.
    rows = ((1, 3), (2, 2))
    cuts = {2**(n-k) * 3**j for k in range(n+1) for j in range(k+1)}
    tails = dict.fromkeys(cuts, 0)
    remainders = [0] * (n+2)
    fixed_count = 0
    fixed = [set() for _ in range(n+1)]
    for count, policy in enumerate(product(rows, repeat=2**n-1), 1):
        masses = [1]
        offset = 0
        is_fixed = True
        for depth in range(n):
            choices = policy[offset:offset + 2**depth]
            is_fixed &= len(set(choices)) == 1
            masses = [m * a for m, row in zip(masses, choices) for a in row]
            offset += 2**depth
        check(sum(masses), 4**n, (n, count, "total mass"))
        check(set(masses) <= cuts, True, (n, count, "breakpoints"))
        # I >= t iff the numerator is at most 4**n * 2**(-t).
        for cut in cuts:
            tails[cut] = max(tails[cut], sum(m for m in masses if m <= cut))
        if is_fixed:
            fixed_count += 1
            if n == 3:
                biased = sum(policy[2**d-1] == rows[0] for d in range(n))
                fixed[biased].add(sum(m for m in masses if m <= 4))
        for b in range(n+2):
            # Scale by 2**b before taking remainders, even when b > n.
            r = sum((m << b) % 2**n for m in masses)
            remainders[b] = max(remainders[b], r)

    check(count, (2, 8, 128, 32768)[n-1], (n, "test count"))
    check(fixed_count, 2**n, (n, "fixed count"))
    paths = list(walk(n))
    check(sum(w for _, w in paths), 4**n, (n, "walk mass"))
    for cut in cuts | {0}:
        check(tails.get(cut, 0), sum(w for m, w in paths if m <= cut), (n, cut))
    if n == 3:
        check(fixed, [{0}, {16}, {4}, {10}], "fixed inputs, n=3, t=4, units of 1/64")
        check(tails[4], 19, "adaptive inputs, n=3, t=4, units of 1/64")
    partial = Fraction(0)
    for b, r in enumerate(remainders):
        partial += Fraction(r, 4**n << b)
        for name in ("stopped_sum", "packed_sum", "capacities"):
            check(reference[name](n, b+1), partial, (name, n, b+1))
    print(f"n={n}: {count} tests, {len(cuts)} breakpoints, sum R={partial}")


def one_use():
    # Two rows on the same 65 symbols, in units of 1/128.
    rows = ([8]*16 + [0]*49, [64] + [1]*64)
    profiles = []
    for row in rows:
        check((len(row), sum(row)), (65, 128), "row")
        profile = [sum(m for m in row if m * 2**t <= 128) for t in range(1, 8)]
        check(Fraction(sum(profile), 128), 4, "row entropy")
        profiles.append(profile)
    check(Fraction(sum(map(max, *profiles)), 128), Fraction(11, 2), "D1")


if __name__ == "__main__":
    reference = run_path(str(Path(__file__).with_name("verify.py")))
    reference.update(run_path(str(Path(__file__).with_name("crosscheck.py"))))
    for n in range(1, 5):
        exhaustive(n, reference)
    one_use()
    print("PASS: fixed 16/64, adaptive 19/64 at n=3, t=4. One-use example D1=11/2.")
