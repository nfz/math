"""Finite checks for the three-terminal relay example with cost infimum 3n.

One branch, modulus 2, integer grid, entry cap 1 and zero norm error.
Each singleton flattening has one nonzero entry per row in distinct
columns. Its rank requires incident wire dimensions of product at least 2**n.
"""

from fractions import Fraction
from itertools import combinations, product

TERMINALS = ("A", "B", "C")
RELAYS = (1, 2, 3, 7, 31, 1000)


def check(condition, message):
    if not condition:
        raise ValueError(message)


def distance(x, y):
    if x == y:
        return 0
    if (x in TERMINALS) == (y in TERMINALS):
        return 2
    j = y if x in TERMINALS else x
    return 1 + Fraction(1, j)


def check_metric():
    points = TERMINALS + RELAYS
    for x, y, z in product(points, repeat=3):
        check(distance(x, z) <= distance(x, y) + distance(y, z), "triangle")
    for x, y in combinations(points, 2):
        # Singleton cuts charge a wire once per terminal endpoint.
        charged = int(x in TERMINALS) + int(y in TERMINALS)
        slack = distance(x, y) - charged
        check(slack == 0 if charged == 2 else slack > 0, "wire price slack")


def check_direct(n):
    d = 2**n
    tight = set()
    # At equality all three products are d, bounding each dimension by d.
    for a, b, c in product(range(1, d + 1), repeat=3):
        cuts = (a * b, b * c, c * a)
        if min(cuts) < d:
            continue
        # Compare binary costs by exponentiating, avoiding rounded logarithms.
        price = (a * b * c)**2
        check(price >= d**3, "direct cost below 3n")
        if price == d**3:
            tight.add((a, b, c))
    expected = set() if n % 2 else {(2**(n // 2),) * 3}
    check(tight == expected, f"direct cut equality at n={n}")
    # Even n tests cut equality alone. It supplies no tensor construction.


def check_stars(n):
    # The relay contracts three dimension-2**n wires by testing equality.
    d = 2**n
    support = {(a, b, c) for a, b, c in product(range(d), repeat=3)
               if a == b and b == c}
    check(support == {(i, i, i) for i in range(d)}, "star output")
    previous = None
    for j in RELAYS:
        gap = n * sum(distance(t, j) for t in TERMINALS) - 3 * n
        check(gap == Fraction(3 * n, j) > 0, "star gap")
        check(previous is None or gap < previous, "star cost did not fall")
        previous = gap


if __name__ == "__main__":
    for target, allowed in ((0, {0}), (1, {-1, 1})):
        values = {z for z in range(-1, 2) if (target - z) % 2 == 0}
        check(values == allowed, "entry cap and congruence")
    check_metric()
    for n in range(1, 6):
        check_direct(n)
        check_stars(n)
    print("PASS P03 | n=1..5, six relays | odd n excludes direct equality,"
          " sampled stars stay 3n/j above 3n")
