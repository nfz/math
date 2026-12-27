"""Two finite tests of dependence on the observed prefix, using integers only."""

from itertools import product


def check(actual, expected):
    if actual != expected:
        raise ArithmeticError(f"got {actual}, expected {expected}")


def packing():
    # W0 rows in units of 1/4. The six labelled masses form a partial list.
    rows = ((1, 3), (2, 2))
    masses = (2, 2, 3, 3, 3, 3)  # units of 1/20
    prefixes = {}
    counts = []
    for x, y in product(range(2), repeat=2):
        # Use units of 1/320 for capacities and loads in bins 00, 01, 10, 11.
        caps = [20 * a * b for a, b in product(rows[x], rows[y])]
        choices = set()
        count = 0
        for labels in product(range(4), repeat=len(masses)):
            loads = [0] * 4
            for label, mass in zip(labels, masses):
                loads[label] += 16 * mass
            if all(v <= c for v, c in zip(loads, caps)):
                count += 1
                choices.add(tuple(i for i, z in enumerate(labels) if z < 2))
        counts.append(count)
        prefixes[x, y] = choices
    check(counts, [28, 12, 12, 288])
    # For each first request x, exactly the same atoms must emit zero for
    # either continuation. This fails at x=0 despite four nonempty packings.
    check(prefixes[0, 0], {(i,) for i in range(6)})
    check(prefixes[0, 1], {(0, 1)})
    check([len(prefixes[x, 0] & prefixes[x, 1]) for x in (0, 1)], [0, 12])


def crossing():
    # Three rows in units of 1/12. Count leaves uniformly. A prefix succeeds
    # when the product of its row-to-uniform ratios first falls to <= 27/64.
    rows = ((4, 4, 4), (2, 5, 5), (3, 3, 6))

    def score(depth, numerator, word):
        if 64 * numerator <= 27 * 4**depth:
            return 3**(3 - depth)
        if depth == 3:
            return 0
        choices = rows if word is None else (word[depth],)
        # With feedback each child can choose its own next row.
        return max(sum(score(depth + 1, numerator * a, word) for a in row)
                   for row in choices)

    check(max(score(0, 1, w) for w in product(rows, repeat=3)), 8)
    check([sum(score(1, a, None) for a in row) for row in rows], [6, 9, 9])
    check(score(0, 1, None), 9)


if __name__ == "__main__":
    packing()
    crossing()
    print("Prefix tests passed. All four words admit separate packings, "
          "no causal packing. Uniform crossing fractions: fixed 8/27, adaptive 9/27.")
