"""Check the grouped output map and its mixed-coordinate failure mode.

The alternating quotient is the full exterior square (J=0). The map is
an integral change of basis, so its inverse remains valid in every field.
Columns are indexed by their actual output group. No solution-dependent
choice is claimed to be necessary for a different witness.
"""
from itertools import combinations, product
from collections import Counter
import json


def need(test, *details):
    if not test:
        raise AssertionError(details)


def transformed(d, j, sign=1):
    # The nilpotent part U of A=I+U is supported in the first column.
    # It has alternating signs below its zero diagonal, so U^2=0.
    if j:
        return [(j, 1)]
    return [(0, 1)] + [(i, sign * (-1)**i) for i in range(1, d)]


def wedge(group, a, b):
    if a == b:
        return []
    return [(('wedge', group, min(a, b), max(a, b)), 1 if a < b else -1)]


def describe(d):
    m, g = 4*d, 4*d-2
    first = [('x', j, a) for j in range(m) for a in range(d)]
    first.extend(('shift', k, 0) for k in range(2))
    rows = [('v', i, b) for i in range(g) for b in range(d)]
    rows.extend(('scalar', j, 0) for j in range(m))
    cols = [('left', j, a) for j in range(m) for a in range(d)]
    cols.extend(('pair', j, i, a, b) for i in range(g) for j in range(m)
                if j != i for a, b in product(range(d), repeat=2))
    cols.extend(('wedge', i, a, b) for i in range(g)
                for a, b in combinations(range(d), 2))
    return first, rows, cols


def output(x, y):
    t, j, a = x
    u, i, b = y
    if t == 'shift':
        return [(('left', i+j, b), 1)] if u == 'v' else []
    if u == 'scalar':
        return [(('left', j, a), 1)] if j == i else []
    if j == i:
        return wedge(i, a, b)
    return [(('pair', j, i, a, b), 1)]


def undo_input(d, x):
    t, i, j = x
    if t in ('scalar', 'shift'):
        return [(x, 1)]
    return [((t, i, a), s) for a, s in transformed(d, j, -1)]


def group(c):
    return c[:-1] if c[0] == 'left' else c[:-2]


def change_column(d, c):
    if c[0] == 'left':
        return {('left', c[1], j): a for j, a in transformed(d, c[2])}
    x = Counter()
    for (i, s), (j, t) in product(transformed(d, c[-2]), transformed(d, c[-1])):
        if c[0] == 'pair':
            x[(*group(c), i, j)] += s*t
        else:
            for label, gain in wedge(c[1], i, j):
                x[label] += gain*s*t
    return {l: a for l, a in x.items() if a}


def norm(x, p):
    return x % p if p else x


def check(d):
    first, rows, cols = describe(d)
    col_set = set(cols)
    C = {c: change_column(d, c) for c in cols}
    need(len(col_set) == len(cols))
    for c, image in C.items():
        need(0 < len(image) <= d*d, c, image)
        need(all(j in col_set and group(j) == group(c) for j in image))
    dense = C['pair', 1, 0, 0, 0]
    need(len(dense) == d*d and all(abs(a) == 1 for a in dense.values()))
    need(any(a == -1 for a in dense.values()))
    for x, y in product(first, rows):
        target = dict(output(x, y))
        z = Counter()
        for (i, a), (j, b) in product(undo_input(d, x), undo_input(d, y)):
            for k, s in output(i, j):
                for l, u in C[k].items():
                    z[l] += a*b*s*u
        need(target == {k: a for k, a in z.items() if a}, d, x, y)
    # Synchronize the same label across all t factors. The coefficients
    # appear on only the first factor. R=2 tests the identity, not the
    # dimension constants for recovery.
    R = 2
    terms = {(j, r): a for j, a in dense.items() for r in range(R)}
    tests = wrong = 0
    for p, t in product((0, 2, 3, 5, 7), (2, 3, 5)):
        expected = {(j,)*t: norm(a, p) for j, a in terms.items()}
        actual = {}
        for j, c in terms.items():
            value = 1
            for i in range(t):
                value = norm(value*(c if i == 0 else 1), p)
            actual[(j,)*t] = value
        need(actual == expected)
        # Every diagonal entry is nonzero, so the flattening against
        # the first factor has rank d^2 R for this prescribed map.
        need(all(actual.values()) and len(actual) == d*d*R)
        a = next(iter(terms))
        b = next(j for j in terms if j[1] == a[1] and terms[j] != terms[a])
        mixed = (a,) + (b,)*(t-1)
        naive = norm(terms[a]*terms[b]**(t-1), p)
        need(naive != expected.get(mixed, 0))
        tests += 1
        wrong += 1
    return dict(dimension=d, output_columns=len(cols), checked_input_pairs=len(first)*len(rows),
                largest_support=max(map(len, C.values())), test_repetitions=R,
                fixed_diagonal_rank=len(terms), synchronized_checks=tests,
                naive_failures=wrong)


if __name__ == '__main__':
    print(json.dumps([check(d) for d in (3, 4, 5)], indent=2))
