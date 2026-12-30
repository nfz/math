"""Construct explicit small diagonals for the binary cases with <5 labels.

For every surviving triple of heads, the search returns three lists of
binary vectors. Test the original trilinear identity directly on every
basis triple. No negative conclusion depends on the search strategy.
"""
from itertools import combinations, product
import json


def need(ok, *case):
    if not ok:
        raise ArithmeticError(case)


def odd(x):
    return bin(x).count('1') % 2


def evaluation(tails, heads, x, y, z):
    i, j, k = tails
    a, b, c = heads
    return (odd(x & y & z) ^
            (odd(x & a)*odd(y & j)*odd(z & k)) ^
            (odd(x & i)*odd(y & b)*odd(z & k)) ^
            (odd(x & i)*odd(y & j)*odd(z & c)))


def projected(m, u, v):
    # Apply two quotient maps. Each line has exactly one nonzero vector.
    k = u.bit_length()-1
    x = y = 0
    for i, row in enumerate(m):
        if i == k:
            continue
        r = row ^ (m[k] if u >> i & 1 else 0)
        if r >> (v.bit_length()-1) & 1:
            r ^= v
        if r:
            if y and r != y:
                return None
            x |= 1 << i
            y = r
    return (x, y) if y else None


def dual(points, u, n):
    # Solve on the original coordinates for functionals dual to points.
    # Each must annihilate the quotient kernel.
    table = {}
    for t in range(1, 2**n):
        if odd(t & u):
            continue
        mask = sum(odd(t & x) << j for j, x in enumerate(points))
        table[mask] = t
    if all(1 << k in table for k in range(n-1)):
        return tuple(table[1 << k] for k in range(n-1))
    return None


def witness(n, tails, heads):
    directions = range(1, 2**n)
    i, j, k = tails
    a, b, c = heads
    mats = {}
    for w in directions:
        head, tail = odd(w & c), odd(w & k)
        rows = []
        for r in range(n):
            val = w & (1 << r)
            if i >> r & 1:
                if head:
                    val ^= j
                if tail:
                    val ^= b
            if tail and a >> r & 1:
                val ^= j
            rows.append(val)
        mats[w] = rows
    for u in directions:
        for v in directions:
            one = {}
            for w, mat in mats.items():
                pair = projected(mat, u, v)
                if pair:
                    one[pair] = w
            for group in combinations(one, n-1):
                x = dual([a for a, _ in group], u, n)
                if x is None:
                    continue
                y = dual([b for _, b in group], v, n)
                if y is not None:
                    return x, y, tuple(one[s] for s in group)
    raise ArithmeticError((n, tails, heads))


def verify(n, tails, heads, data):
    x, y, z = data
    need(all(len(group) == n-1 and all(0 < t < 2**n for t in group)
             for group in data))
    for i, j, k in product(range(n-1), repeat=3):
        need(evaluation(tails, heads, x[i], y[j], z[k]) == (i == j == k),
             tails, heads, data, (i, j, k))


def family(n, tails):
    tests = 0
    for heads in product(*[[i for i in range(1, 2**n) if i != t] for t in tails]):
        cert = witness(n, tails, heads)
        verify(n, tails, heads, cert)
        tests += 1
    need(tests == (2**n-2)**3)
    return dict(labels=n, tails=tails, heads=tests, basis_triples=tests*(n-1)**3)


if __name__ == '__main__':
    print(json.dumps([family(3, (1, 2, 4)), family(4, (1, 2, 4)),
                      family(4, (1, 2, 12))], indent=2))
