"""Finite checks for the common-cache model. No third-party modules or files."""
from collections import Counter
from fractions import Fraction as Q
from functools import lru_cache
from itertools import combinations, combinations_with_replacement, product


def require(ok, detail):
    if not ok:
        raise ValueError(detail)


def partitions(n):
    """All partitions via restricted growth strings, with canonical labels."""
    def extend(labels):
        if len(labels) == n:
            yield labels
            return
        for value in range(max(labels) + 2):
            yield from extend(labels + (value,))
    yield from extend((0,))


def dim(F):
    return len(F).bit_length() - 1


def space(rows):
    F = {0}
    for x in rows:
        F |= {x ^ y for y in F}
    return frozenset(F)


def spaces(d):
    return sorted({space(rows) for n in range(d + 1)
                   for rows in combinations(range(1, 1 << d), n)},
                  key=lambda F: (dim(F), sorted(F)))


def responses(F, d):
    return tuple(tuple(bin(a & x).count('1') % 2 for a in sorted(F))
                 for x in range(1 << d))


@lru_cache(None)
def possible(old, out, retained, capacity):
    # Each old-state cell has a separate codebook of labels for (output, new state).
    cells = {}
    for z, y, w in zip(old, out, retained):
        cells.setdefault(z, set()).add((y, w))
    return max(map(len, cells.values())) <= 2**capacity


def two_rounds():
    F = spaces(2)
    P = list(partitions(4))
    require((len(F), len(P)) == (5, 15), "partition enumeration")
    const = (0,) * 4
    size = [max(z).bit_length() for z in P]
    paths = []
    invalid = 0
    for A, B in product(F, repeat=2):
        y, u = responses(A, 2), responses(B, 2)
        for c, r, h in product(range(3), repeat=3):
            last = [w for w in P if max(w) < 2**h
                    and possible(w, u, const, r)]
            feasible = {i for i, z in enumerate(P)
                        if any(possible(z, y, w, c) for w in last)}
            if dim(B) > h + r:
                require(not feasible, "missing internal interval")
                invalid += 1
                continue
            prefixes = [(space([]), 0), (A, c), (space(A | B), c + r)]
            for K in F:
                initial = responses(K, 2)
                actual = any(possible(initial, y, w, c) for w in last)
                pred = all(dim(U) - dim(U & K) <= v for U, v in prefixes)
                require(actual == pred, ("fixed initial subspace", K, prefixes))
            paths.append((prefixes, feasible))
    rank = {(U, V): dim(space(U | V)) for U, V in product(F, repeat=2)}
    pair_count = 0
    for (a, b), (c, d) in combinations(paths, 2):
        need = min(size[i] for i in b & d)
        cut = max(rank[U, V] - v - w for U, v in a for V, w in c)
        require(need == cut, ("two paths", a, c, need, cut))
        pair_count += 1
    # Final rank 0,1,2 occurs for 1,3,1 spaces and excludes 0,1,3 (h,r) pairs.
    expected_invalid = 5 * 3 * (1*0 + 3*1 + 1*3)
    expected_valid = 5**2 * 3**3 - expected_invalid
    require(invalid == expected_invalid and len(paths) == expected_valid
            and pair_count == expected_valid*(expected_valid-1)//2, "path coverage")
    print(f"two rounds: {len(paths)} feasible paths, {invalid} infeasible, "
          f"{pair_count} distinct pairs of feasible paths")


def matrix_rank(rows, p):
    """Gaussian elimination over the prime field of order p."""
    pivots = {}
    for row in rows:
        a = [x % p for x in row]
        for i in range(len(a)):
            x = a[i]
            if not x:
                continue
            if i not in pivots:
                inv = pow(x, -1, p)
                pivots[i] = [v * inv % p for v in a]
                break
            a = [(v - x * w) % p for v, w in zip(a, pivots[i])]
    return len(pivots)


def rank_examples():
    counts = Counter()
    for b in range(3, 9):
        edges = list(combinations(range(b), 2))
        basis = [tuple(int(j == k) for j in range(len(edges)))
                 for k in range(len(edges))]
        stars = [[v for v, e in zip(basis, edges) if i in e] for i in range(b)]
        def shifted(z):
            return [[z] + [tuple(x-y for x, y in zip(v, a[0])) for v in a[1:]]
                    for a in stars]
        shared = shifted(basis[0])
        for p in (2, 3):
            cut = 0
            for n in range(1, b+1):
                for ids in combinations(range(b), n):
                    m = n * (b-1) - n * (n-1)//2
                    for family in (shared, stars):
                        r = matrix_rank((v for i in ids for v in family[i]), p)
                        require(r == m, ("joint rank", b, p, ids))
                    cut = max(cut, m - n*(b-2))
                    counts[p] += 1
            require(cut == 1, "prefix cut")
            # Negative control. Destroy transversality by putting z in the hyperplane.
            bad = shifted(tuple(x-y for x, y in zip(basis[0], basis[1])))
            require(matrix_rank((v for a in bad for v in a), p) < len(edges),
                    "mutated common direction escaped detection")
        copies = 1 if b % 2 == 0 else 2
        stored = [(i, (i+1) % b) for i in range(0, b, 2 if copies == 1 else 1)]
        require(2*len(stored) == b * copies, "cache size")
        for i in range(b):
            missing = copies*(b-1) - sum(i in e for e in stored)
            require(missing == copies*(b-2), "private budget")
        if b % 2:
            require(2 * (b//2) < b, "single-copy rounding")
    total = sum((1 << b) - 1 for b in range(3, 9))
    require(counts == {2: total, 3: total}, "joint-rank coverage")
    print(f"joint-rank subsets per field: {dict(counts)}, "
          "all 12 corrupted families detected")


def triangle():
    # A success set within one cache label is feasible iff every branch
    # takes at most two distinct output values on it. Labels can overlap.
    planes = [U for U in spaces(3) if dim(U) == 2]
    feasible = {}
    for U in planes:
        table = responses(U, 3)
        feasible[U] = {mask for mask in range(256)
                       if len({table[x] for x in range(8)
                               if mask & (1 << x)}) <= 2}
    counts = Counter()
    for A, B, C in combinations_with_replacement(planes, 3):
        good = feasible[A] & feasible[B] & feasible[C]
        best = max(bin(x | y).count('1') for x in good for y in good)
        require(best == (8 if dim(A & B & C) else 4),
                ("one-bit cache", A, B, C, best))
        counts[best] += 1
    require(counts == {4: 28, 8: 56}, "missing binary plane triples")
    print(f"plane triples by maximal successes out of eight: {dict(counts)}")


def fractional_merge():
    # For each triple of binary planes and quota one, use a line in
    # each pairwise intersection. Merge all three half-weighted lines.
    lattice = spaces(3)
    planes = [U for U in lattice if dim(U) == 2]
    require((len(lattice), len(planes)) == (16, 7), "space enumeration")
    cases = 0
    saturated = 0
    for demands in combinations(planes, 3):
        pair = [U & V for U, V in combinations(demands, 2)]
        g = {K: Q(sum(dim(K & A) for A in pair), 2) for K in lattice}
        knots = {Q(0), Q(1)}
        for K, L in combinations(lattice, 2):
            if dim(K) != dim(L):
                t = (g[K] - g[L]) / (dim(K) - dim(L))
                if 0 < t < 1:
                    knots.add(t)
        mix = Counter()
        times = sorted(knots)
        for a, b in zip(times, times[1:]):
            t = (a + b)/2
            scores = {K: g[K] - t * dim(K) for K in lattice}
            best = max(scores.values())
            opt = [K for K in lattice if scores[K] == best]
            chosen = space(set().union(*opt))
            require(chosen in opt, "failure of largest maximizer")
            mix[chosen] += b - a
        cost = sum(w * dim(K) for K, w in mix.items())
        require(sum(mix.values()) == 1 and cost <= Q(3, 2), "merge size")
        for U in demands:
            require(sum(w * dim(K & U) for K, w in mix.items()) >= 1,
                    "merge misses a quota")
        saturated += cost < Q(3, 2)
        cases += 1
    require((saturated, cases) == (7, 35), "missing overlap cases")
    print(f"fractional merges: {cases}, strict savings in {saturated}")


if __name__ == "__main__":
    two_rounds()
    fractional_merge()
    rank_examples()
    triangle()
    print("PASS")

