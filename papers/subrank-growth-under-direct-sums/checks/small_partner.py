"""Exact binary checks for the smallest diagonal showing an extra unit for W.

All masks use the least significant bit for coordinate 1. No packages, file
inputs, floating point, precomputed search tables or imports from the paper.
"""
from collections import Counter
from itertools import combinations, product
import json


def require(ok, context):
    if not ok:
        raise ValueError(context)


def support(x):
    return [i for i in range(x.bit_length()) if x >> i & 1]


def dot(x, y):
    return bin(x & y).count("1") % 2


def quotient(n, mask):
    # Basis of the quotient, eliminating the last nonzero coordinate.
    pivot = mask.bit_length() - 1
    v = [1 << (j - int(j > pivot)) for j in range(n)]
    v[pivot] = sum(v[j] for j in support(mask) if j != pivot)
    return v


def rank(vectors):
    pivots = {}
    for x in vectors:
        while x:
            k = x.bit_length()
            if k not in pivots:
                pivots[k] = x
                break
            x ^= pivots[k]
    return len(pivots)


def w(centers, tails):
    out = set()
    for leg in range(3):
        v = [centers[i] if i == leg else tails[i] for i in range(3)]
        for term in product(*map(support, v)):
            out ^= {term}
    return out


def diagonal(n):
    return {(i, i, i) for i in range(n)}


def restrict(tensor, maps):
    result = set()
    for term in tensor:
        for image in product(*(support(cols[i]) for cols, i in zip(maps, term))):
            result ^= {image}
    return result


def express(columns, basis):
    # Recover the actual output maps by exhaustive lookup, independent of
    # the rank-one contraction search. Each basis is ordered.
    lookup = {}
    for x in range(1 << len(basis)):
        y = 0
        for i in support(x):
            y ^= basis[i]
        lookup[y] = x
    require(len(lookup) == 1 << len(basis), "dependent output basis")
    return [lookup[t] for t in columns]


def search(n, extra):
    """Search all second and third quotient lines, then all rank-one images."""
    m = n - 1
    masks = range(1, 1 << n)
    outer = {(b, c): sum(c << (i*m) for i in support(b))
             for b in range(1 << m) for c in range(1 << m)}
    rankone = {M: (b, c) for (b, c), M in outer.items() if M}
    counts = Counter()
    for kb in masks:
        b = quotient(n, kb)
        for kc in masks:
            c = quotient(n, kc)
            base = [outer[b[i], c[i]] for i in range(n)]
            for i, j, k in extra:
                base[i] ^= outer[b[j], c[k]]
            allmats = [0]
            for z in base:
                allmats += [e ^ z for e in allmats]
            ones = [(*rankone[x], allmats.index(x)) for x in set(allmats) if x in rankone]
            counts[len(ones)] += 1
            for choice in combinations(ones, m):
                left, right, rows = zip(*choice)
                if rank(left) == rank(right) == rank(rows) == m:
                    a = [sum((r >> i & 1) << j for j, r in enumerate(rows))
                         for i in range(n)]
                    maps = (a, express(b, left), express(c, right))
                    require(restrict(diagonal(n) ^ extra, maps) == diagonal(m),
                            ("bad witness", n, extra, maps))
                    return {'success': True, 'maps': maps}
    return {'success': False, 'histogram': sorted(counts.items()),
            'kernel_pairs': sum(counts.values())}


def independent_negative_test(terms):
    """Second obstruction via the rank distribution for all 31^3 triples.

    Independent convention: pivot on the FIRST nonzero coordinate for the
    second and third maps. Compute the contracted matrices directly from
    the ten sparse input terms. A first kernel line determines a hyperplane.
    """
    def low_pivot(mask):
        k = min(support(mask))
        z = [1 << (j-int(j > k)) for j in range(5)]
        z[k] = sum(z[j] for j in range(5) if j != k and mask >> j & 1)
        return z

    def matrix_rank(rows):
        span = {0}
        for v in rows:
            span = span | {x ^ v for x in span}
        return len(span).bit_length()-1

    planes = [[a for a in range(1, 32) if not dot(a, x)] for x in range(1, 32)]
    counts = Counter()
    for b, c in product(map(low_pivot, range(1, 32)), repeat=2):
        vals = [0]
        for a in range(1, 32):
            rows = [0]*4
            for i, j, k in terms:
                if a >> i & 1:
                    for u in support(b[j]):
                        rows[u] ^= c[k]
            vals.append(matrix_rank(rows))
        for plane in planes:
            ranks = [vals[i] for i in plane]
            counts[tuple(ranks.count(i) for i in range(5))] += 1
    return {'triples': sum(counts.values()), 'profiles': len(counts),
            'diagonal_profile_count': counts[(0, 4, 6, 4, 1)]}


def main():
    # W' = e4 e2 e3 + e1 e5 e3 + e1 e2 (e3+e4+e5).
    extra = w((8, 16, 28), (1, 2, 4))
    terms = diagonal(5) ^ extra
    require(len(terms) == 10 and terms ^ extra == diagonal(5), "positive D5")
    keep = [0, 0, 1, 2, 4]
    require(restrict(terms, [keep]*3) == diagonal(3), "positive D3")
    neg = search(5, extra)
    require(not neg["success"] and neg["kernel_pairs"] == 961, "D4 reached")
    independent = independent_negative_test(terms)
    require(independent["triples"] == 31**3 and
            independent["diagonal_profile_count"] == 0, "second obstruction")
    control = search(5, extra - {(3, 1, 2)})
    require(control['success'], "missing source term not detected")
    # Minimality: singular input maps give a single slice. If two tail supports
    # overlap, one common pivot kills the two tails and costs one diagonal.
    # The only remaining patterns up to relabellings and factor permutations
    # are listed here. Every positive certificate is expanded in search().
    small = []
    for n, tails in [(3, (1, 2, 4)), (4, (1, 2, 4)), (4, (1, 2, 12))]:
        count = 0
        for centers in product(*[[x for x in range(1, 1 << n) if x != t]
                                 for t in tails]):
            test = search(n, w(centers, tails))
            require(test['success'], ("smaller witness", n, centers, tails))
            count += 1
        small.append({'m': n, 'tail_masks': tails, 'expanded_maps': count})
    require([s["expanded_maps"] for s in small] == [216, 2744, 2744], "coverage")
    six_extra = w((8, 16, 32), (1, 2, 4))
    six = search(6, six_extra)
    require(not six["success"] and six["kernel_pairs"] == 3969, "binary D5 from X6")
    keep6 = [0, 0, 1, 2, 4, 8]
    require(restrict(diagonal(6) ^ six_extra, [keep6]*3) == diagonal(4), "D4 from X6")
    print(json.dumps({"X6_no_D5": six, "one_based_support": [tuple(i+1 for i in t)
                                           for t in sorted(terms)],
                      "no_D4": neg, "independent_no_D4": independent,
                      "delete_term_423_positive_control": control,
                      "smaller_targets": small}, indent=2))


if __name__ == "__main__":
    main()
