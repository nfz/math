"""Independently challenge the U_2 additivity argument over small fields.

No tensor subrank library and no use of the contraction bound. Quotient
images of all pairs of full maps are tested for a third linear map.
The coefficient convention is U_2(x,y,z) = x0 y1 z1 + x1 y0 z1 + x1 y1 z0.
"""
from itertools import combinations, product
import json


def require(h, *details):
    if not h:
        raise ArithmeticError(details)


def projective(p):
    # One representative for each line in F_p^4.
    for i in range(4):
        for tail in product(range(p), repeat=3-i):
            yield (0,)*i + (1,) + tail


def images(v, p):
    # Images of the four unit vectors under the quotient by the line v.
    i = v.index(1)
    keep = [j for j in range(4) if j != i]
    cols = [tuple((-v[k] if j == i else int(j == k)) % p for k in keep)
            for j in range(4)]
    require(all(sum(v[j]*cols[j][k] for j in range(4)) % p == 0
                for k in range(3)), p, v)
    return cols


def rank_one(m, p):
    # A nonzero pivot determines both projective factors. Check all entries.
    pivot = next((i for i, x in enumerate(m) if x), None)
    if pivot is None:
        return None
    row, col = divmod(pivot, 3)
    inv = pow(m[pivot], -1, p)
    a = tuple(x*inv % p for x in m[col::3])
    b = m[3*row:3*row+3]
    if any((a[i]*b[j] - m[3*i+j]) % p for i in range(3) for j in range(3)):
        return None
    return a, tuple(x*inv % p for x in b)


def basis(a, b, c, p):
    return ((a[0]*(b[1]*c[2]-b[2]*c[1])
             - a[1]*(b[0]*c[2]-b[2]*c[0])
             + a[2]*(b[0]*c[1]-b[1]*c[0])) % p != 0)


def can_extract(slices, coefficients, p):
    # Surjective first and second maps onto F_p^3 are determined up to
    # output basis by their 1D kernels. A third map gives D_3, up to
    # these basis changes, exactly when the slice space contains three
    # rank-one matrices with a basis on each side.
    rows = list(zip(*slices))
    pairs = set()
    for a, b, c, d in coefficients:
        mat = tuple((a*i + b*j + c*k + d*l) % p for i, j, k, l in rows)
        pair = rank_one(mat, p)
        if pair is not None:
            pairs.add(pair)
    for (x, a), (y, b), (z, c) in combinations(pairs, 3):
        if basis(x, y, z, p) and basis(a, b, c, p):
            return True, len(pairs)
    return False, len(pairs)


def outer(x, y):
    return tuple(a*b for a in x for b in y)


def mixed(a, b, c, d):
    return tuple(x+y for x, y in zip(outer(a, b), outer(c, d)))


def two_copies(p):
    lines = list(projective(p))
    require(len(lines) == p**3+p**2+p+1, p)
    full = [images(v, p) for v in lines]
    successes = many = 0
    for x, y in product(full, repeat=2):
        slices = [outer(x[1], y[1]), mixed(x[0], y[1], x[1], y[0]),
                  outer(x[3], y[3]), mixed(x[2], y[3], x[3], y[2])]
        ok, n = can_extract(slices, lines, p)
        successes += ok
        many += n >= 3
    require(successes == 0 and many > 0, p, successes, many)

    # Positive control. Quotient D_4 by its fourth label in both slots.
    e = images((0, 0, 0, 1), p)
    require(can_extract([outer(x, x) for x in e], lines, p) == (True, 3), p)
    # Three rank-one directions alone do not give a pair of bases.
    require(not can_extract([outer(e[0], y) for y in e], lines, p)[0], p)
    # Matching lower extraction: take coordinate zero on the first leg
    # and coordinate one on both remaining legs in each summand.
    for i, j, k in product(range(2), repeat=3):
        total = sum(u2((int(i == b), 0), (0, int(j == b)), (0, int(k == b)))
                    for b in range(2))
        require(total == int(i == j == k), (i, j, k))
    return dict(kernel_pairs=len(full)**2, projective_contractions=len(full)**3,
                pairs_with_three_or_more_rank_one_directions=many, D3_extractions=successes,
                D2_witness=True, D4_positive_control=True)


def u2(x, y, z):
    return x[0]*y[1]*z[1]+x[1]*y[0]*z[1]+x[1]*y[1]*z[0]


def full_local(p):
    # All nine projections onto an individual 2D input pair are surjective.
    # The extra terms cancel only after summing the three blocks.
    vectors = list(product(range(p), repeat=3))

    def X(x, i):
        return x[i], sum(x) % p

    def Y(y, i):
        return y[(i+1) % 3], y[i]

    def Z(z, i):
        return -z[(i-1) % 3] % p, z[i]

    require(all(len({f(x, i) for x in vectors}) == p*p
                for f in (X, Y, Z) for i in range(3)), p)
    errors = crossed = 0
    for x, y, z in product(vectors, repeat=3):
        terms = [u2(X(x, i), Y(y, i), Z(z, i)) for i in range(3)]
        diagonal = [x[i]*y[i]*z[i] for i in range(3)]
        require((sum(terms)-sum(diagonal)) % p == 0, x, y, z)
        crossed += any((a-b) % p for a, b in zip(terms, diagonal))
        wrong = sum(u2(X(x, i), Y(y, i), (0, z[i])) for i in range(3))
        errors += (wrong-sum(diagonal)) % p != 0
    require(errors > 0 and crossed > 0, p)
    support = set()
    for x in vectors:
        if not all(X(x, i)[1] == 0 for i in range(3)):
            continue
        active = tuple(i for i in range(3) if any(
            u2(X(x, i), Y(y, i), Z(z, i)) % p for y, z in product(vectors, repeat=2)))
        require(active == tuple(i for i in range(3) if x[i]), p, active)
        support.add(active)
    require(all(any(i in a for a in support) for i in range(3)), p)
    require(((0, 1, 2) in support) == (p != 2), p, support)
    return dict(full_local_projections=9, input_triples=len(vectors)**3,
                cross_block_cancellations=crossed, failed_with_term_removed=errors,
                active_sets=sorted(support))


def threshold(p):
    # In the sharp q+1 construction the allowed first coordinates are
    # (t, s, s+t, ..., s+(q-1)t). Test the defining equations and the
    # simultaneous support for every subset, over prime fields.
    vectors = [(t,) + tuple((s+a*t) % p for a in range(p))
               for t, s in product(range(p), repeat=2)]
    require(len(set(vectors)) == p*p, p)
    support = []
    for x in vectors:
        require(all((x[a+1]-x[1]-a*x[0]) % p == 0 for a in range(p)), p)
        support.append(sum(1 << j for j, a in enumerate(x) if a))
    full = (1 << (p+1))-1
    for mask in range(full+1):
        require(any(mask & s == mask for s in support) == (mask != full), p, mask)
    return dict(blocks=p+1, input_vectors=len(vectors), detectable_subsets=full,
                missed_subsets=1)


if __name__ == "__main__":
    print(json.dumps(dict(
        two_copy_D3_test={p: two_copies(p) for p in (2, 3)},
        full_local_witness={p: full_local(p) for p in (2, 3)},
        sharp_threshold={p: threshold(p) for p in (2, 3, 5, 7, 11)}),
        indent=2, sort_keys=True))
