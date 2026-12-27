"""Exact checks for Lemma 2.9, Theorem 2.10 and Example 2.12.

Sparse tensors store a common positive integer multiple of each entry.
The phases and weights used here are Gaussian integers. Labels and sites
are zero-based. The recognition test does not use a supplied decomposition.
"""
from fractions import Fraction
from itertools import combinations, product
from typing import NamedTuple


class G(NamedTuple):
    re: int = 0
    im: int = 0

    def __add__(self, y):
        return G(self.re+y.re, self.im+y.im)

    def __sub__(self, y):
        return G(self.re-y.re, self.im-y.im)

    def __mul__(self, y):
        return G(self.re*y.re-self.im*y.im, self.re*y.im+self.im*y.re)

    def bar(self):
        return G(self.re, -self.im)

    def size2(self):
        return self.re**2+self.im**2


O, I, J = G(), G(1), G(0, 1)
PHASES = (I, J, G(-1), G(0, -1))
CUTS = [s for n in range(1, 4) for s in combinations(range(3), n)]


def check(ok, message):
    if not ok:
        raise ValueError(message)


def pattern(i, j, side, arity=4):
    return tuple(i if v in side else j for v in range(arity))


def error2(entries, weights, scale, arity=4):
    residual = dict(entries)
    for i, w in enumerate(weights):
        key = (i,)*arity
        residual[key] = residual.get(key, O)-G(scale)*w
    return Fraction(sum(z.size2() for z in residual.values()), scale**2)


def recognizes(entries, weights, r, scale, arity=4, anchor=3):
    """Decide the positive-tie criterion for data in the stated exact format.

    Input coefficients are scale * Z. The recovered matrix stores
    scale * |w_r|^2 * P so division is unnecessary.
    """
    magnitudes = sorted((w.size2() for w in weights), reverse=True)
    t2 = magnitudes[r-1]
    check(0 < r < len(weights) and t2 == magnitudes[r] > 0 and scale > 0, "tie inputs")
    heavy = {i for i, w in enumerate(weights) if w.size2() > t2}
    tied = {i for i, w in enumerate(weights) if w.size2() == t2}
    if any(entries.get((i,)*arity, O) != G(scale)*weights[i] for i in heavy):
        return False
    cuts, matrix = {}, {}
    for index, value in entries.items():
        if value == O:
            continue
        labels = set(index)
        if len(labels) == 1 and index[0] in heavy:
            continue
        if len(labels) > 2 or not labels <= tied:
            return False
        j = index[anchor]
        i = next(iter(labels-{j}), j)
        if (i, j) in matrix:
            return False
        if i != j:
            side = tuple(a for a, k in enumerate(index) if k == i)
            for label in (i, j):
                if cuts.setdefault(label, side) != side:
                    return False
        matrix[i, j] = value*weights[j].bar()
    size = G(scale*t2)
    if sum((matrix.get((i, i), O) for i in tied), O) != size*G(r-len(heavy)):
        return False
    for i, j in product(tied, repeat=2):
        u = matrix.get((i, j), O)
        if u != matrix.get((j, i), O).bar():
            return False
        squared = sum((matrix.get((i, k), O)*matrix.get((k, j), O) for k in tied), O)
        if squared != size*u:
            return False
    return True


def real_rank(entries, side):
    """Independent rational elimination on a real cut flattening."""
    rows = {}
    for index, value in entries.items():
        check(value.im == 0, "real rank input")
        a = tuple(x for v, x in enumerate(index) if v in side)
        b = tuple(x for v, x in enumerate(index) if v not in side)
        if value.re:
            rows.setdefault(a, {})[b] = Fraction(value.re)
    pivots = {}
    for row in rows.values():
        while row:
            k = min(row)
            if k not in pivots:
                pivots[k] = row
                break
            p = pivots[k]
            coeff = row[k]/p[k]
            row = {j: row.get(j, 0)-coeff*p.get(j, 0) for j in row.keys() | p.keys()}
            row = {k: v for k, v in row.items() if v}
    return len(pivots)


def assignments():
    # Every unordered pair uses one of seven cuts in both directions.
    accepted = 0
    for sides in product(CUTS, repeat=3):
        t = {(i,)*4: I for i in range(3)}
        for (i, j), s in zip(combinations(range(3), 2), sides):
            t[pattern(i, j, s)] = t[pattern(j, i, s)] = I
        check(error2(t, [I]*3, 3) == 2, "same error for every assignment")
        best = min(real_rank(t, s) for s in CUTS)
        ok = recognizes(t, [I]*3, 1, 3)
        check(ok == (best == 1) == (len(set(sides)) == 1), "rank-one equivalence")
        check(best == (1 if ok else 3), "minimum flattening rank")
        accepted += ok
    check(accepted == 7, "component count")
    print("PASS connected | 343 assignments | 7 feasible, 336 rejected by all seven flattenings")

    t = {pattern(i, j, side): I for side, block in [((0, 1), (0, 1)), ((0, 2), (2, 3))]
         for i, j in product(block, repeat=2)}
    ranks = [real_rank(t, s) for s in CUTS]
    check(ranks == [4, 4, 4, 5, 5, 8, 4], "crossed projections")
    check(recognizes(t, [I]*4, 2, 2) and error2(t, [I]*4, 2) == 2, "two components")
    print(f"PASS crossing | rank budget 2, squared error 2 | flattening ranks {ranks}")


def weighted():
    # One heavy label, seven tied labels, one light and one zero.
    w = [G(0, 6), G(0, 5), G(-5), G(3, 4), G(-4, 3), G(5), G(0, -5), G(-3, -4), G(1, 1), O]
    u = [O, I, J, I, I, J]
    seen = set()
    for s, b in product(CUTS, repeat=2):
        # The two nontrivial blocks are I - uu*/3 and uu*/2.
        # Label 6 is retained and 7 omitted, both at the tie.
        t = {(i,)*4: G(6)*w[i] for i in (0, 6)}
        for i, j in product((1, 2, 3), repeat=2):
            p = G(6 if i == j else 0)-G(2)*u[i]*u[j].bar()
            t[pattern(i, j, s)] = p*w[j]
        for i, j in product((4, 5), repeat=2):
            t[pattern(i, j, b)] = G(3)*u[i]*u[j].bar()*w[j]
        check(error2(t, w, 6) == 77, "weighted tail")
        for anchor in range(4):
            check(recognizes(t, w, 5, 6, anchor=anchor), "anchor invariance")
        seen.add(tuple(sorted(t.items())))
    check(len(seen) == 49, "independent choices for two components")
    # Each modification must be refused by the entry test.
    original = pattern(1, 2, s)
    other = pattern(1, 2, CUTS[0])
    for key, value in [((1, 2, 3, 3), I), ((0,)*4, O), ((8,)*4, I),
                       (other, I), (original, O), (original, t[original]+J)]:
        check(not recognizes({**t, key: value}, w, 5, 6), "invalid completion")
    # A Hermitian matrix with the right trace but the wrong square.
    invalid = {(0,)*4: I, (1,)*4: I}
    check(not recognizes(invalid, [I]*2, 1, 2), "contractive but not idempotent")
    print("PASS weighted | 49 tensors x 4 anchors, squared tail 77 | 7 negative controls")


def phase_lift():
    # Remove site 1. Both cuts restrict to {0} on the remaining three sites.
    # One component restores site 1 on the row side, the other on the column side.
    w = [I, J, I, J]
    matrix = {(i, j): w[i]*w[j].bar() for block in [(0, 1), (2, 3)]
              for i, j in product(block, repeat=2)}
    z = {pattern(i, j, (0, 1) if i < 2 else (0,)): u for (i, j), u in matrix.items()}
    check(recognizes(z, [I]*4, 2, 2), "initial projection")
    count = 0
    for x in product(PHASES, repeat=4):
        y = {}
        for (i, k, l, j), u in z.items():
            y[i, l, j] = y.get((i, l, j), O)+x[k]*x[j].bar()*u
        expected = {(i, j, j): (x[i]*x[j].bar() if i < 2 else I)*u
                    for (i, j), u in matrix.items()}
        check(y == expected, "constant and conjugated components")
        check(error2(y, [I]*4, 2, 3) == 2, "pointwise equality")
        check(recognizes(y, [I]*4, 2, 2, 3, 2), "projection after contraction")
        count += 1
    # Varying only one edge of the rank-one all-ones projection
    # preserves Hermitian symmetry but destroys idempotence.
    bad = {(i, j, j): I for i, j in product(range(3), repeat=2)}
    bad[0, 1, 1], bad[1, 0, 0] = J, J.bar()
    check(error2(bad, [I]*3, 3, 3) == 2, "phase control error")
    check(not recognizes(bad, [I]*3, 1, 3, 3, 2), "inconsistent phase on one edge")
    print(f"PASS phases | {count} fourth-root vectors | both lifts and one rejected edge change")


def divergent_terms():
    # Two terms on site 0 versus the rest have singular parts that cancel.
    # Their one-site span is always span(e0,e1). A third term uses cut 01|23.
    tail = {pattern(i, j, (0, 1)): I for i, j in product((2, 3), repeat=2)}
    limit = {(0,)*4: G(2), (1,)*4: G(2), **tail}
    check(recognizes(limit, [I]*4, 3, 2) and error2(limit, [I]*4, 2) == 1, "limit")
    for n in (2, 7, 31, 101):
        # In units of 1/(2n) the two terms are -2n^2 e0 (e1)^3
        # and 2 (n e0 + e1) ((e0)^3 + n (e1)^3).
        a = {(0, 1, 1, 1): G(-2*n*n)}
        b = {(i, j, j, j): G(2*u*v) for i, u in enumerate((n, 1))
             for j, v in enumerate((1, n))}
        z = {idx: a.get(idx, O)+value for idx, value in b.items()}
        z.update({idx: G(n)*value for idx, value in tail.items()})
        check(error2(z, [I]*4, 2*n) == 1+Fraction(1, n*n), "convergence")
        check(not recognizes(z, [I]*4, 3, 2*n), "positive excess")
        qz = {idx: u for idx, u in z.items() if idx[0] < 2 and u != O}
        check(qz == {(0,)*4: G(2*n), (1,)*4: G(2*n), (1, 0, 0, 0): G(2)}, "cancellation")
        rest = {idx: u for idx, u in z.items() if idx[0] >= 2}
        check(error2(rest, [I]*4, 2*n) == 3, "loss after projection")
        check(recognizes(rest, [I]*4, 1, 2*n), "remaining block")
    print("PASS removal | 4 samples of a cancelling sequence | squared errors 1+1/n^2 -> 1")


if __name__ == "__main__":
    assignments()
    weighted()
    phase_lift()
    divergent_terms()
