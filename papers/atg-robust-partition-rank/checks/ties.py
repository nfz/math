"""Finite checks of the phase and sharpness arguments of Section 5.

The only complex operations are Gaussian integer sums, conjugations and
products by fourth roots of unity. Integer sizes here stay below 2**53.
The other tests use Python integers and fractions.
"""
from fractions import Fraction as F
from itertools import combinations, product


def require(ok, label):
    if not ok:
        raise ArithmeticError(label)


def size(z):
    return int(z.real)**2 + int(z.imag)**2


def canonical(mask, arity):
    # Choose the numerically smaller side, always away from the last site.
    return min(mask, ((1 << arity)-1) ^ mask)


def without(mask, site, arity):
    low = (1 << site)-1
    compressed = (mask & low) | ((mask >> (site+1)) << site)
    return canonical(compressed, arity-1)


def cut_counts():
    counts = []
    for p in range(4, 10):
        cuts = list(range(1, 1 << (p-1)))
        smaller = {s: [without(s, v, p) for v in range(p)] for s in cuts}
        scores = []
        for a, b in combinations(cuts, 2):
            costs = [1 if not i or not j else 2*int(i == j)
                     for i, j in zip(smaller[a], smaller[b])]
            scores.append(sum(costs))
        require(max(scores) == 3, f"merger count at {p}")
        counts.append(len(scores))
    print(f"PASS cuts | orders 4..9, {sum(counts)} pairs | max deletions plus twice mergers = 3")


def reverse(idx):
    a, b = sorted(set(idx))
    return tuple(b if k == a else a for k in idx)


def linear_loss2(tensor, dropped=None):
    # Twice the real orthogonal squared distance. If dropped is specified
    # compute the phase-averaged prediction before doing any contractions.
    loss = 0
    for idx, a in tensor.items():
        distinct = len(set(idx))
        left = idx if dropped is None else idx[:dropped]+idx[dropped+1:]
        if distinct == 1:
            loss += 2*int(a.imag)**2
        elif distinct >= 3:
            loss += (2 if len(set(left)) >= 3 else 1)*size(a)
        elif len(set(left)) == 1:
            loss += size(a)
        else:
            r = reverse(idx)
            if idx < r:
                loss += size(a-tensor[r].conjugate())
    return loss


def contract(t, site, phases):
    out = {}
    for idx, z in t.items():
        key = idx[:site]+idx[site+1:]
        out[key] = out.get(key, 0) + phases[idx[site]]*phases[key[-1]].conjugate()*z
    return out


def conflict(t):
    # Use just Hermitian two-label patterns, whose size equals the
    # actual cut-row energy at the last (anchor) site.
    rows = {}
    for idx, value in t.items():
        if len(set(idx)) != 2:
            continue
        require(value == t[reverse(idx)].conjugate(), "off-diagonal symmetry")
        cut = tuple(i for i, x in enumerate(idx) if x != idx[-1])
        row = rows.setdefault(idx[-1], {})
        row[cut] = row.get(cut, 0) + size(value)
    return sum(sum(row.values())**2 - sum(v*v for v in row.values()) for row in rows.values())


def phases():
    roots = (1, 1j, -1, -1j)
    draws = list(product(roots, repeat=3))
    checked = 0
    for p in (3, 4, 5):
        dense, structured = {}, {}
        for idx in product(range(3), repeat=p):
            a = sum((k+2)*x for k, x in enumerate(idx))
            b = sum((k+1)**2*x for k, x in enumerate(idx))
            dense[idx] = (a % 7 - 3) + (b % 5 - 2)*1j
            if len(set(idx)) == 2:
                structured[idx] = dense[idx] if idx < reverse(idx) else dense[reverse(idx)].conjugate()
        averaged = 0
        for v in range(p):
            actual_loss = 0
            for x in draws:
                actual_loss += linear_loss2(contract(dense, v, x))
                if p >= 4:
                    averaged += conflict(contract(structured, v, x))
                checked += 1
            require(actual_loss == len(draws)*linear_loss2(dense, dropped=v), "phase orthogonality")
        if p >= 4:
            require(conflict(structured) > 0 and averaged >=
                    (p-3)*len(draws)*conflict(structured), "sum over cut variances")
    print(f"PASS phase bounds | {checked} site/draw pairs | exact linear loss and conflict inequalities")


def distance2(a, b):
    return sum((a.get(key, 0)-b.get(key, 0))**2 for key in a.keys() | b.keys())


def lift(v, side):
    return {tuple(i if k in side else j for k in range(4)): v[i]*v[j]
            for i, j in product(v, repeat=2)}


def plus(a, b):
    return {key: a.get(key, 0)+b.get(key, 0) for key in a.keys() | b.keys()}


def sharpness():
    # Scale the tensor by 1+l^2 for the two crossing cuts.
    for l in (1, 2, 3, 10, 100, 1000):
        n = 1+l*l
        s = F(1, n)
        a = lift({0: l, 2: 1}, (0, 1))
        b = lift({1: l, 2: 1}, (0, 2))
        z = plus(a, b)
        d = {(i,)*4: n for i in range(3)}
        p = plus(a, {(1,)*4: n})
        require(F(distance2(z, d), n*n)-1 == 2*s*s, "fourth-order excess")
        require(F(distance2(p, d), n*n) == 1 and F(distance2(z, p), n*n) == 2*s, "upper witness")
        for side in ((0, 1), (0, 2)):
            discarded = sum(x*x for key, x in z.items() if len(set(key)) == 2 and
                            tuple(i for i, v in enumerate(key) if v != key[-1]) != side)
            require(F(discarded, n*n) == 2*s*(1-s), "necessary omitted edge")
        # The exact squared distance is 2s^2+1+s-sqrt(1-2s+5s^2).
        # Compare by squaring nonnegative sides, without rounding radicals.
        disc = 1-2*s+5*s*s
        require((1+s+2*s*s-2*s)**2 <= disc <= (1+s+2*s*s-2*s*(1-s))**2,
                "radical between the two witnesses")
    print("PASS fourth-root obstruction | 6 rational scales through s=1/1000001, two crossing cuts")


def overlap():
    counts = 0
    for cuts, d, q in ((3, 3, 2), (3, 7, 2), (3, 7, 3), (7, 5, 4)):
        # Every assignment produces a direct sum of constant off-diagonal blocks.
        best = 0
        for assignment in product(range(cuts), repeat=d):
            spectrum = []
            for k in range(cuts):
                h = assignment.count(k)
                if not h:
                    continue
                if k < q:
                    spectrum.extend([q+h-1]+[q-1]*(h-1))
                else:
                    spectrum.extend([q]*h)
            require(len(spectrum) == d and sum(spectrum) == d*q, "total trace")
            best = max(best, sum(sorted(spectrum, reverse=True)[:q]))
            counts += 1
        delta = F(q*(q-1), d)
        require(best == q*q+d-q and 2*q+delta-F(2*best, d) == 2*(q-1)-delta,
                "exact distance over every assignment")
    print(f"PASS uniform overlap | {counts} assignments, q=2,3,4 | exact minimum distances")


if __name__ == "__main__":
    cut_counts()
    phases()
    sharpness()
    overlap()
