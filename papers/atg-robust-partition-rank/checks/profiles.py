"""Independent exact finite checks for the approximation profiles in Sections 3, 4 and 6.

Run with python3 -I -B -O checks/profiles.py.  All arithmetic is integral
or rational.  No numerical eigensolver or other test suite is used.
"""
from fractions import Fraction as F
from itertools import combinations, product


def require(ok, label):
    if not ok:
        raise ArithmeticError(label)


def norm2(t):
    return sum(v * v for v in t.values())


def difference(a, b):
    return {k: a.get(k, 0) - b.get(k, 0) for k in a.keys() | b.keys()}


def cuts(p):
    return [s for k in range(1, p) for s in combinations(range(p - 1), k)]


def flatten(tensor, side):
    axes = set(side)
    rows, cols = {}, {}
    for idx in tensor:
        rows.setdefault(tuple(i for v, i in enumerate(idx) if v in axes), len(rows))
        cols.setdefault(tuple(i for v, i in enumerate(idx) if v not in axes), len(cols))
    a = [[0] * len(cols) for _ in rows]
    for idx, weight in tensor.items():
        u = rows[tuple(i for v, i in enumerate(idx) if v in axes)]
        v = cols[tuple(i for v, i in enumerate(idx) if v not in axes)]
        a[u][v] = weight
    return a


def transpose(a):
    return list(map(list, zip(*a)))


def matmul(a, b):
    bt = transpose(b)
    return [[sum(x*y for x, y in zip(row, col)) for col in bt] for row in a]


def trace(a):
    return sum(row[i] for i, row in enumerate(a))


def rank(a):
    a = [list(map(F, row)) for row in a]
    j = 0
    for k in range(len(a[0]) if a else 0):
        pivot = next((i for i in range(j, len(a)) if a[i][k]), None)
        if pivot is None:
            continue
        a[j], a[pivot] = a[pivot], a[j]
        for i in range(j + 1, len(a)):
            c = a[i][k] / a[j][k]
            if c:
                a[i] = [x-c*y for x, y in zip(a[i], a[j])]
        j += 1
    return j


def gram(tensor, side):
    a = flatten(tensor, side)
    if len(a) > len(a[0]):
        a = transpose(a)
    return matmul(a, transpose(a))


def check_spectrum(tensor, side, squares):
    # Newton identities determine the Gram spectrum including padded zeros.
    g = gram(tensor, side)
    require(len(squares) <= len(g), "spectrum size")
    power = g
    for n in range(1, len(g) + 1):
        require(trace(power) == sum(x**n for x in squares), f"Gram power {n} at {side}")
        if n < len(g):
            power = matmul(power, g)


def gram_bounded(t, side, limit):
    # Certify limit*I - G >= 0 exactly, including singular pivots.
    g = gram(t, side)
    a = [[F(limit*(i == j) - x) for j, x in enumerate(row)] for i, row in enumerate(g)]
    for i in range(len(a)):
        if a[i][i] < 0:
            return False
        if a[i][i] == 0:
            if any(a[i][i+1:]):
                return False
            continue
        for j in range(i+1, len(a)):
            c = a[j][i]/a[i][i]
            if c:
                for k in range(i+1, len(a)):
                    a[j][k] -= c*a[i][k]
    return True


def bounded_vectors():
    # An exact orthogonal eigenbasis and eight draws for a nondiagonal covariance.
    h = [[1, 1, 1, 1], [1, -1, 1, -1], [1, 1, -1, -1], [1, -1, -1, 1]]
    require(matmul(h, transpose(h)) == [[4*(i == j) for j in range(4)] for i in range(4)], "basis")
    for roots in ((3, 2, 1), (1, 1), (2, 1)):
        lam = [a*a for a in roots] + [0]*(4-len(roots))
        vectors = [[F(sum(row[j]*x*roots[j] for j, x in enumerate(sign)), 2) for row in h]
                   for sign in product((-1, 1), repeat=len(roots))]
        for v in vectors:
            squares = sorted((x*x for x in v), reverse=True)
            require(sum(squares) == sum(lam), "total mass")
            require(all(sum(squares[:k]) <= sum(lam[:k]) for k in range(1, 4)), "majorization")
            for cap in (F(1, 2), 1, 3, 6):
                require(sum(min(x, cap) for x in squares) >= sum(min(x, cap) for x in lam),
                        "capped mass")
        for i, j in product(range(4), repeat=2):
            expected = sum(F(h[i][k]*h[j][k]*lam[k], 4) for k in range(4))
            require(sum(v[i]*v[j] for v in vectors)/len(vectors) == expected, "second moment")
    print("PASS majorization | 3 rational ensembles, pointwise partial sums, 4 caps, full second moments")


def decoder():
    # Copy C^3. The three-site input is a sum across site 0 and site 2.
    q = [F(3, 5), F(4, 5), F(0)]
    p = [F(-4, 5), F(3, 5), F(0)]
    left = [[2, -1, 1], [3, 2, 0], [-1, 1, 4]]
    right = [[1, 3, -1], [-2, 1, 4], [2, 0, 3]]
    w = [3, 1, 2]
    pairs = list(product(range(3), repeat=2))
    z = {(i, j, l): q[i]*left[j][l] + right[i][j]*w[l] for i, j, l in product(range(3), repeat=3)}
    pullback = {(i, j): z[i, i, j] for i, j in pairs}
    require(rank(flatten(pullback, (0,))) == 3, "plain pullback must exceed budget")
    # M = diag(q_i^2). Its inverse vanishes in the kernel.
    correction = {(j, l): (sum(q[i]*z[i, j, l] for i in range(3))/q[j] if q[j] else 0)
                  for j, l in pairs}
    outcomes = []
    for sign in (1, -1):
        x = p[:2] + [F(sign)]
        require(sum(x[i]*q[i] for i in range(3)) == 0 and sum(a*a for a in x) == 2, "annihilator")
        cx = {(j, l): sum(x[i]*z[i, j, l] for i in range(3)) for j, l in pairs}
        require(rank(flatten(cx, (0,))) == 1, "surviving term")
        for keep in (0, 1):
            y = {(j, l): (correction[j, l] if j == keep else cx[j, l]/x[j]) for j, l in pairs}
            require(rank(flatten(y, (0,))) <= 2, "rank after correction")
            outcomes.append((q[keep]**2/2, y))
    require(sum(weight for weight, _ in outcomes) == 1, "probabilities")
    require(all(sum(weight*y[k] for weight, y in outcomes) == pullback[k] for k in pairs), "mean")
    slack = norm2(z) - sum(weight*norm2(y) for weight, y in outcomes)
    require(slack > 0, "strict energy slack")
    for t in (pullback, {(i, j): int(i == j) for i, j in pairs},
              {(i, j): i*j-i-2*j for i, j in pairs}):
        vt = {(i, i, j): t[i, j] for i, j in pairs}
        err = sum(weight*norm2(difference(t, y)) for weight, y in outcomes)
        require(norm2(difference(vt, z))-err == slack, "target independent slack")
    # A splitting with orthogonal ranges and trace cost 32/25 at its first slice.
    bad = {(i, 2*i+j, j): F([4, 3][i], 5) for i, j in product(range(2), repeat=2)}
    check_spectrum(bad, (0,), [F(32, 25), F(18, 25)])
    require(norm2(bad) - F(32, 25) == F(18, 25) < 1, "trace condition necessary")
    print(f"PASS decoding | raw rank 3, 4 outputs of rank <= 2, common slack {slack} | failed cap gives 18/25 < 1")


def alternating():
    # Suppress the normalizations 1/sqrt(6m) and 1/sqrt(12m).
    # Each entry of the split is obtained independently in two ways.
    contractions = 0
    for m in (1, 2, 3):
        t, s, crossed = {}, {}, {}
        for block in range(m):
            labels = list(range(3*block, 3*block+3))
            for i, j, k in product(labels, repeat=3):
                if len({i, j, k}) == 3:
                    t[i, j, k] = 1 if (j-i) % 3 == 1 else -1
            for i, j, k, l in product(labels, repeat=4):
                val = sum(t.get((p, i, j), 0)*t.get((p, k, l), 0) for p in labels)
                if val:
                    s[i, j, k, l] = val
                pair = int(i == k and j == l)-int(i == l and j == k)
                if pair:
                    crossed[i, j, k, l] = pair
        require(s == crossed and norm2(t) == 6*m and norm2(s) == 12*m, "alternating identities")
        for cut in cuts(3):
            check_spectrum(t, cut, [2]*(3*m))
        for cut in cuts(4):
            if len(cut) == 2 and cut != (0, 1):
                values = [4]*m+[1]*(8*m)
            else:
                values = [4]*(3*m)
            check_spectrum(s, cut, values)
        for draw in product(range(3), repeat=m):
            contracted = {i[1:]: val for i, val in s.items() if i[0] % 3 == draw[i[0]//3]}
            require(norm2(contracted) == 4*m, "contracted norm")
            for side, values in (((0,), [2, 2]*m), ((1,), [2, 1, 1]*m), ((2,), [2, 1, 1]*m)):
                check_spectrum(contracted, side, values)
            contractions += 1
    print(f"PASS alternating split | m=1,2,3, seven cuts, {contractions} draws, 3m -> 2m, error drop 1/3")


def crossing():
    pairings = [(0, 1), (0, 2)]
    t, z = {}, {}
    for b, side in enumerate(pairings):
        for i, j in product(range(2), repeat=2):
            key = tuple(2*b + (i if k in side else j) for k in range(4))
            t[key] = 3 if i == j else 1
            z[key] = 2
    require(norm2(t) == 40 and norm2(difference(t, z)) == 8, "two-term error")
    errors = []
    for side in cuts(4):
        if len(side) != 2:
            squares = [10]*4
        elif side in pairings:
            squares = [16, 4, 9, 9, 1, 1]
        else:
            squares = [9, 9, 1, 1]*2
        check_spectrum(t, side, squares)
        errors.append(40-sum(sorted(squares, reverse=True)[:2]))
    require(min(errors) == 15, "one-cut minimum")
    print(f"PASS matrix blocks | squared error 8, all one-cut rank-two errors {errors}")


def profile_table(amplitudes, sizes):
    atoms = [(e, i) for e, d in enumerate(sizes) for i in range(d)]
    best = []
    for r in range(min(sizes)+1):
        choices = []
        for selected in combinations(atoms, r):
            left = {x: a for x, a in amplitudes.items() if all(x[e] != i for e, i in selected)}
            choices.append((norm2(left), selected))
        best.append(min(choices))
    return best


def trees():
    path = {(i, j): (3 if i == 0 else 1)*(3 if j == 0 else 1)
            for i, j in product(range(3), repeat=2)}
    full = {(i, (i, j), j): a for (i, j), a in path.items()}
    tails = (11, 2, 1, 0)
    exact = [min(tails[j]*tails[r-j] for j in range(r+1)) for r in range(4)]
    require(exact == [v for v, _ in profile_table(path, [3, 3])] == [121, 22, 4, 0], "path")
    for side in cuts(3):
        sq = [81, 9, 9, 9, 9, 1, 1, 1, 1] if side == (1,) else [99, 11, 11]
        check_spectrum(full, side, sq)

    # Sites 0,1,2 share j. Sites 2,3 share k. Sites 3,4 share l.
    f = [[2, -1, 0], [1, 2, 1], [3, -2, 1]]
    g = [[1, 1, 2], [2, -1, 2], [-1, 1, 0]]
    amp = {(j, k, l): f[j][k]*g[k][l] for j, k, l in product(range(3), repeat=3)}
    def embed(a):
        return {(j, j, (j, k), (k, l), l): v for (j, k, l), v in a.items() if v}

    table = profile_table(amp, (3, 3, 3))
    values = [v for v, _ in table]
    full = embed(amp)
    # An independent rank-one lower certificate on each of the 15 flattenings.
    for side in cuts(5):
        require(gram_bounded(full, side, values[0]-values[1]), "rank-one lower certificate")
    edge_cuts = [(0,), (0, 1, 2), (4,)]
    for err, selected in table:
        remaining = dict(amp)
        for edge, value in selected:
            part = {k: remaining.pop(k) for k in list(remaining) if k[edge] == value}
            require(rank(flatten(embed(part), edge_cuts[edge])) <= 1, "one product per value")
        require(norm2(embed(remaining)) == err, "witness error")
    # Pull a leaf through two independent signs in the complement of (3,4,0).
    for sign in (-1, 1):
        weights = [F(16, 25), F(9, 25), F(sign)**2]
        reduced = {(j, k): sum(weights[l]*amp[j, k, l]**2 for l in range(3))
                   for j, k in product(range(3), repeat=2)}
        atoms = list(product(range(2), range(3)))
        for r in (0, 1, 2):
            draw_err = min(sum(v for k, v in reduced.items() if all(k[e] != i for e, i in selected))
                           for selected in combinations(atoms, r))
            require(draw_err >= values[r+1], "pointwise leaf reduction")
    print(f"PASS trees | path {exact} | correlated 5-site profile {values}, all 15 rank-one Gram bounds")

    cycle = {((i, k), (i, j), (j, k)): 1 for i, j, k in product(range(2), repeat=3)}
    for side in cuts(3):
        check_spectrum(cycle, side, [2]*4)
    require(norm2(cycle)-2 == 6 and sum(k[0][0] != 0 for k in cycle) == 4, "cycle gap")
    print("PASS cycle | triangle rank-one error 6, deletion prediction 4 rejected")


def star():
    t = {(0, 0, 0): 3, (0, 1, 1): 2, (1, 0, 2): 1}
    optimum = {k: v for k, v in t.items() if k[0] == 0}
    competitor = {k: v*(1 if k[0] == 0 else 2) for k, v in t.items() if k[1] == 0}
    ratios = []
    for site, label in product(range(2), repeat=2):
        covered = {k for k in t if k[site] == label}
        loss = sum(t[k]**2 for k in optimum.keys()-covered)
        gain = sum(t[k]**2 for k in covered-optimum.keys())
        if loss:
            ratios.append(F(gain, loss))
    require(max(ratios) == F(1, 4), "exchange ratio")
    for side, sq in zip(cuts(3), ([13, 1], [10, 4], [9, 4, 1])):
        check_spectrum(t, side, sq)
    delta = norm2(difference(t, competitor))-norm2(difference(t, optimum))
    require(rank(flatten(competitor, (1,))) == 1 and delta == 4, "star excess")
    require(norm2(difference(competitor, optimum)) == 8, "star equality")
    # A three-partite star with 3 labels per leaf, exhaust all deletion sets of size <= 3.
    labels = [(0, 0, 0), (0, 1, 1), (1, 1, 2), (1, 2, 0), (2, 0, 2)]
    costs = {x: 1 for x in labels}
    counts = [v for v, _ in profile_table(costs, [3, 3, 3])]
    require(counts == [5, 3, 1, 0], "star cover counts")
    print(f"PASS stars | ratio 1/4, sharp constant 1/2, excess 4, distance squared 8 | cover profile {counts}")


if __name__ == "__main__":
    bounded_vectors()
    decoder()
    alternating()
    crossing()
    trees()
    star()
