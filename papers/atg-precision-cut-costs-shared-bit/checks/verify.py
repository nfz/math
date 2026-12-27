"""Finite checks for Precision and cut costs for one shared bit.

No local data or third-party packages. All certificate decisions use integers
or fractions. Floating-point integration is a separate check of the examples.
"""
from fractions import Fraction as F
from itertools import combinations, combinations_with_replacement, product
from math import atan2, cos, dist, floor, gcd, isqrt, pi, sin, sqrt


def require(test, message):
    if not test:
        raise ArithmeticError(message)


def centered(x, period):
    return (x + period // 2) % period - period // 2


def ceildiv(x, y):
    return -((-x) // y)


def interval_hits(a, b, c, target, period, limit):
    """Integers i in [a,b] with |c*i - target - period*j| <= limit.

    Center the slope, flipping the target if needed. For each possible
    interval number j, integer i exists iff period*j + target is within
    limit of a multiple of c. Recurse on j with a smaller period, then
    take all i in the clipped interval. The intervals are disjoint.
    """
    if a > b:
        return
    if 2 * limit >= period - 1:
        yield from range(a, b + 1)
        return
    c = centered(c, period)
    if c < 0:
        c, target = -c, -target
    if not c:
        if abs(centered(target, period)) <= limit:
            yield from range(a, b + 1)
        return
    low = ceildiv(a * c - target - limit, period)
    high = (b * c - target + limit) // period
    for j in interval_hits(low, high, period, -target, c, limit):
        mid = j * period + target
        left = max(a, ceildiv(mid - limit, c))
        right = min(b, (mid + limit) // c)
        yield from range(left, right + 1)


def test_intervals():
    trials = 0
    for mod in range(1, 24):
        for c, t, l in product(range(-mod, mod + 1), (-9, 0, 4), range(1 + mod // 2)):
            got = list(interval_hits(-12, 8, c, t, mod, l))
            ref = [i for i in range(-12, 9) if
                   any(abs(c * i - t - j * mod) <= l
                       for j in ((c * i - t) // mod, (c * i - t) // mod + 1))]
            require(got == ref, "integer interval enumeration failed")
            trials += 1
    return trials


def proportional(q, relative=False):
    Q = 1 << q
    S = Q // 2
    M, P = S**2, S**3
    R, K = P**2, P * Q
    L = isqrt(R // 5000) if relative else P // Q
    n0 = ceildiv(K, P + 2 * L)
    if not relative:
        require(n0 == Q - 1 and 2 * M < Q**2, "entrywise bound")
    triples = leaves = small = signs = 0
    for n in range(n0, min(M, L, (R + L) // K) + 1):
        ulist = None
        for m in range(1, 1 + (R + L) // (K * n)):
            radius = L // n
            low = ceildiv(m * K - radius, n)
            high = min(R // (n * n), (m * K + radius) // n)
            for w in range(low, high + 1):
                k = n * w - m * K
                if not k:
                    continue
                triples += 1
                if ulist is None:
                    umax = R // n**3
                    ulist = list(interval_hits(-umax, umax, n**3, P, K, L))
                    require(all(u and abs(centered(n**3 * u - P, K)) <= L
                                for u in ulist), "invalid second diagonal")
                cap = min(R // w, n * L // abs(k))
                for u in ulist:
                    leaves += 1
                    step = (w // gcd(w, u))**2
                    if step > cap:
                        continue
                    small += 1
                    for h0 in range(step, cap + 1, step):
                        for h in (h0, -h0):
                            signs += 1
                            require(h * u**2 % w**2 == 0, "wrong step")
                            require(abs(centered(h * w - P, K)) > L,
                                    ("surviving candidate", m, k, n, w, u, h))
    return triples, leaves, small, signs


def exceptional():
    Q, M, P = 256, 128**2, 128**3
    K, budget = Q * P, P**2 // 5000
    require(2 * M**2 < 5000 * (2 * Q)**2 and M**2 < 5000 * Q**2, "edge budget")
    lower = isqrt(Q**2 * 5000 - M**2 // 2 - 1) + 1
    triples = columns = survivors = 0
    for U in range(lower, 1 + M):
        for sigma in (-1, 1):
            for v in interval_hits(1, M, U**2, sigma * P, K, isqrt(budget)):
                triples += 1
                d = centered(v * U**2 - sigma * P, K)
                left = budget - d**2
                candidates = list(interval_hits(1, M, v * U, 0, K, isqrt(left)))
                columns += len(candidates)
                for x, y in combinations_with_replacement(candidates, 2):
                    r = centered(v * x * y, K)
                    s = centered(v * U * y, K)
                    t = centered(v * U * x, K)
                    if r*r + s*s + t*t > left:
                        continue
                    survivors += 1
                    require(U * r == x * s == y * t, ("nonzero edge", U, v, x, y))
    return lower, triples, columns, survivors


def relative_grid():
    u, budget, Q, T = F(1, 70), F(1, 5000), 256, 1 << 15
    quantum = F(Q, T)
    require(budget < u*u and 64 * (1 + 2*u) < Q, "entry bound")
    require((1-u)**2 > budget / 2 and (1+u)**2 + budget / 2 < 2, "minor bounds")
    require(budget / 2 < quantum and (1+u) * u + budget / 2 < 2 * quantum, "grid")
    small = (quantum - budget / 2) / (1 + u)
    large = (quantum + budget / 2) / (1 - u)
    require(4 * small**2 > budget, "support")
    require(1 < T * small**2 / (1+u) < 2 < T * large**2 / (1-u) < 3, "Y bounds")
    radius = floor(T * u)
    possible = []
    for A in range(T - radius, T + radius + 1):
        X = isqrt(2 * A)
        if X * X == 2 * A:
            possible.append((A, X))
            for eps in (-1, 1):
                require((eps * 4 - Q * T) % X != 0, "diagonal divisibility")
    require(possible == [(32768, 256)], "unexpected integer square")
    return 2 * radius + 1


def triangle_witnesses():
    tested = 0
    for q in range(2, 9):
        Q, h = 1 << q, (q + 1) // 2
        for wires, H, V in (
            (2, 0, [(1, 1)] * 3),
            (1, h, [(F(1, 2**h), 2**(q-h)), (2**h, F(1, 2**(q-h))), (1, 1)]),
            (0, q, [(F(1, Q), 1), (1, Q), (Q, F(1, Q))])
        ):
            require(all(abs(x) <= 2**H and (x * 2**H).denominator == 1
                        for pair in V for x in pair), "height")
            T, errors = 1, []
            for i, j, k in product(range(2), repeat=3):
                z = F(V[0][i] * V[1][j] * V[2][k])
                if (wires and j != k) or (wires == 2 and i != j):
                    z = F(0)
                T = max(T, z.denominator)
                diff = int(i == j == k) - z
                errors.append(diff - Q * round(diff / Q))
                tested += 1
            require(T == Q**(2-wires) and max(map(abs, errors)) <= F(1, Q), "triangle")
            if q == 8:
                require(sum(e*e for e in errors) <= F(1, 5000), "Frobenius")
    return tested


def partitions(n):
    if n == 0:
        yield ()
        return
    bit = 1 << (n - 1)
    for parts in partitions(n - 1):
        yield parts + (bit,)
        for j, block in enumerate(parts):
            yield parts[:j] + (block | bit,) + parts[j + 1:]


def embedded(blocks, Q):
    # Dictionary of nonzero coordinates of T*Z.
    T = Q**(len(blocks)-1)
    entries = {0: T}
    for block in blocks[:-1]:
        entries.update({key | block: x * Q for key, x in entries.items()})
    entries.update({key | blocks[-1]: x // T for key, x in entries.items()})
    return entries, T


def admissible(entries, n, T, Q):
    full = (1 << n) - 1
    return all(abs(centered(entries.get(i, 0) - T * (i in (0, full)), T*Q)) * Q <= T
               for i in range(full + 1))


def rank(entries, side):
    # Sparse, fraction-free elimination on rows of the flattening.
    rows, pivots = {}, {}
    for key, x in entries.items():
        if x:
            rows.setdefault(key & side, {})[key & ~side] = x
    for row in rows.values():
        while row:
            p = min(row)
            if p not in pivots:
                pivots[p] = row
                break
            other = pivots[p]
            reduced = {}
            for j in row.keys() | other.keys():
                v = row.get(j, 0) * other[p] - row[p] * other.get(j, 0)
                if v:
                    reduced[j] = v
            row = reduced
    return len(pivots)


def rank_checks():
    count = cuts = 0
    for n in range(2, 8):
        for blocks in partitions(n):
            count += 1
            entries, T = embedded(blocks, 256)
            require(admissible(entries, n, T, 256), "entrywise construction")
            for side in range(1, 1 << (n-1)):
                splits = sum(bool(g & side) and bool(g & ~side) for g in blocks)
                require(rank(entries, side) == 2**splits, "cut rank")
                cuts += 1
    # The perturbation is invisible to the error test but breaks separability.
    z, T = embedded((1, 6), 256)
    require(rank(z, 1) == 1, "initial cut")
    z[2] = 256 * T
    require(admissible(z, 3, T, 256) and rank(z, 1) == 2, "rank mutation escaped")
    z[0] += T
    require(not admissible(z, 3, T, 256), "residual mutation escaped")
    return count, cuts


def geometry(points, rectangle=False):
    # Integrate the actual log ranks over intervals of fixed projection order.
    n = len(points)
    angles = {0.0, pi}
    for (x, y), (a, b) in combinations(points, 2):
        angles.add((atan2(y - b, x - a) + pi / 2) % pi)
    angles = sorted(angles)
    best = [float("inf")] * n
    for blocks in partitions(n):
        entries, _ = embedded(blocks, 256)
        total = 0.
        for lo, hi in zip(angles, angles[1:]):
            mid = (lo + hi) / 2
            order = sorted(range(n), key=lambda i: points[i][0]*cos(mid) + points[i][1]*sin(mid))
            mask = 0
            for i, j in zip(order, order[1:]):
                mask |= 1 << i
                dx, dy = (b - a for a, b in zip(points[i], points[j]))
                r = rank(entries, mask)
                require(r and r & (r - 1) == 0, "nonbinary rank")
                total += (r.bit_length()-1) * (dx*(sin(hi)-sin(lo)) + dy*(cos(lo)-cos(hi))) / 2
        best[len(blocks)-1] = min(best[len(blocks)-1], total)
    lengths = [float("inf")] * n
    winning_edges = []
    for size in range(n):
        for edges in combinations(list(combinations(range(n), 2)), size):
            labels = list(range(n))
            for i, j in edges:
                a, b = labels[i], labels[j]
                if a == b:
                    break
                labels = [a if label == b else label for label in labels]
            else:
                total = sum(dist(points[i], points[j]) for i, j in edges)
                lengths[n-size-1] = min(lengths[n-size-1], total)
                if rectangle and size == 2 and abs(total - 2) < 1e-12:
                    winning_edges.append(edges)
    expected = [3.2, 2, 1, 0] if rectangle else list(reversed(range(n)))
    require(len(expected) == n and all(abs(x - y) < 1e-12 for x, y in zip(lengths, expected)),
            "forest lengths")
    if rectangle:
        require(winning_edges == [((0, 1), (2, 3))], "short-side forest")
    return best


def main():
    print("Interval cross-checks", test_intervals())
    expected = [(0, 0), (1, 0), (1, 2), (7, 7), (53, 92), (263, 837), (1068, 6635)]
    for q in range(2, 9):
        actual = proportional(q)
        require(actual == expected[q-2] + (0, 0), ("pointwise enumeration", q, actual))
        print("Pointwise", q, actual)
    common, edges = proportional(8, True), exceptional()
    require(common == (3911, 97530, 12, 184), ("relative enumeration", common))
    require(edges == (13910, 8999, 12865, 55), ("exceptional enumeration", edges))
    print("Relative", common, edges, "diagonals", relative_grid())
    require(triangle_witnesses() == 168, "empty or incomplete witness list")
    counts = rank_checks()
    require(counts == (1154, 62446), ("coverage", counts))
    print("Partitions and cuts", counts, "both mutations detected")
    for points, goal in [([(0, 0), (1, 0), (0.5, sqrt(3) / 2)], [1.5, 1, 0]),
                         ([(0, 0), (1, 0), (1, 1), (0, 1)], [2, 1 + sqrt(2)/2, 1, 0])]:
        costs = geometry(points)
        require(all(abs(x - y) < 1e-12 for x, y in zip(costs, goal)), "projection integral")
        print("Integrated costs", costs)
    rectangle = geometry([(0, 0), (1, 0), (1, 1.2), (0, 1.2)], rectangle=True)
    require(abs(rectangle[1] - (11 + sqrt(61))/10) < 1e-12, "rectangle integral")
    print("Rectangle costs", rectangle)
    print("PASS")


if __name__ == "__main__":
    main()
