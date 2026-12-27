"""Independent exact-integer checks for the forest and reversal theorems."""
from itertools import combinations, product
from math import prod
from pathlib import Path


def require(ok, detail):
    if not ok:
        raise ValueError(detail)


def dist(value, modulus):
    residue = value % modulus
    return min(residue, modulus - residue)


def finite_test(t, q, p, folded):
    """Try every position of the distinguished corners, pruning prefixes.

    The signed version permits all ratios modulo M at an odd base corner.
    The folded version uses the sign and parity reductions in Proposition 2.1.
    """
    P, Q = 1 << p, 1 << q
    M = P * Q
    stop = M // 2 + 1 if folded else M
    full = (1 << t) - 1

    def accepts(i, value):
        diagonal = i in (arm, full ^ arm)
        if folded:
            return abs(dist(value, M) - P * diagonal) <= P // Q
        return dist(value - P * diagonal, M) <= P // Q

    def grow(depth, values, evens):
        if depth == t:
            return not folded or evens >= bin(arm).count("1")
        reverse = (arm >> depth) & 1
        for ratio in range(1, stop):
            if folded and reverse and ratio % 2:
                continue
            new = [(v * ratio) % M for v in values]
            if all(accepts(i + len(values), y) for i, y in enumerate(new)):
                if grow(depth + 1, values + new,
                        evens + int(not reverse and ratio % 2 == 0)):
                    return True
        return False

    for arm in range(full + 1):
        if folded and 2 * bin(arm).count("1") > t:
            continue
        for x in range(1, stop, 2):
            if accepts(0, x) and grow(0, [x], 0):
                return True
    return False


def test_small_products():
    fixtures = [(2, 2, 2, True), (2, 3, 3, True),
                (3, 2, 2, False), (3, 2, 3, False), (3, 2, 4, True),
                (3, 3, 4, False), (4, 2, 3, False)]
    for t, q, p, feasible in fixtures:
        vals = [finite_test(t, q, p, mode) for mode in (False, True)]
        require(vals == [feasible] * 2, (t, q, p, vals))
    return len(fixtures)


def path_dp(gaps):
    # State records edge count, run count, and membership of the last gap.
    states = {(0, 0, False): 0}
    for length in gaps:
        nxt = {}
        for (m, runs, last), cost in states.items():
            for take in (False, True):
                key = (m + take, runs + (take and not last), take)
                score = cost + take * length
                nxt[key] = min(nxt.get(key, score), score)
        states = nxt
    return {(m, cap): min((cost for (size, runs, _), cost in states.items()
                           if size == m and runs <= cap), default=None)
            for m in range(len(gaps) + 1) for cap in range(len(gaps) + 1)}


def brute_line(gaps):
    # Complete graph, including all edges that skip intermediate sites.
    n = len(gaps) + 1
    edges = [(i, j, sum(gaps[i:j])) for i, j in combinations(range(n), 2)]
    best = {(m, cap): None for m in range(n) for cap in range(n)}
    for m in range(n):
        for chosen in combinations(edges, m):
            parts = [{v} for v in range(n)]
            touched = set()
            for u, v, _ in chosen:
                left = next(S for S in parts if u in S)
                right = next(S for S in parts if v in S)
                if left == right:
                    break
                left.update(right)
                parts.remove(right)
                touched.update((u, v))
            else:
                a = sum(len(S) > 1 for S in parts)
                require(a == len(touched) - m, "forest component identity")
                cost = sum(w for _, _, w in chosen)
                for cap in range(a, n):
                    old = best[m, cap]
                    best[m, cap] = min(cost, old) if old is not None else cost
    return best


def test_forests():
    tested = 0
    for gaps in ([2, 5, 2], [1, 1, 1, 1, 1], [2, 5, 1, 3, 8],
                 [10, 11, 10, 11, 10], [3, 2, 7, 5]):
        brute = brute_line(gaps)
        require(brute == path_dp(gaps), ("complete graph versus path", gaps))
        tested += len(brute)
    sample = brute_line([1, 9, 1])
    require(sample[2, 1] == 10 and sample[2, 2] == 2, "dropped rank cap")
    require(sample[0, 0] == 0 and sample[1, 0] is None, "empty cases")
    return tested


def matrix_rank(rows):
    # Eliminate over the rationals by cross multiplication.
    a = [row[:] for row in rows]
    rank = 0
    for col in range(len(rows[0])):
        pivot = next((j for j in range(rank, len(a)) if a[j][col]), None)
        if pivot is None:
            continue
        a[rank], a[pivot] = a[pivot], a[rank]
        for i in range(rank + 1, len(a)):
            c = a[i][col]
            if c:
                a[i] = [a[rank][col]*x - c*y
                        for x, y in zip(a[i], a[rank])]
        rank += 1
    return rank


def test_cuts():
    checked = 0
    for parts in (((0, 1), (2, 3), (4, 5)), ((0, 3, 5), (1, 2), (4,)),
                  ((0, 2, 3, 4), (1,), (5,))):
        # Pure three-group construction (1,4), (1,4), (16,1),
        # with common denominator 16. Zeros enforce equality inside groups.
        table = {}
        for bits in product(range(2), repeat=6):
            constant = all(len({bits[v] for v in g}) == 1 for g in parts)
            value = (4**(bits[parts[0][0]] + bits[parts[1][0]])
                     * (16, 1)[bits[parts[2][0]]]) if constant else 0
            target = 16 * (len(set(bits)) == 1)
            require(dist(value - target, 64) <= 4, "small product")
            table[bits] = value
        max_rank = 0
        for mask in range(64):
            left = {v for v in range(6) if mask & (1 << v)}
            matrix = [[0]*(1 << (6-len(left))) for _ in range(1 << len(left))]
            for bits, value in table.items():
                i = j = 0
                for v, bit in enumerate(bits):
                    if v in left:
                        i = i*2 + bit
                    else:
                        j = j*2 + bit
                matrix[i][j] = value
            splits = sum(bool(left.intersection(g)) and bool(set(g)-left)
                         for g in parts)
            rank = matrix_rank(matrix)
            require(rank == 1 << splits, ("flattening", mask, parts))
            max_rank = max(max_rank, rank)
            checked += 1
        require(max_rank == 1 << sum(len(g)>1 for g in parts), "CP sandwich")
    return checked


R, QEXP, H = 11, 334, 173
Q = 1 << QEXP
X = 1 << (QEXP + R)


def coefficients():
    # Read the printed hexadecimal numbers. All checks use their arithmetic.
    manuscript = Path(__file__).resolve().parents[1] / "main.tex"
    data = manuscript.read_text(encoding="utf-8").split(r"\begin{verbatim}")
    require(len(data) == 2, "missing or duplicated coefficient block")
    rows = data[1].split(r"\end{verbatim}")[0].strip().splitlines()
    require(len(rows) == R, "wrong number of coefficients")
    vals = [int(row, 16) for row in rows]
    require(min(vals) > 0 and all(v % 2 for v in vals), "nonpositive or even")
    require(prod(vals) * (X * X - 1) == X ** 12 - 1, "coefficient product")
    return vals


def fit(t, factors):
    # Each row is (numerator zero, numerator one, denominator exponent).
    roots = [((-1 if j == 0 else 1) * (X - 1), X + 1, H) for j in range(t)]
    extra = [(f, f, H) for f in factors[:9]]
    if t == 11:
        extra.extend((f, f, 0) for f in factors[9:])
    else:
        f = factors[9] * factors[10]
        extra.append((f, f, H))
    # Assign every available extra site to a distinct root.
    return [[root] + extra[j:j+1] for j, root in enumerate(roots)]


def middle():
    u = QEXP // 2
    return [[(1, Q, u)] for _ in range(R)] + [[(Q, 1, QEXP - u)] * R]


def contract(groups):
    rows = [row for g in groups for row in g]
    require(len(rows) == 2 * R and all(groups), "invalid site assignment")
    for a, b, d in rows:
        require(0 <= d <= H and max(abs(a), abs(b)) <= 1 << (H + d),
                "local height violation")
    p = sum(row[2] for row in rows)
    pairs = [tuple(prod(row[j] for row in g) for j in (0, 1)) for g in groups]
    values = [prod(items) for items in product(*pairs)]
    require(len(values) == 1 << len(groups) and all(values), "incomplete support")
    return values, p


def failures(values, p, b):
    P = 1 << p
    spacing = 1 << max(0, p - b)
    return sum(v % spacing != 0 or
               Q * dist(v - P * (i in (0, len(values)-1)), Q * P) > P
               for i, v in enumerate(values))


def test_arithmetic():
    f = coefficients()
    cases = [(fit(11, f), 3460), (middle(), 3674), (fit(12, f), 3806)]
    counts = []
    for groups, budget in cases:
        values, p = contract(groups)
        require(failures(values, p, budget) == 0, ("corner", budget))
        require(failures(values, p, budget - 1) > 0, ("grid too coarse", budget))
        # Alter just the zero-coordinate sign at the first site.
        a, b, d = groups[0][0]
        groups[0][0] = (-a, b, d)
        broken, q = contract(groups)
        require(failures(broken, q, budget) == 1, ("sign error escaped", budget))
        counts.append(len(values))
    f[-1] += 2
    broken, p = contract(fit(12, f))
    require(failures(broken, p, 3806) > 0, "changed multiplier escaped")
    return counts


def test_prices():
    r, q, e = R, QEXP, 2 * H - QEXP
    c, d = r * (r + 1) - 1, r * (e + 1) + 1
    need = 2 * (r + 1) + c + d + (c + r - 2) // (r - 1)
    require(need == 313 <= q, "window")
    require(((r-1)*(q+r+1), r*q, r*(q+r+1)) == (3460, 3674, 3806),
            "thresholds")
    require(pow(Q, r+1) > (1 << (2*r*H)) * pow(r+1, r+1), "counting")
    require(2 * Q**2 * (Q-1)**(r-2) > Q**r >= 1 << (2*(r-1)*H+r+3),
            "component size exclusion")
    gaps = [10, 11] * (r-1) + [10]
    W = min(sum(gaps[i:i+r-1]) for i in range(r+1))
    dp = path_dp(gaps)
    require(W == 105 and dp[r-1, 1] == W, "shortest group")
    rows = []
    for k in range(1, r+1):
        prices = [dp[r, k], W, dp[r-1, k]]
        for j, cost in ((r, prices[0]), (r-1, prices[-1])):
            require(cost == 10*j + max(0, (j-k+1)//2), ("price", k, j))
        require(prices[0] >= W >= prices[-1], "fixed cap monotonicity")
        rows.append(prices)
    optimum = [(min(column), 1 << (column.index(min(column)) + 1))
               for column in zip(*rows)]
    require(optimum == [(110, 2048), (105, 2), (100, 1024)], "rank reversals")
    return optimum


if __name__ == "__main__":
    print("Signed and folded residue tests:", test_small_products())
    print("Complete graph and path comparisons:", test_forests())
    print("Exact matrix ranks:", test_cuts())
    print("Exact nonzero corners by budget:", test_arithmetic())
    print("Optima (cost in tenths, rank):", test_prices())
    print("PASS including sign, multiplier, denominator and rank-cap controls")
