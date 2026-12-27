"""Exact certificates for the constructions and dimension counts in Section 7.

Only elementary integer and rational operations are used. These finite tests
do not decide the ranks of unrestricted inputs.
"""
from fractions import Fraction as F
from itertools import product
from math import comb, gcd, prod


def require(ok, name):
    if not ok:
        raise ArithmeticError(name)


def projections(u, v, w):
    require(2 <= u <= v <= w and 2*w <= u*v, "projection parameters")
    # All p entries have denominator 2*v*u*(u-1). Test both partial traces.
    frac = [s*w % v for s in range(v)]
    centered = [2*x - (v-gcd(v, w)) for x in frac]
    require(sum(centered) == 0 and max(map(abs, centered)) <= v, "centered fractional parts")
    den = 2*v*u*(u-1)
    p = []
    for i in range(u):
        row = []
        for s in range(v):
            diff = ((centered[s] if i < u-1 else 0) -
                    (centered[(s+1) % v] if i else 0))
            val = 2*w*(u-1) + u*diff
            require(0 <= val <= den, "diagonal range")
            row.append(val)
        p.append(row)
    for s in range(v):
        require(sum(p[i][s] for i in range(u)) == den*(((s+1)*w)//v-(s*w)//v),
                "integer block ranks")
        require(v*sum(p[i][(s-i) % v] for i in range(u)) == w*den, "second reduction")
    require(all(u*sum(row) == w*den for row in p), "first reduction")


def triples():
    cases = 0
    for u in range(2, 8):
        for v in range(u, 11):
            for w in range(v, u*v//2+1):
                projections(u, v, w)
                cases += 1
    projections(4, 9, 11)
    projections(8, 27, 91)
    projections(16, 81, 625)
    print(f"PASS triple projections | {cases} small triples plus powers 2,3,4 of (2,3,5)")


def trim(p):
    a = list(map(F, p))
    while a and a[-1] == 0:
        a.pop()
    return a


def sub(p, q):
    return trim([(p[i] if i < len(p) else 0)-(q[i] if i < len(q) else 0)
                 for i in range(max(len(p), len(q)))])


def times(p, q):
    result = [0]*(len(p)+len(q))
    for i, x in enumerate(p):
        for j, y in enumerate(q):
            result[i+j] += x*y
    return trim(result)


def gcd_poly(p, q):
    p, q = trim(p), trim(q)
    while q:
        while len(p) >= len(q):
            p = sub(p, times([0]*(len(p)-len(q))+[p[-1]/q[-1]], q))
        p, q = q, p
    return [a/p[-1] for a in p]


def degree_frames(entries, minors, change):
    # Use the six-by-five linear pencil X, in row order, at the 2,3,5 point.
    # Each entry and every vector below is a list of integer coefficients.
    def add(a, b):
        return sub(a, [-x for x in b])

    def dot(a, b):
        val = []
        for x, y in zip(a, b):
            val = add(val, times(x, y))
        return val

    def top_rank(vectors, degree, wanted):
        require(all(len(z) <= degree+1 for row in vectors for z in row), "degree bound")
        rows = [[F(z[degree]) if len(z) > degree else F(0) for z in row] for row in vectors]
        d = 0
        for j in range(len(rows[0])):
            for i in range(d, len(rows)):
                if rows[i][j]:
                    rows[i], rows[d] = rows[d], rows[i]
                    for k in range(d+1, len(rows)):
                        c = rows[k][j]/rows[d][j]
                        rows[k] = [x-c*y for x, y in zip(rows[k], rows[d])]
                    d += 1
                    break
        require(d == wanted, "leading independence")

    columns = [[[F(-b), F(a)] for a, b in zip(change[j], change[j+1])] for j in range(5)]
    W = []
    for i in range(2):
        rhs = [minors[c % 3] if c//3 == i else [] for c in range(6)]
        coords = [dot([[x[k]] if len(x) > k else [] for x in entries], rhs) for k in range(6)]
        solution = [[] for _ in range(5)]
        solution[4] = sub([], coords[5])
        for k in range(4, 0, -1):
            solution[k-1] = sub(times([0, 1], solution[k]), coords[k])
        require(all(dot(row, solution) == y for row, y in zip(zip(*columns), rhs)),
                "preimages of the moving line")
        W.append(solution)
    S = []
    for i, j in product(range(2), repeat=2):
        vec = [entries[3*j+c % 3] if c//3 == i else [] for c in range(6)]
        S.append([dot(col, vec) for col in columns])
    require(all(not add(x, y) for x, y in zip(S[0], S[3])), "one relation")
    require(all(not dot(x, y) for x in S for y in W), "annihilator identities")
    top_rank(W, 9, 2)
    top_rank(S[:3], 6, 3)
    print("PASS second moving space | two degree-9 preimages, three degree-6 annihilators")


def common_labels():
    triples = 0
    for u in range(2, 33):
        for g in range(1, u+1):
            if u % g:
                continue
            v = u+g
            n = u*v
            w = n-1
            K, R = n*w, n*w-u*g
            a = u*w//g
            P, Q = u*w*w//g, v*n*(u*u-1)//g
            require(2*(u*g-1) < w and a*g == u*w and
                    (a-1)*u*g == n*(u*u-1), "two frame balances")
            require(a+w == F(w*v, g) and n+a-1 == F(w*v, g) and
                    a-1 == F(v*(u*u-1), g), "two degree expansions")
            require(P == F(w*u*w, g) and Q == F(v*n*(u*u-1), g), "two costs")
            require(P+Q+1 > K and (g < u or P+Q+1 == 2*w*w), "one block exact")
            high, low = F(u, v*(u*u-1)), F(1, n)
            require((u*u-1)*high+u*g*low == 1 and
                    high*(u-F(1, u)) == u*low == F(1, v), "B is scalar")
            require(K*high/n-1 == F(g, v*(u*u-1)) and K*low/n-1 == -F(1, n),
                    "C projection constants")
            require(R == g*u*w + (u*u-1)*n and
                    F(u*u-1, u*u*w*w) < F(1, K) < F(1, w*w), "B projection constants")
            require(max(F(v*(u*u-1), R), F(u*w, R))/(u*w) == F(1, R),
                    "largest contracted B coefficient")
            for power in range(2, 10):
                dims = sorted((u**power, v**power, min(w**power, n**power-w**power)))
                require(2*dims[2] <= dims[0]*dims[1], "grouped powers including v=2u")
            triples += 1
    for K, R, P, Q, bound, ratio in ((30, 28, 50, 54, F(208, 7), F(49, 52)),
                                     (56, 52, 49, 48, F(388, 7), F(91, 97))):
        require(F(K*(P+Q), P+Q+1) == bound and R/bound == ratio, "displayed ratios")
        for m in range(1, 129):
            d = m*K//(1+P+Q)
            require(P*d+Q*d <= m*K-d and (P+Q)*(d+1) > m*K-d-1, "integer bound")
    print(f"PASS common labels | {triples} admissible triples, powers 2..9, ratios 49/52 and 91/97")


def pencil():
    # Coefficients in increasing degree, in row-major order.
    entries = [[1], [0, 0, 1], [0]*5+[1], [0, 1], [1, 0, 0, 1, 0, 2], [0]*4+[1]]
    a, b, c, d, e, f = entries
    minors = [sub(times(b, f), times(c, e)), sub(times(c, d), times(a, f)),
              sub(times(a, e), times(b, d))]
    require(gcd_poly(minors[1], minors[2]) == [1], "no common root in C")
    require(len(minors[0]) == 11, "full rank at infinity")
    for row in (entries[:3], entries[3:]):
        products = [times(x, y) for x, y in zip(row, minors)]
        require(all(sum(p[i] for p in products if i < len(p)) == 0
                    for i in range(max(map(len, products)))), "minor vector in the common kernel")
    # Recover all six monomials by a fixed invertible change of coordinates.
    m = [a, d, b, sub(sub(e, a), times([2], c)), f, c]
    require(m == [[0]*i+[1] for i in range(6)], "coefficient basis")
    for i in range(5):
        require(not sub(times(m[i], [0, 1]), m[i+1]), "linear pencil identity")
    # Right multiplication by a transposition is invertible and moves a zero into
    # the first entry of both coefficient matrices for this sample restriction.
    basis = [[int(i == j) for i in range(6)] for j in range(6)]
    change = [basis[0], basis[3], basis[1], [b-a-2*c for a, b, c in
              zip(basis[0], basis[4], basis[2])], basis[5], basis[2]]
    for j in range(5):
        constant, slope = [-z for z in change[j+1]], change[j]
        terms = [times(e, [x, y]) for e, x, y in zip(entries, constant, slope)]
        require(all(sum(q[i] for q in terms if i < len(q)) == 0 for i in range(7)), "full pencil")
        if j == 1:
            require(constant[0] == slope[0] == 0, "one linear restriction")
    degree_frames(entries, minors, change)
    print("PASS pencil | two minors coprime, top degree 10, six monomials, five linear kernel columns")


def frames():
    # Check the actual integer vectors in Lemma 7.16. A Toeplitz row
    # acts by a finite difference. All nonzero products have one degree.
    totals = 0
    for u in range(2, 13):
        for g in range(1, u):
            v = u+g
            p = (u*v-1)//g
            a, b = u*p, g*p
            require(v*a == u*(a+b) and b+1 <= u*v, "equal polynomial dimensions")
            for j in range(g):
                def value(c):
                    return (-1)**c * prod(c-i for i in range(v) if not j <= i <= j+u)
                entries = {c: (value(c), p*(j+u-c)) for c in range(j, j+u+1)}
                require(all(coef for coef, deg in entries.values()) and
                        entries[j][1] == a and entries[j+u][1] == 0, "two frame pivots")
                for row in range(u):
                    terms = [(comb(g, i)*entries[row+i][0], p*i+entries[row+i][1])
                             for i in range(g+1) if row+i in entries]
                    require(len({deg for coef, deg in terms}) == 1 and
                            sum(coef for coef, deg in terms) == 0, "kernel identity")
                    totals += 1

    # Multiply polynomial vectors of degree <a by the Toeplitz matrix.
    # Eliminate the square integer matrix over Q using sparse rows.
    tested = []
    for u, g in ((2, 1), (3, 1), (3, 2), (4, 2), (4, 3), (5, 3)):
        v = u+g
        p = (u*v-1)//g
        a, b = u*p, g*p
        pivots = {}
        for row in range(u):
            for out in range(a+b):
                vec = {(row+i)*a+out-p*i: F(comb(g, i)) for i in range(g+1)
                       if 0 <= out-p*i < a}
                while vec:
                    ix = min(vec)
                    factor = vec[ix]
                    if ix not in pivots:
                        pivots[ix] = {k: val/factor for k, val in vec.items()}
                        break
                    for k, val in pivots[ix].items():
                        val = vec.get(k, 0)-factor*val
                        if val:
                            vec[k] = val
                        else:
                            vec.pop(k, None)
        require(len(pivots) == v*a, "polynomial multiplication is invertible")
        tested.append(v*a)
    print(f"PASS kernel frames | {totals} row identities, full rational ranks {tested}")


def ranks():
    cases = 0
    comparisons = 0
    for u in range(2, 13):
        for g in range(1, u):
            v = u+g
            n = u*v
            w = n-1
            kmax, r, p = n*w, n*w-u*g, w//g
            for high, low in ((F(n, r), F(w, r)), (F(1, w), F(1, w))):
                a = high*(u-F(1, u)) + g*low
                b1, b0 = high*(u-F(1, u)), u*low
                require(a == F(1, u) and u*b1+g*b0 == 1 and
                        (u*u-1)*high+u*g*low == 1, "unit orbit")
                if low != high:
                    require(max(b1, b0)/(u*w) == F(1, r) and max(high, low)/n == F(1, r),
                            "sharp individual bound")
                else:
                    require(b1/(u*w) == F(u*u-1, u*u*w*w) and b0/(u*w) == F(1, w*w),
                            "pencil sectors")
            require(g*u*w+n*(u*u-1) == r and 2*u*g < w and u*w*p > kmax,
                    "dimension bounds")
            for power in range(2, 13):
                require(v**power <= min(w**power, n**power-w**power) <= n**power//2,
                        "all tested powers allow the complementary construction")
            cases += 1
            if u >= 10:
                continue
            f = g*u*w
            for k in range(kmax):
                lower = (u*w+g*k+v-1)//v
                upper = ((g*p+1)*k)//(p*v)
                require(lower > upper, "incompatible integer intervals")
                for h in {lower, upper}:
                    q = f-h
                    require((g*p*(kmax-k-q) <= k+u*p*q) == (h <= upper), "degree expansion")
                    # Clear the denominator K*u^2*w^2 of the projection bound.
                    lhs = kmax*(u*u*h+(k-h)*(u*u-1))-(1+k)*u*u*w*w
                    require(lhs == u*w*(v*h-g*k-u*w), "singleton expansion")
                comparisons += 1
    print(f"PASS opposite pairs | {cases} triples, sharp ranks K-u*g | {comparisons} degree conflicts")


def scaled():
    # The last three columns of the table in Theorem 7.17.
    for alpha, beta, bounds in ((F(6, 28), F(5, 28), (30, 28, 28)),
                                 (F(1, 5), F(1, 5), (30, 25, 30)),
                                 (F(2, 9), F(1, 6), (30, 30, 27))):
        require(3*alpha+2*beta == 1, "orbit weight")
        actual = ((3*alpha/2+beta)/15, max(3*alpha/2, 2*beta)/10, max(alpha, beta)/6)
        require(actual == tuple(F(1, d) for d in bounds), "three singleton ratios")

    # Linear combination of homogeneous inequalities, in the order (K,d,b,c,s,nj).
    # Build each bound independently and eliminate the last four variables.
    rows = [
        (0, -50, 4, 0, -50, 50),   # 10(d+s-nj) <= 3h-k <= 4b/5
        (0, 0, 0, 0, 3, -2),        # nj <= 3s/2
        (1, -1, -1, -1, -4, 0),    # fewest singleton terms
        (0, -5, 1, 0, 0, 0),       # b >= 5d
        (0, -9, 0, 1, 0, 0),       # c >= 9d
    ]
    weights = (4, 100, 25, 9, 25)
    vector = tuple(sum(x*w for x, w in zip(col, weights)) for col in zip(*rows))
    require(vector == (25, -495, 0, 0, 0, 0), "nonnegative certificate of 99d <= 5K")
    require(F(28, 30)*F(99, 94) == F(231, 235) and
            F(94, 99)*30-28 == F(16, 33), "proportional separation")

    count = 0
    for m in range(1, 25):
        n, w, K = 6*m, 5*m, 30*m*m
        require(3*m*n+m*(2*w) == 28*m*m, "common null space")
        for power in range(2, 13):
            require(min(w**power, n**power-w**power) >= (3*m)**power, "grouped powers")
        for s in range(K//4+1):
            j = (5*s)//(4*w)
            require(2*n*j <= 3*s and 4*w*(w-j-1) < 4*w*w-5*s <= 4*w*(w-j),
                    "four evaluation points")
            count += 1
    print(f"PASS proportional gap | 3 marginals, {count} cubic bounds, 99d <= 5K, ratio 231/235")


def matrix_spaces():
    counts = 0
    for n in range(2, 25):
        for d in range(1, n):
            h = n-d-1
            for l in range(1, d+1):
                for f in range(l, d+1):
                    deficit = l*(d-f)+(h+1)*f-l*h
                    require(deficit >= d, "common-kernel criterion")
                    counts += 1
    # Exhaust dimension choices in the elimination of the many-singleton case.
    checks = 0
    for u in range(2, 7):
        for delta in range(1, u):
            v = u+delta
            n = u*v
            w = n-1
            for s in range(u*delta, n*w):
                h, e = divmod(s, n)
                d = w-h
                for alpha, beta in product(range(u+1), range(v+1)):
                    g = v*alpha+u*beta
                    if g >= n:
                        continue
                    largest_z = min(h+1, (u-alpha)*(v-beta))
                    deficit = n*(largest_z-1)+g-n*alpha*beta
                    cost = alpha*v*w+beta*u*w+n*((u-alpha)*(v-beta)-largest_z)
                    require(n*w-cost == deficit, "cost expansion")
                    if deficit > s:
                        require(largest_z == h+1 and alpha*beta == 0 and e < g <= d,
                                "strict inequalities imply a common kernel")
                        require(alpha or beta > delta or h, "chosen annihilator rules out the cover")
                    checks += 1
    print(f"PASS matrix spaces | {counts} block counts, {checks} weighted cover inequalities")


if __name__ == "__main__":
    triples()
    pencil()
    frames()
    ranks()
    matrix_spaces()
    scaled()
    common_labels()
