"""Exact finite tests for the diagonal, Walsh construction and network example."""

from fractions import Fraction as F
from itertools import combinations, combinations_with_replacement, product
from math import comb, factorial, gcd, log2, prod


def check(ok, why):
    if not ok:
        raise ValueError(why)


def rank(rows):
    """Integer elimination with gcd normalization preserves rational rank."""
    pivots = {}
    for row in rows:
        a = {i: x for i, x in enumerate(row) if x}
        while a:
            i = min(a)
            if i not in pivots:
                pivots[i] = a
                break
            b = pivots[i]
            x, y = a[i], b[i]
            w = {j: y * a.get(j, 0) - x * b.get(j, 0)
                 for j in a.keys() | b.keys()}
            content = gcd(*w.values()) or 1
            a = {j: v // content for j, v in w.items() if v}
    return len(pivots)


def exponents(n, v=4):
    if v == 1:
        yield (n,)
        return
    for i in range(n + 1):
        for rest in exponents(n - i, v - 1):
            yield (i,) + rest


def add(a, b):
    return tuple(x + y for x, y in zip(a, b))


def products_at_depth(slices, degree, j, distinct):
    mons = list(exponents(degree))
    choose = combinations if distinct else combinations_with_replacement
    for indices in choose(range(len(slices)), j):
        poly = {(0, 0, 0, 0): 1}
        for i in indices:
            new = {}
            for a, v in poly.items():
                for b, w in slices[i].items():
                    c = add(a, b)
                    new[c] = new.get(c, 0) + v * w
            poly = new
        for shift in exponents(degree - 2 * j):
            shifted = {add(key, shift): c for key, c in poly.items()}
            yield [shifted.get(t, 0) for t in mons]


def depth_sum(slices, degree, distinct):
    return sum(rank(products_at_depth(slices, degree, j, distinct))
               for j in range(1, degree // 2 + 1))


def lattice_minors():
    # m=2, s=1, d=2, A=M=6 and Z_i=(i+1)(x+2y)/6, i=0,1.
    # Coefficient arrays are indexed by the exponent of y.
    A = M = 6
    slices = [(1, 2), (2, 4)]
    generators = []
    for j in range(3):
        for indices in combinations_with_replacement(range(2), j):
            poly = [1]
            for idx in indices:
                x, y = slices[idx]
                poly = [x*a+y*b for a,b in zip(poly+[0], [0]+poly)]
            for shift in range(3-j):
                column = [0]*shift+poly+[0]*(2-j-shift)
                generators.append((j, column))
    depth_sum = sum(rank(c for j,c in generators if j >= h) for h in (1,2))
    check(depth_sum == 3, "linear form depth")
    scaled_minors = []
    for minor in combinations(generators, 3):
        (i,a),(j,b),(k,c) = minor
        det = sum(a[l]*(b[(l+1)%3]*c[(l+2)%3]-b[(l+2)%3]*c[(l+1)%3])
                  for l in range(3))
        value = F(det*(A*M)**depth_sum, (A*M)**(i+j+k))
        check(value.denominator == 1, "maximal minor divisibility")
        scaled_minors.append(value.numerator)
    check(len(scaled_minors) == 120 and gcd(*scaled_minors) == 1, "index equality")
    print("All 120 maximal minors, lattice index:", (A*M)**depth_sum)


def check_flags():
    # Rows 0,1 are the first site. Columns 0,1 are the second.
    mons = [(1, 0, 1, 0), (1, 0, 0, 1), (0, 1, 1, 0), (0, 1, 0, 1)]
    diagonal = [[1, 0, 0, 0], [0, 0, 0, 1]]
    integer = [[1, 1, 0, -2], [2, 0, -1, 1]]
    P = [[x - 6*y for x, y in zip(a, b)] for a, b in zip(diagonal, integer)]
    # These are twice the two Z slices, both divisible by x_11 + 2 x_12.
    twice_Z = [[1, 1, 2, 2], [1, 2, 2, 4]]
    twice_L = [[2*x-y for x, y in zip(a, b)] for a, b in zip(P, twice_Z)]
    lists = [[dict(zip(mons, row)) for row in data] for data in
             (diagonal, P, twice_Z, twice_L)]
    totals = {}
    for degree in range(2, 9):
        for distinct in (False, True):
            D, Pn, Z, L = [depth_sum(x, degree, distinct) for x in lists]
            raw = [(min(a,c), min(b,d)) for a,b,c,d in exponents(degree)]
            counted = sum((int(x > 0) + int(y > 0)) if distinct else x+y
                          for x,y in raw)
            check(D == counted and D <= Pn <= Z + L, "slice depth or two flags")
            check(0 < Z <= comb(degree + 3, 4), "linear generator bound")
            totals[degree, distinct] = D
    check(totals[6, False] > totals[6, True], "no repeated-slice separation")
    # Four equally spaced phases of x_2/x_1 for T_1=x_1+x_2, T_2=0.
    values = (4, 2, 0, 2)
    weighted = [sum(F(x**j, 1+x) for x in values)/4 for j in (1,2)]
    check(weighted[0] <= 1 < weighted[1], "repeated weight should fail")
    print("Depth sums, 14 tests. Degree 6 ordinary/distinct:",
          totals[6,False], totals[6,True], "Weighted repeat:", weighted[1])


def walsh(q, j, k, corrupt=False):
    """Build factors in the coordinate basis, independently of the block formulas."""
    M, N = 2**q, 2**(q*j)
    masks = [((1 << j)-1) << (j*g) for g in range(q)]
    S = [v for v in range(N) if all(v & m for m in masks)]
    basis = {v: tuple(v & m for m in masks) for v in S}
    if corrupt:
        # For q=1, j=2 the new coset through 1 also contains 3.
        basis[1] = (2,)
    points = list(product(range(N), repeat=k))
    labels = [(i, a) for i in range(k) for a in points if a[i] in basis]
    check(len(labels) == k * len(S) * N**(k-1) > 0, "wrong index set")

    def dot(a, b):
        return bin(a & b).count("1") & 1

    chars = [[1-2*dot(v,x) for x in range(N)] for v in range(N)]
    left, right = [], []
    for i, a in labels:
        u, v = [], []
        for x in points:
            raw = (prod(chars[a[l]][x[l]] for l in range(i+1))
                   if a[i+1:] == x[i+1:] else 0)
            u.append(raw * N**(k-1-i))
            v.append(raw if all(not dot(w, x[i]) for w in basis[a[i]]) else 0)
        left.append(u)
        right.append(v)
    # The right factor has been divided by M. Z is represented in units 1/grid.
    grid = N**(k-1)
    mat = []
    err = 0
    for x, (i, _) in enumerate(labels):
        row = []
        for y, (l, _) in enumerate(labels):
            inner = M * sum(a*b for a, b in zip(left[x], right[y]))
            val, rem = divmod(inner, N)
            check(rem == 0 and abs(val) <= M * grid, "grid or entry bound")
            row.append(val)
            if i == l:
                check(val == (x == y)*grid, "failed identity block")
            elif i < l:
                check(val % (M*grid) == 0, "upper divisible block")
            else:
                check(abs(val) in (0, grid // N**(i-l)), "lower block")
                err += val**2
        mat.append(row)
    D = len(labels)
    r = rank(mat)
    e2 = F(err, D * grid**2)
    check((D, r, e2) == formulas(q,j,k), "finite rank or exact energy")
    print(f"Walsh q={q} j={j} k={k}: D={D}, r={r}, e^2={e2}")
    if (q, j, k) == (1, 3, 2):
        # Search for a weight-five vector causing a strict rounding error.
        i = next(i for i, (l,a) in enumerate(labels) if l == 1 and a[0] == 0)
        selected = [y for y,z in enumerate(mat[i]) if z == grid // N][:5]
        check(i not in selected and len(selected) == 5, "no adversarial vector")
        prediction = F(sum(mat[i][y] for y in selected), grid)
        check(prediction == F(5,8) and round(prediction) % M == 1, "rounding control")
        check((sum(comb(D,w) for w in range(4))-1).bit_length() == 18, "enumerative cost")
        print("Weight 5, true zero, decoded from", prediction)


def formulas(q, j, k):
    M, N, t = 2**q, 2**(q*j), (2**j-1)**q
    energy = F(t*M, N*k) * sum(F(k-z, N**z) for z in range(1, k))
    return k*t*N**(k-1), N**k-(N-t)**k, energy


def large_examples():
    cases = [(1,15,101,1500,7774,100997,1521658,1515000),
             (4,5,114,2260,3650,100404,2286650,2280000),
             (8,3,292,6984,2286,100334,7014649,7008000)]
    for q,j,k,b,ppm,milli,logD,logR in cases:
        D, r, e2 = formulas(q, j, k)
        N = 2**(q*j)
        series = ((k-1)*N-k+F(1,N**(k-1)))/(N-1)**2
        check(e2 == series * F((2**j-1)**q * 2**q, N*k), "closed energy sum")
        check((k-1)*q*j == b and 100*r < D and 10000*e2 < 1, "large parameters")
        check((2*ppm-1)**2 < 4*10**12*e2 < (2*ppm+1)**2, "rounded error")
        check(2*abs(1000*D-milli*r) < r, "rounded ratio")
        # Only this display test uses floating point.
        check(max(abs(1000*log2(D)-logD), abs(1000*log2(r)-logR)) < 0.49999,
              "logarithm table")
        print(f"Formula only, M={2**q}: D/r={milli/1000:.3f}, e={ppm/10**6:.6f}")


def network():
    # On the triangle use the orthogonal representation [1,1,1].
    # Keep a sum fiber and test the three local sums of quadratic terms.
    N, t, g = 4, 2, 4
    def local(i):
        x,y,z = i
        return (x*x+2*x*y-2*g*x+g*g, y*y+2*y*z-2*g*y, z*z+2*z*x-2*g*z)
    table = {}
    for point in product(range(N), repeat=3):
        check(sum(local(point)) == (sum(point)-g)**2, "quadratic expansion")
        if sum(point) == g:
            for other in product(range(N), repeat=3):
                if sum(other) == g:
                    key = tuple(x+y for x,y in zip(local(point),local(other)))
                    table.setdefault(key, set()).add((point, other))
    chosen = max(table, key=lambda key:len(table[key]))
    kept = set()
    for both in product(product(range(N),repeat=3), repeat=t):
        a,b = both
        if tuple(x+y for x,y in zip(local(a),local(b))) == chosen:
            kept.add(both)
    check(kept == table[chosen] and len(kept) > 1, "nontrivial exact restriction")
    for i in range(3):
        seen = {tuple((p[i],p[(i+1)%3]) for p in pair) for pair in kept}
        check(len(seen) == len(kept), "local identification")
    # Rational bounds for ln(3/2), exp(1) and log_2(1.1).
    lower_ln = 2 * sum(F(1,(2*j+1)*5**(2*j+1)) for j in range(4))
    upper_e = sum(F(1,factorial(j)) for j in range(10)) + F(11,10*factorial(10))
    check(11**500 < 2**69 * 10**500, "log upper bound")
    x = lower_ln*F(99,100)*(8-F(69,500))/(18*upper_e**2*(512**2-1))
    check(2**117*x**5 > 1, "cut threshold > 960-117/5")
    ratio = F(4683,5)*F(512**2, 4*511*1024)
    check(ratio > F(1173,10), "grid price ratio")
    print("Exact two-copy triangle restriction:", len(kept), "labels. Grid ratio > 117.30")


def main():
    lattice_minors()
    check_flags()
    for params in [(1,2,1),(2,1,2),(1,2,3),(1,3,2),(2,2,2)]:
        walsh(*params)
    try:
        walsh(1,2,2,corrupt=True)
    except ValueError as exc:
        if str(exc) != "failed identity block":
            raise
        print("Broken isolating subspace rejected on an identity block")
    else:
        raise ValueError("damaged construction passed")
    large_examples()
    network()
    print("All finite checks passed.")


if __name__ == "__main__":
    main()
