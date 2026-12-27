"""Finite checks of several flat cuts and of composition at one site.

All decisions use integers or fractions. The last check integrates the
two Gaussian tails by Taylor bounds. It checks limiting values only.
"""
from fractions import Fraction as F
from itertools import combinations, permutations, product
from math import factorial, isqrt


def require(condition, why):
    if not condition:
        raise ArithmeticError(why)


def record(a, side, order):
    rest = (1 << a) - 1
    for i in order[:a-3]:
        bit = 1 << i
        if side == bit or rest ^ side == bit:
            return i
        rest ^= bit
        side &= rest
    other = rest ^ side
    single = side if side & (side-1) == 0 else other
    require(single and single & (single-1) == 0, "one of three isolated")
    return single.bit_length()-1


def find_order(a, family):
    rest, sites = (1 << a)-1, list(range(a))
    prefix = []
    while len(sites) > 3:
        for i in sites:
            after = rest ^ (1 << i)
            surviving = [min(side & after, after ^ (side & after)) for side in family]
            surviving = [s for s in surviving if s]
            if len(set(surviving)) == len(surviving):
                sites.remove(i)
                prefix.append(i)
                rest, family = after, surviving
                break
        else:
            raise ArithmeticError("could not separate three cuts")
    return prefix+sites


def records():
    families = 0
    for a in range(3, 8):
        cuts = range(1, 1 << (a-1))
        for k in range(1, 4):
            for family in combinations(cuts, k):
                order = find_order(a, family)
                require(len({record(a, x, order) for x in family}) == k, "distinct records")
                families += 1
    leaves = 0
    for a in range(3, 13):
        rest = (1 << a)-1
        groups = [[] for _ in range(a)]
        for cut in range(1, 1 << (a-1)):
            groups[record(a, cut, list(range(a)))].append(cut)
        for i in range(a):
            deleted = min(i, a-3)
            # Reconstruct both choices at each deleted site, then orient away from a-1.
            candidates = [(1 << i) | m for m in range(1 << deleted)]
            require(sorted(min(x, rest ^ x) for x in candidates) == groups[i],
                    "restored cuts in a group")
            leaves += len(candidates)
    bad_family = (1, 2, 4, 8, 3)
    for order in permutations(range(4)):
        require(len({record(4, cut, order) for cut in bad_family}) < 5, "four-site obstruction")
    # Five sites p1,p2,n1,n2,v, oriented away from the middle v.
    mixed = {i for i in range(1, 16) if i & 5 and i & 10}
    first = (0, 1, 2, 3, 4)
    second = (2, 3, 0, 1, 4)
    require({i for i in mixed if record(5, i, first) in (0, 1)} == {3},
            "only the two flat endpoints could account for both factors")
    require(record(5, 3, second) == 4, "the same side isolates the middle after reordering")
    print(f"PASS flat records | {families} families, {leaves} restored cuts, 24 bad orders, "
          f"{len(mixed)} mixed sides")


def adaptive():
    # A discrete conditional Jensen test for (8.32). For two random signs g,
    # E[g|Pg] = Pg for each projection onto a coordinate or a diagonal.
    # Independence of projection and complement is not needed in this test.
    draws = list(product((-1, 1), repeat=2))
    maps = (lambda x, y: (2*x, 0), lambda x, y: (0, 2*y),
            lambda x, y: (x+y, x+y), lambda x, y: (x-y, y-x))
    for p in maps:
        for g in draws:
            cell = [h for h in draws if p(*h) == p(*g)]
            require(tuple(sum(2*h[j] for h in cell) for j in (0, 1)) ==
                    tuple(len(cell)*x for x in p(*g)), "conditional centering")
    # T is a four-site tensor, with two independent sign contractions.
    t = (2, 0, 1, 4, 2, -2, 3, 0, 1, -1, 0, 5, 1, 0, 2, -1)
    scale = 10**12

    def mass(g, h):
        # g,h are twice the projected functionals. Matrix entries have scale 4.
        u, v, w, z = [sum(g[i]*h[j]*t[i*8+j*4+k] for i, j in product(range(2), repeat=2))
                      for k in range(4)]
        trace = u*u+v*v+w*w+z*z
        disc = trace*trace-4*(u*z-v*w)**2
        root = isqrt(disc*scale*scale)
        return (trace*scale+root, trace*scale+root+1)

    def full(g):
        return tuple(2*x for x in g)

    cap = sum(mass(full(g), full(h))[0] for g, h in product(draws, repeat=2))
    count = 0
    # The second projection is an arbitrary function of the first draw.
    for p in maps:
        options = [[sum(mass(p(*g), q(*h))[1] for h in draws) for q in maps] for g in draws]
        for choice in product(*options):
            require(sum(choice) < cap, "adaptive loss bounded by unprojected spectral sum")
            count += 1
    print(f"PASS adaptive contraction | {count} conditional choices, rational eigenvalue bounds")


def exact_star():
    # Two different products of paired labels joined at a complete record.
    # Enumerate all deletion sets in four leaf alphabets and compare with
    # the two separate two-leaf error tables, by both budget counts.
    def choices(p):
        n, m = len(p), len(p[0])
        return [(bin(mask).count("1"),
                 [(i*m+j, p[i][j]) for i, j in product(range(n), range(m))
                  if not mask & ((1 << i) | (1 << (n+j)))])
                for mask in range(1 << (n+m))]

    def errors(options):
        table = {}
        for k, left in options:
            weight = sum(w for i, w in left)
            table[k] = min(table.get(k, weight), weight)
        return table

    cases = [(((3, 0, 2), (1, 4, 2)), ((1, 1), (0, 2), (1, 4))),
             (((5, 1, 0), (3, 0, 1)), ((4, 1), (0, 1), (2, 1)))]
    tested = 0
    for left, right in cases:
        a, b = choices(left), choices(right)
        ea, eb = errors(a), errors(b)
        weights = [p*q for _, p in a[0][1] for _, q in b[0][1]]
        size = len(b[0][1])
        truth = {}
        for (k, rows), (l, cols) in product(a, b):
            value = sum(weights[i*size+j] for i, _ in rows for j, _ in cols)
            truth[k, l] = min(truth.get((k, l), value), value)
            tested += 1
        require(truth == {(i, j): x*y for i, x in ea.items() for j, y in eb.items()},
                "product of two star profiles")
    print(f"PASS joined stars | {tested} deletion choices, {len(cases)*len(truth)} pairs of counts")


def arctan_bounds(q):
    # Alternating series for arctan(1/q).
    s = sum(F((-1)**i, (2*i+1)*q**(2*i+1)) for i in range(18))
    return s, s+F(1, 37*q**37)


def sqrt_bounds(x):
    scale = 10**24
    y = isqrt((x.numerator*scale**2)//x.denominator)
    return F(y, scale), F(y+1, scale)


def pi_bounds():
    # Machin's formula. (5+i)^4 times (239-i) has equal positive coordinates.
    a, b = 1, 0
    for _ in range(4):
        a, b = 5*a-b, a+5*b
    require(239*a+b == 239*b-a > 0, "angle pi/4")
    x, y = arctan_bounds(5)
    u, v = arctan_bounds(239)
    return 16*x-4*v, 16*y-4*u


def gauss_tail(n, zfloor):
    # At rho=1/2, z = Phi^{-1}(1-1/n), f(1/n) = 1/6 + (Phi(z)-1/2)/2
    # + [1/(2*pi*sqrt(3))] int_0^z exp(-t^2/2) int_0^t exp(-s^2/6) ds dt.
    # Even and odd Taylor polynomials of exp(-x) bound it from above/below.
    # Odd truncations used here are positive throughout: exp(-x) > 1/81
    # for 0 <= x <= 25/8 and the next term there is below 1/81.
    pi0, pi1 = pi_bounds()
    r0, r1 = sqrt_bounds(F(3))
    d0, d1 = sqrt_bounds(2*pi0)[0], sqrt_bounds(2*pi1)[1]
    z0, z1 = F(zfloor, 10**13), F(zfloor+1, 10**13)
    low, high = 35, 36
    require(2 < z0 < z1 < F(5, 2) and F(25, 8)**high/factorial(high) < F(1, 81),
            "positive lower polynomial")

    def cdfpart(z, m):
        return sum(F((-1)**i, (2*i+1)*factorial(i)*2**i)*z**(2*i+1) for i in range(m+1))

    def double(z, m):
        p = [F((-1)**i, factorial(i)*2**i) for i in range(m+1)]
        q = [F((-1)**i, (2*i+1)*factorial(i)*6**i) for i in range(m+1)]
        coeff = [F(0)]*(2*m+1)
        for i, u in enumerate(p):
            for j, v in enumerate(q):
                coeff[i+j] += u*v
        return sum(a*z**(2*i+2)/(2*i+2) for i, a in enumerate(coeff))

    target = F(1, 2)-F(1, n)
    require(cdfpart(z0, high)/d0 < target < cdfpart(z1, low)/d1, "certified normal quantile")
    base = F(1, 6)+target/2
    return (base+double(z0, low)/(2*pi1*r1), base+double(z1, high)/(2*pi0*r0))


def allocation():
    # The intervals below are outward rounded, including both truncation errors.
    a, b = gauss_tail(64, 21538746940614)
    u, v = gauss_tail(128, 24175590162365)
    c, d = a/2, b/2
    g, h = u*u, v*v
    require(g < h < c < d and c-h > F(1, 10**6), "strict allocation gap")
    # At rho=1/sqrt(2) the univariate integral has a polynomial formula.
    concentrated = F(63, 64)**2/4
    split = F(127, 128)**4/4
    require(concentrated < split, "opposite optimum")
    e43 = sum(F(4, 3)**j/factorial(j) for j in range(5))
    require((F(31, 64)*e43)**2 > 3, "strict convexity certificate")

    def show(x, y):
        p = 10**12
        lo = x.numerator*p//x.denominator
        hi = -((-y.numerator*p)//y.denominator)
        return f"[{lo//p}.{lo%p:012d}, {hi//p}.{hi%p:012d}]"

    print(f"PASS allocation | c=1/64, rho=1/2 | one {show(c,d)}, split {show(g,h)}, "
          f"gap {show(c-h,d-g)}")
    print(f"PASS allocation | c=1/64, rho=1/sqrt(2) | one {concentrated}, split {split}")


if __name__ == "__main__":
    records()
    adaptive()
    exact_star()
    allocation()
