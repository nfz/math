"""Exact-arithmetic tests for Stability and coefficient mass in matrix multiplication."""
from fractions import Fraction as F
from itertools import product
from math import ceil, isqrt, prod
from random import Random


def require(ok, message):
    if not ok:
        raise ValueError(message)


def reject(test, message):
    try:
        test()
    except ValueError as exc:
        if str(exc) == message:
            return
        raise
    raise RuntimeError("negative control was accepted: " + message)


def norm2(mat):
    return sum(x*x for row in mat for x in row)


def absolute(mat):
    return sum(abs(x) for row in mat for x in row)


def rotate(t):
    return t[1:] + t[:1]


# Unnormalized integer arrays. If Y is the product of Frobenius norms,
# the new horizontal variable is z = Y/t. Each cap is Y times its
# normalized counterpart, hence a half-sum of an integer and a radical.
# Every endpoint is enclosed with the common denominator DEN.
D = 10**28
DEN = 2*D


def caps(triple):
    for _ in range(3):
        p, q, r = triple
        require(len(p[0]) == len(q) and len(p) == len(r[0]), "shape")
        for i, row in enumerate(p):
            col = [line[i] for line in r]
            rad = sum(x*x for x in row) * norm2(q) * sum(x*x for x in col)
            trace = sum(abs(x*y*q[j][k]) for j, x in enumerate(row)
                        for k, y in enumerate(col))
            require(trace**2 <= rad, "triangle bound")
            lo = isqrt(rad*D*D)
            yield trace*D + lo, trace*D + lo + (lo*lo != rad*D*D)
        triple = rotate(triple)


def certify_shape(triple, tighten=False):
    y = isqrt(prod(map(norm2, triple))*DEN**2)
    mass = prod(map(absolute, triple))
    require(y > 0 and mass > 0, "zero shape")
    knots = list(caps(triple))
    require(len(knots) == sum(map(len, triple)), "missing coordinate")
    ends = {(a, b) for a, b in knots if b}
    # The slack before clearing powers is concave between successive
    # knots. At zero it is nonnegative, beyond the last knot it increases.
    for lo, hi in ends:
        u = sum(min(h, hi) for _, h in knots)
        # Upper bound for left sides, lower bound for right sides.
        factor = 999 if tighten else 1000
        require(1000*max(0, u-2*y)**4 <= factor*mass*lo**3*DEN, "cubic")
        require(max(0, 2*u-3*y)**3 <= 27*mass*lo**2*DEN, "quadratic")
        require(max(0, u-y)**5 <= 32*mass**2*lo**3*DEN**2, "three halves")
    return len(ends)


def shape_tests():
    mats = [(a[:2], a[2:]) for a in product((0, 1), repeat=4) if any(a)]
    count = endpoints = empty = 0
    for triple in product(mats, repeat=3):
        n = certify_shape(triple)
        endpoints += n
        empty += n == 0
        count += 1
    require(count == 15**3 and endpoints > 0 and empty > 0, "binary coverage")
    random = Random(6433)
    draws = 0
    for shape in product(range(1, 5), repeat=3):
        for _ in range(5):
            arrays = []
            for m, n in zip(shape, rotate(shape)):
                a = [[random.randint(-3, 3) for _ in range(n)] for _ in range(m)]
                if not absolute(a):
                    a[0][0] = 1
                arrays.append(a)
            endpoints += certify_shape(arrays)
            draws += 1
    require(draws == 320, "rectangular coverage")
    reject(lambda: certify_shape((((1,),),)*3, tighten=True), "cubic")
    print("PASS shapes:", count, "binary,", draws, "signed rectangular,",
          endpoints, "positive knot enclosures,", empty, "binary zero-cap triples")


def outer(a, b):
    return [[x*y for y in b] for x in a]


def elem(arrays, x, y):
    p, q, r = arrays
    return p[x[0]][x[1]] * q[y[1]][y[2]] * r[x[2]][y[0]]


def signed_rectangle(bad=False):
    # A nontrivial odd rectangle with b=9 makes sqrt(b) exact.
    a = (1, -1, 1, 0)
    b = (1, 1, -1, 1, -1, -1, -1, 1, -1, 0)
    p = (0, 1)
    g = (0,)*9 + (3,)
    plus = [x+y for x, y in zip(b, g)]
    minus = [x-y for x, y in zip(b, g)]
    arrays = (outer(a, p), outer(p, plus if bad else minus), outer(plus, a))
    points = list(product(range(4), range(2), range(10)))
    f = {(i, j, k): a[i]*p[j]*b[k] for i, j, k in points}
    h = {(i, j, k): a[i]*p[j]*g[k] for i, j, k in points}
    for x, y in product(points, repeat=2):
        require(elem(arrays, x, y)+elem(arrays, y, x) ==
                2*(f[x]*f[y]-h[x]*h[y]), "negative column")
    require(sum(elem(arrays, x, x) for x in points) == 0, "zero trace")
    area = sum(i*i for i in f.values())
    require(prod(map(norm2, arrays)) == 4*area**2, "rectangle growth")
    require(prod(map(absolute, arrays)) == area**2*F(16, 9), "rectangle mass")
    return len(points)**2


def differences():
    # Unnormalized factors. Omitting both 1/sqrt(2) factors scales
    # the Hermitian part from half a difference to a full difference.
    checked = 0
    points = list(product((0, 1), repeat=3))
    for signs in product((-1, 1), repeat=8):
        a, b, c, d = (signs[i:i+2] for i in range(0, 8, 2))
        trip = (outer([x+y for x, y in zip(a, d)], b), outer(b, c),
                outer(c, [x-y for x, y in zip(a, d)]))
        v = {(i, j, k): a[i]*b[j]*c[k] for i, j, k in points}
        vp = {(i, j, k): d[i]*b[j]*c[k] for i, j, k in points}
        for _ in range(3):
            for x, y in product(points, repeat=2):
                require(elem(trip, x, y)+elem(trip, y, x) ==
                        2*(v[x]*v[y]-vp[x]*vp[y]), "difference identity")
                checked += 1
            trip = rotate(trip)
            v = {rotate(x): z for x, z in v.items()}
            vp = {rotate(x): z for x, z in vp.items()}
    require(checked == 256*3*8**2, "missing difference")
    return checked


def scalar_tests(clip_weight_first):
    w, t = F(1, 2), 2
    require(w*t == 1, "scalar tensor")
    clip = min(1, w*t) if clip_weight_first else w*min(1, t)
    require(clip < 1, "order of weighting")


def floor_certificate(bits, s, z, eta, length):
    ratio = F(999, 100)
    q = s + 1
    a = F(s-1, s)
    cap = F(2*((1 << bits)-1), 255**2*length)
    b_power = (1-a)**q * cap / ratio**s
    rest = 1-z**(2*q)-2*a*F(21, 20)*(1-z**q)-eta**2
    mult = F(2*q, s+q)*(1-z**(s+q))
    require(rest >= 0 and rest**q >= b_power*mult**q, "error certificate")


def log_bounds(x):
    # Range reduction to [1, 2], then the atanh series with geometric tail.
    def reduced(y):
        z = (y-1)/(y+1)
        require(0 <= z <= F(1, 3), "log reduction")
        low = 2*sum(z**i/i for i in range(1, 33, 2))
        return low, low + 2*z**33/(33*(1-z*z))

    x = F(x)
    power = 0
    while x > 2:
        power += 1
        x /= 2
    return tuple(power*a+b for a, b in zip(reduced(F(2)), reduced(x)))


def threshold_tests():
    for start, c in [(853243814, 126), (865738630, 128)]:
        lo, hi = F(start, 10**6), F(start+1, 10**6)
        left_log_lower = log_bounds(lo)[0]
        right_log_upper = log_bounds(hi)[1]
        left, right = lo-c*left_log_lower, hi-c*right_log_upper
        if c == 126:
            left -= F(3, 2)*log_bounds(left_log_lower)[0]
            right -= F(3, 2)*log_bounds(right_log_upper)[1]
        require(left < 0 < right, "threshold bracket")
    print("PASS two logarithmic thresholds, interval widths 1/1000000")


def width_tests():
    g = F(999, 100)
    length = ceil(g/(F(109, 49600)-g/F(32768)))
    require(length == 5279, "length")
    mu = g**3*(3-2*F(21, 20))**4
    require(mu == F("654.1336676439"), "exact width floor")
    bits = 1
    while 2*((1 << bits)-1) < 255**2*length*mu:
        bits += 1
    require(bits == 37, "protected bits")
    rows = [(32, 2, F(463, 500), 18028), (33, 3, F(239, 250), 15158),
            (34, 3, F(193, 200), 12132), (35, 3, F(122, 125), 8430),
            (36, 3, F(247, 250), 3857)]
    require([r[0] for r in rows] == list(range(32, 37)), "table coverage")
    for bit, s, z, floor in rows:
        floor_certificate(bit, s, z, F(floor, 100000), length)
        reject(lambda: floor_certificate(bit, s, z, F(floor+1, 100000), length),
               "error certificate")
    print("PASS width: K =", length, "bits >=", bits, "certified error rows =", len(rows))


if __name__ == "__main__":
    shape_tests()
    entries = signed_rectangle()
    reject(lambda: signed_rectangle(True), "negative column")
    scalar_tests(False)
    reject(lambda: scalar_tests(True), "order of weighting")
    print("PASS operator entries:", entries, "signed rectangle,", differences(), "differences")
    threshold_tests()
    width_tests()
    print("PASS negative controls: tighter cubic, wrong column sign, wrong clipping order,"
          " five increased fixed-cutoff certificates")

