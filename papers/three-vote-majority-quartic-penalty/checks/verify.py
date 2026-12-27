"""Exact certificates for the two supporting lines. Run python3 -I -B -O verify.py."""
from collections import Counter, defaultdict
from fractions import Fraction as Q
from functools import lru_cache
from itertools import accumulate, product
from math import factorial as fac, prod
from pathlib import Path
import gzip
import json

DEN, UNIT = 10**72, 10**12
BETA, C = Q(64, 121), Q(315, 484)
CACHE = lru_cache(maxsize=None)


def require(ok, what):
    if not ok:
        raise ValueError(what)


# Complete list of branches in the table. All endpoints are in thousandths.
# Negative cuts mean that U lies above the absolute value of the cut.
BANDS = [
    (0, 0, [(63, 10), (-63, 29)]),
    (400, 450, [(80, 25), (-80, 25)]),
    (450, 480, [(0, 25)]),
    (480, 520, [(244, 22)]),
    (520, 540, [(210, 22), (-210, 23)]),
    (540, 550, [(185, 20), (-185, 23)]),
    (550, 625, [(140, 20), (-140, 22)]),
    (625, 675, [(0, 17)]),
    (675, 750, [(460, 16)]),
    (750, 800, [(170, 18), (-170, 18)]),
    (800, 900, [(0, 19)]),
    (900, 1150, [(0, 14)]),
    (1150, 1675, [(0, 9)]),
    (1675, 2250, [(0, 6)]),
]


def coverage(rows):
    end = 400
    upper = []
    for lo, hi, branches in BANDS:
        if hi:
            require(lo == end < hi, "gap in t")
            end = hi
        pieces = []
        if (lo, hi) == (480, 520):
            pieces.append((244, 1000))
        if (lo, hi) == (675, 750):
            pieces.append((460, 1000))
        h = Q(hi, 1000)
        cap = min(1, h*h) if hi else Q(138, 1000)
        for cut, d in branches:
            pieces.append((max(0, -cut), cut if cut > 0 else 1000))
            tangent = None
            for edge in ([lo, hi] if hi else [0]):
                j = len(upper)
                require(j < len(rows), "missing endpoint")
                r = rows[j]
                require(Q(r["t"]) == Q(edge, 1000) and Q(r["cap"]) == cap
                        and Q(r["vmax"]) == Q(cut, 1000), "endpoint or bound")
                require(len(r["poly"]) == d+1 and
                        all(type(a) is int for a in r["poly"]), "polynomial")
                pair = Q(r["p"]), Q(r["z"])
                require(tangent in (None, pair), "two distinct lines")
                tangent = pair
                require(len(r.get("waves", [])) == (10 if j == 0 else 0), "wave count")
                upper.append(h)
        right = 0
        for a, b in sorted(pieces):
            require(a <= right and 0 <= a < b <= 1000, "gap in U")
            right = max(right, b)
        require(right == 1000, "upper U gap")
    require(end == 2250 and len(upper) == len(rows) == 38, "cover size")
    require(Q(4, 29) < Q(138, 1000) and Q(81, 97)**2 > Q(661, 1000), "outer t limits")
    return upper


def line(r):
    p, z, t = (Q(r[k]) for k in ("p", "z", "t"))
    u = (z*z-C)/(BETA*z**4)
    require(0 <= u < Q(661, 1000) and z > 0 and 2*BETA*u*z*z < 1,
            "wrong branch")
    b = BETA*z**3/(2-4*BETA*u*z*z)
    a = z-b*u
    require(a > 3*b > 0 and 0 <= p < 1, "tangent hypotheses")
    x, m = 2*p/(1-p*p), (1+p*p)/(1-p*p)
    require(m*m == 1+x*x, "tangent parameter")
    # Intercept and slope in U of the t-tangent evaluated at the endpoint.
    dt = t-x
    return (a*(m+dt*x/m) + b*(x**4/m**3+dt*x**3*(4+x*x)/m**5),
            b*(m*m-3*dt*x)/m**5)


# Univariate majorants. Coefficients are always in order of increasing degree.
def shift(a, k):
    """Translate by integer k, in place on a private list."""
    b = a.copy()
    for first in range(len(b)-2, -1, -1):
        for j in range(first, len(b)-1):
            b[j] += k*b[j+1]
    return b


def positive_unit(a, depth=0):
    """All positive prefix sums suffice by summation by parts."""
    if min(accumulate(a)) > 0:
        return 1
    require(depth < 32 and a[0] > 0 and sum(a) > 0, "nonpositive interval")
    left = [c << (len(a)-1-i) for i, c in enumerate(a)]
    return positive_unit(left, depth+1) + positive_unit(shift(left, 1), depth+1)


def positive_ray(a):
    require(min(shift(a, 16)) > 0, "ray starting at 16")
    return 1 + positive_unit([c*16**i for i, c in enumerate(a)])


def polynomial(a, t):
    x = [0]*(2*len(a)-1)
    x[::2] = a
    y = [c*t.denominator for c in x]
    y[0] -= DEN*t.numerator
    x[1] -= DEN
    return positive_ray(x) + positive_ray(y)


# Direct Taylor evaluation at each phase k/64, without numerical trig functions.
PREC, ORDER = 10**21, 512
DENOMS = [1]
for degree in range(ORDER, 0, -1):
    DENOMS.append(DENOMS[-1]*64*degree)
require(PREC*162**(ORDER+1) < fac(ORDER+1), "Taylor remainder at left endpoint")


@CACHE
def phase(k):
    require(0 <= k <= 162*64, "phase")
    a, b = 1, 0
    for den in DENOMS[1:]:
        a, b = den-k*b, k*a
    return (a*PREC//DENOMS[-1], b*PREC//DENOMS[-1])


def waves(r):
    require(Q(r["t"]) == 0 and Q(r["vmax"]) == Q(63, 1000), "wave branch")
    weights, fee = [], Q(0)
    pi = Q(157, 50)
    for raw, weight in r["waves"]:
        w = Q(raw)
        require(0 < 2*w <= 23 and (2*w).denominator == 1 and type(weight) is int,
                "frequency")
        weights.append((int(2*w), weight))
        y = w*w*Q(63, 1000)
        if y <= (2*pi/3)**2:
            psi = 1-27*y/(16*pi*pi)
        else:
            require(Q(251, 1000)**2 > Q(63, 1000), "upper square root")
            psi = max(0, pi/(w*Q(251, 1000))-1)**2
        x = w*w*psi/2
        v = Q(1)
        for i in range(40, 0, -1):
            v = 1+x*v/i
        fee += Q(abs(weight), UNIT)/v
    poly = [0]*(2*len(r["poly"])-1)
    poly[::2] = r["poly"]
    poly[1] = -DEN
    tail = shift(poly, 14)
    tail[0] -= DEN//UNIT*sum(abs(a) for k, a in weights)
    require(min(tail) > 0, "wave tail")
    n = len(poly)-1
    base = [p*32**(n-j) for j, p in enumerate(poly)]
    scale = DEN*32**n
    # Each local phase has size <= 23/64. Sum the sixth-order remainders.
    error = sum(Q(abs(c), UNIT)*(Q(k, 64)**6/fac(6)+Q(6, PREC))
                for k, c in weights)
    leaves = 1
    for i in range(14*32):
        cell = shift(base, i)
        local = [0]*6
        for k, c in weights:
            co, si = phase(i*k)
            for j in range(6):
                local[j] += c*k**j*(co, -si, -co, si)[j % 4]
        cell[0] += (-scale*error)//1
        for j in range(6):
            # Rounding each coefficient down preserves a lower bound on [0,1].
            cell[j] += scale*local[j]//(UNIT*PREC*64**j*fac(j))
        leaves += positive_unit(cell)
    return leaves, fee


# Enumeration and exact averaging over iid label counts.
def partitions(n, bound=None):
    if not n:
        yield ()
        return
    for i in range(1, min(n, bound or n)+1):
        for tail in partitions(n-i, i):
            yield (i,)+tail


@CACHE
def remove(a, size, number):
    b = list(a)
    b.remove(size)
    if size > number:
        b.append(size-number)
    return tuple(sorted(b, reverse=True))


@CACHE
def moments(a):
    """Entry j is d! times the mean multiplier for T^(2j), given type a."""
    d = sum(a)
    result = [0]*d
    for size, count in Counter(a).items():
        for j, term in enumerate(moments(remove(a, size, 1))):
            result[j] += size*count*term
    h, rem = divmod(fac(2*d)*prod(fac(i) for i in a), prod(fac(2*i) for i in a))
    require(rem == 0, "integral moment coefficient")
    return tuple(result+[h])


def part(a, d):
    require(all(type(i) is int and i > 0 for i in a)
            and sum(a) == d and sorted(a, reverse=True) == a, "partition")
    return tuple(a)


def count(a):
    return (fac(sum(a))*fac(len(a))//
            (prod(fac(i) for i in a)*prod(fac(j) for j in Counter(a).values())))


def weight(w):
    require(type(w) is int and w > 0, "nonpositive correction")
    return Q(w, UNIT)


def corrections(r):
    d = len(r["poly"])-1
    moves, marks, matches, pairs = (defaultdict(Q) for _ in range(4))
    for aa, bb, w in r["move"]:
        a, b = part(aa, d), part(bb, d)
        x = sorted((Counter(a)-Counter(b)).elements())
        y = sorted((Counter(b)-Counter(a)).elements())
        require(len(x) == 2 and x[0] >= 2 and y == [x[0]-1, x[1]+1],
                "invalid transfer")
        moves[a] -= weight(w)
        moves[b] += weight(w)*Q(count(a), count(b))
    for aa, j, w in r["mark"]:
        a = part(aa, d-1)
        require(type(j) is int and j in a, "nonexistent mark")
        marks[a] += weight(w)
        matches[a, j] += weight(w)/a.count(j)
    for aa, w in r["pair"]:
        require(Q(r["vmax"]) != 0, "no cut for pair")
        pairs[part(aa, d-2)] += weight(w)
    return moves, marks, matches, pairs


def occupancy(r, fee):
    poly = r["poly"]
    d, cap, cut = len(poly)-1, Q(r["cap"]), Q(r["vmax"])
    const, slope = line(r)
    moves, marks, matches, pairs = corrections(r)

    @CACHE
    def prefix(a):
        # (d-1) times the average pair multiplier on deleting one draw.
        return sum(n*j*pairs.get(remove(a, j, 1), 0)
                   for j, n in Counter(a).items())

    minimum, checked = None, 0
    for a in partitions(d):
        checked += 1
        moment = Q(sum(p*v for p, v in zip(poly, moments(a))), DEN*fac(d))
        marked, two, equal, collisions = 0, 0, 0, 0
        for k, n in Counter(a).items():
            s = remove(a, k, 1)
            if s in marks:
                marked += k*n*(cap*marks[s]-matches.get((s, k-1), 0))
            if pairs:
                two += k*n*prefix(s)
                if k > 1:
                    equal += k*(k-1)*n*pairs.get(remove(a, k, 2), 0)
            collisions += k*(k-1)*n
        last_two = cut*two - (1 if cut > 0 else -1)*equal
        delta = (const-fee-moment-moves.get(a, 0)-Q(marked, d)
                 +(slope*collisions-last_two)/(d*(d-1)))
        if minimum is None or delta < minimum:
            minimum = delta
    prefix.cache_clear()
    return minimum, checked


def check_record(r, upper):
    if r.get("waves"):
        n, fee = waves(r)
    else:
        n, fee = polynomial(r["poly"], Q(r["t"])), 0
    delta, checked = occupancy(r, fee)
    require(delta > Q(4256517, 10**11) and
            delta**2 > (1+upper**2)*Q(37, 10**6)**2, "occupancy margin")
    return n, checked, delta


def small_majorant():
    p = [4844, -275, 508, -70, 3]
    pieces = polynomial([j*(DEN//4000) for j in p], Q(6, 5))
    require(pieces == 30, "short polynomial subdivision")
    # The coordinates printed in the paper are multiples of 1/16.
    for k, edges in enumerate([[4, 6, 8, 10, 12, 16, 32, 48, 64, 128, 256],
                               [16, 20, 22, 24, 25, 26, 27, 28, 32, 40,
                                44, 48, 52, 56, 64, 128, 256]]):
        a = [0]*9
        a[::2] = p
        a[k] -= (4800, 4000)[k]
        a = [c*16**(8-i) for i, c in enumerate(a)]
        start = 0
        for end in edges:
            coefs = [c*(end-start)**j for j, c in enumerate(shift(a, start))]
            require(end > start and min(accumulate(coefs)) > 0, "printed subdivision")
            start = end
        require(start == 256, "short cover")
    controls = [Q(sum(c*v for c, v in zip(p, moments(a))), 4000*fac(5))
                for a in partitions(5)]
    require(len(controls) == 7 and max(controls) == Q(2697, 2000) < Q(27, 20),
            "degree-eight majorant")


def scalar_bounds():
    """All decimals in this routine are read as fractions."""
    a, z, q = Q("0.661"), Q("1.002"), Q("0.806")
    require(1-BETA*a < C-Q("0.0004") and z*z-BETA*a*z**4 > C and
            2*BETA*a*z*z < Q("0.71") and q*q < C-Q("0.00001"), "root")
    require(2*q*Q("0.29")*Q("0.000037") > Q("0.00001")
            and 2*q*(1-Q("0.72")*BETA) > Q("0.99"), "loss factor")
    for x in [Q("0.46"), Q(9, 16)]:
        require(x*x+(Q("0.92")-x)**2+Q("0.08")**2 < Q("0.46"), "triple cap")
    require(Q("0.675")**2/(1+Q("0.675")**2) > Q("0.31") and
            Q("0.54")**2 < Q("0.64")*Q("0.46") and
            Q("0.478")**2 < Q("0.64")*(Q("0.92")-Q(9, 16)) and
            Q("0.54")+Q("0.478")-Q("0.6") > Q("0.41"), "triple margin")
    h, e = Q("0.52")**2, Q("0.043")
    v = 1-3*h-e
    require(e < v < h and 3*h*h+v*v+e*e < Q("0.244") and
            v/(1+h) > Q("0.338")**2 and e/(1+Q("0.48")**2) < Q("0.035"),
            "quintuple margin")
    for j, rr, lo, up, tau, margin, cost, deriv, eta in [
        (3, Q(3, 4), "0.866", "0.867", "0.0552", "0.41", "0.254", "0.235", Q(1, 50)),
        (5, Q(45, 64), "0.838", "0.839", "0.035", "0.338", "0.287", "0.185", Q(1, 20)),
    ]:
        require(Q(lo)**2 < rr < Q(up)**2 and
                BETA*Q(up)**3/(2-4*BETA*rr/j) < Q(deriv), "derivative")
        require(81*Q(tau)/(256*Q(margin)**3) < Q(cost) and
                Q(lo)/2-Q(cost)-2*Q(deriv)/j > eta, "head estimate")
        distance = (1+(2*Q(deriv)/j+Q(1, 2))/eta)/Q("0.99")
        require(j*distance**2 < 60**2, "distance")
    for m in (Q("0.66"), Q("0.75")):
        require(13*(m*m+(Q("1.35")-Q("1.2")*m)**2)-4*m**4 < Q("8.96"),
                "middle range")
    require(Q("1.733")**2 > 3 and
            13*(Q(9, 16)+Q("1.733")/8)-4*Q(3, 4)**4 < Q("8.87"), "chord")
    for initial, improved in [(Q(60), Q("1.74")), (Q("1.74"), Q("1.6"))]:
        gap = Q(309, 484)-1/improved
        require(gap > 0 and gap**2 > 6*initial/100000, "stability improvement")


def crosscheck():
    # A separate direct finite calculation of the moment identity.
    for weights in ((1, 2, 3), (1, 1, 1, 2), (2, 5)):
        norm = sum(t*t for t in weights)
        d = 5
        law = Counter()
        for sample in product(range(len(weights)), repeat=d):
            a = tuple(sorted(Counter(sample).values(), reverse=True))
            law[a] += prod(weights[i]**2 for i in sample)
        values = [sum(x*y for x, y in zip(weights, e))
                  for e in product([-1, 1], repeat=len(weights))]
        for j in range(d+1):
            actual = Q(sum(x**(2*j) for x in values), len(values)*norm**j)
            predicted = Q(sum(w*moments(a)[j] for a, w in law.items()),
                          fac(d)*norm**d)
            require(actual == predicted, "independent moment check")
    # Check the three examples directly from their truth tables.
    for n, c in [(1, Q(1)), (3, Q(1, 2)), (5, Q(3, 8))]:
        cube = list(product([-1, 1], repeat=n))
        coefficients = [Q(sum((1 if sum(x) > 0 else -1)*x[i] for x in cube), 2**n)
                        for i in range(n)]
        require(coefficients == [c]*n, "majority")
        s, v = n*c**2, n*c**4
        require((13*s-4*v == 9) == (n in (1, 3)) and
                (484*s-256*v == 315) == (n in (3, 5)), "supporting lines")


def negatives(rows):
    def reject(fn, reason):
        try:
            fn()
        except ValueError as e:
            require(str(e) == reason, ("wrong reason", e))
            return
        raise ValueError("accepted corruption " + reason)
    reject(lambda: coverage(rows[:-1]), "missing endpoint")
    reject(lambda: coverage(rows[:3]+[dict(rows[3], p="0")]+rows[4:]),
           "two distinct lines")
    r = dict(rows[-1])
    a = r["poly"]
    # Decreasing the constant breaks the majorant at zero. Increasing it
    # preserves the shape but violates the expectation inequality.
    reject(lambda: check_record(dict(r, poly=[a[0]-DEN]+a[1:]), Q(9, 4)),
           "nonpositive interval")
    reject(lambda: check_record(dict(r, poly=[a[0]+DEN]+a[1:]), Q(9, 4)),
           "occupancy margin")
    reject(lambda: corrections(dict(r, move=[[[3, 3], [4, 2], -1]])),
           "nonpositive correction")
    reject(lambda: waves(dict(rows[0], waves=[["4", -UNIT]])), "nonpositive interval")


def main():
    rows = json.loads(gzip.decompress(Path(__file__).with_name("witnesses.json.gz").read_bytes()))
    highs = coverage(rows)
    crosscheck()
    scalar_bounds()
    small_majorant()
    negatives(rows)
    results = [check_record(r, h) for r, h in zip(rows, highs)]
    cells = sum(n for n, m, delta in results)
    conditions = sum(m for n, m, delta in results)
    least = min(delta for n, m, delta in results)
    require(conditions == 33823 and cells == 5041, "unexpected check counts")
    print("PASS   records", len(rows), "positive pieces", cells, "partitions", conditions,
          "floor(10^12 * least slack)", (UNIT*least)//1, "corruptions rejected", 6)


if __name__ == "__main__":
    main()
