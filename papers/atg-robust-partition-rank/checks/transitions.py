"""Finite verification for the recovery and transition theorems in P03.

Only Python standard-library arithmetic is used. The numerical reports
bound functions in the limiting formula; they are not finite-power rates.
"""
from fractions import Fraction as F
from itertools import combinations, product
from math import factorial, isqrt


def require(ok, what):
    if not ok:
        raise ArithmeticError(what)


def cross_gram():
    # The complex Gaussians are replaced by sqrt(2)*z, where z has weights
    # 4,1,1,1,1 at 0,+1,-1,+i,-i. Its second and fourth moments agree.
    # Small Gaussian integers are exactly represented in Python complex.
    points = ((0, 4), (1, 1), (-1, 1), (1j, 1), (-1j, 1))
    left = [((1, -1j), (0, 2), (1, 0)), ((2, 0), (1+1j, 1), (0, -1)),
            ((1, 1), (0, -2j), (1j, 2))]
    right = [((0, 1), (1, 3), (2, -1)), ((-1, 1j), (1, -1), (2, 1)),
             ((2, -1j), (1j, 1+1j), (0, 2))]

    def norm2(x):
        return int(x.real)**2+int(x.imag)**2

    count = 0
    for mask in range(1, 8):
        for a, b in product(range(2), repeat=2):
            coeff = [[sum(left[i][k][a].conjugate()*right[j][k][b]
                          for k in range(3) if mask & (1 << k))
                      for j in range(3)] for i in range(3)]
            mean = sum(coeff[i][i] for i in range(3))
            second = sum(norm2(x) for row in coeff for x in row)
            empirical, variance = 0, 0
            for draw in product(points, repeat=3):
                g, freq = zip(*draw)
                w = freq[0]*freq[1]*freq[2]
                v = 2*sum(g[i].conjugate()*g[j]*coeff[i][j]
                          for i, j in product(range(3), repeat=2))
                empirical += w*v
                variance += w*norm2(v-mean)
                count += 1
            require(empirical == mean*8**3 and variance == second*8**3, "cross Gram moments")
    print(f"PASS recovery | {count} weighted cross Gram entry tests, 7 row projections")


def overlaps():
    pairs = 0
    for weights in ((9, 7, 7, 7, 7, 2, 2, 1), (7,)*9, (8, 6, 6, 6, 2, 0, 0)):
        d = len(weights)

        def tail(k):
            return sum(weights[k:])

        options = []
        for k in range(d+1):
            options.append([set(rows) for rows in combinations(range(d), d-k)
                            if sum(weights[i] for i in rows) == tail(k)])
        for x, y in product(range(d+1), repeat=2):
            high = tail(max(x, y))
            low = high
            for t in set(weights)-{0}:
                a = sum(v > t for v in weights)
                b = sum(v >= t for v in weights)
                if a < x < b and a < y < b:
                    low = tail(b)+t*max(0, a+b-x-y)
            values = [sum(weights[j] for j in p & q)
                      for p in options[x] for q in options[y]]
            require((min(values), max(values)) == (low, high), "plateau intersection")
            pairs += len(values)
    # Noncommuting real rank-one projections in a weight-two plateau.
    for k in range(1, 21):
        s = F(k, 21)
        x, y = (1-s*s)/(1+s*s), 2*s/(1+s*s)
        require(x*x+y*y == 1 and x*y != 0, "unit vector not aligned")
        distance2 = 2*((1-x*x)**2+2*(x*y)**2+y**4)
        require(distance2 == 4*(1-x*x) and 0 < distance2 < 4, "continuous distance")
    print(f"PASS plateau | {pairs} pairs of optimal subsets, 20 noncommuting projection pairs")


# Enclose each basic operation on a rational grid. For polynomial evaluations
# the coefficients and all operations are independently rounded outwards.
SCALE = 10**125


class I:
    def __init__(self, a, b=None):
        if isinstance(a, I):
            self.lo, self.hi = a.lo, a.hi
            return
        a, b = F(a), F(a if b is None else b)
        if a > b:
            raise ValueError("unordered endpoints")
        self.lo = F(a.numerator*SCALE//a.denominator, SCALE)
        self.hi = F(-((-b.numerator*SCALE)//b.denominator), SCALE)

    def __neg__(self):
        return I(-self.hi, -self.lo)

    def __add__(self, z):
        z = I(z)
        return I(self.lo+z.lo, self.hi+z.hi)

    __radd__ = __add__

    def __sub__(self, z):
        return self+(-I(z))

    def __rsub__(self, z):
        return I(z)+(-self)

    def __mul__(self, z):
        z = I(z)
        bounds = [x*y for x in (self.lo, self.hi) for y in (z.lo, z.hi)]
        return I(min(bounds), max(bounds))

    __rmul__ = __mul__

    def __truediv__(self, z):
        z = I(z)
        require(not z.lo <= 0 <= z.hi, "division enclosing zero")
        return self*I(1/z.hi, 1/z.lo)

    def __rtruediv__(self, z):
        return I(z)/self

    def root(self):
        require(self.lo >= 0, "real square roots")
        def lower(y):
            return isqrt(y.numerator*SCALE**2//y.denominator)
        return I(F(lower(self.lo), SCALE), F(lower(self.hi)+1, SCALE))

    def show(self, digits=10):
        p = 10**digits
        a = self.lo.numerator*p//self.lo.denominator
        b = -((-self.hi.numerator*p)//self.hi.denominator)
        require(0 <= a <= b <= a+1, "printed bracket resolves all digits")
        def out(n):
            return f"{n//p}.{n%p:0{digits}d}"
        return f"[{out(a)}, {out(b)}]"


def arctan(q):
    s = sum(F((-1)**i, (2*i+1)*q**(2*i+1)) for i in range(34))
    return I(s, s+F(1, 69*q**69))


# Machin identity, also checked algebraically in joins.py.
PI = 16*arctan(5)-4*arctan(239)
SQRT2PI = (2*PI).root()
SQRT3 = I(3).root()


def coefficients():
    # For 0 <= z <= 2, exp(-z^2/2) and exp(-z^2/6) have a positive
    # lower Taylor polynomial through index 51 and an upper one through 52.
    # All omitted terms beyond the even polynomial are smaller than 10^-50.
    require(F(2**53, factorial(53)) < F(1, 10**50), "Taylor remainder")
    p = [F((-1)**i, 2**i*factorial(i)) for i in range(53)]
    q = [F((-1)**i, 6**i*factorial(i)*(2*i+1)) for i in range(53)]
    h = [F(0)]*105
    for i, a in enumerate(p):
        for j, b in enumerate(q):
            h[i+j] += a*b/(2*(i+j+1))
    return tuple([I(v) for v in row] for row in (
        p, [v/(2*i+1) for i, v in enumerate(p)], q, h,
        [F((-1)**i, 3**i*factorial(i)) for i in range(53)]))


COEFF = coefficients()


def state(z):
    require(0 <= z.lo <= z.hi <= 2, "series range")
    z2 = z*z

    def series(n):
        out = I(0)
        for c in reversed(COEFF[n]):
            out = out*z2+c
        return out

    # All function arguments are points or short rational intervals.
    # "small" covers the signed Taylor remainders after integration.
    small = I(-F(1, 10**47), F(1, 10**47))
    phi = series(0)/SQRT2PI+small
    x = I(F(1, 2))-z*series(1)/SQRT2PI+small
    w = I(F(1, 2))+z*series(2)/(SQRT2PI*SQRT3)+small
    # Integrating the product of the two Taylor polynomials on 0 <= t <= z
    # gives absolute error <= 16*10^-50 before grid rounding.
    f = I(F(1, 6))+(I(F(1, 2))-x)/2+z2*series(3)/(2*PI*SQRT3)+small
    f2 = 1/(SQRT3*(series(4)+small))
    return x, w, f, f2, phi


def around(numerator, power):
    return I(F(numerator-2, 10**power), F(numerator+3, 10**power))


def endpoints():
    # All multiplicity vectors over the 15 oriented sides of the five sites,
    # with grid D=8, total count 4..7. It suffices to group identical
    # contributions to the six counts. Keep exact multiplicities via a DP.
    # Bits 0,1 are p1,p2. Bits 2,3 are n1,n2.
    def pattern(mask):
        return (mask == 1, mask == 2, mask & 3 == 1, mask & 3 == 2,
                mask & 5 == 1, mask & 10 == 2)

    d = 8
    totals = {(0, 0, 0, 0, 0, 0, 0): 1}
    for mask in range(1, 16):
        step = (1,)+pattern(mask)
        updated = {}
        for key, multiplicity in totals.items():
            for n in range(d-key[0]):
                k = tuple(x+n*y for x, y in zip(key, step))
                updated[k] = updated.get(k, 0)+multiplicity
        totals = updated
    cases, allowed = 0, 0
    for (r, x1, x2, s1, s2, t1, t2), number in totals.items():
        if r < d//2:
            continue
        require(s1+t2 <= r and s2+t1 <= r, "disjoint groups")
        zero = all(max(a, b) >= d//2 for a, b in ((s1, s2), (x1, t2), (x2, t1)))
        require(zero == (max(x1, x2) >= d//2), "zero lower bounds force endpoint")
        cases += number
        allowed += number*int(zero)

    def choose(n, k):
        return factorial(n)//(factorial(n-k)*factorial(k))

    require(cases == sum(choose(14+r, r) for r in range(4, 8)) and
            allowed == 2*sum(choose(14+r, r) for r in range(4)), "exact padded count")
    print(f"PASS endpoint counts | D=8, {cases} lists by multiplicity, {allowed} admit zero bounds")


def thresholds():
    z1 = around(170504764261683447833529497363, 29)
    z2 = around(83792093480371996001852422673, 29)
    for z, first in ((z1, True), (z2, False)):
        def test(a):
            _, w, f, f2, _ = state(I(a))
            return w*w-f*f2 if first else w-2*f
        require(test(z.lo).lo > 0 > test(z.hi).hi, "critical root signs")
    u, w, f, f2, phi = state(z1)
    c1 = 2*u
    c2 = state(z2)[0]
    require(c1.hi < c2.lo < c2.hi < F(1, 2), "ordered thresholds")
    print(f"PASS thresholds | rho=1/2 | c1 {c1.show(12)}, c2 {c2.show(12)}")

    a = w/f
    beta = f2/w
    b = I(F(2, 3))
    B = b*z1/phi
    B1 = -b*(1+z1*z1)/(phi*phi)
    beta1 = beta*(beta-B)
    beta2 = beta1*(2*beta-B)-beta*B1
    # The two A derivatives below apply at the turning point only.
    a2 = -a*beta1
    a3 = -a*(beta2+beta*beta1)
    K = -f*f*a3/12
    kappa = -3*a2/a3
    # Independent Taylor coefficient from f(u+h)f(u-h).
    f3 = -B*f2
    f4 = (B*B-B1)*f2
    K2 = f*f4/12+w*f3/3+f2*f2/4
    require(K.lo <= K2.hi and K2.lo <= K.hi and K.lo > 0 and a2.lo > 0,
            "quartic coefficient by two expansions")
    prefactor = (2*f*w).root()/K.root().root().root()
    require(K.show(10) == K2.show(10), "matching numerical enclosures")
    print(f"PASS critical constants | kappa {kappa.show()}, K {K.show()}, "
          f"distance coefficient {prefactor.show(12)}")

    offsets = ((100, 18237786737471915814465668, 16064023301050045856313362),
               (1000, 17158716353684338882800225, 16944198022656427166272023),
               (10000, 17061210760765441310876157, 17039761702261391410796397))
    previous = I(0)
    for n, left, right in offsets:
        values = []
        for point, sign in ((left, -1), (right, 1)):
            z = around(point, 25)
            target = u+F(sign, n)
            require(state(I(z.hi))[0].hi < target.lo <= target.hi < state(I(z.lo))[0].lo,
                    "shifted allocation quantile")
            values.append(state(z)[2])
        lo, hi = values
        delta = lo*hi-f*f
        dist2 = delta+2*f*(f-hi)
        ratio = dist2.root()/delta.root().root().root()
        require(previous.hi < ratio.lo < ratio.hi < prefactor.lo, "three offset ratios")
        previous = ratio
        print(f"PASS shifted split | h=1/{n} | excess/h^4 {(delta*n**4).show(6)}, "
              f"distance/excess^(1/8) {ratio.show(6)}")


if __name__ == "__main__":
    cross_gram()
    overlaps()
    endpoints()
    thresholds()
