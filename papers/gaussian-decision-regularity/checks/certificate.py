"""Interval operations shared with the timing experiments, used by pairs.py."""
from math import isqrt

SCALE = 10**42


def require(ok, label):
    if not ok:
        raise ArithmeticError(label)


def ceil_div(a, b):
    return -((-a)//b)


class I:
    __slots__ = ("lo", "hi")

    def __init__(self, lo, hi):
        require(lo <= hi, "inverted interval")
        self.lo = lo
        self.hi = hi

    def __neg__(self):
        return I(-self.hi, -self.lo)

    def __add__(self, y):
        y = box(y)
        return I(self.lo+y.lo, self.hi+y.hi)

    __radd__ = __add__

    def __sub__(self, y):
        return self + (-box(y))

    def __rsub__(self, y):
        return box(y) + (-self)

    def __mul__(self, y):
        y = box(y)
        candidates = (self.lo*y.lo, self.lo*y.hi, self.hi*y.lo, self.hi*y.hi)
        return I(min(candidates)//SCALE, ceil_div(max(candidates), SCALE))

    __rmul__ = __mul__

    def __truediv__(self, y):
        y = box(y)
        require(y.lo > 0, "nonpositive divisor")
        return self * I(SCALE**2//y.hi, ceil_div(SCALE**2, y.lo))

    def __rtruediv__(self, y):
        return box(y) / self

    def root(self):
        require(self.lo >= 0, "negative square root")
        low = isqrt(self.lo*SCALE)
        high = isqrt(self.hi*SCALE)
        return I(low, high+int(high*high < self.hi*SCALE))

    def show(self, digits=12):
        divisor = SCALE//(10**digits)
        return "[%s, %s]" % (decimal(self.lo//divisor, digits),
                              decimal(ceil_div(self.hi, divisor), digits))


def decimal(n, digits):
    sign = "-" if n < 0 else ""
    q, r = divmod(abs(n), 10**digits)
    return sign+str(q)+"."+str(r).zfill(digits)


def box(x):
    if isinstance(x, I):
        return x
    require(type(x) is int, "only exact inputs")
    return I(x*SCALE, x*SCALE)


def rat(a, b=1):
    require(type(a) is int and type(b) is int and b > 0, "invalid rational")
    return I(a*SCALE//b, ceil_div(a*SCALE,b))


def atan_inverse(d):
    # Alternating arctangent series. 40 terms below, 41 terms above.
    s = sum((rat((-1)**k, (2*k+1)*d**(2*k+1)) for k in range(40)), box(0))
    return I(s.lo, (s+rat(1,81*d**81)).hi)


PI = 16*atan_inverse(5)-4*atan_inverse(239)
PHI0 = 1/(2*PI).root()
require(PI.lo > rat(314159,100000).hi and PI.hi < rat(314160,100000).lo,
        "Machin identity")


def alternating_exp(x, integrate=False):
    # For x>=0, even and odd Taylor polynomials bracket exp(-x).
    # The integrated version brackets integral_0^1 exp(-x*t*t) dt.
    require(0 <= x.lo and x.hi <= 33*SCALE, "Taylor range")
    term, total = box(1), box(1)
    for k in range(1, 181):
        term = term*x/k
        delta = term/(2*k+1) if integrate else term
        total = total-delta if k % 2 else total+delta
    final = term*x/181
    if integrate:
        final = final/363
    return I(max(0,(total-final).lo),total.hi)
