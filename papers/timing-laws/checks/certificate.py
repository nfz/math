"""Outward integer intervals for the sliding-window enclosure and the reversal.

Every interval endpoint is an integer divided by SCALE. The certificate uses
only +, -, *, //, comparisons, and integer square roots. No floating point,
special function library, data file or external package is used.
"""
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


def positive_log_ratio(r):
    # log(r)=2 atanh((r-1)/(r+1)), with a geometric upper tail.
    x = (r-1)/(r+1)
    x2 = x*x
    require(0 < x.lo and x.hi < rat(7,10).lo, "log argument")
    y, power = box(0), x
    for k in range(92):
        y = y + power/(2*k+1)
        power = power*x2
    return I(2*y.lo, (2*(y+power/(185*(1-x2)))).hi)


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


def normal_tail_sq(y):
    # Q(sqrt(y)). For y>=64 use Q(x)<=exp(-x^2/2)<2^-32.
    require(y.lo >= 0, "negative tail argument")
    if y.lo >= 64*SCALE:
        return I(0,rat(1,2**32).hi)
    z = rat(1,2)-PHI0*y.root()*alternating_exp(y/2, True)
    return I(max(0,z.lo), min(SCALE//2,z.hi))


def integrated_tail(v, p2, k2):
    # Integral from k to infinity of u*v^(-3/2)*exp(-u^2/(2v))*Q(u/p).
    if k2.hi == 0:
        return (1-(v/(v+p2)).root()) / (2*v.root())
    z = alternating_exp(k2/(2*v))*normal_tail_sq(k2/p2)
    w = (v/(v+p2)).root()*normal_tail_sq(k2*(1/v+1/p2))
    return (z-w)/v.root()


def lower(n):
    # n equal intervals of length 1/(2n) in the observed first half.
    # The first decision contributes zero. All others use the observed prefix.
    h = rat(1,2*n)
    gain = box(0)
    for side in (1,-1):
        for i in range(1,n):
            s, end = i*h, (i+1)*h
            if side == 1:
                p2, low, high = 4*s, 4-4*s-3*end, 4-4*s
            else:
                p2, low, high = s, 1-s, 1-s+3*end
            k2 = 3*low*high*positive_log_ratio(high/low)/(high-low)
            area = (integrated_tail(high,p2,box(0))
                    -integrated_tail(high,p2,k2)+integrated_tail(low,p2,k2))
            require(area.lo > 0, "gain not certified")
            gain = gain + h*area*rat(3,2)
    return PHI0*(1+gain)


def upper(n):
    # Prefix variances in [1/2,2]. Split at the sign change u=1.
    require(n % 3 == 0, "split at one")
    c, d = rat(1,2).root(), box(2).root()
    total = box(0)
    h = rat(3,2*n)
    for i in range(n):
        left, right = rat(1,2)+h*i, rat(1,2)+h*(i+1)
        before = (i+1)*3 <= n
        dist = (1-left) if before else (right-1)
        variance = rat(1,2) if before else box(2)
        A = PHI0*(d-c)*dist/((left+rat(1,2))*(left+2))
        B = left.root()/(2*(right+variance)*(right+variance).root())
        total = total+h*(PHI0/left.root())*(A*A)/(2*B)
    return PHI0*(c+rat(1,2))+total/2


def reversal():
    d = rat(1,1024)
    t = 2+2*d
    factor = (1+d).root()
    return (PHI0/t.root()*(normal_tail_sq(box(1))/2*(1+d.root()-factor)
                           -2*box(2).root()*(factor-1)))


if __name__ == "__main__":
    print("Machin pi", PI.show(15))
    print("phi(0)", PHI0.show(15))
    print("Phi(-1)", normal_tail_sq(box(1)).show(15))
    low, high, gap = lower(256), upper(192), reversal()
    print("half window lower, 256 time intervals", low.show())
    print("half window upper, 192 variance intervals", high.show())
    print("unequal lengths, lower bound on B minus A", gap.show())
    require(low.lo > rat(4194,10000).hi, "lower certificate")
    require(high.hi < rat(4821,10000).lo, "upper certificate")
    require(gap.lo > rat(2987,10**7).hi, "reversal certificate")
    print("PASS integer enclosures")
