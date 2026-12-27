"""Certify the binary example by rational bounds, without a search routine."""
from fractions import Fraction as Q
from functools import lru_cache
from math import isqrt, factorial
from itertools import permutations
from pathlib import Path


def require(ok, reason):
    if not ok:
        raise ValueError(reason)


S = 1 << 108


def floor_at_scale(q):
    return (q.numerator * S) // q.denominator


def ceil_at_scale(q):
    return -floor_at_scale(-q)


class Box:
    """Closed interval with rational endpoints. Only elementary functions round."""

    def __init__(self, low, high=None):
        self.a = Q(low)
        self.b = self.a if high is None else Q(high)
        require(self.a <= self.b, 'empty interval')

    def __add__(self, other):
        o = box(other)
        return Box(self.a + o.a, self.b + o.b)

    __radd__ = __add__

    def __neg__(self):
        return Box(-self.b, -self.a)

    def __sub__(self, other):
        return self + (-other)

    def __mul__(self, other):
        o = box(other)
        ends = [x*y for x in (self.a, self.b) for y in (o.a, o.b)]
        return Box(min(ends), max(ends))

    __rmul__ = __mul__

    def inv(self):
        require(self.a > 0, 'nonpositive denominator')
        return Box(1/self.b, 1/self.a)

    def __truediv__(self, other):
        return self * box(other).inv()

    def sqrt(self):
        require(self.a >= 0, 'negative radicand')
        return Box(Q(isqrt(floor_at_scale(self.a*S)), S),
                   Q(isqrt(floor_at_scale(self.b*S)) + 1, S))

    def log2(self):
        return ln(self) / LOG_TWO


def box(value):
    return value if isinstance(value, Box) else Box(value)


def positive_step(lo, hi, factor):
    """Enclose the scaled product of a positive interval and a rational."""
    a, b = factor.numerator, factor.denominator
    return lo*a // b, (hi*a + b-1) // b


def log_unit(x):
    require(1 <= x <= 2, 'bad log reduction')
    y = (x-1)/(x+1)
    lo, hi = floor_at_scale(y), ceil_at_scale(y)
    left = right = 0
    for d in range(1, 68, 2):
        left += lo // d
        right += (hi+d-1) // d
        lo, hi = positive_step(lo, hi, y*y)
    # First omitted odd power is 69. Use a geometric majorant.
    return Box(Q(2*left, S), Q(2*right, S) + Q(3, 3**69))


LOG_TWO = log_unit(Q(2))


@lru_cache(None)
def log_point(x):
    require(x > 0, 'nonpositive log argument')
    n = x.numerator.bit_length() - x.denominator.bit_length()
    m = x / (Q(2)**n)
    if m < 1:
        n -= 1
        m *= 2
    return log_unit(m) + n*LOG_TWO


def ln(x):
    y = box(x)
    return Box(log_point(y.a).a, log_point(y.b).b)


@lru_cache(None)
def exp_point(x):
    if x < 0:
        return exp_point(-x).inv()
    s = 0
    while x > 1:
        x /= 2
        s += 1
    left = right = lo = hi = S
    for i in range(1, 32):
        lo, hi = positive_step(lo, hi, x/i)
        left += lo
        right += hi
    right += ceil_at_scale(Q(3, factorial(32)))
    for _ in range(s):
        left, right = left*left // S, (right*right+S-1) // S
    return Box(Q(left, S), Q(right, S))


def exp(x):
    y = box(x)
    return Box(exp_point(y.a).a, exp_point(y.b).b)


def power(x, r):
    return exp(ln(x)*r)


U = (4, 2, 2, 16)
V = (1, 1, 4, 4)
energy = sum(v*v for v in U)
prior = [Q(v*v, energy) for v in U]


def at_one(w):
    return Box(Q(sum(w)**2, sum(v*v for v in w))).log2()


@lru_cache(None)
def constant_v(t):
    require(1 <= t <= 2, 'outside cover')
    # Compute from the two row sums of square masses.
    mass = [sum(x*x for x in V[i:i+2]) for i in (0, 2)]
    moment = sum(power(Q(x, sum(mass)), t/(t+1)) for x in mass)
    return 1 + (t+1)*moment.log2()


def lower(t, p, k):
    require(1 < t < 2 and 0 < p < Q(1, 2), 'bad interior witness')
    z = p/(1-p)
    r = 1/t
    y = power(z, r)
    off = (power(z, 1-r) - y)/(1-z)
    require(0 < off.a and off.b < 1, 'indefinite witness')
    support = (1 + y*y + 2*off*y)/power(1+z, 2*r)
    numerator = U[0] + U[3] + (U[1] + U[2])*off.sqrt()
    return t*(numerator*numerator/(energy*support)).log2() + k*constant_v(t)


def evaluate(row, left, right, k):
    p, other, v, a, b, d = row
    p, v, a, b, d = map(Q, (p, v, a, b, d))
    if other == '-':
        require(v == a == b == d == 1, 'one signal must have unit mass')
        tests = [(p, v, [a, b, b, d])]
    else:
        tests = [(p, v, [a, b, b, d]), (Q(other), 1-v, [1-a, 1-b, 1-b, 1-d])]
    for x, weight, probs in tests:
        require(0 < x < 1 and weight > 0 and min(probs) > 0, 'invalid channel')
    exact = k == 2 and left == 1
    terms = []
    for j, w in enumerate(U):
        div, loss = Box(0), Box(0)
        for x, weight, probs in tests:
            mass = (x, 1-x)[j//2] * (x, 1-x)[j%2]
            a_j = probs[j]
            if exact:
                require(weight*mass == a_j*Q(w, sum(U)), 'exact posterior mismatch')
            div += a_j*ln(a_j/weight)
            loss -= a_j*ln(mass)
        terms.append((div, loss))
    # At the special left endpoint the posterior identity proves equality.
    for t in ([right] if exact else [left, right]):
        moment = sum(q*exp(div + loss/t) for q, (div, loss) in zip(prior, terms))
        yield (t*moment.log2() + k*constant_v(t)).b


def cover(rows, k, limit):
    edge, top = Q(1), Q(0)
    for fields in rows:
        tag, start, end, *channel = fields
        left, right = Q(start), Q(end)
        require(int(tag) == k and left == edge < right <= 2, 'gap or overlap')
        top = max(top, *evaluate(channel, left, right, k))
        require(top <= limit, 'channel exceeds cap')
        edge = right
    require(edge == 2, 'incomplete cover')
    return top


def reject(rows, k, limit, reason):
    try:
        cover(rows, k, limit)
    except ValueError as err:
        require(str(err) == reason, 'unexpected cause of rejection')
        return
    raise RuntimeError('damaged certificate accepted')


def outward(x, digits=14):
    unit = 10**digits
    def fmt(n):
        return f'{n//unit}.{n%unit:0{digits}d}'
    return f'[{fmt(int(x.a*unit))}, {fmt(-((-x.b*unit)//1))}]'


def isolated_type():
    """Enumerate the 24 position permutations and all five rounding choices."""
    full = set(permutations(range(4)))  # cell xy is encoded as 2*x+y
    seed = [(0, 1, 2, 3), (0, 1, 3, 2), (1, 0, 2, 3),
            (1, 0, 3, 2), (0, 3, 2, 1)]
    totals = dict.fromkeys(full, 0)
    draws = 0
    for order in full:
        support = [tuple(word[i] for i in order) for word in seed]
        require(len(set(support)) == 5 and set(support) <= full, 'wrong type')
        rows = {tuple(z//2 for z in w) for w in support}
        cols = {tuple(z%2 for z in w) for w in support}
        require(len(rows) == 2 and len(cols) == 4, 'projection size')
        for short in support:
            counts = {w: 5-int(w == short) for w in support}
            require(sum(counts.values()) == 24, 'lost type mass')
            sq = sum((counts.get(w, 0)-1)**2 for w in full)
            require(Q(sq, 24) == Q(23, 6), 'type variance')
            for word, count in counts.items():
                totals[word] += count
            draws += 1
    require(draws == 120 and set(totals.values()) == {draws}, 'biased type')
    print('PASS: 120 equiprobable type estimates')


def main():
    isolated_type()
    lines = Path(__file__).with_name('cover.tsv').read_text(encoding='ascii').splitlines()
    groups = [[], [], []]
    for line in lines[1:]:
        row = line.split('\t')
        require(len(row) == 9 and row[0] in ('0', '1', '2'), 'bad row')
        groups[int(row[0])].append(row)
    require(list(map(len, groups)) == [32, 33, 5], 'incorrect row counts')
    endpoints = [
        ('1.8098947444741371', '0.14485363818999644', '1.19362046590', '1.19362046594'),
        ('1.7618337433075821', '0.12130182681357565', '2.66516902474', '2.66516902478')]
    results = []
    for k, params in enumerate(endpoints):
        t, p, bound, limit = map(Q, params)
        lo = lower(t, p, k).a
        hi = cover(groups[k], k, limit)
        require(bound <= lo <= hi <= limit, 'bracket failure')
        results.append(Box(lo, hi))
    u, joint = results
    v = at_one(V)
    pinned = at_one(U) + 2*v
    other_top = cover(groups[2], 2, pinned.a)
    require(other_top < pinned.a, 'no strict slack away from equality')
    gain = u+v-joint
    require(gain.a > Q('0.08484'), 'insufficient gap')
    require(u.a > Q('1.16') and v.a > Q('1.54') and joint.b < Q('2.70'), 'budget')
    require(Q('2.75001381444') < (u+v).a <= (u+v).b < Q('2.75001381445'), 'separate bound')
    require(Q('2.66516902475') < joint.a <= joint.b < Q('2.66516902478'), 'joint bound')
    require(Q('1.19362046591774') < u.a <= u.b < Q('1.19362046592004'), 'U enclosure')
    require(Q('2.66516902475830') < joint.a <= joint.b < Q('2.66516902476910'), 'joint enclosure')
    t = Q(endpoints[0][0])
    require((u.a-Q('1.16'))/t > Q('0.0185759'), 'U exponent')
    require(v.a-Q('1.54') > Q('0.0163933'), 'V exponent')
    require((joint.b-Q('2.70'))/2 < -Q('0.01741548761'), 'joint exponent')
    require(((u+v).a-Q('2.70'))/(t+1) > Q('0.0177991'), 'split exponent')
    for label, result in [('U', u), ('V', v), ('separate', u+v), ('joint', joint),
                          ('saving', gain), ('two copies of V with U', pinned)]:
        print(label, outward(result))
    # Destructive controls. Break coverage, keep probabilities valid but
    # destroy the first test law, and perturb only the equality witness.
    cap = Q(endpoints[0][3])
    reject(groups[0][1:], 0, cap, 'gap or overlap')
    reject([], 0, cap, 'incomplete cover')
    altered = [row[:] for row in groups[0]]
    altered[0][3:5] = ['1/2', '1/2']
    reject(altered, 0, cap, 'channel exceeds cap')
    altered = [row[:] for row in groups[2]]
    altered[0][6] = '1/2'
    reject(altered, 2, pinned.a, 'exact posterior mismatch')
    print('PASS: 32 + 33 + 5 intervals and four negative controls')


if __name__ == '__main__':
    main()
