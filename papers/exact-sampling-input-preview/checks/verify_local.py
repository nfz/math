"""Local P38 examples. Python 3.9+ standard library, no input data files.

Counts and finite entropy excesses are exact integers or fractions. Approximate
numbers are marked separately. All checks remain active under python -O.
"""
from collections import Counter
from fractions import Fraction as F
from functools import lru_cache
from itertools import product
from math import comb, erfc, exp, gcd, log, pi, sqrt


def require(condition, message):
    if not condition:
        raise ArithmeticError(message)


# An entry (length, count) means count different cells, each of mass 2^-length.
def law(h, cells):
    weights = Counter()
    for length, count in cells:
        weights[length-h] += F(count, 2**length)
    require(sum(weights.values()) == 1, "invalid row")
    return weights


A = law(4, [(3, 4), (5, 16)])
B = law(4, [(2, 2), (6, 32)])
U = law(4, [(4, 16)])
D = law(4, [(1, 1), (6, 32)])
R = law(4, [(2, 1), (4, 4), (5, 16)])
S = law(4, [(3, 4), (4, 4), (6, 16)])
P = law(5, [(4, 8), (6, 32)])
Q = law(5, [(3, 1), (5, 24), (7, 16)])


def moments(row):
    return tuple(sum(p*x**j for x, p in row.items()) for j in (1, 2, 3))


def integer_rows(rows):
    den = 1
    for row in rows:
        for p in row.values():
            den *= p.denominator // gcd(den, p.denominator)
    counts = [{x: int(p*den) for x, p in row.items()} for row in rows]
    require(all(sum(row.values()) == den for row in counts), "wrong denominator")
    return den, counts


def excess(tail, first, den):
    require(tail[0] == den and tail[-1] > 0, "support or denominator")
    require(all(x >= y for x, y in zip(tail, tail[1:])), "not a tail")
    return F(sum(tail[1:]), den) + first


def advance(tail, row, lo, hi):
    # All thresholds at once. For increment x the old support shifts by x.
    result = [0] * (len(tail) + hi-lo)
    for x, count in row.items():
        shift = x-lo
        values = [tail[0]]*shift + tail + [0]*(hi-x)
        result = [old + count*y for old, y in zip(result, values)]
    return result


def sequential(rows, horizons):
    den, actions = integer_rows(rows)
    lo = min(map(min, rows))
    hi = max(map(max, rows))
    best, values = [1], {}
    for n in range(1, max(horizons)+1):
        candidates = [advance(best, row, lo, hi) for row in actions]
        previous = best
        best = list(map(max, zip(*candidates)))
        if U in rows:
            require(best[-n*lo] == den**n, "absorbing side not certain")
            require(all(x >= den*y for x, y in zip(best[-lo:], previous)),
                    "identity action lost a threshold")
        if n in horizons:
            values[n] = excess(best, n*lo, den**n)
    return values


def scheduled(rows, times):
    # Work backwards on the exact vector of success counts. Announcement
    # choices maximize only AFTER summing the branches of the next output.
    n = len(times)
    den, actions = integer_rows(rows)
    lo = min(map(min, rows))
    hi = max(map(max, rows))
    require(all(0 <= t <= j for j, t in enumerate(times)), "invalid schedule")
    require(tuple(sorted(times)) == times, "queue expects ordered announcements")

    @lru_cache(None)
    def solve(j, known):
        if j == n:
            require(not known, "leftover index")
            return [1]
        candidates = []
        for new in product(range(len(rows)), repeat=times.count(j)):
            pending = known + new
            future = solve(j+1, pending[1:])
            candidates.append(advance(future, actions[pending[0]], lo, hi))
        return list(map(max, zip(*candidates)))

    best = solve(0, ())
    solve.cache_clear()
    return excess(best, lo*n, den**n)


def add(hist, row):
    out = Counter()
    for i, p in hist.items():
        for j, q in row.items():
            out[i+j] += p*q
    return out


def full_pair(rows, limit):
    # Independent mass convolution over all word compositions. No adaptive DP.
    den, (left, right) = integer_rows(rows)
    lo = min(map(min, rows))
    hi = max(map(max, rows))
    hists = [{0: 1}]
    for n in range(1, limit+1):
        prev = hists[0]
        hists = [add(hist, left) for hist in hists] + [add(hists[-1], right)]
        profiles = []
        for hist in hists:
            accum, rev = 0, []
            for t in range(hi*n, lo*n-1, -1):
                accum += hist.get(t, 0)
                rev.append(accum)
            require(accum == den**n, "missing mass")
            profiles.append(rev[::-1])
        best = list(map(max, zip(*profiles)))
        yield n, excess(best, lo*n, den**n), profiles, prev, den


def check_full():
    require(moments(P) == moments(Q) == (0, 1, 0), "equal third moments")
    online = sequential([A, U], set(range(1, 65)))
    for n, value, profiles, prev, den in full_pair([A, U], 64):
        central = comb(n-1, (n-1)//2)
        plus = F(n*central, 2**n)
        ppos = (1 - F(comb(n, n//2) if n % 2 == 0 else 0, 2**n))/2
        pprev = (1 - F(central if n % 2 else 0, 2**(n-1)))/2
        require(value == plus + pprev/2, "full random walk")
        require(online[n] == 2*plus - ppos, "sequential random walk")
        require(all(max(v) == max(v[:2]) for v in list(zip(*profiles))[n+1:]),
                "upper tail outside final two walk lengths")
    print("A,U exact formulas for 1..64. At 64 full", value, "sequential", online[64])
    for n, value, profiles, prev, den in full_pair([P, Q], 64):
        gain = 0
        for t, (x, y) in enumerate(zip(*profiles[:2]), -2*n):
            if (t-(n-1)) % 2 == 0:
                require(8*(y-x) == den*(3*prev.get(t, 0)+prev.get(t-2, 0)),
                        "parity gain identity")
                gain += y-x
        require(F(gain, den**n) == F(1, 2) and value >= F(1, 2), "half bit")
    print("P,Q parity gain 1/2 for 1..64. At 64 full %.9f" % value)


def check_sliding():
    for rows, target in (([A, B], (395, 433, 441, 467, 256)),
                         ([U, B], (344, 379, 410, 467, 128))):
        for n in (4, 6, 8, 10):
            w = n//2
            schedules = [(0,)*n, tuple(max(0, j-w) for j in range(n)),
                         (0,)*(w+1)+tuple(range(w+1, n)), tuple(range(n))]
            values = [scheduled(rows, r) for r in schedules]
            require(values == sorted(values), "schedule order")
            if n == 8:
                require(values == [F(x, target[-1]) for x in target[:-1]], "n=8")
                print("A,B" if rows[0] == A else "U,B",
                      "n=8, w=4. Full, sliding, initial, sequential",
                      *(str(x) for x in values))
            if n == 4 and rows[0] == A:
                require(values[0] == values[1] == values[2], "small horizon ties")


def check_sequential():
    require(moments(R) == (0, F(3, 2), F(-3, 2)) and
            moments(S) == (0, F(3, 2), F(3, 2)), "third moments")
    require(moments(B) == (0, 4, 0) and moments(D)[0] < 0, "other rows")
    phi1 = exp(-0.5)/sqrt(2*pi)
    a = sqrt(1.5)
    for rows, label, b, coefficient, expected in (
        ([R, S], "R,S", a, 2*phi1/3, ("1.5230321245", "1.6348576682")),
        ([R, S, B], "R,S,B", 2, 2*phi1/(a*a*(a+2)), None)):
        values = sequential(rows, {1, 2, 3, 256, 512, 1024})
        # Direct maximization for each threshold on a small tree.
        for n in range(1, 4):
            def tree(k, t):
                if not k:
                    return F(t <= 0)
                return max(sum(p*tree(k-1, t-x) for x, p in row.items())
                           for row in rows)
            require(values[n] == sum(tree(n, t) for t in range(1-2*n, 2*n+1))-2*n,
                    "independent small tree")
        if expected:
            require(tuple("%.10f" % values[n] for n in (512, 1024)) == expected,
                    "printed equal variance values")
        residual = [float(values[n]) - (b-a)*sqrt(2*n/pi) - coefficient*log(n)
                    for n in (256, 512, 1024)]
        if b == 2:
            require(["%.9f" % x for x in residual] ==
                    ["0.488848825", "0.490289447", "0.491208581"], "unequal variance values")
        print("%s kappa %.11f. Excess at 512,1024 %.10f %.10f" %
              (label, coefficient, values[512], values[1024]))
        print("Residuals after both terms at 256,512,1024",
              *("%.9f" % x for x in residual))
    # The zero-variance row is an identity action. Once the threshold is
    # reached the upper tail is one. Adding a negative-drift option is legal.
    for rows in ([U, R, S], [U, R, S, D]):
        for n in (1, 2, 3, 4):
            value = sequential(rows, {n})[n]
            require(value >= scheduled(rows, (0,)*n), "identity and drift order")
            require(value == scheduled(rows, tuple(range(n))), "identity and drift check")
    print("Identity step with skew rows, with and without a drift row, n=1..4")


def approx_bounds(a, b, alpha, bins):
    root = sqrt(2*pi)
    L = (b-a)/root
    span, delta = min(0.5, 1-alpha), b*b-a*a
    gain = 0.0
    for r, sign in ((b, -1), (a, 1)):
        if not r:
            continue
        for j in range(bins):
            s = span*(j+0.5)/bins
            base = r*r*(1-s)
            low, high = sorted([base, base+sign*delta*s])
            gain += (span/bins)*delta*low*(1-sqrt(low/(low+r*r*s)))/(4*root*high**1.5)
    phi = lambda x: exp(-x*x/2)/root
    loss = (L*(a/b)**3*(1-sqrt(1-alpha))**2 if a else
            b*alpha**2/4*min(3*phi(1)/16, phi(0.5)*erfc(sqrt(2))/2))
    require(L < L+gain < 2*L-loss < 2*L, "strict estimates")
    return L+gain, 2*L-loss


def check_integrals():
    for a in (1, 0):
        bounds = approx_bounds(a, 2, 0.5, 8192)
        coarse = approx_bounds(a, 2, 0.5, 4096)
        require(abs(bounds[0]-coarse[0]) < 1e-8, "midpoint refinement")
        if a:
            require("%.8f %.8f" % bounds == "0.41593430 0.79360658", "window values")
        print("Illustrative quadrature a=%d b=2 alpha=1/2, %.8f %.8f" % (a, *bounds))


if __name__ == "__main__":
    check_full()
    check_sliding()
    check_integrals()
    check_sequential()
    print("PASS local examples")
