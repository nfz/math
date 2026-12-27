"""Recompute the binary excess interval from scratch. Python 3.9+, no imports
from the historical calculations or from other files in this directory.
All bounds, including logarithmic remainders, use integers or fractions.
"""

from bisect import bisect_right
from fractions import Fraction as Q
from itertools import product

N, H, J, SCALE = 512, 100, 512, 10**12
T, GRID, LAST = 128, 128, 58
STATES = ((3, 1), (5, 2), (6, 2), (10, 5), (11, 5), (5, 1),
          (9, 3), (8, 4), (8, 1), (10, 4), (11, 3), (13, 7))


def check(condition, reason):
    if not condition:
        raise ArithmeticError(reason)


def ln_bounds(x):
    check(1 < x <= 3, "logarithm range")
    z = (x - 1) / (x + 1)
    lo = sum(2 * z**p / p for p in range(1, 81, 2))
    return lo, lo + 2 * z**81 / (81 * (1 - z*z))


def minimum_law():
    """Under the biased law, a common step counts three times.
    Count downward records by reversing the prefix at its minimum.
    Recover the positive suffix counts by subtracting all later minima.
    """
    powers = [3**j for j in range(N+1)]
    down = [1]
    record = [1]
    positive = [1]
    entries = [(1 << N, 1, 0, 0)]
    for k in range(1, N+1):
        down = [a + 3*b if p < (1 << k) else 0
                for p, a, b in zip(powers, down+[0], [0]+down)]
        record.append(sum(down))
        positive.append(4**k - sum(record[i] * positive[k-i] for i in range(1, k+1)))
        check(positive[-1] > 0, "positive suffix weight")
        for j, count in enumerate(down):
            if count:
                entries.append((powers[j] << (N-k), count, k, j))

    points, cdf = [], [0]
    K = L = 0
    for value, count, k, j in sorted(entries):
        mass = count * positive[N-k]
        points.append(value)
        cdf.append(cdf[-1]+mass)
        K += mass*k
        L += mass*j
    den = 4**N
    check(cdf[-1] == den and len(set(points)) == len(points), "minimum distribution")
    l2, u2 = ln_bounds(Q(2))
    l3, u3 = ln_bounds(Q(3))
    check(u2 < Q(693148, 10**6), "logarithm rounding")
    lo, hi = (K-L*u3/l2)/den, (K-L*l3/u2)/den
    base = int(SCALE * lo)
    check(base == 1066692858174 and base < SCALE*lo <= SCALE*hi < base+1, "walk")

    def tail(x):
        # Right bisection excludes a minimum exactly equal to x.
        pos = bisect_right(points, (x.numerator << N) // x.denominator)
        return Q(den - cdf[pos], den)
    return base, tail


def survival(x, steps):
    """Weights of paths staying strictly above x through each time."""
    live = [int(x < 1)]
    yield sum(live)
    powers = [3**j * x.denominator for j in range(steps+1)]
    for k in range(1, steps+1):
        barrier = x.numerator << k
        live = [a+3*b if p > barrier else 0
                for p, a, b in zip(powers, live+[0], [0]+live)]
        yield sum(live)


def gain(w, tail):
    # Integrate in the lower threshold t. The decreasing partner
    # s=(w-t)/d is largest on the left of each cell.
    d = int(w)
    beta = w-d
    check(d >= 1 and 0 < beta < 1, "nonintegral trigger")
    dt = (w/(d+1)-beta)/J
    total = 0
    for cell in range(J):
        left = beta+cell*dt
        right = left+dt
        high = (w-left)/d
        gap = tail(right/w)+beta*tail(high/w)-1-beta*(d-1)/w
        if gap > 0:
            weight = min(1/right, 1/(beta*d*high))
            total += int(gap*dt*weight*SCALE*10**6/693148)
    return total


def bonus(tail):
    gains = {Q(3**j, 2**(j+k)): 0 for j, k in STATES}
    hits = {}
    for w in gains:
        gains[w] = gain(w, tail)
        live = list(survival((w-int(w))/w, H))
        # At step i, subtract all surviving paths from all extensions.
        hits[w] = [4*a-b for a, b in zip(live, live[1:])]
        check(min(hits[w]) >= 0, "first crossing weights")

    # Only states reachable at each time are needed. The integer
    # recursion rounds each restart separately. In parallel evaluate
    # the best policy with no rounding after computing the cell gains.
    unit = Q(1)
    reachable = [{unit}]
    for _ in range(H):
        reachable.append({max(unit, w*f/2) for w in reachable[-1] for f in (1, 3)})
    root, exact_root = [], []
    prev = {}
    for a, states in enumerate(reversed(reachable)):
        cur = {}
        for w in states:
            floor_val = exact = 0
            if a:
                l, r = prev[max(unit, w/2)], prev[3*w/2]
                floor_val = (l[0]+3*r[0])//4
                exact = l[1]+3*r[1]  # denominator 4**a
            if w in gains:
                floor_stop, exact_stop = gains[w], gains[w] * 4**a
                for i, weight in enumerate(hits[w][:a], 1):
                    floor_stop += weight * root[a-i] // 4**i
                    exact_stop += weight * exact_root[a-i]
                floor_val = max(floor_val, floor_stop)
                exact = max(exact, exact_stop)
            check(floor_val * 4**a <= exact, "rounding direction")
            cur[w] = (floor_val, exact)
        prev = cur
        root.append(cur[unit][0])
        exact_root.append(cur[unit][1])
    return list(gains.values()), root[-1], exact_root[-1] // 4**H


def lower():
    base, tail = minimum_law()
    for x in (Q(0), Q(1), Q(1, 2), Q(3, 4), Q(7, 15), Q(8, 15), Q(11, 27), Q(16, 27)):
        check(list(survival(x, N))[-1] == tail(x)*4**N, "barrier survival")
    gap = tail(Q(7, 15))+Q(11, 16)*tail(Q(8, 15))-1
    check(Q(57, 1000) < gap < Q(58, 1000), "two-threshold example")
    gains, extra, exact = bonus(tail)
    check(gains[0] == 14852457234 and gains[0]*27//256 == 1566470098, "one prefix")
    check(extra == 9936492798 and base+extra == 1076629350972, "lower certificate")
    print("Biased law: 8 strict barriers checked, 0.057 < gap < 0.058")
    print("Cell sums in trigger order:", *gains)
    print("Walk + bonus in 10^-12 bits:", base, "+", extra, "=", base+extra)
    print("Bonus with only the cell and final floors:", exact)
    return dict(zip(STATES, gains)), base, extra


def count_targets():
    """Compute 1-B directly by minimizing U minus the stopped reward.
    At time T the complement is (U-1)_+. At time k its scale is 2**(2*T-k).
    """
    powers = [3**j for j in range(T+1)]
    for i in range(GRID, LAST-1, -1):
        row = [max(0, p-(1 << T)) for p in powers]
        for k in range(T-1, -1, -1):
            size = 1 << k
            def stop(p):
                r = p % size
                value = p-r if GRID*r < i*size else p
                return value << (2*(T-k))
            row = [min(stop(p), a+b) for p, a, b in zip(powers, row, row[1:])]
        yield i, Q(row[0], 4**T)


def replay(n, targets):
    """One full labeled realization. Each plan is a function of input prefixes.
    The leaf table has units 1/(2**n * GRID) for the five small horizons.
    """
    size = 1 << n
    words = list(product((0, 1), repeat=n))
    residual = {}
    for x in words:
        for y in words:
            p = GRID
            for a, b in zip(x, y):
                if a == 0:
                    check(p % 2 == 0, "leaf scale")
                    p = p//2 * (1+2*b)
            residual[x, y] = p

    def best(x=(), y=()):
        if len(x) == n:
            return residual[x, y], {}
        choices = []
        plan = {}
        for bit in (0, 1):
            prefix = x+(bit,)
            outputs = [best(prefix, y+(b,)) for b in (0, 1)]
            b = int(outputs[1][0] > outputs[0][0])
            val, child = outputs[b]
            plan[prefix] = b
            plan.update(child)
            choices.append(val)
        return min(choices), plan

    weights = []
    def remove(request=None):
        avail, plan = best()
        mass = avail if request is None else request
        check(0 < mass <= avail <= GRID, "plan capacity")
        for x in words:
            y = tuple(plan[x[:k]] for k in range(1, n+1))
            residual[x, y] -= mass
            check(residual[x, y] >= 0, "overdrawn leaf")
        weights.append(mass)

    for i, f in targets:
        while len(weights) < int(size*f):
            remove(i)
    initial = weights[:]
    while sum(weights) < GRID*size:
        remove()
    check(sum(weights) == GRID*size and not any(residual.values()), "labeled realization")
    return initial, weights


def upper():
    targets = list(count_targets())
    check(len(targets) == 71, "level count")
    l2, u2 = ln_bounds(Q(2))
    prior, M = Q(0), Q(1)
    lo = hi = Q(0)
    for i, f in targets:
        check(prior <= f <= 1, "cumulative counts")
        p = Q(i, GRID)*(f-prior)
        M -= p
        if i < GRID:
            l, u = ln_bounds(Q(GRID, i))
            lo += p*l/u2
            hi += p*u/l2
        prior = f
    check(Q("0.45182687339") < M < Q("0.45182687340"), "residual mass")
    check(Q("0.11900286727") < lo <= hi < Q("0.11900286728"), "first stages")
    l, u = ln_bounds(1/M)
    loss_lo, loss_hi = lo+M*(1+l)/u2, hi+M*(1+u)/l2
    check(Q("1.28871624881") < loss_lo <= loss_hi < Q("1.28871624882"), "upper certificate")
    print("Uniform law: 71 stages, 0.45182687339 < M < 0.45182687340")
    print("0.11900286727 < prefix cost < 0.11900286728")
    print("1.28871624881 < construction bound < 1.28871624882")
    for n in range(1, 6):
        prefix, weights = replay(n, targets)
        print(f"n={n}: {len(prefix)} scheduled, {len(weights)-len(prefix)} greedy, {4**n} leaves")
        if n == 3:
            print("n=3 numerators over 1024:", *weights)
            example = (prefix, weights[len(prefix):])
    return M, (lo, hi), (loss_lo, loss_hi), example


if __name__ == "__main__":
    lower()
    upper()
