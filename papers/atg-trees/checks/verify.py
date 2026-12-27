"""Independent finite checks and integer enclosures for the tree formulas."""
from collections import Counter
from fractions import Fraction as F
from itertools import combinations, permutations, product
from math import factorial, isqrt


def require(condition, description):
    if not condition:
        raise ArithmeticError(description)


def crosses(side, marks):
    return int(bool(side & marks) and bool((~side) & marks))


def crossing(a, b):
    # Orient every side away from mark zero.
    return bool((a & b) and (a & ~b) and (b & ~a))


def uncross():
    counts = [0, 0]
    pairs = [a | b for a, b in combinations((1, 2, 4, 8, 16), 2)]
    for receivers in range(3, 32, 2):
        cuts = [a for a in range(2, 32, 2) if crosses(a, receivers)]
        for a, b in combinations(cuts, 2):
            if not crossing(a, b):
                continue
            use_intersection = bool(a & b & receivers)
            c, d = (a & b, a | b) if use_intersection else (a & ~b, b & ~a)
            require(c in cuts and d in cuts, "lost a receiver split")
            gain = {e: crosses(a, e) + crosses(b, e) - crosses(c, e) - crosses(d, e)
                    for e in range(1, 32)}
            require(min(gain.values()) >= 0, "a label got more expensive")
            require(sum(gain[e] for e in pairs) > 0, "pair sum did not decrease")
            counts[use_intersection] += 1
    require(min(counts) > 0, "missing branch")
    # Mutating the rule to unconditional intersection creates a helper-only side.
    a, b, receivers = 0b1010, 0b1100, 0b0111
    require(crossing(a, b) and crosses(a, receivers) and crosses(b, receivers)
            and not crosses(a & b, receivers), "negative control missed")
    print("Five marks, differences and intersection cases", *counts)


def tours():
    marks = (1, 2, 4, 8)
    cuts = range(2, 16, 2)
    cases = 0
    for size in range(1, len(cuts) + 1):
        for sides in combinations(cuts, size):
            if any(crossing(a, b) for a, b in combinations(sides, 2)):
                continue
            weights = {a: 1 + (i + 1)**2 for i, a in enumerate(sides)}
            width = {e: sum(w * crosses(a, e) for a, w in weights.items())
                     for e in range(1, 16)}
            for e in width:
                subset = [x for x in marks if x & e]
                cycles = {}
                for order in permutations(subset):
                    steps = [order[i-1] | x for i, x in enumerate(order)]
                    cycles[order] = sum(width[pair] for pair in steps)
                require(min(cycles.values()) == 2 * width[e], "tour length")
                for x, y in combinations(subset, 2):
                    require(min(v for o, v in cycles.items() if o[:2] == (x, y))
                            == 2 * width[e], "missing prescribed adjacency")
                cases += 1
    require(cases > 100, "tour coverage")
    print("Four marks, laminar support and subset tests", cases)


def triangle():
    # Three edges xy, yz, zx in cyclic order. The column representation
    # consists of three scalar ones. Each edge word has two base-four letters.
    letters = list(product(range(4), repeat=2))
    words = list(product(letters, repeat=3))
    g = 4

    def forms(word):
        x, y, z = word
        return tuple(sum(u*u - 2*g*u + 2*u*v for u, v in zip(a, b))
                     for a, b in ((x, y), (y, z), (z, x)))

    def distance(word):
        return sum((sum(column) - g)**2 for column in zip(*word))

    for w in words:
        require(sum(forms(w)) + 2*g*g == distance(w), "nonlocal expansion")
    good = [w for w in words if distance(w) == 0]
    joint = Counter(forms(w) for w in good)
    target = min(joint, key=lambda key: (-joint[key], key))
    kept = [w for w in words if forms(w) == target]
    require(len(kept) == joint[target] > 1 and all(distance(w) == 0 for w in kept),
            "spurious or empty diagonal")
    for i in range(3):
        require(len({(w[i], w[(i+1) % 3]) for w in kept}) == len(kept),
                "local labels failed to distinguish words")
    leaked = sum(1 for w in words if forms(w)[:2] == target[:2] and distance(w))
    require(leaked > 0, "missing local test was not detected")
    print("Triangle equation words, exact diagonal, leakage after deletion",
          len(good), len(kept), leaked)


def powers():
    # A helper selects one of three spokes per block.
    # Each selected spoke has alphabet 2^3. The helper stays off each cut.
    sizes = []
    for n in range(1, 8):
        total = 0
        for word in product((1, 2, 4), repeat=n):
            bits = min(sum(3 for i in word if b & i) for b in range(1, 7))
            total += 1 << bits
        by_type = sum(factorial(n) // (factorial(a) * factorial(b) * factorial(n-a-b))
                      * (8 ** min(a, b, n-a-b))
                      for a in range(n + 1) for b in range(n + 1 - a))
        require(total == by_type <= 6**n, "word cuts, type sum or capacity")
        sizes.append(total)
    # A fixed cut across the entire direct sum would instead give rank ten.
    fixed = min(sum((8 if b & i else 1) for i in (1, 2, 4)) for b in range(1, 7))
    require(sizes[0] < 6 < fixed, "interchanged averaging control")
    print("Spoke word sums for n = 1 through 7", *sizes)


def saturation():
    # J^- is the kernel of pi = (1,-1) tensor (1,1), in row-major order.
    # Adding one rational parent line gives the full rational block.
    pi = lambda v: v[0] + v[1] - v[2] - v[3]
    child = [(1, 0, 1, 0), (0, 1, 0, 1), (1, -1, 0, 0), (0, 0, 1, -1)]
    parent = (1, -1, 0, 2)
    lift = (0, 0, 0, 1)
    require(all(pi(v) == 0 for v in child), "child annihilator")
    require(pi(parent) != 0 and pi(parent) % 2 == 0, "parent image")
    require(tuple(parent[i] - child[2][i] for i in range(4)) == tuple(2*x for x in lift)
            and pi(lift) % 2 != 0, "unsaturated tests accepted")
    print("Unsaturated parent test excluded")


# Integers represent multiples of 1/S. All lower and upper roundings are explicit.
S = 1 << 156
G = 1024


def arctan_bounds(q):
    p = sum((F((-1)**j, (2*j+1)*q**(2*j+1)) for j in range(48)), F(0))
    return p, p + F(1, 97*q**97)


def sqrt_bounds(x):
    lo = isqrt(x.numerator * S**2 // x.denominator)
    return lo, lo + 1


def pi_bounds():
    a, b = arctan_bounds(5)
    c, d = arctan_bounds(239)
    return 16*a - 4*d, 16*b - 4*c


def up(a, b):
    return (a + b - 1) // b


def normal_grid(pi_lo, pi_hi):
    require(S*32**193 < factorial(193), "series truncation")
    margin = 8 * (193 * (3**32 + 1) + 1)
    c_lo = sqrt_bounds(1/(2*pi_hi))[0]
    c_hi = sqrt_bounds(1/(2*pi_lo))[1]
    for i in range(8*G + 1):
        val = acc = S
        for j in range(1, 193):
            val = val * (i*i) // (2*j*G*G)
            acc += (-1 if j % 2 else 1) * (val // (2*j+1))
        lo = max(0, (acc*i)//G - margin)
        hi = up(acc*i, G) + margin
        yield S//2 + lo*c_lo//S, min(S, S//2 + up(hi*c_hi, S))


def power_interval(lo, hi, m):
    left = right = S
    while m:
        if m & 1:
            left, right = left*lo//S, up(right*hi, S)
        lo, hi = lo*lo//S, up(hi*hi, S)
        m //= 2
    return left, right


def width(m, grid, pi_lo, pi_hi):
    low = high = 0
    for i, (a, b) in enumerate(grid):
        require(S//2 <= a <= b <= S, "cdf interval")
        p, q = power_interval(a, b, m)
        r, s = power_interval(S-b, S-a, m)
        w = 1 if i in (0, 8*G) else 2
        low += w*(S-q-s)
        high += w*(S-p-r)
    err = F(19, 8*G*G)
    require(5**32 > 2**72, "Gaussian tail constant")
    integral_lo = F(low, 2*G*S) - err
    integral_hi = F(high, 2*G*S) + err + F(m, 2**40)
    return (integral_lo * sqrt_bounds(2*pi_lo*m/(m-1))[0]/S,
            integral_hi * sqrt_bounds(2*pi_hi*m/(m-1))[1]/S)


def gaussian():
    lo, hi = pi_bounds()
    # For the complete graph example use exp(0.7)>2 by its first four terms.
    require(sum(F(7, 10)**j / factorial(j) for j in range(4)) > 2, "log bound")
    require(4*hi*F(84, 10)*6300**2 < 65536**2, "all-pairs lower bound")
    require(4096*4095//2 < 2**23 and 2*65536 == 32*4096, "all-pairs tree price")
    x = lo/314
    require(x-x**3/6 > F(1, 100) > hi/315, "plane threshold")
    grid = list(normal_grid(lo, hi))
    require(len(grid) == 8*G + 1, "missing grid points")
    bounds = {m: width(m, grid, lo, hi) for m in (2, 3, 796, 797, 1024)}
    require(bounds[2][0] <= 2 <= bounds[2][1], "segment width")
    require(bounds[3][0]**2 <= F(27, 4) <= bounds[3][1]**2, "triangle width")
    require(100*bounds[796][0] > 796 and 100*bounds[797][1] < 797, "threshold")
    require(8045*bounds[1024][1] < 65536, "large star")
    require(2**24 > 100*bounds[797][1]*(10+F(2**24, 797)), "finite witness")
    for m, (a, b) in bounds.items():
        require(0 < a <= b and b-a < F(1, 40000), "width enclosure")
        print("m =", m, "outward width bounds in millionths", int(a*10**6),
              up(b.numerator*10**6, b.denominator))


if __name__ == "__main__":
    saturation()
    uncross()
    tours()
    triangle()
    powers()
    gaussian()
