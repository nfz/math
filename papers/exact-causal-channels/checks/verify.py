"""Finite arithmetic checks for W0 in Section 6. Python 3.9+, standard library.

This program checks the numerical certificates and finite examples. The
arguments for all horizons, including the tail estimate, are in the paper.
"""

from collections import Counter
from fractions import Fraction as Q
from itertools import product
from math import prod


def require(condition, message):
    if not condition:
        raise ArithmeticError(message)


def enclose(x, digits=18):
    """Print an outward decimal enclosure without a floating-point conversion."""
    scale = 10**digits
    a, r = divmod(x.numerator * scale, x.denominator)
    b = a + int(r != 0)
    return f"[{a // scale}.{a % scale:0{digits}d}, {b // scale}.{b % scale:0{digits}d}]"


def log_bounds(x, terms=40):
    """Lower and upper bounds for ln(x), for x = 2, 3."""
    z = Q(x - 1, x + 1)
    lo = sum(2 * z**i / i for i in range(1, 2 * terms, 2))
    m = 2 * terms + 1
    return lo, lo + 2 * z**m / (m * (1 - z*z))


def walk_bounds(T):
    """Enclose sum_{k=1}^T E[(k - J_k log2(3))_+] / k, J_k ~ Bin(k,3/4)."""
    a, b = log_bounds(2)
    c, d = log_bounds(3)
    # Collect the rational coefficients of 1 and log2(3) before evaluating.
    A = B = Q(0)
    for k in range(1, T + 1):
        mass = moment = 0
        power = weight = 1
        for j in range(k + 1):
            if power >= 2**k:
                break
            # weight = binomial(k,j) * 3**j
            mass += weight
            moment += j * weight
            power *= 3
            weight = weight * (k - j) * 3 // (j + 1)
        A += Q(mass, 4**k)
        B += Q(moment, k * 4**k)
    return A - B * d / a, A - B * c / b


def stopped_sum(T, B):
    """Compute sum_{b=0}^{B-1} R_{T,b}, counting output leaves uniformly."""
    powers = [3**j for j in range(T + 1)]
    total = 0
    # All levels b >= T have zero remainder.
    for b in range(min(T, B)):
        row = None
        for k in range(T, -1, -1):
            # Multiply the reward at (k,j) by 2**(2*T-k). The average of the
            # two continuation values then becomes an ordinary integer sum.
            modulus = 1 << max(k - b, 0)
            shift = 2 * (T - k)
            stop = [(p % modulus) << shift for p in powers[:k+1]]
            if row is None:
                row = stop
            else:
                row = [max(s, u + v) for s, u, v in zip(stop, row, row[1:])]
        total += row[0]
    return Q(total, 4**T)


def alternate_walk(T):
    """Enclose the walk sum via adjacent binomial CDFs and a second log series."""
    # j*P(J_k=j)/k = (3/4)*P(J_{k-1}=j-1). Rows below have denominator 4^k.
    prev, cutoff, a, b = [1], 0, 0, 0
    for k in range(1, T + 1):
        while 3**(cutoff + 1) < 2**k:
            cutoff += 1
        nxt = [u + 3*v for u, v in zip(prev + [0], [0] + prev)]
        a = 4*a + sum(nxt[:cutoff+1])
        b = 4*b + 3*sum(prev[:cutoff])
        prev = nxt

    def log_interval(x):
        # -ln(1-u), with a geometric majorant for the omitted positive terms.
        u = Q(x - 1, x)
        value = sum(u**j / j for j in range(1, 231))
        return value, value + u**231 / (231 * (1 - u))

    p, q = log_interval(2)
    r, s = log_interval(3)
    return (a - b*s/p) / 4**T, (a - b*r/q) / 4**T


def packed_sum(T, B):
    """Minimize packed units, complementing the maximized remainders."""
    powers = [3**j for j in range(T+1)]
    total = Q(0)
    # All levels b >= T have zero remainder.
    for b in range(min(T, B)):
        # A stop after k biased requests gives 2^(T-k) identical leaves.
        # Each holds floor(3^j * 2^(b-k)) whole units. When k <= b all
        # leaf mass is packable on stopping, so continuation is a minimum.
        row = [p // 2**(T-b) for p in powers]
        for k in range(T-1, -1, -1):
            row = [u + v for u, v in zip(row, row[1:])]
            if k > b:
                row = [min(cnt, (p >> (k-b)) << (T-k))
                       for cnt, p in zip(row, powers)]
        total += 1 - Q(row[0], 2**(T+b))
    return total


def check_interval(name, lo, hi, left, right):
    """Verify both outward roundings at 12 places from exact rational values."""
    a, b = Q(left), Q(right)
    require(a < lo <= hi < b and b - a == Q(1, 10**12),
            f"Incorrect {name} enclosure")
    return b


def check_bounds():
    T, B = 512, 28
    require((T, B) == (512, 28), "Incorrect truncation parameters")
    lo, hi = walk_bounds(T)
    partial = stopped_sum(T, B)
    rho = Q(966, 1000)
    # The squared moment factor is (2 + sqrt(3))/4.
    t = 4 * rho**2 - 2
    require(t > 0 and t*t > 3, "Invalid moment bound")
    tail = 4 * rho**T + Q(1, 2**(B - 1))
    upper = partial + tail
    require(lo <= hi < upper, "Incompatible lower and upper bounds")
    lo2, hi2 = alternate_walk(T)
    require(lo <= lo2 <= hi2 <= hi, "Walk cross-check failed")
    require(partial == packed_sum(T, B), "Packing cross-check failed")
    require(tail == 4 * Q(483, 500)**512 + Q(1, 2**27), "Tail cross-check failed")
    check_interval("walk", lo, hi, "1.066692858174", "1.066692858175")
    p = check_interval("stopped sum", partial, partial, "1.365614903804", "1.365614903805")
    e = check_interval("tail", tail, tail, "0.000000088798", "0.000000088799")
    require(p + e == Q("1.365614992604"), "Incorrect sum of rounded bounds")
    require(Q("1.0666928") < lo <= hi < upper < p + e < Q("1.3656151"),
            "Incorrect excess interval")
    print(f"T = {T}, B = {B}")
    for name, x in [("Walk lower endpoint", lo), ("Walk upper endpoint", hi),
                    ("Stopped sum", partial), ("Tail allowance", tail),
                    ("Final upper bound", upper)]:
        print(f"{name:22s} {enclose(x)}")
    print("All three 12-place enclosures verified. Rounded upper sum = 1.365614992604")


def labeled_numerator(x, y):
    """Direct word probability in units of 4^(-n), with fixed row labels."""
    return 2**sum(x) * 3**sum(j for i, j in zip(x, y) if i == 0)


def check_plans(n, seeds):
    """Rebuild the residual tree from the fixed word formula and replay the plans."""
    words = list(product((0, 1), repeat=n))
    # Group four children in the order (x,y) = (0,0), (0,1), (1,0), (1,1).
    def index(x, y):
        i = 0
        for a, b in zip(x, y):
            i = 4*i + 2*a + b
        return i

    residual = [0] * 4**n
    for x in words:
        for y in words:
            residual[index(x, y)] = labeled_numerator(x, y)
    for weight, policy in seeds:
        levels = [residual]
        for depth in range(n):
            v = levels[-1]
            levels.append([min(max(v[i], v[i+1]), max(v[i+2], v[i+3]))
                           for i in range(0, len(v), 4)])
        require(weight == levels[-1][0] > 0, "Incorrect maximum plan mass")
        used = []
        for x in words:
            node = 0
            for k, bit in enumerate(x, 1):
                pair = 4*node + 2*bit
                row = levels[n-k]
                expected = int(row[pair+1] > row[pair])
                require(policy.get(x[:k]) == expected, "Incorrect output or tie choice")
                node = pair + expected
            used.append(node)
        # All branches must be checked against the same pre-removal table.
        for leaf in used:
            residual[leaf] -= weight
            require(residual[leaf] >= 0, "Independent replay overdraw")
    require(not any(residual), "Independent replay left positive mass")


def check_channel(n):
    """Greedily peel prefix policies, then replay them on every input word."""
    row = ((1, 3), (2, 2))  # transition numerators in quarters
    words = list(product((0, 1), repeat=n))
    target = {(x, y): prod(row[i][j] for i, j in zip(x, y))
              for x in words for y in words}
    require(all(value == labeled_numerator(x, y) for (x, y), value in target.items()),
            "Incorrect labeled channel")
    residual = target.copy()

    def best(x, y):
        if len(x) == n:
            return residual[x, y], [(x, y)]
        # Keep both inputs. For each input, choose a highest-capacity output,
        # preferring 0 in a tie. The smaller input capacity limits the mass.
        branches = []
        for i in (0, 1):
            options = [best(x + (i,), y + (j,)) for j in (0, 1)]
            branches.append(max(options, key=lambda item: item[0]))
        (a, left), (b, right) = branches
        return min(a, b), left + right

    seeds = []
    remaining = 4**n
    while remaining:
        weight, leaves = best((), ())
        require(0 < weight <= remaining, "Invalid seed mass")
        policy = {}
        for x, y in leaves:
            residual[x, y] -= weight
            require(residual[x, y] >= 0, "Negative residual")
            for k, bit in enumerate(y, 1):
                require(policy.setdefault(x[:k], bit) == bit, "Future input used")
        seeds.append((weight, policy))
        remaining -= weight

    check_plans(n, seeds)
    require(len(seeds) == (3, 8, 20, 46, 107)[n-1], "Incorrect plan count")
    require(len(target) == (4, 16, 64, 256, 1024)[n-1], "Incorrect equation count")
    require(sum(w for w, _ in seeds) == 4**n and not any(residual.values()),
            "Inconsistent removed mass")
    replay = Counter()
    for weight, policy in seeds:
        for x in words:
            y = tuple(policy[x[:k]] for k in range(1, n + 1))
            replay[x, y] += weight
    for x in words:
        for y in words:
            require(replay[x, y] == labeled_numerator(x, y),
                    f"Incorrect probability for {x}, {y}")
    print(f"n = {n}: {len(seeds)} seeds, {len(target)} equations verified")
    if n == 2:
        weights = [w for w, _ in seeds]
        require(weights == [4, 4, 2, 2, 1, 1, 1, 1], "Incorrect two-step weights")
        require(all(w & (w - 1) == 0 for w in weights), "Non-dyadic atom")
        entropy = sum(Q(w, 16) * (5 - w.bit_length()) for w in weights)
        require(entropy == Q(11, 4), "Unexpected two-step greedy entropy")
        print(f"  Masses = {weights} / 16, entropy = {entropy} bits")
    return len(target)


def main():
    equations = sum(check_channel(n) for n in range(1, 6))
    require(equations == 1364, "Unexpected equation count")
    check_bounds()
    print(f"PASS: {equations} labeled equations, greedy plans and finite arithmetic verified.")


if __name__ == "__main__":
    main()
