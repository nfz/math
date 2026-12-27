"""Exact finite tests for local filters. No file or network access is needed."""
from fractions import Fraction as F
from itertools import product
from math import comb, gcd


def check(condition, *data):
    if not condition:
        raise ArithmeticError(data)


def bits(num, den=1):
    """Least nonnegative b such that 2**b * den >= num."""
    check(num > 0 and den > 0, "bad bound", num, den)
    return ((num - 1) // den).bit_length()


def dist(x, y=0):
    return bin(x ^ y).count("1")


def binomials(n):
    row = [1]
    for j in range(n):
        row.append(row[-1] * (n-j) // (j+1))
    check(sum(row) == 1 << n, "row", n)
    return row


def ball(n, t):
    if t >= n:
        return 1 << n
    term = total = 1
    for j in range(1, t+1):
        term = term * (n+1-j) // j
        total += term
    return total


def size(n, cutoff):
    return ball(n, (cutoff-1)//2) if cutoff % 2 else 2*ball(n-1, (cutoff-1)//2)


def threshold(w, M, H, eps):
    step = H*M
    d = 0
    while True:
        closest = step*((2*H+step)//(2*step))
        if abs(H-closest) <= eps*H:
            return d, F(closest, H)
        new = step // gcd(step, w)
        if new == step:
            return None, None
        step = new
        d += 1


def test_threshold():
    count = finite = 0
    for w, M, H, eps in product(range(2, 9), range(2, 21), range(1, 14),
                                (F(0), F(1, 100), F(1, 4), F(1, 3), F(2, 3))):
        d, alpha = threshold(w, M, H, eps)
        # An independent search uses the entire interval of integer numerators.
        allowed = [z for z in range(1, 2*H) if abs(z-H) <= eps*H]
        first = next((i for i in range(1, (H*M).bit_length()+1)
                      if any(z*w**i % (M*H) == 0 for z in allowed)), None)
        check(d == first, "threshold", w, M, H, eps, first, d)
        if d is not None:
            finite += 1
            check(alpha*H in allowed and (alpha*w**d) % M == 0, "witness")
        count += 1
    check(threshold(2, 48, 64, F(1, 100))[0] is None, "six places")
    check(threshold(2, 48, 128, F(1, 100)) == (11, F(129, 128)), "seven places")
    check(threshold(2, 48, 64, F(1, 64))[0] == 10, "closed tolerance")
    check(0 < finite < count, "empty regime")
    return count, finite


def sign(x, y):
    return (-1)**dist(x & y)


def kernel(d, D):
    if D == 1:
        return 1
    if d % 2:
        return 0
    value = F(1)
    for j in range(1, (D-1)//2+1):
        value *= F(2*j-d, 2*j)
    check(value.denominator == 1, "nonintegral kernel")
    return int(value)


def tag(x):
    index = 0
    for j in range(x.bit_length()):
        if x & (1 << j):
            index ^= j
    return dist(x) % 2, index


def test_diameters():
    tested = 0
    for n in range(1, 8):
        words = range(1 << n)
        for D in range(1, n+3):
            t = (D-1)//2
            choices = [x for x in words if dist(x if D % 2 else x >> 1) <= t]
            check(len(choices) == size(n, D), "cardinality", n, D)
            check(all(dist(x, y) < D for x in choices for y in choices), "diameter")
            vals = [kernel(dist(x), D) for x in words]
            spectrum = [sum(sign(i, x)*vals[x] for x in words) for i in words]
            support = [i for i in words if spectrum[i]]
            check(len(choices) <= len(support) <= 2*ball(n, t), "Walsh rank")
            check(all(min(dist(i), n-dist(i)) <= t for i in support), "Walsh support")
            check(all(vals[x] == 0 for x in words if 0 < dist(x) < D), "distance gap")
            tested += 1
        check(all(tag(x) != tag(y) for x, y in product(words, repeat=2)
                  if 0 < dist(x, y) <= 3), "tag collision")
    # Negative control. A period-16 tag without any modification fails at period 48.
    x = sum(1 << j for j in (0, 1, 2, 3))
    retained = int(tag(x) == tag(0)) * (1 << dist(x))
    check(retained % 16 == 0 and retained % 48 == 16, "tag mutation")
    check(next(n for n in range(1, 1201) if n >= 100*bits(2*n)) == 1200, "ratio")
    return tested


def test_fixed_table():
    n = 4096
    row = binomials(n)
    denom = 1 << n

    def tail(b):
        return sum(row[j]*((1 << n)-(1 << (n+b-j))) for j in range(b+1, n+1))

    for H, lower in ((1, 2166), (64, 2054)):
        check(10000*tail(lower) <= H*H*denom**2 < 10000*tail(lower-1), "tail", H)
    check(100*sum(row[2049:]) > 49*denom, "clean translate mass")
    check(size(2049, 4) == 4098 and 4098 < 4900 and bits(4098) == 13, "clean size")
    check(size(2048, 4) == 4096 and 50**7 > 2**19 and bits(513) == 10, "fine grid")
    pi = F(sum(row[1960:]), denom)
    density = (pi-F(64, 100)**2)**2 / (2*pi*(pi+2*F(128, 100)**2))
    lower = density*size(1960, 11)
    check(pi > F(64, 100)**2 and bits(lower.numerator, lower.denominator) == 44,
          "translated density")
    check(bits(2*sum(row[:6])) == 55, "period 48 upper")


def grouped(n, a, c, m, step=None):
    """Test actual products using unreduced integer numerators on all word pairs."""
    N, k = 1 << n, c*n
    D = (k+a-1)//a
    words = range(N)
    scale = step if step is not None else (a+c+4)*n
    cap = 2*n + (m-1)*scale
    den = N << ((m-1)*scale)
    coeff = [sum(sign(i, x)*kernel(dist(x), D) for x in words) for i in words]
    support = [i for i in words if coeff[i]]
    check(0 < len(support) <= min(N, 2*size(n, D)), "empty mask")
    left, right = [], []
    for j in range(0, len(support), m):
        group = support[j:j+m]
        left.append([sum(coeff[i]*sign(i, x)*(1 << (scale*h))
                         for h, i in enumerate(group)) for x in words])
        right.append([sum(sign(i, x)*(1 << (scale*(m-1-h)))
                          for h, i in enumerate(group)) for x in words])
    check(all(abs(v) <= N << cap for row in left for v in row), "left cap")
    check(all(abs(v) <= (den//N) << cap for row in right for v in row), "right cap")
    check((1 << cap) % den == 0, "product grid")
    modulus = den << k
    rejected = both = 0
    for x, y in product(words, repeat=2):
        value = sum(A[x]*B[y] for A, B in zip(left, right)) << (a*dist(x, y))
        discrepancy = int(x == y)*den - value
        residue = (discrepancy + modulus//2) % modulus - modulus//2
        rejected += abs(residue)*(1 << k) > den
        both += residue != 0 and residue != discrepancy
    return N*N, rejected, both


def test_growing():
    pairs = simultaneous = 0
    for n, (a, c), m in product(range(1, 6), [(1,1), (1,2), (2,1), (3,2)], (1,2,3,7)):
        count, bad, both = grouped(n, a, c, m)
        check(not bad, "grouped products", n, a, c, m, bad)
        pairs += count
        simultaneous += both
    check(simultaneous > 0, "errors never overlapped")
    # Deliberately bring the exponents too close together.
    _, failed, _ = grouped(4, 1, 1, 3, step=1)
    check(failed > 0, "insufficient spacing went undetected")
    n = 4096
    for a, exact, both in ((1,(4095,4095),(4093,4095)),
                           (2,(3317,3317),(3314,3317)),
                           (4,(2219,2220),(2217,2220)),
                           (8,(1374,1374),(1371,1374)),
                           (16,(813,814),(811,814)),
                           (581,(35,35),(32,35)), (582,(35,35),(32,35))):
        D = (n+a-1)//a
        L = size(n, D)
        U = L if D == n else min(1 << n, 2*ball(n, (D-1)//2))
        check((bits(L), bits(U)) == exact and (bits(L, 7), bits(U)) == both,
              "growing table", a)
    L = size(n, n//2)
    upper = 2*ball(n, n//4-1)
    for u, v in ((1 << 300, 2*n), (2*n, 1 << 300)):
        check(bits(n*L, n+2*min(v+n, 4*(u+n))) >= 3312, "one-sided cap")
    for j, expected in ((300, (3028,3032)), (3300, (28,32)), (3400, (0,0))):
        cap = 1 << j
        m = 1+(cap-2*n)//(7*n)
        check((bits(n*L, n+2*(cap+n)), bits(upper, m)) == expected, "two caps", j)
    for x, direction in ((1162, 1), (1164, -1)):
        diff = x**(100*x) - (x-1)**(100*(x-1))*(1 << x)
        check(direction*diff > 0, "entropy comparison", x)
    return pairs, simultaneous, failed


def gate(w, x, y, p, q):
    # Directly from the six basis entries of W.
    if (x, y) == (p, q):
        return 1
    return w if (x, y, p, q) in ((0,1,1,0), (1,0,0,1)) else 0


def factors(w, state, right):
    u, x, y = state
    b, e = F(w*w+1, 2*w), F(w*w-1, 2*w)
    if x != y:
        i = int(x != u)
        s = (-1)**u
        return ([b**i, i, s*(1-i), s*i] if right else
                [b**i, i*(1-b*b), s*i*e, s*(1-i)*e]) + [0]*4
    return [0]*4 + [(F(1, w**(u != z)) if right else int(u == z)) * (x == p)
                    for z, p in product(range(2), repeat=2)]


def cost(state):
    u, x, y = state
    return (x != u) + (y == u)


def modes(n, r):
    return sum(comb(n, j)*(4**j)*ball(n-j, (2*r-j)//2)**2
               for j in range(min(n, 2*r)+1))


def test_no_grid():
    n, M, p = 3, 3, 9
    words = range(1 << n)
    total = F(0)
    terms = 0
    for x, y, z, t in product(words, repeat=4):
        if (x ^ y, x & y) != (z ^ t, z & t):
            continue
        retained = F(1 << dist(x, z)) * F(M)**(p*(x-z))
        if x > z:
            check(retained % M == 0, "off-grid cancellation")
        else:
            total += (int(x == z) - retained)**2
        terms += 1
    check(terms == 6**n and 0 < total <= F(4**n, 10000), "ungridded residual")


def test_contractions():
    # Full input enumeration is compared to rank-one terms contracted on each side.
    tested = changed = 0
    for n, r, w in ((1,0,2), (1,1,2), (2,1,3), (3,1,2), (3,2,3)):
        mask = (1 << n)-1
        words = range(mask+1)
        source = [(x,y,p,q,w**dist(x,p)) for x,y,p,q in product(words, repeat=4)
                  if (x ^ y, x & y) == (p ^ q, p & q)]
        check(len(source) == 6**n, "support size")
        maps = [[[((1+3*u+5*x+u*x+side*7) % 13)-6 if dist(u,x) <= r else 0
                  for x in words] for u in words] for side in range(4)]

        def contract(u, side):
            A, B = maps[2*side:2*side+2]
            row = {}
            for x,y in product(words, repeat=2):
                scale = A[u][x] * B[mask ^ u][y]
                if not scale:
                    continue
                options = []
                for j in range(n):
                    state = tuple((v >> j) & 1 for v in (u,x,y))
                    options.append([(i,a) for i,a in enumerate(factors(w, state, side)) if a])
                for sequence in product(*options):
                    key = tuple(i for i,_ in sequence)
                    value = scale
                    for _, coefficient in sequence:
                        value *= coefficient
                    row[key] = row.get(key, 0) + value
            return row

        active = set()
        A,B,C,D = maps
        left = [contract(u, 0) for u in words]
        right = [contract(z, 1) for z in words]
        for u,z in product(words, repeat=2):
            raw = omitted = 0
            for x,y,p,q,weight in source:
                value = weight*A[u][x]*B[mask ^ u][y]*C[z][p]*D[mask ^ z][q]
                raw += value
                if x ^ y != mask:
                    omitted += value
            changed += omitted != 0
            keys = left[u].keys() & right[z].keys()
            active.update(keys)
            contracted = sum(left[u][k]*right[z][k] for k in keys)
            check(raw == contracted*w**dist(u,z), "contraction", n, r, w, u, z)
            tested += 1
        check(0 < len(active) <= modes(n,r), "mode bound")
    check(changed > 0, "discarded input fibers undetected")
    return tested, changed


def test_mixing():
    states = list(product(range(2), repeat=3))
    tests = 0
    for w in range(2, 12):
        A = {q: factors(w, q, False) for q in states}
        B = {q: factors(w, q, True) for q in states}
        costs = [(min(cost(q) for q in states if A[q][i]),
                  min(cost(q) for q in states if B[q][i])) for i in range(8)]
        for S, T in product(states, repeat=2):
            u, x, y = S
            z, p, q = T
            entry = sum(a*b for a, b in zip(A[S], B[T]))
            check(entry*w**(u != z) == gate(w, x, y, p, q), "factorization", w, S, T)
            if w == 2:
                check(gate(w, x, y, p, q) == (x == 1-y and 1-p == q) +
                      (x == q and 1-p == 1-y), "basis change")
            tests += 1
    for n in range(1, 6):
        shells = [0]*(n+1)
        for seq in product(costs, repeat=n):
            a, b = map(sum, zip(*seq))
            shells[(max(a, b)+1)//2] += 1
        for r in range(n+1):
            check(sum(shells[:r+1]) == modes(n, r), "mode count", n, r)
    check(1361**1000 < 2**999 * 34**1850, "strict exponent")
    for r, expected in ((0,4093),(1,4066),(40,3325),(128,2058),(256,551),
                        (304,46),(305,36),(307,15),(308,5),(309,0)):
        count = modes(4096, r)
        check(bits(1 << 4095, 7*count) == expected, "radius", r)
    # A single copy after flipping just the first two inputs can have rank two.
    T = [[F(gate(2, 1-u, u, z, 1-z), 2**(u != z)) for z in range(2)] for u in range(2)]
    check(T[0][0]*T[1][1] != T[0][1]*T[1][0], "mixing failed to raise rank")
    return tests


if __name__ == "__main__":
    print("Threshold cases and finite cutoffs:", test_threshold())
    print("Diameter and Walsh checks:", test_diameters())
    test_fixed_table()
    test_no_grid()
    print("Grouped pairs, overlapping errors and rejected mutations:", test_growing())
    print("One-site matrix entries:", test_mixing())
    print("Full contractions and altered outputs when dropping fibers:", test_contractions())
    print("PASS: fixed and growing periods, grouped filters, mixing, negative controls")
