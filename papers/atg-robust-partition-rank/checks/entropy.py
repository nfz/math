"""Exact finite checks of the entropy section. Standard Python only.

No eigensolver or tensor-power array is needed. Decimal brackets are
rounded outwards from rational bounds, never from a normal approximation.
"""
from fractions import Fraction as F
from itertools import product
from math import comb


def require(ok, why):
    if not ok:
        raise ArithmeticError(why)


def interval(x, y, places=6):
    scale = 10**places
    a = x.numerator*scale // x.denominator
    b = -((-y.numerator*scale) // y.denominator)
    def show(k):
        return f"{k//scale}.{k%scale:0{places}d}"
    return f"[{show(a)}, {show(b)}]"


def accounting():
    leaves = 0
    for a in range(2, 13):
        seen = []
        nodes = 0
        for j in range(a-1):
            group = [1 << j]
            for i in reversed(range(j)):
                nodes += len(group)
                group = [q | bit for q in group for bit in (0, 1 << i)]
            require(all(q.bit_length() == j+1 for q in group), "last surviving site")
            seen.extend(group)
        require(sorted(seen) == list(range(1, 1 << (a-1))), "cut exactly once")
        require(nodes == (1 << (a-1))-a, "number of internal nodes")
        leaves += len(seen)
    print(f"PASS comparison trees | orders 2..12, {leaves} cuts counted once")


def covariance():
    # g=sqrt(2)*z for z in {0,1,-1,i,-i}, with weights 4,1,1,1,1.
    # This exactly matches the circular Gaussian moments needed here.
    states = ((0, 0, 4), (1, 0, 1), (-1, 0, 1), (0, 1, 1), (0, -1, 1))
    original = (((1, 1, -2), (0, 1, 1)),
                ((2, -1, 1), (1, 0, -2)),
                ((0, 2, 1), (-1, 1, 0)))
    checks = 0
    for keep in ((0, 1, 2), (0, 2), (1,)):
        slices = [[[row[j] for j in keep] for row in mat] for mat in original]
        gram = [[sum(z[i][t]*z[j][t] for z in slices for t in range(len(keep)))
                 for j in range(2)] for i in range(2)]
        other = [[sum(row[i]*row[j] for z in slices for row in z)
                  for j in range(len(keep))] for i in range(len(keep))]
        variance = sum(x*x for row in other for x in row)
        total = 0
        mean = [[0, 0], [0, 0]]
        for draw in product(states, repeat=3):
            weight = draw[0][2]*draw[1][2]*draw[2][2]
            xy = [[[sum(z[i][j]*scalar[coord] for scalar, z in zip(draw, slices))
                    for j in range(len(keep))] for i in range(2)] for coord in range(2)]
            x, y = xy
            for i, j in product(range(2), repeat=2):
                real = 2*sum(x[i][t]*x[j][t]+y[i][t]*y[j][t] for t in range(len(keep)))
                imag = 2*sum(y[i][t]*x[j][t]-x[i][t]*y[j][t] for t in range(len(keep)))
                mean[i][j] += weight*real
                total += weight*((real-gram[i][j])**2+imag**2)
            checks += 1
        require(total == variance*8**3, "row variance equals column purity")
        require(all(mean[i][j] == gram[i][j]*8**3 for i, j in product(range(2), repeat=2)),
                "second moments")
    print(f"PASS complex fourth moment | {checks} weighted draws, 3 column restrictions")


def path():
    # At p=(3/4,1/4), r=floor(2^(N H(p))) is an integer quotient for N divisible by 4.
    def mass_table(n):
        nstrings, weight = 1, 3**n
        counts, masses = [], []
        for j in range(n+1):
            counts.append(nstrings)
            masses.append(weight)
            nstrings = nstrings*(n-j)//(j+1)
            weight //= 3
        return counts, masses

    def tail(n, budget):
        remaining = 4**n
        nstrings, weight = 1, 3**n
        for j in range(n+1):
            take = min(nstrings, budget)
            remaining -= take*weight
            budget -= take
            if not budget:
                break
            nstrings = nstrings*(n-j)//(j+1)
            weight //= 3
        return F(remaining, 4**n)

    for n in (4, 8, 12, 16):
        r = 4**n // 3**(3*n//4)
        counts, masses = mass_table(n)
        weights = [b for a, b in zip(counts, masses) for _ in range(a)]
        tails = [4**n]
        for w in weights[:r]:
            tails.append(tails[-1]-w)
        require(sum(weights) == 4**n and F(tails[-1], 4**n) == tail(n, r), "type sorting")
        optimum = F(min(x*y for x, y in zip(tails, tails[::-1])), 16**n)
        require(tail(n, r)**2 <= optimum <= tail(n, r//2)*tail(n, r-r//2), "path sandwich")
    for n in (64, 1024, 4096):
        r = 4**n // 3**(3*n//4)
        d = tail(n, r)
        upper = tail(n, r//2)*tail(n, r-r//2)
        require(0 < d*d <= upper < d < F(1, 2), "finite separation")
        print(f"PASS critical types | N={n} diagonal {interval(d,d)}, path {interval(d*d,upper)}")


def ordered():
    # The four records (j,k) in lexicographic order have weights 5,1,1,1 over 8.
    # A and B are centered projections, multiplied by 4. B projects onto
    # the j=1 superposition in the weighted coordinate basis. They need not commute.
    weights = (5, 1, 1, 1)
    def apply(which, x):
        if which == 0:
            return [-x[0], 3*x[1], -x[2], 3*x[3]]
        return [-x[0], -x[1], x[2]+2*x[3], 2*x[2]+x[3]]

    def moment(word):
        x = [1]*4
        for i in reversed(word):
            x = apply(i, x)
        return F(sum(a*b for a, b in zip(weights, x)), 8)
    require(moment([0]) == moment([1]) == 0, "centered")
    require(moment([0, 0]) == moment([1, 1]) == 3 and
            moment([0, 1]) == moment([1, 0]) == 1, "correlation 1/3")
    require(apply(0, apply(1, [1]*4)) != apply(1, apply(0, [1]*4)), "noncommutation")
    samples = 0
    for word in product(range(2), repeat=4):
        wick = sum(moment([word[0], word[j]])*moment([word[i] for i in range(1, 4) if i != j])
                   for j in range(1, 4))
        for n in (1, 2, 3, 5):
            total = F(0)
            for placement in product(range(n), repeat=4):
                value = F(1)
                for slot in set(placement):
                    value *= moment([x for x, site in zip(word, placement) if site == slot])
                total += value
            require(total/n**2 == wick+(moment(word)-wick)/n, "ordered four-letter expansion")
            samples += 1
    print(f"PASS noncommuting example | covariance correlation 1/3, {samples} ordered moments")


def signs(n):
    # Exact probability that two correlated majorities have opposite specified signs.
    # The balanced derivative of odd majority gives the Walsh coefficient of
    # a size-(2j+1) set, up to sign, as a_j / 2^(n-1). On the balanced
    # slice the expected product on 2j slots is (-1)^j C(b,j)/C(2b,2j).
    # With rho=1/2 multiply the level energies by 2^(-2j-1).
    b = n//2
    require(2*b+1 == n, "odd number of signs")
    a = comb(2*b, b)
    multiplicity = n
    check_sum = 0
    stability = 0
    for j in range(b+1):
        level = multiplicity*a*a
        check_sum += level
        stability += level << (n-2*j-1)
        if j < b:
            a, rem = divmod(a*(2*j+1), 2*b-2*j-1)
            require(not rem, "integer Walsh numerator")
            multiplicity = multiplicity*(n-2*j-1)*(n-2*j-2)//((2*j+2)*(2*j+3))
    require(check_sum == 1 << (2*n-2), "Parseval identity")
    return (1-F(stability, 1 << (3*n-2)))/4


def direct_signs():
    # Independent positive-integer recurrence with joint weights (3,1,1,3)/8.
    table = {(0, 0): 1}
    for n in range(1, 32):
        out = {}
        for (s, y), w in table.items():
            for ds, dy in product((-1, 1), repeat=2):
                key = s+ds, y+dy
                out[key] = out.get(key, 0)+w*(3 if ds == dy else 1)
        table = out
        if n % 2:
            p = F(sum(w for (s, y), w in table.items() if s < 0 < y), 8**n)
            require(p == signs(n), "joint sign count agrees with Walsh formula")


def column_costs(n):
    budget = 1 << (2*n-1)
    low, high = 0, 0
    choose = 1
    for j in range(n+1):
        size = choose << (2*j)
        if 2*j < n:
            low += size
        else:
            take = min(budget, size)
            high += take << (2*n-2*j)
            budget -= take
            if not budget:
                break
        choose = choose*(n-j)//(j+1)
    require(not budget and low <= 1 << (2*n-1), "column budgets")
    return F(low, 4**n), F(high, 8**n)


def flat():
    direct_signs()
    tests = 0
    for rho in (F(0), F(1, 2), F(1)):
        # Conditional log observable has eigenvalues -1 and +1.
        model = []
        for sig in (1, 1, -1, -1):
            model.append([(1-rho*sig)/8]+[(1+rho*sig)/32]*4)
        require([sum(row) for row in model] == [F(1, 4)]*4, "flat marginal")
        require(list(map(sum, zip(*model))) == [F(1, 2)]+[F(1, 8)]*4, "other marginal")
        require([4*(sum(row[1:])-row[0]) for row in model] == [rho, rho, -rho, -rho],
                "compression")
        for n in (1, 2, 3, 4, 8, 16, 32, 64):
            # For the polynomial P(y)=y the scaled squared Schmidt weights
            # are conditional second moments of the normalized sum of signs.
            a, b = F(0), F(0)
            for plus in range(n+1):
                prob = F(comb(n, plus), 2**n)
                x = 1-rho**2+rho**2*F((2*plus-n)**2, n)
                a += prob*x
                b += prob*x*x
            require(a == 1 and b == 1+2*rho**4*F(n-1, n), "two compressed moments")
            tests += 1
    print(f"PASS flat compression | 3 parameters, {tests} moment pairs, 16 joint-count cross-checks")
    for n in (255, 1023, 4095):
        low, high = column_costs(n)
        rows = []
        for p in (F(1, 4), signs(n), F(0)):
            rows.append(interval(max(F(0), p-high), min(F(1), p+low)))
        print(f"PASS half-flat counts | N={n}, rho=0,1/2,1 | {' '.join(rows)}")


if __name__ == "__main__":
    accounting()
    covariance()
    path()
    ordered()
    flat()
