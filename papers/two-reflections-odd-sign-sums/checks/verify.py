"""Exact finite diagnostics for Two reflections and odd sign sums."""
from collections import Counter
from fractions import Fraction
from itertools import combinations, combinations_with_replacement, product
from math import comb


def require(condition, detail):
    if not condition:
        raise ValueError(detail)


def law(atoms):
    """Each (k,b) contributes +/-k with probability b/4 each, else zero."""
    coeff = {0: 1}
    for k, b in atoms:
        step = Counter()
        for x, c in coeff.items():
            step[x - k] += b * c
            step[x + k] += b * c
            if b < 2:
                step[x] += (4 - 2*b) * c
        coeff = step
    require(sum(coeff.values()) == 4**len(atoms), "normalization")
    require(all(c == coeff.get(-k) and c > 0 for k, c in coeff.items()), "symmetry")
    return coeff


def difference(atoms, d, n):
    # The walk is computed separately from its binomial probabilities.
    mass = 4**len(atoms)
    row = Counter()
    for k, count in law(atoms).items():
        row[abs(k)] += count * (2**n)
    for j in range(n+1):
        row[abs(n-2*j)*d] -= mass * comb(n, j)
    require(sum(row.values()) == sum(k*k*c for k, c in row.items()) == 0,
            ("mismatched variance", atoms, d, n))
    return {k: c for k, c in row.items() if c}


def weights(d, a, b, u, v):
    """Common-scale e^(-t k^2/d^2) cos(theta k/d) at bases a/b, u/v."""
    length = 7*d
    require(0 < a < b and 0 < u <= v, "invalid bases")
    cos = [1, u]
    while len(cos) <= length:
        cos.append(2*u*cos[-1] - v*v*cos[-2])
    # Since theta/d in [0,pi/2), the first crossing would have cosine <= 0.
    require(min(cos[:d+1]) > 0, "angle outside the open interval")
    return [a**(k*k) * b**(length**2-k*k) * c * v**(length-k)
            for k, c in enumerate(cos)]


def pairing(delta, kernel):
    return sum(kernel[k]*c for k, c in delta.items())


def endpoint_positive(delta, d, gaussian):
    # Pairs encode 2 cos(k*pi/(2d)) = x + y*sqrt(rad) on half a period.
    if d == 2:
        half = [(2, 0), (0, 1), (0, 0), (0, -1)]
        rad = 2
    elif d == 3:
        half = [(2, 0), (0, 1), (1, 0), (0, 0), (-1, 0), (0, -1)]
        rad = 3
    else:
        raise ValueError("endpoint requires d=2 or 3")
    cycle = half + [(-x, -y) for x, y in half]
    x, y = [sum(c*gaussian[k]*cycle[k % (4*d)][i] for k, c in delta.items())
            for i in (0, 1)]
    if y < 0:
        return x > 0 and x*x > rad*y*y
    if x < 0:
        return rad*y*y > x*x
    return x + y > 0


def heat_tests():
    counts = Counter()
    for d in range(2, 6):
        bases = [(1, 2), (2*d*d - 1, 2*d*d)]
        angles = [(1, 1), (d*d - 1, d*d), (3*d*d - 1, 3*d*d)]
        kernels = [weights(d, *base, *angle) for base in bases for angle in angles]
        atoms = list(product(range(1, d+1), [1, 2]))
        for size in range(1, 8):
            for row in combinations_with_replacement(atoms, size):
                n, rem = divmod(sum(b*k*k for k, b in row), 2*d*d)
                if rem or n % 2 == 0:
                    continue
                delta = difference(row, d, n)
                counts["configurations"] += 1
                equal = row == ((d, 2),)*n
                require((not delta) == equal, ("equality", d, row))
                if equal:
                    counts["equal"] += 1
                    continue
                for kernel in kernels:
                    require(pairing(delta, kernel) > 0, ("heat", d, row))
                    counts["strict interior"] += 1
                if d in (2, 3):
                    for gaussian in kernels[::len(angles)]:
                        require(endpoint_positive(delta, d, gaussian), ("edge", d, row))
                        counts["strict endpoint"] += 1
                for p in (-3, -1, 1, 3, 4, 6):
                    if p < 0 and 0 in delta:
                        require(delta[0] > 0, ("atom at zero", row))
                        counts["infinite negative"] += 1
                        continue
                    diff = sum(c*Fraction(k)**p for k, c in delta.items())
                    require((-diff if p == 1 else diff) > 0, ("moment", d, row, p))
                    counts["strict finite moments"] += 1
    require(counts["configurations"] == 401 and counts["equal"] == 16,
            ("incomplete enumeration", counts))
    require(counts["strict interior"] == 6*385 and counts["strict endpoint"] == 146,
            ("incomplete heat tests", counts))
    require(counts["strict finite moments"] + counts["infinite negative"] == 6*385,
            ("incomplete moment tests", counts))
    print("Heat and moment comparisons", dict(counts))


def negative_controls():
    # Relax parity, then relax the cap. Both differences must be strictly negative.
    for d, n, ks in [(2, 2, (2, 1, 1, 1, 1)), (3, 3, (5, 1, 1))]:
        delta = difference([(k, 2) for k in ks], d, n)
        diff = pairing(delta, weights(d, d*d-1, d*d, 1, 1))
        require(diff < 0, ("missing reversal", d, ks))
    # Triple-wise independence is insufficient, even with the correct variance.
    cube = [x for x in product((-1, 1), repeat=4) if x[0]*x[1]*x[2]*x[3] == -1]
    for j in range(4):
        require(len({x[:j]+x[j+1:] for x in cube}) == len(cube) == 8, "projection")
    squares = [Fraction(3, 4)*sum(x)**2 for x in cube]
    require(all(y.denominator == 1 for y in squares) and
            sum(squares) == 3*len(cube), "triple-wise variance")
    actual = sum(Fraction(1, 2)**int(y) for y in squares)/len(cube)
    walk = sum(Fraction(1, 2)**(sum(x)**2) for x in product((-1, 1), repeat=3))/8
    require(actual - walk == Fraction(-513, 2048), "triple-wise reversal")
    # At y=5*pi and t=25*log(2), cos(y*k/5) = (-1)^k.
    delta = difference([(4, 2), (3, 2)], 5, 1)
    require(sum(c*(-1)**k*Fraction(1, 2)**(k*k) for k, c in delta.items()) < 0,
            "reversal outside the frequency interval")
    # A parity-preserving perturbation of a walk changes the variance.
    try:
        difference([(3, 2), (3, 2), (2, 2)], 3, 3)
    except ValueError as error:
        if error.args[0][0] != "mismatched variance":
            raise
    else:
        raise ValueError("corrupt variance was accepted")
    print("Negative controls passed (four reversals and one corrupted input)")


def fourier_tests():
    points = list(product((-1, 1), repeat=4))
    total = len(points)
    targets = {}
    for n in (1, 3, 5, 7):
        majority = set()
        for indices in combinations(range(4), n):
            for signs in product((-1, 1), repeat=n):
                majority.add(tuple(1 if sum(x[j]*s for j, s in zip(indices, signs)) > 0
                                   else -1 for x in points))
        targets[n] = (comb(n-1, n//2), 2**(n-1), majority)
    # Enumerate all truth tables and compute their coefficients directly.
    columns = list(zip(*points))
    seen = Counter()
    for truth in product((-1, 1), repeat=total):
        a = [sum(b*c for b, c in zip(truth, col)) for col in columns]
        m, S = max(map(abs, a)), sum(x*x for x in a)
        # m and S have denominators total and total**2. Substitute 7/11 < 2/pi.
        slack = 14*total**4 + 11*m*m*total**2 - 3*m**4 - 22*S*total**2
        require(slack >= 0 and (slack == 0) == (truth in targets[1][2]),
                ("quartic", truth))
        for n, (num, den, majority) in targets.items():
            if m*den <= total*num:
                gap = n*(total*num)**2 - S*den**2
                require(gap >= 0 and (gap == 0) == (truth in majority),
                        ("threshold", n, truth))
                if gap == 0:
                    seen[n] += 1
        seen["functions"] += 1
    require(seen == Counter({"functions": 65536, 1: 8, 3: 32}), seen)
    print("Fourier comparison on the four-dimensional cube", dict(seen))


if __name__ == "__main__":
    heat_tests()
    negative_controls()
    fourier_tests()
    print("PASS P36")
