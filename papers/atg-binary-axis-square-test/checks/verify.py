"""Exact finite checks for the row labels and the ordered binary recurrence."""

from fractions import Fraction as Q
from itertools import combinations_with_replacement, product


def require(condition, why):
    if not condition:
        raise ArithmeticError(why)


def identity(n):
    return [[int(i == j) for j in range(n)] for i in range(n)]


def transform(a):
    """Return determinant and inverse. Use rational elimination with pivoting."""
    n = len(a)
    rows = [list(map(Q, row + unit)) for row, unit in zip(a, identity(n))]
    det = Q(1)
    for j in range(n):
        p = next((i for i in range(j, n) if rows[i][j]), None)
        if p is None:
            return Q(0), None
        if p != j:
            rows[p], rows[j] = rows[j], rows[p]
            det *= -1
        z = rows[j][j]
        det *= z
        rows[j] = [u / z for u in rows[j]]
        for i, row in enumerate(rows):
            if i != j and row[j]:
                rows[i] = [u - row[j] * v for u, v in zip(row, rows[j])]
    return det, [row[n:] for row in rows]


def inverse(a):
    det, inv = transform(a)
    require(det != 0, "singular matrix in chain")
    return inv


def multiply(a, b):
    require(len(a[0]) == len(b), "matrix dimensions")
    cols = list(zip(*b))
    return [[sum(u * v for u, v in zip(row, col) if u and v) for col in cols]
            for row in a]


def sigma(a):
    """Treat a as a 2 x 2 matrix of vertical blocks."""
    n, v = len(a), len(a) // 2
    return [[a[(1 - j // v) * v + i % v][(1 - i // v) * v + j % v]
             * (1 if i // v == j // v else -1)
             for j in range(n)] for i in range(n)]


def stack(a, b, v):
    """Act by b on the last two registers, then a on the outer pair."""
    h, k = len(a) // v, len(b) // v
    states = list(product(range(h), range(k), range(v)))
    result = []
    for i, j, out in states:
        row = []
        for u, w, inp in states:
            row.append(sum(a[i*v+out][u*v+t] * b[j*v+t][w*v+inp]
                           for t in range(v) if a[i*v+out][u*v+t]))
        result.append(row)
    return result


def symmetric_quotient(full, n, v):
    """Sort words by number of ones. Check every lift of each monomial."""
    size = (n + 1) * v
    classes = [bin(word).count('1') * v + j
               for word in range(2 ** n) for j in range(v)]
    require(len(classes) == len(full), "incorrect word space")
    cols = [None] * size
    for c, col in zip(classes, zip(*full)):
        projected = [0] * size
        for i, val in zip(classes, col):
            projected[i] += val
        if cols[c] is not None:
            require(projected == cols[c], "quotient depends on lift")
        cols[c] = projected
    require(all(col is not None for col in cols), "missing monomial")
    out = [list(row) for row in zip(*cols)]
    require(transform(out)[0] != 0, "singular symmetric quotient")
    return out


def maps(n, v):
    """Injection and multiplication on degrees n-2, n-1 and n."""
    mid = 2*n*v
    inj = [[0]*((n-1)*v) for _ in range(mid)]
    mul = [[0]*mid for _ in range((n+1)*v)]
    for t in range(v):
        for i in range(n-1):
            inj[(i+1)*v+t][i*v+t] = 1
            inj[(i+n)*v+t][i*v+t] = -1
        for i in range(n):
            mul[i*v+t][i*v+t] = 1
            mul[(i+1)*v+t][(n+i)*v+t] = 1
    return inj, mul


def test_chain(a, p):
    v = len(a) // 2
    chain = {0: a}
    for i in range(2):
        chain[i+1] = sigma(inverse(chain[i]))
        chain[-i-1] = inverse(sigma(chain[-i]))
    for i, gate in chain.items():
        for row, unit in zip(gate, identity(2*v)):
            for x, y in zip(row, unit):
                require(x.denominator % p and (x.numerator - y*x.denominator) % p == 0,
                        "residue changed")
        if i < 2:
            require(multiply(gate, sigma(chain[i+1])) == identity(2*v),
                    "adjacent operator identity")
    failed_reverse = 0
    exact = 0
    for high in range(-1, 3):
        full = identity(v)
        quotients = [full]
        for n in range(1, high+4):
            lo = high + 1 - n
            full = stack(chain[lo], full, v)
            q = symmetric_quotient(full, n, v)
            quotients.append(q)
            if n == 1:
                continue
            inj, mul = maps(n, v)
            mid = stack(chain[lo], quotients[-2], v)
            require(not any(map(any, multiply(mul, inj))), "maps do not compose to zero")
            require(multiply(mid, inj) == multiply(inj, quotients[-3]),
                    "kernel fails to intertwine")
            require(multiply(mul, mid) == multiply(q, mul),
                    "quotient fails to intertwine")
            if n == 2:
                # Deliberately swap the two gates while retaining the alternating input.
                bad = stack(chain[high], chain[lo], v)
                failed_reverse += int(multiply(bad, inj) != inj)
            exact += 1
    require(exact == 10, "interval coverage")
    return exact, failed_reverse


def test_cycles():
    total = progressions = broken = 0
    for r in range(3, 7):
        d = 6
        surviving = []
        for word in product(range(d), repeat=r):
            total += 1
            diffs = [b-a for a, b in zip(word, word[1:])]
            energy = (r-1)*sum(x*x for x in diffs)
            weight = energy - (word[-1]-word[0])**2
            require(weight >= 0 and (weight == 0) == (len(set(diffs)) == 1),
                    "wrong minimum on cycle")
            if weight == 0:
                surviving.append(word)
                broken += int(energy > 0)  # Removing the closing term loses progressions.
        for j in range(r):
            pairs = {(x[j-1], x[j]) for x in surviving}
            require(len(pairs) == len(surviving), "incident pair loses a label")
        progressions += len(surviving)
    require(broken > 0, "cycle mutation was not detected")
    return total, progressions, broken


def test_labels():
    count = copied = negative = 0
    for d, m in ((2, 6), (4, 4), (8, 2)):
        kept = set()
        for row in product(range(d), repeat=m+3):
            h, u, v, *z = row
            count += 1
            level = u - v - m*h + sum(z)
            score = -m*h*h + 2*h*u - 2*h*v + sum(t*t for t in z)
            negative += int(score < 0)
            if level == 0:
                require(score == sum((t-h)**2 for t in z), "copying identity")
                if score == 0:
                    kept.add(row)
        expected = {(h, u, u) + (h,)*m for h in range(d) for u in range(d)}
        require(kept == expected, "returned wire is not independent")
        copied += len(kept)
    require(negative > 0, "omitting the level filter was undetected")
    return count, copied, negative


def test_chords():
    checked = 0
    for n in range(2, 11):
        for slopes in combinations_with_replacement(range(-4, 3), n):
            values = [Q(1)]
            for delta in reversed(slopes):
                values.append(values[-1] + Q(delta, 2))
            if values[-1] < 0:
                continue
            for s in range(1, n):
                r = n-s-1
                bound = 2 - Q(1, s+1) - Q(1, r+1)
                require(values[s] > 0, "interior zero")
                require(values[s-1]+values[s+1] >= bound*values[s], "chord estimate")
                checked += 1
    require(checked > 0, "empty family of chords")
    return checked


def main():
    print("Cycle assignments, surviving progressions, lost without closing term",
          *test_cycles())
    print("Copy assignments, surviving labels, negative scores before selection",
          *test_labels())
    w = identity(4)
    w[1][2] = w[2][1] = 2
    require(transform(w)[0] == -3, "wrong off-support example")
    positive, negative = w, w
    for _ in range(3):
        positive = sigma(inverse(positive))
        negative = inverse(sigma(negative))
        require(transform(positive)[0] and transform(negative)[0], "seven-gate example")
    print("Finite chord instances", test_chords())
    chains = [(w, 2)]
    for v, p in ((1, 2), (2, 5), (3, 3)):
        gate = identity(2*v)
        for i in range(2*v):
            gate[i][(i+1) % (2*v)] += p
            gate[i][(i+v) % (2*v)] -= p*(i % 3)
        chains.append((gate, p))
    counts = [test_chain(a, p) for a, p in chains]
    exact, reversed_bad = map(sum, zip(*counts))
    require(exact == 40 and reversed_bad > 0, "chain controls")
    print("Exact sequences, failed reversed pairs", exact, reversed_bad)
    flip = [[int((i, j) == (l, k)) for k, l in product(range(2), repeat=2)]
            for i, j in product(range(2), repeat=2)]
    require(transform(flip)[0] == -1, "swap determinant")
    nxt = sigma(inverse(flip))
    nonzero = [r for r in nxt if any(r)]
    require(nonzero and all(r == nonzero[0] or r == [-x for x in nonzero[0]]
                            for r in nonzero), "swap successor should have rank one")
    print("Swap control passed, successor has rank one")


if __name__ == "__main__":
    main()
