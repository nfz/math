"""Independent finite checks for the announcement and seed entropy results.

Run with python3 -I -B -O checks/verify.py. Only the standard library is used.
"""
from collections import Counter
from fractions import Fraction
from itertools import combinations, product
from math import comb, pi, sqrt


def require(ok, what):
    if not ok:
        raise ArithmeticError(what)


# Lists of the actual output cell lengths, including distinct equal-mass cells.
CELLS = {"A": [3]*4 + [5]*16, "B": [2]*2 + [6]*32,
         "U": [4]*16, "D": [1] + [6]*32}
ROWS = {}
for name, lengths in CELLS.items():
    counts = Counter()
    for length in lengths:
        counts[length-4] += 2**(6-length)
    require(sum(counts.values()) == 64, "unnormalized cell lengths")
    require(all(c % 32 == 0 for c in counts.values()), "half-mass split failed")
    ROWS[name] = tuple(sorted(x for x, c in counts.items() for _ in range(c//32)))


def online(names, n, record):
    """Tail counts with denominator 2**k, indexed by required excess."""
    pairs = [ROWS[name] for name in names]
    lower = min(x for pair in pairs for x in pair)
    upper = max(x for pair in pairs for x in pair)
    width = upper-lower
    indices = [(upper-x, upper-y) for x, y in pairs]
    old = [1]
    out = {}
    for k in range(1, n+1):
        padded = [2**(k-1)]*width + old + [0]*width
        # Start at k*lower. At i the new threshold is k*lower + i.
        new = [0]*(k*width+1)
        for dx, dy in indices:
            for i in range(len(new)):
                c = padded[i+dx]+padded[i+dy]
                if c > new[i]:
                    new[i] = c
        old = new
        if k in record:
            out[k] = (k*lower, old)
    require(set(out) == set(record), "missing online horizon")
    return out


def excess(profile, k):
    first, tails = profile
    require(len(tails) > 1 and tails[0] == 2**k and tails[-1] > 0, "range")
    require(all(x >= y for x, y in zip(tails, tails[1:])), "nonmonotone tail")
    return first + Fraction(sum(tails[1:]), 2**k)


def preview_ab(n):
    """For each count r of B, solve the polynomial differential equation.

    If P=(1+s)^(n-r)(1+s^2)^r then
    (1+s)(1+s^2)P'=[n-r+2rs+(n+r)s^2]P. Each r starts from scratch.
    """
    best = [0]*(4*n+1)
    for r in range(n+1):
        m = n+r
        c = [1]
        a, b, d = 1, 0, 0
        for j in range(m):
            top = (n-r-j)*a + (2*r-j+1)*b + (m-j+2)*d
            nxt, rem = divmod(top, j+1)
            require(nxt >= 0 and rem == 0, "invalid polynomial coefficient")
            c.append(nxt)
            a, b, d = nxt, a, b
        require(c == c[::-1] and sum(c) == 2**n, "polynomial symmetry or mass")
        tail = 0
        for i in range(4*n, -1, -1):
            x = i-2*n
            if -m <= x <= m and (x+m) % 2 == 0:
                tail += c[(x+m)//2]
            if tail > best[i]:
                best[i] = tail
    return -2*n, best


def fixed_words(names, n):
    """Enumerate every input word and every list of independent coin results."""
    a = n*min(min(ROWS[i]) for i in names)
    b = n*max(max(ROWS[i]) for i in names)
    best = [0]*(b-a+1)
    for word in product(names, repeat=n):
        hist = Counter(map(sum, product(*(ROWS[i] for i in word))))
        mass = 0
        for t in range(b, a-1, -1):
            mass += hist[t]
            best[t-a] = max(best[t-a], mass)
    return a, best


def direct_tree(names, n, full, threshold):
    """Separate enumeration of all labeled outputs, with no grouped coin law."""
    def grow(word, total):
        if not word:
            return int(total >= 4*n+threshold) << (6*n-total)
        if word[0] == "?":
            return max(sum(grow(word[1:], total+x) for x in CELLS[i])
                       for i in names)
        return sum(grow(word[1:], total+x) for x in CELLS[word[0]])
    words = product(names, repeat=n) if full else ["?"*n]
    return max(grow(word, 0) for word in words)


def small_checks():
    expected = {"AB": (1, 1), "AU": (1, Fraction(7, 8)),
                "AD": (Fraction(7, 8), Fraction(3, 4)),
                "UD": (Fraction(15, 8), Fraction(7, 4))}
    checked = 0
    for names, pair in expected.items():
        profiles = online(names, 3, {1, 2, 3})
        for n, now in profiles.items():
            early = fixed_words(names, n)
            require(now[0] == early[0] and len(now[1]) == len(early[1])
                    and all(x >= y for x, y in zip(now[1], early[1])), "timing order")
            if n <= 2:
                for full, (lo, tail) in enumerate((now, early)):
                    for t, x in enumerate(tail, lo):
                        require(direct_tree(names, n, full, t) == x*32**n,
                                "labeled tree disagrees with coin recursion")
                        checked += 1
            if n == 3:
                require((excess(now, n), excess(early, n)) == pair, "three rounds")
                if names == "UD":
                    require(now[1][-6:] == [5, 4, 2, 2, 1, 1]
                            and early[1][-6:] == [4, 4, 2, 2, 1, 1], "UD tails")
    for n in range(1, 8):
        require(preview_ab(n) == fixed_words("AB", n), "polynomial check")
    flat = online("AU", 50, set(range(1, 51)))
    for n, (lo, tail) in flat.items():
        for t in range(1, n+1):
            count = sum(comb(n, j)*((2*j-n >= t)+(2*j-n > t)) for j in range(n+1))
            require(tail[t-lo] == count, "reflection check")
    require(checked == 112 and len(flat) == 50, "incomplete tree or reflection checks")
    print("Labeled tree thresholds", checked, "preview enumerations 7, reflection horizons 50")


def scheduled(names, r, threshold):
    """Zero-based times. Enumerate announcement tuples before branching on output."""
    n = len(r)

    def visit(t, chosen, remaining):
        if t == n:
            return int(remaining <= 0)
        group = [j for j, time in enumerate(r) if time == t]
        values = []
        for batch in product(names, repeat=len(group)):
            announced = chosen.copy()
            announced.update(zip(group, batch))
            values.append(sum(visit(t+1, announced, remaining-x)
                              for x in ROWS[announced[t]]))
        return max(values)
    return visit(0, {}, threshold)


def check_schedules():
    n = 4
    schedules = list(product(*(range(j+1) for j in range(n))))
    require(len(set(schedules)) == 24, "missing four-step schedules")
    edges = 0
    for names in ("AB", "AU"):
        lo, early = fixed_words(names, n)
        profiles = {r: [scheduled(names, r, lo+i) for i in range(len(early))]
                    for r in schedules}
        require(profiles[(0,)*n] == early, "early boundary")
        require(profiles[tuple(range(n))] == online(names, n, {n})[n][1],
                "sequential boundary")
        strict = 0
        for r, profile in profiles.items():
            for j, time in enumerate(r):
                if time:
                    earlier = profiles[r[:j]+(time-1,)+r[j+1:]]
                    require(all(x >= y for x, y in zip(profile, earlier)),
                            "earlier announcement increased a tail")
                    edges += 1
                    strict += earlier != profile
        require(strict > 0, "schedule comparison vacuous")
    require(edges == 92, "schedule comparison count")
    print("Two pairs, 24 schedules each, 92 one-position timing comparisons")


def rank(rows):
    """Exact elimination using at most one normalized row per pivot column."""
    basis = {}
    for row in rows:
        v = list(map(Fraction, row))
        for j in range(len(v)):
            if not v[j]:
                continue
            if j not in basis:
                basis[j] = [x/v[j] for x in v]
                break
            v = [x-v[j]*y for x, y in zip(v, basis[j])]
    return len(basis)


def check_incidence():
    # D=3, m=(1,2), L=2. Every row contains the allowed actions.
    data = []
    for a, b in [(3, 3), (5, 2), (1, 4)]:
        block = [tuple(int(i not in group1+group2) for i in range(12))
                 for group1 in combinations(range(6), a)
                 for group2 in combinations(range(6, 12), b)]
        require(len(block) == comb(6, a)*comb(6, b), "missing sets")
        data.append(block)
    all_rows = sum(data, [])
    target = (1,)*6 + (2,)*6
    require(len(set(all_rows)) == 580 and rank(all_rows) == 12, "full column rank")
    require(all(sum(x*y for x, y in zip(row, target)) == 9 for row in all_rows),
            "target success unequal")
    require(all(sum(Fraction(sum(row[i] for row in block), 3*len(block))
                    for block in data) == Fraction(1, 2) for i in range(12)), "dual")
    # Destructive control: delete both pairwise perturbations. The base sets
    # alone let the uniform mass vector attain the same success probability.
    wrong = (1,)*12
    always_half = lambda rows: all(2*sum(x*y for x, y in zip(row, wrong)) == sum(wrong)
                                   for row in rows)
    require(rank(data[0]) == 11 and always_half(data[0]) and not always_half(all_rows),
            "deleted constraints did not destroy uniqueness")
    print("Allowed-set matrix 580 by 12, rank 12, deleted-pair control rank 11")


def table():
    published = {4: ("0.593750", "0.562500"), 16: ("0.685070", "0.517918"),
                 64: ("0.738483", "0.467726"), 256: ("0.767413", "0.435668"),
                 1024: ("0.782454", "0.417889")}
    now = online("AB", max(published), set(published))
    for n in sorted(published):
        early = preview_ab(n)
        require(all(x >= y for x, y in zip(now[n][1], early[1])), "tail dominance")
        values = tuple("%.6f" % (float(excess(p, n))/sqrt(n)) for p in (now[n], early))
        require(values == published[n], "incorrect table at n=%d" % n)
        print(n, *values)
    print("Limit %.6f %.6f" % (sqrt(2/pi), 1/sqrt(2*pi)))


if __name__ == "__main__":
    small_checks()
    check_schedules()
    check_incidence()
    table()
    print("PASS")
