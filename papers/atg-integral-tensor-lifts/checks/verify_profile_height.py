"""Rebuild the height bounds, binary optimum witnesses and field cuts."""
import hashlib
import math
import struct
import sys
from collections import Counter
from fractions import Fraction as Q
from itertools import combinations, product
from math import factorial as fac
from pathlib import Path

if __name__ == "__main__":
    sys.path.insert(0, str(Path(__file__).resolve().parent))
from certificate import cli, require

PI, E, L2 = Q(355, 113), Q(27182819, 10**7), Q(693147181, 10**9)


def bounds(d):
    m, h, t = 16, 8, len(d)
    power = math.lcm(*(2*i for i in d))
    factor = (m-1)**((t+1)*power) / PI**power
    upper = h**(2*t)*m*m*math.prod(d)*(sum(d)+2)*L2/2
    target = max(factor * fac(b//2)**(2*power//b) *
                 math.prod(fac(a)**(power//(2*a)) for i, a in enumerate(d) if i != j)
                 / (2*PI*E)**((t-1)*power//2) for j, b in enumerate(d))
    high = min(math.isqrt(int(upper)), h**(t+1)*math.prod(d))
    lo, hi = 0, high
    require(hi**power > target, "inconsistent bounds")
    while hi-lo > 1:
        mid = (lo+hi)//2
        if mid**power > target:
            hi = mid
        else:
            lo = mid

    def digits(value, cap):
        total = count = 0
        while total < value:
            total = total*m+cap
            count += 1
        return count

    return dict(dimensions=list(d), m=m, height_min=hi, height_max=high,
                positional_min=digits(hi, h), positional_max=digits(high, m-1-h))


def binary(a, b):
    xs = list(product((0, 1), repeat=a))
    ys = list(product((0, 1), repeat=b))
    best, tried, digest = {}, 0, hashlib.sha256()
    # Optimize over all sign assignments, taking the lexicographically first
    # minimizer. Evaluate the output subset extremum by separating signs.
    for flat in product((-1, 0, 1), repeat=a*b):
        tried += 1
        code = sum((v & 1) << j for j, v in enumerate(flat))
        matrix = [list(flat[i:i+a]) for i in range(0, len(flat), a)]
        height = 0
        for x in xs:
            col = [sum(q*v for q, v in zip(row, x)) for row in matrix]
            height = max(height, sum(max(v, 0) for v in col), sum(max(-v, 0) for v in col))
        if code not in best or height < best[code][0]:
            best[code] = height, matrix
    hist = Counter()
    witnesses = []
    for code in range(1 << (a*b)):
        height, matrix = best[code]
        witnesses.append(matrix)
        values = [sum(y[i]*matrix[i][j]*x[j] for i in range(b) for j in range(a))
                  for y in ys for x in xs]
        require(max(map(abs, values)) == height, "subset extremum")
        digest.update(struct.pack("<%dq" % len(values), *values))
        hist[height] += 1
    require(max(hist) == (1 if b < 3 else 2), "binary transition")
    return dict(a=a, b=b, assignments=tried, targets=len(best), worst=max(hist),
                histogram=[list(p) for p in sorted(hist.items())], witnesses=witnesses,
                matrix_sha=digest.hexdigest(), submitted_entries=len(best)*len(xs)*len(ys))


def subspaces(n):
    # Each space not in the old hyperplane extends its intersection U
    # by exactly one coset of U outside the hyperplane.
    if not n:
        yield {0}
        return
    for space in subspaces(n-1):
        yield space
        outside = set(range(1 << (n-1), 1 << n))
        while outside:
            v = min(outside)
            coset = {u ^ v for u in space}
            outside -= coset
            yield space | coset


def parts(n, count):
    for cuts in combinations(range(1, n), count-1):
        yield [b-a for a, b in zip((0,)+cuts, cuts+(n,))]


def flags():
    rows = []
    for a in range(1, 7):
        spaces = [(a-(len(s).bit_length()-1), max(s).bit_length()) for s in subspaces(a)]
        for b in range(1, 7):
            n = checks = 0
            for length in range(1, min(a, b)+1):
                for x, y in product(parts(a, length), parts(b, length)):
                    if any(y[i]*x[i+1] >= y[i+1]*x[i] for i in range(length-1)):
                        continue
                    n += 1
                    sizes = [0]
                    vertices = [(a, 0)]
                    for p, q in zip(x, y):
                        sizes.extend([sizes[-1]+q]*p)
                        vertices.append((a+1-len(sizes), sizes[-1]))
                    cuts = [(u, sizes[j]) for u, j in spaces]
                    checks += len(cuts)
                    require(set(vertices) <= set(cuts), "prefix missing")
                    for p, q in zip(x, y):
                        require(min(q*u+p*v for u, v in cuts) ==
                                sum(min(q*s, p*t) for s, t in zip(x, y)), "cut inequality")
            rows.append([a, b, len(spaces), n, checks])
    return dict(rows=rows, profiles=sum(r[-2] for r in rows), cut_checks=sum(r[-1] for r in rows))


def reconstruct():
    def atan(q, k):
        return sum(Q((-1)**j, (2*j+1)*q**(2*j+1)) for j in range(k))
    require(16*atan(5, 13)-4*atan(239, 6) < PI, "Machin bound")
    require(sum(Q(1, fac(i)) for i in range(15))+Q(2, fac(15)) < E, "exp bound")
    require(sum(Q(1, i*2**i) for i in range(1, 48))+Q(1, 2**47) < L2, "log bound")
    rect = [bounds(d) for d in product([2**i for i in range(1, 9)], repeat=2)]
    star = [bounds([2**i]*k) for k in (3, 4, 5) for i in range(1, 6)]
    sample = bounds([128, 128])
    require([sample[k] for k in ("height_min", "height_max", "positional_min", "positional_max")]
            == [44593, 1239417, 5, 6], "sample")
    bins = [binary(a, b) for b in (1, 2, 3) for a in range(1, b+1)]
    count = sum(row["assignments"] for row in bins)
    f = flags()
    require((count, f["profiles"], f["cut_checks"]) == (20532, 177, 197274), "coverage")
    result = dict(constants=list(map(str, (PI, E, L2))), flags=f, sample=sample,
                  binary=dict(rectangles=bins, sign_assignments=count), rectangles=rect, star=star,
                  source_sha="9d0dd5e7a2efb165b83321a9e1ba16c4246bb23922d2c74d7205b46eb051989c",
                  violations=0,
                  scope="Worst over all site sizes given endpoint ranks. Unrestricted height-minimizing representatives preserving the ordinary profile, and fixed positive radix multipliers.")
    return result, f"{len(rect)} rectangles, {len(star)} stars, {count} signings, {f['cut_checks']} cuts"


TABLES = [("rectangles",), ("star",), ("binary", "rectangles"), ("flags", "rows"),
          ("binary", "rectangles", 5, "witnesses"), ("binary", "rectangles", 5, "histogram")]
CORRUPTIONS = [
    (("rectangles",), [bounds([128, 128])]),
    (("rectangles", 1, "dimensions", 0), 0),
    (("rectangles", 0, "height_min"), 311),
    (("star", 2, "m"), 17),
    (("flags", "rows"), [[1, 1, 2, 98637, 197274]]),
    (("flags", "profiles"), 0),
    (("binary", "rectangles", 0, "witnesses", 0), []),
    (("binary", "rectangles", 0, "witnesses", 0, 0, 0), 2),
    (("binary", "rectangles", 0, "a"), True),
    (("violations",), 1),
]

if __name__ == "__main__":
    cli("profile_height", reconstruct, TABLES, CORRUPTIONS)
