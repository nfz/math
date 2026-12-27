"""Independent half-period rank search and exact cover arithmetic."""
import math
import sys
from fractions import Fraction as F
from itertools import product
from pathlib import Path

if __name__ == "__main__":
    sys.path.insert(0, str(Path(__file__).resolve().parent))
from certificate import cli, require

UNITS = range(1, 16, 2)
LINES = [[15, 5, 59460356, 125, 64], [16, 4, 57434918, 15, 8],
         [18, 3, 53588674, 7, 4], [20, 2, 50000000, 8, 5], [22, 1, 46651650, 19, 13]]


def add(space, row, prime):
    for j, w in space:
        if row[j]:
            row = [(x-y*row[j]) % prime for x, y in zip(row, w)]
    if not any(x % prime for x in row):
        return space
    pivot = next(j for j, x in enumerate(row) if x % prime)
    inv = pow(row[pivot], -1, prime)
    return space+((pivot, tuple(x*inv % prime for x in row)),)


def candidates(w, left, u):
    cells = [set() for _ in range(16)]
    for n in range(left, left+w+1):
        cells[pow(u, -1, 16)*n % 16].add(n)
    legal = [{x-y for x in cells[j] for y in cells[j+8]} for j in range(8)]
    require(all(k and k <= {8, -8} for k in legal), "half-period options")
    return [(1,)+t for t in product((1, -1), repeat=7)
            if any(all(z*i in cell for i, cell in zip((1,)+t, legal)) for z in (8, -8))]


def signature(w, left, d):
    options = [candidates(w, left, u) for u in UNITS]
    require(all(options), "empty scalar list")
    # Reproduce visit counts in natural slice order. At rank d-1,
    # a completion must meet every remaining row list inside the space.
    visited = [0]*9

    def visit(space, k):
        visited[k] += 1
        if len(space) >= d:
            return
        require(k < 8, "rank below bound")
        if len(space) == d-1:
            require(any(all(len(add(space, row, 1009)) == d for row in rows)
                        for rows in options[k:]), "completion below bound")
            return
        for row in options[k]:
            visit(add(space, row, 1009), k+1)

    visit((), 0)
    # Separate proof. F_3, different order and no look-ahead.
    states = {()}
    for i in (0, 3, 1, 2, 4, 7, 5, 6):
        states = {s for space in states for row in options[i] if len(s := add(space, row, 3)) < d}
    require(not states, "surviving low-rank signature")
    return dict(width=w, left=left, certified_at_least=d,
                lengths=list(map(len, options)), visited=visited)


def upper(paired):
    def center(x):
        return (x+8) % 16-8
    rows = [[-center((16-u)*j) if paired and u > 8 else center(u*j)
             for j in range(16)] for u in UNITS]
    width = max(map(max, rows))-min(map(min, rows))
    sums = {tuple(a+b for a, b in zip(r, s)) for r, s in zip(rows, rows[::-1])}
    require(len(sums) == 1 and (not paired or sums == {(0,)*16}), "rational rank upper bound")
    rank = 4 if paired else 5
    require(width == (16 if paired else 15), "scalar width")
    space = ()
    for i, row in enumerate(rows):
        require(all((x-(2*i+1)*j) % 16 == 0 for j, x in enumerate(row)), "residues")
        space = add(space, row, 1009)
    require(len(space) == rank, "rank lower bound")
    return dict(width=width, rank=rank, table=rows)


def ball(n, h):
    # (1-X^2)(1-X^8) A' = (2n(1-X^8) - 8n X^7(1-X^2)) A.
    a = [0]*10+[1]
    for j in range(1, h+1):
        v = (2*n*(a[-1]-a[-9])+(j-2)*a[-2]+(j-8-8*n)*a[-8]+(8*n-j+10)*a[-10])
        require(v > 0 and v % j == 0, "coefficient")
        a.append(v//j)
    return sum(a)


def cover(n, h, width, t):
    r = 2048
    size = ball(n, h)
    u, v = t.numerator, t.denominator
    pair_sum = sum((q**r-(q//2)**r) * sum(
        u**(abs(i)+abs(j))*v**(16-abs(i)-abs(j))
        for i, j in product(range(-8, 8), repeat=2) if (i-j) % q == 0)**n for q in (2, 4, 8))
    denom = v**(16*n-2*h)*u**(2*h)
    numer = pair_sum+denom*(16**r-8**r)*size
    scale = denom*size**2
    require(2**12*numer < scale and (n+11)**2*2**100 < 2**r, "cover inequalities")
    require(numer*10**12 % scale != 0, "strict rounding of cover bound")
    require((h+10)*width == 65520, "cover cost")
    bits = 11
    for _ in range(10):
        bits = 2*bits-1
    require(bits > 4*r, "amplification")
    return dict(n=n, h=h, width=width, r=r, t=str(t), directions=n+10, bits=12,
                volume_bits=size.bit_length(), volume_hex=hex(size), amplified=bits,
                gamma_upper_trillionths=(numer*10**12+scale-1)//scale)


def reconstruct():
    require(all(1009 % i for i in range(2, 32)), "field")
    cases = [signature(w, l, d) for w, d in ((15, 5), (17, 4), (19, 3), (21, 2))
             for l in range(16)]
    scalar = dict(classes=cases, visited=sum(sum(c["visited"]) for c in cases),
                  upper=[upper(False), upper(True)])
    for w, d, t, a, b in LINES:
        require(t**20*2**w >= 10**160, "weight bound")
        p = sum(t**abs(x)*10**(64-8*abs(x)) for x in range(-8, 8))
        require(p**b < 2**a*10**(64*b), "partition sum")
        require((210*a)**50 < d**9*(307*b)**50, "rank cost")
    for n in (1, 2):
        for h in range(1, 8*n+1):
            require(ball(n, h) == sum(sum(map(abs, v)) <= h
                                      for v in product(range(-8, 8), repeat=n)), "small volume")
    covers = [cover(2531, 4358, 15, F(3, 5)), cover(2646, 4085, 16, F(9, 16))]
    x, y = [c["directions"] for c in covers]
    require(5*x**50 < 2625**50 and 4**17*y**50 < 4256**50, "endpoints")
    require(20*(8192-4)-65520 == F(20*3360*307, 210), "midpoint")
    excess = 3360**2-2626*4257
    require(excess == 110718 and (3360**2)**5000 > 2**71*(2626*4257)**5000, "strict gap")
    finite = dict(covers=covers, positions_50=[1, 9, 17], mass_integer=[2626, 3360, 4257],
                  square_excess=excess, log_gap=math.log2(3360/math.sqrt(2626*4257)),
                  k_min=4, radix=16, r0=2048)
    result = dict(scalar=scalar, dual=dict(scale=20, max_ratio="307/210", lines=LINES),
                  finite=finite, violations=0,
                  scope="Arbitrary primitive projectively distinct directions, integral scalar lifts shared over eight unit slices, common per-atom width budget, integer output multiplier, slice offsets allowed. Actual ordinary ATG price of a congruent representative. Not all possible k-channel realizations.",
                  source_sha={"bend.py": "d2d5e8a01ee9b8db84e9a2acc125b59a5fc5773b663670d80ad1e16e9c3ef149",
                              "pairing128.py": "146e25e05f1b29deb933adc35b378d6f9a2220557969788a4023fac226203432",
                              "dot_class.py": "9285bf00178fc7bbde91863e72c54d6124c602c6b7423e3c75abd7faad12425d"})
    return result, f"{len(cases)} interval classes, {len(covers)} covers, excess {excess}"


TABLES = [("scalar", "classes"), ("scalar", "upper"), ("scalar", "upper", 0, "table"),
          ("dual", "lines"), ("finite", "covers"), ("finite", "mass_integer")]
CORRUPTIONS = [
    (("scalar", "classes"), [{}]*64),
    (("scalar", "classes", 0, "left"), 16),
    (("scalar", "classes", 1, "visited", 0), 2),
    (("scalar", "upper", 0), dict(width=15, rank=1, table=upper(False)["table"][:1])),
    (("scalar", "upper", 1, "table", 2, 0), 16),
    (("finite", "covers", 0, "volume_hex"), "0x1"),
    (("finite", "covers", 0, "t"), "0"),
    (("dual", "lines", 0, 2), 59460355),
    (("finite", "square_excess"), 0),
    (("source_sha",), {}),
]

if __name__ == "__main__":
    cli("bend", reconstruct, TABLES, CORRUPTIONS)
