"""Offline exact verifier for the square/triangular quantizer comparison."""
from decimal import Decimal, localcontext, Rounded, Inexact
from fractions import Fraction as Q
from hashlib import sha256
from math import isqrt
from pathlib import Path
from random import Random
from struct import pack, unpack
import gzip

ROOT = Path(__file__).resolve().parent
DIGEST = {
    72: "cfa645320a471fada00c93524326bd5166714cd03b32324fa4151a2072d924d8",
    144: "abe47b2c6b362beb577ea9feb008c21769a88ff675546514d27b6839c6715f56",
    1152: "202586eeec454c97f649ec5e00e15c7b1e86e4e0a062978bed21a13913f01d3e",
}


def require(test, message):
    if not test:
        raise ValueError(message)


def orbit(i, j, m):
    indices = set()
    for _ in range(6):
        indices.update(((i % m, j % m), (j % m, i % m)))
        i, j = -j, i + j
    return indices


def expand(m, raw):
    size = sum((m - j) // 2 - j + 1 for j in range(m // 3 + 1))
    require(len(raw) == size * 8, "invalid chamber size")
    reps = iter(unpack("<%dQ" % size, raw))
    p = [None] * (m * m)
    for j in range(m // 3 + 1):
        for i in range(j, (m - j) // 2 + 1):
            value = next(reps)
            for x, y in orbit(i, j, m):
                k = x * m + y
                require(p[k] is None, "duplicate orbit")
                p[k] = value
    require(None not in p and sum(p) > 0, "missing sites or zero total mass")
    require(sha256(pack("<%dQ" % (m * m), *p)).hexdigest() == DIGEST[m],
            "unexpected full probability grid")
    return p


def tables(m, f, r, s):
    n = m * f
    kernel, energy = [], []
    for i in range(r, n, f):
        for j in range(s, n, f):
            # Select a Voronoi representative. Ties give identical costs.
            for x, y in ((i, j), (i-n, j), (i, j-n), (i-n, j-n)):
                k = max(abs(2*x+y), abs(x+2*y), abs(x-y))
                if k <= n:
                    kernel.append(k*(2*n-k))
                    energy.append(x*x+x*y+y*y)
                    break
            else:
                raise ValueError("cell miss")
    require(len(kernel) == m*m and max(energy)*3 <= n*n, "covering radius")
    return kernel, energy


def direct(m, a, b, i, j):
    return sum(t * b[((i-x) % m) * m + (j-y) % m]
               for x in range(m) for y, t in enumerate(a[x*m:(x+1)*m]) if t)


def circular(m, a, b):
    """Exact convolution. Pack digits in little-endian coefficient order."""
    require(m >= 1 and len(a) == len(b) == m*m and min(a+b) >= 0, "input")
    cap = max(max(a), max(b), sum(a)*max(b))
    width = len(str(cap))
    row = m*width
    def polynomial(v):
        return Decimal("".join("0"*row + "".join(
            str(t).zfill(width) for t in v[(i-1)*m:i*m][::-1])
            for i in range(m, 0, -1)))
    digits = 4*m*row
    with localcontext() as ctx:
        ctx.prec = digits + 1
        ctx.Emax = digits + 1
        ctx.Emin = -ctx.Emax
        ctx.traps[Inexact] = ctx.traps[Rounded] = True
        val = polynomial(a) * polynomial(b)
        # Fold the two halves in the row index and then in the column index.
        parts = format(val, 'f').zfill(digits)
        half = digits // 2
        folded = Decimal(parts[:half]) + Decimal(parts[half:])
        text = format(folded, 'f').zfill(half)
        require(len(parts) == digits and len(text) == half, "width")
    result = []
    for end in range(half, 0, -2*row):
        lo = end-2*row
        # Add the two half rows, using Python's exact integers in short blocks.
        for k in range(row, 0, -128*width):
            start = max(0, k-128*width)
            block = str(int(text[lo+start:lo+k]) +
                        int(text[lo+row+start:lo+row+k])).zfill(k-start)
            require(len(block) == k-start, "carry")
            result.extend(int(block[u-width:u]) for u in range(k-start, 0, -width))
    require(sum(result) == sum(a)*sum(b) and max(result) <= cap, "folding")
    for i, j in ((0, 0), (m//3, (m-1)//2)):
        require(result[i*m+j] == direct(m, a, b, i, j), "direct sum")
    return result


def witness(m, f, lam):
    p = expand(m, gzip.decompress((ROOT / ("mass%d.gz" % m)).read_bytes()))
    n, w = m*f, sum(p)
    visited = set()
    peaks = []
    for r in range(f):
        for s in range(f):
            if (r, s) in visited:
                continue
            cells = orbit(r, s, f)
            require(not visited.intersection(cells), "overlapping cosets")
            visited.update(cells)
            h, d = tables(m, f, r, s)
            z = circular(m, p, h)
            if r == s == 0:
                cost = Q(sum(t*c for t, c in zip(p, d)), n*n*w)
                gain = Q(sum(t*y for t, y in zip(p, z)), 6*n*n*w*w)
            a, b = lam.denominator, 3*lam.numerator*w
            peak = max(a*y-b*c for y, c in zip(z, d))
            peaks.append(Q(peak, 3*a*w*n*n))
            print("m", m, "coset", (r, s), "peak", peaks[-1], flush=True)
    require(len(visited) == f*f, "coset coverage")
    intercept = max(peaks) + (Q(4, 3)+lam)/(3*n*n) - gain
    require(intercept + lam*cost >= gain, "dual feasibility")
    print("cost", cost, "value", cost+gain, "intercept", intercept, flush=True)
    return cost, cost+gain, intercept


def geometric_checks():
    # Test intersection areas by clipping a hexagon in coordinates
    # (2 e1 . x, 2 e2 . x), in which the third coordinate is the difference.
    poly = [(Q(x), Q(y)) for x, y in
            [(1, 1), (0, 1), (-1, 0), (-1, -1), (0, -1), (1, 0)]]
    def overlap(a, b):
        points = poly
        for u, v in ((1,0), (-1,0), (0,1), (0,-1), (1,-1), (-1,1)):
            new = []
            for (x, y), (xx, yy) in zip(points, points[1:]+points[:1]):
                t = 1-u*(x+a)-v*(y+b)
                r = 1-u*(xx+a)-v*(yy+b)
                if t >= 0:
                    new.append((x, y))
                if t*r < 0:
                    new.append((x+(xx-x)*t/(t-r), y+(yy-y)*t/(t-r)))
            points = new
        return sum(x*yy-xx*y for (x, y), (xx, yy)
                   in zip(points, points[1:]+points[:1])) / Q(6)
    m = 9
    h, d = tables(m, 1, 0, 0)
    for i in range(-m, m+1):
        for j in range(-m, m+1):
            a, b = Q(2*i+j, m), Q(i+2*j, m)
            if max(abs(a), abs(b), abs(a-b)) <= 1:
                k = (i % m)*m + (j % m)
                require(1-overlap(a, b) == Q(h[k]+3*d[k], 3*m*m), "clipping")
    # At this proposed fourth-moment deficit the necessary inequality fails.
    x = Q(2664, 10**6)
    remainder = (Q(4, 3)-x)**2/2 - Q(4, 5) - Q(43, 5)*x
    require(remainder > 0 and remainder**2 > 64*4*x/175, "D4 deficit")


def controls():
    geometric_checks()
    rng = Random(173)
    for m in range(1, 11):
        p = [rng.randrange(10**12) for _ in range(m*m)]
        h = [rng.randrange(10**6) for _ in range(m*m)]
        z = circular(m, p, h)
        ref = [direct(m, p, h, i, j) for i in range(m) for j in range(m)]
        require(z == ref, "all small sums")
    raw = gzip.decompress((ROOT / "mass72.gz").read_bytes())
    for bad in (raw[:-8], bytes(len(raw)), bytes([raw[0]^1])+raw[1:]):
        try:
            expand(72, bad)
        except ValueError:
            continue
        raise ValueError("damaged witness accepted")


def sqrt_down(x):
    scale = 10**16
    r = isqrt(x.numerator * scale**2 // x.denominator)
    return Q(r, scale)


def comparison(s, value):
    require(0 < 48*s*s < 1 and s > 0 and value > 0, "branch check")
    return 3*value**4 - s*s


def check_signs(y, w, z):
    q = Q(1, 10**14)
    def intervals(triple):
        return tuple(q*(t//q) for t in triple)
    sy, vy, iy = intervals(y)
    sw, vw, iw = intervals(w)
    sz, vz, iz = intervals(z)
    # The entire calculation below uses the printed rational enclosures.
    def upper_z(s):
        return Q(169, 125)*s + iz + q
    def upper_y(s):
        return Q(5, 4)*s + iy + q
    def atan_part(x, k):
        return sum((-1)**j*x**(2*j+1)/(2*j+1) for j in range(k))
    pi0 = Q("3.14159265")
    require(16*atan_part(Q(1, 5), 10)-4*atan_part(Q(1, 239), 5) > pi0,
            "lower endpoint for pi")
    g = Q("1.73205081")
    require(g*g > 3, "root")
    def lower(s):
        return sqrt_down(2*s/3) - (g/pi0-Q(1, 3))*s
    u, a, b, c, d = map(Q, ("0.064", "0.06755", "0.068", "0.073", "0.094"))
    left, right = map(Q, ("0.067646146", "0.067647709"))
    require(0 < u < a < sz < sz+q < left < right < b < sw < c < d, "order")
    require(comparison(a, lower(a)) > 0, "initial sign")
    require((upper_z(a)-lower(u))/(a-u) < Q(7, 5), "secant bound")
    require(48*b*b*Q(7, 5)**4 < 1, "derivative")
    require(vw > vz, "increasing chord")
    chord = vz + (vw-vz)*(left-sz-q)/(sw-sz)
    require(comparison(left, chord-Q(6, 10**11)) > 0, "lower chord")
    require(comparison(right, upper_z(right)+Q(4, 10**11)) < 0, "upper line")
    for fn, points in ((upper_z, (right, c)), (upper_y, (c, d))):
        for x in points:
            require(comparison(x, fn(x)) < 0, "affine comparison")
    require(comparison(d, d+Q(5, 36)) < 0 and 48*Q(5, 36)**2 < 1, "tail")
    lo, hi = Q("0.0781110412"), Q("0.0781128461")
    require(3*lo**2 < 4*left**2 and 4*right**2 < 3*hi**2, "unit conversion")
    return [tuple(v//q for v in row) for row in (z, w, y)]


if __name__ == "__main__":
    controls()
    y = witness(72, 1, Q(1, 4))
    w = witness(144, 1, Q(43, 125))
    z = witness(1152, 6, Q(44, 125))
    rows = check_signs(y, w, z)
    require(rows == [(6764309743432, 19762059562274, 10616727682761),
                     (6835865478771, 19858312747020, 10673628595418),
                     (7861773608746, 21185601634644, 11368593646343)],
            "paper table")
    try:
        check_signs(y, w, (z[0], z[1], z[2]+Q(1, 10**9)))
    except ValueError as err:
        require(str(err) == "upper line", "wrong control failure")
    else:
        raise ValueError("false upper endpoint accepted")
    print("PASS: three witnesses, rational inequalities and destructive controls")
    print("0.0781110412 < v* < 0.0781128461")
