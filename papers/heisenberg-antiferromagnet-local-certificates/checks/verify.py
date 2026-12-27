"""Independent integer check of the 61-site identity and small cluster examples."""
from collections import defaultdict
from fractions import Fraction
from functools import lru_cache
from hashlib import sha256
from itertools import permutations, product
from math import comb
from operator import mul
from pathlib import Path
import json
import struct

ROOT = Path(__file__).resolve().parent / 'certs'
NAME = 'R4_d61_d2_8_3x3all_d13c'
MANIFEST = '7a85bea4c5e45cde74ce1ac591cbf05fab997a80fc89c544944a2dd9f0d7f1f5'
D = 844424930131968
BR = 1 << 20
BOUND = Fraction(-2999028647361, 4398046511104)
DIMS = ((86, 69, 80, 74, 154), (122, 96, 115, 102, 217),
        (103, 76, 93, 86, 177), (18, 7, 13, 12, 23))
WEIGHTS = ((1,), (1, 1, 1), (2, 6, 6, 6, 6), (6, 1, 1, 15, 15, 10, 10))
KINDS = ({'I': 0, 's2': 2, 'chi3': 3}, {'s1': 1, 'c2': 2, 't3': 3},
         {'T2': 2, 'T3': 3}, {'W3': 3})
AXES = (1, 2, 3)


def require(ok, issue):
    if not ok:
        raise ValueError(issue)


def rejected(fn, issue):
    try:
        fn()
    except ValueError as exc:
        if str(exc) == issue:
            return
        raise
    raise RuntimeError('accepted negative control: ' + issue)


def read_triangles(doc, field, header):
    raw = (ROOT / (NAME + '.' + field + '.bin')).read_bytes()
    require(len(raw) == doc[field + '_bytes'] and
            sha256(raw).hexdigest() == doc[field + '_sha256'], 'data digest')
    require(raw.startswith(header), 'triangle header')
    i = len(header)
    blocks = []
    for group in DIMS:
        for d in group:
            require(struct.unpack_from('<I', raw, i)[0] == d, 'dimension')
            i += 4
            tri = []
            for length in range(d, 0, -1):
                tri.append(struct.unpack_from('<' + str(length) + 'q', raw, i))
                i += 8 * length
            blocks.append(tri)
    require(i == len(raw), 'trailing data')
    return blocks


def psd(gram, upper):
    # Form every upper entry of BR^2 G - R^t R. Each |E_ij| charges both rows.
    d = len(gram)
    require(d == len(upper) and d > 0, 'empty matrix')
    require(all(len(gram[i]) == len(upper[i]) == d-i for i in range(d)), 'shape')
    require(min(row[0] for row in upper) > 0, 'factor diagonal')
    cols = [tuple(upper[i][j-i] for i in range(j+1)) for j in range(d)]
    margins = [0] * d
    for i, row in enumerate(gram):
        for j, val in enumerate(row, start=i):
            e = BR**2 * val - sum(map(mul, cols[i], cols[j]))
            if i == j:
                margins[i] += e
            else:
                margins[i] -= abs(e)
                margins[j] -= abs(e)
    require(min(margins) >= 0, 'negative margin')
    return min(margins), margins[0]


def unpack_basis(doc, b, spin, column):
    d = DIMS[spin][column]
    require(b['spin'] == spin and b['dim'] == d and len(b['basis']) == d,
            'block metadata')
    require(b['mult'] == (2 if column == 4 else 1) and
            tuple(b['weights']) == WEIGHTS[spin], 'component weights')
    prims = []
    for op in b['prim_ops']:
        k, ids = op['k'], op['s']
        require(len(ids) == len(set(ids)) == KINDS[spin][k] and
                all(type(i) is int and 0 <= i < 61 for i in ids), 'site indices')
        prims.append((k, tuple(tuple(doc['sites'][i]) for i in ids)))
    for row in b['basis']:
        require(row and len(set(p for p, s in row)) == len(row) and
                all(type(p) is int and 0 <= p < len(prims) and
                    type(s) is int and abs(s) == 1 for p, s in row), 'basis row')
    return prims


D4 = {(x, y): tuple((a*s, b*t) for a, b in ((x,y),(y,x))
                   for s, t in product((1,-1), repeat=2))
      for x, y in product(range(-10,11), repeat=2)}


def pair_weights(doc, grams, spin):
    """Accumulate C^t G C in the ordered primitive basis, then group translates."""
    out = defaultdict(int)
    prims = None
    for column in range(5):
        ix = 5*spin + column
        b = doc['blocks'][ix]
        ops = unpack_basis(doc, b, spin, column)
        if prims is None:
            prims = ops
            W = [[0] * len(prims) for _ in prims]
        require(ops == prims, 'primitive order')
        G = grams[ix]
        for r, u in enumerate(b['basis']):
            for c, v in enumerate(b['basis']):
                g = b['mult'] * (G[r][c-r] if c >= r else G[c][r-c])
                if g:
                    for p, a in u:
                        row = W[p]
                        scalar = a*g
                        for q, sign in v:
                            row[q] += scalar*sign
    for (k, u), row in zip(prims, W):
        for (l, v), val in zip(prims, row):
            if val:
                sites = u + v
                x, y = sites[0] if sites else (0, 0)
                rel = tuple((a-x, b-y) for a, b in sites)
                out[k, l, rel] += val
    # Reindex whole ordered slot tuples by D4. Slot order, hence the
    # direction of the product and the internal phases, are unchanged.
    grouped = defaultdict(int)
    for (k, l, rel), val in out.items():
        if val:
            canonical = min(zip(*(D4[p] for p in rel))) if rel else ()
            grouped[k, l, canonical] += val
    return grouped


# Terms are (integer coefficient, ordered string of axes).  The phase i^p
# multiplying each primitive is kept separately until the adjoint is taken.
def cross(j):
    a, b = (j % 3) + 1, ((j+1) % 3) + 1
    return [(1, (a, b)), (-1, (b, a))]


def catalog():
    rank2 = [[(2, (3, 3)), (-1, (1, 1)), (-1, (2, 2))],
             [(1, (1, 1)), (-1, (2, 2))]]
    for a, b in ((1, 2), (2, 3), (3, 1)):
        rank2.append([(1, (a, b)), (1, (b, a))])
    rank3 = []
    for line in (((2, '333'), (-1, '113'), (-1, '223')),
                 ((4, '331'), (-3, '111'), (-1, '221')),
                 ((4, '332'), (-3, '222'), (-1, '112')),
                 ((1, '111'), (-1, '221')), ((1, '112'), (-1, '222')),
                 ((1, '113'), (-1, '223')), ((1, '123'),)):
        rank3.append([(coef, word) for coef, pattern in line
                      for word in sorted(set(permutations(map(int, pattern))))])
    return {
        'I': (0, [[(1, ())]]),
        's2': (0, [[(1, (j, j)) for j in AXES]]),
        'chi3': (1, [[(s, (j,) + pair) for j in AXES for s, pair in cross(j)]]),
        's1': (0, [[(1, (j,))] for j in AXES]),
        'c2': (1, [cross(j) for j in AXES]),
        't3': (0, [[(1, (j, j, a)) for j in AXES] for a in AXES]),
        'T2': (0, rank2),
        'T3': (1, [[(n*s, pair + (b,)) for n, (a, b) in line
                    for s, pair in cross(a)] for line in rank2]),
        'W3': (0, rank3)
    }


OPS = catalog()


@lru_cache(None)
def contraction(spin, k, l, slots):
    """Reduce a pair using the equality pattern of its site slots."""
    pa, left = OPS[k]
    pb, right = OPS[l]
    require(len(left) == len(right) == len(WEIGHTS[spin]), 'component count')
    terms = defaultdict(int)
    size = len(set(slots))
    for u, v, weight in zip(left, right, WEIGHTS[spin]):
        for (a, w), (b, z) in product(u, v):
            require(len(w + z) == len(slots), 'operator arity')
            phase = pb - pa
            word = [0] * size
            for site, axis in zip(slots, w + z):
                prev = word[site]
                if prev and prev != axis:
                    phase += 1 if (axis-prev) % 3 == 1 else -1
                word[site] ^= axis
            c = weight * a * b
            terms[tuple(word), phase % 2] += c if phase % 4 < 2 else -c
    return [(tuple((i, a) for i, a in enumerate(w) if a), im, c)
            for (w, im), c in terms.items() if c]


@lru_cache(16384)
def geometry(points):
    """Normalize the support first, keeping all minimizers for its labels."""
    if not points:
        return (), [()]
    choices = []
    for swap, sx, sy in product((0, 1), (1, -1), (1, -1)):
        coords = [(sx*p[swap], sy*p[1-swap], i) for i, p in enumerate(points)]
        x, y, order = zip(*sorted(coords))
        ox, oy = min(x), min(y)
        shape = tuple((a-ox, b-oy) for a, b in zip(x, y))
        choices.append((shape, order))
    smallest = min(choices)[0]
    return smallest, [order for shape, order in choices if shape == smallest]


def orbit(points, labels):
    shape, orders = geometry(points)
    return shape, min(tuple(labels[i] for i in order) for order in orders)


def expand(sums, pairs, spin):
    for (k, l, rel), val in pairs.items():
        if val:
            pts = tuple(sorted(set(rel)))
            slots = tuple(pts.index(x) for x in rel)
            for word, im, c in contraction(spin, k, l, slots):
                sites = tuple(pts[i] for i, a in word)
                labels = tuple(a for i, a in word)
                sums[im][orbit(sites, labels)] += val * c


def target(sums):
    real, imag = sums
    require(not any(imag.values()), 'imaginary coefficient')
    clean = {k: v for k, v in real.items() if v}
    identity = clean.pop(((), ()), 0)
    require(Fraction(-identity, D) == BOUND, 'constant coefficient')
    expected = {(((0, 0), (0, 1)), (j, j)): D//2 for j in AXES}
    require(clean == expected, 'bond coefficients')
    return identity


def clusters():
    # Enumerate all sectors of the star with the central spin in bit 2.
    witness = {}
    for s in range(32):
        k = bin(s).count('1')
        witness[s] = 1 if k in (0, 5) else (5-k if s & 4 else k)
    require(min(witness.values()) > 0, 'star positivity')
    for s, x in witness.items():
        y = 0
        for leaf in (1, 2, 8, 16):
            y += x if bool(s & 4) == bool(s & leaf) else -x-2*witness[s ^ 4 ^ leaf]
        require(y == (4 if s in (0, 31) else -6)*x, 'star row')
    bonds, points = set(), set()
    for a, b, j, s in product(range(3), range(3), range(2), (-1, 1)):
        u = [a+b, a-b]
        v = list(u)
        v[j] += s
        points.update((tuple(u), tuple(v)))
        x, y = min(u, v)
        bonds.add(((x-y) % 6, y % 3, j))
    require(len(bonds) == 36 and len(points) == 25, 'cross partition')
    for L, n in [(6, 23), (7, 25), (12, 25), (18, 25)]:
        require(len({(x % L, y % L) for x, y in points}) == n, 'torus injection')
    require(comb(25, 16) == 2042975 and comb(41, 16) == 103077446706, 'sector size')


def main():
    clusters()
    raw = (ROOT / (NAME + '.json')).read_bytes()
    require(sha256(raw).hexdigest() == MANIFEST, 'manifest digest')
    doc = json.loads(raw)
    require(int(doc['S_den']) == D and Fraction(doc['e_lb_exact']) == BOUND
            and doc['B_R'] == BR and doc['n_blocks'] == len(doc['blocks']) == 20,
            'manifest')
    sites = {tuple(p) for p in doc['sites']}
    require(len(doc['sites']) == len(sites) == 61 and
            all(abs(x)+abs(y) <= 5 for x, y in sites) and
            doc['min_torus_L'] == 11, 'diamond')
    for L, n in ((10, 59), (11, 61)):
        require(len({(x % L, y % L) for x, y in sites}) == n, 'diamond injection')
    grams = read_triangles(doc, 'gram', struct.pack('<4sIII', b'PGSM', 1, 20, 64))
    factors = read_triangles(doc, 'chol', struct.pack('<4sIIIQ', b'PSCH', 1, 20, 0, BR))
    margins = [psd(g, r) for g, r in zip(grams, factors)]
    require(len(margins) == 20, 'incomplete positivity check')
    bad = list(grams[0])
    bad[0] = (-1,) + bad[0][1:]
    rejected(lambda: psd(bad, factors[0]), 'negative margin')
    minima = [m[0] for m in margins]
    require([min(minima[i:i+5]) for i in range(0, 20, 5)] ==
            [1276947068409234, 1303388667056832, 295932606023150, 142339046602110],
            'family margins')
    r0 = factors[0][0]
    e0 = [BR**2*g - r0[0]*r for g, r in zip(grams[0][0], r0)]
    require((e0[0], sum(map(abs, e0[1:]))) == (1535168725361415, 258221656952181),
            'identity residual')
    require(min(row[0] for r in factors for row in r) == 207950687, 'minimum diagonal')
    first = doc['blocks'][0]
    require(first['basis'][0] == [[0, 1]] and first['prim_ops'][0] == {'k':'I', 's':[]}
            and first['mult'] == 1 and first['weights'] == [1], 'identity row')
    slack = margins[0][1]
    require(slack == 1276947068409234, 'identity margin')
    print('Minimum diagonal dominance margins by block:', minima, flush=True)
    sums = defaultdict(int), defaultdict(int)
    for spin in range(4):
        pairs = pair_weights(doc, grams, spin)
        expand(sums, pairs, spin)
        count = sum(bool(x) for x in pairs.values())
        require(count == (54504, 117508, 88483, 6548)[spin], 'pair counts')
        print('Family', spin, 'nonzero ordered pair classes:', count, flush=True)
    identity = target(sums)
    print('Identity:', identity, 'each bond orbit:', D//2, 'bound:', BOUND)
    stronger = BOUND + Fraction(slack, D * BR**2)
    require(stronger == Fraction(-105518939833603130582970813,
                                 154742504910672534362390528), 'slack correction')
    print('Bound including the identity row margin:', stronger)
    # Add the positive square I^* I. Positivity survives, the constant must fail.
    expand(sums, {('I', 'I', ()): 1}, 0)
    rejected(lambda: target(sums), 'constant coefficient')
    expand(sums, {('I', 'I', ()): -1}, 0)
    expand(sums, {('I', 's2', ((0, 0), (1, 0))): 1}, 0)
    rejected(lambda: target(sums), 'bond coefficients')
    expand(sums, {('I', 's2', ((0, 0), (1, 0))): -1}, 0)
    # A single directed two-site cross term with i times a scalar triple product.
    # Choose disjoint supports so no real terms can mask an imaginary residue.
    expand(sums, {('s2', 'chi3', ((0, 0), (1, 0), (0, 1), (2, 0), (3, 1))): 1}, 0)
    rejected(lambda: target(sums), 'imaginary coefficient')
    print('PASS: all blocks, ordered products, star, torus checks, four controls')


if __name__ == '__main__':
    main()
