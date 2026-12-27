"""Optional complete test for an external 25-site vector in ascending mask order."""
from array import array
from fractions import Fraction
from hashlib import sha256
from itertools import combinations, product
from pathlib import Path
import sys

DIGEST = 'eed5b6564d9dacb6970fef3e39cf0fb5800d65920c43a5b180acb569ea3ac2cc'


def masks():
    # Enumerating the omitted bits high to low gives ascending occupied masks.
    bits = [1 << i for i in range(24, -1, -1)]
    for omitted in combinations(bits, 9):
        yield (1 << 25) - 1 - sum(omitted)


def check(path):
    raw = Path(path).read_bytes()
    if len(raw) != 2042975*8 or sha256(raw).hexdigest() != DIGEST:
        raise ValueError('unexpected vector')
    x = array('q', raw)
    if sys.byteorder != 'little':
        x.byteswap()
    if len(x) != 2042975 or min(x) <= 0:
        raise ValueError('invalid entries')
    edges = set()
    for a, b, j, sign in product(range(3), range(3), range(2), (-1, 1)):
        u = (a+b, a-b)
        v = list(u)
        v[j] += sign
        edges.add(tuple(sorted((u, tuple(v)))))
    vertices = sorted({p for e in edges for p in e})
    if len(edges) != 36 or len(vertices) != 25:
        raise ValueError('geometry')
    flips = [(1 << vertices.index(u)) | (1 << vertices.index(v)) for u, v in edges]
    # Store value at mask, zero for all masks outside the sector.
    values = array('q', [0]) * (1 << 25)
    for s, xi in zip(masks(), x):
        values[s] = xi
    lo, hi, rows = (1000, 1), (-1000, 1), 0
    argmin = None
    for s in masks():
        xi = values[s]
        if xi <= 0:
            raise ValueError('missing mask')
        opposite = [f for f in flips if 0 < (f & s) < f]
        y = (36 - 2*len(opposite))*xi - 2*sum(values[s ^ f] for f in opposite)
        if y*lo[1] < xi*lo[0]:
            lo = (y, xi)
            argmin = (s, xi, len(opposite), sum(values[s ^ f] for f in opposite), y)
        if y*hi[1] > xi*hi[0]:
            hi = (y, xi)
        rows += 1
    if argmin != (33550784, 4498174, 6, 168653381, -229350586):
        raise ValueError('minimizing row')
    if (rows, Fraction(*lo), Fraction(*hi)) != (2042975, Fraction(-114675293,2249087),
                                                Fraction(-74071882,1452751)):
        raise ValueError('row extrema')
    print('PASS:', rows, 'local row ratios between', Fraction(*lo), 'and', Fraction(*hi))
    print('Transferred lower bound only:', Fraction(*lo)/72)


if __name__ == '__main__':
    check(sys.argv[1])
