"""Legacy Hermite construction in three factors.

The current construction in wdelay.tex is tested by shift.py.
"""
from itertools import combinations, product
from collections import defaultdict
import json


def require(ok, reason):
    if not ok:
        raise ValueError(reason)


def rank(rows):
    basis = {}
    for v in rows:
        while v:
            p = v.bit_length()
            if p in basis:
                v ^= basis[p]
            else:
                basis[p] = v
                break
    return len(basis)


class Field:
    def __init__(self, e):
        self.e = e
        self.q = 1 << e
        self.mod = {1: 0b11, 2: 0b111, 3: 0b1011}[e]
        self.mat = [self.matrix(x) for x in range(self.q)]
        require(all(rank(z) == e for z in self.mat[1:]), "zero divisor")

    def mul(self, a, b):
        c = 0
        while b:
            if b & 1:
                c ^= a
            b >>= 1
            a <<= 1
            if a >= self.q:
                a ^= self.mod
        return c

    def matrix(self, x):
        cols = [self.mul(x, 1 << i) for i in range(self.e)]
        return [sum(((v >> j) & 1) << i for i, v in enumerate(cols)) for j in range(self.e)]

    def W(self, x, y):
        e = self.e
        return [(self.mat[x][i] << e) ^ self.mat[y][i] ^
                ((x & (1 << i)) if e > 1 else 0) for i in range(e)] + self.mat[x]

    def check(self):
        for x, y in product(range(self.q), repeat=2):
            M = self.W(x, y)
            require(rank(M) == self.e * (2 if x else int(y != 0)), "contraction rank")
            if not x and y:
                require(not any(M[self.e:]), "row support")
                require(max(M) < self.q, "column support")
        if self.e > 1:
            for i in range(self.e):
                rows = [x % self.q for x in self.W(1 << i, 0)[:self.e]]
                require(rows == [(1 << i) if j == i else 0 for j in range(self.e)],
                        "diagonal witness")
        else:
            require(self.W(1, 0)[0] == 2, "scalar projection")
        return self.q**2

    def value_derivative(self, coeffs, z):
        value, derivative = 0, 0
        for coef in reversed(coeffs):
            derivative = self.mul(derivative, z) ^ value
            value = self.mul(value, z) ^ coef
        return value, derivative


def subspaces(d):
    # Every reduced row echelon matrix, with pivots increasing from the left.
    for t in range(1, d+1):
        for pivots in combinations(range(d), t):
            free = [(i, j) for i, p in enumerate(pivots)
                    for j in range(p+1, d) if j not in pivots]
            for choice in range(1 << len(free)):
                rows = [1 << j for j in pivots]
                for r, (i, j) in enumerate(free):
                    if choice >> r & 1:
                        rows[i] |= 1 << j
                yield rows


def hermite(e, k, h, shared=False):
    field = Field(e)
    require(k <= field.q and h <= e, "small example ranges")
    a = k*e+h
    def pairs(mask):
        if shared:
            return [(mask & 1, (mask >> 2) & 1),
                    ((mask >> 1) & 1, (mask >> 2) & 1)]
        coeffs = [(mask >> (i*e)) & (field.q-1) for i in range(k+1)]
        return [field.value_derivative(coeffs, z) for z in range(k)]

    # Use every possible first vector in the tested compression, not random points.
    images = [pairs(x) for x in range(1 << a)]
    require(len(set(map(tuple, images))) == 1 << a, "noninjective Hermite map")
    require(sum(not any(x for x, y in image) for image in images) == 1 << h,
            "evaluation kernel")
    eqs = [[[sum(((images[1 << p][i][z] >> b) & 1) << p for p in range(a))
             for b in range(e)] for z in range(2)] for i in range(k)]
    flags = 0
    for pattern in product(range(3), repeat=k):
        selected = [equation for i, w in enumerate(pattern)
                    for slot in eqs[i][:w] for equation in slot]
        dim = a-rank(selected)
        if dim:
            require(dim <= a-e*sum(pattern), ("root count", k, pattern, dim))
        flags += 1

    covered = 0
    # Each block's generic rank is the maximum attained on a basis vector.
    # For this pencil each nonzero field value is an invertible multiplier.
    if a <= 7:
        actual = [[rank(field.W(x, y)) for x, y in line] for line in images]
        for L in subspaces(a):
            generic = sum(max(actual[v][i] for v in L) for i in range(k))
            require(generic >= k*e-h+len(L), ("subspace", e, k, h, L))
            covered += 1
    costs = 0
    for n in range(1, 60):
        lower = min(max((a-e)*n-h*v, (a-2*e)*n+(k*e-h)*v) for v in range(n+1))
        require(lower == (a-e)*n-h*(n//k), "net cost envelopes")
        costs += 1
    return {"e": e, "k": k, "h": h, "shared_binary_example": shared,
            "possible_first_inputs": 1 << a, "flags": flags,
            "all_nonzero_subspaces_if_small": covered, "profiles": costs}


def witness(n):
    # A sign-independent, integral verification on pure rectangles. X is the
    # D_N + phi T partner, T has two W blocks with shared y coordinate.
    R = 443
    width = (3, 4, 4)
    N = R*sum(width)
    starts = (0, 3*R, 7*R)
    blocks = n//2
    pivots = {b*N+i*R for b in range(blocks, n) for i in range(3)}
    keep = {key: i for i, key in enumerate(j for j in range(n*N) if j not in pivots)}

    def embed(b, i, j):
        origin = b*N+starts[i]+j*R
        image = defaultdict(int)
        for z in range(origin, origin+R):
            if z not in pivots:
                image[keep[z]] += 1
            elif i == 0:
                for a in range(z+1, z+R):
                    image[keep[a]] -= 1
        return tuple(sorted((key, v) for key, v in image.items() if v))

    for z in range(n*N):
        if z not in pivots:
            require(keep[z] < n*N-len(pivots), "bad diagonal index")
        else:
            require(z % N in (0, R, 2*R), "bad repeated pivot")
    terms = [(0, 0, 0), (1, 0, 1), (1, 1, 0),
             (0, 2, 2), (2, 2, 3), (2, 3, 2)]
    rectangles = defaultdict(int)
    for b in range(n):
        for term in terms:
            box = tuple(embed(b, i, j) for i, j in enumerate(term))
            if all(box):
                rectangles[box] += 1
    for i in range(2*blocks):
        # The image of the source head goes to the common coordinate 0.
        source = [(0, 0, 0), (1, 0, 1), (1, 1, 0)]
        block, pos = divmod(i, 2)
        for t in source:
            mapped = ((pos+1)*t[0], 2*pos+t[1], 2*pos+t[2])
            box = tuple(embed(block, z, j) for z, j in enumerate(mapped))
            rectangles[box] -= 1
    require(not any(rectangles.values()), "residual term")
    # Each remaining W maps to D1 by keeping its head and the two top coordinates.
    outcome = len(keep)+(n-2*blocks)
    require(outcome == n*(N-2)+n//2, "three-factor lower bound")
    return {"n": n, "N": N, "R": R, "diagonal_length": outcome,
            "cancelled_rectangles": len(rectangles), "erased_first_coordinates": len(pivots)}


def main():
    tests = [hermite(1, 2, 1, True), hermite(1, 2, 1)]
    for e, k, h in ((2, 2, 1), (2, 2, 2), (2, 3, 1), (2, 4, 1),
                    (2, 4, 2), (3, 2, 1), (3, 3, 2), (3, 4, 3)):
        tests.append(hermite(e, k, h))
    print(json.dumps({"contraction_matrices": sum(Field(e).check() for e in (1, 2, 3)),
                      "nonzero_subspaces": sum(t["all_nonzero_subspaces_if_small"]
                                                for t in tests),
                      "vanishing_flags": sum(t["flags"] for t in tests), "tests": tests,
                      "integer_maps": [witness(1), witness(2)]}, indent=2))


if __name__ == "__main__":
    main()
