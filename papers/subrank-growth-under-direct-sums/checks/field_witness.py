"""Expand the change of field witness. Independent of the binary searches."""
from collections import defaultdict
from fractions import Fraction
from itertools import product
import json


def require(ok, why):
    if not ok:
        raise ValueError(why)


class Field:
    def __init__(self, q):
        self.q = q
        self.modulus = {4: 0b111, 8: 0b1011, 16: 0b10011}.get(q)

    def plus(self, a, b):
        if self.modulus:
            return a ^ b
        return (a+b) % self.q if self.q else a+b

    def neg(self, a):
        if self.modulus:
            return a
        return (-a) % self.q if self.q else -a

    def times(self, a, b):
        if not self.modulus:
            return (a*b) % self.q if self.q else a*b
        c = 0
        while b:
            if b & 1:
                c ^= a
            a <<= 1
            if a >= self.q:
                a ^= self.modulus
            b >>= 1
        return c

    def inv(self, a):
        if not self.q:
            return Fraction(1, a)
        return next(x for x in range(1, self.q) if self.times(x, a) == 1)


TERMS = [tuple(int(k)-1 for k in word)
         for word in "111 222 333 444 555 423 153 123 124 125".split()]


def witness(field, t, mutate=False):
    u = field.plus(1, t)
    s = field.inv(u)
    v = field.inv(t)
    A = [(0, 0, 0, 1), (1, 0, 0, 0), (0, 1, 0, 0), (0, 0, 0, t), (0, 0, 1, s)]
    B = [(field.neg(u), 0, field.neg(1), 0), (1, 0, 0, 0), (0, 1, 0, 0),
         (field.neg(v), 0, 0, v), (0, 0, 1, 0)]
    C = [(0, 1, 0 if mutate else s, 0), (1, 0, 0, 0), (0, 1, 0, 0),
         (0, 0, 0, 1), (0, 0, 1, 0)]
    out = defaultdict(int)
    for i, j, k in TERMS:
        for x, y, z in product(range(4), repeat=3):
            m = field.times(field.times(A[i][x], B[j][y]), C[k][z])
            out[x, y, z] = field.plus(out[x, y, z], m)
    return all(c == int(i == j == k) for (i, j, k), c in out.items())


def main():
    results = {}
    for q in (2, 3, 4, 5, 7, 8, 11, 13, 16, 17, 19, 0):
        field = Field(q)
        candidates = range(q) if q else [Fraction(-2), Fraction(1), Fraction(2, 3)]
        eligible = [t for t in candidates if t and field.plus(1, t)]
        for t in eligible:
            require(witness(field, t), ("not D4", q, t))
            require(not witness(field, t, True), ("mutation survived", q, t))
        require(not q or len(eligible) == q-2, "wrong number of parameters")
        results["F"+str(q) if q else "Q"] = len(eligible)
    print(json.dumps({"expanded_D4_and_rejected_mutations": results,
                      "total": sum(results.values())}, indent=2))


if __name__ == "__main__":
    main()
