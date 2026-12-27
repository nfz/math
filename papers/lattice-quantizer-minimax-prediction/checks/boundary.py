"""P04. Finite checks for the integrable rank identity and its L1 hypothesis."""

from fractions import Fraction as F
from itertools import product


def require(condition, message):
    if not condition:
        raise ArithmeticError(message)


def rank_test(values, expect_equality):
    # B is continuously uniform. T is constant on intervals of unequal lengths.
    cuts = (-1, F(-3, 4), F(-1, 4), F(1, 2), 1)
    cells = [(F(b - a, 2), F(a + b, 2), t)
             for a, b, t in zip(cuts, cuts[1:], values)]
    lhs = sum(p * midpoint * t for p, midpoint, t in cells)
    signed = absolute = F(0)
    for (p, x, t), (q, y, u) in product(cells, repeat=2):
        # Within a common interval T-T' is zero. Else midpoints give the sign.
        signed += p * q * (t - u) * ((x > y) - (x < y))
        absolute += p * q * abs(t - u)
    require(2 * lhs == signed, "rank identity failed")
    require(signed <= absolute and (signed == absolute) == expect_equality,
            "unexpected equality case for the absolute difference bound")


def reciprocal_test():
    # T=1/B off zero gives BT=1 a.s. For 0<h<=1/4 use B in (h/2,h].
    # B' in [-1,-1/2] gives a positive sign and T'<=-1.
    # B' in [1/2,1] gives a negative sign and T'<=2.
    # Bounds are for the signed integrand before the outer factor 1/2.
    for j in range(2, 14):
        h = F(1, 2**j)
        mass = (h - h / 2) / 2
        rectangle = mass * F(1, 4)
        require(mass / h == F(1, 4), "lost the L1 lower bound")
        require(rectangle * (1 / h + 1) >= F(1, 16), "positive part too small")
        require(rectangle * (1 / h - 2) >= F(1, 32), "negative part too small")
    # The same bounds apply for every j>=2 since 1-2h>=1/2.
    # Summing disjoint strips then gives two divergent parts.


if __name__ == "__main__":
    rank_test((-2, -2, 1, 5), True)
    rank_test((-2, 5, 1, -2), False)
    reciprocal_test()
    print("P04 OK | two step laws and 12 reciprocal strips")
