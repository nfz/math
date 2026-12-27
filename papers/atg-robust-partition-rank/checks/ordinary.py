"""Exact examples for P03 section 2, the small cap and the rounded branch bound.

Sparse tensors use zero-based labels. All arithmetic is integral or rational.
These checks run independently of the paper and of the earlier test suites.
"""
from fractions import Fraction as F
from itertools import combinations, product
from math import ceil


def check(ok, why):
    if not ok:
        raise ValueError(why)


def add(*terms):
    out = {}
    for tensor in terms:
        for i, x in tensor.items():
            out[i] = out.get(i, 0) + x
    return {i: x for i, x in out.items() if x}


def scale(tensor, c):
    return {i: c*x for i, x in tensor.items() if c*x}


def sub(a, b):
    return add(a, scale(b, -1))


def norm2(tensor):
    return sum(x*x for x in tensor.values())


def diagonal(weights, arity=4):
    return {(i,)*arity: x for i, x in enumerate(weights) if x}


def split(index, left):
    return tuple(index[j] for j in left), tuple(x for j, x in enumerate(index) if j not in left)


def factors(tensor, left):
    # One nonzero pivot suffices to test every row against the pivot row.
    matrix = {split(i, left): x for i, x in tensor.items()}
    if not matrix:
        return True
    (u, v), pivot = next(iter(matrix.items()))
    rows, cols = zip(*matrix)
    return all(matrix.get((a, b), 0)*pivot ==
               matrix.get((a, v), 0)*matrix.get((u, b), 0)
               for a in set(rows) for b in set(cols))


def project(tensor):
    # Q = qq*/5 for q=(1,2,0,0,0) on the first site.
    return add(*({(j,)+i[1:]: F((1+i[0])*(1+j), 5)*x for j in range(2)}
                 for i, x in tensor.items() if i[0] < 2))


def contract(tensor, signs):
    return add(*({i[1:]: signs[i[0]]*x} for i, x in tensor.items()))


def contraction_cases():
    weights = (1, -1, 1, -1, 1)
    target = diagonal(weights)
    singles = [{(j, i, i, i): F(j+1, 5) for j in range(2)} for i in range(2)]
    crossed = [{(i, i, j, j): F(1, 4) for i, j in product((0, 2), repeat=2)},
               {(i, j, i, j): F(-1, 3) for i, j in product((1, 3), repeat=2)}]
    check(all(factors(a, (0,)) and project(a) == a for a in singles), "singleton")
    check(all(factors(a, (0, j)) for j, a in enumerate(crossed, 1)), "crossing")
    seen_cross_term = False
    for h, n in ((0, 2), (1, 2), (2, 2), (2, 0)):
        z = add(*singles[:h], *crossed[:n])
        loss = sub(target, z)
        qd = project(target) if h else {}
        ql = project(loss) if h else {}
        pz = sub(z, project(z)) if h else z
        pl = sub(loss, ql)
        k = int(h > 0)
        check(sub(target, pz) == add(qd, pl), "only project the approximation")
        check(norm2(qd) == k and norm2(sub(target, pz)) == k + norm2(loss) - norm2(ql),
              "orthogonal loss identity")
        check(norm2(loss) >= 5 - (h+n) + (h-k) + norm2(ql), "slack for repeated factors")
        total = 0
        for signs in product((-1, 1), repeat=5):
            ct, cz = contract(target, signs), contract(pz, signs)
            check(ct == diagonal([x*y for x, y in zip(signs, weights)], 3), "target")
            pieces = [contract(sub(a, project(a)) if h else a, signs) for a in crossed[:n]]
            check(cz == add(*pieces), "removed terms")
            check(all(factors(a, (j,)) for j, a in enumerate(pieces)), "induced cuts")
            err = norm2(sub(ct, cz))
            check(err >= 5 - n, "lower order tail")
            total += err
            if err != norm2(contract(qd, signs)) + norm2(contract(pl, signs)):
                seen_cross_term = True
        check(F(total, 32) == norm2(sub(target, pz)), "whole-error second moment")
    check(seen_cross_term, "individual contractions can destroy orthogonality")
    print("PASS projection | 4 decompositions x 32 signs | h=0, h=r, duplicate singletons, crossing cuts")


def gap_and_tie():
    # Example 2.4. Store real and imaginary parts separately.
    target = (diagonal((5, 0, -2)), diagonal((0, 3, 0)))
    head = (diagonal((5,)), target[1])
    moved = (diagonal((5, 0, -3)), {})

    def distance(a, b):
        return sum(norm2(sub(x, y)) for x, y in zip(a, b))

    optimum, error, deviation = distance(target, head), distance(target, moved), distance(head, moved)
    check((optimum, error, deviation) == (4, 10, 18), "complex example")
    check(error - optimum == (1-F(2, 3))*deviation, "sharp stability")
    tied = diagonal((1, 1))
    mixed = {(i, i, j, j): F(1, 2) for i, j in product(range(2), repeat=2)}
    check(factors(mixed, (0, 1)), "rank-one tie")
    for z in (mixed, diagonal((1,)), diagonal((0, 1))):
        check(norm2(sub(tied, z)) == 1, "nonunique tie")
    print("PASS gap | w=(5,3i,-2), r=2 | errors squared 4 and 10, distance squared 18")
    print("PASS positive tie | three distinct rank-one optima for two unit weights")


def tie_identity(z, site):
    weights = (6, 5, 5, 1, 0)
    loss = sub(diagonal(weights), z)
    heavy = sum(x*x for i, x in loss.items() if i[site] == 0)
    light = sum((1-F(weights[i[site]]**2, 25))*x*x for i, x in z.items() if i[site] >= 3)
    lhs = (1-F(25, 36))*heavy + light
    multipliers = (F(5, 6), 1, 1, F(1, 5), 0)
    zp = {i: x*multipliers[i[site]] for i, x in z.items()}
    new_excess = norm2(sub(diagonal((5,)*5), zp)) - 3*25
    check(norm2(loss)-26 == lhs + new_excess and new_excess >= 0, "slice identity")
    return lhs


def prescribed_cut():
    # A crossed two-term input. The table of off-diagonal entries is not optimal.
    z = (6, F(9, 5), F(16, 5), 0, 0)
    p = (1, F(9, 25), F(16, 25), 0, 0)
    check(tuple(min(1, F(x, 5)) for x in z) == p and sum(p) == 2, "threshold")
    bound = sum(F(x*x, y) for x, y in zip(z, p) if y)
    heavy = diagonal((6,))
    block = {(i, j, i, j): z[j] for i, j in product((1, 2), repeat=2)}
    original = add(heavy, block)
    check(factors(heavy, (0, 1)) and factors(block, (0, 2)), "input cuts")
    check(norm2(original) == F(1574, 25) > bound == 61, "fixed-diagonal minimum")
    vector = {1: F(3, 5), 2: F(4, 5)}
    target = diagonal((6, 5, 5, 1, 0))
    tested = 0
    for n in range(3):
        for more in combinations((1, 2, 3), n):
            cut = (0,) + more
            piece = {tuple(i if h in cut else j for h in range(4)): 5*vector[i]*vector[j]
                     for i, j in product(vector, repeat=2)}
            y = add(heavy, piece)
            check(factors(heavy, cut) and factors(piece, cut), "prescribed cut")
            check(tuple(y.get((i,)*4, 0) for i in range(5)) == z, "diagonal")
            check(max(map(abs, y.values())) == max(map(abs, z)), "entry cap")
            check(norm2(y) == bound and norm2(sub(target, y)) == 26, "tie optimum")
            for site in range(4):
                check(tie_identity(y, site) == 0, "optimal slices")
            tested += 1
    # Two rank-one terms, both heavy and light contributions, including a zero weight.
    other = add(diagonal((4,)), {(i, j, j, j): 1 for i, j in product((3, 4), repeat=2)})
    check(all(tie_identity(other, site) > 0 for site in range(4)), "nonoptimal slices")
    print(f"PASS fixed diagonal | {tested} cuts | norm squared {norm2(original)} -> {bound} | tied tail 26")


def arithmetic_boundary():
    for m in (2, 3, 4, 8, 17):
        z = {(0, 0): 1, (0, 1): F(1, m), (1, 0): m, (1, 1): 1}
        g, loss = {(1, 0): -m}, {(0, 1): F(-1, m)}
        check(add(z, g, loss) == diagonal((1, 1), 2) and factors(z, (0,)), "modular example")
        check(all(F(x*m).denominator == 1 for x in z.values()), "grid")
        check(1 < 2-norm2(loss) and norm2(sub(diagonal((1, 1), 2), z)) >= 1, "full residual")
        check(F(-m, 1+m*m).denominator > 1, "projection fails integrality")
    print("PASS modular counterexample | M=A in {2,3,4,8,17} | residual alone fails")

    # The integer factors x,y of 2 obey |x|, |y| <= 2.
    pairs = [(x, y) for x, y in product(range(-2, 3), repeat=2) if x*y == 2]
    grid_energy = min(x*x+y*y for x, y in pairs)
    check(grid_energy == 5 > 2*abs(2), "integer grid raises the off-diagonal energy")
    print("PASS fixed-diagonal grid | diagonal (1,2), rank 1 | off-diagonal energy 4 vs 5")

    count = 0
    for m in (2, 3, 4):
        # Denominator 2 and entry cap M/2. Minimize L over multiples entry by entry.
        best = [None]*3
        for a, b, c, d in product(range(-m, m+1), repeat=4):
            r = 2 if a*d != b*c else int(any((a, b, c, d)))
            sq = sum(min(x % (2*m), (-x) % (2*m))**2 for x in (2-a, b, c, 2-d))
            best[r] = sq if best[r] is None else min(best[r], sq)
            count += 1
        for e2 in (0, F(1, 4), F(1, 2), F(3, 4), F(8, 9)):
            rank = min(r for r, sq in enumerate(best) if sq <= 8*e2)
            check(rank == ceil(2*(1-e2)), "small cap")
    # A single four-terminal hyperedge on each of three branches, d=8, e^2=1/8.
    blocks = ((0, 1, 2), (3, 4), (5, 6))
    output = add(*({(i,)*4: 1 for i in block} for block in blocks))
    needed = 8 - norm2(sub(diagonal((1,)*8), output))
    check(needed == 7 and max(map(len, blocks)) == ceil(F(needed, 3)) == 3, "rounding")
    print(f"PASS small cap | {count} matrices, 15 tolerance cases | branch dimensions 3,2,2")


if __name__ == "__main__":
    contraction_cases()
    gap_and_tie()
    prescribed_cut()
    arithmetic_boundary()
