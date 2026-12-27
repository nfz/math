"""Exact tests of entropy observations. Python 3.9+ stdlib, no external files.

A zero-based schedule r[j] gives the number of prior outputs known for j.
Single tests are evaluated by direct trees of inclusive tails, not by using
the candidate central binomial formula. Both rows have entropy four bits.
"""
from collections import Counter
from fractions import Fraction as F
from itertools import product
from functools import lru_cache
from math import comb


def require(ok, message):
    if not ok:
        raise ArithmeticError(message)


def increments(cell_lengths):
    mass = Counter()
    for length in cell_lengths:
        mass[length-4] += F(1, 2**length)
    require(sum(mass.values()) == 1 and sum(x*p for x, p in mass.items()) == 0,
            "not a four-bit row")
    require(all((p*4).denominator == 1 for p in mass.values()), "not quarters")
    return tuple((x, int(4*p)) for x, p in sorted(mass.items()))


U = increments([4]*16)
R = increments([3]*2 + [4]*8 + [5]*8)
require(U == ((0, 4),) and R == ((-1, 1), (0, 2), (1, 1)), "cell counts")


def central(k):
    return F(comb(2*k, k), 4**k)


@lru_cache(None)
def suffix_profile(n):
    # Suffix mass by forward convolution, including the case n=0.
    hist = {0: 1}
    for _ in range(n):
        after = Counter()
        for x, mass in hist.items():
            for y, weight in R:
                after[x+y] += mass*weight
        hist = after
    return tuple(sum(mass for x, mass in hist.items() if x >= z)
                 for z in range(-n, n+1))


def cost(r, early, free, suffix=0):
    """Optimal excess by backward induction for U/R positions on the whole tree."""
    n = len(r)
    require(not set(early).intersection(free), "overlapping inputs")
    due = [tuple(j for j in free if r[j] == i) for i in range(n)]
    announced = [R if i in early else U for i in range(n)]
    base = suffix_profile(suffix)

    def visit(k):
        if k == n:
            return base
        best = None
        for new in product((U, R), repeat=len(due[k])):
            for j, row in zip(due[k], new):
                announced[j] = row
            children = [(x, weight, visit(k+1)) for x, weight in announced[k]]
            span = n-k+suffix
            now = [0]*(2*span+1)
            for x, weight, values in children:
                den = values[0]
                # At inclusive threshold z subtract the observed increment x.
                # The array at the next level starts at -(span-1).
                aligned = (den,)*(x+1) + values + (0,)*(1-x)
                for i, value in enumerate(aligned):
                    now[i] += weight*value
            best = now if best is None else [max(a,b) for a,b in zip(best,now)]
        return tuple(best)

    tail = visit(0)
    total = n+suffix
    require(tail[0] == 4**total and all(x >= y for x,y in zip(tail,tail[1:])),
            "tail integrity")
    return F(sum(tail[1:]), tail[0]) - total


def finite_tests(n):
    one = pair = interval = order = 0
    schedules = tuple(product(*(range(j+1) for j in range(n))))
    all_costs = {}
    max_residual = F()
    for r in schedules:
        single = []
        for j in range(n):
            value = cost(r, set(range(n))-{j}, (j,))
            unobserved = n-1-r[j]
            require(value == central(unobserved)/4, ("one", r, j, value))
            single.append(value)
            one += 1
            indicators = []
            for i in range(j):
                bit = cost(r, (i,), (j,))
                require(bit == F(1 + (r[j] > i), 8), ("bit", r, i, j, bit))
                indicators.append(bit > F(3,16))
                pair += 1
            require(sum(indicators) == r[j], "binary recovery")
        times = tuple(n-1-next(m for m in range(n) if central(m)/4 == val)
                      for val in single)
        require(times == r, "single price recovery")
        signed = []
        for u in range(n):
            for end in range(u+1, n):
                early = list(range(u, end))
                for v in range(end, n):
                    for w in range(v+1, n+1):
                        active = range(v,w)
                        value = cost(r, early, active, n)
                        signed.append(value)
                        linear = sum(central(n+sum(i >= r[j] for i in early))/4
                                     for j in active)
                        l = w-v
                        diff = abs(value-linear)
                        max_residual = max(max_residual, diff)
                        # For integer k>=1, 2 E[max_{i<=k} walk_i] bounds the
                        # sum of both optimal displacement tails. Reflection of
                        # the lazy walk gives an exact integer expression.
                        sum_tail = sum(4*F(sum(i*comb(2*k,k+i) for i in range(1,k+1)),
                                            4**k) - (1-central(k)) for k in range(l))
                        bound = central(n//2)*central(n-n//2)*sum_tail
                        require(diff <= bound, ("lattice residual",r,u,end,v,w,diff,bound))
                        if l == 1:
                            require(diff == 0, "one-term expansion should be exact")
                        interval += 1
        all_costs[r] = (single,signed)
    for r in schedules:
        for s in schedules:
            actual = all(x <= y for x,y in zip(r,s))
            diagnostic = all(x <= y for x,y in zip(all_costs[r][0],all_costs[s][0]))
            require(diagnostic == actual, "finite order equivalence")
            if actual:
                order += 1
                require(all(x <= y for x,y in zip(all_costs[r][1],all_costs[s][1])),
                        "masked monotonicity")
    print("n=%d single=%d binary=%d intervals=%d ordered=%d max residual=%s" %
          (n,one,pair,interval,order,max_residual))


def exact_example():
    r = (0,1,0,2,1)
    values = tuple(cost(r, set(range(len(r)))-{j}, (j,)) for j in range(len(r)))
    print("One-based times", *(t+1 for t in r), "excesses", *(str(x) for x in values))
    require(values == (F(35,512),F(5,64),F(35,512),F(3,32),F(5,64)), "reported example")


if __name__ == "__main__":
    exact_example()
    for n in (1,2,3,4,5):
        finite_tests(n)
    print("PASS finite entropy")
