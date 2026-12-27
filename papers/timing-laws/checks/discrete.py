"""Finite P38 checks. Uses only the standard library. All comparisons are exact."""
from fractions import Fraction as F
from itertools import product
from functools import lru_cache
from math import comb, factorial


def require(value, explanation):
    if not value:
        raise ArithmeticError(explanation)


def blocks(n):
    # Half-open integer time intervals. At position j (zero based), r[j]
    # is the number of observations available when choosing for j.
    return [(u, end, v, w) for u in range(n) for end in range(u+1, n)
            for v in range(end, n) for w in range(v+1, n+1)]


def payoff_table(n,tests):
    table = {}
    for path in product((-1,0,1),repeat=n):
        totals = [0]
        for x in path:
            totals.append(totals[-1]+x)
        table[path] = [(totals[end]-totals[u])*(totals[w]-totals[v])**2
                       for u,end,v,w in tests]
    return table


def direct_tree(r, leaves):
    """Backward induction on the full tree, with every pending action explicit.

    Return 2**n times the optimal mixed moment for every test. The maximizing
    announcement is recomputed for each coordinate. There is no dependence on
    the theoretical moment formula or on a sum-only state reduction.
    """
    n = len(r)
    due = [tuple(j for j, t in enumerate(r) if t == k) for k in range(n)]
    choice = [None]*n

    seen = set()

    def visit(path):
        k = len(path)
        if k == n:
            seen.add(path)
            return leaves[path]
        best = None
        for assign in product((0, 1), repeat=len(due[k])):
            for j, flag in zip(due[k], assign):
                choice[j] = flag
            if choice[k]:
                low = visit(path+(-1,))
                high = visit(path+(1,))
                value = [x+y for x, y in zip(low, high)]
            else:
                value = [2*x for x in visit(path+(0,))]
            if best is None:
                best = value
            else:
                best = [x if x>y else y for x, y in zip(best, value)]
        return best

    result = visit(())
    require(len(seen)==len(leaves)==3**n, "missing outcome history")
    return tuple(F(x, 2**n) for x in result)


@lru_cache(None)
def walk_plus(k):
    return F(sum(max(2*i-k, 0)*comb(k, i) for i in range(k+1)), 2**k)


def score_formula(r, u, end, v, w):
    return sum((walk_plus(max(0, min(end, r[j])-u)) for j in range(v, w)), F())


def run_tree(n):
    schedules = list(product(*(range(j+1) for j in range(n))))
    require(len(schedules) == factorial(n), "incomplete schedule set")
    tests = blocks(n)
    leaves = payoff_table(n,tests)
    signatures = {}
    for r in schedules:
        actual = direct_tree(r, leaves)
        predicted = tuple(score_formula(r, *a) for a in tests)
        require(actual == predicted, (r, actual, predicted))
        values = dict(zip(tests, actual))
        reconstructed = tuple(sum(2*values[i, i+1, j, j+1] for i in range(j))
                              for j in range(n))
        require(reconstructed == r, ("wrong schedule", r, reconstructed))
        signatures[r] = tuple(int(2*values[i, i+1, j, j+1]) for j in range(n)
                              for i in range(j))
    require(len(set(signatures.values())) == len(schedules), "signatures collided")
    pairs = 0
    for r, sig in signatures.items():
        for s, other in signatures.items():
            ordered = all(x <= y for x, y in zip(r, s))
            require(ordered == all(x <= y for x, y in zip(sig, other)), "order")
            pairs += int(ordered)
    expected_pairs = factorial(n)*factorial(n+1)//(2**n)
    require(pairs == expected_pairs, "wrong count of ordered pairs")
    print("n=%d schedules=%d mixed objectives=%d recoveries=%d pairs=%d ordered=%d" %
          (n, len(schedules), len(schedules)*len(tests), len(signatures),
           len(schedules)**2, pairs))


def four_quarters(k, order):
    """Exact maximization over action counts per simultaneously decided block.

    Each quarter consists of k positions. A chooses the second at time zero,
    B chooses the third there. In both cases the other quarter is announced
    after quarter one, and the last after quarter two.
    """
    # For a block of k positions with q random walk steps and k-q zeros
    # we count every trajectory in a common denominator 2**k.
    choices = [tuple((2*i-q, comb(q, i) << (k-q)) for i in range(q+1))
               for q in range(k+1)]
    n = 4*k
    thresholds = tuple(range(1-n, n+1))

    @lru_cache(None)
    def law(q):
        return tuple((2*i-q, comb(q, i) << (2*k-q)) for i in range(q+1))

    @lru_cache(None)
    def last(x, pending):
        # The final two quarters are observed only after the final decision.
        values = []
        for q in range(k+1):
            tail = [0]*(2*n)
            cube = 0
            for y, mass in law(pending+q):
                cube += mass*(x+y)**3
                if x+y > -n:  # -n lies below every threshold in this array
                    tail[x+y+n-1] += mass
            for t in range(2*n-2, -1, -1):
                tail[t] += tail[t+1]
            values.append([cube] + tail)
        return [max(a) for a in zip(*values)]

    def weighted(outcomes, fn):
        columns = [(mass, fn(x)) for x, mass in outcomes]
        return [sum(mass*row[i] for mass, row in columns) for i in range(1+len(thresholds))]

    @lru_cache(None)
    def second(x, previous):
        values = []
        for option in range(k+1):
            early, late = (previous, option) if order == "A" else (option, previous)
            values.append(weighted(choices[early], lambda y: last(x+y, late)))
        return [max(a) for a in zip(*values)]

    candidates = [weighted(choices[q], lambda x: second(x, fixed))
                  for q in range(k+1) for fixed in range(k+1)]
    cube, *tail = [max(a) for a in zip(*candidates)]
    den = 2**n
    require(all(den >= a >= b >= 0 for a, b in zip(tail, tail[1:])), "bad envelope")
    for fn in (last, second, law):
        fn.cache_clear()
    return F(cube, den), F(sum(tail), den)-n


def run_quarters():
    for k in (1, 2, 4, 8):
        a, ea = four_quarters(k, "A")
        b, eb = four_quarters(k, "B")
        limit = 3*k*(walk_plus(k)+walk_plus(2*k))
        require(a == limit and b <= limit, "third moment upper bound")
        print("quarters=%d n=%d cube(A,B)=(%s,%s) entropy(A,B)=(%s,%s)" %
              (k, 4*k, a, b, ea, eb))


if __name__ == "__main__":
    run_tree(4)
    run_tree(5)
    run_tree(6)
    run_quarters()
    print("PASS finite mixed moments and four blocks")
