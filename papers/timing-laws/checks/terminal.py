"""Finite tests of the terminal theorems, integer arithmetic only.

Position j (zero based) has decision date s[j], the number of outputs seen.
The two dynamic programs optimize all pending choices on full outcome trees.
The reconstruction uses a second, independent expansion of a fair random walk.
"""
from itertools import product, permutations
from math import comb, factorial
from collections import Counter
from functools import lru_cache


def require(ok, message):
    if not ok:
        raise ArithmeticError(message)


def schedules(n):
    return list(product(*(range(j+1) for j in range(n))))


def timing_data(s):
    n = len(s)
    return (tuple(s.count(i) for i in range(n)),
            tuple(tuple(s.count(h)*s[:h].count(i) for i in range(n))
                  for h in range(n)))


def profile(s):
    return tuple(sorted((x, sum(h > i for h in s)) for i, x in enumerate(s)))


def pm_count(n, y):
    return comb(n, (y+n)//2) if abs(y) <= n and not (y+n) % 2 else 0


@lru_cache(None)
def walks(n):
    paths = []
    for increments in product((-1, 1), repeat=n-1):
        x = [0]
        for z in increments:
            x.append(x[-1]+z)
        paths.append(x)
    return paths


def projected(s):
    """At c=k+1/2 record the doubled primary value and the H coefficients.

    Condition on the whole X path. The square of the greedy Y partial sum has
    conditional expectation equal to the number of active Y steps observed.
    All results have denominator 2**(n-1).
    """
    n = len(s)
    primary = [0]*n
    seconds = [[0]*(2*n+1) for k in range(n)]
    for x in walks(n):
        for k in range(n):
            chosen = 0
            bydate = []
            for h in s:
                bydate.append(chosen)
                if x[h] > k:
                    primary[k] += 2*(x[h]-k)-1
                    chosen += 1
            for h in s:
                seconds[k][n+x[h]] += bydate[h]
    return primary, seconds


def inverse(primary, seconds):
    """Triangular elimination of the Laurent coefficients in exp(z)."""
    n = len(primary)
    counts = [0]*n
    for i in range(n-1, 0, -1):
        base = 0
        for h in range(i+1, n):
            base += (counts[h] << (n-1-h))*sum(
                (2*(x-i)+1)*pm_count(h,x) for x in range(i,h+1))
        counts[i], rem = divmod(primary[i-1]-base, 1 << (n-1-i))
        require(rem == 0 and counts[i] >= 0, "date recovery")
    counts[0] = n-sum(counts)
    matrix = [[0]*n for _ in range(n)]
    for k in range(n-1, 0, -1):
        diff = [a-b for a,b in zip(seconds[k-1],seconds[k])]
        for i in range(n-1, k-1, -1):
            mass = pm_count(i,k)
            if not mass:
                continue
            for h in range(n-1, i-1, -1):
                if i == k:
                    value, rem = divmod(diff[n+h], 1 << (n-1-h))
                    require(value >= 0 and rem == 0, "pair recovery")
                    matrix[h][i] = value
                weight = (matrix[h][i]*mass) << (n-1-h)
                for t in range(-(h-i), h-i+1, 2):
                    diff[n+k+t] -= weight*pm_count(h-i,t)
        require(not any(diff), "Laurent residual")
    for h in range(n):
        matrix[h][0] = h*counts[h]-sum(matrix[h])
    return tuple(counts), tuple(tuple(row) for row in matrix)


def direct_cubic(s, k):
    """Maximize each polynomial independently on the full three-coordinate tree.

    Use exact scalarization with eta=1/(8*(2D+1)*n*n). The first extra
    output stores the doubled pure optimum for cross-checks.
    """
    n = len(s)
    u = 2*n+1
    D = (u+1)*n
    dates = [tuple(i for i,a in enumerate(s) if a == j) for j in range(n)]
    flag = [None]*n
    multiplier = 8*(2*D+1)*n*n
    strikes = tuple(range(-D-1, D+2))
    choices = tuple(product((0,1),repeat=2))
    outcomes = {action: tuple((dx,dy,dz,1 << (2-sum(action)))
                              for dx in (-1,1)
                              for dy in ((-1,1) if action[0] else (0,))
                              for dz in ((-1,1) if action[1] else (0,)))
                for action in choices}

    @lru_cache(None)
    def score(x, y, z):
        main = (2*x-2*k-1)*y*y
        return [main]+[(main*(multiplier//2)+(u*x+y-strike)*z*z)
                       for strike in strikes]

    def visit(pos,x,y,z):
        if pos == n:
            return score(x,y,z)
        best = None
        for assignment in product(choices,repeat=len(dates[pos])):
            for j,q in zip(dates[pos],assignment):
                flag[j] = q
            vals = [0]*(1+len(strikes))
            for dx,dy,dz,weight in outcomes[flag[pos]]:
                child = visit(pos+1,x+dx,y+dy,z+dz)
                vals = [a+weight*b for a,b in zip(vals,child)]
            if best is None:
                best = vals
            else:
                best = [a if a >= b else b for a,b in zip(vals,best)]
        return best

    primary,*table = visit(0,0,0,0)
    calls = [x-primary*(multiplier//2) for x in table]
    require(calls[-1] == calls[-2] == 0, "support")
    den = 8**n
    coeffs = [0]*(2*n+1)
    total = 0
    for index,d in enumerate(strikes[1:-1], 1):
        wt = calls[index-1]-2*calls[index]+calls[index+1]
        require(wt >= 0, "call convexity")
        x = (d+n)//u
        y = d-u*x
        require(-n <= x <= n and -n <= y <= n, "coding")
        coeffs[n+x] += y*y*wt
        total += wt
    require(total == n*den, "projection mass")
    factor = den//(1 << (n-1))
    require(all(v % factor == 0 for v in [primary]+coeffs), "denominator")
    return primary//factor, [v//factor for v in coeffs]


def admissible(source,target):
    return any(all(perm[i] < target[perm[j]] for j,h in enumerate(source)
                   for i in range(h)) for perm in permutations(range(len(source))))


def direct_parity(n, target, sources):
    """For each source, independent maximal count of successful sign histories.

    A label repeated across positions always fails the terminal event. For
    n<=3 the search still tries repeated tags. For n=4 such branches are pruned.
    No admissibility or parity prediction bound is used in the recursion.
    """
    dates = [tuple(i for i,a in enumerate(target) if a == j) for j in range(n)]
    tag = [None]*n
    signs = [None]*n
    options = tuple(product(range(n),(-1,1)))
    zero = [0]*len(sources)

    def visit(pos, used):
        if pos == n:
            if len(used) < n:
                return zero
            out = [0]*n
            wanted = [0]*n
            for (j,h),x in zip(tag,signs):
                out[j] = x
                wanted[j] = h
            prod = [1]
            for x in out:
                prod.append(prod[-1]*x)
            return [int(all(wanted[i] == prod[t] for i,t in enumerate(s)))
                    for s in sources]
        best = zero
        for items in product(options,repeat=len(dates[pos])):
            labels = used.union(j for j,h in items)
            if n >= 4 and len(labels) != len(used)+len(items):
                continue
            for q,t in zip(dates[pos],items):
                tag[q] = t
            signs[pos] = -1
            minus = visit(pos+1,labels)
            signs[pos] = 1
            plus = visit(pos+1,labels)
            best = [a if a >= b+c else b+c for a,b,c in zip(best,minus,plus)]
        return best

    return visit(0,set())


def test(n):
    ss = schedules(n)
    require(len(ss) == factorial(n), "number of schedules")
    distinct = {}
    titles = {}
    for s in ss:
        primary,seconds = projected(s)
        if n <= 3:
            for k in range(n):
                require(direct_cubic(s,k) == (primary[k],seconds[k]),
                        ("direct optimum",s,k))
        data = inverse(primary,seconds)
        require(data == timing_data(s), ("triangular recovery",s))
        freq = profile(s)
        require(distinct.setdefault(data,freq) == freq, "data -> profile")
        require(titles.setdefault(freq,data) == data, "profile -> data")
    print("n=%d recovered=%d terminal classes=%d complete cubic trees=%d" %
          (n, len(ss), len(distinct), (n*len(ss) if n <= 3 else 0)))
    if n > 4:
        return
    histogram = Counter()
    tests = {}
    for target in ss:
        values = direct_parity(n,target,ss)
        for source,pass_count in zip(ss,values):
            yes = admissible(source,target)
            require(pass_count == 2**n if yes else pass_count <= 2**(n-1),
                    ("parity gap",source,target,pass_count))
            if source == (0,1,2,3) and target == (0,0,1,2):
                require(pass_count == 8,"parity example")
            tests[source,target] = yes
            histogram[pass_count] += 1
    for source in ss:
        for target in ss:
            require((tests[source,target] and tests[target,source]) ==
                    (timing_data(source) == timing_data(target)), "equivalence")
    print("  parity permutation pairs=%d denominator=%d count histogram=%s" %
          (len(tests),2**n,sorted(histogram.items())))


if __name__ == "__main__":
    for size in range(1,7):
        test(size)
    print("PASS terminal classification and parity gap")
