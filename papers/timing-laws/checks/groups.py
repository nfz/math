"""Independent checks for the finite-date matching rule.

Use n equal output intervals with a decision after s[j] observations on
interval j (zero based). Each position has unit weight before normalization.
The subset algorithm treats each output as a group, including harmless splits
of larger groups. Small cases are compared with unit-by-unit supply allocation.
"""
from functools import lru_cache
from itertools import product,permutations,combinations_with_replacement
from math import factorial, isqrt, lcm, sqrt
from collections import Counter

SCALE = 10**18


def require(condition,message):
    if not condition:
        raise ArithmeticError(message)


def sizes(mask):
    return bin(mask).count("1")


@lru_cache(None)
def subset_value(eligible):
    n = len(eligible)
    full = (1 << n)-1
    neighbors = [0]*(full+1)
    for subset in range(1, full+1):
        low = subset & -subset
        neighbors[subset] = neighbors[subset-low] | eligible[low.bit_length()-1]
    old = supply = full
    score = 0
    previous = (0,1)
    parts = []
    while old:
        f=old
        choice = old
        num,den = n+1,1
        while f:
            use = neighbors[f] & supply
            a,b = sizes(use),sizes(f)
            if a*den < num*b:
                choice,num,den = f,a,b
            f = (f-1)&old
        require(num*previous[1]>=den*previous[0],"out of order ratios")
        previous=num,den
        old ^= choice
        supply &= ~neighbors[choice]
        score += isqrt(num*den*SCALE*SCALE)
        parts.append((den,num))
    if n<=3:
        # The denominator divides lcm(1,..,n) for equal unit masses.
        # Enumerate the feasible split totals independently at that resolution.
        unit = lcm(*range(1,n+1))
        states = {tuple([0]*n)}
        for j in range(n):
            to = [i for i,mask in enumerate(eligible) if (mask>>j)&1]
            if not to:
                continue
            for _ in range(unit):
                new=set()
                for x in states:
                    for i in to:
                        new.add(x[:i]+(x[i]+1,)+x[i+1:])
                states=new
        best = max(sum(isqrt(v*SCALE*SCALE//unit) for v in x) for x in states)
        require(abs(best-score)<n,("flow dynamic program",eligible,score,best))
    return score,tuple(parts)


def affinity(old,new):
    n = len(old)
    scores = []
    for cuts in combinations_with_replacement(range(n+1),n-1):
        u = (0,)+cuts+(n,)
        eligible = tuple(sum((1 << t) for t in range(u[j+1]) if new[t]>=u[k])
                         for j,k in enumerate(old))
        scores.append(subset_value(eligible))
    return max(scores)


def verify(n):
    all_dates = tuple(product(*(range(j+1) for j in range(n))))
    require(len(all_dates)==factorial(n), "wrong schedule list")
    perms = tuple(permutations(range(n)))
    # Compute relative order and the largest compatible submatching directly.
    # A submatching can remove either endpoint of a violated observation.
    good = [tuple(i for i in range(n) if mask&(1<<i))
            for mask in sorted(range(1<<n),key=sizes,reverse=True)]
    scores = {}
    counts = Counter()
    for s,t in product(all_dates,repeat=2):
        objective,parts = affinity(s,t)
        size = max(len(next(A for A in good if
                    all(i>=s[j] or p[i]<t[p[j]] for i in A for j in A)))
                   for p in perms)
        value = objective/(n*SCALE)
        # For unit supplies a maximum fractional subset matching can
        # be taken integral, by the bipartite matching constraints.
        chi = 1-size/n
        require(chi <= sqrt(max(0,1-value*value))+1e-12,"lower distance")
        require(value+1e-12 >= 1-chi, "upper distance")
        require((objective == n*SCALE) == (size == n),"inclusion test")
        if not any(t):
            peak = max(sum(d<=p<=j for j,d in enumerate(s)) for p in range(n))
            require(abs(value-sqrt(peak/n))<1e-12,"all decisions at zero")
        scores[s,t] = sqrt(max(0,2-2*value))
        counts[size] += 1
    for s,t,u in product(all_dates,repeat=3):
        require(scores[s,u]<=scores[s,t]+scores[t,u]+1e-12,"distance triangle")
    seq = tuple(range(n))
    lag = tuple(max(0,j-1) for j in range(n))
    for w in range(1,n+1):
        pattern = tuple(max(0,j-w) for j in range(n))
        calculated,_ = affinity(seq,pattern)
        # For k runs, balancing integer cell counts maximizes the sum.
        candidates = []
        for k in range(1,n+1):
            total = n-(k-1)*w
            if total < k:
                continue
            m,rem = divmod(total,k)
            candidates.append((k-rem)*isqrt(m*SCALE*SCALE)+rem*isqrt((m+1)*SCALE*SCALE))
        require(abs(calculated-max(candidates))<n, "run formula")
    objective,parts = affinity(seq,lag)
    print("  n=%d comparisons=%d matching sizes=%s sequential-to-lag score %.10f" %
          (n,len(scores),sorted(counts.items()),objective/(SCALE*n)))


if __name__ == "__main__":
    for n in range(1,5):
        verify(n)
    print("PASS finite-date matching, distinct cut graphs=%d"%subset_value.cache_info().currsize)
