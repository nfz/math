"""Independent integer dynamic programming for sliding comparisons.

Each time bin may carry any nonnegative integer number of mass units. The
constraints are checked on ALL consecutive windows, with no periodicity
assumed by the dynamic program. Integer square roots give objective brackets.
The geometry and the exact finite-grid weights are also checked separately.
"""
from fractions import Fraction as F
from math import isqrt, lcm
from functools import lru_cache
from itertools import permutations

SCALE = 10**18


def require(ok,explanation):
    if not ok:
        raise ArithmeticError(explanation)


def counts(n,h,alpha):
    # Evaluate the closed form symbolically for target h/n and alpha<=h/n.
    k,r = divmod(n,h)
    first = (k+1)**2*r
    second = k*k*(h-r)
    a = min(alpha*first/(first+second),1-k*alpha)
    b = alpha-a
    amounts = [(a/r) if i%h<r else (b/(h-r)) for i in range(n)]
    require(all(sum(amounts[i:i+h])==alpha for i in range(n-h+1)), "window")
    require(min(amounts) >= 0 and sum(amounts)<=1, "mass")
    require(h*(first+second) == n*n+r*(h-r), "remainder")
    require(all(sum((F(k-i,k*(k+1)) if i==j else 0)
                    +(F(i+1,k*(k+1)) if i+1==j else 0)
                    for i in range(k)) == F(1,k+1) for j in range(k+1)),
            "left weights")
    return amounts


def optimize(n,h,units,cap):
    # Objective is sum sqrt(q_i/(n*units)), q_i integer. Each term is
    # rounded down to 18 places. The total error is < n / SCALE.
    scores = [isqrt(SCALE*SCALE*i//(n*units)) for i in range(cap+1)]

    @lru_cache(None)
    def visit(left,budget,previous):
        if left == 0:
            return 0
        limit = min(budget,cap-sum(previous))
        return max(scores[q]+visit(left-1,budget-q,
                   (previous+(q,))[1:] if h>1 else ()) for q in range(limit+1))
    best = visit(n,units,(0,)*(h-1))
    states = visit.cache_info().currsize
    visit.cache_clear()
    return best,scores,states


def check(n,h,numerator,denominator):
    alpha = F(numerator,denominator)
    amounts = counts(n,h,alpha)
    units = lcm(alpha.denominator,*(v.denominator for v in amounts))
    while units*2 <= 32:
        units *= 2
    optimum,scores,states = optimize(n,h,units,int(alpha*units))
    candidate = sum(scores[int(x*units)] for x in amounts)
    require(0 <= optimum-candidate < n, ("unexpected optimizer",n,h,alpha))
    print("  alpha=%s beta=%s bins=%d units=%d states=%d score=%.10f" %
          (alpha,F(h,n),n,units,states,candidate/SCALE))


def discrete_density(n):
    # Compare the exact minimum NUMBER OF PAIRS with the minimum NUMBER
    # OF DISTINCT OUTPUTS for a sequential source and one-step delay.
    hs = list(range(n))
    ht = [max(0,j-1) for j in range(n)]
    # The number of old edges minus target edges gives a lower bound on
    # lost pairs. Identity attains it. Check the distinct-output optimum.
    def losses(p):
        missing = [(i,j) for j in range(n) for i in range(hs[j]) if p[i]>=ht[p[j]]]
        return len(missing), len({i for i,j in missing})
    results = [losses(p) for p in permutations(range(n))]
    require(min(x[0] for x in results)==sum(hs)-sum(ht)==n-1,"lost pairs")
    require(min(x[1] for x in results)==n//2,"lost sources")


def record_check(n,M):
    # The varying-support record test. Compute all levels by integer search,
    # avoiding floating point roots and fractional exponents.
    a = 0
    for m in range(n,2*n):
        before = a
        L,R = 0,M
        while L<R:
            mid = (L+R)//2
            if n*mid**n >= (m-n+1)*M**n:
                R = mid
            else:
                L = mid+1
        a = L
        require(n*(a-1)**n < (m-n+1)*M**n <= n*a**n,"rounding")
        require(before <= a and n*(a**m-before**m)<=4*M**m,"record mass")
    require(a==M, "terminal level")


if __name__ == "__main__":
    for params in ((3,2,1,2),(3,2,3,5),(3,2,2,3),(4,2,1,8),
                   (5,2,1,4),(5,2,3,8),(5,3,1,2),(5,3,4,7),
                   (7,2,1,4),(8,3,1,3),(6,2,1,6),(7,1,1,8)):
        check(*params)
    for n in range(1,9):
        discrete_density(n)
    for n in range(2,65):
        record_check(n,max(n*n,2*n+1))
    comp = 0
    for n in range(1,21):
        for h in range(1,n+1):
            for a in range(h+1):
                counts(n,h,F(a,n))
                comp += 1
    print("window grid identities=%d, delay permutations n<=8, record levels N<=64"%comp)
    print("PASS matching checks")
