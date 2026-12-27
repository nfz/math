"""Prefix sharing and prices. All certificate arithmetic uses integers or fractions."""
from fractions import Fraction as Q
from pathlib import Path
from runpy import run_path

ref = run_path(str(Path(__file__).resolve().with_name('refinement.py')))
check, D, T, S = ref['check'], ref['D'], ref['T'], ref['STAGES']
M = 128
powers = [3**k for k in range(T+1)]


def charged(coins, k, price):
    y = coins[-1]
    values = []
    run = 0
    while run < D:
        p = len(values)
        reward = M*p if p < y else max(
            values[p-a] - (price*a if j == k else 0)
            for j, a in enumerate(coins, 1) if p >= a)
        values.append(reward)
        run = run+1 if p >= y and reward == values[p-y] else 0
    cut = len(values)-y
    return values, cut


def stopping(coins, k, price, depth=T):
    y = coins[-1]
    values, cut = charged(coins, k, price)
    row = [M*min(D*v, y << depth) for v in powers[:depth+1]]
    for t in range(depth-1, -1, -1):
        nxt = []
        for a, b, v in zip(row, row[1:], powers):
            p, rem = divmod(D*v, 1 << t)
            gain = values[p if p < cut else cut+(p-cut)%y]
            nxt.append(max(((gain << t) + M*rem) << (2*(depth-t)), a+b))
        row = nxt
    return Q(row[0], M*D*4**depth)

PRICES = {4:(3,4), 5:(4,12), 6:(4,1), 7:(6,5), 8:(7,12),
          10:(9,7), 11:(9,4), 12:(11,7), 14:(13,3), 16:(15,7),
          17:(15,3), 18:(17,12), 20:(19,1), 21:(20,10)}


def upper():
    lo = [Q(0)] + [Q(i-j,i) for i,j in zip(S,S[1:])]
    hi = [Q(0)] + [Q(i-j,j) for i,j in zip(S,S[1:])]
    for j in range(len(S)-1, 0, -1):
        check(lo[j] > 0, "negative coefficient")
        if j in PRICES:
            k, l = PRICES[j]
            check(1 < k < j, "invalid price")
            lo[k] -= hi[j]*l/M
            hi[k-1] += hi[j]*l/M
    check(min(lo[1:]) == Q(175, 3264), "coefficient bound")
    print("Elimination coefficients in natural units >= 175/3264.")
    B = [Q(1)]
    for j in range(1, len(S)+1):
        if j in PRICES:
            k, l = PRICES[j]
            bound = stopping(S[:j], k, l)
            bound += Q(l,M)*(B[k-1]-B[k])
            if j == 4:
                check(bound*10**12//1 == 360410778721, "stage 4 value")
        else:
            bound = ref['stage_bound'](S[:j], powers)
        check(0 < bound <= B[-1], "decreasing substitutions")
        B.append(bound)
    low = high = Q(0)
    for j, i in enumerate(S, 1):
        a, b = ref['log2_bounds'](Q(D,i))
        low += (B[j-1]-B[j])*a
        high += (B[j-1]-B[j])*b
    a, b = ref['log2_bounds'](1/B[-1])
    l2, u2 = ref['basic']['ln_bounds'](Q(2))
    low += B[-1]*(a+1/u2)
    high += B[-1]*(b+1/l2)
    check(Q('1.207581789652') < low <= high < Q('1.207581789653'), "upper enclosure")
    print("Priced upper estimate times 10^12:", low*10**12//1, high*10**12//1+1)
    return low, high


def lower():
    base, tail = ref['basic']['minimum_law']()
    gains = {}
    for j in range(1,43):
        for k in range(j):
            w = Q(3**j, 2**(j+k))
            if 1 < w < 1024 and w-int(w) >= Q(1,2):
                g = ref['gain'](w, tail, powers)
                if g:
                    gains[j,k] = g
    parent, child = Q(27,16), Q(243,128)
    b, cutoff = parent/2, child-1
    t = parent-cutoff
    check(b < cutoff and (parent/cutoff)*(2*(b-t)/(b+t)) == Q(3024,24035)
          > Q(1,8), "residual slope")
    probability = Q(0)
    for word in ((3,3,1), (3,1,3)):
        u, weight = parent, Q(1)
        for a in word:
            u *= Q(a,2)
            weight *= Q(a,4)
            check(u > 1, "earlier minimum")
        check(u == child, "wrong descendant")
        probability += weight
    check(probability == Q(9,32) and gains[5,2] == 13116948054, "child gain")
    gains[3,1] += int(probability*gains[5,2]/8)
    check(gains[3,1] == 16003423845, "updated gain")
    extra = ref['restart'](gains, powers[:ref['H']+1])
    check(extra == 12537331447 and base+extra == 1079230189621, "new lower")
    print('Prefix sharing: parent, bonus and total in 10^-12 bits:',
          gains[3,1], extra, base+extra)
    return base+extra


def independent():
    """Enumerate charged multiplicities explicitly. Compute minimum cost
    instead of maximum residual, using the older residue graph for the
    uncharged coins. The two recursions must agree exactly at the root.
    """
    from math import gcd
    for j, (k,l) in PRICES.items():
        coins = S[:j]
        y, c = coins[-1], coins[k-1]
        available = coins[:k-1]+coins[k:]
        residual = ref['residual'](available)
        # y/gcd(c,y) charged coins can be replaced by c/gcd(c,y)
        # final-stage coins at strictly smaller cost. Also l*c*v >= M*y
        # cannot improve on v=0. These give independent finite cutoffs.
        bound = min(y//gcd(c,y), (M*y-1)//(l*c)+1)
        def paid(p):
            return min(M*(p-residual(p-v*c)) + l*c*v
                       for v in range(min(p//c+1, bound)))
        # Compare the entire computed period. Check the
        # entire transient of the first algorithm plus D further entries.
        rewards, cut = charged(coins,k,l)
        for p in range(len(rewards)+D):
            a = rewards[p if p < cut else cut+(p-cut)%y]
            check(paid(p) == M*p-a, "explicit multiplicity")
        costs = [M*max(0,D*v-(y << T)) for v in powers]
        for t in range(T-1,-1,-1):
            costs = [min(a+b, paid((D*v) >> t) << (2*T-t))
                     for a,b,v in zip(costs,costs[1:],powers)]
        check(1-Q(costs[0],M*D*4**T) == stopping(coins,k,l),
              "complementary recursion")
    print('All 14 prices verified by explicit enumeration and minimum-cost stopping.')


def manuscript():
    import re
    doc=(Path(__file__).resolve().parents[1]/'main.tex').read_text(encoding='utf-8')
    doc=re.sub(r'\s+', '', doc).replace(r'\\','')
    for item in (r'\label{eq:third}1.079230189621\lec_*<1.207581789653.',
                 r'\frac{1066692858174+12537331447}{10^{12}}=1.079230189621',
                 r'\left\lfloorP^{\rmnew}_{180}(1)/4^{180}\right\rfloor=12537331447',
                 r'G(243/128)=13116948054', '16003423845',
                 r'\frac{216}{115}\frac{14}{209}>\frac18',
                 r'm_j\leB_{j,k,l}+(l/M)(m_{k-1}-m_k)',
                 r'\lfloor10^{12}b_4\rfloor=360410778721', '175/3264',
                 r"1.207581789652<U'<1.207581789653",
                 ','.join(f'({j},{k},{l})' for j,(k,l) in PRICES.items())):
        check(doc.count(item) == 1, 'manuscript mismatch: '+item)
    print("Updated gains, price triples and enclosures agree with the manuscript.")


if __name__ == '__main__':
    lower()
    upper()
    independent()
    manuscript()
