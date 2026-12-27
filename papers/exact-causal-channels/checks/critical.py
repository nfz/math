"""Exact finite examples for the critical curve and the count recursion."""

from fractions import Fraction as Q
from functools import lru_cache
from itertools import product
from math import factorial
from pathlib import Path
import re


def check(value, message):
    if not value:
        raise ArithmeticError(message)


def logarithm(x):
    """Bounds for ln(x), used only for x >= 1 in this file."""
    check(1 <= x <= 16, 'log range')
    y = (x-1)/(x+1)
    lo = sum(2*y**j/j for j in range(1,201,2))
    return lo, lo + 2*y**201/(201*(1-y*y))


def crossing():
    def atan(t):
        a = sum((-1)**j*t**(2*j+1)/(2*j+1) for j in range(12))
        return a, a+t**25/25

    # Machin identity, with explicit alternating remainders.
    a,b = atan(Q(1,5))
    c,d = atan(Q(1,239))
    pi_low, pi_high = 16*a-4*d,16*b-4*c
    low,high = Q(398942280401,10**12), Q(398942280402,10**12)
    check(2*pi_high*low**2 < 1 < 2*pi_low*high**2, 'normal density')

    def area(x):
        # x=sqrt(t)/2. Taylor polynomials through degrees 15 and 16.
        def values(n):
            exp = [(-x*x/2)**j/factorial(j) for j in range(n+1)]
            return sum(exp), sum(v*x/(2*j+1) for j,v in enumerate(exp))
        e1,i1 = values(15)
        e2,i2 = values(16)
        scale = 2+2*x*x
        return (1-scale*(Q(1,2)-low*i1)+2*x*low*e1,
                1-scale*(Q(1,2)-high*i2)+2*x*high*e2)

    ln2_lo,ln2_hi=logarithm(Q(2))
    lo,hi=area(Q(1,10))
    cap=Q('0.149843')
    check(Q('0.149842') < lo <= hi < cap, 'area at 1/25')
    check(cap*(2+logarithm(1/cap)[1]) < Q('0.843')*ln2_lo, 'curve upper')
    lo,hi=area(Q(1))
    check(Q('0.849320') < lo <= hi < Q('0.849321'), 'area at 4')
    check(lo > Q('1.2253')*ln2_hi, 'curve lower')
    print("Curve in bits: at 1/25 < 0.843, at 4 > 1.2253 (rational enclosures).")


def bins(cap, sizes):
    return {v for v in product(*(range(int(cap//i)+1) for i in sizes))
            if sum(w*c for w,c in zip(v,sizes)) <= cap}


def add(A,B):
    return {tuple(x+y for x,y in zip(a,b)) for a in A for b in B}


@lru_cache(None)
def counts(j, u, sizes):
    if j==0:
        return bins(u,sizes)
    fair=counts(j-1, u, sizes)
    return add(fair,fair) & add(counts(j-1,u/2,sizes),counts(j-1,3*u/2,sizes))


def convex_obstruction():
    sizes=(3,4)
    fair=add(bins(10,sizes),bins(10,sizes))
    biased=add(bins(5,sizes),bins(15,sizes))
    check({(4,2),(2,3)} <= fair and {(5,1),(1,4)} <= biased, 'convex witnesses')
    check((4+2,2+3)==(5+1,1+4)==(6,5),'same midpoint')
    common=fair & biased
    top=tuple(max(i for i,j in common if j==k) for k in range(5))
    check(max(j for i,j in common)==4 and top==(6,5,3,2,0), 'common counts')
    check(max(2*i+3*j for i,j in common)==13 < Q(27,2), 'separating inequality')
    print('One-use obstruction: joint integer maximum 13, relaxed witness 27/2.')


def direct_two(sizes):
    """Check labeled path budgets by subset sums without using counts()."""
    words = list(product((0,1),repeat=2))
    weights = ((1,3),(2,2))
    initial = tuple(weights[u][a]*weights[v][b]
                    for u,v in words for a,b in words)
    # Sizes 4,2,1 are in units of 1/16.
    check(all(sum(initial[i:i+4])==16 for i in range(0,16,4)), 'direct setup')
    # Simultaneous input histories with the same first request share a
    # first output. Enumerate its choice for each atom and check that each
    # second response can be assigned by a subset sum within the group.
    observed=set()
    for counts0 in bins(16,sizes):
        for first in (0,1):
            good=False
            for parts in product(*(range(j+1) for j in counts0)):
                group=(parts,tuple(a-b for a,b in zip(counts0,parts)))
                fits=True
                for output,g in enumerate(group):
                    total=sum(a*b for a,b in zip(sizes,g))
                    subset={0}
                    for amount,num in zip(sizes,g):
                        for _ in range(num):
                            subset |= {k+amount for k in subset}
                    for nxt in (0,1):
                        idx=4*(2*first+nxt)+2*output
                        if not any(total-initial[idx+1]<=a<=initial[idx] for a in subset):
                            fits=False
                if fits:
                    good=True
                    break
            if not good:
                break
        else:
            observed.add(counts0)
    return observed


def value_example():
    sizes=(4,2,1)
    states=counts(2,Q(4),sizes)
    check(states==direct_two(sizes), 'direct two-step comparison')
    ln2_lo,ln2_hi=logarithm(Q(2))
    goal=(2,2,4)
    check(goal in states, 'attainment')
    for i,j,k in states:
        rem=Q(16-4*i-2*j-k,16)
        # Compare J - (3/4)ln 2 by enclosing each logarithm.
        diff=Q(2*j+2*k,16)-Q(3,4)
        bound=diff*(ln2_lo if diff>=0 else ln2_hi)
        if rem:
            bound+=rem*(1+logarithm(1/rem)[0])
        check(bound>=0, 'partial list beats stated minimum')
    print(f"Two uses: {len(states)} count vectors, minimum 3/4 bit attained by {goal}.")


def extension_check():
    sizes=(4,3,2)
    for j in range(3):
        old=counts(j,Q(4),sizes)
        new=counts(j+1,Q(4),sizes)
        check(new<=add(old,old), "nesting through fair request")
        loss_bound=sum(min(Q(1,2**j), Q(3**sum(word),4**j))
                       for word in product((0,1),repeat=j))/2
        for v in old:
            weight=sum(a*w for a,w in zip(v,sizes))
            kept=max(sum(a*w for a,w in zip(y,sizes))
                     for y in new if all(a<=2*b for a,b in zip(y,v)))
            check(Q(2*weight-kept,4*2**(j+1))<=loss_bound, "integer extension loss")
    print("Nesting and partial-list extension losses checked through horizon 3.")


def source():
    text=(Path(__file__).resolve().parents[1]/'main.tex').read_text(encoding='utf-8')
    text=re.sub(r'\s+', '', text)
    for item in (r'\mathcalF(1/25)/\ln2<0.843', r'\mathcalF(4)/\ln2>1.2253',
                 r'2i+3j\le13', r'6,5,3,2,0', r'(2,2,4)',
                 r'\label{eq:curve-limit}',r'\label{eq:critical-error}',
                 r'\label{eq:integer-effective}'):
        check(item in text, 'missing manuscript item '+item)


if __name__=='__main__':
    crossing()
    convex_obstruction()
    value_example()
    extension_check()
    source()
