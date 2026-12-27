"""Exact nested lower credits and prefix caps.

The price table and earlier one-state calculations are read from adjacent
Python modules. All certificate computations are integer or rational.
"""
from bisect import bisect_left
from fractions import Fraction as Q
from pathlib import Path
from runpy import run_path
from functools import lru_cache
import re

old = run_path(str(Path(__file__).resolve().with_name("combined.py")))
r = old["r"]
S, D, M, P = old["S"], old["D"], old["M"], old["P"]
N, H, Q0, check = r["N"], r["H"], r["SCALE"], r["check"]
DEPTH, T = 16, 144


def inclusive(tail, x):
    return tail(Q(((x.numerator << N) - 1)//x.denominator, 1 << N))


def mesh(u, a):
    points = {Q(1)}
    j = 0
    for k in range(1, 113):
        while u*P[j] < 1 << k:
            j += 1
        if j and u*P[j-1] > a*(1 << k):
            points.add(u*P[j-1]/(1 << k))
    return sorted(points)


def convex_credit(tail, u, parent=None):
    b = parent/(int(parent)+1) if parent else Q(1,2)
    a = max(b, u-int(u))
    if inclusive(tail, a/u) <= int(u)/u:
        return 0

    def envelope(x):
        lo, hi = r["log_fixed"](x/b)
        if parent:
            t = parent-int(parent)*x
            c, d = r["log_fixed"](b/t)
            lo -= t*d/(int(parent)*x)
            hi -= t*c/(int(parent)*x)
        return lo, hi

    at_a = envelope(a)
    prev = 0
    total = Q(0)
    for x in mesh(u,a):
        lo, hi = envelope(x)
        total += max(0,lo-at_a[1]-prev)*inclusive(tail,x/u)
        prev = hi-at_a[0]
    total -= prev*int(u)/u
    return max(0, int(total*Q0/r["log_fixed"](Q(2))[1]))


def secondary(tail,w):
    @lru_cache(None)
    def value(k,c):
        u = w*P[c]/(1 << k)
        if u <= 1:
            return 0
        reward = convex_credit(tail,u,w) if k else 0
        cont = 0 if k==DEPTH else value(k+1,c)+3*value(k+1,c+1)
        return max(reward*4**(DEPTH-k),cont)
    return value(0,0)//4**DEPTH


def lower():
    base,tail=r["basic"]["minimum_law"]()
    gains = {}
    improved = 0
    for j in range(1,43):
        for k in range(j):
            w = Q(P[j],1 << (j+k))
            if 1 < w < 1024 and w-int(w) >= Q(1,2):
                initial=r["gain"](w,tail,P)
                if initial:
                    second=secondary(tail,w) if j<=11 else 0
                    best=max(initial+second,convex_credit(tail,w))
                    gains[j,k]=best
                    improved+=int(best>initial)
    extra=r["restart"](gains,P[:H+1])
    summary=(len(gains),improved,gains[3,1],gains[6,2],extra,base+extra)
    print('Nested credits: states, improved, G(27/16), G(729/256), bonus and total:', summary)
    return summary


def charges(j,h):
    y = S[j-1]
    fees = dict(old["prices"].get(j,()))
    options = [(S[i],fees.get(i+1,0)*S[i]) for i in range(h,j)]
    values = [M*i for i in range(y)]
    run = 0
    while run < D:
        p = len(values)
        values.append(max(values[p-v]-z for v,z in options if v<=p))
        run = run+1 if values[p]==values[p-y] else 0
    # Derive minimum total charge for each exact payment independently.
    paid = [0]
    inf = 10**12
    for p in range(1,len(values)+D+1):
        paid.append(min([inf]+[paid[p-v]+z for v,z in options if v<=p]))
    cut=len(values)-y
    for p in range(len(paid)):
        check(max(M*z-paid[p-z] for z in range(min(y,p+1))) ==
              values[p if p<cut else cut+(p-cut)%y], "charged reward")
    return values,cut


def stop(j,depth=T):
    # The state h is the number of forbidden numerators before visiting u.
    y = S[j-1]
    neg = [-c for c in S[:j]]
    tables = [charges(j,h) for h in range(j)]
    row = [[M*min(D*v,y<<depth)]*j for v in P[:depth+1]]
    for t in range(depth-1,-1,-1):
        nxt = []
        for v,left,right in zip(P,row,row[1:]):
            p,f=divmod(D*v,1<<t)
            h=bisect_left(neg,-p)
            if h==j:
                # Below y/D the immediate reward is u and dominates continuation.
                scores=[M*D*v << (2*(depth-t))]*j
            else:
                rest=[]
                for i in range(h,j):
                    w,b=tables[i]
                    gain=w[p if p<b else b+(p-b)%y]
                    rest.append(max(((gain<<t)+M*f) << (2*(depth-t)),left[i]+right[i]))
                scores=rest[:1]*h+rest
            nxt.append(scores)
        row=nxt
    return Q(row[0][0],M*D*4**depth)


def upper():
    prices=old["prices"]
    lo=[Q(0)]+[Q(i-j,i) for i,j in zip(S,S[1:])]
    hi=[Q(0)]+[Q(i-j,j) for i,j in zip(S,S[1:])]
    for j in range(23,0,-1):
        for k,l in prices.get(j,()):
            lo[k]-=hi[j]*l/M
            hi[k-1]+=hi[j]*l/M
    check(min(lo[1:])==Q(6199,121856), "reverse elimination")
    b=[Q(1)]
    low=high=Q(0)
    for j,i in enumerate(S,1):
        v=stop(j)+sum(Q(l,M)*(b[k-1]-b[k]) for k,l in prices.get(j,()))
        check(0<v<=b[-1], "substitution order")
        x,y=r["log2_bounds"](Q(D,i))
        low+=(b[-1]-v)*x
        high+=(b[-1]-v)*y
        b.append(v)
    c,d=r["log2_bounds"](1/v)
    x,y=r["basic"]["ln_bounds"](Q(2))
    low+=v*(c+1/y)
    high+=v*(d+1/x)
    check(Q('1.204220943368') < low <= high < Q('1.204220943369'), "enclosure")
    summary=(int(b[2]*Q0),int(b[4]*Q0),int(low*Q0),int(high*Q0)+1)
    print('Running minimum: stages 2 and 4, upper enclosure in 10^-12 bits:',summary)
    return summary


def tree(j,depth):
    """Unroll all branches. Minimize payment by an unbounded knapsack
    over attainable totals at each leaf. No residue period or state merging.
    """
    y = S[j-1]
    fees = dict(old["prices"].get(j,()))
    def visit(u,cap,t):
        cap=min(u,cap)
        if t==depth:
            return min(u,Q(y,D))
        if cap*D < y:
            return u
        lim=int(u*D)
        possible={0:0}
        for a,coin in enumerate(S[:j],1):
            if coin>D*cap:
                continue
            charge=coin*fees.get(a,0)
            for z in range(lim+1-coin):
                if z in possible:
                    possible[z+coin]=min(possible.get(z+coin,10**12),possible[z]+charge)
        cost=min(M*z+fee for z,fee in possible.items() if lim-y < z)
        reward=u-Q(cost,M*D)
        return max(reward, (visit(u/2,cap,t+1)+visit(3*u/2,cap,t+1))/2)
    return visit(Q(1),Q(1),0)


def recheck():
    for j in (2,4,7,12,24):
        check(stop(j,6)==tree(j,6),"depth-six full path comparison")
    # Independent mesh by all powers, including upper and lower boundaries.
    for w in (Q(27,16),Q(729,256),Q(243,64)):
        for u in (w,3*w/2,9*w/8):
            a=max(w/(int(w)+1),u-int(u))
            brute={u*3**c/2**k for k in range(1,113) for c in range(k+1)}
            check(mesh(u,a)==sorted({Q(1)}|{x for x in brute if a<x<1}),"mesh")
    print('Checked full depth-six path recursions at five stages and nine meshes.')


def manuscript():
    doc=(Path(__file__).resolve().parents[1]/'main.tex').read_text(encoding='utf-8')
    doc=re.sub(r'\s+','',doc)
    for item in (r'\label{eq:constant}1.079605930131\lec_*<1.204220943369.',
                 r'\frac{1066692858174+12913071957}{10^{12}}=1.079605930131',
                 '16631671899','12914588018','530141109719','359991531545',
                 r'1.204220943368<U_{\min}<1.204220943369'):
        check(item in doc, 'manuscript '+item)


if __name__=='__main__':
    check(lower()==(163,109,16631671899,12914588018,12913071957,1079605930131),
          'lower certificate')
    check(upper()==(530141109719,359991531545,1204220943368,1204220943369),
          'upper certificate')
    recheck()
    manuscript()
