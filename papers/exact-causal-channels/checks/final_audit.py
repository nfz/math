"""Independent checks of the binary certificates. No floating point.

The endpoints are recomputed using the printed tables. Run with Python
3.9+ from any directory. This file does not load other check modules.
"""
from bisect import bisect_left
from fractions import Fraction as F
from functools import lru_cache
from heapq import heapify, heappop, heappush
from itertools import product
from math import comb, prod
from pathlib import Path
import re

ROOT=Path(__file__).resolve().parents[1]
TEX=(ROOT/'main.tex').read_text(encoding='utf-8')
UNIT=10**21
SCALE=10**12


def require(ok,msg):
    if not ok:
        raise ArithmeticError(msg)


def two_uses():
    # Read response bits in atom order, with input 0 biased and input 1 fair.
    w=(4,3,3,2,2,1,1)
    rules={'0':'1110100','1':'0110011','00':'1011101','01':'0110011',
           '10':'1110100','11':'0011101'}
    fragment=TEX.split('take seven atoms')[1].split(r'\end{array}')[0]
    require('(4,3,3,2,2,1,1)/16' in fragment,'witness weights')
    raw=fragment.split(r'\hline')[1].strip().split(r'\\')
    rows=[r.strip().split('&') for r in raw]
    require(len(rows)==2 and all(len(r)==6 for r in rows),'response layout')
    actual={row[i]:row[i+1] for row in rows for i in (0,2,4)}
    require(actual==rules,'response strings')
    def wrong(table):
        failures=0
        for x in ('00','01','10','11'):
            for a,b in product('01',repeat=2):
                obs=sum(v for i,v in enumerate(w)
                        if table[x[0]][i]==a and table[x][i]==b)
                prob=lambda t,y: 2 if t=='1' else 1+2*int(y)
                failures+=int(obs!=prob(x[0],a)*prob(x[1],b))
        return failures
    require(wrong(rules)==0,'two-step law')
    for a,bits in rules.items():
        for k in range(len(w)):
            altered=bits[:k]+str(1-int(bits[k]))+bits[k+1:]
            require(wrong({**rules,a:altered})>0,'undetected witness error')
    # When masses are w_i/16, entropy is 4-log2(prod w_i^w_i)/16.
    cost=lambda a: prod(i**i for i in a)
    require(cost(w)==2**12*3**6>cost((4,4,2,2,1,1,1,1))==2**20,'strict improvement')
    require('agreement with the known optimum' not in (ROOT/'SCOPE.md').read_text(),
            'grid optimum conflated with unrestricted optimum')
    print('Two uses: 16 exact equations, 42 single-bit mutations rejected, strict grid gap.')


@lru_cache(maxsize=16384)
def logbox(x):
    """Bounds on UNIT ln x by -ln(1-z), 0<=z<=1/2.
    At most 2 units lost per rounded power, <3 per summand including
    division. The tail after 80 terms is < UNIT / (81 * 2**80) < 1.
    """
    require(x>=1,'log range')
    if x==1:
        return 0,0
    if x>2:
        k=(x.numerator//x.denominator).bit_length()-1
        lo,hi=logbox(x/2**k)
        a,b=logbox(F(2))
        return lo+k*a,hi+k*b
    n,d=x.numerator-x.denominator,x.numerator
    p,total=UNIT,0
    for i in range(1,81):
        p=p*n//d
        total+=p//i
    return total,total+241


def payments(options):
    """Minimum charged debit to leave <y. For each residue modulo y,
    find a path from any remainder z starting at fee -M*z and size z.
    Lexicographic shortest paths minimize fee, then required capacity.
    Add free y-coins above that capacity. Below it use direct debit DP.
    """
    y=options[-1][0]
    best=[(-1024*z,z) for z in range(y)]
    heap=list(best)
    heapify(heap)
    while heap:
        fee,size=heappop(heap)
        if (fee,size)!=best[size%y]:
            continue
        for v,extra in options:
            pair=(fee+extra,size+v)
            pos=(size+v)%y
            if pair<best[pos]:
                best[pos]=pair
                heappush(heap,pair)
    table=[0]*y
    for p in range(y,max(v for _,v in best)):
        table.append(min(table[p-v]+1024*v+extra for v,extra in options if v<=p))
    def debit(p):
        fee,cut=best[p%y]
        return 1024*p+fee if p>=cut else table[p]
    return debit


def complement(stages,prices):
    """Top-down minimization of original mass less charged reward.
    Store cap as actual largest allowed coin. No residue-period search.
    """
    T=144
    y=stages[-1]
    pay={v:payments([(w,w*prices.get(i,0)) for i,w in enumerate(stages,1)
                     if w<=v]) for v in stages}
    @lru_cache(None)
    def loss(k,c,cap):
        u=512*3**c
        if u<y<<k:
            return 0
        if k==T:
            return 1024*(u-(y<<k))
        p=u>>k
        if p<cap:
            cap=next(w for w in stages if w<=p)
        debit=pay[cap](p)<<(2*T-k)
        return min(debit,loss(k+1,c,cap)+loss(k+1,c+1,cap))
    result=1-F(loss(0,0,512),1024*512*4**T)
    loss.cache_clear()
    return result


def upper():
    stages=tuple(map(int,re.findall(r'\d+',TEX.split('generators in the order shown below.')[1].split(r'\end{gathered}')[0])))
    triples=re.findall(r'\((\d+),(\d+),(\d+)\)',TEX.split(r'\label{sec:many-prices}')[1].split(r'\end{gathered}')[0])
    require(len(stages)==24 and stages[0]==512 and stages[-1]==13 and len(triples)==31,'tables')
    costs=[{} for _ in range(25)]
    for j,k,l in triples:
        j,k,l=map(int,(j,k,l))
        require(1<=k<j<24 and k not in costs[j],'price order')
        costs[j][k]=l
    # Substitute in reverse on exact root bounds, enclosing log coefficients.
    roots=[F(1)]+[complement(stages[:j],costs[j]) for j in range(1,25)]
    last=roots[-1]
    require(0<last<=F(stages[-1],512),'last endpoint')
    lo,hi=logbox(F(stages[-1],512)/last)
    ans=[last*(UNIT+lo),last*(UNIT+hi)]
    coeff=[[F(0),F(0)]]+[list(logbox(F(x,y))) for x,y in zip(stages,stages[1:])]
    for j in range(23,0,-1):
        a,b=coeff[j]
        require(0<a<=b,'signed substitution')
        for i in range(2):
            ans[i]+=coeff[j][i]*roots[j]
        for k,fee in costs[j].items():
            f=F(fee,1024)
            coeff[k-1][0]+=f*a
            coeff[k-1][1]+=f*b
            coeff[k][0]-=f*b
            coeff[k][1]-=f*a
    lo,hi=logbox(F(2))
    x,y=(ans[0]+coeff[0][0])/hi,(ans[1]+coeff[0][1])/lo
    require(F('1.204220943368')<x<=y<F('1.204220943369'),'upper estimate')
    print('Upper: 24 depth-144 debit recursions, 31 charges, reverse elimination.')
    print('Enclosing upper estimate in 10^-12 bits:',int(x*SCALE),int(y*SCALE)+1)


def minimum():
    """Count strict positive suffixes directly. Reversed prefixes below
    one are propagated separately, counting words before weighting."""
    N=512
    p=[3**i for i in range(N+1)]
    def advance(row,k,above):
        return {i:row.get(i,0)+row.get(i-1,0) for i in range(k+1)
                if (p[i]>1<<k)==above}
    pos=[1]
    walk={0:1}
    for k in range(1,N+1):
        walk=advance(walk,k,True)
        pos.append(sum(p[i]*count for i,count in walk.items()))
    law=[(1<<N,pos[-1])]
    walk={0:1}
    for k in range(1,N+1):
        walk=advance(walk,k,False)
        for i,count in walk.items():
            if count:
                law.append((p[i]<<(N-k),count*p[i]*pos[N-k]))
    law.sort()
    mass=4**N
    vals=[]
    weights=[]
    for x,value in law:
        vals.append(x)
        weights.append(mass)
        mass-=value
    require(mass==0,'minimum distribution')
    def tail(x):
        return weights[bisect_left(vals,((x.numerator<<N)+x.denominator-1)//x.denominator)]
    # Independent binomial positive-part sum for the baseline.
    low2,_=logbox(F(2))
    _,high3=logbox(F(3))
    total=F(0)
    for k in range(1,N+1):
        num=sum(comb(k,i)*p[i]*(k*low2-i*high3) for i in range(k+1) if p[i]<1<<k)
        total+=F(num,k*low2*4**k)
    return tail,int(total*SCALE)


def grid(u,a):
    # For each exponent i of 3, the first k giving a strict value below
    # one is the only possible k, since a >= 1/2.
    n,d=u.numerator,u.denominator
    points={F(1)}
    for i in range(113):
        k=(n//d).bit_length()
        if k>112:
            break
        if k>=i and n*a.denominator>(a.numerator*d<<k):
            points.add(F(n,d<<k))
        n*=3
    return sorted(points)


def certify(tail,u,parent=None,primary=False):
    """Compute a fresh conservative credit using a different log series.
    On x>b use f(x)=ln(b/beta)+(w-dx)/(dx) ln(b/(w-dx)).
    For the additional credit use ln(x/a)-f(x)+f(a) where applicable.
    """
    w=parent if parent is not None else u
    d=int(w)
    beta=w-d
    b=w/(d+1)
    if primary:
        a=beta
        cost=logbox(b/beta)[1]
        if cost*w>d*UNIT:
            return 0
    else:
        a=max(b,u-int(u)) if parent is not None else beta
        if tail(a/u)*u<=int(u)*4**512:
            return 0
    def f(x):
        if x<=b:
            return logbox(x/beta)
        t=w-d*x
        return tuple(i+t*j/(d*x) for i,j in zip(logbox(b/beta),logbox(b/t)))
    base=f(a)
    points=grid(u,a)
    if primary:
        points=sorted(set(points)|{b})
    prev=0
    gain=0
    for x in points:
        if primary:
            lo,hi=f(x)
        else:
            lo,hi=logbox(x/a)
            if parent is not None:
                low,high=f(x)
                lo+=base[0]-high
                hi+=base[1]-low
        gain+=max(0,lo-prev)*tail(x/u)
        prev=hi
    if not primary:
        cost=prev*int(u)/u
    result=(F(gain,4**512)-cost)*SCALE/logbox(F(2))[1]
    return max(0,int(result))


def lower():
    tail,walk=minimum()
    require(walk==1066692858174,'binomial walk')
    # Keep only states with a positive fresh primary proof.
    gains={}
    for length in range(1,84):
        for c in range(length//2+1,min(length,42)+1):
            w=F(3**c,2**length)
            if not 1<w<1024 or w-int(w)<F(1,2):
                continue
            first=certify(tail,w,primary=True)
            if not first:
                continue
            second=0
            if c<=11:
                future=[0]*18
                for k in range(16,0,-1):
                    level=[]
                    for b in range(k+1):
                        u=w*3**b/2**k
                        level.append(0 if u<=1 else max(certify(tail,u,w)*4**(16-k),
                                                        future[b]+3*future[b+1]))
                    future=level
                second=(future[0]+3*future[1])//4**16
            gains[length,c]=max(first+second,certify(tail,w))
    # Count returns to the restart barrier directly. Each live path has
    # a common continuation. Only its rare continuation can hit.
    H=180
    three=[3**c for c in range(H+1)]
    hits={}
    for (length,c) in gains:
        num=three[c]
        beta=num%(1<<length)
        live={0:1}
        arr=[]
        for k in range(1,H+1):
            nxt={}
            hit=0
            for b,count in live.items():
                nxt[b+1]=nxt.get(b+1,0)+3*count
                if num*three[b] <= beta<<k:
                    hit+=count
                else:
                    nxt[b]=nxt.get(b,0)+count
            arr.append(hit)
            live=nxt
        hits[length,c]=arr
    # State is length and number of common moves since the last minimum.
    roots=[]
    prev={}
    for t in range(H+1):
        nxt={}
        for length in range(H-t+1):
            for c in range(length+1):
                if three[c]<1<<length:
                    continue
                state=(length,c)
                val=0
                if t:
                    rare=prev[length+1,c] if three[c]>1<<(length+1) else roots[-1]
                    val=rare+3*prev[length+1,c+1]
                if state in gains:
                    selection=gains[state]*4**t+sum(x*y for x,y in zip(hits[state],reversed(roots)))
                    val=max(val,selection)
                nxt[state]=val
        roots.append(nxt[0,0])
        prev=nxt
    bonus=roots[-1]//4**H
    require(walk+bonus>=1079605930131,'lower witness too weak')
    print('Lower: direct positive suffixes, binomial walk, 80-term log bounds, restart.')
    print('Walk and audit bonus in 10^-12 bits:',walk,bonus)


if __name__=='__main__':
    two_uses()
    upper()
    lower()
