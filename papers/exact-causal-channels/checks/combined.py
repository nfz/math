"""Refined sharing and simultaneous charges. Integer and rational certificates."""
from fractions import Fraction as Q
from pathlib import Path
from runpy import run_path
import re

r = run_path(str(Path(__file__).resolve().with_name('refinement.py')))
check = r['check']
D, T, M = r['D'], r['T'], 1024
S = r['STAGES']
P = [3**j for j in range(T+1)]
prices = {
    4: ((2,1),(3,26)), 5: ((3,22),(4,98)), 6: ((4,6),(5,6)),
    7: ((6,42),), 8: ((7,96),), 9: ((7,4),), 10: ((9,58),),
    11: ((9,30),), 12: ((10,2),(11,58)), 13: ((10,4),(12,6)),
    14: ((11,18),(13,26)), 16: ((15,58),), 17: ((15,24),),
    18: ((17,94),), 20: ((16,2),(17,1),(18,1),(19,14)),
    21: ((17,46),(19,40),(20,120)),
    22: ((17,12),(19,4),(20,2),(21,6))
}


def child(tail):
    w, u = Q(27,16), Q(243,128)
    b, v, B = w/2, u-1, u/2
    check(u*(B-v)/v < Q(1,8) < Q(3024,24035), 'slope budget')

    def psi(x):
        L = r['basic']['ln_bounds']
        if x == v:
            return Q(0),Q(0)
        a,c = L(x/v)
        d,f = L(b/(w-v))
        g,h = L(b/(w-x))
        return a+(w-v)/v*d-(w-x)/x*h, c+(w-v)/v*f-(w-x)/x*g

    slo, shi = psi(B)
    grid = {B,Q(1)}
    for k in range(1,113):
        for j in range(k+1):
            x = u*P[j]/2**k
            if v < x < 1:
                grid.add(x)
    base = r['A']
    prev, total = 0, Q(0)
    for x in sorted(grid):
        if x <= B:
            lo,hi = psi(x)
        else:
            a,c = psi(u-x)
            lo,hi = (u*slo-(u-x)*c)/x, (u*shi-(u-x)*a)/x
        t = x/u
        N = r['N']
        left = ((t.numerator << N)-1)//t.denominator
        total += tail(Q(left,1<<N))*max(0,int(base*lo)-prev)
        prev = int(base*hi)+1
    return int(r['SCALE']*(total-int(base*shi)-1)/(base*r['basic']['ln_bounds'](Q(2))[1]))


def lower():
    base, tail = r['basic']['minimum_law']()
    gains = {}
    for j in range(1,43):
        for k in range(j):
            w = Q(P[j], 1 << (j+k))
            if 1 < w < 1024 and w-int(w) >= Q(1,2):
                g = r['gain'](w,tail,P)
                if g:
                    gains[j,k] = g
    bonus = child(tail)
    gains[3,1] += 9*bonus//32
    extra = r['restart'](gains, P[:r['H']+1])
    check((bonus,gains[3,1],extra,base+extra)==
          (2378692045,16211288277,12640470341,1079333328515), 'lower certificate')
    print('Child, updated parent, restart, lower total:', bonus,gains[3,1],extra,base+extra)


def active(coins, tags):
    y = coins[-1]
    costs = [(v,dict(tags).get(k,0)*v) for k,v in enumerate(coins,1)]
    val = [M*i for i in range(y)]
    run = 0
    while run < D:
        p = len(val)
        val.append(max(val[p-v]-z for v,z in costs if v<=p))
        run = run+1 if val[p] == val[p-y] else 0
    cut = len(val)-y
    def gain(p):
        return val[p if p<cut else cut+(p-cut)%y]
    # Independent minimum total payments in a residue graph. For a given
    # amount, the least penalty is nonincreasing along shifts by y.
    inf = 10**12
    paid = [0]
    for p in range(1,len(val)+D+1):
        paid.append(min((paid[p-v]+z for v,z in costs if v<=p),default=inf))
    score = [max(M*k-paid[p-k] for k in range(min(y,p+1)))
             for p in range(len(paid))]
    check(all(s==gain(p) for p,s in enumerate(score)), 'min payment mismatch')
    # Obtain an independent cutoff once minimum penalty representatives
    # exist for every reachable residue.
    dist = [0]+[inf]*(y-1)
    for _ in range(y-1):
        old = dist.copy()
        for residue in range(y):
            for v,z in costs:
                to = (residue+v)%y
                dist[to] = min(dist[to], old[residue]+z)
    for p in range(len(paid)-2*y,len(paid)):
        check(min(inf,paid[p])==dist[p%y], 'cost periodicity')
    def price(p):
        b = len(paid)-y
        return M*p-score[p if p<b else b+(p-b)%y]
    vals = [M*min(D*v,y<<T) for v in P]
    comp = [M*max(0,D*v-(y<<T)) for v in P]
    for t in range(T-1,-1,-1):
        nxt=[]
        for v,a,b in zip(P,vals,vals[1:]):
            p,f=divmod(D*v,1<<t)
            nxt.append(max(((gain(p)<<t)+M*f) << (2*(T-t)), a+b))
        vals=nxt
        comp=[min(a+b, price(D*v>>t) << (2*T-t)) for a,b,v in zip(comp,comp[1:],P)]
    check(comp[0]+vals[0]==M*D*4**T, 'complementary stopping root')
    return Q(vals[0],M*D*4**T)


def upper():
    bounds=[Q(1)]
    lo=[Q(0)]+[Q(i-j,i) for i,j in zip(S,S[1:])]
    hi=[Q(0)]+[Q(i-j,j) for i,j in zip(S,S[1:])]
    for j in range(23,0,-1):
        for k,l in prices.get(j,()):
            check(1<k<j and l>0, 'past prices')
            lo[k]-=hi[j]*l/M
            hi[k-1]+=hi[j]*l/M
    check(min(lo[1:]) == Q(6199,121856), 'elimination signs')
    print("Minimum elimination coefficient lower bound:", min(lo[1:]))
    low=high=Q(0)
    for j,c in enumerate(S,1):
        if j in prices:
            b=active(S[:j],prices[j])
            b+=sum(Q(l,M)*(bounds[k-1]-bounds[k]) for k,l in prices[j])
        else:
            b=r['stage_bound'](S[:j],P)
        p,q=r['log2_bounds'](Q(D,c))
        check(0<b<=bounds[-1], 'computed order')
        low+=(bounds[-1]-b)*p
        high+=(bounds[-1]-b)*q
        bounds.append(b)
    a,c=r['log2_bounds'](1/b)
    x,y=r['basic']['ln_bounds'](Q(2))
    low+=b*(a+1/y)
    high+=b*(c+1/x)
    check(Q('1.207113510829') < low <= high < Q('1.207113510830'), 'upper certificate')
    print('Simultaneous price stages, charges:',len(prices),sum(map(len,prices.values())))
    print('Upper estimate in 10^-12 bits:', int(low*10**12),int(high*10**12)+1)


def manuscript():
    doc=(Path(__file__).resolve().parents[1]/'main.tex').read_text(encoding='utf-8')
    doc=re.sub(r'\s+','',doc).replace(r'\\','')
    triples=','.join(f'({j},{k},{l})' for j in prices for k,l in prices[j])
    for mark in (r'\label{eq:fourth}1.079333328515\lec_*<1.207113510830.',
                 r'\frac{1066692858174+12640470341}{10^{12}}=1.079333328515',
                 r'\lfloor9\cdot2378692045/32\rfloor=16211288277',
                 r'\left\lfloorP^{*}_{180}(1)/4^{180}\right\rfloor=12640470341',
                 '6199/121856', triples, r"1.207113510829<U''<1.207113510830"):
        check(doc.count(mark)==1, "manuscript mismatch: "+mark)
    print("Combined certificates and all 31 price entries agree with the manuscript.")


if __name__=='__main__':
    lower()
    upper()
    manuscript()
