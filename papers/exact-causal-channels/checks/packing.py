"""Small-instance exact solver for (9.6) and (10.1), with rational data.

Use rational sizes in (0,1] and multipliers s*W for each row. Each returned
vertex is in mass coordinates. Direct enumeration is for small examples.
"""
from fractions import Fraction as Q
from functools import lru_cache
from itertools import combinations, product
from pathlib import Path
from runpy import run_path

critical = run_path(str(Path(__file__).resolve().with_name('critical.py')))
check, bins, counts = (critical[k] for k in ('check', 'bins', 'counts'))


def dot(a, b):
    return sum(x*y for x,y in zip(a,b))


def solve(rows):
    """Unique rational solution of a square system with augmented rows."""
    a = [list(map(Q,row)) for row in rows]
    for i in range(len(a)):
        k = next((j for j in range(i,len(a)) if a[j][i]),None)
        if k is None:
            return None
        a[k],a[i] = a[i],a[k]
        a[i] = [v/a[i][i] for v in a[i]]
        for j in range(len(a)):
            if j!=i and a[j][i]:
                a[j] = [x-a[j][i]*v for x,v in zip(a[j],a[i])]
    return tuple(r[-1] for r in a)


def maximal(points):
    return {v for v in points if not any(w!=v and all(a>=b for a,b in zip(w,v))
                                         for w in points)}


def polar(points):
    """Vertices of {p>=0: p.v<=1 for all v}. Axes must be bounded."""
    points = maximal(points)
    d = len(next(iter(points)))
    check(all(any(v[i] for v in points) for i in range(d)), "unbounded axis")
    planes = [v+(1,) for v in points]
    planes.extend(tuple(int(i==j) for i in range(d))+(0,) for j in range(d))
    out = set()
    for rows in combinations(planes,d):
        p = solve(rows)
        if p is not None and min(p,default=0)>=0 and all(dot(p,v)<=1 for v in points):
            out.add(p)
    return out


def intersection(groups):
    """Intersect downward convex hulls using the polar in the surviving axes."""
    d = len(next(iter(groups[0])))
    axes = [i for i in range(d) if all(any(v[i] for v in g) for g in groups)]
    if not axes:
        return {(Q(0),)*d}
    dual = set()
    for group in groups:
        dual.update(polar({tuple(v[i] for i in axes) for v in group}))
    return {tuple(p[axes.index(i)] if i in axes else Q(0) for i in range(d))
            for p in polar(dual)}


def vertices(n, sizes, rows):
    A = tuple(map(Q,sizes))
    check(n>=0 and A and min(A)>0 and max(A)<=1, 'sizes or horizon')
    s = len(rows[0])
    rows = tuple(tuple(map(Q,row)) for row in rows)
    check((Q(1),)*s in rows and all(len(x)==s and min(x)>0 and sum(x)==s for x in rows),
          'positive multipliers and uniform row required')

    @lru_cache(None)
    def node(j,u):
        if not j:
            atoms = {tuple(a*x for a,x in zip(A,v)) for v in bins(u,A)}
            return intersection([atoms])
        groups=[]
        for row in rows:
            children = [maximal(node(j-1,u*d)) for d in row]
            groups.append({tuple(sum(v)/s for v in zip(*paths))
                           for paths in product(*children)})
        return intersection(groups)

    return node(n,Q(1))


def interval_bits(points, sizes):
    """Bound the minimum of (9.2) in bits on the specified finite list."""
    def log_inverse(x):
        z=1/Q(x)
        p=0
        while z>=2:
            z/=2
            p+=1
        a,b=critical['logarithm'](z)
        return a+p*ln2[0],b+p*ln2[1]

    ln2=critical['logarithm'](Q(2))
    prices=[log_inverse(a) for a in sizes]
    def cost(v,i):
        r=1-sum(v)
        check(min(v)>=0 and r>=0,'invalid mass')
        return (sum(x*f[i] for x,f in zip(v,prices))+
                (r*(1+log_inverse(r)[i]) if r else 0))/ln2[1-i]
    return tuple(min(cost(v,i) for v in points) for i in (0,1))


def integer_points(n,sizes):
    A=tuple(map(Q,sizes))
    return {tuple(a*m/2**n for a,m in zip(A,v)) for v in counts(n,Q(1),A)}


if __name__=='__main__':
    fair=(1,1)
    W=(fair,(Q(1,2),Q(3,2)))
    A=(Q(3,10),Q(2,5))
    front=vertices(1,A,W)
    check((Q(9,20),Q(1,2)) in front, 'fractional vertex')
    check(max(2*x*2/A[0]+3*y*2/A[1] for x,y in front)==Q(27,2), 'relaxed optimum')
    print("Exact polytope has the fractional vertex (9/20, 1/2) in mass units.")
    A=(Q(7,8),Q(1,2))
    Wnear=(fair,(Q(7,8),Q(9,8)))
    for n in range(1,5):
        root=vertices(n,A,Wnear)
        check(root==vertices(n,A,tuple(reversed(Wnear))), "row permutation")
        # Project onto each single type and compare with independent scalar packing.
        for i,a in enumerate(A):
            @lru_cache(None)
            def units(k,u):
                if not k:
                    return int(u//a)
                return min(sum(units(k-1,u*y) for y in row) for row in Wnear)
            check(max(x[i] for x in root)==a*units(n,Q(1))/2**n, 'axis optimum')
    check(maximal(root)=={(Q(0),Q(19,32)),(Q(7,16),Q(1,4)),(Q(35,128),Q(7,16))}, 'Pareto vertices')
    lo,hi=interval_bits(root,A)
    check(Q('1.309521892')<lo<=hi<Q('1.309521893'),'finite relaxation')
    print(f"n=4, two-size relaxed objective in bits, scaled by 10^9: {int(lo*10**9)}, {int(hi*10**9)+1}")
    A=(1,Q(1,2),Q(1,4))
    lo,hi=interval_bits(integer_points(2,A),A)
    check(lo<=Q(3,4)<=hi and hi-lo<Q(1,10**24),'two-step price')
    doc=(Path(__file__).resolve().parents[1]/'main.tex').read_text(encoding='utf-8')
    check(r'1.309521892<Z_A(4,W)/\ln2<1.309521893' in doc,'finite example in paper')
    print("Eight scalar projections and the two-step integer objective verified.")
