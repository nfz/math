"""Cumulative counts, exact and rounded. Only integer or rational checks."""
from bisect import bisect_right
from fractions import Fraction as Q
from functools import lru_cache
from itertools import accumulate, combinations_with_replacement
from pathlib import Path
from runpy import run_path
import re

old=run_path(str(Path(__file__).resolve().with_name('critical.py')))
check=old['check']


def covers(x,y):
    return all(a>=b for a,b in zip(x,y))


def maximal(rows):
    # A later vector cannot dominate an earlier one in this order.
    front=[]
    for x in sorted(set(rows),reverse=True):
        if not any(covers(y,x) for y in front):
            front.append(x)
    return tuple(front)


def counts(x):
    return tuple(a-b for a,b in zip(x,(0,)+x))


def frontier(sizes,theta):
    """sizes and u are measured in the same units, sizes decreasing."""
    check(0<=theta<=1 and sizes[-1]>0 and tuple(sorted(sizes,reverse=True))==sizes,
          "grid parameters")
    grid=[0]

    def add(A,B):
        return maximal(tuple(i+j for i,j in zip(x,y)) for x in A for y in B)

    @lru_cache(None)
    def visit(j,u):
        top=int((2**j*u)//sizes[-1])
        while grid[-1]<=top:
            grid.append(int((1+theta)*grid[-1])+1)
        if j==0:
            return maximal(x for x in combinations_with_replacement(
                grid[:bisect_right(grid,top)],len(sizes))
                if sum(a*m for a,m in zip(sizes,counts(x)))<=u)
        fair=visit(j-1,u)
        A=add(fair,fair)
        B=add(visit(j-1,u/2),visit(j-1,3*u/2))
        return maximal(tuple(grid[bisect_right(grid,min(i,k))-1]
                             for i,k in zip(x,y)) for x in A for y in B)
    return visit


def cuts(front):
    out=set()
    for x in front:
        m=counts(x)
        for end in range(len(m)+1):
            out.add(m[:end]+(0,)*(len(m)-end))
    return out


def experiments():
    for sizes in ((4,2,1),(4,3,2),(3,2)):
        u=Q(4)
        visit=frontier(sizes,Q(0))
        theta=Q(1,4)
        rounded=frontier(sizes,theta)
        for j in range(4):
            full=old['counts'](j,u,sizes)
            raw={tuple(accumulate(v)) for v in full}
            exact=visit(j,u)
            thin=rounded(j,u)
            check(set(exact)<=raw and set(thin)<=raw,"feasibility")
            check(all(any(covers(x,y) for x in exact) for y in raw),"coverage")
            check(all(any(covers(tuple(v*(1+theta)**(j+1) for v in x),y)
                          for x in thin) for y in raw),"rounded coverage")
            reduced=cuts(exact)
            check(reduced<=full,"cut feasibility")
            # Compare arbitrary decreasing positive weights followed by
            # negative ones, including the all-positive/all-negative cases.
            for k in range(len(sizes)+1):
                def score(m):
                    return sum(v*(2*(k-i)-1) for i,v in enumerate(m))
                check(max(map(score,full))==max(map(score,reduced)),"signed objective")
            if sizes==(4,2,1):
                print('j, full, maximal, with cuts, rounded maximal:',
                      j,len(raw),len(exact),len(reduced),len(thin))
                if j==2:
                    check((2,2,4) in reduced,"optimum retained")
    print('Exact and rounded dominance and truncations verified on 12 instances.')


def counterexample():
    sizes=(8,1)
    v=frontier(sizes,Q(0))(1,Q(8))
    check(set(v)=={(1,9),(0,16)},'one-step frontier')
    full=old['counts'](1,Q(8),sizes)
    check(full=={(0,i) for i in range(17)}|{(1,i) for i in range(9)},'one-step bins')
    check(cuts(v)=={(0,0),(0,16),(1,8),(1,0)},'one-step cuts')
    low,high=old['logarithm'](Q(2))
    check((1+high)/2 < min(1,3*low/2),'strict cost decrease')
    print('One use, sizes 1 and 1/8: truncation beats both maximal profiles.')


def partition_tests():
    # Products compare the inequalities of Section 9 without approximating ln.
    @lru_cache(None)
    def parts(n,k):
        if n==0:
            return ((),)
        return tuple((i,)+p for i in range(1,min(n,k)+1) for p in parts(n-i,i))

    n=20
    seen=0
    for a in (1,3,7,10):
        B=Q(n,a)**a*Q(n,n-a)**(n-a)  # exp(n H(a/n))
        for p in parts(n,n):
            H=Q(1)
            A=Q(1)
            for i in p:
                H*=Q(n,i)**i
                A*=Q(n,max(i,a))**i
                if n-a<i<n:
                    A*=Q(a,n-i)**(n-i)
            k=p[0]
            # Q-price total equals binary entropy of the largest
            # part above the cutoff, or H(a/n) below it.
            C=Q(n,k)**k*Q(n,n-k)**(n-k) if n-a<k<n else (1 if k==n else B)
            check(A<=H and C<=H,'partition prices')
            seen+=1
    print('Both entropy prices checked on',seen,'partition and cutoff pairs.')


def manuscript():
    text=(Path(__file__).resolve().parents[1]/'main.tex').read_text(encoding='utf-8')
    text=re.sub(r'\s+','',text)
    for item in (r'\label{eq:strict-curve}',r'\label{eq:second-order}',
                 r'\label{eq:rank-rounding}',r'\label{eq:rank-work}',r'J_A((1/2,0))=(1+\ln2)/2'):
        check(item in text, 'missing manuscript item '+item)


if __name__=='__main__':
    experiments()
    counterexample()
    partition_tests()
    manuscript()
