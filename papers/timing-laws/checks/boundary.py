"""Boundary checks for the hypotheses of the manuscript."""
from fractions import Fraction as F
from itertools import product


def check(ok):
    if not ok:
        raise ArithmeticError("boundary control failed")


def energy(xs, block):
    return sum(F(sum(xs[j:j+block]), block)**2 * F(block, len(xs))
               for j in range(0, len(xs), block))


for q in product((0, 1), repeat=8):
    e = [energy(q, size) for size in (8, 4, 2, 1)]
    check(e == sorted(e))
# Reverse the required refinement with two deterministic variances.
rhs=2*(energy([0,1],2)-energy([0,1],1))+2*F(1,100)*2**2
check(rhs==-F(21,50))
print("PASS nested grids | 256 cases, reverse-refinement right side",rhs)
# Even a vanishing delay across an atom changes a fixed rectangle.
for n in (8,16,32,64):
    ts = [F(j,n) for j in range(n//2+1,n+1)]
    s=F(1,2)
    moved=[min(t,s+F(1,n)) for t in ts]
    check(sum(x <= s for x in moved)==0 and F(len(ts),n)==s)
    right=s+F(1,4)
    check([x<=right<t for x,t in zip(moved,ts)]==[s<=right<t for t in ts])
print("PASS timing atom | right-shifted knot retains the limiting rectangle")
# Crossing zero can occur without hitting it at an observation time.
values=[[F(-1,2)+sum(p[:j]) for j in (1,2,3)] for p in product((-1,1),repeat=3)]
check(sum(max(v)>=0 for v in values)==5 and not any(0 in v for v in values))
print("PASS stopping | 5 of 8 paths cross the barrier, none hits it exactly")
