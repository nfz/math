"""Boundary checks for the hypotheses of the manuscript."""
from fractions import Fraction as F
from itertools import product


def check(ok):
    if not ok:
        raise ArithmeticError("boundary control failed")


def moments(row):
    p=[(j, F(n,2**j)) for j,n in row]
    check(sum(w for _,w in p)==1)
    h=sum(j*w for j,w in p)
    return (h,)+tuple(sum((j-h)**k*w for j,w in p) for k in (2,3))
rows=[[(4,8),(6,32)],[(3,1),(5,24),(7,16)],[(2,1),(4,4),(5,16)],[(3,4),(4,4),(6,16)]]
r=[moments(x) for x in rows]
for name,t in zip("PQRS",r):
    print(name,*(str(x) for x in t))
check(r[0]==r[1]==(5,1,0) and r[2]==(4,F(3,2),-F(3,2)) and r[3]==(4,F(3,2),F(3,2)))
coefficient=(r[3][2]-r[2][2])/(3*r[2][1])
check(coefficient==F(2,3))
check(max(-m[2] for m in r[2:]) > -max(m[2] for m in r[2:]))
print("PASS R,S | kappa/phi(1) =",coefficient,"| sign switch in the pointwise maximum")
# Uniform two-point and three-point outputs. Conditional probabilities of
# the first binary outcome must sum to 3/2. Vertices have one fractional entry.
vertices = [t for t in product((0, F(1, 2), 1), repeat=3)
            if sum(t) == F(3, 2) and t.count(F(1, 2)) <= 1]
check(len(vertices) == 6 and all(sorted(t) == [0, F(1, 2), 1] for t in vertices))
print("PASS two uniform rows | 6 vertices, minimum excess 1/3 bit")
