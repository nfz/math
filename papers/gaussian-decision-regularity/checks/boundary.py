"""Boundary checks for the hypotheses of the manuscript."""
from fractions import Fraction as F


def check(ok):
    if not ok:
        raise ArithmeticError("boundary control failed")


# Feedback on (1-2 h_m, 1-h_m] only, h_m=2^(-2(m^2+2)).
# The bit window can miss a preceding band with a large undecided fraction.
last=F(1)
for m in (10,12,16,20):
    left,nxt=m*m+2,(m+1)**2+2
    start=2*left
    check(start+32<=2*nxt-1)
    upper=sum(F(1,2**(2*nxt-1-j))**2 for j in range(start,start+32))
    check(upper<last and upper<F(1,2**(2*(2*nxt-start-32)-1)))
    last=upper
# Baseline 5/8, switched by +/- 3/8 according to sign(cos).
# exp(-5/8) sinh(3/16)/2 > (1-5/8)(3/16)/2 and pi < 4.
tv=((1-F(5,8))*F(3,16)/2-F(4,2**16))/2
check(tv==F(575,32768))
print("PASS sparse bands | 4 shrinking energy bounds, 16-bit TV >",tv)
# For fixed start and X ~ N(0,1/4), the first two bits of {X/(2*pi)}
# agree on |X| < pi/2. Chebyshev and pi > 3 suffice.
check(1-F(1,9)-F(1,2)>F(3,8))
def active(start,n):
    return any(t%4==0 for t in range(start,start+n-1))
check(all(active(j,5) for j in range(4)) and not active(1,4))
print("PASS fixed-start control | TV > 3/8, four pair-start residues require five digits")
