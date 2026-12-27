"""Finite checks of the one-policy estimates in main.tex, Section 10.

No random draws. The rate intervals, coverings and conditional covariance
comparisons are checked in integer units or exact rational arithmetic.
"""
from fractions import Fraction as F
from itertools import product
from math import isqrt
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parent))
from reserve import I, U, P, add, sub, mul, scale, psd, pinv, conditional


def check(ok, msg):
    if not ok:
        raise ArithmeticError(msg)


def selected(weights, spacing):
    # The weights are integers in units of 1/16. The upper endpoint
    # 2^(-l) is in tier l, including at a power of two.
    out = []
    for bottom,top in ((8,16),(4,8),(2,4),(1,2),(0,1)):
        for j,w in enumerate(weights):
            if j and bottom<w<=top and all(abs(2*j-i)>=spacing for i in out):
                out.append(2*j)
    return sorted(out)


def windows():
    n = 12
    unit = 16*(1<<n)
    count = words = missed = 0
    for raw in product((0,1,3,7,12),repeat=n//2):
        # Put as much of the paired weight into the first band as fits.
        # Immediate decisions on a portion of each band realize these
        # schedules. All unallocated decisions are made at time zero.
        d = []
        for v in raw:
            d.extend([min(8,v), 2*max(0,v-8)])
        r = [0]*(n+1)
        for j in range(n-1,-1,-1):
            r[j] = d[j]*(1<<n)+r[j+1]//2
            check(r[j]<=unit, "not a timing law")
        w = [0]*n
        for j in range(0,n,2):
            w[j] = raw[j//2]*(1<<n)
            check(r[j]==w[j]+r[j+2]//4, "pair identity")
        spacing = 4 if raw[0]%2 else 8
        keep = selected(raw,spacing)
        check(all(y-x>=spacing for x,y in zip(keep,keep[1:])), "spacing")
        for j in range(2,n,2):
            if w[j]:
                check(any(abs(i-j)<spacing and 2*w[i]>=w[j] for i in keep),
                      "uncovered positive weight")
        missed += int(any(w[2:]) and not any(w[8::8]))
        # Every window, including those starting at odd indices.
        for m in range(n):
            remainder = max(r[max(0,m-1):])
            J1=J2=R1=R2=W1=W2=0
            for j in range(m,n):
                R1 += r[j]
                R2 += r[j]**2
                W1 += w[j]
                W2 += w[j]**2
                if j in keep:
                    J1 += w[j]
                    J2 += w[j]**2
                L = 2*spacing-1
                check(J1<=W1<=R1 and J2<=W2<=R2, "one-sided")
                check(W1<=2*L*J1+(2*spacing+1)*remainder, "linear cover")
                check(W2<=4*L*J2+(2*spacing+1)*remainder**2, "square cover")
                # Sum the inverse kernel (1,1/4,...) and its remainder.
                # Odd ratios cost at most twice the preceding even ratio.
                check(R1<=4*W1+2*remainder, "inverse l1")
                check(9*R2<=160*W2+15*remainder**2, "inverse l2")
                count += 1
        words += 1
    check(missed>0 and words==15625 and count==1218750, "window count")
    print("paired profiles=%d windows=%d fixed residue misses=%d" %
          (words,count,missed))


def bridges():
    # The matrices have equal trace and are not ordered. Dimension two.
    A,B = [scale(add(I,x),F(1,2)) for x in (U,P)]
    E = sub(A,B)
    check(mul(A,B)!=mul(B,A) and not psd(E) and not psd(scale(E,-1)),
          "need a noncommuting unordered segment")
    interior = [add(B,scale(E,F(j,64))) for j in range(48,57)]
    Q0 = interior[4]
    check(E[3]<0 and Q0[3]>0, "chosen scalar direction")
    for matrix in interior:
        ratio = mul(pinv(matrix),E)
        check(ratio[0]+ratio[3]<0, "wrong peak orientation")
    pairs = 0
    for a,b in product(interior,repeat=2):
        for gap in (8,9,12):
            W = scale(b,F(1,1<<gap))
            conditional(a,W)
            D = sub(W,mul(mul(W,pinv(a)),W))
            check(psd(sub(D,scale(W,F(1,2)))) and psd(sub(W,D)), "bridge ratio")
            pairs += 1
    # The scalar choices M=4, B=3, K=8, C_0=2 give these bounds.
    K,M,B0,C0 = 8,4,3,2
    check(1+F(2*C0*16*B0,1<<K)<=B0, "pre-check second moment")
    mass = F(1)
    for j in range(1,257):
        loss = F(B0,M**2*(1+j)**2)
        check(loss<=F(1,2), "excessive selection loss")
        mass *= 1-loss
        check(mass>=F(13,16), "loss product")
    # Negative control. Repeating the same recurrence with no spacing
    # would not establish the uniform pre-check moment bound.
    check(1+F(2*C0*16*B0,2)>B0, "spacing control")
    print("noncommuting segment pairs=%d survival factors=256" % pairs)


def paired_cells():
    n=64
    bits=96
    # Bracket the remaining output lengths using integer square roots.
    end = []
    for j in range(n+1):
        t = isqrt((1<<(2*bits))//(1+j))
        check(t*t*(1+j)<=1<<(2*bits)<(t+1)**2*(1+j), "sqrt bracket")
        end.append((t<<(n-j),(t+1)<<(n-j)))
    indices = list(range(8,n,8))
    rows=[]
    for i in range(n):
        length = 1<<(bits+n-i-1)
        row=[]
        for j in indices:
            lo=max(0,min(2*length,end[j][0])-max(length,end[j+2][1]))
            hi=max(0,min(2*length,end[j][1])-max(length,end[j+2][0]))
            check(0<=lo<=hi and (j<=i or not hi), "noncausal decision")
            row.append((lo,hi))
        check(sum(v for _,v in row)<=length, "overlap")
        rows.append((length,row))
    for k,j in enumerate(indices):
        lo,hi=[sum(row[k][s] for _,row in rows) for s in (0,1)]
        check(lo<=end[j][0]-end[j+2][1]<=end[j][1]-end[j+2][0]<=hi,
              "missing paired mass")
    cases = 0
    # Each central decision may lower the variance or keep the default.
    # At and after exit either endpoint is available. Test their superset.
    for signs in product((-1,0,1),repeat=len(indices)):
        for length,row in rows:
            low=5*length-3*sum(hi if v==1 else -lo if v==-1 else 0
                                 for (lo,hi),v in zip(row,signs))
            high=5*length-3*sum(lo if v==1 else -hi if v==-1 else 0
                                  for (lo,hi),v in zip(row,signs))
            check(2*length<=low<=high<=8*length, "paired variance")
            cases+=1
    check(cases==139968,"paired counts")
    print("explicit switch: %d paired variance checks" % cases)


if __name__=="__main__":
    windows()
    bridges()
    paired_cells()
    print("PASS single policy")
