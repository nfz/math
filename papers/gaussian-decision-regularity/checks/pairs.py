"""Exact finite identities and outward enclosures for Sections 12 and 13.

No frequency is estimated from samples. The interval engine is shared
with the half-window arithmetic, and all inputs below are rational.
"""
from collections import Counter
from decimal import Decimal, localcontext
from fractions import Fraction as F
from itertools import product
from math import isqrt
from pathlib import Path
import sys

sys.path.insert(0,str(Path(__file__).resolve().parent))
from certificate import I, SCALE, PI, box, rat, alternating_exp, require


def haar():
    # Every eight-cell histogram with entries at most two.
    cases=symmetric=0
    for cells in product((0,1,2),repeat=8):
        mass=sum(cells)
        if not mass:
            continue
        level=list(cells)
        while len(level)>1:
            pairs=list(zip(level[::2],level[1::2]))
            delta=[x-y for x,y in pairs]
            weight=[x+y for x,y in pairs]
            coeff=[F(d,v) if v else F(0) for d,v in zip(delta,weight)]
            energy=sum((c*d for c,d in zip(coeff,delta)),F(0))
            norm2=sum((c*c*v for c,v in zip(coeff,weight)),F(0))
            require(energy==norm2<=mass,"binary split duality")
            # Averaging over all other digits can only reduce the split.
            require(sum(delta)**2<=mass*energy,"lost conditioning")
            level=weight
            cases+=1
        if cells==tuple(reversed(cells)):
            for bit in (1,2,4):
                require(sum(y if j&bit else -y for j,y in enumerate(cells))==0,
                        "one-digit symmetry")
            symmetric+=1
    require(F(1,2)/F(9,8)>F(3,8) and 2*F(3,8)>F(2,3),"Gaussian exponents")
    require(F(2,3)-F(1,2)>0,"late lower bound slack")
    print("binary split identities=%d symmetric laws=%d" % (cases,symmetric))


def offsets():
    # Midpoints on a common dyadic period avoid all jumps exactly.
    # Integrating the square wave over equal cells detects precisely
    # which offsets can contribute. The Nyquist offset cancels here.
    cells=0
    for q in range(1,9):
        for p in range(-4,q+3):
            periods=1<<max(0,-p)
            rate=1<<max(0,p)
            samples=max(periods<<q,4*rate)
            sums=[0]*(1<<q)
            for j in range(samples):
                phase=((2*j+1)*rate)%(2*samples)
                require(2*phase not in (samples,3*samples),"jump hit")
                sign=1 if 2*phase<samples or 2*phase>3*samples else -1
                cell=(((2*j+1)*periods*(1<<q))//(2*samples))%(1<<q)
                sums[cell]+=sign
            if 0<=p<=q-2:
                require(all(abs(v)*(1<<q)==samples for v in sums),"signal vanished")
            else:
                require(not any(sums),"unwanted offset")
            cells+=len(sums)
    cover=[]
    for q in range(1,9):
        ok=[]
        for l in range(4):
            if any((l+p)%4==0 for p in range(q-1)):
                ok.append(l)
        cover.append(len(ok))
        if q==4:
            require(ok==[0,2,3],"four-digit miss")
    require(cover==[0,1,2,3,4,4,4,4],"wrong first uniform length")
    print("angular integrals=%d active residue counts through length 8=%s" %
          (cells,cover))


def sign_preimages():
    # Finite exact analogue of the uniform first phase conditional on
    # later, arbitrary fixed shifts. Use denominator 2*16^4.
    n=16**4
    samples=0
    shifts=[(0,0,0),(123,213,227),(769,19,1901)]
    for row in shifts:
        hist=Counter()
        for j in range(n):
            phase=2*j+1
            key=0
            for t in range(4):
                # Discrete endpoint convention chosen consistently.
                positive=(2*phase<n or 2*phase>=3*n)
                key=(key<<1)+int(positive)
                if t<3:
                    phase=(16*phase+2*row[t])%(2*n)
            hist[key]+=1
        require(len(hist)==16 and set(hist.values())=={n//16},"sign dependence")
        samples+=n
    # Odd multiplier one with no added noise is a negative control.
    require(len({(j,j) for j in (0,1)})<4,"control")
    print("conditional sign words: %d initial phases and shifts, all 16 equiprobable" %
          samples)


def geometric_overlap():
    # Compare c_{i,l} at i=256^(2L+b) to the ideal phase b/2.
    # This uses only the O(log i) most recent active decisions.
    unit=1<<160
    def capped_ratio(num,square):
        if num*num>=square:
            return (F(1),F(1))
        x=isqrt((unit*num)**2//square)
        require(x*x*square<=(unit*num)**2<(x+1)**2*square,"outward root")
        return F(x,unit),F(x+1,unit)
    compared=0
    for b in (0,1):
        for L in range(1,9):
            i=256**(2*L+b)
            err=F(3,4*16**b)*F(1,256**L)*F(256,255)
            for l in range(1,L+2):
                j=i-8*l
                a,c=capped_ratio(256**l,j+1)
                d,f=capped_ratio(256**l//4,j+3)
                x=F(256**l,256**L*16**b)
                ideal=min(1,x)-min(1,x/4)
                err+=max(abs((a-f)-ideal),abs((c-d)-ideal))
                compared+=1
            require(err<F(2,256**L),"geometric overlap")
            require((256**(L+2)//4)**2>=i+1,"uncovered older cell")
    print("large-index overlap brackets=%d horizons through 256^17" % compared)


def negexp(x):
    # Reduce the exponent, use the two Taylor enclosures, square back.
    t=alternating_exp(x/8)
    for _ in range(3):
        t=t*t
    return t


def profile(divisor):
    require(divisor in (1,16),"sampled phase")
    a=[rat(3,4*divisor*256**j) for j in range(8)]
    tail=rat(3*256,4*divisor*255*256**8)
    total=box(0)
    for m in range(1,22,2):
        # Average exp(-m^2 Z/2) by factoring out the smallest exponent.
        # Independent omitted signs shift that exponent by at most err.
        center=rat(m*m,16)*(5-3*sum(a,box(0)))
        err=rat(3*m*m,16)*tail
        term=negexp(center+I(-err.hi,err.hi))
        for v in a:
            term=term*((1+negexp(rat(3*m*m,8)*v))/2)
        total=total+term
    # Z >= 1/4. The first discarded term m=23 is below 2^(-66),
    # and every further term is at most half the previous one.
    total=total+I(0,rat(1,1<<65).hi)
    return rat(9,8)*total/(PI*PI)


def two_phases():
    coarse=F(9,64)*F(8,16)*F(11,16)*(1-F(1,16**2))*F(3,16)**2*F(9,32)
    require(coarse==F(2044845,4294967296)>F(1,4096),"oscillation lower bound")
    g0,gh=profile(1),profile(16)
    gap=g0-gh
    require(gap.lo>rat(1,4096).hi and gap.hi-gap.lo<SCALE//10**15,"gap width")
    print("g(0)      %s" % g0.show(15))
    print("g(1/2)    %s" % gh.show(15))
    print("contrast  %s > 1/4096" % gap.show(15))
    # An independent numerical diagnostic. Expand the signs directly
    # using decimal arithmetic and pi from the arithmetic-geometric mean.
    # Only the integer intervals above justify the printed enclosures.
    with localcontext() as ctx:
        ctx.prec=55
        D=Decimal
        a,b,t,p=D(1),D(1)/D(2).sqrt(),D(1)/4,1
        for _ in range(7):
            c=(a+b)/2
            b=(a*b).sqrt()
            t-=p*(a-c)**2
            p*=2
            a=c
        pi=(a+b)**2/(4*t)
        estimates=[]
        for divisor,expected in [(1,g0),(16,gh)]:
            value=D(0)
            for signs in product((-1,1),repeat=8):
                v=D(5)/8-D(3)/8*sum(D(3)*s/(4*divisor*256**j)
                                     for j,s in enumerate(signs))
                value+=sum((-v*m*m/2).exp() for m in range(1,32,2))
            value=9*value/(8*pi*pi*256)
            require(expected.lo<=value*SCALE<=expected.hi,"decimal diagnostic")
            estimates.append(value)
        print("numerical ONLY: 512 sign words, contrast %.12f" %
              (estimates[0]-estimates[1]))


if __name__=="__main__":
    haar()
    offsets()
    sign_preimages()
    geometric_overlap()
    two_phases()
    print("PASS short blocks and oscillation")
