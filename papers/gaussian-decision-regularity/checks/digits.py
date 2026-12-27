"""Finite exact checks for the binary-block observation in main.tex.

These computations concern frequencies, rounding, and inequalities. They
do not simulate a limiting distribution or prove a convergence assertion.
"""
from fractions import Fraction as F
from itertools import product


def check(ok,msg):
    if not ok:
        raise ArithmeticError(msg)


def exact_blocks():
    # Summing the characters at the 2^q points gives 0 unless the
    # integer frequency vanishes modulo 2^q. Check every signed subset.
    signed=orthogonal=highest=0
    for q in range(1,11):
        size=1<<q
        for coeff in product((-1,0,1),repeat=q):
            if not any(coeff):
                continue
            frequency=sum(v<<j for j,v in enumerate(coeff))
            check(frequency%size!=0 and abs(frequency)<size,"grid alias")
            signed+=1
        for i,j in product(range(q),repeat=2):
            twice_mean=int(((1<<i)+(1<<j))%size==0)+int(((1<<i)-(1<<j))%size==0)
            check(twice_mean==(0 if i!=j else (2 if i==q-1 else 1)),
                  "wrong diagonal at Nyquist")
            orthogonal+=1
        highest+=1
    # Negative control. Including the first unobserved frequency aliases
    # it to a constant. Including a lower one needs the discarded prefix.
    check((1<<10)%1024==0 and ((1<<4)%32)!=0,"bad endpoints not detected")
    print("signed nonzero residues=%d grid products=%d Nyquist cases=%d" %
          (signed,orthogonal,highest))


def signed_rounding():
    # Work in units x/(2*pi) = z/2^depth, with signed z including knots.
    depth=10
    cases=phases=neg=0
    for skip in range(5):
        for end in range(skip+1,9):
            width=1<<(end-skip)
            step=1<<(depth-end)
            for z in range(-2048,2049,3):
                full=z//step
                block=full%width
                direct=(z%(1<<(depth-skip)))//step
                check(block==direct, "signed floor or digit order")
                tail=z-full*step
                check(0<=tail<step and abs(2*tail-step)<=step,"midpoint error")
                # The missing prefix contributes an integer number of turns
                # at every frequency in the block, including its first one.
                for index in range(skip,end):
                    integer_shift=(full-block)*step*(1<<index)
                    check(integer_shift%(1<<depth)==0, "prefix needed")
                    phases+=1
                for shift in (-step-1,-1,0,1,step+1):
                    other=(z+shift)//step
                    residual=other-full
                    check((other%width-residual)%width==block, "carry reconstruction")
                    check(abs(residual)*step<=abs(shift)+step*(residual!=0), "rounding norm")
                    neg+=int(shift<0 and (other%width)>block)
                    cases+=1
    check(neg>0,"no negative carry across zero")
    print("signed shifts=%d negative wraps=%d prefix erasures=%d" % (cases,neg,phases))


def certificate():
    # Only inequalities pi < 4, exp(1)>2, exp(-x)>=1-x, and
    # cos(x)>=1-x*x/2 are used for the transcendental comparisons.
    var=F(5,8)*F(255,256)
    check(F(1,2)<var<F(5,8), "initial variance")
    check(2*4*var<5 and F(4,9)**2*5<1, "small-ball normalization")
    check(F(1,64)**2/(2*var)<F(1,4096) and 1-F(1,4096)>F(63,64),
          "small-ball exponent")
    probability=2*F(1,64)*F(4,9)*F(63,64)
    check(probability==F(7,512),"central mass")
    check(1-(16*F(1,64))**2/2==F(31,32),"cosine bound")
    check((F(1,3)-F(1,4))**2>F(1,16*11),"paired weight")
    check(2*F(5,32)==F(5,16),"split exponential")
    gain=(1-F(5,32))**2*F(31,32)*F(3,16)*F(1,4)*probability
    tail=F(3,16)*F(1,4)*F(1,255)
    signal=gain-tail
    check(signal==F(23561999,91268055040)>F(1,4096),"frequency bound")
    # Midpoint cosines pair off by a half turn exactly, without using
    # floating point evaluations or assuming an unbiased finite law.
    size=1<<16
    for j in range(size//2):
        check((2*(j+size//2)+1)-(2*j+1)==size,"half-turn pairing")
    eps=F(4,size)
    fair=(signal-eps)/2
    delayed=(signal-2*eps-F(1,65536))/2
    check(fair>F(3,32768) and delayed>F(7,131072),"finite event gaps")
    print("switch law: E cos(16 X) >= %s > 1/4096" % signal)
    print("digits 5..20: 32768 opposite pairs, TV > 3/32768 vs fair, > 7/131072 vs half delay")


def padded():
    # Squared ratio moment for N(0,v) against N(0,1) has square
    # 1/(v*(2-v)). Here v lies in [1,5/4], including the upper edge.
    count=0
    for i in range(65):
        x=F(i,256)
        v=1+x
        square=1/(v*(2-v))
        check(square==1/(1-x*x) and square<=1+2*x*x, "moment bound")
        count+=1
    # Negative control. A small difference in real position need not
    # imply a small ordinary difference of *reduced* block indices.
    for q in range(2,21):
        n=1<<q
        before,after=-1,0
        check(abs((before%n)-(after%n))==n-1 and after-before==1,"residual")
    # Exact pairing of the interval indices used by the variance clock.
    frames=0
    for l in range(1,25):
        for k in range(l+1,33):
            for pad in range(1,l+1):
                start=2*(l-pad)
                steps=2*(k-l+2*pad)
                check(start+steps==2*(k+pad),"clock endpoint")
                check((1<<start)*(1<<steps)==4**(k+pad),"variance ratio")
                frames+=1
    print("clock ratio bounds=%d padded windows=%d" % (count,frames))


def two_draws():
    # Conditional on the sum through u8, the second part is normal.
    # Squaring the crossing condition v_10 < u_12 uses 11 < 16.
    check(11<4**2, "affected interval not completed")
    first=F(5,8)*(1-F(1,256))
    last=F(5,8)*(F(1,256)-F(1,4096))
    delta=F(3,8*256)
    check((first,last,delta)==(F(1275,2048),F(75,32768),F(3,2048)),
          "prefix regrouping")
    check(16**2*last==F(75,128) and 16**2*delta==F(3,8),"angular variances")
    check(F(75,128)-F(3,8)*F(1,3)==F(59,128),"minimum variance")
    gain=F(27,32)**2*F(31,32)*F(3,64)*F(7,512)
    check((gain-F(1,16384))/2>F(3,16384),"finite sixteen-digit bound")
    # e > 8/3 by the positive tail of the exponential series.
    check(1+1+F(1,2)+F(1,6)==F(8,3),"elementary e lower bound")
    r=F(3,8)
    check(9*F(59,256)>2 and 25*F(59,256)>5 and
          24*F(59,256)>5 and F(7,5)*r**5<F(1,2),"odd frequency tail")
    derivative=(F(31,32)*(1-F(75,256))-3*r**2-10*r**5)/2
    check(derivative==F(3095,32768)>F(1,12),"positive mean derivative")
    check(F(7,512)*F(3,32)*F(1,12)==F(7,65536),"pair bias")
    print("two draws: derivative > 1/12, pair bias > 7/65536, 16-bit TV > 3/16384")


if __name__=="__main__":
    exact_blocks()
    signed_rounding()
    certificate()
    two_draws()
    padded()
    print("PASS digit checks")
