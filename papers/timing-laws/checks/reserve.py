"""Exact time and matrix checks for both reserve arguments.

Dates are numbers of earlier draws visible. The matrix operations are
rational 2-by-2 calculations, including noncommuting and singular examples.
"""
from fractions import Fraction as F
from itertools import product


def require(ok,msg):
    if not ok:
        raise ArithmeticError(msg)


def add(x,y):
    return tuple(a+b for a,b in zip(x,y))


def scale(x,v):
    return tuple(a*v for a in x)


def sub(x,y):
    return add(x,scale(y,-1))


def mul(x,y):
    a,b,c,d=x
    e,f,g,h=y
    return a*e+b*g,a*f+b*h,c*e+d*g,c*f+d*h


ZERO=(F(0),)*4
I=(F(1),F(0),F(0),F(1))
R=scale(I,F(1,2))
U=(F(1),F(0),F(0),F(0))
V=sub(I,U)
P=scale((9,12,12,16),F(1,25))
Q=sub(I,P)


def determinant(x):
    a,b,c,d=x
    return a*d-b*c


def psd(x):
    a,b,c,d=x
    return b==c and min(a,d,determinant(x))>=0


def pinv(x):
    a,b,c,d=x
    if determinant(x):
        return scale((d,-b,-c,a),1/determinant(x))
    if a+d:
        return scale(x,1/(a+d)**2)
    return ZERO


def conditional(reserve,take):
    left=sub(reserve,take)
    require(psd(reserve) and psd(take) and psd(left),"invalid covariance")
    # The conditional draw is take*pinv(reserve)*X + independent noise.
    weight=mul(take,pinv(reserve))
    noise=sub(take,mul(weight,take))
    require(psd(noise),"conditional noise")
    require(mul(weight,reserve)==take,"range inclusion")
    require(mul(weight,left)==noise,"cross covariance")
    other=mul(left,pinv(reserve))
    require(add(mul(other,left),noise)==left,"unused part")


def gaussian():
    require(mul(U,P)!=mul(P,U),"noncommutativity example lost")
    lists=[(R,2,(U,V,P,Q)),(U,1,(ZERO,U,scale(U,F(1,2)))),
           (R,F(3,2),tuple(scale(add(R,A),F(1,2)) for A in (U,V,P)))]
    steps=cases=0
    for base,rho,actions in lists:
        require(all(psd(sub(scale(base,rho),A)) for A in actions),"domination")
        for D in range(1,4):
            C=-((-F(D*rho))//1)
            # The virtual prefix has four steps. At real time C+k-D,
            # simulate virtual output k. The last D physical draws then
            # complete the reserve.
            for word in product(actions,repeat=4):
                balance=ZERO
                issued=0
                stream=(base,)*C+word
                for i,matrix in enumerate(stream,1):
                    balance=add(balance,matrix)
                    k=i-(C-D)
                    if 1<=k<=4:
                        require(i==C+k-D,"wrong cut")
                        conditional(balance,word[k-1])
                        balance=sub(balance,word[k-1])
                        issued += 1
                        steps += 1
                require(issued==4 and balance==scale(base,C),"reserve failed")
                cases += 1
    print("rational Gaussian reserves: words=%d splits=%d"% (cases,steps))


def discrete():
    words=positions=0
    for r in (2,3):
        for D in (1,2,3):
            for A in (0,1,3):
                B=A+D
                for word in product(range(r),repeat=6):
                    actual=tuple(range(r))*D+word
                    for j in range(6):
                        k=max(0,j-A)
                        seen=actual[:max(0,r*D+j-B)]
                        require(all(seen.count(a)>=word[:k].count(a) for a in range(r)),
                                ("insufficient reserve",r,D,A,word,j))
                        positions+=1
                    require(all(actual.count(a)-word.count(a)==D for a in range(r)),
                            "unused count")
                    words += 1
    print("discrete round-robin reserves: words=%d choices=%d"%(words,positions))


if __name__ == "__main__":
    gaussian()
    discrete()
    print("PASS covariance and discrete reserves")
