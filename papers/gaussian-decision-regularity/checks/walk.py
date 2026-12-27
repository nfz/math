"""Finite-walk checks for Section 9 of main.tex.

No simulation and no use of a high-precision trigonometry package.
The two nontrivial sign branches at n=10,240 are separated by rational
bounds for pi. The binomial identities use exact quadratic-field pairs.
"""
from collections import Counter
from fractions import Fraction as F
from math import comb, isqrt


def require(ok, msg):
    if not ok:
        raise ArithmeticError(msg)


def horizon(n):
    L = 1
    while (L+1)*(2 << L) <= n:
        L += 1
    m = (n+(1 << L)-1) >> L
    require(L <= m <= 2*(L+1), "reserved terminal length")
    return L,m


def row_laws():
    rows = [(1,12,4,3),(4,0,16,0)]
    hist = []
    for row, target in zip(rows,(F(1,4),F(1))):
        require(sum(row)==20,"wrong table size")
        masses = [x*count for x,count in zip((4,2,1,0),row)]
        require(sum(masses)==32 and sum((j+3)*p for j,p in enumerate(masses))==128,
                "entropy or normalization")
        require(sum((j-1)**2*p for j,p in enumerate(masses)) == 32*target,"variance")
        hist.append({j-1:p//4 for j,p in enumerate(masses) if p})
    require(hist == [{-1:1,0:6,1:1},{-1:4,1:4}], "row distributions")
    return hist


def cutoff(n,j,power):
    # floor(n*v_j) for theta=power/2, using only integer comparisons.
    den = (1 << (2*j))*(j+1)**power
    a = isqrt(n*n//den)
    a += a*a*den < n*n
    require((a-1)**2*den < n*n <= a*a*den, "threshold")
    return n-a


def bands(n,power):
    L,m = horizon(n)
    output = [cutoff(n,i,0) for i in range(L+1)]
    active = [(j,cutoff(n,j,power),cutoff(n,j+1,power)) for j in range(0,L,8)]
    def even(left,right):
        return right//2-left//2
    cases = 0
    for i,(a,b) in enumerate(zip(output,output[1:])):
        overlap = [(j,max(l,a),min(u,b)) for j,l,u in active if max(l,a)<min(u,b)]
        require(len(overlap)<=1,"two active bands")
        for j,l,u in overlap:
            require(j<=i and output[j]<=l, "anticipating rule")
        # Remaining units 1-v_j have a 96-bit enclosure from integer roots.
        def bracket(j):
            C = 1 << 96
            k = isqrt((C*C)//((j+1)**power))
            return F(max(0,(C << j)-k-1),C << j),F((C << j)-k,C << j)
        left, right = 1-F(1,1<<i),1-F(1,2<<i)
        lo = hi = 0
        for j,_,_ in active:
            x,y = bracket(j),bracket(j+1)
            lo += max(0,min(right,y[0])-max(left,x[1]))
            hi += max(0,min(right,y[1])-max(left,x[0]))
        count = sum(v-u for _,u,v in overlap)
        rest = even(a,b)-sum(even(u,v) for _,u,v in overlap)
        for use_a in (0,1):
            number_a = rest+use_a*count
            variance = b-a-F(3,4)*number_a
            for w in (lo,hi):
                nominal = n*(F(5,8)*(right-left-w) + (1-F(3,4)*use_a)*w)
                require(abs(variance-nominal)<4, "rounding cost")
            cases += 1
    return cases


def exact_distribution(n,sequence,rows):
    # Polynomial convolution for each prescribed list of rows.
    mass = {0:1}
    for row in sequence:
        temp = Counter()
        for x,weight in mass.items():
            for z,p in rows[row].items():
                temp[x+z] += p*weight
        mass = temp
    require(sum(mass.values()) == 8**len(sequence), "integer total")
    return mass


def trees(rows):
    leaves = 0
    for n in range(2,11):
        L,m = horizon(n)
        require(L<=8, "the small trees use only the deterministic first choice")
        values = Counter()
        def walk(k,s,w):
            nonlocal leaves
            if k>n:
                values[s]+=w
                leaves+=1
                return
            j0 = n*n <= 8*(n-k)**2
            row = 1 if k>n-m else (0 if j0 else k%2)
            for z,wt in rows[row].items():
                walk(k+1,s+z,w*wt)
        walk(1,0,1)
        seq = [1 if k>n-m else (0 if k<=cutoff(n,1,1) else k%2)
               for k in range(1,n+1)]
        expected = exact_distribution(n,seq,rows)
        require(expected==values, "integer paths")
        if n==8:
            require(F(max(values.values()),8**n)==F(values[0],8**n)==F(110411,524288),
                    "peak mass at eight")
            print("n=8 central mass=%s support=%d" % (F(values[0],8**n),len(values)))
    print("complete small trees: n=2..10 leaves=%d" % leaves)


def sign_test(rows):
    n = 10240
    L,m = horizon(n)
    require(L==10 and m==10,"second active cut")
    a = cutoff(n,8,0)
    b = cutoff(n,8,1)
    last = min(n-m,cutoff(n,9,1))
    require((a,b,last)==(10200,10226,10230), "concrete endpoints")
    # X_a=0 and 10 both have positive probability. The first active
    # interval already has more than eleven lazy positions. Pair all fair
    # signs except possibly one, and make up the difference among lazies.
    require(cutoff(n,1,1)>11 and 0 in rows[0], "prefix reachability")
    z2 = F((16*10)**2,n)
    require((F(22,7)/2)**2 < z2 < 3**2, "negative cosine")
    # Verify the sign comparison again by the alternating Taylor series.
    term = total = F(1)
    for j in range(1,5):
        term *= -z2/((2*j-1)*2*j)
        total += term
    require(total<0, "cosine upper bound")
    laws = []
    for choice in (0,1):
        seq = [k%2 if k<=b else choice if k<=last else 1 for k in range(a+1,n+1)]
        dist = exact_distribution(n-a,seq,rows)
        require(sum(x*w for x,w in dist.items())==0, "centered")
        laws.append(F(sum(x*x*w for x,w in dist.items()),8**(n-a)))
    require(laws[1]-laws[0]==3, "two histories should give different variances")
    print("n=10240 prefix=%d active=%d..%d remaining variances=%s,%s" %
          (a,b+1,last,laws[0],laws[1]))


# Pairs represent u+v*sqrt(2). Include the irrational Bernoulli parameter.
def add(x,y):
    return x[0]+y[0],x[1]+y[1]


def mult(x,y):
    return x[0]*y[0]+2*x[1]*y[1],x[0]*y[1]+x[1]*y[0]


def scale(x,t):
    return x[0]*t,x[1]*t


def power(x,n):
    z=(1,0)
    for _ in range(n):
        z=mult(z,x)
    return z


def stein_test():
    checked = 0
    for p,var in (((F(1,2),F(0)),F(1,4)),((F(1,2),F(-1,4)),F(1,8))):
        q=add((1,0),scale(p,-1))
        require(mult(p,q)==(var,0),"Bernoulli splitting")
        for n in range(1,33):
            mass = [scale(mult(power(p,i),power(q,n-i)),comb(n,i)) for i in range(n+1)]
            tail=(F(0),F(0))
            for i in range(n,-1,-1):
                require(tail==scale(mult(p,mass[i]),n-i),"binomial tail identity")
                tail=add(tail,mult(add((i,0),scale(p,-n)),mass[i]))
                checked += 1
            require(tail==(0,0),"centering")
    print("binomial tail identities in Q(sqrt(2))=%d" % checked)


if __name__=="__main__":
    laws=row_laws()
    trees(laws)
    sign_test(laws)
    stein_test()
    tests=sum(bands(n,power) for power in range(4)
              for n in list(range(2,129))+[255,512,10240,100001,10**7,10**9,10**12])
    print("finite-to-Gaussian block variance comparisons=%d" % tests)
    print("PASS walk checks")
