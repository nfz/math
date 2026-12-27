"""Exact stopping-region checks for the two-action example.

The active action has outcomes proportional to (-1,t,t^2), t^3=2. In the
basis (1,t,t^2), unnormalized probabilities are (t+t^2,1,1). Every count
vector (i,j,k) has distinct scalar terminal sum (-i+j*t+k*t^2)/2.
The algebraic operations, region selection and inequalities are exact.
Only printed entropy, probabilities and total variation diagnostics use floats.
"""
from math import log2


def require(ok,msg):
    if not ok:
        raise ArithmeticError(msg)


ZERO = (0,0,0)
ONE = (1,0,0)
D = (2,1,1)
WEIGHTS = ((0,1,1),ONE,ONE)


def add(x,y):
    return x[0]+y[0],x[1]+y[1],x[2]+y[2]


def total(xs):
    x = ZERO
    for y in xs:
        x = add(x,y)
    return x


def times(x,m):
    return x[0]*m,x[1]*m,x[2]*m


def mul(x,y):
    a,b,c = x
    d,e,f = y
    return a*d+2*(b*f+c*e), a*e+b*d+2*c*f, a*f+b*e+c*d


def positive(x):
    # Bracket t by exact dyadic intervals. Distinct triples are distinct
    # values since 2 has no rational cube root. Equal triples exit directly.
    if x == ZERO:
        return False
    a,b,c = x
    left,den = 1,1
    while True:
        low = a*den*den+b*(left+(b<0))*den+c*(left+(c<0))**2
        high = a*den*den+b*(left+(b>0))*den+c*(left+(c>0))**2
        if low > 0:
            return True
        if high < 0:
            return False
        left *= 2
        den *= 2
        left += int((left+1)**3 < 2*den**3)


def greater(x,y):
    return positive((x[0]-y[0],x[1]-y[1],x[2]-y[2]))


def number(x):
    # Diagnostic output only.
    t = 2**(1/3)
    return x[0]+x[1]*t+x[2]*t*t


def advance(distribution):
    out = {}
    for (i,j),mass in distribution.items():
        for k,w in enumerate(WEIGHTS):
            key = (i+(k==0),j+(k==1))
            out[key] = add(out.get(key,ZERO),mul(mass,w))
    return out


def verify(N,constant=None):
    full = alive = {(0,0):ONE}
    den = ONE
    stopped = ZERO
    kl = 0.0
    cap = 0.0
    for m in range(1,2*N):
        full = advance(full)
        alive = advance(alive)
        den = mul(den,D)
        stopped = mul(stopped,D)
        require(total(full.values())==den, "multinomial total")
        require(add(total(alive.values()),stopped)==den, "survival accounting")
        if m<N:
            continue
        b = constant or (2*N-m)
        buckets = [[] for _ in range(b)]
        j = 0
        before = largest = ZERO
        for key,mass in sorted(full.items()):
            while j+1 < b and not greater(times(den,j+1),times(before,b)):
                j += 1
            buckets[j].append(key)
            before = add(before,mass)
            if greater(mass,largest):
                largest = mass
        for bucket in buckets:
            mass = total(full[key] for key in bucket)
            require(not greater(times(mass,b),add(den,times(largest,b))),
                    "bin overshoot")
        selected = None
        for bucket in buckets:
            weight = total(alive.get(key,ZERO) for key in bucket)
            if selected is None or greater(weight,best):
                selected,best = bucket,weight
        require(not greater(total(alive.values()),times(best,b)), "conditional stop")
        chosen = [k for k in selected if k in alive]
        if chosen:
            # The minimum KL over all nonadaptive mixtures chooses the
            # same stopping-count distribution. For illustration only.
            q = number(best)/number(den)
            for key in chosen:
                kl += number(alive[key])/number(den)*log2(
                    number(alive[key])/number(full[key])/q)
        cap = max(cap,number(total(full[k] for k in selected))/number(den))
        for key in chosen:
            del alive[key]
        stopped = add(stopped,best)
        if constant is None:
            require(not greater(times(total(alive.values()),N),times(den,b-1)),
                    "stochastic domination")
        else:
            d = m-N+1
            require(not greater(times(total(alive.values()),b**d),
                                times(den,(b-1)**d)), "survival power")
    if constant is None:
        require(stopped == den and not alive, "uncovered terminal word")
        print("  n=%d count bounds exact, illustrative KL=%.5f, log2(n)=%.5f" %
              (2*N,kl,log2(2*N)))
    else:
        print("  n=%d bins=%d exact cap/survival checks, numerical event gap=%.5f" %
              (2*N,constant,number(stopped)/number(den)-cap))


if __name__ == "__main__":
    signals = ((-1,0,0),(0,1,0),(0,0,1))
    require(total(mul(v,w) for v,w in zip(signals,WEIGHTS)) == ZERO,
            "centering")
    for N in (2,4,8,16,32):
        verify(N)
    verify(16,3)
    verify(32,4)
    print("PASS fixed three-symbol action in Q(cuberoot(2))")
