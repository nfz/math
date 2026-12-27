"""Small independent examples for Two regularity thresholds.

The comparisons here are rational. Neither a truncated sum nor a simulation
tests a singular limiting measure. Matrix tests use only 2-by-2 matrices.
"""
from fractions import Fraction as F
from itertools import product
from pathlib import Path
from math import isqrt
import sys

sys.path.insert(0, str(Path(__file__).resolve().parent))
from reserve import U, V, P, Q, I, ZERO, add, sub, scale, mul, pinv, psd, conditional


def check(ok, msg):
    if not ok:
        raise ArithmeticError(msg)


def trace(x):
    return x[0]+x[3]


def square_sum(x):
    return sum(v*v for v in x)


def schedule_tests():
    # Uniform output over eight cells. Each cell's decision is at an
    # earlier knot. Count atoms strictly AFTER each cut independently.
    n = 8
    cuts = [0, 4, 6, 7, 8]
    count = seam = equal = 0
    profiles = set()
    for word in product(*(range(i+1) for i in range(n))):
        m = [sum(v > u for v in word) for u in cuts]
        direct = [sum(x < v <= y for v in word) for x,y in zip(cuts,cuts[1:])]
        check(direct == [x-y for x,y in zip(m,m[1:])], "annulus counts")
        check(all(0 <= m[j] <= n-cuts[j] for j in range(4)), "support")
        d = [a*2**i for i,a in enumerate(direct)]
        r = [a*2**i for i,a in enumerate(m[:-1])]
        check(all(r[i] == d[i]+(r+[0])[i+1]//2 for i in range(4)), "tail inverse")
        check(sum(d) <= sum(r) <= 2*sum(d), "linear series")
        check(square_sum(d) <= square_sum(r) <= 4*square_sum(d), "square series")
        key = tuple(direct)
        equal += key in profiles
        profiles.add(key)
        seam += any(v in (4,6,7) for v in word)
        count += 1
    check(count == 40320 and equal+len(profiles) == count, "schedule count")
    print("8-cell schedules=%d interior cut atoms=%d band profiles=%d" %
          (count,seam,len(profiles)))


def reserve_tests():
    # On each dyadic shell choose either immediate decisions or date zero.
    # Rates are rotations of one another and do not commute. All remaining
    # decisions after shell seven are known at zero. Unit horizon H=1.
    base, top, c = F(1,2), F(1), F(1,4)
    acts = [add(scale(I, base),scale(x,1-base)) for x in (U,P,V,Q)]
    check(mul(acts[0],acts[1]) != mul(acts[1],acts[0]), "commuting control")
    theta = min(F(1,2), base/(8*(top-base)))
    h = [F(1,2**i) for i in range(13)]
    lengths = [h[j]-h[j+1] for j in range(12)] + [h[12]]
    retained = consecutive = initial = resets = skipped = failures = 0
    for mask in range(256):
        late = [bool(mask & (1 << i)) for i in range(13)]
        for rotation in range(2):
            rates = [acts[(j+rotation)%4] for j in range(13)]
            demand = [scale(a,p) for a,p in zip(rates,lengths)]
            used = [ZERO]
            for q in demand:
                used.append(add(used[-1],q))
            total = used[-1]
            later = [sum(lengths[i] for i in range(j,13) if late[i]) for j in range(12)]
            last = 0
            reserve = prev = ZERO
            for i in range(1,13):
                # Recompute B_{i-1} from chosen and outstanding rates.
                B = ZERO
                for j,x in enumerate(demand):
                    B = add(B,x if (not late[j] or j < i-1) else scale(I,base*lengths[j]))
                T = sub(B,scale(I,c*h[i]))
                if later[i-1] > theta*h[i-1]:
                    skipped += 1
                    failures += not psd(sub(T,used[i]))
                    continue
                check(psd(sub(T,used[i])), "undersupplied at a good cut")
                remaining = sub(total,T)
                check(psd(sub(remaining,scale(I,c*h[i]))) and
                      psd(sub(scale(I,3*base*h[i]/4),remaining)), "clock bracket")
                if last == 0 or i != last+1:
                    initial += last == 0
                    resets += last != 0
                    reserve = sub(T, used[i-1])
                    check(psd(sub(reserve, scale(I,c*h[i]))) and
                          psd(sub(scale(I,2*top*h[i]),reserve)), "gap covariance")
                else:
                    consecutive += 1
                    supplied = sub(T,prev)
                    v0 = scale(I,c*(h[i-1]-h[i]))
                    extra = sub(supplied,v0)
                    cap = (top-base)*later[i-2]
                    check(psd(extra) and psd(sub(scale(I,cap),extra)), "consecutive covariance")
                    reserve = add(reserve,supplied)
                conditional(reserve,demand[i-1])
                reserve = sub(reserve,demand[i-1])
                check(reserve == sub(T,used[i]), "conditional reserve invariant")
                prev, last = T, i
                retained += 1
    check(resets and failures and initial==512, "control did not cover gap cases")
    print("matrix cuts: retained=%d consecutive=%d initial=%d resets=%d skipped=%d" %
          (retained,consecutive,initial,resets,skipped))
    print("negative control: accepting all skipped cuts would undersupply %d" % failures)


def density_test():
    # A segment with constant trace and no comparable distinct points.
    A, B = (add(scale(I,F(1,2)),scale(x,F(1,2))) for x in (U,P))
    delta = sub(A,B)
    check(trace(delta)==0 and not psd(delta) and not psd(scale(delta,-1)), "ordered segment")
    choices = [add(B,scale(delta,F(j,64))) for j in range(48,65)]
    traces = [trace(mul(pinv(X),delta)) for X in choices]
    check(0 > traces[0] > traces[-1] and all(x>y for x,y in zip(traces,traces[1:])),
          "log determinant sign")
    bridges = 0
    for start, stop in product(choices,repeat=2):
        W = scale(stop,F(1,16))
        conditional(start,W)
        cov = sub(W,mul(mul(W,pinv(start)),W))
        check(psd(sub(cov,scale(W,F(1,2)))) and psd(sub(W,cov)), "bridge bounds")
        bridges += 1
    print("nonordered matrix segment: derivative range=[%s,%s] bridges=%d" %
          (min(traces),max(traces),bridges))


def frequencies():
    # Constants for the deterministic sign(cos) rule. Here rho=3/8,
    # a^2=1/4, b^2=1, K=8. For l>=8 the bound
    # 2^l * exp(-2^l/8) <= 2^(l-2^(l-3)) starts at 2^-24 and
    # each subsequent term is at most half as large.
    rho = F(3,8)
    c0_floor = rho/8
    lambda_floor = F(1,6)
    check(rho/2*(1-F(11,16)) >= c0_floor, "own term")
    check((1-1/(1+F(1,2)))/2 == lambda_floor, "conditional square")
    check(rho/2*(F(1,128)+F(1,1<<23)) <= c0_floor*lambda_floor/2,
          "both frequency tails")
    count = 0
    for d in product((0,1,2,4), repeat=6):
        # 4*d_j takes integer values. Sum cross terms in BOTH directions,
        # with exp(-2^l/8)<=2^(-2^(l-3)) on positive shifts.
        power = 48
        cross_num = 0
        for i,x in enumerate(d):
            for j,y in enumerate(d):
                lag = 8*(i-j)
                if lag:
                    expo = lag if lag < 0 else lag-(1 << (lag-3))
                    # Round positive bounds upward in fixed point.
                    cross_num += x*y*(1 << max(power+expo,0))
        check(rho*cross_num <= (1 << power)*c0_floor*lambda_floor*square_sum(d),
              "finite cross penalty")
        count += 1
    for top in range(7):
        for prefix in product((-1,0,1), repeat=top):
            freq = 16**top + sum(c*16**j for j,c in enumerate(prefix))
            check(2*freq >= 16**top, "frequency cancellation")
    print("squared signal checks=%d signed frequency products=%d" %
          (count,sum(3**j for j in range(7))))
    for m in (4,16,64,256):
        h = sum(F(1,j) for j in range(1,m+1))
        h2 = sum(F(1,j*j) for j in range(1,m+1))
        check(1 <= h2 < 2 and h >= 1+(m.bit_length()-1)*F(1,2), "finite series")
        print("theory example: %d bands theta=1/2 S2=%.6f theta=1 S2=%.6f" %
              (m,h,h2))


def recursion():
    # Outward dyadic brackets for t_j=1-v_j=2^-j/sqrt(1+j).
    n = 64
    def remaining(j):
        scale0 = 1 << 96
        k = isqrt(scale0**2//(1+j))
        check(k*k*(1+j)<=scale0**2<(k+1)**2*(1+j), "integer root")
        return (min(F(1),F(k,scale0<<j)),min(F(1),F(k+1,scale0<<j)))
    times = [remaining(j) for j in range(n+1)]
    check(times[0]==(1,1), "start")
    check(all(times[j][0] > times[j+1][1] and times[j][1] <= F(1,1<<j)
              for j in range(n)), "nonoverlapping and adapted")
    weights = []
    for i in range(n):
        # In remaining time, the i-th output cell is [u,2u].
        u = F(1,1 << (i+1))
        row = []
        for j in range(0,n,8):
            low = max(0,min(times[j][0],2*u)-max(times[j+1][1],u))
            high = max(0,min(times[j][1],2*u)-max(times[j+1][0],u))
            check(low <= high and (j<=i or high==0), "future decision used")
            row.append((low, high))
        # Active intervals have seven inactive bands separating them,
        # so even the joint outward upper bound fits in the cell.
        check(sum(v for _,v in row)<=u, "excess variance weight")
        weights.append((u,row))
    for k,j in enumerate(range(0,n,8)):
        lo,hi = (sum(row[k][i] for _,row in weights) for i in range(2))
        target_lo = times[j][0]-times[j+1][1]
        target_hi = times[j][1]-times[j+1][0]
        check(lo<=target_lo<=target_hi<=hi, "unaccounted mass")
    transitions = 0
    for signs in product((-1,1),repeat=n//8):
        for u,row in weights:
            lower = F(5,8)*u - F(3,8)*sum(high if s>0 else -low
                                         for (low,high),s in zip(row,signs))
            upper = F(5,8)*u - F(3,8)*sum(low if s>0 else -high
                                         for (low,high),s in zip(row,signs))
            check(u/4<=lower<=upper<=u, "variance bracket")
            transitions += 1
    # d_8 = 1/3 - 1/(2 sqrt(10)) > 7/40 by squaring.
    check((F(1,3)-F(7,40))**2>F(1,40), "band eight")
    before = (1-F(5,16))*F(3,32)*F(7,40)
    tail = F(3,16*255)
    certificate = before-tail
    check(certificate>F(1,100)>F(1,256), "frequency 16 separation")
    check(certificate-F(1,256)>F(1,160), "test gap")
    print("explicit law: %d variance bounds, frequency 16 >= %s > 1/100" %
          (transitions,certificate))
    print("delay >= 1/4: modulus < 1/256, W2 > 1/2560 by direct test")


def partial_scales():
    # Exact finite prefix and remainder estimates from Section 7.
    # In units of 2^-j, the mass in a decision band need not be
    # constant. These choices fit in their respective output bands.
    checked = 0
    for d in product((0,1,2),repeat=8):
        # Calculate from the last band back to the first, in units 1/1024.
        r = [0]*9
        for j in range(7,-1,-1):
            r[j] = 256*d[j]+r[j+1]//2
        for n in range(1,9):
            guard = 1024
            check(sum(r[:n]) <= 2*256*sum(d[:n])+guard, "truncated sum")
            check(square_sum(r[:n]) <= 8*256**2*square_sum(d[:n])+guard**2,
                  "truncated square sum")
            checked += 1
    # For the sparse-square example the individual terms r_j do not
    # go to zero. Bound the sums without a large floating point sum.
    for n in (16,64,256,1024,4096):
        count = isqrt(n-1)
        check(count**2<n<=(count+1)**2, "square indices")
        check(count*4 <= n, "sparsity example")
    print("finite prefixes=%d sparse-square counts through 4096" % checked)


if __name__ == "__main__":
    schedule_tests()
    reserve_tests()
    density_test()
    frequencies()
    recursion()
    partial_scales()
    print("PASS regularity checks")
