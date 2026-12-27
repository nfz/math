"""Local follow-up. Standard library, deterministic integer and rational bounds.
Uses the minimum distribution and rational log bounds from binary.py.
No history files, TeX source or external packages are needed.
"""

from fractions import Fraction as Q
from pathlib import Path
from runpy import run_path

basic = run_path(str(Path(__file__).with_name('binary.py')))
check, N = basic['check'], basic['N']
A, SCALE, H, CUT = 10**15, 10**12, 180, 112
D, T = 512, 256
STAGES = (512, 384, 320, 256, 192, 160, 128, 96, 80, 64, 56, 48,
          40, 32, 28, 24, 22, 20, 18, 17, 16, 15, 14, 13)


def log_fixed(x):
    """Enclose A*ln(x) using only integer operations."""
    check(1 <= x <= 2, 'logarithm range')
    n, d = x.numerator, x.denominator
    z = (n-d)*A // (n+d)
    v, total = z, 0
    for i in range(1, 41, 2):
        total += v//i
        v = v*z*z // (A*A)
    return 2*total, 2*total+128


def gain(w, tail, powers):
    d, beta = int(w), w-int(w)
    m = w/(d+1)
    cl, ch = log_fixed(m/beta)
    check(w*ch <= d*A, 'monotone upper branch')

    def potential(x):
        if x <= m:
            return log_fixed(x/beta)
        t = w-d*x
        lo, hi = log_fixed(t/beta)
        return (w*cl-t*hi)//(d*x), (w*ch-t*lo)//(d*x)+1

    # A width ratio <=2 gives at most one eligible power of 3 per depth.
    grid = {m, Q(1)}
    j = 0
    for k in range(1, CUT+1):
        while w*powers[j] < 2**k:
            j += 1
        if j and w*powers[j-1] > beta*2**k:
            grid.add(w*powers[j-1]/2**k)
    value = prev = 0
    for x in sorted(grid):
        lo, hi = potential(x)
        # V lies on the lattice of mesh 2**(-N). Use the inclusive tail.
        t = x/w
        left = ((t.numerator << N)-1)//t.denominator
        value += tail(Q(left, 1 << N))*max(0, lo-prev)
        prev = hi
    return max(0, (value-ch)*SCALE//log_fixed(Q(2))[1])


def crossings(w, powers):
    # The first crossing of beta/w must end with a rare step. Live
    # weights are 4**k times survival probabilities at depth k.
    v = (w-int(w))/w
    cut = [p*v.denominator for p in powers]
    live, hits = [1], []
    for k in range(1, H+1):
        barrier = v.numerator << k
        nxt = [a+3*b if p > barrier else 0
               for a, b, p in zip(live+[0], [0]+live, cut)]
        hits.append(4*sum(live)-sum(nxt))
        live = nxt
    check(min(hits) >= 0, 'nonnegative crossings')
    return hits


def restart(gains, powers):
    """Exact continuation weights over 4**a, no intermediate truncation."""
    hit = {s: crossings(Q(powers[s[0]], 1 << sum(s)), powers) for s in gains}
    root, prev = [], {}
    # (j,k) denotes common and rare moves since the most recent minimum.
    for a in range(H+1):
        cur = {}
        for j in range(H-a+1):
            cap = min(H-a, powers[j].bit_length()-1)
            for k in range(cap-j+1):
                score = 0
                if a:
                    rare = (j, k+1) if powers[j] >= 1 << (j+k+1) else (0, 0)
                    score = prev[rare]+3*prev[j+1, k]
                if (j, k) in gains:
                    stop = gains[j,k] * 4**a
                    stop += sum(h*b for h, b in zip(hit[j,k], reversed(root)))
                    score = max(score, stop)
                cur[j,k] = score
        root.append(cur[0,0])
        prev = cur
    return root[-1]//4**H


def lower():
    base, tail = basic['minimum_law']()
    powers = [3**i for i in range(H+1)]
    gains = {}
    for j in range(1, 43):
        for k in range(j):
            w = Q(powers[j], 1 << (j+k))
            if 1 < w < 1024 and w-int(w) >= Q(1, 2):
                g = gain(w, tail, powers)
                if g:
                    gains[j,k] = g
    extra = restart(gains, powers)
    check((len(gains), gains[3,1], gains[5,1]) == (163, 15542281140, 10367968581),
          'potential sample')
    check(extra == 12308520063 and base+extra == 1079001378237, 'lower endpoint')
    print('Potential: positive states, G(27/16), G(243/64):', len(gains), gains[3,1], gains[5,1])
    print('Walk, bonus and total in 10^-12 bits:', base, extra, base+extra)
    return base+extra


def residual(stages):
    """Integer index p means normalized mass in [p/D,(p+1)/D).
    Find the smallest realizable sum in [p-i+1,p]. Beyond the
    conductor the remainder is periodic modulo i.
    """
    i = stages[-1]
    # Compute minimum representable values by residue modulo i.
    # An optimal path in the residue graph can be taken simple.
    dist = [0]+[None]*(i-1)
    for _ in range(i-1):
        old = dist[:]
        for j, v in enumerate(old):
            if v is None:
                continue
            for s in stages:
                r = (j+s)%i
                if dist[r] is None or dist[r] > v+s:
                    dist[r] = v+s
    cut = max(v for v in dist if v is not None)+i
    def residue(p):
        return max(r for r in range(min(p+1,i))
                   if dist[(p-r)%i] is not None and dist[(p-r)%i] <= p-r)
    small = [residue(p) for p in range(cut)]
    large = [residue(cut+p) for p in range(i)]
    def leftover(p):
        return small[p] if p < cut else large[(p-cut)%i]
    return leftover


def stage_bound(stages, powers):
    i = stages[-1]
    leftover = residual(stages)
    # Multiply the value at depth k by D*2**(2*T-k).
    row = [min(D*p, i << T) for p in powers]
    for k in range(T-1, -1, -1):
        nxt = []
        for a,b,p in zip(row, row[1:], powers):
            j, frac = divmod(D*p, 1 << k)
            reward = ((leftover(j) << k)+frac) << (2*(T-k))
            nxt.append(max(reward, a+b))
        row = nxt
    return Q(row[0], D*4**T)


def log2_bounds(x):
    """Power-of-two reduction ensures the log series argument is in [1,2)."""
    power = 0
    while x >= 2:
        x /= 2
        power += 1
    if x == 1:
        return Q(power), Q(power)
    l, u = basic['ln_bounds'](x)
    l2, u2 = basic['ln_bounds'](Q(2))
    return power+l/u2, power+u/l2


def upper():
    powers = [3**j for j in range(T+1)]
    prev = Q(1)
    lo = hi = Q(0)
    trace = []
    for k, i in enumerate(STAGES, 1):
        r = stage_bound(STAGES[:k], powers)
        check(0 < r <= min(prev, Q(i,D)), 'residual bound')
        a,b = log2_bounds(Q(D,i))
        lo += (prev-r)*a
        hi += (prev-r)*b
        trace.append((i, int(r*SCALE)))
        prev = r
    l2, u2 = basic['ln_bounds'](Q(2))
    a, b = log2_bounds(1/prev)
    lo += prev*(a+1/u2)
    hi += prev*(b+1/l2)
    check(Q('1.217259705158') < lo <= hi < Q('1.217259705159'), 'upper endpoint')
    check(trace[-1][1] == 24475425219, 'final residual floor')
    print('Stage and residual floors at scale 10^12:', trace)
    print('Upper estimate times 10^12, outward bounds:', lo*SCALE//1, hi*SCALE//1+1)
    return lo, hi


if __name__ == '__main__':
    lower()
    upper()
