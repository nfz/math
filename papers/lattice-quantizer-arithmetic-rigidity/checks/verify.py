"""Finite checks for the saturation paper. Run with python3 -I -B -O.
No floating point, external data, or assertions disabled by optimization.
"""
from fractions import Fraction as Q
from math import gcd, isqrt
from pathlib import Path

S = 10**16


def require(condition, message):
    if not condition:
        raise ArithmeticError(message)


def rejected(function, reason):
    try:
        function()
    except ArithmeticError as exc:
        require(str(exc) == reason, "unrelated failure in negative control")
        return
    raise ArithmeticError("corruption went undetected")


def check_chart(remove_normals=False):
    count = [0, 0, 0]  # invisible, ordinary, normal
    shapes = 0
    for m in range(3, 11):
        for i in range(1, m):
            for j in range(m-i+1, m):
                if gcd(gcd(i, j), m) != 1:
                    continue
                shapes += 1
                # Gram matrix times (m-i)(m-j). The displacements are scaled by m.
                a, b, c = j*(m-j), (m-i)*(m-j), i*(m-i)
                d = [(i-m, j), (i, j-m), (i-m, j-m)]
                def dot(x, y):
                    return x[0]*(a*y[0]+b*y[1]) + x[1]*(b*y[0]+c*y[1])
                def norm(x):
                    return dot(x, x)
                w = []
                for t, h in zip(d, [(1, 0), (0, 1), (1, -1)]):
                    area = abs(h[0]*t[1] - h[1]*t[0])
                    require(dot(t, h) == 0 and area > 0, "perpendicular walls")
                    require(norm(t)*norm(h) == area**2*(a*c-b*b), "wall area")
                    w.append(area)
                require(w == [j, i, 2*m-i-j], "weights")
                require(i*(m-i)*j*(m-j)-b*b == b*m*(i+j-m) > 0, "determinant")
                closest = []
                for u in range(-4, 5):
                    for v in range(-4, 5):
                        t = (2*m*u-i, 2*m*v-j)
                        gap = norm(t) - norm((i, j))
                        require(gap >= 0, "vertex distance")
                        if gap == 0:
                            closest.append((u, v))
                require(len(closest) == 3 and set(closest) == {(0,0),(1,0),(0,1)},
                        "wrong nearest centres")
                for u in range(-12, 13):
                    for v in range(-12, 13):
                        if not (u or v):
                            continue
                        D = [u*x+v*y for x, y in d]
                        p, q, r = D
                        top = w[0]*q*r+w[1]*p*r+w[2]*p*q
                        require(top == -m*(c*u*u-2*b*u*v+a*v*v) < 0, "numerator")
                        # Direct segment integral. A nonzero integer D/m integrates
                        # to zero. At a nonintegral phase the sine is a common factor.
                        if 0 in D:
                            require(D.count(0) == 1 and all(t % m == 0 for t in D),
                                    "normal case")
                            actual = w[D.index(0)] != 0
                            kind = 2
                        elif all(t % m == 0 for t in D):
                            actual, kind = False, 0
                        else:
                            require(all(t % m for t in D), "shared phase")
                            actual, kind = (top != 0), 1
                        ordinary = (i*u+j*v) % m != 0
                        predicted = ordinary or (0 in D and not remove_normals)
                        require(predicted == actual, "missing normal")
                        count[kind] += 1
    require(shapes > 0 and min(count) > 0 and sum(count) == shapes*624, "enumeration")
    return shapes, count


def check_step(step):
    # For the triangular chart g=(1/3,1/3), vertical index zero.
    for h in range(1, 11):
        u = h*step
        require(u % 3 == 0 and (2*u)*(-u)*u != 0, "visible correction")
    residue_count = 0
    for u in range(-16, 17):
        for v in range(-16, 17):
            residue_count += ((u+v) % 3 == (u+v+step) % 3)
    require(residue_count == 33**2, "phase shift")


def constants():
    def partial(n, t):
        return sum(Q((-1)**j, (2*j+1)*t**(2*j+1)) for j in range(n))
    # Machin identity and alternating series, followed by outward rounding.
    lo = 16*partial(16, 5)-4*partial(7, 239)
    hi = 16*partial(17, 5)-4*partial(6, 239)
    floor = int(S*lo)
    root = isqrt(3*S*S)
    require(floor < S*lo < S*hi < floor+1 and root**2 < 3*S*S < (root+1)**2,
            "constant bounds")
    return Q(floor, S), Q(floor+1, S), Q(root, S)


PI_LO, PI_HI, ROOT_LO = constants()


def check_kernels():
    for m in range(1, 81):
        # Form coefficients by counting pairs rather than using the closed form.
        a = [0]*(2*m+1)
        for i in range(m):
            for j in range(m):
                a[m+i-j] += 1
        c0 = sum(t*t for t in a)
        c1 = sum(t*u for t, u in zip(a, a[1:]))
        require(3*c0 == m*(2*m*m+1) and c0-c1 == m, "kernel moment")


def shell_start(cut):
    # Sum one sixth, retaining all normal points, with upward rounding.
    acc = 0
    for n in range(1, cut+1):
        for j in range(n):
            if (n+j) % 3 or n == 2*j:
                D = n*n-n*j+j*j
                acc += (S+D-1)//D
    return Q(acc, S)


CUTOFF = 1536
SHELL = shell_start(CUTOFF)


def lower_bound(delta):
    m = isqrt(12*delta.denominator//delta.numerator)+1
    error = Q(3, 4*(2*m*m+1))
    require(0 < error < delta, "smoothing")
    radius = 4*m
    if radius < CUTOFF:
        total = shell_start(radius)
    else:
        harmonic = Q(sum((S+t-1)//t for t in range(CUTOFF+1, radius+1)), S)
        total = SHELL + 4*PI_HI*harmonic/(9*ROOT_LO) + Q(8, CUTOFF)
    H = 9*total/(2*PI_LO**2)
    return (delta-error)**2/H


def upper_bound(n, delta):
    # The rational part of each Fourier coefficient is stored exactly as
    # numerator / (D n^8). Form each second difference BEFORE rounding.
    s0 = s2 = h1 = h2 = ordinary = 0
    N = n**8
    xweights = [(n*n-x*x)**2 for x in range(1-n, n)]
    # Central inversion reduces the count to y >= 0 even for the stencil.
    for y in range(n):
        factor = 1 if y == 0 else 2
        wy = (n*n-y*y)**2
        row = [(0, 1)]*6
        for x, wx in enumerate(xweights, 1-n):
            phase = (x+y) % 3
            if phase == 0:
                row.append((0, 1))
                continue
            ordinary += factor
            D = x*x-x*y+y*y
            W = wx*wy
            den = N*D
            t = S*W
            h1 += factor*(t//den)
            h2 += factor*((t*W+N*den-1)//(N*den))
            top = W*(2*x-y)*(2*y-x)*(x+y)*(3-2*phase)
            s0 += factor*((S*abs(top)+den-1)//den)
            row.append((top, D))
        row.extend([(0, 1)]*6)
        for (p, a), (q, b), (r, c) in zip(row, row[3:], row[6:]):
            num = abs((2*q*a-p*b)*c-r*a*b)
            den = a*b*c*N
            s2 += factor*((S*num+den-1)//den)
    require(ordinary > 0 and min(h1, h2, s0, s2) > 0, "empty certificate")
    H1 = Q(3*h1, 4*S)/PI_HI**2
    H2 = Q(3*h2, 4*S)/PI_LO**2
    cap = 2*PI_HI*Q(isqrt(s0*s2)+1, S)/(3*ROOT_LO)
    return delta**2*H2/H1**2, 1-delta*cap/H1


def printed_rows():
    tex = (Path(__file__).resolve().parents[1] / "main.tex").read_text(encoding="utf8")
    section = tex.split(r"\label{enclosures}", 1)[1]
    block = section.split(r"\midrule", 1)[1].split(r"\bottomrule", 1)[0]
    rows = []
    for row in block.split(r"\\"):
        if row.strip():
            d, n, low, high, floor = row.strip().split("&")
            rows.append((int(d), int(n), int(low), int(high), Q(floor.strip())))
    require(len(rows) == 6, "incomplete table")
    return rows


def verify():
    shapes, counts = check_chart()
    print("Rational charts", shapes, "invisible/ordinary/normal", *counts)
    check_step(3)
    check_kernels()
    rejected(lambda: check_chart(True), "missing normal")
    rejected(lambda: check_step(1), "visible correction")
    print("Rejected deletion of normal frequencies and replacement of step 3 by 1")
    table = printed_rows()
    for j in range(6):
        n, d = 24*2**j, 10**4*4**j
        delta = Q(1, d)
        low = lower_bound(delta)
        high, floor = upper_bound(n, delta)
        require(0 < low <= high < delta**2*Q(36, 5), "bounds")
        require(0 < floor < 1, "positivity")
        # These integers are sufficient to recover the printed enclosures.
        scale = 10**21
        lo, hi = int(scale*low), -((-scale*high)//1)
        density = int(10000*floor)
        require(table[j] == (d, n, lo, hi, Q(density, 10000)), "printed enclosure")
        print(n, d, "gain x 10^21", lo, hi, "density x 10000 >=", density)
    print("PASS")


if __name__ == "__main__":
    verify()
