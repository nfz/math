"""Small checks on Theorem 4.1 of the distance paper (6.8 in main.tex).

No high-dimensional simulation. The finite convolution is intentionally
chosen to permit conflicts. A complete word-difference calculation tests
decoding and the deletion bound. The constants are checked by rational
inequalities, including upward bounds on radicals and logarithms.
"""
from fractions import Fraction as F
from itertools import product
from math import isqrt

from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parent))
from reserve import U, V, P, Q, R, ZERO, add, sub, scale, conditional, psd


def require(ok, msg):
    if not ok:
        raise ArithmeticError(msg)


def compressed_reserves():
    cases = steps = 0
    for n in (4, 6):
        # The 2-by-2 matrices are covered by 2R. Include noncommuting
        # actions in the same word. Units below are multiples of 1/(2n).
        choices = (U, P, Q, V) if n == 4 else (V, P)
        for lag in range(1, n + 1):
            delta = F(lag, 2*n)
            share = 1/(4*max(F(1), 2*delta))
            # Also test the largest coefficient attainable with this split.
            for p in sorted({share, min(F(1, 2), 1/(8*delta))}):
                for word in product(choices, repeat=n):
                    pool = ZERO
                    for t, matrix in enumerate((R,)*n+word, 1):
                        pool = add(pool, matrix)
                        i = t-n+lag
                        if 1 <= i <= n:
                            take = scale(word[i-1], 2*p)
                            conditional(pool, take)
                            pool = sub(pool, take)
                            steps += 1
                    expected = scale(R, n)
                    for matrix in word:
                        expected = add(expected, scale(matrix, 1-2*p))
                    require(pool == expected, "final covariance")
                    cases += 1
    # Dropping the common-covariance factor 2 in the extra (larger)
    # coefficient fails already at n=4, lag=3, word UUUU, second cut.
    bad = sub(scale(R, 3), scale(U, 2))
    require(not psd(bad) and bad[0] == F(-1, 2), "missing reserve counterexample")
    print("compressed reserves: words=%d conditional splits=%d" % (cases, steps))


def code_test():
    # Same matrix at every occurrence of a lag. Lag 6 has a zero
    # coefficient, so a one-symbol difference may actually go undetected.
    n = 8
    taps = (1, 2, 4, 8, 16, 0, 32, 64)
    times = ((0, 0), (0, 1), (0, 2), (1, 2))  # first pair means absent
    masks = range(1 << n)
    subsets = [tuple(j for j in range(n) if x >> j & 1) for x in masks]
    for m, den in ((0, 5), (1, 5), (2, 9)):
        # eta = 1/den. For m=2 there is no surviving lag-six pair.
        nonzero = []
        prefixes = 0
        for x in masks:
            record = 0
            for i in range(n):
                v = 0
                for j in range(i-m):
                    if x >> j & 1:
                        v ^= taps[i-m-j-1]
                if v:
                    record |= 1 << i
            nonzero.append(record)
            if x:
                start = subsets[x][0]+m+1
                miss = 0
                for j in range(start, n):
                    miss += 1 - (record >> j & 1)
                    require(den*miss < j-start+1, "record separation")
                    prefixes += 1
        # A symbol can still differ iff an input difference at that position
        # is consistent with all records known in the selected prefix.
        unknown = []
        for labels in masks:
            union = 0
            for diff, record in enumerate(nonzero):
                if not record & labels:
                    union |= diff
            unknown.append(union)
        cases = violations = deletions = 0
        for data in product(times, repeat=n):
            seen1 = seen2 = 0
            for i, (s, t) in enumerate(data):
                if t:
                    seen2 |= 1 << i
                    if s == 0:
                        seen1 |= 1 << i
            remaining = (0, unknown[seen1], unknown[seen2])
            eligible = [i for i, (_, t) in enumerate(data) if remaining[t] >> i & 1]
            # Check every required pair. Drop every late index involved in
            # a conflict and verify the simultaneous order on the rest.
            bad = set()
            for j in eligible:
                for i in eligible:
                    if i+m < j and data[i][1] > data[j][0]:
                        bad.add(j)
            require(den*len(bad) <= 2*(m+1)*n, "deletion bound")
            kept = [i for i in eligible if i not in bad]
            for j in kept:
                deadline = max((data[i][1] for i in kept if i+m < j), default=0)
                require(deadline <= data[j][0], "kept cut")
            cases += 1
            violations += bool(bad)
            deletions += len(bad)
        if m < 2:
            require(violations > 0, "missing the negative control")
        print("m=%d prefixes=%d schedules=%d with conflicts=%d deleted=%d" %
              (m, prefixes, cases, violations, deletions))


def root_upper(x):
    scale10 = 10**15
    return F(1+isqrt(x*scale10**2//1), scale10)


def crossing_test():
    # A decision row may assign mass many output columns in advance.
    # A crossing has to partition these row assignments before they
    # are aggregated by output column. Diagonal and strict cases occur.
    cells = [(i,j) for j in range(4) for i in range(j+1)]
    total = delayed = 0
    for labels in product((0,1),repeat=len(cells)):
        for tag in (0,1):
            active = [ij for ij,v in zip(cells,labels) if v==tag]
            for h in (2,3,4):
                s = next((i for i in range(4) if sum(a<=i for a,_ in active)>=h),4)
                early = [(i,j) for i,j in active if i<s]
                late = [(i,j) for i,j in active if i>=s]
                require(len(early)<h and all(i>=s and j>=s for i,j in late), "crossing")
                # Every covariance sum is realized by the two conditional
                # parts, including when one of them is zero.
                for j in range(4):
                    v = sum(b==j for _,b in active)
                    u = sum(b==j for _,b in early)
                    w = sum(b==j for _,b in late)
                    require(u+w==v, "row partition")
                    if v:
                        require(F(u*w,v)+F(u*u,v)==u, "conditional variance")
                delayed += any(j>=s for _,j in early)
                total += 1
    require(delayed > 0, "must include late deliveries of earlier assignments")
    print("crossing partitions=%d with earlier assignments delivered later=%d"%(total,delayed))


def constants():
    D = 1 << 48
    L = 1 << 16
    require(L**3 == D, "cutoff")
    # log(2) < 1, log(1+2 sqrt(D)) < 26, log(D+1) < 49.
    require(1+2*isqrt(D) < 2**26 and D+1 < 2**49, "log bounds")
    q, B = D**2, D**8
    errors = (
        3*root_upper(F(4, D)),
        root_upper(F(2*(26*D+96), D**2)),
        root_upper(F(8*(49+4), D)),
        root_upper(root_upper(F(72*4*L, D))),
        8*root_upper(F(1, L)),
    )
    total = sum(errors)
    bound = F(3, 1024) + F(10, D**2) + 4*D*(F(3, q)+F(3*D, isqrt(B)))
    combined = 2*root_upper(bound) + total
    require(total < F(1, 16) and combined < F(1, 4), "large-budget constants")
    # exp(-x) >= 1-x and e>2 suffice for the one-coordinate example.
    require(F(3, 32)*(1-F(5, 16)) > F(1, 16), "four phases")
    require((F(1, 16)-F(1, 2**8))/8 > F(1, 160), "Fourier detector")
    # The planar lower bound uses a half-period, shrunk by h/4 on each
    # side. Its Gaussian error is at most 1/(100 sqrt(2)).
    require(F(1, 4)-root_upper(F(1, 20000)) >= F(1, 5), "phase band")
    require(F(1, 4)-F(16, 10000) > F(1, 5), "two-axis signal")
    require((F(1, 5)-F(4, 10000))/80 > F(1, 10000), "two-axis contradiction")
    print("rational upper bounds at D=2^48: e_D < 1/16, combined < 1/4, scalar and planar pass")


if __name__ == "__main__":
    compressed_reserves()
    code_test()
    crossing_test()
    constants()
    print("PASS finite checks for budget bounds")
