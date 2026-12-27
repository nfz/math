"""Local checks of the all-capacities proofs. No numerical optimization."""
from itertools import product, combinations
from collections import Counter
import json


def check(value, message):
    if not value:
        raise ValueError(message)


def rank(vectors):
    basis = {}
    for x in vectors:
        while x:
            pivot = x.bit_length()
            if pivot not in basis:
                basis[pivot] = x
                break
            x ^= basis[pivot]
    return len(basis)


def subspaces(d):
    for n in range(d+1):
        for pivots in combinations(range(d), n):
            pairs = [(i, j) for i, a in enumerate(pivots)
                     for j in range(a+1, d) if j not in pivots]
            for mask in range(1 << len(pairs)):
                basis = [1 << a for a in pivots]
                for idx, (i, j) in enumerate(pairs):
                    if mask >> idx & 1:
                        basis[i] |= 1 << j
                yield basis


def params(w):
    m = 2*w-1
    s, r = 2*m, m+w
    return m, s, r, m+r, s+r*s


def source(w):
    m, s, r, p, q = params(w)
    support = [(i, r+i % m, i) for i in range(s)]
    for j in range(r):
        support += [(s+i, j, j+i) for i in range(w)]
        support += [(i, j, s+j*s+i) for i in range(s)]
    check(len(support) == len(set(support)), "overlapping coefficient")
    check(all(0 <= a < p and 0 <= b < p and 0 <= c < q for a, b, c in support),
          "index outside block")
    for axis in range(3):
        shape = (p, p, q)
        rows = [0]*shape[axis]
        for term in support:
            u, v = (axis+1) % 3, (axis+2) % 3
            rows[term[axis]] ^= 1 << (term[u]*shape[v]+term[v])
        check(rank(rows) == shape[axis], ("flattening", w, axis))
    return support


def contraction(support, mask, count):
    rows = [0]*count
    for i, j, c in support:
        if mask >> i & 1:
            rows[j] ^= 1 << c
    return rows


def local_checks(w):
    m, s, r, p, q = params(w)
    support = source(w)
    avoid = []
    for omit in range(p):
        bottom = [i for i in range(m) if r+i != omit]
        top = [i for i in range(r) if i != omit]
        extra = [i for i in range(s) if i not in bottom]
        columns = [(j, j, r+j) for j in bottom]
        columns += [(s+j*s+i, i, j) for i, j in zip(extra, top)]
        kept = {z[0] for z in columns}
        restricted = [(c, a, b) for a, b, c in support if a < s and c in kept]
        check(sorted(restricted) == sorted(columns), "contamination in clean diagonal")
        rows = {row for _, _, row in columns}
        check(len(rows) == s and omit not in rows, "row cannot be avoided")
        check(len({x for _, x, _ in columns}) == s, "missing x")
        avoid.append(rows)
    check(not set.intersection(*avoid), "common unavoidable row")
    xleft = (1 << m)-1
    a = contraction(support, xleft, p)
    b = contraction(support, xleft << m, p)
    check(rank(a+b) == 2*p, "intersecting row spaces")
    first = second = 0
    # The two small w values are local block checks. They are independent
    # of the larger w chosen for the penalty inequality in the theorem.
    if p <= 12:
        for mask in range(1 << p):
            x = mask & ((1 << s)-1)
            occupied = bin((x | x >> m) & xleft).count("1")
            actual = rank(contraction(support, mask, p))
            check(actual == (r+occupied if mask else 0), ("first contraction", mask))
            first += 1
        transpose = [(j, i, c) for i, j, c in support]
        for mask in range(1, 1 << p):
            actual = rank(contraction(transpose, mask, p))
            check(actual >= 2, ("rank-one row contraction", mask))
            second += 1
    else:
        for mask in [1 << a for a in range(p)] + [(1 << p)-1]:
            check(rank(contraction(support, mask, p)) >= r, "nonzero first vector")
            check(rank(contraction([(j, i, c) for i, j, c in support], mask, p)) >= 2,
                  "basis row contraction")
            first += 1
            second += 1
    row_kernels = 0
    if p <= 7:
        for kernel in subspaces(p):
            losses = []
            for rows in avoid:
                others = sum(1 << i for i in range(p) if i not in rows)
                losses.append(len(kernel)-rank([v & others for v in kernel]))
            check(p*min(losses) <= (p-1)*len(kernel), "row loss coefficient")
            row_kernels += 1
    return {"w": w, "shape": [p, p, q], "terms": len(support), "avoidable_rows": len(avoid),
            "two_stacked_ranks": rank(a+b), "first_checks": first, "row_checks": second,
            "exhaustive_contractions": p <= 12, "row_kernels": row_kernels}


def projection_tests():
    # Two mixed items, each with its own y. Width one is used for the
    # structural inequality before the w-dependent penalty is applied.
    w = 1
    m, s, r, p, q = params(w)
    checked = non_graph = graph = 0
    peak = 0
    for basis in subspaces(6):
        support = 0
        for row in basis:
            support |= row
        active = [bool(support & (1 << (3*i+2))) for i in range(2)]
        K = U = sum(active)
        xmask = 0b011011
        X = rank([v & xmask for v in basis])
        f = X+U-len(basis)
        generic = 0
        actmask = 0
        inactive = 0
        for i in range(2):
            vals = (support >> (3*i)) & 7
            if vals:
                generic += r+int(bool(vals & 3))
            if active[i]:
                actmask |= 7 << (3*i)
            elif vals:
                inactive += 1
        t = generic-X-w*K
        defect = s*K+U-rank([v & actmask for v in basis])
        check(f >= 0 and t >= w*inactive and defect <= 2*t+f, "projection estimate")
        check(w*len(basis) <= w*s*K+s*t+w*U, "dimension estimate")
        if K:
            graph += int(X == len(basis))
            non_graph += int(X != len(basis))
        peak = max(peak, defect)
        checked += 1
    return {"mixed_binary_subspaces": checked, "active_graphs": graph,
            "active_with_kernel": non_graph, "max_active_defect": peak}


def pack(items, n):
    data = [0]
    for i in range(1, n+1):
        data.append(max([data[-1]]+[data[i-k]+h for k, h in items if k <= i]))
    return data


def construction(items):
    k = max(i for i, _ in items)
    h = max(j for _, j in items)
    new = [(1, 1)]+[(i, i+j) for i, j in items]
    w = max(2*h+4, max(j for _, j in new))
    m, s, r, p, q = params(w)
    D = q*k
    I = (2+4*w*k)*D
    J = (2*p+2*s+1)*D
    L = (p+2)*(J+D+p*I)
    F = J+D+q*(I+k*L)
    G = F+D*(1+(4*w+2)*D+L)
    R = (2*D+4)*G+1
    T = [sum(s*i+j for i, j in new), p*sum(i for i, _ in new), q*sum(i for i, _ in new)]
    N = R*sum(T)
    base = N-T[0]+s+1
    support = source(w)
    exact_terms = []
    for weight, profit in new:
        actual = []
        expected = []
        for pos in range(weight):
            for i, j, c in support:
                if i < s+profit:
                    label = pos*s+i if i < s else weight*s+i-s
                    actual.append((label, p*pos+j, q*pos+c))
            for col in range(s):
                expected.append((pos*s+col, p*pos+r+col % m, q*pos+col))
                for row in range(r):
                    expected.append((pos*s+col, p*pos+row, q*pos+s+s*row+col))
            expected += [(weight*s+y, p*pos+row, q*pos+row+y)
                         for row in range(r) for y in range(profit)]
        check(Counter(actual) == Counter(expected), "wrong shared-y map")
        check(len(set(actual)) == len(actual), "shifted item not binary")
        exact_terms.append(len(actual))
    trials = 0
    prefix = pack(items, 200)
    check(all(a+n == b for n, (a, b) in enumerate(zip(prefix, pack(new, 200)))), "offset")
    for n in range(1, 17):
        for counts in product(range(n+1), repeat=len(new)):
            K = sum(cnt*i for cnt, (i, _) in zip(counts, new))
            U = sum(cnt*j for cnt, (_, j) in zip(counts, new))
            gap = n+prefix[n]-U
            if K >= n:
                check(2*gap+w*(K-n) >= 2*(K-n), ("overweight", items, n, counts))
            else:
                check(gap >= n-K, ("unused capacity", items, n, counts))
                check(gap+w*(K-n) >= -(w-1)*(n-K), "second lower bound")
            if n == 1 and K == 0:
                check(2*gap+w*(K-n) < 2*abs(K-n), "lost negative control")
            trials += 1
    R4 = 12*max(i+j for i, j in items)+(12+6*h)*k+6*h+1
    N4 = R4*sum(2*(h+1)*i+2*(i+j) for i, j in items)
    return {"items": items, "w": w, "S": [p, p, q], "shifted_T": T,
            "item_nonzero_terms_before_repetition": exact_terms,
            "R": R, "N": N, "order_three_base": base,
            "R_four": R4, "order_four_base": N4-sum(i+j for i, j in items)+1,
            "integer_trials": trials, "offset_checked_through": 200, "prefix": prefix[1:13]}


def penalty_high():
    # Check the parameter inequalities and the strict integral limit on
    # omissions for both proofs. Use integer multiples to avoid rounding.
    tested = 0
    for w, k, d in product(range(1, 9), range(2, 10), range(1, 15)):
        r, a = w+1, w+k
        R = 12*a+(12+6*w)*k+6*w+1
        bound = 2*a*d+(2+w)*k*d+w
        check(4*(2*r-2-w) >= 2*r, "z coefficient")
        check(6*bound < R*d, "unconditional matching bound")
        tested += 1
    for m, D, a, d in product(range(1, 8), range(1, 8), range(1, 8), range(1, 8)):
        r = 2*(m+D)
        check(4*(r-2) >= r and 2*(m+D) <= r, "conditional coefficients")
        check(12*(a*d+4*a*d) < (60*a+1)*d, "conditional matching bound")
        tested += 1
    return tested


def finite_dictionary():
    # Recover the entire tail by residues from a finite dictionary.
    tested = 0
    for a, b, c in product(range(1, 7), repeat=3):
        items = [(2, a), (3, b), (5, c)]
        data = pack(items, 240)
        k, h = max(items, key=lambda z: (30//z[0])*z[1])
        gaps = [n*h-k*value for n, value in enumerate(data)]
        check(all(u >= v >= 0 for u, v in zip(gaps, gaps[k:])), "gaps")
        last = max([0]+[n+k for n in range(len(data)-k) if gaps[n] != gaps[n+k]])
        horizon = max(k, last+k)
        check(horizon < 30, "unexpected stabilization in small example")
        check(pack([(i, data[i]) for i in range(1, horizon+1) if data[i]], 240) == data,
              "residue reconstruction")
        tested += 1
    return tested


if __name__ == "__main__":
    print(json.dumps({"blocks": [local_checks(w) for w in (1, 2, 6, 10)],
                      "projections": projection_tests(),
                      "constructions": [construction(items) for items in
                                        ([(2, 1)], [(3, 2), (4, 3)], [(5, 3)])],
                      "high_order_inequality_tests": penalty_high(),
                      "residue_examples": finite_dictionary()}, indent=2))
