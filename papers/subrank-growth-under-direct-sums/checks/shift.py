"""Independent prime-field and exact support tests of the order-three construction."""
from itertools import product, combinations
from collections import Counter
import json


def require(value, msg):
    if not value:
        raise ValueError(msg)


def rank(matrix, prime):
    rows = [list(v) for v in matrix]
    r = 0
    for j in range(len(rows[0]) if rows else 0):
        k = next((i for i in range(r, len(rows)) if rows[i][j] % prime), None)
        if k is None:
            continue
        rows[r], rows[k] = rows[k], rows[r]
        factor = pow(rows[r][j], -1, prime)
        for i in range(r+1, len(rows)):
            m = (rows[i][j]*factor) % prime
            if m:
                for a in range(j, len(rows[i])):
                    rows[i][a] = (rows[i][a]-m*rows[r][a]) % prime
        r += 1
    return r


def terms(w):
    s = 2*w-1
    # Input ordering x, y. The first w rows are the shifted rows.
    support = [(i, w+i, i) for i in range(s)]
    for i in range(w):
        support += [(s+j, i, i+j) for j in range(w)]
        support += [(j, i, s+i+j) for j in range(s)]
    return support


def dims(w):
    s = 2*w-1
    return (s+w, s+w, 2*s+w-1)


def contract(w, a, support):
    _, b, c = dims(w)
    M = [[0]*c for _ in range(b)]
    for i, j, k in support:
        M[j][k] += a[i]
    return M


def check_matrices():
    tests = {}
    mutations = []
    for p, w in ((2, 1), (2, 2), (2, 3), (2, 4), (3, 1), (3, 2), (3, 3),
                 (5, 1), (5, 2), (7, 1)):
        source = terms(w)
        s = 2*w-1
        require(len(set(source)) == len(source), "binary entries")
        shape = dims(w)
        for i in range(3):
            a, b, c = shape[i], shape[(i+1) % 3], shape[(i+2) % 3]
            unfolding = [[0]*(b*c) for _ in range(a)]
            for term in source:
                unfolding[term[i]][c*term[(i+1) % 3]+term[(i+2) % 3]] = 1
            require(rank(unfolding, p) == a, ("not concise", i, p, w))
        count = 0
        for covector in product(range(p), repeat=shape[0]):
            matrix = contract(w, covector, source)
            expected = sum(bool(v) for v in covector[:s])+w*int(any(covector))
            require(rank(matrix, p) == expected, (p, w, covector))
            if not any(covector[:s]) and any(covector):
                require(rank([row[:s] for row in matrix[:w]], p) == w, "bad y image")
            count += 1
        tests[f"F{p}_w{w}"] = count
        # Repeat the first row of H(y) instead of shifting. Its rank drops.
        if w >= 2:
            wrong = [(i, j, k-j if i >= s else k) for i, j, k in source]
            vec = [0]*s+[1]+[0]*(w-1)
            got = rank(contract(w, vec, wrong), p)
            require(got == 1 and got < w, "unshifted mutation not rejected")
            mutations.append([p, w, got])
    return {"contractions": sum(tests.values()), "counts": tests,
            "bad_y_shift_detected": mutations}


def binary_subspaces(d):
    # Generate only nonzero subspaces and count each once, via RREF.
    for r in range(1, d+1):
        for pivots in combinations(range(d), r):
            free = [(i, j) for i, p in enumerate(pivots)
                    for j in range(p+1, d) if j not in pivots]
            for mask in range(1 << len(free)):
                vectors = [1 << p for p in pivots]
                for a, (i, j) in enumerate(free):
                    if mask >> a & 1:
                        vectors[i] |= 1 << j
                yield vectors


def test_subspaces(w, items):
    s = 2*w-1
    d = sum(s*k+h for k, h in items)
    data, xcols = [], []
    offset = 0
    for k, h in items:
        xs = list(range(offset, offset+s*k))
        ys = list(range(offset+s*k, offset+s*k+h))
        data.append((xs, ys, k))
        xcols.extend(xs)
        offset += s*k+h
    tested = mixed = 0
    for basis in binary_subspaces(d):
        used = 0
        for r in basis:
            used |= r
        active_y = penalty = 0
        actual_generic = 0
        for xs, ys, k in data:
            shared = any(used >> y & 1 for y in ys)
            if shared:
                active_y += len(ys)
                penalty += w*k
            for block in range(k):
                occupied = sum((used >> x) & 1 for x in xs[s*block:(block+1)*s])
                # Nonzero generic coordinates are read via the support of a basis.
                actual_generic += occupied + (w if occupied or shared else 0)
        projected = rank([[(v >> j) & 1 for j in xcols] for v in basis], 2)
        require(projected >= len(basis)-active_y, ("x-projection loss", basis))
        require(actual_generic >= len(basis)-active_y+penalty, ("rank loss", basis))
        mixed += int(active_y > 0 and projected == len(basis))
        tested += 1
    return {"w": w, "items": items, "first_dimension": d,
            "nonzero_subspaces": tested, "shared_y_but_zero_x_kernel": mixed}


def grouped_example():
    w, s = 3, 5
    items = [(3, 2), (4, 3)]
    # Direct enumeration of all small index triples of each target,
    # compared with a first-coordinate map on the shifted-row sources.
    checked = []
    for k, h in items:
        a = s*k+h
        _, b, c = dims(w)
        target = []
        for block in range(k):
            for j in range(w):
                target += [(s*k+i, b*block+j, c*block+j+i) for i in range(h)]
                target += [(s*block+i, b*block+j, c*block+s+j+i) for i in range(s)]
            target += [(s*block+i, b*block+w+i, c*block+i) for i in range(s)]
        source = []
        for block in range(k):
            for f, g, j in terms(w):
                if f >= s+h:
                    continue
                coord = s*block+f if f < s else s*k+f-s
                source.append((coord, g+b*block, j+c*block))
        require(len(set(target)) == len(target), "target has overlapping coefficients")
        require(Counter(target) == Counter(source), "item realization failed")
        require(all(0 <= f < a and g < k*b and j < k*c for f, g, j in source),
                "support outside shape")
        # The same y must be present on each block. Dropping it loses terms.
        wrong = [t for t in source if t[0] < s*k or t[1] < b*(k-1)]
        require(Counter(wrong) != Counter(target), "dropped y was undetected")
        checked.append({"shape": [a, k*b, k*c], "nonzero_entries": len(target),
                        "lost_on_last_y_erasure": len(target)-len(wrong)})
    T = [sum(test["shape"][j] for test in checked) for j in range(3)]
    S = dims(w)
    R = 8*13*(sum(S)+sum(T))+1
    N = R*sum(T)
    base = N-T[0]+s
    data = []
    for n in range(1, 9):
        answer = max(2*i+3*j for i, j in product(range(n+1), repeat=2) if 3*i+4*j <= n)
        data.append([n, answer, base*n+answer])
    return {"items": checked, "S": S, "T": T, "R": R, "N": N, "Q": base, "prefix": data}


def main():
    cases = [test_subspaces(1, [(2, 1), (3, 1)]), test_subspaces(2, [(2, 1)]),
             test_subspaces(2, [(1, 2)])]
    print(json.dumps({"rank": check_matrices(), "mixed": cases,
                      "total_subspaces": sum(c["nonzero_subspaces"] for c in cases),
                      "example": grouped_example()}, indent=2))


if __name__ == "__main__":
    main()
