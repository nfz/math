"""Small-field checks for Proposition 2.6 and a failed five-label variant.

Search up to the two independent output bases. No input tensor library
or general subrank theorem is used. All coordinates are zero-based.
"""
from itertools import product, combinations
import json


def require(condition, *details):
    if not condition:
        raise ArithmeticError(details)


def lines(n, p):
    for i in range(n):
        for tail in product(range(p), repeat=n-i-1):
            yield (0,)*i + (1,) + tail


def normalize(v, p):
    for a in v:
        if a % p:
            k = pow(a, -1, p)
            return tuple((k*x) % p for x in v)
    return None


def basis(vectors, p):
    pivots = {}
    for v in vectors:
        x = normalize(v, p)
        while x is not None:
            j = x.index(1)
            if j not in pivots:
                pivots[j] = x
                break
            x = normalize(tuple(a-b for a, b in zip(x, pivots[j])), p)
    return tuple(pivots.values())


def directions(rows, p):
    return {normalize([sum(a*b for a, b in zip(c, col)) for col in zip(*rows)], p)
            for c in lines(len(rows), p)}


def drop(matrix, u, p):
    # Apply a quotient with kernel span(u). Keep a zero row at the pivot.
    j = u.index(1)
    return [tuple((a-c*b) % p for a, b in zip(row, matrix[j]))
            for row, c in zip(matrix, u)]


def transpose(matrix):
    return list(zip(*matrix))


def tensor(n):
    diagonal = {(i, i, i) for i in range(n)}
    if n == 6:
        extra = {(3, 1, 2), (0, 4, 2), (0, 1, 5)}
    elif n == 5:
        # Identify all three heads with the same sum of two unit vectors.
        extra = {v for i in (3, 4) for v in ((i, 1, 2), (0, i, 2), (0, 1, i))}
    else:
        raise ValueError(n)
    require(diagonal.isdisjoint(extra))
    return diagonal | extra


def contract(w, support, p):
    n = len(w)
    matrix = [[0]*n for _ in range(n)]
    for i, j, k in support:
        matrix[i][j] = (matrix[i][j]+w[k]) % p
    return matrix


def rank_one(matrix, p):
    row = next((v for v in matrix if any(v)), None)
    if row is None:
        return None
    col = next(v for v in zip(*matrix) if any(v))
    # input rank is known to be at most one in the search
    return normalize(col, p), normalize(row, p)


def both_bases(pairs, d, p):
    return all(len(basis([pair[i] for pair in pairs], p)) == d for i in (0, 1))


def sweep(n, p):
    # A diagonal of size n-1 requires surjections in the first two slots.
    # Up to bases these are quotients by the lines u and v. A third map
    # works exactly when n-1 rank-one directions have a basis on each
    # side. Higher original ranks cannot fall to one under two quotients.
    proj = list(lines(n, p))
    support = tensor(n)
    counts = [0]*(n+1)
    short = []
    for w in proj:
        mat = contract(w, support, p)
        cols = basis(transpose(mat), p)
        r = len(cols)
        counts[r] += 1
        if 0 < r <= 3:
            short.append((mat, r, directions(cols, p)))
    require(sum(counts) == (p**n-1)//(p-1))
    spans = 0
    for u in proj:
        pairs = {}
        for mat, r, columns in short:
            if r == 3 and u not in columns:
                continue
            once = drop(mat, u, p)
            rows = basis(once, p)
            if not rows:
                continue
            require(len(rows) in (1, 2))
            # A second quotient reduces rank two exactly if its kernel
            # is a line in the current row space.
            allowed = proj if len(rows) == 1 else directions(rows, p)
            mt = transpose(once)
            for v in allowed:
                pair = rank_one(drop(mt, v, p), p)
                if pair is not None:
                    pairs.setdefault(v, set()).add(pair)
        for v, directions_found in pairs.items():
            if len(directions_found) < n-1 or not both_bases(directions_found, n-1, p):
                continue
            spans += 1
            require(not any(both_bases(S, n-1, p)
                            for S in combinations(directions_found, n-1)), n, p, u, v)
    return dict(n=n, p=p, kernel_pairs=len(proj)**2, ranks=counts,
                both_spans_full=spans, extractions=0)


def positive_control(p, u, v, weights):
    # Concrete extractions of D4 from the five-label variant. Test ranks
    # without relying on the rank filters or any outputs of the sweep.
    require(len(basis(weights, p)) == 4)
    pairs = []
    for w in weights:
        t = drop(transpose(drop(contract(w, tensor(5), p), u, p)), v, p)
        require(len(basis(t, p)) == 1, p, w)
        pairs.append(rank_one(t, p))
    require(both_bases(pairs, 4, p), p)
    # Resolve both changes of basis and check all 64 trilinear equations
    # against the original support, independently of the rank criterion.
    def dual(kernel, columns):
        found = {}
        for v0 in product(range(p), repeat=5):
            if sum(a*b for a, b in zip(kernel, v0)) % p:
                continue
            idx = tuple(sum(a*b for a, b in zip(col, v0)) % p for col in columns)
            found[idx] = v0
        return [found[tuple(int(i == j) for i in range(4))] for j in range(4)]

    # pairs came from transposed matrices.
    xs = dual(u, [right for left, right in pairs])
    ys = dual(v, [left for left, right in pairs])
    support = tensor(5)

    def evaluate(x, y, z):
        return sum(x[i]*y[j]*z[k] for i, j, k in support) % p

    for i in range(4):
        a = pow(evaluate(xs[i], ys[i], weights[i]), -1, p)
        ys[i] = tuple(a*v0 % p for v0 in ys[i])
    for i, j, k in product(range(4), repeat=3):
        require(evaluate(xs[i], ys[j], weights[k]) == int(i == j == k), p, i, j, k)
    return dict(p=p, first_kernel=u, second_kernel=v, first_rows=xs,
                second_rows=ys, third_rows=weights, extracted=4, equations=64)


def field_maps(q):
    """A field formula tested also on proper binary extensions F4 and F8."""
    extension = q in (4, 8)

    def add(x, y):
        return x ^ y if extension else (x+y) % q

    def neg(x):
        return x if extension else -x % q

    def sub(x, y):
        return add(x, neg(y))

    def mul(x, y):
        if not extension:
            return x*y % q
        # x^2+x+1 and x^3+x+1 over the binary field.
        poly = {4: 7, 8: 11}[q]
        out = 0
        while y:
            if y & 1:
                out ^= x
            y >>= 1
            x <<= 1
            if x & q:
                x ^= poly
        return out

    def inv(x):
        return next(t for t in range(1, q) if mul(x, t) == 1)

    def f(x, y, z):
        result = 0
        for i, j, k in tensor(5):
            result = add(result, mul(mul(x[i], y[j]), z[k]))
        return result

    standard = [tuple(int(i == j) for i in range(4)) for j in range(4)]
    tested = broken = 0
    for l in range(2, q):
        r = sub(1, l)
        require(mul(l, inv(l)) == mul(r, inv(r)) == 1 and add(l, r) == 1)
        xs, ys, zs = [], [], []
        for a, b, c, d in standard:
            xs.append((a, b, c, mul(add(d, mul(r, a)), inv(l)),
                       mul(sub(mul(l, a), d), inv(r))))
            ys.append((a, b, c, sub(mul(l, d), b), sub(neg(b), mul(r, d))))
            zs.append((a, b, c, add(mul(sub(r, l), c), mul(l, d)),
                       add(mul(sub(l, r), c), mul(r, d))))
        for i, j, k in product(range(4), repeat=3):
            value = int(i == j == k)
            require(f(xs[i], ys[j], zs[k]) == value, q, l, i, j, k)
            tested += 1
            broken += f(xs[i], ys[j], zs[k][:4]+(0,)) != value
    require(tested == (q-2)*64 and (broken > 0) == (q > 2))
    return dict(field_size=q, parameters=q-2, equations=tested, wrong_last_row=broken)


def literal():
    # Check deletion and cancellation over the integers, including the sign.
    s = tensor(6)
    require(len(s) == 9)
    left = {u for u in s if not set(u).intersection((0, 1))}
    require(left == {(i, i, i) for i in range(2, 6)})
    wrong = 0
    for i, j, k in product(range(6), repeat=3):
        # U2 evaluated on (-x_3,-x_0),(y_4,y_1),(z_5,z_2).
        correction = ((i == 3)*(j == 1)*(k == 2) + (i == 0)*(j == 4)*(k == 2)
                      + (i == 0)*(j == 1)*(k == 5))
        value = int((i, j, k) in s)
        require(value-correction == (i == j == k), i, j, k)
        wrong += value+correction != (i == j == k)
    require(wrong == 3)
    return dict(entries=6**3, ones=len(s), retained=len(left), wrong_sign=wrong)


if __name__ == "__main__":
    print(json.dumps(dict(
        integer_check=literal(),
        four_map_formula=[field_maps(q) for q in (2, 3, 4, 5, 7, 8, 11, 13)],
        six_labels=[sweep(6, p) for p in (2, 3)],
        five_labels_binary=sweep(5, 2),
        five_labels_counterexamples=[
            positive_control(3, (1,0,0,1,1), (1,1,0,2,2),
                             [(1,0,0,0,0), (1,0,0,2,2), (1,0,2,0,0), (0,1,0,0,0)]),
            positive_control(5, (1,0,0,1,3), (0,1,0,1,3),
                             [(1,0,0,0,0), (0,1,0,0,0), (0,0,1,4,4), (0,0,0,1,2)])]),
        indent=2, sort_keys=True))
