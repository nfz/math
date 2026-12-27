"""Independent finite tests. Standard library only. No assertions or external data."""
from fractions import Fraction as F
from itertools import product
from math import copysign, hypot, isfinite, isqrt, sqrt
from random import Random

TOL = 2e-8


def check(test, label):
    if not test:
        raise ArithmeticError(label)


def close(a, b, label):
    check(abs(a-b) <= TOL * max(1, abs(a), abs(b)), (label, a, b))


def ge(a, b, label):
    check(isfinite(a) and isfinite(b) and a >= b - TOL, (label, a, b))


def exact_controls():
    """Enclose both sides separately for the two explicit p=3/2 failures."""
    def root(x, scale=10**9):
        a = isqrt(x.numerator * scale**2 // x.denominator)
        lo, hi = F(a, scale), F(a+1, scale)
        check(lo**2 <= x < hi**2, "integer square root")
        return lo, lo if lo**2 == x else hi

    for w, gap in [((6, 1, 1, 0), F(559, 10**6)), ((63, 17, 17, 3), F(3, 10**4))]:
        a, b, c, d = (F(x, sum(w)) for x in w)
        lo = hi = rhs = F(0)
        for i, row in enumerate(((a, b), (c, d))):
            for j, x in enumerate(row):
                if x:
                    u, v = root(sum(row) * (a+c, b+d)[j])
                    lo += x*x/v
                    hi += x*x/u
                    rhs += x*root(x)[0]
        check(rhs-hi > gap, "forbidden exponent did not fail")
        if d:
            check(lo == hi == F(5161, 8000), "four-label overlap")
        else:
            u, v = root(F(7))
            check(lo <= (18+v)/28 and hi >= (18+u)/28, "three-label overlap")
    # For a rank-r projection on the last factor and identities on the
    # other two, square the overlap to test the mixed term exactly.
    for r, u, v in [(1, F(1, 2), F(1, 2)), (3, F(1, 7), F(2, 5))]:
        squared = r*r/((1+u)*(1+v))
        check(squared == r**4/(r*(r+(u+v+u*v)*r)), "projection equality")
        check(squared < r**4/(r*(r+(u+v)*r)), "missing mixed term")
    # At alpha=1/2 the two arms contribute L whose square is rational.
    for k in (64, 256, 1024):
        m, delta = k**6, F(1, k)
        r, t = (1+delta)/2, (1-delta)/(2*m)
        upper = 2*delta**2 + delta**3
        check(upper > delta**2/r and (upper-delta**2/r)**2 >= (2*m)**2*t**3/r,
              "two-arm upper bound")
        check(upper**4 < delta**7, "p=7/5 should fail")


def arrays():
    count = equal = 0
    for a in range(13):
        for b in range(13-a):
            for c in range(13-a-b):
                raw = (a, b, c, 12-a-b-c)
                w = [x/12 for x in raw]
                rows = (w[0]+w[1], w[2]+w[3])
                cols = (w[0]+w[2], w[1]+w[3])
                flat = len({x for x in raw if x}) == 1
                rectangular = raw[0]*raw[3] == raw[1]*raw[2]
                for s in (0.25, 0.5, 0.75):
                    p = 2/(1+s)
                    n = sum(x*x/(rows[i//2]*cols[i%2])**s for i, x in enumerate(w) if x)
                    rhs = sum(x**p for x in w)**(2/p)
                    ge(n, rhs, "pure array")
                    check((abs(n-rhs) < TOL) == (flat and rectangular), ("pure equality", raw))
                    equal += int(flat and rectangular)
                    count += 1
    check((count, equal) == (1365, 27), "array coverage")
    return count, equal


def adj(a):
    return [[x.conjugate() for x in col] for col in zip(*a)]


def tr(a):
    t = sum(row[i] for i, row in enumerate(a))
    close(t.imag, 0, "real trace")
    return t.real


def mul(a, *rest):
    for b in rest:
        check(len(a[0]) == len(b), "product shape")
        cols = list(zip(*b))
        a = [[sum(x*y for x, y in zip(row, col)) for col in cols] for row in a]
    return a


def scale(a, s):
    return [[x*s for x in row] for row in a]


def add(a, b, s=1):
    check((len(a), len(a[0])) == (len(b), len(b[0])), "sum shape")
    return [[x+s*y for x, y in zip(u, v)] for u, v in zip(a, b)]


def err(a, b):
    return max(abs(t) for row in add(a, b, -1) for t in row)


def diag(v):
    return [[x if j == i else 0 for j in range(len(v))] for i, x in enumerate(v)]


def eigh(a):
    """Complex Hermitian Jacobi iteration with checks of the eigensystem."""
    n = len(a)
    b, v = [row[:] for row in a], diag([1]*n)
    check(err(a, adj(a)) < 1e-9 and n >= 2, "Hermitian input")
    for _ in range(50*n*n):
        size, i, j = max((abs(b[i][j]), i, j) for j in range(n) for i in range(j))
        if size < 2e-14:
            break
        tau = (b[j][j].real-b[i][i].real)/(2*size)
        t = copysign(1, tau)/(abs(tau)+hypot(1, tau))
        c = 1/hypot(1, t)
        z = c*t*b[i][j]/size
        for mat in (v, b):
            for row in mat:
                x, y = row[i], row[j]
                row[i], row[j] = c*x-z.conjugate()*y, z*x+c*y
        for k in range(n):
            x, y = b[i][k], b[j][k]
            b[i][k], b[j][k] = c*x-z*y, z.conjugate()*x+c*y
    else:
        raise ArithmeticError("Jacobi did not converge")
    vals = [row[i].real for i, row in enumerate(b)]
    check(err(mul(adj(v), v), diag([1]*n)) < 1e-10, "orthonormal basis")
    check(err(mul(v, diag(vals), adj(v)), a) < 1e-10, "spectral reconstruction")
    return vals, v


def spectrum(a):
    v = sorted(eigh(a)[0], reverse=True)
    ge(v[-1], 0, "positivity")
    return [max(0, x) for x in v]


def function(a, f):
    vals, v = eigh(a)
    ge(min(vals), 0, "positive input")
    return mul(v, diag([f(x) if x > 1e-11 else 0 for x in vals]), adj(v))


def power(a, p):
    return function(a, lambda x: x**p)


def labels(shape):
    return list(product(*(range(m) for m in shape)))


def trace_out(a, shape, i):
    other = labels(shape[:i]+shape[i+1:])
    indices = {x:k for k, x in enumerate(labels(shape))}
    def at(x, k):
        return indices[x[:i]+(k,)+x[i:]]
    return [[sum(a[at(x, k)][at(y, k)] for k in range(shape[i])) for y in other]
            for x in other]


def extend(a, shape, i):
    index = {x:k for k, x in enumerate(labels(shape[:i]+shape[i+1:]))}
    def pos(x):
        return index[x[:i]+x[i+1:]]
    return [[a[pos(x)][pos(y)] if x[i] == y[i] else 0 for y in labels(shape)]
            for x in labels(shape)]


def signs(m, shape, i):
    n = shape[i]
    reduced = shape[:i]+shape[i+1:]
    c = scale(trace_out(m, shape, i), 1/n)
    mean = diag([0]*len(c))
    for signs_i in product((-1, 1), repeat=n):
        u = [[signs_i[x[i]]/sqrt(n) if x[:i]+x[i+1:] == y else 0 for y in labels(reduced)]
             for x in labels(shape)]
        mean = add(mean, power(mul(adj(u), m, u), 0.5), 1/(2**n))
    lower = function(c, lambda x: x/sqrt(x+2/n))
    ge(min(eigh(add(mean, lower, -1))[0]), 0, "sign compression")
    return scale(trace_out(mean, reduced, 0), 1/reduced[0])


def matrices():
    rng = Random(20261227)
    nr = local = reg = noncommuting = transpose_error = 0
    for a, b, d, e in ((2, 3, 2, 2), (3, 2, 2, 2), (2, 2, 3, 1), (2, 2, 3, 2)):
        shape, aux = (a, b, d), (a, b, e)
        psi = {i:complex(rng.randint(-5, 5), rng.randint(-5, 5)) for i in labels(shape+(e,))}
        norm = sqrt(sum(abs(x)**2 for x in psi.values()))
        w = [[psi[i+(l,)]/norm for l in range(e)] for i in labels(shape)]
        x = [[psi[i,j,k,l]/norm for i,j,l in labels(aux)] for k in range(d)]
        m = mul(w, adj(w))
        # Form H separately, without transposing X*X.
        y = [list(row) for row in zip(*x)]
        h = mul(y, adj(y))
        p = extend(trace_out(h, aux, 0), aux, 0)
        q = extend(trace_out(h, aux, 1), aux, 1)
        noncommuting += int(err(mul(p, q), mul(q, p)) > 1e-5)
        purity = tr(mul(m, m))
        close(tr(mul(p, q)), purity, "purity")
        r, c = trace_out(m, shape, 1), trace_out(m, shape, 0)
        B = trace_out(r, (a, d), 0)
        close(err(B, mul(x, adj(x))), 0, "third marginal")
        vals = spectrum(B)
        z = power(p, 0.5)
        weights = spectrum(mul(z, q, z))
        for s in (0.25, 0.5, 0.75):
            A = trace_out(power(r, 1-s), (a, d), 0)
            D = trace_out(power(c, 1-s), (b, d), 0)
            n = tr(mul(A, D))
            pinv, qinv = power(p, -s), power(q, -s)
            close(n, tr(mul(h, pinv, h, qinv)), "complementary formula")
            close(err(A, mul(x, list(zip(*pinv)), adj(x))), 0, "ordinary transpose")
            transpose_error += int(err(A, mul(x, pinv, adj(x))) > 1e-5)
            power_p = 2/(1+s)
            ge(n*purity**s, sum(t**power_p for t in vals)**(2/power_p), "full estimate")
            for k in range(1, d+1):
                ge(n*sum(weights[:k])**s, sum(t**power_p for t in vals[:k])**(2/power_p),
                   "partial estimate")
                local += 1
            nr += 1
        D0, A0 = signs(m, shape, 0), signs(m, shape, 1)
        for u,v in ((0.01, 0.03), (2/b, 2/a)):
            A = scale(trace_out(function(scale(r, 1/b), lambda x:x/sqrt(x+u)), (a,d), 0), 1/a)
            D = scale(trace_out(function(scale(c, 1/a), lambda x:x/sqrt(x+v)), (b,d), 0), 1/b)
            n = tr(mul(A, D))
            if u == 2/b:
                ge(tr(mul(A0, D0)), n, "averaged overlap")
            for k in range(1, d+1):
                denom = sqrt(purity/(a*b)+(u+v+u*v)*k)
                strong = sum((x/(a*b))**(4/3) for x in vals[:k])**1.5/denom
                weak = (sum(vals[:k])/(a*b))**2/(sqrt(k)*denom)
                ge(n, strong, "regularization")
                ge(strong, weak, "regularization, scalar step")
                reg += 1
    check((nr, local, reg) == (12, 30, 20), "matrix coverage")
    check(noncommuting >= 2 and transpose_error >= 2, "missing noncommuting or transpose controls")
    return nr, local, reg, noncommuting, transpose_error


if __name__ == "__main__":
    exact_controls()
    n, eq = arrays()
    m, k, t, nc, wrong = matrices()
    print("PASS exact p=3/2 controls (2), p=7/5 controls (3)")
    print("PASS projection equalities and missing mixed term (2)")
    print(f"PASS arrays {n}, equality cases {eq}")
    print(f"PASS full {m}, partial {k}, regularized {t}, sign averages 8")
    print(f"PASS noncommuting pairs {nc}, wrong transpose detected {wrong} times")
