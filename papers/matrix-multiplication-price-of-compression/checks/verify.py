"""Independent rational checks.  Uses interpolation on exact nodal values."""
from fractions import Fraction as Q
from functools import lru_cache
from itertools import permutations, product
from math import comb

H = Q(1089, 500)
RIGHT = Q(63, 8)


def require(condition, label):
    if not condition:
        raise ArithmeticError(label)


def residuals(k, s, m, h=H):
    # The linear residual after clearing the factor 4 s m (1-m).
    u = 4*s*m*(1-m)*(h+s*s/20-1-k)
    u += 2*((1-m)+m*k*k)-s*s*m*m*(1-m)
    return u, k*u*u-(s*s*m*(1-m))**2*(k*m*m+(1-m)**2)


@lru_cache(None)
def inverse(n):
    # Equispaced evaluation matrix of the degree-n Bernstein basis.
    xs = [Q(j, n) for j in range(n+1)] if n else [Q(0)]
    mat = [[comb(n, j)*x**j*(1-x)**(n-j) for j in range(n+1)]
           + [Q(i == j) for j in range(n+1)] for i, x in enumerate(xs)]
    for j in range(n+1):
        col = next(i for i in range(j, n+1) if mat[i][j])
        mat[j], mat[col] = mat[col], mat[j]
        pivot = mat[j][j]
        mat[j] = [a/pivot for a in mat[j]]
        for i in range(n+1):
            if i != j:
                mat[i] = [a-mat[i][j]*b for a, b in zip(mat[i], mat[j])]
    return [row[n+1:] for row in mat]


def transpose(table):
    return [list(row) for row in zip(*table)]


def interpolate(values):
    inv = inverse(len(values[0])-1)
    return [[sum(a*b for a, b in zip(row, w)) for w in inv] for row in values]


def controls(fun, lo, bot, p, q):
    xs = [lo+(RIGHT-lo)*j/p for j in range(p+1)]
    ys = [bot+(1-bot)*i/q for i in range(q+1)] if q else [bot]
    grid = [[fun(x, y) for y in ys] for x in xs]
    data = transpose(interpolate(transpose(interpolate(grid))))
    # Compare with evaluations away from every original grid.
    x, y = Q(3, 11), Q(8, 13)
    check = sum(c*comb(p, i)*x**i*(1-x)**(p-i)*comb(q, j)*y**j*(1-y)**(q-j)
                for i, row in enumerate(data) for j, c in enumerate(row))
    require(check == fun(lo+x*(RIGHT-lo), bot+y*(1-bot)), "interpolation")
    return data


def halves(row):
    left, right = [], []
    while row:
        left.append(row[0])
        right.append(row[-1])
        row = [(x+y)/2 for x, y in zip(row, row[1:])]
    return left, right[::-1]


def cover(grids, depth=0):
    require(grids and all(g and g[0] for g in grids), "empty control net")
    if min(x for g in grids for row in g for x in row) >= 0:
        return 1, sum(len(g)*len(g[0]) for g in grids), depth, Q(1, 2**depth)
    require(depth < 16, "unresolved cell")
    children = [[], []]
    split_s = depth % 2 == 0 or len(grids[0][0]) == 1
    for g in grids:
        lines = transpose(g) if split_s else g
        for side, net in enumerate(zip(*(halves(row) for row in lines))):
            children[side].append(transpose(net) if split_s else list(net))
    a, b = (cover(part, depth+1) for part in children)
    return a[0]+b[0], a[1]+b[1], max(a[2], b[2]), a[3]+b[3]


def certificate():
    d = 1 + Q(23,40)*RIGHT - H - RIGHT**2/20
    require(d*d < Q(1,12) and RIGHT/10 > Q(23,40), "large s")
    one = controls(lambda s, m: 1 + 2*(H-1)*s - s*s + s**3/10,
                   Q(1,2), Q(0), 3, 0)
    results = [cover([one])]
    for k in range(1, 15):
        results.append(cover([
            controls(lambda s, m: residuals(k, s, m)[j],
                     Q(k+1, 2), Q(1, k+1), p, q)
            for j, (p, q) in enumerate(((3, 3), (6, 8)))]))
    require(len(results) == 15 and all(r[3] == 1 for r in results), "cover")
    print("Bernstein roots, leaves, coefficients, maximum depth:",
          len(results), sum(r[0] for r in results), sum(r[1] for r in results),
          max(r[2] for r in results))
    # Smaller intercept really fails on the auxiliary envelope J_s.
    k, s, m = 3, Q(109,20), Q(21,50)
    require(m > (1-m)/k > 1/(2*s), "inactive witness")
    require(min(residuals(k,s,m)) >= 0, "positive witness")
    require(min(residuals(k,s,m,Q(217,100))) < 0, "intercept mutation survived")
    print("Rejected intercept 217/100 at k=3, s=109/20, m=21/50")


def triangles():
    # Rows are coefficients for X, Y and output order 11,12,21,22.
    terms = [
        ((1,0,0,1), (1,0,0,1), (1,0,0,1)),
        ((0,0,1,1), (1,0,0,0), (0,0,1,-1)),
        ((1,0,0,0), (0,1,0,-1), (0,1,0,1)),
        ((0,0,0,1), (-1,0,1,0), (1,0,1,0)),
        ((1,1,0,0), (0,0,0,1), (-1,1,0,0)),
        ((-1,0,1,0), (1,1,0,0), (0,0,0,1)),
        ((0,1,0,-1), (0,0,1,1), (1,0,0,0))]

    def defects(ts):
        bad = []
        for i,p,j,r,q,k in product(range(2), repeat=6):
            got = sum(x[2*i+p]*y[2*q+k]*w[2*r+j] for x,y,w in ts)
            if got != int((i,p,j) == (r,q,k)):
                bad.append((i,p,j,r,q,k))
        return bad
    require(len(terms) == 7 and not defects(terms), "mixed tensor")
    mass = sum(sum(map(abs,x))*sum(map(abs,y))*sum(map(abs,w)) for x,y,w in terms)
    require(mass == 32 and defects(terms[:-1]), "missing product survived")
    print("All 64 mixed coefficients verified. Mass", mass, "Missing product rejected")


def majorities():
    checked = 0
    for n in (1,3,5,7):
        c = Q(comb(n-1,(n-1)//2), 2**(n-1))
        signs = list(product((-1,1), repeat=n))
        for x in signs:
            totals = [0]*n
            for sigma in signs:
                vote = 1 if sum(i*j for i,j in zip(x,sigma)) > 0 else -1
                totals = [i+j*vote for i,j in zip(totals,sigma)]
            require(totals == [v*c*len(signs) for v in x], "sign average")
            checked += n
    print("Signed majority coordinate identities:", checked)


def permutation_traces():
    # n=3, auxiliary dimension 2.  K_0 is the identity, J_0 a reflector.
    n, d = 3, 2
    r = range(n*d)
    v = (1, 2, -3, 1, 2, 3)
    eye = [[Q(i==j) for j in r] for i in r]
    denom = sum(x*x for x in v)
    j0 = [[eye[i][j]-Q(2*v[i]*v[j], denom) for j in r] for i in r]

    def mm(a, b):
        return [[sum(x*y for x,y in zip(row,col)) for col in zip(*b)]
                for row in a]

    def inner(a, b):
        return sum(x*y for row, col in zip(a,b) for x,y in zip(row,col))

    def root(c):
        # Strictly positive definite, with trace smaller than one.
        z = [[(i*j+c*i+j+c*c) % 7 - 3 for j in r] for i in r]
        gram = mm(transpose(z),z)
        return [[(eye[i][j]+gram[i][j])/256 for j in r] for i in r]

    def partial(x):
        return [[sum(x[d*a+i][d*a+j] for a in range(n)) for j in range(d)]
                for i in range(d)]

    def block(x,a,b):
        return [[x[d*a+i][d*b+j] for j in range(d)] for i in range(d)]

    k, jr = root(2), root(3)
    j = mm(j0,jr)
    require(mm(transpose(j0),j0)==eye, "polar factor")
    require(mm(k,jr)!=mm(jr,k), "commuting test")
    fw = inner(partial(k), partial(jr))/n
    other = mm(transpose(k),j0)
    rev = sum(inner(block(j,a,b),transpose(block(other,a,b)))
              for a,b in product(range(n),repeat=2))/n
    sums = [Q(0), Q(0)]
    biased = Q(0)
    count = 0
    for perm in permutations(range(n)):
        for signs in product((-1,1),repeat=n):
            # S acts on the block rows of each right factor.
            def apply(x):
                return [[signs[i//d]*v for v in x[d*perm[i//d]+i%d]]
                        for i in r]
            w = apply(transpose(j0))
            x = mm(k, apply(transpose(j)))
            score = inner(w,x)
            sums[0] += score
            sums[1] += inner(w,transpose(x))
            if len(set(signs)) == 1:
                biased += score
            count += 1
    require(count == 48 and sums == [count*fw,count*rev], "permutation traces")
    require(rev**2 <= inner(k,k)*inner(j,j)/(n*n), "cross bound")
    require(biased != 12*fw, "shared sign survived")
    print("Permutation samples", count, "forward", fw, "reverse", rev,
          "shared sign rejected")


def guard():
    gain = 4
    k, width = 16384, 255
    ceiling = Q(2*(2**32-1), width*width*k)
    a = 1-H/gain
    require(20*a == Q(911,100) > ceiling, "exact range")
    rel2 = (a-ceiling/20)**2/a * width**4 / ((width**2+1)**2+k-1)
    require(Q(77574,10**6)**2 < rel2 < Q(77575,10**6)**2, "relative error")
    print("Protected range ceiling", ceiling, "relative error lower bound > 7.7574%")


if __name__ == "__main__":
    certificate()
    triangles()
    majorities()
    permutation_traces()
    guard()
