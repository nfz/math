"""Exact local checks for Section 7. No external packages, files or services."""
from itertools import combinations, product
from fractions import Fraction as F
from math import isqrt, prod


def require(condition, label):
    if not condition:
        raise ArithmeticError(label)


def subsets(ground):
    x = ground
    while (x := (x-1) & ground):
        yield x


def crosses(edge, side):
    return bool(edge & side and edge & ~side)


def cut_size(edges, side):
    return sum(crosses(e, side) for e in edges)


def eliminate(vertices, edges, v):
    """Use flags for vertices. Return the actual groups of original edge IDs."""
    w = vertices ^ v
    sides = tuple(subsets(w))
    pairs = list(combinations([1 << i for i in range(vertices.bit_length()) if w & (1 << i)], 2))
    raw = {x: cut_size(edges, x) for x in sides}
    pair = {(i, j): min(raw[x] for x in sides if bool(i & x) != bool(j & x)) for i, j in pairs}
    need = [max(value for (i, j), value in pair.items() if bool(i & x) != bool(j & x)) for x in sides]
    keep = [e for e in edges if not e & v]
    active = [(e ^ v, (i,)) for i, e in enumerate(edges) if e & v]
    groups = []
    while active:
        h = [cut_size(keep, x)+sum(bool(x & f) for f, _ in active) for x in sides]
        require(all(val >= bound for val, bound in zip(h, need)), "intermediate cut loss")
        tight = [x for x, hx, bound in zip(sides, h, need) if hx == bound]
        single = next((i for i, (f, _) in enumerate(active)
                       if all(f & ~x for x in tight)), None)
        if single is not None:
            f, ids = active.pop(single)
            keep.append(f)
            groups.append(ids)
            continue
        pair = next(((i, j) for i, j in combinations(range(len(active)), 2)
                     if all(not (active[i][0] & x and active[j][0] & x) for x in tight)), None)
        require(pair is not None, "no legal split")
        i, j = pair
        b, js = active.pop(j)
        a, ids = active.pop(i)
        require(not (a & b), "merged footprints intersect")
        active.append((a | b, ids + js))
    return groups


def audit(vertices, edges, v):
    groups = eliminate(vertices, edges, v)
    incident = [i for i, e in enumerate(edges) if e & v]
    require(sorted(i for ids in groups for i in ids) == incident, "lost or reused edge")
    # Reconstruct directly from input and returned groups, without intermediate counts.
    out = [e for e in edges if not v & e]
    for ids in groups:
        require(len({edges[i] for i in ids}) == len(ids), "repeated edge in one group")
        union = 0
        for i in ids:
            require(not (union & edges[i] & ~v), "overlap in reconstructed group")
            union |= edges[i]
        footprint = union & ~v
        if footprint & (footprint-1):
            out.append(footprint)
    w = vertices ^ v
    before = {x: cut_size(edges, x) for x in subsets(vertices)}
    after = {x: cut_size(out, x) for x in subsets(w)}
    for i, j in combinations([1 << k for k in range(vertices.bit_length()) if w & (1 << k)], 2):
        original = min(b for x, b in before.items() if i & x and not j & x)
        result = min(b for x, b in after.items() if i & x and not j & x)
        require(result >= original, "terminal connectivity in reconstructed graph")
    return sum(len(ids) > 1 for ids in groups)


def eliminate_cases():
    counts, merges = [], 0
    # All simple hypergraphs on four sites, including disconnected cases.
    # All simple ordinary graphs on five sites. Test every elimination vertex.
    for n in (4, 5):
        vertices = (1 << n)-1
        possible = [e for e in range(1, vertices+1) if bin(e).count("1") >= 2
                    and (n == 4 or bin(e).count("1") == 2)]
        count = 0
        for mask in range(1 << len(possible)):
            edges = [e for i, e in enumerate(possible) if mask & (1 << i)]
            for i in range(n):
                merges += audit(vertices, edges, 1 << i)
                count += 1
        counts.append(count)
    extra = [[3, 3, 5, 5, 9, 9, 6, 10, 12], [7, 7, 11, 11, 13, 13, 14, 14],
             [15, 3, 3, 7, 11, 10, 6, 12, 12], [15, 15, 15, 15]]
    for edges in extra:
        for v in (1, 2, 4, 8):
            merges += audit(15, edges, v)
    require(counts == [8192, 5120] and merges > 0, "exhaustion counts")
    print(f"PASS elimination | {sum(counts)+16} graph/vertex cases, all terminal pairs | {merges} nonsingleton groups")


def singleton_budget():
    """Pairwise minima alone do not pay for the projection at the deleted site."""
    a, b, c, v = 1, 2, 4, 8
    w = a | b | c
    for m in (4, 16, 64, 256):
        # Log base two: ac, ab, av have weights 1, 2, 2 before reducing av to 3/2.
        keep = [a | c]*m + [a | b]*(2*m)
        edges = keep + [a | v]*(3*m//2)
        incident = tuple(range(len(keep), len(edges)))
        before = {x: cut_size(edges, x) for x in subsets(w | v)}
        require(min(before.values()) == m and {x for x, val in before.items() if val == m}
                == {c, a | b | v}, "unique tree minimum")
        # One group of all av copies has the same footprint after deduplication.
        # Compare it with the groups returned by removing v whenever possible.
        for groups, expected in (([incident], F(1, m)), (eliminate(w | v, edges, v), F(3, 2))):
            require(sorted(i for ids in groups for i in ids) == list(incident), "tree partition")
            types = [{edges[i] for i in ids} for ids in groups]
            require(all(t == {a | v} for t in types), "tree singleton footprints")
            after = {x: cut_size(keep + [a]*len(types), x) for x in subsets(w)}
            for i, j, rate in ((a, b, 2), (a, c, 1), (b, c, 1)):
                for cuts in (before, after):
                    require(min(val for x, val in cuts.items() if i & x and not j & x)
                            == rate*m, "tree terminal pair minimum")
            budget = F(sum(len(t) for t in types), m)
            require(budget == expected, "restricted singleton budget")
    print("PASS singleton budget | M=4,16,64,256 | same pair minima 2,1,1 | grouped 1/M, trim first 3/2")


def covariance():
    cases = 0
    for size, h in ((2, 1), (2, 2), (2, 3), (2, 4), (3, 2), (3, 3)):
        tuples = list(product(range(size), repeat=h))
        g = {(a, b): 0 for a, b in product(tuples, repeat=2)}
        number = 0
        for shift in product(range(size), repeat=h-1):
            for signs in product((-1, 1), repeat=size):
                # Contracted coefficients divided by size**((h-1)/2).
                row = {(i,)+tuple((i+x) % size for x in shift): signs[i] for i in range(size)}
                for a, b in product(row, repeat=2):
                    g[a, b] += size**(h-1)*row[a]*row[b]
                # Every surviving input assignment has squared mass size**(h-1)/size**h.
                require(len(row)*size**(h-1) == size**h, "output norm")
                for axis in range(h):
                    require(len({a[axis] for a in row}) == size, "shifted label isometry")
                number += 1
        require(all(v == number*(a == b) for (a, b), v in g.items()), "isotropic functional")
        cases += number

    # The unequal 2-by-3 series contraction uses injections, including their ordering.
    from itertools import permutations
    g, number = {}, 0
    for injection in permutations(range(3), 2):
        for signs in product((-1, 1), repeat=2):
            row = {(i, injection[i]): signs[i] for i in range(2)}
            for a, b in product(row, repeat=2):
                g[a, b] = g.get((a, b), 0)+3*row[a]*row[b]
            number += 1
    tuples = list(product(range(2), range(3)))
    require(all(g.get((a, b), 0) == number*(a == b) for a, b in product(tuples, repeat=2)),
            "rectangular covariance")
    print(f"PASS contractions | {cases} shifted sign functionals and {number} injection draws")


def cut_products(sizes):
    edges = (3, 12, 5, 10, 9, 6)
    return [prod(d for e, d in zip(edges, sizes) if crosses(e, x)) for x in range(1, 8)]


def strict_cut():
    # Graph masks. Vertices 0,1,2 on one side and 3,4 on the other.
    def test(vertices, data, chosen):
        products = {side: prod(d for e, d in data if crosses(e, side))
                    for side in subsets(vertices)}
        require(min(products.values()) == 30, "minimum cut preserved")
        require({x for x, val in products.items() if val == 30} ==
                {chosen, vertices ^ chosen}, "unique unoriented cut")
        return min(val for side, val in products.items() if bool(side & 8) != bool(side & 16))

    # Keep the entire 2*3*5 crossing product. Restrict only the two internal edges at 0.
    original = [(9, 2), (18, 3), (12, 5), (3, 7), (5, 11), (6, 13), (24, 37)]
    restricted = original[:3] + [(3, 6), (5, 3)] + original[5:]
    for graph in (original, restricted):
        test(31, graph, 7)
    # Pair equal factors, union their endpoints and erase the contracted vertex.
    def join(e, f, vertex):
        require(e[1] == f[1] and e[0] & vertex and f[0] & vertex, "matching factors")
        return ((e[0] | f[0]) & ~vertex, e[1])

    first = [join((9, 2), (3, 2), 1), join((3, 3), (5, 3), 1),
             (18, 3), (12, 5), (6, 13), (24, 37)]
    test(30, first, 6)
    # The new 1--2 capacity is 3*13. Keep 5*2 so the cut isolating 2 costs 50.
    # Pair the factor 5. The other factor leaves only a local unit vector at 1.
    second_input = [first[0], (18, 3), (12, 5), (6, 10), (24, 37)]
    test(30, second_input, 6)
    second = [first[0], (18, 3), join((12, 5), (6, 5), 4), (24, 37)]
    require(test(26, second, 2) == 111, "final pair cut")
    print("PASS strict cut | 5 -> 4 -> 3 vertices, minimum 30 throughout, final terminal product 111")


def layers():
    require(sorted(cut_products([2, 2, 3, 3, 5, 5])) == [30]*4+[36, 100, 225], "opposite edges")
    require(min(cut_products([2, 2, 2, 2, 2, 3])) == min(cut_products([2]*6)) == 8, "restriction")
    for classes in combinations(range(3), 2):
        layer = [2 if i in classes else 1 for i in range(3) for _ in range(2)]
        require(min(cut_products(layer)) == 4, "layer cut")
    gaps = {}
    for n in range(1, 257):
        # Three cycles, each carrying the exact integer floor of one real base to power n.
        a, b, c = (isqrt(u**n // v**n) for u, v in ((6, 5), (10, 3), (15, 2)))
        sizes = (a*b, a*c, b*c)
        require(all(d <= target**n for d, target in zip(sizes, (2, 3, 5))), "layer capacity")
        low = (a*b*c)**2
        require(min(cut_products([d for d in sizes for _ in range(2)])) == low, "common cut")
        gap = 1-F(low, 30**n)
        require(gap >= 0 and gap*gap <= 36*F(5, 6)**n, "exponential estimate")
        if n in (32, 128, 256):
            gaps[n] = gap
    require(gaps[128] < F(1, 50000) and gaps[256] < F(1, 10**9), "power precision")
    print("PASS layers | opposite sizes 2,3,5 | powers 1..256 | certified gaps "+
          ", ".join(f"N={n} < {(int(10**12*g)+1)}/10^12" for n, g in gaps.items()))


if __name__ == "__main__":
    eliminate_cases()
    singleton_budget()
    covariance()
    strict_cut()
    layers()
