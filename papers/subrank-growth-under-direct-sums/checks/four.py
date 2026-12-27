"""Independent finite checks of rank-one bases and simultaneous quotients."""
from collections import Counter
from itertools import product
import json


def require(ok, why):
    if not ok:
        raise ValueError(why)


def product_matrix(rows, columns):
    return {(i, j): 1 for i in rows for j in columns}


def update(Z, M, a, p):
    for cell, z in M.items():
        u = (Z.get(cell, 0)+a*z) % p
        if u:
            Z[cell] = u
        else:
            Z.pop(cell, None)


def affine_test():
    # x^2 = y, y+z = w, z=1, w=0
    gates = [({(i, 0): 1, (0, i): -1}, 0) for i in range(1, 5)]
    gates += [({(1, 1): 1, (0, 2): -1}, 0),
              ({(2, 0): 1, (3, 0): 1, (0, 4): -1}, 0),
              ({(3, 0): 1}, 1), ({(4, 0): 1}, 0)]
    t = len(gates)
    n = 5+2*t
    basic = {(0, 0): 1}
    equations = [({(0, 0): 1}, 1)]
    reserved = set()
    for g, (f, c) in enumerate(gates):
        u, w = 5+2*g, 6+2*g
        if c:
            basic[w, w] = 1
        equations += [({(0, u): 1}, 0), ({(w, 0): 1}, 0),
                      ({**f, (u, u): -1, (w, w): 1}, c)]
        reserved.update([(0, u), (w, 0), (u, u), (w, w)])
    directions = []
    for i, j in product(range(5), repeat=2):
        if not i and not j:
            continue
        slack = [5+2*g+int(f[i, j] < 0) for g, (f, c) in enumerate(gates) if (i, j) in f]
        directions.append(((i, j), product_matrix([i]+slack, [j]+slack)))
    for g in range(t):
        u, w = 5+2*g, 6+2*g
        directions.append(((u, u), product_matrix([u, w], [u, w])))
    for i, j in product(range(n), repeat=2):
        if (i >= 5 or j >= 5) and (i, j) not in reserved:
            directions.append(((i, j), {(i, j): 1}))
    require(len(directions) == n*n-len(equations), "dimension mismatch")
    pivots = set()
    for pivot, M in directions:
        require(not (pivots & M.keys()) and M[pivot] == 1, "failure of triangularity")
        pivots.add(pivot)
        require(len({i for i, j in M})*len({j for i, j in M}) == len(M), "rank-one support")
    def values(Z):
        return [sum(c*Z.get(a, 0) for a, c in eq.items()) for eq, target in equations]
    target = [b for _, b in equations]
    require(values(basic) == target, "bad particular matrix")
    for pivot, M in directions:
        require(not any(values(M)), ("direction violates an equation", pivot))
    solutions = {}
    assignments = completed = 0
    for p in (2, 3, 5, 7, 11, 13):
        solutions[p] = []
        for x, y, z, w in product(range(p), repeat=4):
            assignments += 1
            if (x*x-y) % p or (y+z-w) % p or z != 1 or w:
                continue
            v = [1, x, y, z, w]
            Z = {(i, j): v[i]*v[j] % p for i, j in product(range(5), repeat=2)
                 if v[i]*v[j] % p}
            require(all((a-b) % p == 0 for a, b in zip(values(Z), target)), "affine system")
            update(Z, basic, -1, p)
            for pivot, M in directions:
                update(Z, M, -Z.get(pivot, 0), p)
            require(not Z, "cannot recover rank-one matrix from basis")
            solutions[p].append(x)
            completed += 1
        require(solutions[p] == [i for i in range(p) if (i*i+1) % p == 0], "wrong roots")
    return {"matrix_size": n, "affine_equations": len(equations),
            "rank_one_directions": len(directions), "group_size": 1+len(directions),
            "base_assignments": assignments, "affine_rank_one_expansions": completed,
            "solutions": solutions}


def binary_rank(data):
    basis = {}
    for row in data:
        while row:
            key = row.bit_length()
            if key not in basis:
                basis[key] = row
                break
            row ^= basis[key]
    return len(basis)


def line_map(n, kernel):
    # Quotient represented in the ambient space by zeroing a pivot.
    pivot = kernel & -kernel
    return [(1 << j) ^ (kernel if pivot == 1 << j else 0) for j in range(n)]


def quotient_pairs():
    # Two groups of sizes 2,1. Each uses a private two-column padding.
    # A0 and B0 have dimension 3 each, A1 and B1 dimensions 6,4.
    # Include kernels mixing both groups and mixing original with added spaces.
    hist = Counter()
    joint = 0
    trials = 0
    for b in range(1 << 7):
        bm = line_map(7, b)
        separate = [bm[3+2*(ell//2)+j] << (7*ell) for ell in range(3) for j in range(2)]
        for a in range(1 << 9):
            # Reduce by the image of all original row coordinates. This is
            # F2^6 / span(a_projected), independently of the original pivot.
            am = line_map(9, a)
            rows = [0]*9
            for j, packed in enumerate(separate):
                for pos in range(9):
                    if am[3+j] >> pos & 1:
                        rows[pos] ^= packed
            # Compute the rank of the flattening after projecting modulo A0
            # from its column vectors, by appending that subspace as columns.
            cols = [sum(((u >> j) & 1) << i for i, u in enumerate(rows)) for j in range(21)]
            got = binary_rank(cols+am[:3])-binary_rank(am[:3])
            require(got >= 6-int(a != 0)-2*int(b != 0), ("guard loss", a, b, got))
            if a & 7 and a >> 3 and b & 7 and b >> 3:
                joint += 1
            hist[got] += 1
            trials += 1
    return {"kernel_pairs_including_zero": trials, "both_mix_original_and_added": joint,
            "remaining_added_row_ranks": sorted(hist.items())}


def tag_tests():
    # Item 1 has two tags of size two. Item 2 has a single tag of size one.
    tag_positions = [[(0, 0), (1, 1)], [(2, 0), (3, 1)], [(4, 2)]]
    # Enumerate F2 quotient subspaces by row-reduced survival maps.
    def maps(d):
        from itertools import combinations
        for count in range(d+1):
            for pivots in combinations(range(d), count):
                free = [(i, j) for i, a in enumerate(pivots) for j in range(a+1, d)
                        if j not in pivots]
                for mask in range(1 << len(free)):
                    cols = [0]*d
                    for i, a in enumerate(pivots):
                        cols[a] = 1 << i
                    for q, (i, j) in enumerate(free):
                        if mask >> q & 1:
                            cols[j] ^= 1 << i
                    yield d-count, cols
    trials = dependent = both = no_single = 0
    for (a, A), (b, B) in product(maps(5), maps(3)):
        images = []
        for support in tag_positions:
            matrix = 0
            for i, j in support:
                for u in range(5):
                    if A[i] >> u & 1:
                        matrix ^= B[j] << (3*u)
            images.append(matrix)
        union = 0
        one_full_relation = False
        relations = []
        for word in range(1, 8):
            v = 0
            for i in range(3):
                if word >> i & 1:
                    v ^= images[i]
            if not v:
                union |= word
                relations.append(word)
        charge = 2*int(bool(union & 3))+int(bool(union & 4))
        require(charge <= a+b, ("unpaid item", a, b, images, union))
        inside = [z for i, z in enumerate(images) if union & (3 if i < 2 else 4)]
        require(binary_rank(images)-binary_rank(inside) == 3-len(inside),
                "surviving dependence")
        dependent += int(bool(union))
        both += int(charge == 3)
        no_single += int(bool(union) and union not in relations)
        trials += 1
    return {"tag_quotient_pairs": trials, "with_relations": dependent,
            "both_items_discarded": both, "no_one_binary_relation_on_union": no_single}


if __name__ == "__main__":
    print(json.dumps({"affine": affine_test(), "padding": quotient_pairs(),
                      "tags": tag_tests()}, indent=2))
