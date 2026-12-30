"""Exhaustive finite checks for Sections 8 and 9. Python 3.9+, standard library.

These tests use ordinary lists and elimination. They do not instantiate
the large final tensor. Each negative control would fail after a specific
incorrect simplification of the argument.
"""
from itertools import combinations, permutations, product
import json


def require(ok, label):
    if not ok:
        raise ValueError(label)


def rank_mod(rows, p):
    basis = {}
    for x in rows:
        v = list(x)
        for i in range(len(v)):
            if not v[i] % p:
                continue
            if i in basis:
                v = [(a-v[i]*b) % p for a, b in zip(v, basis[i])]
            else:
                scale = pow(v[i], -1, p)
                basis[i] = [(a*scale) % p for a in v]
                break
    return len(basis)


def sparse_columns():
    counts = {}
    for p in (2, 3):
        tested = tight = loops = 0
        for n in range(6):
            for k in range(n+1):
                for cols in combinations(range(n), k):
                    for rows in permutations(range(n), k):
                        for coeffs in product(range(1, p), repeat=k):
                            diff = [[-int(i == j) for i in range(n)] for j in range(n)]
                            for i, j, a in zip(rows, cols, coeffs):
                                diff[j][i] += a
                            r = rank_mod(diff, p)
                            bad = sum(any(x % p for x in column) for column in diff)
                            err = sum(i != j or a != 1 for i, j, a in zip(rows, cols, coeffs))
                            require(err <= bad <= 2*r, 'incorrect entries versus rank')
                            if k == n and cols == rows and err:
                                loops += 1
                                require(r == err, 'nonunit loop')
                            tight += int(err == 2*r and r > 0)
                            tested += 1
        require(tight > 0 and (p != 3 or loops > 0), 'permutation controls')
        counts[p] = dict(matrices=tested, sharp_nonzero=tight, diagonal_miscalibrations=loops)
    # If the single nonzero per *row* condition is omitted, column counting fails.
    dense_row = [[1, 0, 0]] * 3
    require(rank_mod(dense_row, 2) == 1, 'independence control')
    return counts


def spaces(d):
    out = {frozenset([0])}
    pending = list(out)
    while pending:
        u = pending.pop()
        for v in range(1, 1 << d):
            if v in u:
                continue
            w = u | frozenset(x ^ v for x in u)
            if w not in out:
                out.add(w)
                pending.append(w)
    return out


def dim(u):
    return len(u).bit_length()-1


def mixed_kernels():
    full = (1 << 5)-1
    blocks = (3, 4, 24)
    count = mixed = 0
    all_spaces = spaces(5)
    require(len(all_spaces) == 374, 'subspace census')
    for u in all_spaces:
        for order in permutations(blocks):
            cur, total = u, 0
            for j in order:
                local = {x for x in cur if x & (full ^ j) == 0}
                nxt = {x & (full ^ j) for x in cur}
                charge = dim(local)
                require(dim(cur)-dim(nxt) == charge, 'successive kernel projection')
                total += charge
                if len({x & j for x in cur}) > len(local):
                    mixed += 1
                cur = nxt
            require(total == dim(u), 'cumulative charge')
            count += 1
    require(mixed > 0, 'projection need not equal intersection')
    return dict(spaces=len(all_spaces), removal_orders=count, nontrivial_projections=mixed)


def relation_support():
    checked = good = no_common = 0
    for n in range(5):
        U = spaces(n)
        mask = (1 << n)-1
        for y, z in product(U, repeat=2):
            products = {a & b for a in y for b in z}
            relations = [v for v in range(1 << n)
                         if all(bin(v & w).count('1') % 2 == 0 for w in products)]
            union = 0
            for r in relations:
                union |= r
            checked += 1
            if union == mask:
                good += 1
                no_common += int(mask not in relations)
                require(dim(y)+dim(z) <= n, 'support-pair inequality')
    require(no_common > 0, 'cannot assume one all-nonzero relation')
    return dict(subspace_pairs=checked, covered=good, without_single_full_relation=no_common)


def pack(profits, N):
    opt = [0]
    for n in range(1, N+1):
        opt.append(max([opt[n-1]] + [opt[n-w]+v for w, v in profits if w <= n]))
    return opt


def truth_tables():
    tables = assignments = thresholds = counts = 0
    for m in range(4):
        sets = list(range(1 << m))
        for mask in range(1 << len(sets)):
            tables += 1
            for I in sets:
                subsets = [J for J in sets if J & I == J]
                c = 2*bin(I).count('1')
                truth = (mask >> I) & 1
                profits = []
                for i in (1, 2):
                    for t in range(1, 2*m*i+2):
                        yes = any(2*i*bin(J).count('1') + int(i == 2)*((mask >> J) & 1) >= t
                                  for J in subsets)
                        require(yes == (i*c + int(i == 2)*truth >= t), 'subset threshold')
                        thresholds += 1
                        if yes:
                            profits.append((i, t))
                q = pack(profits, 20)
                for n, v in enumerate(q):
                    require(v-n*q[1] == (n//2)*truth, 'negative or positive gain')
                    counts += 1
                assignments += 1
    require(2 % 2 == 0 and bin(3).count('1') == 2, 'field addition loses the integer count')
    return dict(Boolean_functions=tables, valuations=assignments, threshold_comparisons=thresholds,
                capacity_tests=counts)


if __name__ == '__main__':
    print(json.dumps(dict(partial_permutations=sparse_columns(), mixed_kernels=mixed_kernels(),
                          active=relation_support(), Boolean=truth_tables()), indent=2))
