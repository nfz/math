"""Exact tests of the diagonal restriction formulas. Run with Python 3.9+."""
from collections import Counter
from itertools import product, permutations


def require(ok, message):
    if not ok:
        raise ValueError(message)


def source(d):
    """Every support triple of U_d in zero-based coordinates."""
    return [(0, i, i) for i in range(1, d)] + [
        (i, 0, i) for i in range(1, d)] + [(i, i, 0) for i in range(1, d)]


def construct(d, m):
    # Each slot h uses column zero in factor h and a distinct column elsewhere.
    copies = []
    size = min(d - 1, 3)
    for first in range(0, m, size):
        maps = ({}, {}, {})
        for slot, target in enumerate(range(first, min(first + size, m))):
            for factor in range(3):
                col = 0 if slot == factor else slot + 1
                require(col not in maps[factor], "overwritten column")
                maps[factor][col] = target
        copies.append(maps)
    return copies


def image(d, m, copies):
    # A partial permutation has unit coefficients. Count in Z before reduction.
    u = source(d)
    out = Counter()
    for a, b, c in copies:
        for f in (a, b, c):
            require(all(0 <= i < d and 0 <= j < m for i, j in f.items()), "index")
            require(len(set(f.values())) == len(f), "reused target")
        for i, j, k in u:
            if i in a and j in b and k in c:
                out[a[i], b[j], c[k]] += 1
    return out


def is_diagonal(d, m, copies):
    return image(d, m, copies) == Counter((i, i, i) for i in range(m))


def construction_checks():
    pairs = [(2, 2), (3, 3), (25, 25), (1024, 1024)]
    pairs.extend(product(range(4, 15), range(1, 25)))
    for d, m in pairs:
        copies = construct(d, m)
        require(is_diagonal(d, m, copies), (d, m, "wrong tensor"))
        expected = 2 if d < 4 else (m + 2) // 3
        require(len(copies) == expected, (d, m, "wrong cost"))
        if m == 3 * len(copies):
            first = [a[0] for maps in copies for a in maps]
            require(sorted(first) == list(range(m)), "failure of partition")
    # Destroy the last summand and then a column, preserving index validity.
    bad = construct(7, 7)
    require(not is_diagonal(7, 7, bad[:-1]), "missing block passed")
    a = bad[0][0]
    a[0], a[2] = a[2], a[0]
    perturbed = image(7, 7, bad)
    require(sum(perturbed.values()) == 7, "mutation should preserve mass")
    require(not is_diagonal(7, 7, bad), "off-diagonal mutation passed")
    return len(pairs)


def span(vectors):
    # Bit masks for vectors over F_2.
    ans = {0}
    for v in vectors:
        ans |= {x ^ v for x in ans}
    return frozenset(ans)


def binary_spaces(m):
    # Extend every known subspace by every vector until the lattice is closed.
    seen = {frozenset([0])}
    pending = list(seen)
    while pending:
        u = pending.pop()
        for v in range(1, 1 << m):
            if v in u:
                continue
            w = u | frozenset(x ^ v for x in u)
            if w not in seen:
                seen.add(w)
                pending.append(w)
    spaces = []
    for u in seen:
        annihilator = [z for z in range(1 << m)
                       if all(bin(x & z).count("1") % 2 == 0 for x in u)]
        axes = {i for i in range(m) if (1 << i) in u}
        require(len(annihilator) * len(u) == 1 << m, "duality")
        spaces.append((u, len(u).bit_length() - 1, annihilator, axes))
    return spaces


def slice_checks():
    total = feasible = tight = 0
    for m in range(1, 5):
        spaces = binary_spaces(m)
        for (_, p, x, ip), (_, q, y, iq) in product(spaces, repeat=2):
            # In the quotient by P,Q,R, D_m vanishes exactly when
            # (u_i v_i)_i belongs to R for all u in P^perp, v in Q^perp.
            needed = {a & b for a in x for b in y}
            for w, s, _, ir in spaces:
                total += 1
                if not needed.issubset(w):
                    continue
                feasible += 1
                require(m <= len(ip) + q + s, "first coordinate bound")
                require(m <= len(iq) + p + s, "second coordinate bound")
                require(m <= len(ir) + p + q, "third coordinate bound")
                h = 3 * max(p, q, s) - m
                require(m - len(ip | iq | ir) <= 3 * h, "uncovered axes")
                if p + q + s == m:
                    tight += 1
                    require(len(ip | iq | ir) == m, "missing basis vector")
                    require(len(ip) + len(iq) + len(ir) == m, "overlap")
    require(tight == sum(3 ** m for m in range(1, 5)), "tight triples missing")
    # Union of supports can be strictly larger than maximal support over F_2.
    plane = span([5, 6])
    require(max(bin(v).count("1") for v in plane) == 2 and 5 | 6 == 7, "plane")
    return total, feasible, tight


def binary_matrix_test(d):
    # Exhaust invertible B,C over F_2. Invertible A merely changes the
    # basis of the first contraction space, so test equality of spaces.
    matrices = [cols for cols in permutations(range(1, 1 << d), d)
                if len(span(cols)) == 1 << d]
    target = span([1 << (i * d + i) for i in range(d)])
    support = source(d)
    outer = {(a, b): sum(b << (d * i) for i in range(d) if a >> i & 1)
             for a in range(1 << d) for b in range(1 << d)}
    count = 0
    for b, c in product(matrices, repeat=2):
        mats = [0] * d
        for i, j, k in support:
            mats[i] ^= outer[b[j], c[k]]
        require(span(mats) != target, "one-copy binary diagonal")
        count += 1
    require(count == {2: 36, 3: 28224}[d], "incomplete orbit")
    return count


def contraction_checks():
    cases = 0
    for prime in (2, 3, 5):
        for d in range(2, 6):
            support = source(d)
            count = 0
            for x in product(range(prime), repeat=d):
                mat = [[0] * d for _ in range(d)]
                diagonal = 0
                for i, j, k in support:
                    mat[j][k] = (mat[j][k] + x[i]) % prime
                    diagonal += x[i] * x[j] * x[k]
                if prime == 3:
                    require(diagonal % 3 == 0, "symmetric-map obstruction")
                # Rank one iff nonzero and every row is a multiple of a pivot row.
                pivot = next((r for r in mat if any(r)), None)
                if pivot is not None:
                    col = next(j for j, a in enumerate(pivot) if a)
                    count += all((r[j] * pivot[col] - r[col] * pivot[j]) % prime == 0
                                 for r in mat for j in range(d))
                cases += 1
            require(count == (prime - 1 if d == 2 else 0), "rank-one count")
    return cases


def threshold_checks():
    samples = 0
    for r in range(1, 65):
        start = 27 * r ** 3 - 2
        for d in set(range(2, 240)) | set(range(start - 3, start + 4)):
            test = d ** 3 > 27 * r ** 3 * (d - 1) ** 2
            require(test == (d >= start), "spectral threshold")
            samples += 1
    return samples


if __name__ == "__main__":
    print("Exact integer constructions", construction_checks())
    print("Binary triples (all, feasible, tight)", slice_checks())
    print("Binary basis changes", binary_matrix_test(2), binary_matrix_test(3))
    print("Finite field contractions", contraction_checks())
    print("Spectral inequalities", threshold_checks())
    print("PASS including missing-summand and swapped-column controls")
