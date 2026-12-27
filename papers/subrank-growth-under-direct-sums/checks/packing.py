"""Finite stress checks of the profile classification, over the integers."""
from itertools import combinations_with_replacement, product
import json


def require(ok, reason):
    if not ok:
        raise ValueError(reason)


def pack(items, horizon):
    best = [0]
    for n in range(1, horizon+1):
        value = best[-1]
        for k, h in items:
            if n >= k:
                value = max(value, best[n-k]+h)
        best.append(value)
    return best[1:]


def admissible(g):
    return not g[0] and all(g[i+j-1] >= g[i-1]+g[j-1]
                            for i in range(1, len(g))
                            for j in range(1, len(g)-i+1))


def check_prefixes():
    # Superadditivity and zero first value force nondecreasing lists.
    tested = realized = 0
    for rest in combinations_with_replacement(range(9), 8):
        g = (0,)+rest
        tested += 1
        if not admissible(g):
            continue
        items = [(i, h) for i, h in enumerate(g, 1) if h]
        got = pack(items, len(g))
        require(got == list(g), ("profile", g))
        require(pack(items+[(10, 100)], len(g)) == got, "effect before the horizon")
        realized += 1
    return {"length": 9, "max_excess": 8, "nondecreasing_candidates": tested,
            "superadditive_exact": realized}


def check_relaxations():
    tests = counts = conditional = dummy_trials = 0
    # Independently minimize the two lower bounds over ALL numbers of
    # surviving targets, feasible as packings or not. Use the larger
    # bounds r and s as well as the minimal ones.
    for items in ([(2, 1), (3, 3)], [(2, 2), (3, 1), (5, 7)],
                  [(3, 2), (4, 3)], [(2, 3), (4, 4), (6, 10)]):
        hmax = max(h for k, h in items)
        for slack in (0, 2):
            w = hmax+slack
            s = 2*w-1
            r = w+1
            A4 = sum(k+h for k, h in items)
            A3 = sum(s*k+h for k, h in items)
            for n, exact in enumerate(pack(items, 12), 1):
                min3 = min4 = 10**9
                for v in product(range(n+1), repeat=len(items)):
                    K = sum(k*z for (k, _), z in zip(items, v))
                    H = sum(h*z for (_, h), z in zip(items, v))
                    c4 = min(max(0, r*(K-n+b))+n*A4-K-H-b for b in range(n+1))
                    c3 = max((A3-s)*n-H, (A3-s-w)*n+w*K-H)
                    min3, min4 = min(min3, c3), min(min4, c4)
                    counts += 1
                require(min3 == (A3-s)*n-exact and min4 == (A4-1)*n-exact,
                        ("relaxation differs", items, n))
                tests += 1
    # Verify the rank and dummy inequalities for all truth assignments,
    # explicitly allowing disabled items to survive on the quotient side.
    for items in ([(1, 1), (2, 1)], [(1, 1), (2, 3), (3, 2)],
                  [(2, 1), (3, 2), (4, 3)]):
        u = 2
        D = 3
        r = 2*D+1
        s = max(h*(u+1) for k, h in items)
        A = sum(s*k+h for k, h in items)
        for bits in product((0, 1), repeat=len(items)):
            enabled = [item for flag, item in zip(bits, items) if flag]
            for n, target in enumerate(pack(enabled, 6), 1):
                minimum = 10**9
                for v in product(range(n+1), repeat=len(items)):
                    w = sum(z*(s*k+(1-ok)*h)
                            for (k, h), z, ok in zip(items, v, bits))
                    y = n*A-sum(z*(s*k+h) for (k, h), z in zip(items, v))
                    for b in range(s*n+1):
                        x = max(0, (r*(w-s*n+b)+D-1)//D)
                        minimum = min(minimum, x+y-b)
                        dummy_trials += 1
                require(minimum == (A-s)*n-target, ("disabled item leaked", items, bits, n))
                conditional += 1
    return {"ordinary_profiles": tests, "survival_tuples": counts,
            "conditional_profiles": conditional, "conditional_dummy_trials": dummy_trials}


def truth_tables():
    # Every Boolean property of three atom values, across all eight truth sets.
    # Positive formulas are represented as ORs of principal upper sets.
    total = negative = 0
    for table in range(256):
        f = [2*bin(mask).count("1") for mask in range(8)]
        g = [2*f[mask]+((table >> mask) & 1) for mask in range(8)]
        conditions = {(n, h): [m for m in range(8) if values[m] >= h]
                      for n, values in ((1, f), (2, g))
                      for h in range(1, 14)}
        for mask in range(8):
            enabled = [item for item, upper in conditions.items()
                       if any((mask & m) == m for m in upper)]
            F1, F2 = pack(enabled, 2)
            require(F1 == f[mask] and F2 == g[mask], "positive threshold representation")
            require(F2-2*F1 == ((table >> mask) & 1), "wrong Boolean indicator")
            total += 1
        negative += int(any(g[j]-2*f[j] < g[i]-2*f[i]
                            for i, j in product(range(8), repeat=2) if (i & j) == i))
    out = {}
    for p in (2, 3, 5, 7, 11, 13):
        yes = any((a*a+1) % p == 0 for a in range(p))
        F1, F2 = pack([(2, 1)]+([(1, 1)] if yes else []), 2)
        require(F2-2*F1 == int(not yes), "negative decision")
        out[p] = F2-2*F1
    return {"boolean_functions": 256, "truth_sets_tested": total,
            "nonmonotone_functions": negative, "gain_iff_no_square_root_of_minus_one": out}


def mixed_witnesses():
    # For this small two-type example, check all old diagonals times all
    # surviving tag labels as keys of repeated rectangles, on unexpanded
    # supports. One deleted tag block costs a_i disjoint first-tag pivots.
    items = [(3, 2), (4, 3)]
    r = 4
    a = 7
    A = 12
    R = 8*(18*(A-1)+20*(1+len(items)))+1
    N = R*sum(2*r*k+2*(k+h) for k, h in items)
    records = []
    for n in range(1, 9):
        feasible = [(2*i+3*j, i, j) for i, j in product(range(n+1), repeat=2)
                    if 3*i+4*j <= n]
        gain, v1, v2 = max(feasible)
        assigned = paid = 0
        covered = set()
        target = set()
        for item, ((k, h), v) in enumerate(zip(items, (v1, v2))):
            q = r*k
            width = k+h
            paid += (n-v)*width
            for block in range(v):
                target.update((item, block, j, z) for j, z in product(range(q), range(width)))
                for offset in range(k):
                    assigned += 1
                    for old, tag in product(range(r), range(a)):
                        if tag < width:
                            key = (item, block, offset*r+old, tag)
                            require(key not in covered, "repeated rectangle")
                            covered.add(key)
        outcome = n*N-paid+(n-assigned)
        require(covered == target and assigned <= n, "uncovered rectangle")
        require(outcome == n*(N-A+1)+gain, "wrong diagonal accounting")
        records.append({"n": n, "copies_of_types": [v1, v2], "gain": gain,
                        "Q": outcome, "matched_boxes": len(target)})
    require([row["gain"] for row in records] == [0, 0, 2, 3, 3, 4, 5, 6], "front example")
    return {"N": N, "R": R, "profiles": records}


def main():
    print(json.dumps({"prefixes": check_prefixes(), "costs": check_relaxations(),
                      "field_predicates": truth_tables(), "example": mixed_witnesses()},
                     indent=2))


if __name__ == "__main__":
    main()
