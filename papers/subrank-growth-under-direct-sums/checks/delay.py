"""Checks for delayed self-superadditivity, using exact integers.

The relaxed cost search is only a verification of the scalar optimization.
The positive witnesses independently apply product maps to all diagonal
terms and to all encoded rectangles in a factored representation.
"""
from collections import defaultdict
from itertools import product
import json


def require(ok, why):
    if not ok:
        raise ValueError(why)


def relaxed(n, r, q, a):
    # Minimize x+y-b given qv-x <= r(n-b), y >= a(n-v).
    for b, v in product(range(n+1), repeat=2):
        x = max(0, q*v-r*(n-b))
        y = a*(n-v)
        yield x+y-b, b, v, x, y


def scalar_tests():
    cases = tuples = strict = gate_cases = 0
    for k, h, n in product(range(2, 13), range(1, 9), range(1, 38)):
        r = h+1
        q, a = k*r, k+h
        target = (a-1)*n - h*(n//k)
        outcomes = list(relaxed(n, r, q, a))
        require(min(outcomes)[0] == target, ("integer optimization", k, h, n))
        for c, b, v, x, y in outcomes:
            require(k*c >= a*(k-1)*n, ("asymptotic bound", n, r, q))
        R = max(k, n)*(18*(a-1)+40)+1
        require((18*target+40*n) < R, "repetition threshold")
        cases += 1
        tuples += len(outcomes)
        strict += int(n == k and target < (a-1)*n)
    for k, u in product(range(2, 17), (0, 1, 2, 17, 35, 100)):
        a = k+1
        r = 4*u+k*a
        q = k*r-u
        for n in range(1, k+1):
            saving = [out for out in relaxed(n, r, q, a) if out[0] < k*n]
            if n == k:
                require(saving == [(k*k-1, 0, 1, 0, k*k-1)], ("gate optimum", k, u))
            else:
                require(not saving, ("premature gain", k, u, n))
            gate_cases += 1
    return {"profiles": cases, "candidate_pairs": tuples, "first_deviations": strict,
            "gate_profiles": gate_cases}


def witness(k, h, n, R, mutation=False, old=3):
    """Apply the old+2 maps on each copy of S and D_N+phi T.

    Output on each surviving rectangle is a product of sums of basis
    vectors. Equal keys cancel exactly, including all their entries.
    Each inactive target block is killed by the first tag factor. The
    diagonal is checked one input label at a time, including all pivots.
    """
    r = h+1
    q, a = k*r, k+h
    require(old >= 2 and R >= 2, "invalid order or repetition")
    target = (q,)*old + (a, a)
    starts = tuple(R*sum(target[:i]) for i in range(old+2))
    N = R*sum(target)
    groups, remainder = divmod(n, k)
    dead = n-groups
    cost = a*dead-remainder
    m = n*N-cost
    pivots = {b*N+starts[old]+j*R for b in range(groups, n) for j in range(a)}
    keep = {label: i for i, label in enumerate(z for z in range(n*N) if z not in pivots)}
    expected = (a-1)*n-h*(n//k)
    require(m == n*N-expected, "target size")
    rectangles = defaultdict(int)
    diagonals = set()
    checked = 0

    def column(mode, label):
        if label not in pivots:
            return ((keep[label], 1),)
        if mode == old:
            return tuple((keep[label+s], -1) for s in range(1, R))
        return ()

    def codeword(b, mode, i):
        base = b*N+starts[mode]+i*R
        out = defaultdict(int)
        for j in range(R):
            for label, coeff in column(mode, base+j):
                out[label] += coeff
        return tuple(sorted((key, value) for key, value in out.items() if value))

    for label in range(n*N):
        cols = [column(i, label) for i in range(old+2)]
        if any(not col for col in cols):
            require(label in pivots, "lost other diagonal")
            continue
        require(len(set(cols)) == 1 and len(cols[0]) == 1 and cols[0][0][1] == 1,
                "nonunit diagonal")
        x = cols[0][0][0]
        require(x not in diagonals, "colliding diagonal")
        diagonals.add(x)
    for b in range(n):
        words = [[codeword(b, i, j) for j in range(size)]
                 for i, size in enumerate(target)]
        for t, j in product(range(q), range(a)):
            box = tuple(words[i][idx] for i, idx in enumerate((t,)*old + (j, j)))
            checked += 1
            if all(box):
                require(b < groups, "tag erasure failed")
                rectangles[box] += 1

    # The maps on the first k*groups copies of S assemble each old D_q.
    # Expand them with an independent description of the surviving labels.
    for b in range(k*groups):
        target_block, offset = divmod(b, k)
        for x, y in product(range(r), range(a)):
            t = r*offset+x
            positions = (t,)*old + (y, y)
            box = []
            for i, pos in enumerate(positions):
                lo = target_block*N + R*(sum(target[:i])+pos)
                box.append(tuple((keep[j], 1) for j in range(lo, lo+R)))
            # A genuine negative control changes one column of the first map.
            coeff = 0 if mutation and (b, x) == (0, 0) else -1
            rectangles[tuple(box)] += coeff
    # An unused source gives one diagonal entry by projection at (0,0).
    for b in range(remainder):
        diagonals.add(len(keep)+b)
    require(len(diagonals) == m and min(diagonals) == 0 and max(diagonals) == m-1,
            "wrong output diagonal")
    nonzero = sum(v != 0 for v in rectangles.values())
    require(nonzero == a*int(mutation and groups > 0), "residual rectangle")
    return {"k": k, "h": h, "n": n, "R": R, "N": N,
            "source": (r,)*old + (a, a), "target": target,
            "input_diagonal_terms": n*N, "input_rectangles": checked,
            "entries_per_input_rectangle": R**(old+2), "diagonal_terms": m,
            "extracted_diagonal": m if not nonzero else None,
            "residual_rectangles": nonzero, "mutated": mutation}


def main():
    examples = [witness(2, 1, 1, 153), witness(2, 1, 2, 153),
                witness(2, 1, 2, 153, mutation=True),
                witness(3, 2, 3, 337), witness(3, 2, 2, 337)]
    require([z["extracted_diagonal"] for z in examples[:2]] == [2752, 5505],
            "half-unit example")
    four = [witness(2, 1, n, 79, old=2) for n in range(1, 5)]
    require([z["extracted_diagonal"] for z in four] == [1104, 2209, 3313, 4418],
            "four-factor example in README")
    four.append(witness(2, 1, 2, 79, mutation=True, old=2))
    print(json.dumps({"scalar": scalar_tests(), "witnesses": examples,
                      "four_factor": four}, indent=2))


if __name__ == "__main__":
    main()
