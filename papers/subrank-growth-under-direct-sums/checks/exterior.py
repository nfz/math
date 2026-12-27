"""Uniform binary order-three subrank test. Python 3.9+, no dependencies.

The entry oracle uses zero-based array coordinates. Gate variables are
numbered from 1. No output array or search over large linear maps is needed.
"""
from itertools import combinations, product
from collections import Counter
from math import comb
import json


def require(value, why):
    if not value:
        raise ValueError(why)


SQUARE = (4, (("mul", 1, 1, 2), ("add", 2, 3, 4), ("const", 3, 1),
              ("const", 4, 0)))


def valid(n, gate):
    return ((len(gate) == 4 and gate[0] in ("mul", "add")
             and all(1 <= v <= n for v in gate[1:])) or
            (len(gate) == 3 and gate[0] == "const" and 1 <= gate[1] <= n
             and gate[2] in (0, 1)))


def matrix_system(n, gates):
    """A row consists of signed indices into a homogeneous d by d matrix."""
    require(n >= 0 and all(valid(n, g) for g in gates), "gate syntax")
    d = max(3, 1 + n + len(gates))
    rows = [((1, i, 0), (-1, 0, i)) for i in range(1, d)]
    for s, (op, i, *rest) in enumerate(gates, 1+n):
        rows.append(((1, s, 0), (-1, 0, i if op == "mul" else 0)))
        if op == "mul":
            j, k = rest
            rows.append(((1, s, j), (-1, 0, k)))
        elif op == "add":
            j, k = rest
            rows.append(((1, i, s), (1, j, 0), (-1, 0, k)))
        else:
            rows.append(((1, i, s), (-1, 0, 0)) if rest[0] else ((1, i, s),))
    return d, rows


def staircase(pairs):
    pairs = tuple(sorted(pairs))
    require(all(a < c and b < d for (a, b), (c, d) in zip(pairs, pairs[1:])),
            "incomparable rectangles")
    return pairs


def rectangle_expansion(form):
    return {**{pair: 1 for pair in form},
            **{(u[0], v[1]): -1 for u, v in zip(form, form[1:])}}


def tree(positive, negative):
    return ([staircase((p, negative[0])) for p in positive] +
            [staircase((positive[0], q)) for q in negative[1:]])


def alternating(form, i, j):
    if i > j:
        return -int(any(j <= p and q <= i for p, q in form))
    return int(any(i <= p and q <= j for p, q in form))


def evaluate(form, l, i, j):
    if j == l-1:
        return -alternating(form, i, 0)
    return alternating(form, i, j+1)-alternating(form, i, j)


class ExteriorProgram:
    def __init__(self, n, gates, stable=False):
        self.n, self.gates = n, tuple(gates)
        d, self.equations = matrix_system(n, self.gates)
        self.d = d
        width = 2*d-1
        self.center = 3*width
        l = 2*self.center + 1
        self.l = l
        self.cells, self.omega = {}, {}
        signs = (1, 1, -1)
        for i, j in product(range(d), repeat=2):
            self.cells[i, j] = tuple((t*width+i, self.center+1+t*width+j)
                                     for t in range(3))
        for t, sign in enumerate(signs):
            for i in range(1, d):
                a, b = t*width, self.center+1+t*width
                self.omega[a+i, b+d+i-1] = sign
                self.omega[a+d+i-1, b+i] = sign
        special = set(self.omega)
        for coord in self.cells.values():
            special.update(coord)
        self.special = special
        common = [(pair,) for pair in combinations(range(l), 2) if pair not in special]
        common += tree([p for p in self.omega if self.omega[p] == 1],
                       [p for p in self.omega if self.omega[p] == -1])
        for positions in self.cells.values():
            common += tree(positions[:2], positions[2:])
        self.source = common + [(cell[0],) for ij, cell in self.cells.items()
                                if ij != (0, 0)]
        self.target = common.copy()
        for row in self.equations:
            positive = iter((0, 1))
            self.target.append(staircase([self.cells[i, j][next(positive) if s == 1 else 2]
                                          for s, i, j in row]))
        self.source_shape = (l, l, len(self.source))
        self.target_shape = (l, l, len(self.target))
        require(len(self.source) == comb(l, 2)-2, "wrong source dimension")
        require(len(self.target) == comb(l, 2)-1-d*d+len(self.equations),
                "wrong target dimension")
        self.budget = sum(self.source_shape) + sum(self.target_shape)
        self.repeat = (26*l**4 if stable else 13)*self.budget+1
        self.N = self.repeat * sum(self.target_shape)
        self.shape = tuple(self.N + z for z in self.source_shape)
        self.starts = (0, l*self.repeat, 2*l*self.repeat)

    def entry(self, i, j, k):
        """The actual three-index binary tensor S +direct (D_N + phi T)."""
        idx = (i, j, k)
        require(all(0 <= a < h for a, h in zip(idx, self.shape)), "out of range")
        relative = tuple(a-b for a, b in zip(idx, self.source_shape))
        if max(relative) < 0:
            return evaluate(self.source[k], self.l, i, j)
        if min(relative) < 0:
            return 0
        if len(set(relative)) == 1:
            return 1
        x, y, z = tuple((a-start)//self.repeat for a, start in zip(relative, self.starts))
        if not (0 <= x < self.l and 0 <= y < self.l and 0 <= z < len(self.target)):
            return 0
        return evaluate(self.target[z], self.l, x, y)

    def lifted(self, x, y, z, last=False):
        return tuple(a + start + self.repeat*i + (self.repeat-1 if last else 0)
                     for a, start, i in zip(self.source_shape, self.starts, (x, y, z)))

    def bivector(self, X):
        return {pair: val*sign for ij, val in X.items() if val
                for pair, sign in zip(self.cells[ij], (1, 1, -1))}

    def data(self):
        return {"d": self.d, "l": self.l, "matrix_constraints": len(self.equations),
                "source": self.source_shape, "target": self.target_shape,
                "repetitions": self.repeat, "N": self.N, "shape": self.shape}


def sparse_rank(rows, p):
    basis = {}
    for row in rows:
        row = {i: a % p for i, a in row.items() if a % p}
        while row:
            i = min(row)
            if i not in basis:
                inv = pow(row[i], -1, p)
                basis[i] = {k: (a*inv) % p for k, a in row.items()}
                break
            scale = row[i]
            for j, a in basis[i].items():
                b = (row.get(j, 0)-scale*a) % p
                if b:
                    row[j] = b
                else:
                    row.pop(j, None)
    return len(basis)


def row_mask(form, i, l):
    """All second-index entries, by adding signed binary masks over Z."""
    raw = {}
    for (p, q), sign in rectangle_expansion(form).items():
        for j in ((q-1,) if i <= p else (p, l-1) if i >= q else ()):
            raw[j] = raw.get(j, 0) + sign
    require(all(t in (0, 1) for t in raw.values()), "nonbinary coefficient")
    v = sum(t << j for j, t in raw.items())
    # Compare with the independent union description.
    pos = [q-1 for p, q in form if i <= p]
    neg = [p for p, q in form if i >= q]
    require(not (pos and neg), "row overlaps both halves")
    z = (1 << min(pos)) if pos else ((1 << max(neg))+(1 << (l-1))) if neg else 0
    require(v == z, "signed rectangle expansion inconsistent")
    return z


def audit_array(program):
    l = program.l
    counts = []
    all_forms = set()
    for forms in (program.source, program.target):
        expansions = [rectangle_expansion(f) for f in forms]
        for p in (2, 3, 5):
            require(sparse_rank(expansions, p) == len(forms), ("output rank", p))
        for form, coeff in zip(forms, expansions):
            require(all(u not in program.special for u in coeff if coeff[u] < 0),
                    "overlap hits a special pair")
            require(sum(v*program.omega.get(k, 0) for k, v in coeff.items()) == 0,
                    "lost omega")
        all_forms.update(forms)
    for form in all_forms:
        for i in range(l):
            bits = row_mask(form, i, l)
            counts.append(bin(bits).count("1"))
            for j in ({i, (i*37+5) % l, l-1} if len(form) > 1 else ()):
                require((bits >> j & 1) == evaluate(form, l, i, j), "row value")
    for i in (0, 1, program.N-1):
        require(program.entry(*(s+i for s in program.source_shape)) == 1, "D_N")
    require(program.entry(0, 0, len(program.source)) == 0, "cross direct summand")
    require(program.entry(*(s+i for s, i in zip(program.source_shape, (1, 2, 3)))) == 0,
            "outside repeated group")
    for z in range(0, len(program.target), 31):
        form = program.target[z]
        i = form[0][0]
        j = form[0][1]-1
        for last in (False, True):
            require(program.entry(*program.lifted(i, j, z, last)) == 1, "replica")
            require(program.entry(*program.lifted(i, i, z, last)) ==
                    evaluate(form, l, i, i), "interior entry")
    return {"distinct_staircases": len(all_forms), "binary_rows": len(counts),
            "row_weights": sorted(Counter(counts).items())}


def satisfies(n, gates, x, p):
    for op, i, *tail in gates:
        if op == "const":
            val = x[i] - tail[0]
        else:
            j, k = tail
            val = (x[i]+x[j] if op == "add" else x[i]*x[j])-x[k]
        if val % p:
            return False
    return True


def normalized_matrix(prog, x, p):
    a = list(x)
    for op, i, *rest in prog.gates:
        a.append(x[i] if op == "mul" else 1)
    a += [0]*(prog.d-len(a))
    return {(i, j): a[i]*a[j] % p for i, j in product(range(prog.d), repeat=2)}


def check_fields(prog):
    out = {}
    tests = 0
    for p in (2, 3, 5, 7, 11, 13):
        roots = []
        for values in product(range(p), repeat=prog.n):
            x = (1,) + values
            direct = satisfies(prog.n, prog.gates, x, p)
            aux = x + tuple(x[g[1]] if g[0] == "mul" else 1 for g in prog.gates)
            ok = all(sum(s*aux[i]*aux[j] for s, i, j in row) % p == 0
                     for row in prog.equations)
            require(ok == direct, "gate discrepancy")
            tests += 1
            if ok:
                roots.append(values[0])
                X = normalized_matrix(prog, x, p)
                W = prog.bivector(X)
                # g fixes H and Z. It sends the six normalized axes to the
                # six factor vectors of W. The support projects to a basis.
                require([W[t] % p for t in prog.cells[0, 0]] == [1, 1, (-1) % p],
                        "singular change of basis")
                require(all(sum(sign*W.get(pos, 0)
                                for pos, sign in rectangle_expansion(f).items()) % p == 0
                            for f in prog.target), "g(P) outside K")
        require(sorted(roots) == [x for x in range(p) if (x*x+1) % p == 0],
                ("square root test", p))
        out[p] = {"roots": roots, "predicted_Q": prog.N-int(not roots)}
    return {"base_assignments": tests, "fields": out}


def rank_binary(vectors):
    basis = {}
    for x in vectors:
        while x:
            k = x.bit_length()
            if k not in basis:
                basis[k] = x
                break
            x ^= basis[k]
    return len(basis)


def all_binary_kernel(prog, direct=False):
    """Full kernel, either in rectangle-dual or in raw exterior coordinates."""
    l = prog.l
    pairs = list(combinations(range(l), 2))
    indices = {key: i for i, key in enumerate(pairs)}
    basis = {}
    for f in prog.target:
        if direct:
            v = sum(1 << z for z, (i, j) in enumerate(pairs) if alternating(f, i, j))
        else:
            v = sum(1 << indices[k] for k in rectangle_expansion(f))
        while v:
            k = v.bit_length()-1
            if k not in basis:
                basis[k] = v
                break
            v ^= basis[k]
    free = [k for k in range(len(pairs)) if k not in basis]
    require(len(free) <= 10, "test too large")
    all_supports = []
    for coeff in range(1, 1 << len(free)):
        v = sum(1 << k for j, k in enumerate(free) if coeff >> j & 1)
        for k in sorted(basis):
            if bin(v & basis[k]).count("1") % 2:
                v ^= 1 << k
        rows = [0]*l
        while v:
            index = v.bit_length()-1
            i, j = pairs[index]
            if not direct:
                require((i, j) in prog.special, "kernel outside wedge coordinates")
            rows[i] ^= 1 << j
            rows[j] ^= 1 << i
            v ^= 1 << index
        all_supports.append((rank_binary(rows), rows))
    hist = Counter(k for k, _ in all_supports)
    high = 12*(prog.d-1)
    require(min(hist) >= 6, "low-rank bivector")
    allowed_pairs = sum(rank_binary(p+q) == high+6
                        for r, p in all_supports if r == 6
                        for t, q in all_supports if t == high)
    expected = any(satisfies(prog.n, prog.gates, (1,)+v, 2)
                   for v in product(range(2), repeat=prog.n))
    require(bool(allowed_pairs) == expected, "exterior witness mismatch")
    return {"l": l, "kernel_dimension": len(free), "rank_distribution": sorted(hist.items()),
            "rank_6_and_high_disjoint_pairs": allowed_pairs, "gate_solution": expected}


def compare_kernels(prog):
    first = all_binary_kernel(prog)
    second = all_binary_kernel(prog, direct=True)
    require(first == second, "raw and rectangle-dual results disagree")
    first["both_bases"] = True
    return first


def main():
    prog = ExteriorProgram(*SQUARE)
    stable = ExteriorProgram(*SQUARE, stable=True)
    results = {"square_plus_one": prog.data(), "stable_variant": stable.data(),
               "array_check": audit_array(prog), "field_check": check_fields(prog),
               "binary_kernel": [compare_kernels(ExteriorProgram(1, gates))
                                 for gates in [(("const", 1, 1),),
                                               (("const", 1, 0), ("const", 1, 1))]]}
    print(json.dumps(results, indent=2))


if __name__ == "__main__":
    main()
