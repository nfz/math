"""Exact checks of the independent order-five construction, Python 3.9+.

All arrays are zero indexed. Gates are mul(i,j,k), sum(i,j,k) with sum
equal to zero, and const(i,c), c=0 or 1. Each None is a fresh blank.
The oracle does no dense allocation for the final large tensor.
"""
from itertools import product
from collections import defaultdict
import json


def require(ok, message):
    if not ok:
        raise ValueError(message)


def dot(x, y):
    return sum(a*b for a, b in zip(x, y))


def unit(n, i, value=1):
    return [value*int(k == i) for k in range(n)]


def rank(a, p):
    a = [v.copy() for v in a]
    r = 0
    for j in range(len(a[0])):
        pivot = next((i for i in range(r, len(a)) if a[i][j] % p), None)
        if pivot is None:
            continue
        a[r], a[pivot] = a[pivot], a[r]
        inverse = pow(a[r][j], -1, p)
        for i in range(r+1, len(a)):
            t = a[i][j]*inverse % p
            a[i] = [(x-t*y) % p for x, y in zip(a[i], a[r])]
        r += 1
    return r


class Partial:
    def __init__(self, n, gates):
        self.n = n
        self.gates = gates
        self.r = r = n+4
        self.A = [[None]*n + [1, 1, 0, 0]]
        self.Bt = []
        self.fixed = []
        self.rows = []
        self.column_labels = []
        for gate in gates:
            op, i, *tail = gate
            if op == "const":
                require(0 <= i < n and tail in ([0], [1]), "constant")
                self.Bt.append(unit(r, i))
                self.fixed.append({0: tail[0]})
                self.column_labels.append(None)
                continue
            j, k = tail
            require(op in ("sum", "mul") and all(0 <= t < n for t in (i, j, k)),
                    "arithmetic gate")
            slots = [i, j, k] if op == "sum" else [i, k]
            self.A.append([0]*n + [1] + [None]*len(slots) + [0]*(3-len(slots)))
            self.rows.append(slots)
            row = len(self.A)-1
            for t, var in enumerate(slots):
                col = unit(r, var)
                col[n] = None
                col[n+1+t] = 1
                self.Bt.append(col)
                self.fixed.append({0: int(t == 0), row: 0})
                self.column_labels.append(var)
            if op == "sum":
                self.Bt.append([0]*(n+1)+[1, 1, 1])
                self.fixed.append({row: 0})
                self.column_labels.append(None)
            else:
                col = unit(r, j)
                col[n+1] = None
                col[n+2] = 1
                self.Bt.append(col)
                self.fixed.append({0: 0, row: 0})
                self.column_labels.append(j)
        self.partial = [unit(r, i)+[col[i] for col in self.Bt] for i in range(r)]
        self.partial.extend(row + [col.get(i) for col in self.fixed]
                            for i, row in enumerate(self.A))
        self.blanks = [(i, j) for i, row in enumerate(self.partial)
                       for j, v in enumerate(row) if v is None]
        self.ones = {(i, j, 0) for i, row in enumerate(self.partial)
                     for j, v in enumerate(row) if v == 1}
        self.ones.update((i, j, k) for k, (i, j) in enumerate(self.blanks, 1))
        self.shape = (len(self.partial), len(self.partial[0]), len(self.blanks)+1)
        self.u = r+len(self.blanks)
        require(all(v in (None, 0, 1) for row in self.partial for v in row),
                "nonbinary prescribed entry")

    def solve_columns(self, x, p):
        """Recover the column blanks using only the constraints in C.

        Every column with a blank has a unique permitted value on the
        master row. Each copied entry is then forced on its local row.
        """
        A = [list(x)+[1, 1, 0, 0]] + [row.copy() for row in self.A[1:]]
        Bt = []
        for source, prescribed in zip(self.Bt, self.fixed):
            col = source.copy()
            if None in col:
                z = col.index(None)
                require(A[0][z] == 1, "master pivot")
                col[z] = 0
                col[z] = (prescribed[0]-dot(A[0], col)) % p
            for row, value in prescribed.items():
                if row == 0:
                    if dot(A[0], col) % p != value:
                        return None
                    continue
                unknown = [j for j, scale in enumerate(col) if scale and A[row][j] is None]
                if unknown:
                    require(len(unknown) == 1 and col[unknown[0]] == 1, "local pivot")
                    A[row][unknown[0]] = (value-dot([a or 0 for a in A[row]], col)) % p
                if dot([a or 0 for a in A[row]], col) % p != value:
                    return None
            Bt.append(col)
        require(all(None not in row for row in A), "undetermined copy")
        return A, Bt

    def decompose(self, A, Bt, p):
        r = self.r
        left_rows = [unit(r, i) for i in range(r)]+A
        right_cols = [unit(r, i) for i in range(r)]+Bt
        completion = [[dot(a, b) % p for b in right_cols] for a in left_rows]
        require(rank(completion, p) == r, "Schur complement")
        require(all(v is None or completion[i][j] == v
                    for i, row in enumerate(self.partial) for j, v in enumerate(row)),
                "not a completion")
        l, m, b = self.shape
        terms = [([row[i] for row in left_rows], [col[i] for col in right_cols],
                  unit(b, 0)) for i in range(r)]
        for k, (i, j) in enumerate(self.blanks, 1):
            vec = unit(b, k)
            vec[0] = -completion[i][j]
            terms.append((unit(l, i), unit(m, j), vec))
        out = defaultdict(int)
        for a, col, w in terms:
            for i, v in enumerate(a):
                if v:
                    for j, y in enumerate(col):
                        if y:
                            for k, z in enumerate(w):
                                if z:
                                    out[i, j, k] += v*y*z
        require({k: v % p for k, v in out.items() if v % p} ==
                {k: 1 for k in self.ones}, "rank decomposition")
        require(len(terms) == self.u, "rank bound")
        return len(terms)


class Probe:
    def __init__(self, mat, stable=False):
        self.mat = mat
        self.q, self.a, self.R = (mat.u+6, 3, 98) if stable else (1, 2, 59)
        self.source = (mat.u + self.q,)*3 + (self.a,)*2
        self.target = tuple(z+self.q for z in mat.shape) + (self.a,)*2
        self.N = self.R*sum(self.target)
        self.shape = tuple(self.N + s for s in self.source)
        self.starts = tuple(self.R*sum(self.target[:i]) for i in range(5))

    def entry(self, *idx):
        require(len(idx) == 5 and all(0 <= i < s for i, s in zip(idx, self.shape)),
                "out of range")
        rel = tuple(i-z for i, z in zip(idx, self.source))
        if max(rel) < 0:
            return int(idx[0] == idx[1] == idx[2] and idx[3] == idx[4])
        if min(rel) < 0:
            return 0
        if len(set(rel)) == 1:
            return 1
        decoded = tuple((t-s)//self.R for t, s in zip(rel, self.starts))
        if any(t < 0 or t >= z for t, z in zip(decoded, self.target)):
            return 0
        i, j, k, u, v = decoded
        return int(u == v and ((i == j == k < self.q) or
                   ((i-self.q, j-self.q, k-self.q) in self.mat.ones)))

    def verify(self):
        checks = 0
        for offset in (0, self.R-1):
            for j in range(self.a):
                original = {(i+self.q, k+self.q, z+self.q) for i, k, z in self.mat.ones}
                original.update((d, d, d) for d in range(self.q))
                for vals in sorted(original):
                    for tag in (j, (j+1) % self.a):
                        coords = vals+(j, tag)
                        test = tuple(s+t+self.R*k+offset
                                     for s, t, k in zip(self.source, self.starts, coords))
                        require(self.entry(*test) == (tag == j), "tag test")
                        checks += 1
        for j in (0, self.N//2, self.N-1):
            require(self.entry(*(s+j for s in self.source)) == 1, "missing diagonal")
        require(not self.entry(0, 0, 0, 0, self.a), "mixing of blocks")
        return {"source": self.source, "target": self.target, "repetitions": self.R,
                "N": self.N, "shape": self.shape, "replica_entry_checks": checks}


def main():
    mat = Partial(4, [("mul", 0, 0, 1), ("sum", 1, 2, 3), ("const", 2, 1),
                      ("const", 3, 0)])
    basic = Probe(mat)
    stable = Probe(mat, stable=True)
    results = {}
    trials = positives = 0
    for p in (2, 3, 5, 7, 11, 13):
        roots = []
        for x in product(range(p), repeat=4):
            got = mat.solve_columns(x, p)
            expect = (x[0]**2 % p == x[1] and sum(x[1:]) % p == 0
                      and x[2:] == (1, 0))
            require((got is not None) == expect, ("gate test", x, p))
            trials += 1
            if got:
                roots.append(x[0])
                mat.decompose(*got, p)
                positives += 1
        require(roots == [z for z in range(p) if (z*z+1) % p == 0], "wrong roots")
        results[p] = {"roots": roots, "predicted_Q": basic.N-int(not roots),
                      "predicted_stable_single_Q": stable.N-int(not roots)}
    require(mat.shape == (11, 17, 28) and len(mat.blanks) == 27, "size")
    # Negative control: the gate x*x=y must reject a deliberately wrong y.
    require(mat.solve_columns((2, 3, 1, 0), 5) is None, "mutated gate input")
    print(json.dumps({"partial_rows": mat.shape[0], "partial_columns": mat.shape[1],
                      "blanks": len(mat.blanks), "tensor_ones": len(mat.ones),
                      "U": mat.shape, "rank_threshold": mat.u, "small": basic.verify(),
                      "stable": stable.verify(), "master_assignments": trials,
                      "fully_expanded_rank_witnesses": positives, "fields": results},
                     indent=2))


if __name__ == "__main__":
    main()
