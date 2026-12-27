"""Rebuild all digit witnesses using integer minors and complete short scans."""
import hashlib
import itertools
import math
import sys
from collections import Counter
from pathlib import Path

if __name__ == "__main__":
    sys.path.insert(0, str(Path(__file__).resolve().parent))
from certificate import cli, require

# Each seed is a modulus, a linear form and two rows, before taking their sum.
SMALL = [
    (4, [1, 1], [-1, 1, 0, -1, 1, 0], [-1, -2, 1, 0, -1, -1]),
    (5, [1, -1], [2, -2, -1, 1, 0, 1], [-2, 1, 2, 0, -1, 1]),
    (8, [0, 2], [-1, 3, -2, 3, 0, 0], [-2, -1, -2, 0, 0, 0]),
    (9, [2, -1], [-2, -2, -2, 3, -2, -1], [-2, 4, 1, -4, 1, 0]),
]
EVEN = {16: -5, 32: 7, 64: 11, 128: 15, 256: -21, 512: -29, 1024: -41}
MIXED = {6, 10, 12, 15, 30, 35, 72, 105, 4095}
LOCAL = {7, 11, 13, 16, 17, 25, 32, 49, 125, 128, 243, 625, 1024, 2048, 4096}


def ctr(x, m):
    v = x % m
    return v-m if 2*v >= m else v


def minors(x):
    return [r[i]*s[j]-r[j]*s[i] for r, s in itertools.combinations(x, 2)
            for i, j in itertools.combinations(range(len(x[0])), 2)]


def det(u, v, w):
    return sum(u[i]*(v[(i+1)%3]*w[(i+2)%3]-v[(i+2)%3]*w[(i+1)%3]) for i in range(3))


def rank(x):
    if not any(any(r) for r in x):
        return 0
    if not any(minors(x)):
        return 1
    if min(len(x), len(x[0])) < 3:
        return 2
    require(min(len(x), len(x[0])) == 3, "minor size")
    if len(x) > 3:
        x = list(zip(*x))
    return 3 if any(det(*v) for v in itertools.combinations(zip(*x), 3)) else 2


def endpoints(rows):
    w = len(rows[0])//2
    return rank([r[j:j+w] for r in rows for j in (0, w)]), rank(rows)


def reduced(rows):
    a, b = endpoints(rows)
    if (a, b) == (3, 3):
        return 330  # Full endpoints use one bin in these finite histograms.
    require(sorted((a, b)) == [2, 3], "unexpected rank pair")

    def polynomial(u, v):
        return minors([[u*x+v*y for x, y in zip(r[:3], r[3:])] for r in rows])

    if rank([polynomial(1, 0), polynomial(1, 1), polynomial(0, 1)]) == 3:
        return 100*a+10*b
    require(any(not any(polynomial(u, v)) for u, v in [(1, 0), (0, 1), (1, 1), (1, -1)]),
            "pencil root not certified")
    return 100*a+10*b+1


def finite(m, rows):
    require(all(math.gcd(m, *r) == 1 for r in rows), "nonprimitive")
    require(all(any(z % m for z in minors(a))
                for a in [rows, [r[o:o+3] for r in rows for o in (0, 3)]]), "minor vanished")
    counts, first = Counter(), {}
    for units in itertools.product([i for i in range(1, m) if math.gcd(i, m) == 1], repeat=3):
        tag = reduced([[ctr(q*y, m) for y in r] for q, r in zip(units, rows)])
        counts[tag] += 1
        first.setdefault(tag, list(units))
    require(set(counts) == ({230, 320, 330} if m in (5, 9) else {231, 321, 330}), "support")
    return dict(m=m, trials=sum(counts.values()),
                histogram=[[k, n, first[k]] for k, n in sorted(counts.items())])


def digits(m, row):
    out = [[ctr(x, m), (x-ctr(x, m))//m] for x in row]
    require(all(b+m*c == x and c == ctr(c, m) for x, (b, c) in zip(row, out)), "two digits")
    return out


def congruent(rows, other, m):
    require(list(map(len, rows)) == list(map(len, other)) and
            all((x-y) % m == 0 for r, s in zip(rows, other) for x, y in zip(r, s)), "congruence")


def exact_rows(m, rows, exact):
    congruent(rows, exact, m)
    require(endpoints(exact) == (2, 2), "joint ranks")
    return [digits(m, r) for r in exact]


def small(m, form, x, y):
    rows = [x, y, [a+b for a, b in zip(x, y)]]
    require(all(ctr(v, m) == v for r in rows for v in r), "small row")
    exact = [r[:] for r in rows]
    for r in exact:
        for i in (0, 3):
            r[i+2] = form[0]*r[i]+form[1]*r[i+1]
    return dict(forms=form, rows=rows, exact=exact, base_m=exact_rows(m, rows, exact), **finite(m, rows))


def parameters(m, p):
    h = math.isqrt(m//2)
    if p == 2:
        s = EVEN[m] if h < 26 else -next(k for k in range(2*h-5, 2*h-1) if k % 4 == 1)
        d = 2
    else:
        d = 1
        s = -7 if m == 25 else -next(k for k in range(h+1, min(h+3, math.isqrt(m))+1)
                                      if k*(k+1) % p and (k+1)*h < m)
    q = ctr(s*s, m)
    f, g = (1-s)//d, (s-q)//d
    require(all(ctr(x, m) == x for x in (s, q, f, g)) and math.gcd(m, s*f) == 1, "digits")
    require(d*f == 1-s and d*g == s-q and (g-s*f) % m == 0, "identities")
    require(abs(s) > h and ((abs(s)+1)*h < m or
            (m in (32, 128) and h % 2 == 0 and abs(s)*(h-1)+h < m)), "short obstruction")
    if m <= 4096:
        require(all(abs(ctr(s*i, m)) > h for i in range(1, h+1) if math.gcd(i, m) == 1),
                "short pair")
    return s, q, d, f, g


def local(m, p):
    s, q, d, f, g = parameters(m, p)
    rows = [[1, 1, s, s, 0, 0], [0, f, g, 0, 0, 0], [s, 1, s, q, 0, 0]]
    low = [rows[0], [0, f, f*s, 0, 0, 0], rows[2]]
    out = [[s, s, q, q, 0, 0], rows[1], rows[2]]
    scales = [pow(s, -1, m), 1, 1]
    exact = low[:2]+[[s, 1, s, s*s, 0, 0]]
    require(reduced(low) == 231 and reduced(out) == 321, "switch")
    congruent(rows, low, m)
    congruent(rows, [[q*x for x in r] for q, r in zip(scales, out)], m)
    return dict(m=m, s=s, q=q, d=d, f=f, g=g, H=math.isqrt(m//2), rows=rows,
                low_input=low, low_output_digits=out, low_output_scales=scales,
                exact=exact, base_m=exact_rows(m, rows, exact))


def literal(m, rows):
    choices = []
    for row in rows:
        values = set()
        for a in range(1, m):
            pools = [[v for v in range(-(m//2), (m+1)//2) if (a*v-x) % m == 0] for x in row]
            values.update(itertools.product(*pools))
        choices.append(values)
    require({endpoints(t) for t in itertools.product(*choices)} == {(1, 2), (2, 1), (2, 2)},
            "literal mixed search")
    return math.prod(map(len, choices))


def mixed(m, r, q):
    k = r//2+1
    require(2 <= r < q and math.gcd(r, q) == 1 and r*q == m and
            k*q > m//2 and k*k-1 < m and k == ctr(k, m), "mixed bound")
    v = [r, r*k, q, q*k]
    e = r*pow(r, -1, q)
    rows = [v[:2]+[0, 0], [0, 0]+v[2:]]
    w = [ctr(z, m) for z in v]
    require(endpoints(rows) == (1, 2), "input rank")
    for basis, ranks in [(v, (1, 1)), (w, (2, 1))]:
        matrix = [[b*x for x in basis] for b in (e, 1-e)]
        congruent(rows, matrix, m)
        require(endpoints(matrix) == ranks, "mixed output rank")
    return dict(m=m, r=r, q=q, k=k, e=e, rows=rows, common=w, exact_factor=v, base_m=digits(m, v))


def reconstruct():
    examples = [small(*seed) for seed in SMALL]
    count = sum(x["trials"] for x in examples)
    require(count == 352, "short enumeration")
    scan, witnesses, extra, table = [], [], [], []
    full = 0
    for m in range(4, 4097):
        if m in (4, 5, 8, 9):
            scan.append((m, "table"))
            continue
        p = next(z for z in range(2, m+1) if m % z == 0)
        r = m
        while r % p == 0:
            r //= p
        if r > 1:
            r, q = sorted((r, m//r))
            case = mixed(m, r, q)
            if m in (6, 10, 12):
                full += literal(m, case["rows"])
            scan.append((m, "mixed", r, q))
        else:
            case = local(m, p)
            if m <= 16:
                extra.append(finite(m, case["rows"]))
            if case["H"] < (26 if p == 2 else 8):
                table.append([case[key] for key in ("m", "s", "q", "d", "f", "g")])
            scan.append((m, "prime_power", case["s"], case["q"], case["f"], case["g"]))
        if m in MIXED or m in LOCAL:
            require(("k" in case) == (m in MIXED), "case type")
            witnesses.append(case)
    require(len(table) == 41 and len(witnesses) == 24, "digit coverage")
    beyond = 0
    for p, power in itertools.product((2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 97), (20, 51, 127)):
        local(p**power, p)
        beyond += 1
    samples = []
    for pct in (1, 10, 25, 40, 49, 50, 51, 60, 75, 90, 99):
        t = pct/100
        z = min(t, 1-t)
        samples.append(dict(percent=pct, mixed=z, input=math.log2(1+2**(1-t)),
                            output=math.log2(1+2**t), one=math.log2(1+2**z),
                            small_regular=1+z*math.log2(1.5), two=1))
    result = dict(name="Minimum number of entries for a one-channel switch, balanced digit alphabet at the modulus",
                  sizes={"2,3": None, "prime_power_ge4": 18, "multiple_primes": 8},
                  height="Digits from -floor(m/2) through ceil(m/2)-1. Per-output arbitrary scalar.",
                  samples=samples, example16=local(16, 2), small=examples, extra=extra,
                  finite_parameters=table, witnesses=witnesses, counts=dict(Counter(z[1] for z in scan)),
                  sweep=[4, 4096], beyond=beyond, violations=0,
                  scan_sha=hashlib.sha256(str(scan).encode()).hexdigest(),
                  source_sha={"digit.py": "b911412fdc0b385906a1b44eebf8efa90feedbc2f45714ab9e3c77d09471385f",
                              "dot_class.py": "9285bf00178fc7bbde91863e72c54d6124c602c6b7423e3c75abd7faad12425d",
                              "pencil.py": "698a66287b8e10c79a07119afd8ee88f985ec677d566649679e397f62a886bcd"})
    return result, f"{len(scan)} moduli, {count} small, {sum(z['trials'] for z in extra)} extra, {full} mixed"


TABLES = [("samples",), ("small",), ("extra",), ("finite_parameters",), ("witnesses",),
          ("small", 0, "histogram"), ("extra", 0, "histogram")]
CORRUPTIONS = [
    (("samples", 0, "percent"), 101),
    (("samples", 5, "one"), 1.0),
    (("witnesses",), [local(16, 2)]),
    (("witnesses", 0, "m"), 4097),
    (("witnesses", 1, "base_m", 0, 0, 0), 99),
    (("finite_parameters", 0, 2), 0),
    (("small", 0, "forms"), []),
    (("extra", 0, "trials"), 0),
    (("counts", "mixed"), 0),
    (("source_sha",), {}),
]

if __name__ == "__main__":
    cli("digit", reconstruct, TABLES, CORRUPTIONS)
