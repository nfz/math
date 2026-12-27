"""Recompute the numerical certificates and compare them with main.tex.

Run python3 -I -B -O checks/crosscheck.py with Python 3.9 or later.
This standalone check uses exact rational arithmetic. It verifies the
printed examples and intervals, assuming the paper's analytical bounds.
The source reader expects the particular LaTeX layout used in this paper.
"""
from fractions import Fraction as F
from itertools import product
from pathlib import Path
import re

SOURCE = Path(__file__).resolve().parents[1] / "main.tex"
T, B = 512, 28
UNITS = (1, 3, 2, 2)  # Four times W0(x,y), in input-major order.


def check(test, why):
    if not test:
        raise ArithmeticError(why)


def ln_interval(x, N=230):
    # ln(x) = -ln(1-u). Majorize terms N+1,... by a geometric series.
    u = F(x-1, x)
    lo = sum(u**i/i for i in range(1, N+1))
    return lo, lo + u**(N+1) / ((N+1)*(1-u))


def walk():
    # P(J_k=j)*j/k = (3/4)*P(J_{k-1}=j-1). Use two successive
    # integer CDFs. Compare powers by updating the cut at most once.
    prev, cut, power, a, b = [1], 0, 1, 0, 0
    for k in range(1, T+1):
        if 3*power < (1 << k):
            cut, power = cut+1, power*3
        check(power < 1 << k < 3*power, "walk cut")
        row = [v + 3*w for v, w in zip(prev+[0], [0]+prev)]
        a = 4*a + sum(row[:cut+1])
        b = 4*b + 3*sum(prev[:cut])
        prev = row
    two, two_hi = ln_interval(2)
    three, three_hi = ln_interval(3)
    return ((a-b*three_hi/two)/4**T, (a-b*three/two_hi)/4**T,
            three/two_hi, three_hi/two)


def capacities(T=T, B=B):
    # Minimize packed leaves instead of maximizing remainders. After k
    # biased moves, j heavy, stopping means all remaining moves are fair.
    # The floor is the number of units per final leaf, multiplied below
    # by the number of copies of that leaf under the fair suffix.
    pows = [3**j for j in range(T+1)]
    total = 0
    # All levels b >= T have zero remainder.
    for b in range(min(T, B)):
        row = [x >> (T-b) for x in pows]
        for k in range(T-1, -1, -1):
            cont = [a+c for a, c in zip(row, row[1:])]
            if k <= b:
                row = cont  # integral normalized masses attain full capacity on stopping
            else:
                row = [min(v, (x >> (k-b)) << (T-k)) for x, v in zip(pows, cont)]
        total += F(1) - F(row[0], 2**(T+b))
    return total


def finite(n):
    # Interleaved input/output indices, then a bottom-up capacity array.
    initial = [1]
    for _ in range(n):
        initial = [w*c for w in initial for c in UNITS]
    r, weights, replay = initial[:], [], [0]*len(initial)
    outputs = [[], []]
    words = list(product([0, 1], repeat=n))
    while any(r):
        rows = [r]
        for _ in range(n):
            v = rows[-1]
            rows.append([min(max(v[t:t+2]), max(v[t+2:t+4])) for t in range(0, len(v), 4)])
        w = rows[-1][0]
        check(w > 0, "stuck")
        weights.append(w)
        policy = {}
        for x in words:
            i = 0
            for k, bit in enumerate(x, 1):
                t = 4*i + 2*bit
                v = rows[n-k]
                y = int(v[t+1] > v[t])
                check(policy.setdefault(x[:k], y) == y, "future input")
                i = t + y
            if n == 1:
                outputs[bit].append(y)
            r[i] -= w
            check(r[i] >= 0, "negative")
            # Replay the policy on the original labeled input. Never reuse
            # the removal index as a certificate of the input labels.
            leaf = 0
            for k, request in enumerate(x, 1):
                leaf = 4*leaf + 2*request + policy[x[:k]]
            check(leaf == i, "policy and removed path disagree")
            replay[leaf] += w
    for i, w in enumerate(replay):
        digits = [(i >> (2*k)) & 3 for k in range(n)]
        check(w == 3**digits.count(1) * 2**sum(d >= 2 for d in digits), "wrong output")
    check(sum(weights) == 4**n, "mass")
    return weights, len(replay), outputs


def entropy(weights):
    """Shannon entropy of the dyadic weights in the first two examples."""
    total = sum(weights)
    check(all(w > 0 and w & (w-1) == 0 for w in weights + [total]), "non-dyadic example")
    return sum(F(w, total) * (total.bit_length() - w.bit_length()) for w in weights)


def recompute():
    lo, hi, lg_lo, lg_hi = walk()
    packed = capacities()
    rho_bound = F(483, 500)
    t = 4*rho_bound**2 - 2
    check(t > 0 and t*t > 3, "rho bound")
    tail = 4*rho_bound**T + F(2, 2**B)
    examples = [finite(n) for n in range(1, 6)]
    return (lo, hi, lg_lo, lg_hi), packed, tail, examples


def unique(pattern, text, label):
    hits = re.findall(pattern, text, flags=re.S)
    check(len(hits) == 1, "Missing or ambiguous " + label)
    return hits[0]


def table_body(table):
    body = unique(r"\\midrule(.*?)\\bottomrule", table, "table body")
    rows = body.split(r"\\")
    check(rows.pop() == "", "last table row")
    return [row.split("&") for row in rows]


# Guard the link between the reviewed expressions and the executable
# arithmetic. These are literal transcription checks, not proof checking.
FORMULAS = {
    "lower": (r"L_T=\sum_{k=1}^T\frac{1}{k4^k}"
              r"\sum_{\substack{0\le j\le k\\3^j<2^k}}\binom{k}{j}3^j(k-j\log 3)."),
    "log": r"\frac{A(3)}{A(2)+E(2)}<\log 3<\frac{A(3)+E(3)}{A(2)}.",
    "stopval": r"Q_{k,j}=\bigl(3^j\bmod 2^{\max(k-b,0)}\bigr)\,4^{T-k}.",
    "rec": r"A_{k,j}=\max\{Q_{k,j},\,A_{k+1,j}+A_{k+1,j+1}\},\qquad 0\le j\le k.",
    "truncated": r"c_*\le\sum_{b=0}^{\infty}R_{\infty,b}\le P_{T,B}+4(0.966)^T+2^{1-B}.",
}


def check_expressions(tex):
    for label, formula in FORMULAS.items():
        body = unique(r"\\label\{eq:" + label + r"\}(.*?)\\end\{equation\}", tex, label)
        check(body == formula.replace(" ", ""), "expression " + label)
    for label, fragment in [
        ("log series", r"A(x)=2\sum_{i=0}^{39}\frac{z^{2i+1}}{2i+1},\qquad"
                       r"E(x)=\frac{2z^{81}}{81(1-z^2)}"),
        ("scale", r"$A_{k,j}=2^{2T-k}V_{k,j}$"),
        ("terminal", r"$A_{T,j}=Q_{T,j}$"),
        ("normalization", r"$R_{T,b}=A_{0,0}/4^T$"),
        ("labeled numerator", r"2^{\#\{i:x_i=1\}}3^{\#\{i:x_i=0,\,y_i=1\}}"),
        ("tie rule", r"choosing output $0$ in a tie."),
        ("example tie rule", r"With ties resolved in favor of output $0$"),
        ("one-use example", r"$D_1=11/2>4+\log e$"),
        ("adaptive example", r"$F_3(4)=1/4+(3/4)(1/4)^2=19/64$"),
    ]:
        check(tex.count(fragment.replace(" ", "")) == 1, "expression " + label)


def check_tex(raw, results):
    """Compare the printed values, labels and row order with the recomputation."""
    tex = re.sub(r"\s+", "", re.sub(r"(?m)(?<!\\)%.*$", "", raw))
    check_expressions(tex)
    walk_result, packed, tail, examples = results
    lo, hi, lg_lo, lg_hi = walk_result
    check(tex.count(r"\newcommand{\W}{W_0}") == 1, "channel symbol")
    matrix = unique(r"\\label\{eq:W\}\\W=\\begin\{pmatrix\}(.*?)\\end\{pmatrix\}",
                    tex, "channel matrix")
    entries = [str(F(c, 4)) for c in UNITS]
    check(matrix.split(r"\\[1pt]") == ["&".join(entries[:2]), "&".join(entries[2:])],
          "channel input and output labels")

    # Check every seed column, including the input labels and the tie rule.
    example = unique(r"\\label\{ex:one\}(.*?)\\end\{example\}", tex, "one-step example")
    array = unique(r"\\begin\{array\}\{c\|ccc\}(.*?)\\end\{array\}", example, "seed table")
    weights, _, outputs = examples[0]
    expected = [[r"\text{Seedvalue}", *map(str, range(1, len(weights)+1))],
                [r"\text{Probability}", *(str(F(w, 4)) for w in weights)]]
    for x, row in enumerate(outputs):
        expected.append([r"\text{Outputforinput}" + str(x), *map(str, row)])
    check([r.split("&") for r in array.replace(r"\hline", "").split(r"\\")] == expected,
          "one-step seed table")
    check("entropy$" + str(entropy(weights)) + "$" in example, "one-step entropy")

    tables = re.findall(r"\\begin\{tabular\}(.*?)\\end\{tabular\}", tex)
    check(len(tables) == 2, "expected two tabular environments")
    bounds, counts = tables
    check(r"\topruleQuantity&Lowerendpoint&Upperendpoint\\\midrule" in bounds,
          "interval column labels")
    check(unique(r"\$T=(\d+)\$and\$B=(\d+)\$", tex, "parameters") == (str(T), str(B)),
          "truncation parameters")
    check(r"\rho=\frac{\sqrt{1/2}+\sqrt{3/2}}{2}<0.966" in tex and
          r"\leP_{T,B}+4(0.966)^T+2^{1-B}" in tex and r"$\rho<0.966$" in tex,
          "tail parameters")
    rows = table_body(bounds)
    targets = [(f"$L_{{{T}}}$", lo, hi),
               (f"$P_{{{T},{B}}}$", packed, packed),
               (f"$4(0.966)^{{{T}}}+2^{{{1-B}}}$", tail, tail)]
    check(len(rows) == len(targets), "interval row count")
    endpoints = []
    for row, (name, a, b) in zip(rows, targets):
        check(len(row) == 3 and row[0] == name, "interval label " + name)
        check(all(re.fullmatch(r"\$\d+\.\d{12}\$", cell) for cell in row[1:]),
              "interval precision " + name)
        left, right = (F(cell[1:-1]) for cell in row[1:])
        check(left < a <= b < right and right-left == F(1, 10**12), "interval " + name)
        endpoints.append((left, right))

    lower, upper = unique(r"\\label\{eq:baseline\}(\d+\.\d{7})<c_\*<(\d+\.\d{7})"
                          r"\.?\\end\{equation\}", tex, "earlier interval")
    abstract = unique(r"\\begin\{abstract\}(.*?)\\end\{abstract\}", tex, "abstract")
    revised = unique(r"\\label\{eq:constant\}(\d+\.\d{12})\\lec_\*<(\d+\.\d{12})"
                     r"\.?\\end\{equation\}", tex, "revised theorem")
    check(revised == ("1.079605930131", "1.204220943369"), "revised endpoints")
    check(re.findall(r"\d+\.\d+", abstract) == list(revised) and
          r"1.079605930131\lec_*<1.204220943369" in abstract, "abstract bounds")
    check(unique(r"\$c_\*>(\d+\.\d+)\$", tex, "lower conclusion") == lower, "lower claim")
    rounded, claim = unique(r"\$c_\*\\le(\d+\.\d{12})<(\d+\.\d+)\$", tex, "upper conclusion")
    check(upper == claim, "upper claim")
    check((lower, upper) == ("1.0666928", "1.3656151"), "earlier thresholds")
    check(F(lower) < endpoints[0][0] < lo <= hi < packed+tail <
          endpoints[1][1]+endpoints[2][1] == F(rounded) < F(upper), "excess inequalities")

    horizons = list(range(1, len(examples)+1))
    header = unique(r"\\topruleHorizon\$n\$&(.*?)\\\\\\midrule", counts, "horizons")
    check(header.split("&") == list(map(str, horizons)), "horizon sequence")
    plans = [len(weights) for weights, _, _ in examples]
    equations = [count for _, count, _ in examples]
    check(table_body(counts) == [
        ["Plansremoved", *map(str, plans)],
        [r"Equalitiesin\eqref{eq:exact}checked", *(f"{n:,}" for n in equations)]],
        "plan and equality counts")
    total = f"{sum(equations):,}".replace(",", "{,}")
    check(tex.count("$" + total + "$") == 1, "total equality count")

    weights = examples[1][0]
    seq, denom, bits = unique(r"\$n=2\$[^$]*\$\(([\d,]+)\)/(\d+)\$[^$]*"
                              r"\$(\d+/\d+)\$", tex, "two-step example")
    check(list(map(int, seq.split(","))) == weights and int(denom) == sum(weights),
          "two-step probabilities")
    check(F(bits) == entropy(weights), "two-step entropy")
    cited = unique(r"\$13/4-\(3/8\)\\log3=(\d+\.\d{6})\\ldots\$", tex, "cited optimum")
    check(F(cited) < F(13, 4)-3*lg_hi/8 < F(13, 4)-3*lg_lo/8 <
          F(cited)+F(1, 10**6) < F(bits), "cited entropy and strict gap")
    # Check the decimal expansion of the historical bound only.
    old = unique(r"\$\[1,(\d+\.\d{10})\\ldots\]\$", tex, "cited rate interval")
    check(F(old) < F(145, 96)-9*lg_hi/64 < F(145, 96)-9*lg_lo/64 <
          F(old)+F(1, 10**10), "cited rate decimal")
    return rounded, plans, sum(equations)


if __name__ == "__main__":
    value, plans, count = check_tex(SOURCE.read_text(encoding="utf-8"), recompute())
    print(f"Verified the printed bounds for T={T}, B={B}. Outward sum = {value}.")
    print(f"Verified {count} equalities. Plans for n=1 through 5 = {plans}.")
