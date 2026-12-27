"""Finite, exact checks for Sections 7 and 8. Python 3.9+, standard library."""

from collections import defaultdict
from fractions import Fraction as Q
from functools import lru_cache
from itertools import product
from math import ceil, isqrt, prod
from pathlib import Path


def check(condition, message):
    if not condition:
        raise ValueError(message)


def inputs(rows, n):
    return product(range(len(rows)), repeat=n)


def target(rows, n):
    check(all(sum(w) == 1 and min(w) > 0 for w in rows), "row")
    return {(x, y): prod(rows[u][v] for u, v in zip(x, y))
            for x in inputs(rows, n)
            for y in product(*(range(len(rows[u])) for u in x))}


def take(residual, plan, amount):
    check(amount > 0, "empty plan")
    for x, y in plan.items():
        residual[x, y] -= amount
        check(residual[x, y] >= 0, "exceeded leaf")


def best(rows, n, residual, x=(), y=()):
    """A largest single plan fitting the leaf budgets."""
    if len(x) == n:
        return residual[x, y], {x: y}
    choices = [max((best(rows, n, residual, x + (u,), y + (v,))
                    for v in range(len(row))), key=lambda pair: pair[0])
               for u, row in enumerate(rows)]
    return min(a for a, _ in choices), {t: w for _, p in choices for t, w in p.items()}


def greedy(rows, n, residual):
    plans = []
    while any(residual.values()):
        p, plan = best(rows, n, residual)
        take(residual, plan, p)
        plans.append((p, plan))
    return plans


def replay(rows, n, plans):
    """Verify causality and every labeled path independently."""
    residual = target(rows, n)
    for weight, plan in plans:
        check(len(plan) == len(rows)**n, "incomplete plan")
        prefixes = {}
        for x, y in plan.items():
            for j in range(1, n + 1):
                check(prefixes.setdefault(x[:j], y[:j]) == y[:j], "future input")
        take(residual, plan, weight)
    check(not any(residual.values()), "incorrect output law")
    return len(residual)


def pack(rows, n, counts, x=(), y=()):
    """Integral packing by joining lists, allowing different matchings."""
    if len(x) == n:
        return [{x: y} for _ in range(counts[x, y])]
    lists = [[q for v in range(len(row))
              for q in pack(rows, n, counts, x + (u,), y + (v,))]
             for u, row in enumerate(rows)]
    return [{t: w for q in group for t, w in q.items()} for group in zip(*lists)]


def check_repacking():
    # b=3>s=2. Both rows outside U have a strict contraction at alpha=1/2.
    rows = ((Q(1, 2),) * 2, (Q(3, 4), Q(1, 4)),
            (Q(31, 32), Q(1, 64), Q(1, 64)))
    theta = Q(97, 100)
    for row in rows[1:]:
        upper = sum(Q(1 + isqrt(int(w * 10**12 / 2)), 10**6) for w in row)
        check(upper <= theta, "contraction")
    n = 2
    seed = greedy(rows, n, target(rows, n))
    replay(rows, n, seed)
    P = Q(1, 2**(n+1))
    classes = defaultdict(list)
    for mass, plan in seed:
        a = P
        while a > mass/2:
            a *= Q(7, 8)
        check(mass * Q(7, 16) < a <= mass/2, "weight rounding")
        classes[a].extend((plan, bit) for bit in (0, 1))

    residual = target(rows, n+1)
    extended = []
    losses = []
    for a, copies in classes.items():
        exact = dict.fromkeys(residual, Q(0))
        for plan, bit in copies:
            for x in inputs(rows, n+1):
                if 0 in x:
                    j = x.index(0)
                    y = plan[x[:j] + x[j+1:]]
                    exact[x, y[:j] + (bit,) + y[j:]] += 1
                else:
                    for v, w in enumerate(rows[x[-1]]):
                        exact[x, plan[x[:-1]] + (v,)] += w
        counts = {key: int(value) for key, value in exact.items()}
        retained = pack(rows, n+1, counts)
        lost = len(copies) - len(retained)
        losses.append(lost)
        # Squaring removes the square root in the class loss estimate.
        check(0 <= lost and (a*lost)**2 <= (a/P)*theta**(2*n), "class loss")
        for plan in retained:
            take(counts, plan, 1)
            take(residual, plan, a)
            extended.append((a, plan))
        check(best(rows, n+1, counts)[0] == 0, "nonmaximal packing")

    check(sum(losses) > 0 and extended, "need both retained and lost plans")
    remainder = 1 - sum(p for p, _ in extended)
    check(0 < remainder < 1, "remainder")
    filled = greedy(rows, n+1, residual)
    paths = replay(rows, n+1, extended + filled)
    check(Q(39, 100) < remainder < Q(40, 100), "residual range")
    print(f"multirow: {len(classes)} classes, {sum(losses)} discarded,"
          f" {len(extended)} retained, 0.39 < residual < 0.40, {paths} paths")


def check_universal():
    tests = 0
    for s, n in product((2, 3, 4), (1, 2, 3)):
        K = s**n
        for k in range(9):
            u = Q(k, 8*K)
            frontier = {(): Q(1)}
            for j in range(1, n+1):
                small = s**(n-j)*u/(1-(K-s**(n-j+1))*u)
                row = (1-(s-1)*small,) + (small,)*(s-1)
                check(min(row) >= 0 and sum(row) == 1, "grid row")
                frontier = {y+(v,): w*prob for y, w in frontier.items()
                            for v, prob in enumerate(row if not any(y) else (Q(1, s),)*s)}
            check(len(frontier) == K and frontier.pop((0,)*n) == 1-(K-1)*u
                  and set(frontier.values()) == {u}, "distinguished leaf")
            tests += 1
    rows = ((Q(1, 2),) * 2, (Q(1, 11), Q(10, 11)), (Q(2, 7), Q(5, 7)))
    n = 2
    K = 2**n
    residual = target(rows, n)
    plans = []
    for i in range(12):
        mass = Q(K-1, K)**i/K
        cap, plan = best(rows, n, residual)
        check(cap >= mass, "universal removal")
        take(residual, plan, mass)
        plans.append((mass, plan))
    replay(rows, n, plans + greedy(rows, n, residual))
    print(f"universal: {tests} distinguished-leaf tests, {len(plans)} geometric removals")


def check_stopping():
    checked = 0
    for n in (2, 3, 4):
        rows = ((Q(1, 2),) * 2, (Q(15, 32), Q(17, 32)))
        K = 2**n
        plans = greedy(rows, n, target(rows, n))
        replay(rows, n, plans)
        p = [w for w, _ in plans]
        check(p == sorted(p, reverse=True), "greedy order")
        low = []
        for y in product((0, 1), repeat=n):
            value = minimum = Q(1)
            for v in y:
                value *= 2*rows[1][v]
                minimum = min(value, minimum)
            low.append(minimum)
        area = 1 - sum(low)/K
        check(sum(p[K:]) <= area, "greedy remainder")
        cuts = sorted({K*w for w in p} | set(low) | {Q(0), Q(1)})
        for t in cuts[1:-1] + [(a+b)/2 for a, b in zip(cuts, cuts[1:])]:
            @lru_cache(None)
            def adaptive(j, u):
                if not j:
                    return Q(u <= t), Q(ceil(u-t))
                vals = []
                for row in rows:
                    children = [adaptive(j-1, u*2*w) for w in row]
                    vals.append(tuple(sum(c)/2 for c in zip(*children)))
                return (Q(1) if u <= t else max(x for x, _ in vals),
                        min(x for _, x in vals))

            crossing, count = adaptive(n, Q(1))
            check(crossing == Q(sum(v <= t for v in low), K), "adaptive crossing")
            F = sum(w for w in p if K*w <= t)
            N = Q(sum(K*w > t for w in p), K)
            check(Q(15, 16)*t*crossing <= F <= t, "size distribution")
            check(N >= max(count, 1-crossing), "counting test")
            checked += 1
    print(f"stopping: {checked} exact thresholds, n=2,3,4, last area {area}")


def check_example():
    n, eps = 2**28, Q(1, 2048)
    r = 1-2*eps
    # sqrt(1-4 eps^2) <= 1-2 eps^2, hence zeta^2 <= 1-eps^2.
    check(r == Q(1023, 1024) and 1-4*eps**2 <= (1-2*eps**2)**2
          and eps**2 == Q(1, 2**22) and n*eps**2/2 == 32, "affinity")
    z = Q(1, 2**32)  # upper bounds exp(-32) and 1/K
    lower = r*(1-z)**2
    t = Q(1, 3)
    lo = sum(2*t**j/j for j in range(1, 81, 2))
    hi = lo + 2*t**81/(81*(1-t*t))
    check(lower/hi > Q("1.44128") and 1/lo < Q("1.44270"), "bits")
    check(2*(1-lower) + z < Q("0.001954"), "ranked total variation")
    tex = (Path(__file__).resolve().parents[1]/"main.tex").read_text(encoding="utf-8")
    for marker in (r"\epsilon=1/2048", "n=2^{28}", "1.44128 < E_n(W) < 1.44270",
                   r"\|p-\gamma_K\|_{\rm TV}<0.001954", r"\label{th:small}",
                   r"E_n(W^{(n)})\sim\sqrt{2/\pi}\,h_n\log(1/h_n)"):
        check(tex.count(marker) == 1, f"source mismatch {marker}")
    print("near-uniform example: 1.44128 < excess < 1.44270 bits, TV < 0.001954")


if __name__ == "__main__":
    check_repacking()
    check_universal()
    check_stopping()
    check_example()
