"""Emit and check the sampled curves inside the P03 TeX figure.

The defaults print LaTeX. --check compares the existing in-source figure.
Plotting uses floating point. The separate transitions.py certifies the
threshold and Taylor data with rational interval arithmetic.
"""
from functools import lru_cache
from math import erfc, exp, pi, sqrt
from pathlib import Path
from statistics import NormalDist
import sys


def require(test, reason):
    if not test:
        raise ArithmeticError(reason)


u = 0.04409276962766209
end = 0.20103755514811506
normal = NormalDist()
left, length = 88.0, 338.0
split0, split1 = 117.0, 214.0
d0, d1 = 27.0, 100.0
alpha = 1/sqrt(3)


def xpos(c):
    return left+4*c*length


@lru_cache(maxsize=None)
def law(x):
    if x == 0:
        return 0.5, 2.
    z = -normal.inv_cdf(x)
    # Simpson's rule starting at the exactly known tail f(1/2).
    n = 128 if z < 2 else 384
    h = z/n
    s = 0.
    k = -alpha/sqrt(2)
    for i in range(n+1):
        t = i*h
        s += (1 if i in (0, n) else 4 if i % 2 else 2)*exp(-t*t/2)*erfc(k*t)
    f = 1/6+h*s/(6*sqrt(2*pi))
    return f, 0.5*erfc(k*z)/f


@lru_cache(maxsize=None)
def pair(t):
    if t == 0:
        return u, u
    if t == 1:
        return 0., end
    x = u*(1-t*t)**3
    a = law(x)[1]
    low, high = u, end
    for _ in range(44):
        mid = (low+high)/2
        if law(mid)[1] < a:
            low = mid
        else:
            high = mid
    y = (low+high)/2
    require(x < u < y and abs(law(y)[1]-a) < 1e-9, "interior branch")
    return x, y


def point(t, row):
    x, y = (0., end+t*(0.25-end)) if row == 3 else pair(t)
    c = x+y
    if row < 2:
        value = (x, y)[row]/c
        return xpos(c), split0+(split1-split0)*value
    d = sqrt(max(0., 2*law(y)[0]*(law(x)[0]-law(y)[0])))
    return xpos(c), d0+(d1-d0)*d/0.4


def xy(p):
    return f"({p[0]:.3f},{p[1]:.3f})"


def curves():
    result = ["% BEGIN numerical allocation curves"]
    for row, n in ((0, 24), (1, 24), (2, 24), (3, 4)):
        if row == 2:
            result.append(r"\color[rgb]{0.69,0.25,0.09}%")
        for i in range(n):
            a = point(i/n, row)
            b = point((i+1)/n, row)
            mid = point((i+0.5)/n, row)
            h = tuple(2*m-(x+y)/2 for m, x, y in zip(mid, a, b))
            result.append(r"\qbezier[48]"+xy(a)+xy(h)+xy(b))
            for t in (0.25, 0.75):
                expected = point((i+t)/n, row)
                curve = tuple((1-t)**2*x+2*t*(1-t)*y+t*t*z for x, y, z in zip(a, h, b))
                require(max(abs(x-y) for x, y in zip(expected, curve)) < 0.25,
                        f"curve sample {i}, {row}: {expected} vs {curve}")
    result.append("% END numerical allocation curves")
    return "\n".join(result)


if __name__ == "__main__":
    tex = curves()
    if sys.argv[1:] == ["--check"]:
        paper = (Path(__file__).resolve().parents[1]/"main.tex").read_text(encoding="utf-8")
        require(paper.count(tex) == 1, "in-source curves differ from plotting output")
        print("PASS allocation figure | 76 arcs, 152 checked intermediate samples")
    elif not sys.argv[1:]:
        print(tex)
    else:
        raise SystemExit("Print without arguments, or supply --check")
