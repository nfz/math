"""Link the local integer calculations to printed expressions and examples."""

from fractions import Fraction as Q
from pathlib import Path
from runpy import run_path
import re

ROOT = Path(__file__).resolve().parents[1]
BINARY = run_path(str(ROOT / "checks" / "binary.py"))
check = BINARY["check"]


def verify(text, lower, upper):
    gains, base, extra = lower
    M, (prefix_lo, prefix_hi), (cost_lo, cost_hi), (scheduled, greedy) = upper
    tex = re.sub(r"\s+", "", re.sub(r"(?m)(?<!\\)%.*$", "", text))

    def once(fragment, name):
        check(tex.count(fragment.replace(" ", "")) == 1, name)

    once(r"$N=512$, $H=100$, $Q=10^{12}$ and $J=512$", "selection parameters")
    once(r"$T=128$, $D=128$ and $L=58$", "schedule parameters")
    once(r"\PP_\eta(r>t)+\beta\PP_\eta(r>s)\le1+\frac{\beta(d-1)}{w}", "pair")
    once(r"\widehat U'_i\le\beta/w", "restart barrier")
    once(r"\lfloor\frac{h_i(w)b_{a-i}(1)}{4^i}\right\rfloor", "restart rounding")
    once(r"d_{k,j}a_{N-k}\ind_{\{3^j>2^k x\}}", "strict tail")
    once(r"\frac{Q\delta B_{l,u}}{0.693148}\min\left(\frac1u,\frac1{\beta(w-l)}\right)",
         "cell bound")
    once(r"\frpart{u}\ind_{\{\frpart{u}<y\}}", "strict fractional cutoff")
    once(r"Z_{T,j}=(3^j-2^T)_+", "terminal complement")
    once(r"Z_{k,j}=\min\left\{4^{T-k}\big(3^j-r\ind_{\{Dr<i2^k\}}\big),\,"
         r"Z_{k+1,j}+Z_{k+1,j+1}\right\}", "complement recursion")
    once(r"\big(\lfloor K f_i\rfloor-\lfloor K f_{i+1}\rfloor\big)", "cumulative counts")
    rows = re.findall(r"\((\d+),(\d+)\)&(\d+)", tex)
    check(len(rows) == len(gains) and {(int(j), int(k)): int(v) for j, k, v in rows} == gains,
          "trigger weights")
    once(r"\lfloor Q L_{512}\rfloor=" + str(base) + r",\qquad b_{100}(1)=" + str(extra),
         "lower integers")
    lower_text = f"{(base+extra)//10**12}.{(base+extra)%10**12:012d}"
    once(r"\frac{" + str(base) + "+" + str(extra) + r"}{10^{12}}=" + lower_text, "integer sum")
    once(r"\label{eq:intermediate}" + lower_text + r"\le c_*<1.28871624882.", "local interval")

    for token, lo, hi in (("M", M, M), ("P", prefix_lo, prefix_hi),
                          (r"P+M\log(e/M)", cost_lo, cost_hi)):
        rows = re.findall(r"(\d+\.\d{11})&<" + re.escape(token) + r"<(\d+\.\d{11})", tex)
        check(len(rows) == 1, "enclosure shape")
        a, b = map(Q, rows[0])
        check(a < lo <= hi < b and b-a == Q(1, 10**11), "upper enclosures")
    once(r"$c_*<1.28871624882$", "upper conclusion")
    once("$(" + ",".join(map(str, scheduled)) + ")$ over $1024$", "scheduled example")
    once("(" + ",".join(map(str, greedy)) + ").", "greedy example")


EDITS = (
    (r"\widehat U'_i\le\beta/w", r"\widehat U'_i\le1/w", "restart barrier"),
    (r"3^j>2^k x", r"3^j\ge2^k x", "strict tail"),
    (r"\frac1{\beta(w-l)}", r"\frac1{\beta(w-u)}", "cell bound"),
    ("14852457234", "14852457235", "trigger weights"),
    (r"Dr<i2^k", r"Dr\le i2^k", "complement recursion"),
    (r"\lfloor K f_{i+1}\rfloor", r"\lceil K f_{i+1}\rceil", "cumulative counts"),
    ("0.45182687339", "0.45182687340", "upper enclosures"),
    ("128,128,115,81,64", "128,128,116,80,64", "scheduled example"),
)


if __name__ == "__main__":
    source = (ROOT / "main.tex").read_text(encoding="utf-8")
    low, high = BINARY["lower"](), BINARY["upper"]()
    verify(source, low, high)
    for old, new, reason in EDITS:
        check(source.count(old) == 1, "mutation location " + reason)
        try:
            verify(source.replace(old, new), low, high)
        except ArithmeticError as exc:
            check(str(exc) == reason, "unexpected rejection " + str(exc))
        else:
            raise ArithmeticError("missed mutation " + reason)
    print(f"PASS: local certificates, printed examples and {len(EDITS)} transcription mutations.")
