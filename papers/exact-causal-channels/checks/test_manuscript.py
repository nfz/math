"""Exercise the second calculation and its link to the LaTeX source in memory."""

from fractions import Fraction
from pathlib import Path
from runpy import run_path


# A change in the calculation or source must fail at the named check.
EDITS = (
    ("walk cut", r"\\3^j<2^k", r"\\3^j>2^k", "expression lower"),
    ("reward", "4^{T-k}.", "4^{k-T}.", "expression stopval"),
    ("recursion", r"\max\{Q_{k,j},", r"\min\{Q_{k,j},", "expression rec"),
    ("scaling", "2^{2T-k}V_{k,j}", "2^{2T+k}V_{k,j}", "expression scale"),
    ("coefficient", "2^{1-B}.", "2^{-B}.", "expression truncated"),
    ("input labels", r"1/4&3/4\\[1pt]1/2&1/2", r"1/2&1/2\\[1pt]1/4&3/4",
     "channel input and output labels"),
    ("word probability", r"2^{\#\{i:x_i=1\}}", r"2^{\#\{i:x_i=0\}}",
     "expression labeled numerator"),
    ("feedback", "19/64", "16/64", "expression adaptive example"),
    ("tie choice", "choosing output $0$", "choosing output $1$", "expression tie rule"),
    ("example tie", "in favor of output $0$", "in favor of output $1$", "expression example tie rule"),
    ("plans", "46 & 107", "46 & 106", "plan and equality counts"),
    ("seed masses", "(4,4,2,2,1,1,1,1)/16", "(4,3,3,2,1,1,1,1)/16",
     "two-step probabilities"),
    ("walk bound", "1.066692858175", "1.066692858174", "interval $L_{512}$"),
    ("partial sum", "1.365614903804", "1.365614903805", "interval $P_{512,28}$"),
    ("tail bound", "0.000000088799", "0.000000088798", "interval $4(0.966)^{512}+2^{-27}$"),
    ("addition", "1.365614992604", "1.365614992603", "excess inequalities"),
)


def replace_one(text, old, new):
    if text.count(old) != 1:
        raise RuntimeError(f"Expected exactly one occurrence of {old!r}")
    return text.replace(old, new)


def rejected(name, reason, action, *args):
    try:
        action(*args)
    except ArithmeticError as exc:
        if str(exc) != reason:
            raise RuntimeError(f"{name} failed for the wrong reason") from exc
        print(f"{name} rejected: {exc}")
    else:
        raise RuntimeError(f"{name} was accepted")


def main():
    source = Path(__file__).with_name("crosscheck.py")
    module = run_path(str(source))
    results = module["recompute"]()
    raw = module["SOURCE"].read_text(encoding="utf-8")
    module["check_tex"](raw, results)
    if module["capacities"](1, 3) != Fraction(1, 2):
        raise ArithmeticError("zero remainder beyond the horizon")
    print("Baseline passed, including T=1, B=3")
    # Reverse labels only after the one-step example, preserving the counts.
    changed = replace_one(source.read_text(encoding="utf-8"), "t = 4*i + 2*bit",
                          "t = 4*i + 2*(bit if n == 1 else 1-bit)")
    scope = {"__name__": "mutant", "__file__": str(source)}
    exec(compile(changed, "<reversed input labels>", "exec"), scope)
    rejected("relabeled path", "policy and removed path disagree", scope["finite"], 2)
    for name, old, new, reason in EDITS:
        rejected(name, reason, module["check_tex"], replace_one(raw, old, new), results)
    print(f"PASS: rejected the path error and {len(EDITS)} changes to the manuscript.")


if __name__ == "__main__":
    main()
