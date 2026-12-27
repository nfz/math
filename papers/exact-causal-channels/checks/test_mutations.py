"""Check that specific corruptions fail for the right mathematical reason.

Run with python3 -I -B -O checks/test_mutations.py. Each run uses a fresh
namespace. No source or result files are modified.
"""

from contextlib import redirect_stdout
from io import StringIO
from pathlib import Path


# (name, original fragment, single replacement, required failure)
MUTATIONS = (
    ("stop", "max(s, u + v)", "min(s, u + v)",
     "Incompatible lower and upper bounds"),
    ("moment", "j * weight", "0 * weight",
     "Incompatible lower and upper bounds"),
    ("greedy", "weight, leaves = best((), ())",
     "weight, leaves = best((), ())\n        if n == 5 and not seeds: weight //= 2",
     "Incorrect maximum plan mass"),
    ("swapped-inputs", "row[i][j]", "row[1-i][j]",
     "Incorrect labeled channel"),
    ("tie", "max(options, key=lambda item: item[0])",
     "max(reversed(options), key=lambda item: item[0])",
     "Incorrect output or tie choice"),
    ("parameters", "T, B = 512, 28", "T, B = 511, 28",
     "Incorrect truncation parameters"),
    # This perturbation is too small to change any of the printed digits.
    ("packing-unit", "total += row[0]", "total += row[0] + 1",
     "Packing cross-check failed"),
    ("rounded-tail", '"0.000000088799"', '"0.000000088798"',
     "Incorrect tail enclosure"),
)


def run(source, name):
    scope = {"__name__": "audit_mutant"}
    exec(compile(source, f"<verify.py: {name}>", "exec"), scope)
    with redirect_stdout(StringIO()):
        scope["main"]()


def main():
    source = Path(__file__).with_name("verify.py").read_text(encoding="utf-8")
    run(source, "baseline")
    print("Baseline passed")
    for name, old, new, reason in MUTATIONS:
        if source.count(old) != 1:
            raise RuntimeError(f"{name}: expected exactly one mutation site")
        try:
            run(source.replace(old, new), name)
        except ArithmeticError as error:
            if str(error) != reason:
                raise RuntimeError(f"{name}: unexpected rejection: {error}") from error
            print(f"{name} rejected: {error}")
        else:
            raise RuntimeError(f"{name}: accepted corrupted calculation")
    print(f"PASS: all {len(MUTATIONS)} mutations rejected for the expected reasons.")


if __name__ == "__main__":
    main()
