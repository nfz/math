"""One-round recovery of the entire binary four-vector with K_0 = span(w)."""

from collections import defaultdict
from itertools import product


def check(actual, expected, case):
    if actual != expected:
        raise ValueError(f"{case} gave {actual!r}, expected {expected!r}")


def fibers(inputs, cache):
    groups = defaultdict(set)
    for source in inputs:
        groups[cache(*source)].add(source)
    return set(map(frozenset, groups.values()))


def readable_forms(groups):
    # A linear observation is readable iff it is constant in each cache fiber.
    def values(coefficients, group):
        return {sum(a * b for a, b in zip(coefficients, v)) % 2 for v in group}

    return {c for c in product(range(2), repeat=4)
            if all(len(values(c, group)) == 1 for group in groups)}


def main():
    inputs = list(product(range(2), repeat=4))
    exact = fibers(inputs, lambda w, x, y, z: w)
    recoded = fibers(inputs, lambda w, x, y, z: 1 - w)
    extra = fibers(inputs, lambda w, x, y, z: (w, x ^ (y & z)))
    check(recoded, exact, "invertible recoding")
    check(sorted(map(len, exact)), [8, 8], "answers per w")
    check(sorted(map(len, extra)), [4] * 4, "answers per enlarged state")
    for group in exact:
        check(sum(part <= group for part in extra), 2, "split within a w fiber")
    for groups in (exact, recoded, extra):
        check(readable_forms(groups), {(0, 0, 0, 0), (1, 0, 0, 0)},
              "readable linear forms")

    # With the exact state, eight answers exceed a two-bit alphabet.
    check(max(map(len, exact)) > 2**2, True, "two-bit obstruction")
    for w, x, y, z in inputs:
        source = (w, x, y, z)
        message = (x, y, z)
        check((w, *message), source, "three-bit recovery")
        state = (w, x ^ (y & z))
        a, b = (y, z)  # Two transmitted bits with the enlarged state.
        check((state[0], state[1] ^ (a & b), a, b), source, "two-bit recovery")
    # The bit flip above preserves fibers but is affine. The linear schedule
    # in the theorem requires an invertible linear basis change.
    for scale in range(1, 5):
        check(all((scale*x*pow(scale, -1, 5)) % 5 == x for x in range(5)),
              True, "invertible scalar change over F5")
    cube = [pow(x, 3, 5) for x in range(5)]
    check(len(set(cube)), 5, "cube is a permutation of F5")
    check(any(all(c*cube[x] % 5 == x for x in range(5)) for c in range(5)),
          False, "no linear decoder of the cubic permutation")
    print("X01 OK | exact 3 bits vs enlarged 2 bits, F5 linear and cubic controls")


if __name__ == "__main__":
    main()
