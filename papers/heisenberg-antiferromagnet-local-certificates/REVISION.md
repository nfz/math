# P28 · Version 1.1

Distinguish the edge partition at side six from an injective embedding of a 25-site operator. Count centers, bonds and distinct sites separately.

## Reproduction

Build main.tex with Tectonic. Run the two local test suites from this directory with Python 3.12.

    python3 -I -B -O checks/run_all.py

The first program replays the original checks. The second program, checks/boundary.py, exercises the revised assumptions on finite examples. The combined output is in verification.txt. See SCOPE.md for assumptions, data provenance and optional external inputs. The checks do not establish general theorems on their own.

Original TeX SHA-256  719beb2a3e6092e7829570f2361c969b7c539086ab530c8b9c00f77d99c4f950

Revised TeX SHA-256  3828b9df9130c614941377ec413381add3808eb6e6a95ed03b4e9b1c5347f3b3
