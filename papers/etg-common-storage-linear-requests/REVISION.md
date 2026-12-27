# X01 · Version 1.1

Require the entire initial state of the single-path theorem to be the specified observation, up to an invertible linear change of basis. Retain the unrestricted general cache model.

## Reproduction

Build main.tex with Tectonic. Run the two local test suites from this directory with Python 3.12.

    python3 -I -B -O checks/run_all.py

The first program replays the original checks. The second program, checks/boundary.py, exercises the revised assumptions on finite examples. The combined output is in verification.txt. See SCOPE.md for assumptions, data provenance and optional external inputs. The checks do not establish general theorems on their own.

Original TeX SHA-256  303a619cfdab6003e15c897e53c959bf41dc9e5db114c828d03d857947e77dbf

Revised TeX SHA-256  9ba070eea3f65662eec06dd06b33cfbc37d6b96ecc1ef0938643ceddba9a09e5
