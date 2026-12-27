# P04 · Version 1.1

Require an integrable random variable in the rank identity and check the condition for the projections used in the proof.

## Reproduction

Build main.tex with Tectonic. Run the two local test suites from this directory with Python 3.12.

    python3 -I -B -O checks/run_all.py

The first program replays the original checks. The second program, checks/boundary.py, exercises the revised assumptions on finite examples. The combined output is in verification.txt. See SCOPE.md for assumptions, data provenance and optional external inputs. The checks do not establish general theorems on their own.

Original TeX SHA-256  942c7a0b3e9b584514cdd1cd92549d5f8ed3a3f628674e839035ebde993eaad3

Revised TeX SHA-256  200098e673d6339ff4f541e342859db5aab82eafb70dd84cb3e147fb940ecb61
