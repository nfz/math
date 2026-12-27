# P03 · Version 1.1

Define optimal cost by an infimum, prove attainment on fixed finite networks and give a three-terminal metric where the infimum is unattained for odd label lengths.

## Reproduction

Build main.tex with Tectonic. Run the two local test suites from this directory with Python 3.12.

    python3 -I -B -O checks/run_all.py

The first program replays the original checks. The second program, checks/boundary.py, exercises the revised assumptions on finite examples. The combined output is in verification.txt. See SCOPE.md for assumptions, data provenance and optional external inputs. The checks do not establish general theorems on their own.

Original TeX SHA-256  7fb8c9675ea33a79cb32c49c61b1a4ce6ef76903ec2d707a87c870fe6745cd9c

Revised TeX SHA-256  9f7c573220851486f7fbad3af0f0be7d76430817bfc8735818f0db8b629d3e4c
