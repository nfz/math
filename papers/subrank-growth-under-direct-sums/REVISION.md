# Version 1.0 · December 27, 2026

This working paper develops the direct-sum question beyond the small Coppersmith–Winograd family studied in P52b. The two papers have separate titles, statements and files.

## Changes from the research draft

- The opening page states the finite realization theorem and the separate error bound for the limiting excess. The text distinguishes field-independent order-three profiles from the field-dependent classification in order four and above.
- The tensor order and the spaces used in the small examples are explicit. The proofs distinguish rank computations over rational function fields from restrictions defined over the original field.
- In Corollary 8.3 and Example 8.4 the numerator is $18(3-1)+40=76$. Taking $R>152$ suffices. At $R=153$ the upper bound for the limiting excess is $1/2+76/153=305/306<1$.
- The discussion of prior work identifies the earlier single-copy encoding, the matrix-completion identity and direct-sum results. Section 13 specifies the circuit constants.
- The verification suite includes separate extension-field and four-factor controls. [shift.py](checks/shift.py) checks the current shifted-row construction. [wdelay.py](checks/wdelay.py) preserves an earlier Hermite example and runs only in the extended suite.

See [SCOPE.md](SCOPE.md) for review status and the limits of the computational checks.
