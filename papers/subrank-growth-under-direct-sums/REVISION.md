# Revision notes — P52c

## Version 2.0 · December 27, 2026 (44 pages)

Upgrades the finite-prefix realization of version 1.0 to **exact all-copy-count realization** and **exact rational limiting excess**, while retaining all editorial, mathematical, and verification refinements from version 1.0:

- **New Section 11 (`exact.tex`)**: Removes the growing $nB/R$ error of Lemma 6.1 in orders $p \ge 4$ via one-item-at-a-time recovery (Lemma 11.1) and one-sided cut matching (Lemma 11.2), proving the exact all-copy-count packing formula $Q_F(Y^{[n]}) = n(N - A + s) + P_F(n)$ for every $n \ge 1$ (Theorem 11.3) and sharpening Example 8.4 to exact equality $Q(Y^{[n]}) = 2752n + \lfloor n/2 \rfloor$ and $Q_+(Y) = 2752 + 1/2$ (Example 11.4).
- **New Section 12 (`exactthree.tex` & `rates.tex`)**: Extends exact all-copy-count packing to order three over all fields (Theorem 12.1), characterizes all infinite superadditive sequences attaining $\sup_n g(n)/n$ at a finite index (Corollary 12.4), proves the upgraded Main Theorem (exact rational limiting excess $Q_+(Y)-Q(Y) = \rho$ and order $p \ge 3$ all-count Theorem F), and upgrades Theorem 9.12 to exact limiting excess $\gamma_{Y,F} = \max_{n \le L} g_F(n)/n$ (Corollary 12.6).
- **Retained v1.0 fixes & bibliography**: Keeps the corrected numerator $18(3-1)+40 = 76$ ($R > 152$, upper bound $76/153$) in Corollary 8.3 and Example 8.4, all 8 references (including Chen–Ye, Derksen, Ganz, Gowers, and Shitov), the prior-work attribution for Ganz Theorem 2.1, the explicit rational-function-field rank distinctions, and the verification/AI-assistance disclosure.
- **Expanded verification suite (11 default / 13 extended checks)**: Adds [exact.py](checks/exact.py) (26,976 weight choices, 3,297 higher-order checks, 2,825 binary mixed subspaces, and 216 residue recurrences through 240 copies), upgrades [delay.py](checks/delay.py) with the four-factor $R = 79$ witness, updates [profile.html](profile.html) / [profile.js](checks/profile.js) for exact all-copy-count profiles, and retains both [completion_controls.py](checks/completion_controls.py) and [extension_fields.py](checks/extension_fields.py) from v1.0.

## Version 1.0 · December 27, 2026 (36 pages)

- Established the finite-prefix realization theorem with $\varepsilon$-approximation of the limiting excess, Theorem A ($\max_X\{Q(T\oplus X)-Q(X)\} = \mathrm{sr}(T)$), Theorem B, Theorems C–F, field-dependent classification (Theorem 9.12), alternating-bilinear-map multi-copy separation, and minimal examples.
- Corrected Corollary 8.3 / Example 8.4 to numerator $76$ ($R > 152$) and added the prior-work citations and 10-check verification suite.

See [SCOPE.md](SCOPE.md) for review status and the limits of the computational checks.
