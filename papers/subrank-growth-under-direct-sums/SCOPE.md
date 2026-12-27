# Scope of the results

## What the statements quantify over

All vector spaces are finite dimensional over a common field. Each restriction uses one independent linear map per factor. The maps may mix the summands. The tensor order is at least two. Theorem A requires at least three factors.

- **Finite and infinite profiles (all copy counts).** Choose an admissible finite list, order $p \ge 3$, and any compatible rational limiting excess $\rho \ge \max_{n \le L} g_n/n$ before constructing the array. Sections 9–10 provide smaller-dimension finite-prefix constructions; Sections 11–12 prove exact packing realization $Q(Y^{[n]}) = nQ(Y) + P(n)$ at **every** copy count $n \ge 1$ with exact limiting excess $Q_+(Y) - Q(Y) = \rho$. By Corollary 12.4, every infinite nonnegative superadditive integer sequence with $g(1) = 0$ attaining $\sup_n g(n)/n$ at a finite index is realized at all copy counts simultaneously over all fields.
- **Open rate questions.** The packing constructions in Sections 11–12 yield rational limiting rates attained at finite indices. Whether every tensor has this property—or whether irrational limiting rates or rational rates approached strictly from below can occur—remains open here.
- **Variation with the field.** Theorem 9.12 and Corollary 12.6 assume a common finite horizon, a uniform bound, nonnegative integer gains, first term zero, and superadditivity in each field. For order four or higher, every gain threshold must be a Boolean combination of solvability assertions for finite integer polynomial systems, and this condition suffices with exact limiting excess $\gamma_{Y,F} = \max_{n \le L} g_F(n)/n$. When single-copy subrank must be constant across fields, each threshold must itself be a solvability assertion. The general order-three classification with field dependence remains open here.
- **Common summands.** The maximum in Theorem A is over finite tensors of the same order and field. A partner serving a family of comparison tensors uses a bound on their dimensions. Section 6 uses a supremum for limiting averages.
- **Exact restrictions.** The average is taken over repeated direct sums. The results concern neither tensor-power growth nor border or approximate extraction. Circuit descriptions use integer constants. The reductions provide no efficient general procedure for computing subrank.

## Prior work and verification

Section 1 compares the growth problem with results on pairs of tensors (Derksen–Makam–Zuiddam; Chen–Ye). The single-copy binary encoding and its complexity consequence already appear in [Ganz, Theorem 2.1](https://hexagonmath.org/pdf/2612.02495v1#page=10). Sections 13–15 give a separate alternating-bilinear-map argument with a uniform positive per-copy gap under repeated direct sums. The paper credits matrix-completion encoding to Shitov and Derksen, and slice-rank additivity to Gowers. No exhaustive claim of priority is made.

Proposition 16.3 uses a finite enumeration over the two-element field. The program in [checks/small_partner.py](checks/small_partner.py) tests the 29,791 triples of kernel lines. The other ten scripts in the default suite (including [checks/exact.py](checks/exact.py) for Sections 11–12) check examples, bounds, and intermediate identities. They do not exhaust all linear maps on the large tensors described by the calculator. The analytic proofs have not been certified by a proof assistant.

AI tools assisted with exploration, writing, code, and internal reviews of successive drafts. These checks do not constitute external peer review.
