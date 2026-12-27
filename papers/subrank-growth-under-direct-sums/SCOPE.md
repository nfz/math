# Scope of the results

## What the statements quantify over

All vector spaces are finite dimensional over a common field. Each restriction uses one independent linear map per factor. The maps may mix the summands. The tensor order is at least two. Theorem A requires at least three factors.

- **Finite profiles.** Choose the horizon, admissible list, order, target limiting excess and accuracy before constructing the array. The entries of the array work simultaneously over every field. The array itself may depend on the prescribed data. In order two direct sums have zero excess.
- **Limits.** The first prescribed values are exact. The limiting excess lies in a one-sided interval of arbitrarily small width. A formula for the auxiliary cost at every copy count does not establish exact subrank at every copy count. Arbitrary infinite profiles remain outside the result.
- **Variation with the field.** Theorem 9.12 assumes a common finite horizon, a uniform bound, nonnegative integer gains, first term zero and superadditivity in each field. For order four or higher, every gain threshold must be a Boolean combination of solvability assertions for finite integer polynomial systems. This condition suffices. When single-copy subrank must be constant across fields, each threshold must itself be a solvability assertion. The general order-three classification with field dependence remains open here.
- **Common summands.** The maximum in Theorem A is over finite tensors of the same order and field. A partner serving a family of comparison tensors uses a bound on their dimensions. Section 6 uses a supremum for limiting averages.
- **Exact restrictions.** The average is taken over repeated direct sums. The results concern neither tensor-power growth nor border or approximate extraction. Circuit descriptions use integer constants. The reductions provide no efficient general procedure for computing subrank.

## Prior work and verification

Section 1 compares the growth problem with results on pairs of tensors. The single-copy binary encoding and its complexity consequence already appear in [Ganz, Theorem 2.1](https://hexagonmath.org/pdf/2612.02495v1#page=10). Sections 11–13 give a separate argument with a positive per-copy gap under repeated direct sums. The paper credits the matrix-completion identity to Derksen and slice-rank additivity to Gowers. No exhaustive claim of priority is made.

Proposition 14.3 uses a finite enumeration over the two-element field. The program in [checks/small_partner.py](checks/small_partner.py) tests the 29,791 triples of kernel lines. The other scripts check examples, bounds and intermediate identities. They do not compute the global optimum of the large tensors described by the calculator. The analytic proofs have not been certified by a proof assistant.

AI tools assisted with exploration, writing, code and internal reviews of successive drafts. These checks do not constitute external peer review.
