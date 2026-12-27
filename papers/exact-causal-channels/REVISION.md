# Revision notes for version 2

The main rate theorem and the strict numerical interval in Theorem 1.1 are unchanged. This revision resolves two readings of version 1 that admit counterexamples, expands the proofs and changes how the finite calculations are tested.

## Statements and proof obligations

| Location | Change and reason |
| --- | --- |
| Abstract and Sections 1.1–1.3 | The seed distribution may depend on the prescribed horizon. It is shared across all words at that horizon. On all-fair requests, any atom of a universal discrete seed would have mass at most $2^{-n}$ for every $n$. The text also derives the distinct fixed fair-bit cost of $2n$ for the binary example. |
| Sections 2.1–2.2 | The path identity uses a joint event. Under feedback the second input can equal the first output and reveal a seed bit. The residual table copies mass at input nodes and sums child masses at output nodes. The proportions at output nodes can change after a removal. |
| Section 3 | The threshold is nonnegative. The test maximizing the information tail can depend on the threshold. Two rows of entropy four have integrated maximum tail $11/2$, exceeding $4+\log_2 e$. This rules out replacing the integral by the largest mean information of a single test. The conditional centering step is now explicit. |
| Section 4 | Cyclic shifts count starting positions, including repeats. At horizon three and threshold four the best fixed input gives $16/64$, while a feedback test gives $19/64$. |
| Section 5.1 | Earlier removals subtract the same integer number of current units from every test. At the final level every leaf is exhausted. Each removal gets a distinct label even when a plan repeats. Merging equal plans can only reduce entropy. |
| Lemma 5.2 | Level indices are nonnegative integers. With a real level $b=\log_2 3$, horizon one and the deterministic stopping time one, the zero extension would give zero while the payoff is $1/6$. The proof now fixes the independent stream for fair requests before testing the stopping-time condition. |
| Proposition 5.3 and Section 6 | Only bounded stopping times enter the truncation argument. The backward recursion uses independence of the future factors given the current state. Checks on the two tables are separated from the analytic bounds. |
| Section 7 | The state-dependent proof includes the range of the potential and the maximum conditional variance in an explicit finite-horizon bound. A common gain satisfying the displayed equation is still a hypothesis. |

## Attribution

The one-use optimum, path lower bound and exact two-use optimum are credited to [Maniches](https://arxiv.org/pdf/2612.27484v1), Propositions 3 and 12, Theorem 8 and Proposition 9. Section 3 applies the information spectrum bound of [Shkel and Yadav](https://arxiv.org/pdf/2305.05745#page=5), Corollary 1, to the family of test leaf laws. The corresponding profile bound is discussed in [Compton et al.](https://proceedings.mlr.press/v206/compton23a/compton23a.pdf), Theorem 3.4. The construction in Section 2 ensures a common response at every shared input prefix.

## Numerical evidence

At $T=512$ and $B=28$, the walk calculation uses a positive-part binomial sum and rational logarithm bounds. The second route uses adjacent binomial cumulative sums and a different logarithm series. The stopping calculation maximizes fractional remainders. Its counterpart minimizes the number of whole units. The primary verifier also runs both approaches internally. Repeating an approach in the second program gives a consistency check.

| Quantity | Lower endpoint | Upper endpoint |
| --- | ---: | ---: |
| Walk sum | 1.066692858174676415 | 1.066692858174676416 |
| Stopping sum | 1.365614903804021847 | 1.365614903804021848 |
| Tail allowance | 0.000000088798924519 | 0.000000088798924520 |
| Stopping sum plus allowance | 1.365614992602946367 | 1.365614992602946368 |

Section 6 uses twelve-place outward rounding on the separate terms, yielding the slightly looser upper endpoint 1.365614992604. Both calculations give the stated strict interval. The greedy construction has entropy $11/4$ at two uses and exceeds the known optimum.

## Regression tests

Version 1 accepted four deliberate errors. The new checks reject minimizing the stopping value, dropping the first moment, halving the initial five-step removal and swapping the input rows. They also reject a reversed tie choice, a changed horizon, a one-unit perturbation invisible in the decimals and an incorrect rounded endpoint.

A follow-up review identified two edge cases in the secondary code. Replaying a policy now uses the original input labels independently of the leaf index used for removal. For levels at or above the horizon the remainder vanishes. In particular, $T=1$ and $B=3$ give $1/2$ in both recursions. The regression suite also changes sixteen selected parts of the LaTeX source, including the walk cutoff, reward scaling and optimization direction. See the [saved output](checks/expected.txt) for each rejection.

The three focused follow-up reviews used AI agents within the same session. Their scopes were the general proof and finite-state extension, the binary proof and truncation, and the numerical checks. No counterexample to the stated theorems was found. The review does not establish priority, external peer review or a formal proof. The source checks cover named expressions and examples, leaving the interpretation of the proof to the reader.
