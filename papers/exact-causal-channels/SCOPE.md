# P01 assumptions and limits

## Exact causal simulation

A discrete seed is drawn before the first request. Its law may depend on the channel and horizon, and the same law must serve every input word of that length. Each response uses the seed and the input prefix. The objective is Shannon entropy in bits. An exact law from a fixed number of fair bits, access to future inputs, approximate simulation and a prior shared by all horizons are separate problems.

## What the proofs establish

**Sections 1–3.** The limiting rate equals the largest row entropy for every finite memoryless channel. A feedback test may adapt its next input to earlier outputs. Its path probability is a joint event. A maximizing test for one information threshold may differ from the one for another threshold.

**Sections 4–6.** The numerical interval concerns the total excess only for the two rows $(1/4,3/4)$ and $(1/2,1/2)$. The walk uses channel probabilities. The upper construction counts test leaves uniformly. The stopping rules use different measures. The extension bound controls the error of the finite optimum. Substituting a lower estimate in place of the optimum would be invalid.

**Sections 7–8.** The fixed-table exponential bound depends on the contraction parameters. Universality in Theorem 8.1 concerns a fixed horizon and tables with row supports bounded by $s$. Response functions can vary with the table. For the transition, fix $s\ge 2$ output letters and require a uniform row. The number of input rows may vary with the horizon. Let $v_n$ be the largest row chi-squared divergence from uniformity, with $v_n\to0$.

| Conclusion | Assumptions on the seed |
|---|---|
| Ranked probabilities approach the uniform or geometric list in total variation at the two extreme scales | The seed realizes the table exactly and its entropy exceeds the minimum by $o(1)$ bits. |
| The scaled deficit of a sampled atom has a half-normal limit when $h_n=\sqrt{nv_n}$ tends to zero through positive values | The seed realizes the table exactly and its excess above $n\log_2 s$ divided by the optimal excess tends to one. |

**Section 9.** For $nv_n\to\tau<\infty$, the critical excess in bits is $\mathcal F(\tau)/\ln 2$. The variational formula uses natural units. The Gaussian crossing area is strictly smaller for every positive finite time. The finite evaluation rule can be expensive. The next-order estimate leaves open the existence of a second coefficient and does not supply a uniform joint expansion. Strict increase and a full classification of critical optimal laws remain open.

**Section 10.** The fixed-bias recursion uses integer counts and includes root truncations. The rounded procedure has an explicit extra error. The state counts for small instances give no general bound on practical memory requirements. At two uses, the grid $(1,1/2,1/4)$ gives $11/4$ bits including the baseline. A feasible seven-atom causal list attains $13/4-(3/8)\log_2 3<11/4$ bits. The example proves a strict gap using feasibility alone. Section 6.6 attributes the unrestricted optimum. No high-precision evaluation of the full hierarchy or of $c_{512}$ is claimed.

**Section 11.** Both parties know the initial state before the draw. The seed law may depend on that state. The displayed equation for a common gain and a state potential is a sufficient condition for a common rate. No extension of the critical curve to arbitrary state dynamics is claimed.

## Checks and review

The 16 checks test finite relations and numerical certificates. They do not certify optimality of the chosen prices, establish the general limiting arguments or formally verify the entire paper. See the [review record](REVISION.md).
