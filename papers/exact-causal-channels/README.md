# The asymptotic seed entropy of exact causal channel realizations

**Kevin Cui** · Working paper P01 · Version 3.0 · 27 December 2026 · 44 pages

[Read the paper](output/pdf/Exact-Causal-Channels-v3.pdf) · [LaTeX source](main.tex) · [Scope](SCOPE.md) · [Revision notes](REVISION.md) · [Citation](CITATION.cff)

A caller asks for a fair coin or a biased coin at each step. The simulator has to answer immediately. How much randomness must it draw before it knows the first request?

For any finite memoryless channel $W$, let $C_n(W)$ be the least Shannon entropy of a seed that realizes every length-$n$ input word exactly using only the input prefix seen so far. The seed law can depend on $n$ and $W$. The limiting cost per use is the largest row entropy.

$$
\lim_{n\to\infty} C_n(W)/n=\max_x H(W_x).
$$

For rows $(1/4,3/4)$ and $(1/2,1/2)$ the rate is one bit per use. The **total** excess $C_n(W)-n$ converges monotonically to a constant. Version 3.0 proves

$$
1.079605930131 \le c_* < 1.204220943369 \quad \text{bits}.
$$

The precise value remains open. The proof combines a lower bound under channel probabilities with an upper construction under uniform counting of test leaves.

## Reading guide

| Sections | Question |
|---|---|
| 1–3 | How does a feedback test bound entropy while preserving common prefixes? |
| 4–6 | How do stopping rules, plan weights and integer calculations bound the binary constant? |
| 7–8 | Which seed lists work for every channel table at a fixed horizon? What happens as the rows approach uniformity? |
| 9 | What is the limiting excess when the horizon times the largest row chi-squared divergence approaches a positive constant? |
| 10 | How does the integer count recursion retain causal feasibility at fixed bias? |
| 11 | When do all initial states admit a common rate? |

The transition results use a fixed output alphabet and a uniform row. The half-normal limit needs relative optimality of the excess. [Scope](SCOPE.md) gives the precise distinction from additive near-optimality.

## Verify the package

From the extracted directory, run the following commands. The first uses a SHA-256 utility. The second uses only the Python 3.9+ standard library and works offline.

~~~sh
shasum -a 256 -c SHA256SUMS
python3 -I -B -O checks/run.py
~~~

The runner executes 16 checks and compares the complete output with the [reference transcript](checks/expected.txt). The [two certificate calculations](checks/barriers.py) and the [independent recomputation](checks/final_audit.py) use integers and rational bounds. The [prefix tests](checks/test_prefixes.py) show where separate packings or fixed input sequences lose information. The limiting statements depend on the proofs in the paper.

## Rebuild the PDF

Use Tectonic with an existing TeX cache and a fresh output path outside this directory.

~~~sh
python3 -I -B build.py --offline ../P01-rebuilt.pdf
cmp ../P01-rebuilt.pdf output/pdf/Exact-Causal-Channels-v3.pdf
~~~

The supplied PDF uses Tectonic 0.17.0 and a fixed build date. Omit the offline flag if Tectonic needs to retrieve packages. A different TeX bundle may change the PDF bytes.

## Citation and terms

Kevin Cui, *The asymptotic seed entropy of exact causal channel realizations*, working paper P01, version 3.0, 27 December 2026.

[CC BY 4.0](LICENSE-PAPER) covers the manuscript, PDF and documentation. [Apache 2.0](LICENSE) covers the code and test data. See [NOTICE](NOTICE) and [review disclosures](REVISION.md).
