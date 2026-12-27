# P03 · Revision history

## Version 2.0 · December 28, 2026

The [92-page manuscript](output/pdf/P03.pdf) expands the [24-page version 1.1](https://github.com/nfz/math/tree/f4eea43247dda1f66d327b62dc6de9e5fc3bc88f/papers/atg-robust-partition-rank). The 29-page [entropy reading copy](output/pdf/P03-entropy.pdf) presents Section 8 with a short introduction and two supporting proofs.

### Results and proof changes

- Sections 2–5 determine ordinary Frobenius errors for weighted diagonals, describe tied minimizers and give a sharp stability exponent in the unit-weight case. Sections 6–7 develop shared-label profiles and contraction examples.
- The proof of Theorem 7.8 now specifies the operation order. Remove the departing vertex from an individual edge whenever allowed. When this is impossible, the active footprints of any pair eligible for merging are disjoint. Thus two copies of one original edge cannot enter a group together. Equation (7.9) counts the full retained weights, including singleton footprints through the contraction. This gives the strict rate gap needed for the projection estimate.
- Under the unique minimum cut hypothesis the eventual error law covers every budget. The projection description and the near-optimal rank guarantee are restricted to budgets up to the minimum-cut dimension of the power. The four-vertex regression in [uniform.py](checks/uniform.py) demonstrates why preserving pairwise minimum cuts alone is insufficient.
- Section 8 gives the entropy threshold, joint Gaussian fluctuations, conditional jump laws and results on products sharing a site. The revision clarifies the atom at zero, the order of limits, near-optimal sequences and endpoint cases. Corollary 18.2 applies ordinary profiles to branch costs.

### Literature

The text identifies the hypergraph splitting theorem of Bérczi and coauthors and explains the extra bookkeeping in the elimination proof. It relates the first-order result in orders two and three to Yan and Gan and the bipartite second-order result to Datta and Leditzky, with the error convention made explicit. The bibliography also covers the k-support norm, modular commutators and a quantum central limit theorem. The [scope notes](SCOPE.md) distinguish the established special cases from the wider claims.

### Review and evidence

AI-assisted internal reviews covered earlier drafts, followed by targeted proof and reference checks during this revision. Review comments on a particular draft do not certify later additions. The examples, source comparisons and figure checks are finite tests. This working paper has no external referee decision, formal verification or claim of priority.

## Version 1.1

The cost was defined by an infimum. The revision proved attainment on fixed finite networks and gave a three-terminal metric where odd label lengths prevent attainment. These results are retained in the present paper.
