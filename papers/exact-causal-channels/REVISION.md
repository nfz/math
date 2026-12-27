# P01 revision record

## Version 3.0 · 27 December 2026

This 44-page revision expands [the 10-page version 2.0](https://github.com/nfz/math/tree/ff36f3710a76ec31ddbfdb94041272be21783b31/papers/exact-causal-channels). The general rate theorem is retained. The following changes concern the bounds, extensions and exposition.

### The binary constant

For the channel with rows $(1/4,3/4)$ and $(1/2,1/2)$, version 2.0 gave $1.0666928<c_*<1.3656151$ bits. Version 3.0 gives $1.079605930131\le c_*<1.204220943369$ bits. The sequence of intermediate bounds appears in Section 6 alongside the certificates.

The walk contributes 1,066,692,858,174 units of $10^{-12}$ bits after rounding down. The nested stopping calculation in [barriers.py](checks/barriers.py) certifies a further 12,913,071,957 units. The separate logarithm enclosures and suffix counts in [final_audit.py](checks/final_audit.py) certify 12,913,071,969 units. The displayed lower bound uses the smaller credit. Both upper calculations enclose the same estimate between 1.204220943368 and 1.204220943369 bits.

### Extensions

- Section 7 treats several nonuniform rows. Section 8 characterizes universal seed lists at a fixed horizon and describes the transition near uniform rows.
- Section 9 gives a variational formula, a finite evaluation rule and strict separation from the Gaussian crossing area at positive finite times.
- Section 10 uses integer feasibility up to the root and bounds the loss from rounding cumulative counts. The two-use example distinguishes the finite grid minimum from the unrestricted cost.
- Section 11 states a sufficient condition for a common finite-state rate.

### Corrections and attribution

The reconstruction step in Section 2 specializes [Celli et al., Algorithm 2 and Theorem 4](https://papers.nips.cc/paper/2019/file/525b8410cc8612283c9ecaf9a319f8ed-Paper.pdf#page=7). The input test associated with a removal controls the entropy tail. Section 8 relates its geometric prior to the static result in [Compton, Theorems 2 and 4](https://arxiv.org/pdf/2203.05108v1#page=5). The feedback-test grid grew out of an earlier internal research note. Its construction and proof are included in the paper.

The abstract now distinguishes additive near-optimality from relative optimality of the excess and fixes the output alphabet for the transition. Section 9 makes grid sizes integral and evaluates a computable target time by rounding a rational approximation. Section 10 specifies the size ordering. Section 11 states when the initial state is known.

[Two additional finite examples](checks/test_prefixes.py) use exhaustive integer arithmetic. In the first, a partial list fits each input word separately but has no common first response for the two continuations of input zero. In the second, a feedback test crosses a specified threshold on 9 of 27 equally counted leaves, compared with at most 8 for a fixed word.

### Review scope

AI tools assisted with research, drafting, code and internal checking. The previous draft received six independent-context AI reports, covering five proof assignments and one literature comparison. They used the same underlying model and could share blind spots. This version incorporates revisions made after those reports. The finite tests check selected formulas, examples, mutations and certificates. External peer review, a formal verification of the entire paper and exhaustive priority searches remain outstanding.

[Version 2 revision notes](https://github.com/nfz/math/blob/ff36f3710a76ec31ddbfdb94041272be21783b31/papers/exact-causal-channels/REVISION.md) document the original model clarifications and finite checks.
