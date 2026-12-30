# What the Lean proofs establish

The numbering is that of the combined English manuscript *Tensor subrank under direct sums*. The shorter manuscript has a different numbering. The archived small Coppersmith–Winograd paper is a separate text.

The umbrella file `Subrank.lean` imports all proof modules. Every name below has the prefix `Subrank.`. Definitions and hypotheses in the source are authoritative. Declaration counts measure the size of this formalization. They are not a coverage percentage.

## The packing theorem in one statement

Start at `Fan.paper_packing` in `Paper.lean`. The inputs are a finite type of items, an order \(d\ge3\), positive integer weights, natural-number profits, and a finite family of multivariate polynomials with integer coefficients for each item. The conclusion chooses all the finite factor indices, **one Boolean table** and **one natural-number baseline** before quantifying over the field. In every field, every slot is concise. For every copy count, the maximum over admissible nonnegative integer multiplicities is attained, and the subrank equals \(nB\) plus this maximum. `Fan.literal_coeff` checks that evaluation recovers the selected Boolean entries. The family includes empty systems and the empty item list. The result also covers zero profits and zero copies.

The arithmetic circuit version below proves a polynomial bound on the size of the output. The separate statement about integer polynomials uses noncomputable finite choices and makes no efficiency claim for converting arbitrary polynomials to expressions.

## Direct sums of small Coppersmith–Winograd tensors

* `one_contraction`, `corner` and `copies_bound` prove the block upper bound for arbitrary linear maps. `U2_block` checks the actual polynomial in three pairs of coordinates. `U2_diagonal` gives the lower bound. `U2_greatest` and `U2_all` give \(Q(U_2^{[n]})=n\) for every field and every natural number \(n\).
* `Detection.avoid` and `Detection.together` prove simultaneous detection when there are enough field elements for the specified blocks. `Detection.threshold` specializes to \(q\) or fewer blocks individually detectable over a field of size \(q\). `Detection.sharp` gives a sharp obstruction on \(q+1\) copies at equality. The example in Section 4.1 is verified by `Detection.cyclic`, `Detection.local_full`, `Detection.mixed_single` and `Detection.binary_obstruction`. The proofs use the actual pulled-back bilinear forms.
* `mixed_greatest` and `smallCW_direct_sum` establish \(Q(\bigoplus_i U_{d_i})=\sum_i\min(3,d_i-1)\) for a finite family, with \(d_i\ge2\) in the paper. The code parametrizes each block by the length of its tail. It also allows a zero tail.
* `support_pair`, `uncovered_not_one`, `uncovered_sharp`, `uncovered_2h` and `mixed_uncovered` prove the uncovered-coordinate bounds for arbitrary maps. In the last theorem \(j\ne1\) and \(j\le 2(3r-m)\) follow from the diagonal identity. The proof uses a family of base-field witnesses, one for each coordinate.
* `Pairs.Tight.half`, `Pairs.Tight.two`, `Pairs.classify`, `Pairs.at_bound` and `Pairs.equality_heads` establish the common partition into pairs and the product-one condition on the three lines. `Pairs.Sharp.localize` and `Pairs.Diagonal.not_one` rule out two-dimensional summands in the equality case. `Pairs.sharp_iff` and `Pairs.Sharp.prescribed` give the numerical criterion and the realization of prescribed spans. See [the ground-field argument](PAIRING.md).
* At full diagonal size, `Completion.completion` characterizes extension of prescribed first columns by inverse-row supports. `Completion.Chart.coords_eq` and `Completion.Chart.unique` identify the coordinate sets and inverse rows. `Completion.triangular` proves injectivity of the triangular test, and `Completion.fill_one` constructs the required tails.
* `Example.W_is_U2` and `Example.W_partner` link the concrete two-coordinate form to the common-summand argument. They distinguish a result about copies from a statement about all possible partners.

## The common-summand theorem

Theorem 1.3 has proofs in the finite coordinate convention described in the README. The target uses finite coordinate spaces in its factors. The source and the arbitrary partner may have general finite-dimensional factor spaces. All dimensions and repetition counts in the inequalities appear explicitly.

| Claim | Main declarations |
|---|---|
| Deleting a bounded number of directions | `Multi.delete`, `Multi.from_joint`, `Multi.upper` |
| Near-diagonal identity, normalization of the coefficients and arbitrary order | `Near.skew_bound`, `Near.matching`, `Multi.Close.full_matching` |
| Repeated coordinates, cancellation and recovery | `Multi.reaches`, `Multi.slot_repair`, `Multi.recover` |
| Error at most \(14(d+1)a/R\) | `Multi.partial_recovery` gives \(Rz\le14(d+1)a\) with integer \(z\) |
| Exact minimum of signed costs for \(R>14(d+1)a\) | `Multi.code_optimal`, `Multi.common_least` |
| One maximizer for all bounded sources and domination of every partner | `Multi.common_max` |
| Activation equals slice rank and one test suffices for additivity | `Multi.slice_activation`, `Multi.slice_upper`, `Multi.one_test`, `Multi.one_test_suffices` |
| Slice rank under direct sums | `Multi.sr_add`, `Multi.many_sr` |
| Minimum number of slices, each a functional times a multilinear form on the remaining slots | `Decomposition.lower`, `Decomposition.cover_to_slices`, `Decomposition.minimum`, `Decomposition.sr_eq` |
| Activation in the slice decomposition convention | `Decomposition.activation`, `Decomposition.upper`, `Decomposition.rate` |
| Direct-sum rates | `Limits.fekete`, `Limits.envelope`, `Multi.q_tends`, `Multi.rate_duality`, `Multi.rate_upper`, `Multi.stable_slice` |

The rate identity uses the supremum of a sequence of explicit repeated-coordinate partners and a separate upper bound for **every** partner. No attainment of the rate supremum by a single finite partner is assumed. The proof of `Multi.rate_duality` compares repeated copies directly rather than relying on an unstated interchange of limits. The order-three development includes a separate explicit constant \(R=56a+1\).

Lemma 2.2 is `Pair.recognize`. Its hypotheses include the rank bounds, the spread condition for all subspaces and the actual trilinear identity. It returns a matching of first and third rows with at most \(9(f+e)\) omissions in the original ambient spaces. `Pair.peel` handles a nonempty residual target in order three for a recoverable whole item. `Pair.choose_aligned` proves the strict averaging step over pending labels and `Pair.compose_quotient` restores earlier quotient costs. Theorem 1.3 starts with an empty residual. The arbitrary-order recovery with nonempty residuals needed for Theorem 9.1 is described below.

## Proposition 2.6

`Six.six_partner` establishes \(Q(W)=1\), \(\mathrm{sr}(W)=2\), \(Q(X)=4\) and \(Q(W\oplus X)=6\) for each field. The coordinate function `entry` in `SixPartner.lean` is independent of the field. `Six.literal`, `Six.bits` and `Six.nine` verify the coefficients of the actual tensor and their count. The paper labels \(a,b,c,a',b',c'\) correspond to \(0,1,2,3,4,5\).

| Step | Declarations |
|---|---|
| Formula and simultaneous permutation of slots and labels | `Six.formula`, `Six.Witness.swapAB`, `Six.Witness.swapBC`, `Six.Witness.swapAC` |
| Four homogeneous conditions and the adjacent hyperplane | `Six.probe`, `Six.hyperplane`, `Six.Witness.controls` |
| Coordinate lifts and the two cases for the tail rows | `Six.lift`, `Six.Witness.omits`, `Six.Witness.zero_excludes` |
| Reusing one diagonal coordinate | `Six.Witness.focus`, `Six.Witness.absent`, `Six.Witness.present` |
| No diagonal of size at least five | `Six.Witness.bound`, `Six.upper` |
| Cancellation by W and the reverse inequalities | `Six.lower`, `slice_upper`, `Six.six_partner` |

The Lean proof handles all possible target sizes at least five directly. It derives the lower bound four from cancellation and the slice inequality. The proof in the paper also gives a four-label restriction by deletion. Neither proof asserts a minimum size over all fields.

## Five-label supplement

The statements here are additional to the manuscript. `SmallPartner.dichotomy` gives \(Q(W)=1\) and \(Q(W\oplus Y)=5\) over every field. The subrank of the same five-label \(Y\) is three over the field with two elements and four if the field has any other element besides zero and one. `SmallPartner.finite_iff` characterizes strict gain for finite fields by cardinality two. `SmallPartner.two_element` specializes to the standard two-element field.

| Step | Declarations |
|---|---|
| Eleven nonzero entries in the fixed array | `SmallPartner.literal`, `SmallPartner.bits`, `SmallPartner.eleven` |
| Constraints on any extraction in the sum | `SmallPartner.total_probe`, `SmallPartner.Joint.entire`, `SmallPartner.Joint.not_entire`, `SmallPartner.Joint.bound` |
| Cancellation and the subrank window | `SmallPartner.total`, `SmallPartner.window` |
| Explicit four-label restriction | `SmallPartner.four_maps`, `SmallPartner.large_lower` |
| Rank-one tests in the binary case | `SmallPartner.Witness.minor`, `SmallPartner.Witness.visible`, `SmallPartner.Witness.test_rows`, `SmallPartner.Witness.asym_row` |
| Excluding an asymmetric image | `SmallPartner.Witness.opposite`, `SmallPartner.Witness.inconsistent`, `SmallPartner.Witness.symmetric` |
| Shared head and pure axes | `SmallPartner.Witness.head_pair`, `SmallPartner.Witness.no_pair` |
| Final obstruction | `SmallPartner.Witness.separate`, `SmallPartner.Witness.forbidden`, `SmallPartner.binary_upper` |

The proof in [FIVE.md](FIVE.md) explains why the binary upper bound needs no search over restriction matrices. The separate lower bound of five on the output size of *any* strict-gain pair with W over the binary field uses computer-checked finite cases in the full bundle. That minimality result is outside these Lean proofs.

## Polynomial systems and conversion

In Section 3, `Gates.independent` proves surjectivity of the linear equation map. `Gates.gates_iff_rank_one` uses Mathlib matrix rank with a nonzero distinguished entry. The gate types are multiplication, addition and fixing a variable to 0 or 1. The gate indices are disjoint from the variable indices. Repeated variable names within a gate are allowed.

`BlockTest.Reduces.common_input` and `BlockTest.orbit` derive the common-input change of variables. `Exterior.wedge` is the simple bivector as a contraction map. `Exterior.exterior_orbit` handles the quotient and both directions of the transport condition. `Exterior.packet_safe` proves the minimum rank bound. `Exterior.recover_matrix` recovers the pivot and rank one using disjoint supports. `Exterior.encoded_iff` and `Exterior.solvable_iff` prove the reduction for the two signed exterior subspaces, including characteristic two.

The intermediate quotient uses the space of all contraction maps. `Binary.all_rectangles` separates the exterior part. `Binary.core_decode`, `Binary.tests_packet`, `Binary.gate_tests` and `Binary.binary_equivalence` prove equivalence for the selected output coordinates. `Binary.fill_all` interpolates the full triangular list with one wedge per row. `Binary.solve_tree` solves the signed-copy equations. `Binary.pin_full` and `Binary.table_full` prove that the selected outputs are fully spanned.

The common binary bases of Lemma 3.3 are verified in `Binary.pin_presented`, `Binary.table_presented`, `Binary.outA` and `Binary.outB`. The row identities `Binary.one_rect`, `Binary.two_rect` and `Binary.three_rect` give a single truth value for each coordinate in every field. `Literal.pattern_iff` transports the restriction equivalence to the shared basis. `Items.express`, `Items.compiled`, `Items.program_iff` and `Items.common_iff` connect actual integer polynomials, expressions, finite lists of gates and common padded lists. Only equivalence of solutions is claimed for the expression translation.

In Section 4 the variables and output maps are defined in `BlockRows.lean` and `BlockSource.lean`. The unused diagonal part of each rectangular product array is zero. `BlockTest.lift_change` and `BlockTest.supplies_of_reduces` leave the shift variables unchanged. `BlockTest.full_shifts` verifies the convolution by locating its first nonzero term. `BlockTest.source_block` applies the general contraction lemma to the evaluated trilinear form. `BlockTest.avoid` proves the swap argument by minimization. `BlockTest.select_extract` constructs the actual extractors for every valid choice of rows. `BlockTest.source_greatest` and `BlockTest.convolution_exact` give \(sn\) for every \(n\).

`BlockTest.Assembly.conversion` proves the two bounds \(4p^3q(n_0-v)\) with arbitrary dense maps and left noise that vanishes on zero top rows. It assumes at least three bottom labels, at least two coordinates per group, a nonempty set of top groups, the indicated line kernels, \(q\ge1\), and a padded source output dimension at most \(2q\). `BlockTest.pad_bound` gives the dimension comparison for the rectangular product padding. `BlockTest.FullReduction.bound` specializes the result to the actual full blocks. `BlockTest.all_copy_test` proves equivalence between the gate system and full-block restriction at every positive copy count. The block restriction problem and its proof are distinct from the scalar subrank identity of Theorem 1.1.

## The three-factor packing formula

`Items.Frames.packing` is a statement about the subrank of the *same actual tensor* on all direct sums of copies. It holds over an arbitrary field and includes zero copies. Item availability is defined by the existence of a restriction between alternating maps. The hypotheses consist of the catalog data (including the shapes of the shifts, line kernels, size bounds and injective private/shared input embeddings), a zero-profit filler of weight one, and arbitrary choices of coordinate bases. There are no assumptions of an initially block-diagonal restriction, successful matching, or an upper bound on the answer.

| Step | Main declarations |
|---|---|
| Joint subrank and row estimates over every field | `Quotient.saving`, `Quotient.restricted_saving`, `Quotient.loss_triangular`, `Quotient.loss_family`, `BlockTest.visible_loss`, `BlockTest.both_estimates` |
| Active part and errors in the original ambient spaces | `BlockTest.ItemView.bounds`, `BlockTest.ItemView.section_maps`, `BlockTest.ItemView.active_bounds`, `BlockTest.ItemView.inactive` |
| From one original identity to a full match | `Pair.Stage.match_pairs`, `Pair.Stage.row_bound`, `Pair.Stage.pair_bound`, `BlockTest.projection_main`, `BlockTest.stage_convert`, `BlockTest.stage_match` |
| Failed conversions and strict repetition threshold | `Packing.rank_input`, `Packing.ranks_control`, `Packing.activation_nat`, `Packing.strict_nat`, `BlockTest.stage_ready` |
| Shared input bookkeeping | `Items.Catalog.inject_inputs`, `Items.Catalog.view_eval`, `Items.Catalog.extra_dim`, `Items.Catalog.enabled_weight`, `Items.Catalog.failed_charge`, `Items.Catalog.profit_bound` |
| Recovered items and the actual pending error | `Items.Catalog.matches`, `Items.Witness.cost`, `Items.Witness.move`, `Items.Frames.append_cert` |
| Upper bound by descent | `Items.Frames.descent`, `Items.Frames.limit`, `Items.Frames.stock_upper` |
| Optimal selection and disjoint supply | `Items.Catalog.plan`, `Items.Catalog.supply`, `Items.Frames.achieve`, `Items.Frames.stock_lower` |
| Reordering copies and final equality | `Items.Frames.reorder`, `Items.Frames.packing` |

The subrank inequality of Lemma 5.1 uses the saving \(\max(\alpha,\beta)/(2\lambda+1)\). Its second inequality is now a row-flattening bound directly over the base field. The images of a common row subspace under all available contractions replace a simultaneous evaluation point. A lower triangular filtration adds the resulting bounds. `BlockTest.generic` separately proves a simultaneous-point version over infinite fields. The packing formula uses the row-flattening version.

`Prune.whole` and `BlockTest.Cut.bounds` keep all but a bounded number of whole blocks after mixed quotients. `Pair.repair` returns to the original spaces to check row coefficients after using this projected conversion. In the lower bound each chosen item is assigned disjoint copies of the source. Unselected partners are dealt with by first-factor deletion. The upper bound makes no such allocation assumption.

## Literal arrays, higher orders and integer counts

`Literal.framed_binary` checks the two row groups, their shifts and all outputs in a common basis. `Literal.compact_mutual` deletes the unused diagonal positions of the rectangular product representation without changing restrictions. `Literal.compact_concise` proves all three flattening tests after deletion. `Literal.Blueprint.items_binary` handles the shared inputs, and `Literal.partner_concise` and `Literal.partner_binary` check the actual diagonal plus perturbation. `Literal.Blueprint.bits`, `Literal.Blueprint.full`, `Literal.Blueprint.equivalent` and `Literal.Blueprint.equality` combine these results. `Literal.uniform_polynomials` is the uniform three-factor result.

`Fan.from_fan` groups all new factors of an arbitrary extraction for the upper bound. For the lower bound, `Items.Catalog.supply` and `Items.Frames.achieve` preserve a per-source-block support property. `Fan.encoded_local` identifies the copy supporting each source output row. `Fan.Local.expand` realizes its linear combination by products on the new slots, with scalar coefficients on just one slot. `Fan.direct_bound` proves the resulting lower bound. `Fan.split_bits` and `Fan.split_full` verify the literal entries and all flattenings. `Fan.packing`, `Fan.all_orders` and `Fan.paper_packing` give the successive conclusions. `Fan.feasible_eq` proves equivalence of lists and integer multiplicity vectors even for coincident types.

The preceding proof uses \(N\) labels in one copy. The next proof uses the smaller split of Section 7.4. Both discard unused source columns, allow rectangular padding in auxiliary maps and keep all sizes independent of the copy count.

## Circuits and the number of entries

`Arithmetic.circuit_packing` takes finite straight-line arithmetic circuits, a list of outputs to set to zero in each circuit, a positive weight and a natural-number profit for each item. Its conclusion chooses the same Boolean table and baseline for every field. It also bounds the **actual sides and the number of entries** of that table.

An operation refers only to inputs or earlier gates. Shared wires need no expansion into a tree. The operations include addition, subtraction, multiplication, negation, bits and appending a binary digit. `Arithmetic.load_integer` checks a chain for a signed integer of magnitude below \(2^m\), using \(m+2\) positions including the sign step. The encoding charges one position per bit appended. `Arithmetic.Circuit.compile_iff` proves equivalence to feasibility of multiplication, addition and bit gates. `Arithmetic.dimensions` gives exactly \(v+2s+2\) variables and \(2s+h+2\) gates for a circuit with \(v\) inputs, \(s\) positions and \(h\) outputs. Constants zero and one are explicit.

The proof of the smaller split in Section 7.4 uses `Items.Catalog.supply_block` and `Items.Frames.achieve_block`. Each source serves one block of one item in the lower witness. For a given source column the changes on the output are confined to one left group, one product group, or one alternating group. The first two have sizes \(\lambda\) and \(\lambda^2\). For the last, `Split.pattern_size` proves the bound \(\lambda^2\) from full span. `Split.outside` and `Split.packet_zero` verify which labels can contribute, even with rectangular padding. `Split.block_rows` and `Split.Supported.expand` place the coefficients in one tail factor and enforce the same label in every tail factor. `Split.packing` holds for **any** count of repetitions at least \(\lambda^2 R\), including \(qakR\). The upper bound groups the tail in an arbitrary diagonal extraction. No assumption on the sparsity of an optimum is used.

For the gate family let \(v_i\) and \(c_i\) count its variables and equations. Use
\[
 u=12\bigl(2+\sum_i(v_i+c_i)\bigr)+7+(\#\text{types}+1)
      +\sum_i w_i+\sum_i g_i .
\]
The disjoint unions in the formalization give this explicit upper bound on the alternating dimension, padded profits, weights and type count. `Split.Fits.source`, `Split.Fits.tags` and `Split.Fits.realize` connect all factor sizes to the polynomial defined in `GroupCost.lean`. `Split.envelope_bound` bounds it by its value at one times \(u^{71}\). `Split.polynomial_size` gives the same side bound for each order \(d\ge3\), and its \(d\)-th power bounds the total number of entries. These are coarse upper bounds. They do not estimate the actual dimensions required by a particular profile.

## Two copies and parallel questions

`Arithmetic.circuit_batch` is the lower direction of Corollary 8.3 at the level of the circuit specification and sizes. Take a finite list of possibly different arithmetic circuits and a Boolean circuit on their feasibility bits. The Boolean circuit may reuse any earlier wire. A single concise Boolean table is produced for all fields in each order \(d\ge3\). Its excess on \(n\) copies is either zero or \(\lfloor n/2\rfloor\), exactly as specified by the Boolean answer on that field. The result includes the strict test and the corresponding rate.

| Step | Declarations |
|---|---|
| Query selectors, constants and the all-zero assignment on unselected systems | `Selectors.test_iff`, `Selectors.query_iff` |
| AND, NOT, bits, activation and sequential evaluation | `Selectors.encode_iff`, `Selectors.decision_iff`, `Selectors.Circuit.unique`, `Selectors.Circuit.answer` |
| A count test in arbitrary characteristic | `Selectors.count_sound`, `Selectors.count_complete`, `Selectors.count_iff` |
| Truth of each threshold and the exact optimum at all copy counts | `Selectors.monotone`, `Selectors.threshold_iff`, `Selectors.system_opt` |
| Variables, equations and total input to the packing construction | `Selectors.variable_bound`, `Selectors.equation_bound`, `Selectors.length_bound` |
| All-field realization and polynomial size | `Selectors.batch_size`, `Selectors.circuit_table`, `Arithmetic.circuit_batch` |
| The converse query construction | `Queries.ask_iff`, `Queries.query_bound`, `Queries.batch_iff`, `Queries.question_count`, `Queries.all_queries` |

The count predicate uses disjoint row supports in a matrix of witnesses. Row sums equal one. Thus every row has a nonzero coordinate, which must be enabled, and two different rows cannot use the same coordinate. Conversely a list of distinct enabled positions gives coordinate rows. This also handles empty sets and threshold zero. No characteristic-dependent integer comparison is made in the field. At weights one and two the scores are \(|I|\) and \(2|I|+C(I)\). The linear term cancels against the actual one-copy subrank. This specializes the more general shift in Section 8.

After compiling the arithmetic circuits, put \(u=2m+\sum_i(v_i+c_i)+2b+5\), with \(m\) queries and \(b\) Boolean gate positions. The padded representation uses at most \(2u\) threshold systems. Each uses at most \(5u^2\) variables and \(8u^3\) constraints. The length supplied to `Split.polynomial_size` is at most \(350u^4\).

In the other direction a table with \(s\) entries needs \(2(s+1)\) nonadaptive threshold queries. For each \(0\le j\le s\), test \(Q(Y)\ge j+1\) and \(Q(Y^{[2]})\ge 2j+1\). The strict inequality holds if and only if a pair is false and true, respectively. `DenseSize.lean` gives the explicit gate bound as a function of the entry count, order, copy count and rank threshold. The proof allows a zero-dimensional factor.

These results concern mathematical correctness and polynomial **output size**. There is no machine model for serialization, bit operations or running time. In particular no unconditional statement about complexity classes is certified by this project.

## The uniform restriction test

Theorem 9.1 has an end-to-end proof for finite coordinate spaces. The factor index is any finite type of size at least two. A chosen factor \(o\) sets \(h=\dim T_o+1\), where \(T_o\) denotes the factor space. The bound \(r_T\) is the total number of entries of the target, including zero entries. Put \(q=r_T+4h+4\), \(a=8h+4\). The explicit implementation chooses \(R=80a\). The general upper bound needs only \(R\ge75a\), and the lower bound holds for every repetition count. The test partner depends on the actual target. Its dimensions and the lift parameters are independent of the source and of the target entries.

| Step | Main declarations |
|---|---|
| Minimum slice error and zero cost | `Multi.sigma_min`, `Multi.exact_iff` |
| Cancellation for a singleton, then for an arbitrary diagonal | `Multi.cancel_sigma`, `Multi.cancel_diagonal`, `Multi.q_add` |
| Lift, upper bound from the cut and lower bound for the sum | `Multi.lift_exact`, `Multi.uniform_lower` |
| Quotients on a subset of blocks, minimum admissible survivor set and span exclusions | `Multi.part_charge`, `Multi.combo_charge`, `Multi.select_strong`, `Multi.span_control` |
| Joint matrix charge and strict slack | `Aux.joint_rank`, `Aux.matrix_charge`, `Multi.TestState.charge`, `Lift.small_slack`, `Cut.discrete_slack` |
| Projection bounds and grouped recognition on both sides of the cut | `Cut.residual_meet`, `Cut.cut_cost_bounds`, `Pair.pure_matching`, `Cut.both_matched` |
| Matching of correct labels and coefficients, with fewer than \(75a\ell\) omissions | `Cut.common_labels`, `Cut.coarse_loss`, `Cut.strict_loss`, `Cut.control`, `Multi.TestState.matching` |
| Recovering a whole copy in the presence of older quotients | `Multi.ExactProducts.original`, `Multi.recover_with_residual`, `Multi.one_step` |
| Descent on pending copies and upper bound | `Multi.by_descent`, `Multi.ready`, `Multi.upper_test` |
| Discharging the source bound and the error budget | `Multi.from_entries`, `Multi.sigma_bound`, `Multi.exact_test` |
| Copy formula and restriction equivalence | `Multi.uniform_test`, `Multi.detects_restriction` |
| Coordinatewise zero–one preservation across any two fields | `Multi.SameBits.outputs` |
| Size, positivity, subrank of the lift and rate criterion | `Multi.test_size_formula`, `Multi.test_positive`, `Multi.lift_single`, `Multi.test_rate`, `Multi.rate_detects` |

`Multi.exact_test` states the equality with \(n\sigma(S,T)\) added on the left, so no truncation of natural-number subtraction can hide a deficit. `Multi.uniform_test` gives the displayed formula even at \(n=0\). Only the detection equivalence requires \(n>0\). The lift alone has subrank \(n\) on \(n\) copies. In the binary result a coefficient shared by two fields means that it is zero in both or one in both. The distinguished diagonal and the encoded perturbation have disjoint support. This proves field independence of the constructed arrays for fixed binary data. Solvability itself can still vary with the field.

## Growth across fields

A field predicate here is a proposition for each field. A positive predicate is equivalent to solvability of one finite family of integer polynomials in finitely many variables. A logical predicate is given by a finite list of such systems and a truth table on subsets of that list. No computability assumption is made about the table. A canvas contains finite index sets and one Boolean array, with no field argument. Its evaluation uses the entries zero and one of the chosen field.

The list includes a dummy value zero at index zero. All entries use natural numbers. The identities use addition, so truncating subtraction cannot create a spurious match. The order is the size of the two distinguished slots together with an arbitrary nonempty finite set of remaining slots. In order \(d\ge3\) that set may be taken to be the integers from zero through \(d-3\).

| Result | Declarations |
|---|---|
| Finite conjunctions and disjunctions, including the empty ones | `Profiles.positive_all`, `Profiles.positive_some` |
| Common Boolean atoms, monotone predicates, bounded increase | `Profiles.common`, `Profiles.positive_up`, `Profiles.boolean_scores`, `Profiles.increase` |
| Restriction equations for any integer array | `Profiles.row_basis`, `Profiles.conditions_eval`, `Profiles.system_iff`, `Profiles.rank_threshold` |
| Necessity, with or without a constant one-copy value | `Profiles.Matches.positive`, `Profiles.Matches.logical`, `Profiles.Matches.normal` |
| Theorem 8.1, both directions | `Profiles.fixed_iff`, `Profiles.general_iff` |
| Concise realizations and the least continuation | `Profiles.fixed_sufficient`, `Profiles.general_sufficient`, `Profiles.Least.minimal`, `Profiles.Least.rate` |
| Prescribed field-dependent rates, given a bounded numerator and a common denominator greater than the prefix length | `Profiles.closed_opt`, `Profiles.extend_normal`, `Profiles.fixed_rates`, `Profiles.general_rates` |
| Corollary 1.2 for one list in every field, including arbitrary compatible nonnegative fractions and an infinite sequence with a maximizing index | `Profiles.prefix_iff`, `Profiles.plain_prefix`, `Profiles.prescribed`, `Profiles.attained` |
| The truth value and the exact floor profile in Corollary 8.3 | `Profiles.impulse_opt`, `Profiles.strict_encoding`, `Profiles.strict_two` |
| Corollary 8.4, ordinary subrank and rate on all binary three-tensors, or just the concise examples additive on copies | `Profiles.compare_all`, `Profiles.compare_all_rates`, `Profiles.compare_rank`, `Profiles.compare_rate` |
| Transfer to integer arrays of any order at least two, and characterization for finite source fields | `Profiles.Transfer.integer`, `Profiles.Transfer.integer_rate`, `Profiles.finite_source` |

For necessity, one unknown is used for each entry of each independent restriction matrix. Equality is checked on all tuples of basis vectors and then extended by multilinearity. No map is required to preserve the summands. The arbitrary-baseline criterion takes a finite disjunction over all possible one-copy subranks, using a uniform factor dimension as a bound.

For sufficiency, finite disjunction uses a family of scalar selectors whose sum is one. At least one is nonzero. The system on that branch must hold. Conversely a solution on one branch allows all other selectors to be zero. This gives the same disjunction as the two-way selector in the paper, in every characteristic. For a logical predicate the construction uses all witnessing subsets, which can be exponential in number. The baseline shift is removed by the identity `Pack.shifted_opt` at every capacity, including those beyond the prefix. The separate circuit-based proof of the two-copy result avoids that disjunction and gives explicit size bounds.

The rate proofs take a supremum of ratios. The equality with a limit follows from `Multi.q_tends`. The prescribed-rate construction first arranges the desired ratio at one finite index. Constants are allowed to be zero. The common-denominator field-dependent version accepts the numerator bound and thresholds as data. For one field-independent fraction, the proof scales its numerator and denominator by the prefix length plus one.

## Infinite lists and a counting bound

`Pack.reduce_length` uses two equal prefix residues to replace a group of items by copies of a maximizing item. `Pack.periodic` gives the explicit identity \(P(n+k)=P(n)+h\) for \(n\ge(k-1)b\), where the chosen item has weight \(k\), gain \(h\), and every weight is at most \(b\). Ties are permitted.

`Profiles.pad_q` and `Profiles.pad_bits` prove invariance under zero padding and preserve a common Boolean table. `Profiles.side_lower` proves the lower bound \(L-1\le M^d\) in Proposition 10.1. `Profiles.rational_obstruction` constructs, over each fixed finite field, one superadditive sequence whose ratios tend to one and disagree at arbitrarily large indices with every tensor of every order at least two. Its terms are strictly below the index for every positive index. This first proof uses noncomputable selection. Theorem 8.5 below uses a second, effective construction with different quantifiers.

## The five-group construction and both sides of Proposition 10.1

For a menu with \(1\le w_i\le k\), \(0\le g_i\le h\), \(h,k\ge1\), `Slim.packing_size` constructs a Boolean array of every order \(d\ge3\). It has full flattenings over every field and realizes the exact optimum over multiplicity vectors for all copy counts. Its largest dimension is at most
\[
 257\,760\,000\,h^2 k\Bigl(1+\sum_i w_i\Bigr).
\]
The one in parentheses pays for the weight-one filler. This bound concerns the dimensions of the actual coordinates of the array, including the higher factors. No dense array of this size is materialized by the checker.

| Step | Declarations |
|---|---|
| Product codes, the shifted differences and the off-diagonal convolution | `Compact.initial`, `Compact.propagation`, `Compact.ProductCode.diff_ker`, `Compact.ProductCode.estimate`, `Compact.code_bound` |
| Opposite flags for mixed subspaces, deficit in the image and rank on the third factor | `Compact.plain_bound`, `Compact.column_all`, `Compact.column_rank` |
| Actual shifts and value of every power of the source block | `Compact.slide_injective`, `Compact.block_exact` |
| Joint quotient, restricted row rank and spread on two halves | `Compact.View.saving`, `Compact.View.joint`, `Compact.two_halves`, `Compact.spread`, `Compact.View.active`, `Compact.View.inactive` |
| Matching with a third-factor rank bound and correction of the row coefficients | `Pair.Stage.column_bound`, `Pair.Stage.by_last`, `Pair.Stage.compact_match`, `Compact.recognize_all` |
| All items in a single quotient, including zero sites and partially active items | `Slim.Catalog.view_eval`, `Slim.Catalog.profit_bound`, `Slim.Catalog.matches` |
| Descent, matching lower witness and all powers of the three-factor stock | `Slim.Frames.descent`, `Slim.Frames.stock_upper`, `Slim.Frames.achieve`, `Slim.Frames.packing` |
| One literal support and all flattenings | `Slim.block_value`, `Slim.source_full`, `Slim.Plan.bits`, `Slim.Plan.full` |
| Exactly \(R\) labels for every source column in higher orders | `Slim.Plan.last_row`, `Slim.Plan.routed`, `Slim.Routed.expand`, `Slim.Plan.packing` |
| Actual modes, literal Boolean table and both growth bounds | `Slim.Plan.label_count`, `Slim.Plan.side₃`, `Slim.Plan.side`, `Slim.Plan.realize`, `Slim.floor_size`, `Slim.prefix_size`, `Slim.side_window` |

In the block declarations, `n` denotes width minus one. The catalog sets the width to \(4h\), row dimension to \(p=20h\), and column dimension to \(q=160h-36\). Each nonzero active or inactive block may use its own test vector. The proof controls the span of paired columns before moving the inactive term into the error. This order gives the estimate on the pair span directly from the first comparison. For \(\ell\) unprocessed items let \(z=pk\ell\). A violation forces \(z>0\), and at most \(34\,000z\) unmatched labels remain. The choice \(R=36\,000pk\) gives strict inequality with \(R\ell\). The proof can therefore recover a whole item without assuming that an arbitrary restriction preserves the blocks. Only the explicit lower witness uses the single-block assignment for every output.

For the least continuation of a superadditive prefix, `Slim.frontier_opt` shows that one profit per weight is sufficient at every capacity. Including zero-profit types makes no difference. For length \(L\ge1\) and height bound \(H\ge1\), `Slim.prefix_size` gives a common one-copy value and a bound \(515\,520\,000H^2 L^3\) on each factor. `Slim.side_window` applies this with \(H=L\) and uses `Profiles.side_lower` to prove \(L-1\le m^d\) and \(m\le515\,520\,000 L^5\) for the least universal side \(m\). The constants are upper bounds, with no optimality claim.

## One sequence for all finite fields

`Avoid.properties` and `Avoid.prefixes` concern the same sequence. It is superadditive, vanishes at zero and one, takes one of the values \(j-1,j-2\) at every \(j\ge2\), and has limiting ratio one. Every finite prefix has a concise realization in each order \(d\ge3\), with a single table and a common baseline over all fields. The array may change with the prefix. Its side is at most \(515\,520\,000L^5\) for length \(L\).

`Avoid.compression_bound` and `Avoid.half_bound` give the finite estimates of Theorem 8.5. The sequence is fixed before any field is chosen. For every finite field with \(q\) elements and each order \(d\ge2\), there is an index \(N_0\) that depends only on those choices. For all \(N\ge N_0\), every tensor of that order of side at most \(M\) satisfies
\[
 2^N < A_N q^{M^d}\sum_{j=0}^{e}\binom Nj,
 \qquad A_N=4(N+1)^4(N+2).
\]
Here \(e\) counts the disagreements at indices **two through \(N+1\)** with the excess computed using the actual one-copy subrank. Tensor coefficients range over the entire finite field. The tensor and \(M\) may vary with \(N\). The main statement indexes the \(d\) factors from zero to \(d-1\). Their coordinate types are independent. `Avoid.on_cube` handles arbitrary names for the factors by padding and permuting them, with all copy values unchanged.

* For \(q\le 2^s\), exact agreement implies \(N<\lceil\log_2 A_N\rceil+sM^d\).
* For \(16sM^d\le N\), after the same threshold one has \(N<4e\). `Avoid.often` specializes this to every fixed tensor over the given finite field.
* With \(L=\lceil\log_2(A_N q^{M^d})\rceil\), `Avoid.half_bound` proves \(\max(N-2e,0)^2\le4NL\). This is the one-sided bound (8.5). `Avoid.binary_half` gives the explicit starting point for the two-element field. The square is taken after truncation, since errors above one half are allowed.
* `Avoid.half_limit` and `Avoid.moving_half` express lower density at least one half by the eventual inequality \(cN\le 2ce+N\) for every positive integer \(c\). The moving-side hypothesis is that \(bM(N)^d\le N\) eventually for each integer \(b\). The quantifiers on both sides of this implication allow the tensor to vary with \(N\).

| Step | Declarations |
|---|---|
| Finite operations, transport under a labeling and independent matrix search | `Search.sum_ok`, `Search.prod_ok`, `Search.correct`, `Search.exact_rank` |
| Detecting the high choice \(j-1\) with two threshold tests after computing the baseline | `Search.miss_iff` |
| Conditional weights, a summable bound and deterministic finite lookahead | `Avoid.average`, `Avoid.grow`, `Avoid.invariant`, `Avoid.avoids` |
| The list of finite descriptions, and the comparison between bit corrections and tensor errors | `Avoid.listed`, `Avoid.mask_exists`, `Avoid.enough` |
| Padding, transfer and the lower bound for the number of correction masks | `Avoid.transfer`, `Avoid.robust` |
| Exact Hamming ball volume and density bound | `Avoid.volume_formula`, `Avoid.volume_weight`, `Avoid.overhead_small`, `Avoid.quarter`, `Avoid.density` |
| Variable rational weight and square estimate | `Avoid.tilted_volume`, `Avoid.price`, `Avoid.tilt_step`, `Avoid.tilt_power`, `Avoid.positive_gap`, `Avoid.square_gap` |
| Limiting lower density | `Avoid.fractional_gap`, `Avoid.bits_small`, `Avoid.half_limit`, `Avoid.moving_half` |

The program `g` in `PrefixCodes.lean` depends only on natural numbers, finite tables, bits and rational arithmetic. At step \(k\) it compares conditional weights using lengths below \(4^{k+1}\). A length \(N\) allows three header integers in \([0,N]\), and a body index below \(\lfloor 2^N/A_N\rfloor\). The first integer identifies an operation table and a tensor order. The other two identify the side and the correction budget. Odd indices in the first position enumerate all finite operation tables and orders. Even indices reserve a small index \(2(d-2)\) for the field with two elements. `Avoid.binary_density` applies for \(N\ge\max(1024,2(d-2))\), and `Avoid.binary_exact` needs only \(N\ge2(d-2)\). `Avoid.single_sequence` applies the exact bound to the literal cross-field prefix construction. Valid operation tables cover all finite fields. Non-field tables merely contribute more predictions. For valid data the body enumerates the tensor coefficients and mask together. A bijection between the field elements and a finite index set transports the operation tables and the tensor coefficients. The explicit two-element-field bounds use `ZMod 2`.

This construction is effective but extremely expensive. The horizon and the sizes of the finite searches make it unsuitable for numerical extrapolation. Whether a single tensor can have a limiting excess ratio strictly above every finite ratio remains open in this manuscript. No assertion is made about approximation over a general infinite field.

## Boundaries of the remaining arguments

| Manuscript | Established components | Remaining interfaces |
|---|---|---|
| Theorem 1.1 | Existence, conciseness in every field, one Boolean array per order, shared across all fields, and the exact formula for integer-polynomial inputs | Running time on encoded inputs |
| Corollary 8.3 | Circuit encoding, exact excess, explicit threshold queries and polynomial output bounds in both directions | Running time of the reductions, machine classes and their equivalences |
| Theorem 8.5 | Effective enumeration of finite fields and arrays, mask volume and density bounds | Approximation over general infinite fields is outside the theorem |

The main statements above supply the hypotheses of their supporting inequalities. A numerical estimate taken on its own proves only an implication. The unproved interfaces in the table specify which additional claims in the manuscript go beyond the available formal statements.

This companion neither certifies novelty nor constitutes external peer review.
