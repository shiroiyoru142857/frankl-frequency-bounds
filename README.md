# Prescribed pair frequencies in union-closed families

This research repository studies when two specified coordinates of a finite union-closed family satisfy `f(a) + f(j) ≥ |F| + 1`. It includes an AI-assisted working manuscript, exact finite checks, and the earlier research notes from which the question arose. The new arguments await independent mathematical review.

## Main manuscript

The paper gives a rank condition under which adjoining a marked member embeds the double-avoiding ideal into the double-containing cell. It characterizes equality by two conditions on generators. When the marked member is a two-element set with a unique proper submember, upper sets parametrize all equality families. In the rank-three example with parameter `b`, the labeled count is `3^b + 2^(b+1) + 2`. [Read the paper](papers/prescribed_pair_frequencies.pdf) · [Editable LaTeX](papers/prescribed_pair_frequencies.tex)

Section 6 allows one additional chain step at any exterior rank. If a trace fiber is multiple, a coordinate varying within it belongs to the top of every multiple fiber. A containment condition then lets that coordinate replace one of the original marks to recover a strict majority. The section also gives the optimal bound for retaining the original pair with any number of extra steps. At height six its frequency margin can already be arbitrarily negative. The case of two maximum-frequency marks illustrates the remaining obstruction.

Section 7 uses double-containing rows that omit part of the marked set to distinguish double avoiders at the same exterior trace. Theorem 7.1 gives a strict majority if every collision has a local witness. For the two most frequent coordinates, whose frequencies may differ, Theorem 7.3 bounds how many omitted labels must occur together. Corollary 7.4 gives a test using only mixed-cell sizes, trace counts and frequency deficits.

Theorem 7.5 applies at arbitrary height to any member containing the two marks in a separating family. Choose `v` hidden labels. Let `η` be the number of rows on the smaller mixed side left unmatched when each matched union must contain all chosen labels. Count repeated omissions in the double-avoiding cell, allowing one omission per chosen label at each nonempty exterior trace and none at the empty trace. If each double-containing row misses at most one chosen label, the absence of a strict majority forces `η + repeated omissions ≥ v²`. The full inequality also treats larger simultaneous omissions. The paper gives equality examples of unbounded height with fixed exterior rank two. Finding a choice of labels and marked set that forces a contradiction in every hypothetical counterexample remains open.

Section 8 studies how to choose the marked member and hidden coordinates in Theorem 7.5. At fixed hidden coordinates only inclusion-minimal marked members need testing. For two hidden labels and tied marks, four cell counts and the count missing both on one side determine the matching deficiency exactly. When four coordinates are critical, failure of every critical two-label choice forces either all nonempty critical traces or all except one singleton. Theorem 8.4 classifies the corresponding obstruction for any number of critical coordinates when their minimum generator cover is at least their number minus one. In the second trace structure one can balance every critical frequency exactly at one half with integer trace multiplicities.

A 15-member example needs two hidden labels to pass the square test. All four singleton choices fail and the displayed two-label choice has cost two. In the other direction, the family of all subsets of size at least four gives a limitation. For ground size at least eight the mixed matching graph for every eligible choice admits a perfect matching, but repeated omissions rule out the strict square test for every choice of marks, marked member and hidden labels. These families have a strict majority. The first four minimum costs are 1, 6, 22 and 64.

Section 9 shows that the 18-row balanced table has a union-closed realization and computes the least possible maximum external frequency as 17. In the large generator-cover branch with at least four critical coordinates, Theorem 9.3 requires at least four noncritical coordinates. The full critical fiber contains the universe and one distinct maximal avoiding row per external coordinate. With at most two additional rows, Theorem 9.4 supplies two external labels meeting the single-omission condition. At three additional rows it characterizes the obstruction. Obtaining the matching and repeated-omission bound for the supplied labels remains open.

Section 10 gives a lower bound on the cost independent of the marked member. When the family has even size, the marks are equally frequent, one mark forces an occurrence of at least one of the two selected labels, and both selected labels have below-half frequency, Theorem 10.2 characterizes every successful cost-three choice. The only possible marked member is the intersection of all rows containing the four labels. Success requires matching deficiency three and zero repeated omissions. A 16-member example attains this bound. For the minimal-counterexample argument the full inequality of Theorem 7.5 also permits a cost of six at a five-element marked member. Corollary 10.4 excludes the case where a selected maximal external label occurs only in the full critical fiber when the surplus is at most two. The remaining branch still lacks a uniform bound on the cost.

Section 11 gives two restrictions in the surplus-at-most-two branch. If covering the critical coordinates requires at least five generators, Theorem 11.2 gives cost at least seven for every selected pair and candidate, independently of candidate size. The proof counts distinct unions inside a maximal avoiding row. For each maximal external coordinate, Theorem 11.3 gives at least one more nonfull paired lower endpoint than full paired lower endpoints. At equality, all critical labels missed by the nonfull endpoints belong to one generator. Corollary 11.4 uses this to choose second marks with zero initial projection loss. Proposition 11.5 gives a sufficient count across several actual five-element candidates, including cases above the endpoint minimum. Whether every hypothetical smallest counterexample in this branch can be excluded remains open. [Section 11 in the paper](papers/prescribed_pair_frequencies.pdf#page=19)

Section 12 shows that when four critical coordinates require four generators, every five-element candidate costs at least nine. Under the hypotheses of Corollary 11.6 at most two candidates survive and each costs at least ten. The proof counts rows through all four selected labels that omit the fifth coordinate, and uses the frequencies of both exterior labels to restrict the supporting triples. Existence of a compatible pair of generators in every hypothetical smallest counterexample in this branch remains open. Independently, counting all exterior incidences shows that at least six exterior coordinates are necessary in the large-cover branch, or seven when the cover number equals the number of critical coordinates. With six exterior coordinates and a triangle of critical pair traces the cover number is at most seven. [Section 12 in the paper](papers/prescribed_pair_frequencies.pdf#page=23)

Section 13 excludes the entire six-exterior triangle at arbitrary height by counting unions of exterior pairs within each critical trace. In the surviving star, all but at most three noncentral critical labels must appear with the center on a generator using at most two exteriors. In the four-critical case under the hypotheses of Corollary 11.6, every pair of opposite suppliers needs four additional exteriors outside the selected pair. If all generators have size at most four, the zero-candidate case requires between 13 and 15 + r ground coordinates. With two suppliers on one side, zero surplus is impossible, surplus one forces 13 coordinates, and surplus two allows only 13 or 14. At zero surplus the traces on exterior coordinates forcing a given critical mark form a single chain.

Run the finite checks with Python 3.10 or later. They use only the standard library.

```sh
python checks/check_pair.py
python checks/check_slack.py
python checks/check_omissions.py
python checks/check_selection.py
python checks/check_external.py
python checks/check_transfer_cost.py
python checks/check_cover_endpoints.py
python checks/check_missing_images.py
python checks/check_six_exteriors.py
```

The first check enumerates 19, 45, 115 and 309 upper sets at `b = 2, 3, 4, 5`. It also tests a Fano-plane exterior, equality examples with hidden coordinates, and two examples where the strict frequency margin fails. The second check tests 80 sharp examples and 144 further sampled families, including 766 checks of the coordinate switch. The general statements are proved in the manuscript.

The third check exhausts the 2,039 separating union-closed families of nonempty sets with full union on four labeled coordinates. Testing all eligible top pairs, marked members and nonempty hidden subsets in these families, plus four Boolean extensions of the table in Section 7, gives 15,424 checks of the unrestricted inequality. In 1,293 of those checks the repeated-omission correction is positive. A separate enumeration of 26,984 families with prescribed trace sections and a comparison with brute-force matching on 1,100 abstract instances check the local and matching arguments.

The fourth check tests 6,984 admissible choices across all 2,039 separating full-ground families on four coordinates, compares the two-label formula with 1,224 abstract mixed tables, and checks the classification on 4,063 abstract generator-trace systems on four to six coordinates. Its multiplicity test constructs balanced examples without making any assertion about their realization.

The fifth check verifies the 18-row realization directly. It tests the hitting-pair equivalence and the empty-trace omission bound on all 2,271 union-closed families of nonempty sets with full union on four coordinates, and tests the surplus classification on 28,553 abstract support tables and the single-external-row argument on 747 intersecting generator graphs.

The sixth check tests the member-independent inequality 17,602 times, checks the one-auxiliary-coordinate projection identity 14,352 times, and independently computes 720 matchings in the complete-graph examples. The latter examples have zero full-fiber surplus and fail the large generator-cover assumption.

The seventh check tests the counting steps on all 2,271 nonempty full-ground union-closed families of nonempty sets on four labeled coordinates. It checks 30,096 endpoint inequalities and 40,248 bounds for lifting a projected pair, including 7,512 projected pairs without a direct lift. It compares the aggregate bound with independently computed costs on 15 additional families. Separate examples attain the two generator-cover counts and illustrate the failure of five-element member existence when the frequency ordering is dropped.

The eighth check verifies 9,867 missing-image inequalities, including 1,064 strict improvements over the absolute-difference bound. It checks 45 models for the avoiding rows in the two-extra-coordinate case, 87 two-support models, and all 2,926 labeled exterior-pair tables of maximum degree two on five or six vertices. Five explicit families attain the exponential count of rows through the four selected labels that omit the fifth coordinate.

The ninth check enumerates all 32,768 labeled simple graphs on six vertices and verifies the sharp deficit bound and its equality case. It checks 72 union-closed examples of the critical-trace count, including 5,628 distinct large rows counted across the examples. It also checks the small exterior footprints and exhausts the small separating presentations used to bound the ground in the zero-candidate case.

## Height five and attribution

Height counts members of a strict inclusion chain. For a family without the empty set, the height-at-most-five theorem asserts the existence of a coordinate in strictly more than half the members. Shunpei Shimizu publicly states this complete bounded-height result and supplies a Lean development. We inspected the formal theorem statement, the height definition, and the author's recorded source hashes and axiom output. We did not independently rebuild that development. This repository claims no priority for the height-five theorem. [Shimizu, version 0.4.1](https://doi.org/10.5281/zenodo.23244603) · [Tian, height four and height-five reductions](https://arxiv.org/html/2608.25147v1)

## Research archive

- [Upper-layer averaging and generator covers, revision 27](archive/upper_layers_research_bundle.zip). Contains the 211-page working manuscript, editable source, Chinese reading guide, verification scripts and recorded outputs. Its open branches refer to the generator-cover proof developed in that manuscript.
- [Projection barriers at general height](archive/q3_research_bundle.zip). Contains earlier exploratory results, small-ground operator checks and examples. For the present status of height five, use the dated sources above.

## 研究范围

高度五的完整结果归于清水公开的证明。这里研究两个指定坐标的频率和、等号族，以及投影为何会在更高的情形失效。定理 7.5 给出了任意高度的遗漏计数不等式。目前仍缺少一个选择标记成员和坐标的论证，使该不等式在每个假想最小反例中都导出矛盾。
