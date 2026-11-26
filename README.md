# Prescribed pair frequencies in union-closed families

This research repository studies when two specified coordinates of a finite union-closed family satisfy `f(a) + f(j) ≥ |F| + 1`. It includes an AI-assisted working manuscript, exact finite checks, and the earlier research notes from which the question arose. The new arguments await independent mathematical review.

## Main manuscript

The paper gives a rank condition under which adjoining a marked member embeds the double-avoiding ideal into the double-containing cell. It characterizes equality by two conditions on generators. When the marked member is a two-element set with a unique proper submember, upper sets parametrize all equality families. In the rank-three example with parameter `b`, the labeled count is `3^b + 2^(b+1) + 2`. [Read the paper](papers/prescribed_pair_frequencies.pdf) · [Editable LaTeX](papers/prescribed_pair_frequencies.tex)

Section 6 allows one additional chain step at any exterior rank. If a trace fiber is multiple, a coordinate varying within it belongs to the top of every multiple fiber. A containment condition then lets that coordinate replace one of the original marks to recover a strict majority. The section also gives the optimal bound for retaining the original pair with any number of extra steps. At height six its frequency margin can already be arbitrarily negative. The case of two maximum-frequency marks illustrates the remaining obstruction.

Run the finite checks with Python 3.10 or later. They use only the standard library.

```sh
python checks/check_pair.py
python checks/check_slack.py
```

The first check enumerates 19, 45, 115 and 309 upper sets at `b = 2, 3, 4, 5`. It also tests a Fano-plane exterior, equality examples with hidden coordinates, and two examples where the strict frequency margin fails. The second check tests 80 sharp examples and 144 further sampled families, including 766 checks of the coordinate switch. The general statements are proved in the manuscript.

## Height five and attribution

Height counts members of a strict inclusion chain. For a family without the empty set, the height-at-most-five theorem asserts the existence of a coordinate in strictly more than half the members. Shunpei Shimizu publicly states this complete bounded-height result and supplies a Lean development. We inspected the formal theorem statement, the height definition, and the author's recorded source hashes and axiom output. We did not independently rebuild that development. This repository claims no priority for the height-five theorem. [Shimizu, version 0.4.1](https://doi.org/10.5281/zenodo.23244603) · [Tian, height four and height-five reductions](https://arxiv.org/html/2608.25147v1)

## Research archive

- [Upper-layer averaging and generator covers, revision 27](archive/upper_layers_research_bundle.zip). Contains the 211-page working manuscript, editable source, Chinese reading guide, verification scripts and recorded outputs. Its open branches refer to the generator-cover proof developed in that manuscript.
- [Projection barriers at general height](archive/q3_research_bundle.zip). Contains earlier exploratory results, small-ground operator checks and examples. For the present status of height five, use the dated sources above.

## 研究范围

高度五的完整结果归于清水公开的证明。这里研究两个指定坐标的频率和、等号族，以及投影为何会在更高的情形失效。任意高度部分给出带条件的结论；推导一般反例一定满足这些条件，仍是本路线的缺口。
