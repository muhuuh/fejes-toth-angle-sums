# Dates, credit and how the proofs were found

[Homepage](README.md) · [Illustrated guide](ONE_PAGER.md) · [Full proof](part0_intro.md) · [Verification](VERIFY.md)

## Dates of our own work

| Date | Event | Evidence |
|---|---|---|
| 21 December 2026 | The work begins. | Our work log |
| 22 December 2026 | We have the proofs of results 1, 2 and 3. | Our work log, see [below](#how-the-proofs-were-found) |
| 24 December 2026 | Results 4 and 5 are proved and checked in Lean. The results of this repository are written up and checked in a clean copy. | [How to check](VERIFY.md) |

## What this work builds on

| Date | Event | Evidence |
|---|---|---|
| 1959 | L. Fejes Tóth asks for the largest sum of the angles between N lines in ordinary space and conjectures the answer. | [Paper](https://doi.org/10.1007/BF02063286) |
| 2014 to 2019 | The question is asked for every dimension. The plane is settled. | [F. Petrov on MathOverflow](https://mathoverflow.net/questions/173712) · [Fodor, Vígh and Zarnócz](https://doi.org/10.1007/s00013-015-0847-1) · [Bilyk and Matzke](https://arxiv.org/abs/1801.07837) |
| 2021, 2022 | T. Lim and R. J. McCann study powers of the angle and prove that there is a threshold exponent. | [First paper](https://arxiv.org/abs/2007.08698) · [Second paper](https://arxiv.org/abs/2007.13052) |
| 19 December 2026 | S. Chen, Y. Hu and Z.-F. Xu settle three dimensions for every number of lines. | [Repository](https://github.com/ZhefengXu/On-the-Fejes-Toth-problem-in-dimension-three) |

Some other texts from December 2026 are listed in the [introduction](part0_intro.md#03-what-was-known).

## What can be credited to this work?

"New" means that, by our own work log, no proof was public when we found ours. For the multiples in dimensions 4 to 24, and for up to 2d lines, others published a proof one day before us, which we have not checked. Our dates come from our own work log, not from a public record. We searched arXiv, Zenodo, GitHub and the web, last on 24 December 2026. Journals behind a paywall and MathSciNet were not searched.

**Result 1, multiples of the dimension.** New for all 4 ≤ d ≤ 52, both the bound and the complete list of the best arrangements. We found this proof independently on 22 December 2026. The list shows that there are no other best arrangements. B. Stone has the same list for lines with at most two nonzero coordinates in one common basis.

**Result 2, all very large numbers of lines.** New for 4 ≤ d ≤ 52. It leaves only finitely many numbers of lines open in each of these 49 dimensions.

**Result 3, at most twelve lines in dimension 4 and at most 2d lines in dimension d.** New for d ≥ 4, except for at most d + 2 lines. Up to d lines the statement is immediate, and d + 1 and d + 2 lines were known from M. Pelteshki and teammates and from S. Fujita. We found these proofs independently on 22 December 2026. The method is that of Chen, Hu and Xu, who used it in three dimensions.

**Results 4 and 5, two families in every dimension.** New for d ≥ 4. For d = 2 and 3 they are contained in the known results. We found the bound for lines with at most two nonzero coordinates in one common basis on 22 December 2026, by our own work log. B. Stone published this case first, later that day, with all best arrangements.

**The consequences.** The value 1 of the threshold exponent of Lim and McCann follows from result 1. It is new for 25 ≤ d ≤ 52. The statement on frame potentials is new only for more than 2d lines whose number is not a multiple of d. [Details](part0_intro.md#06-two-consequences)

## Contributors

- L. Fejes Tóth asked the question. The authors in the table above and in the [references](part0_intro.md#references) proved the known cases and the tools that we use.
- [@muhuuh](https://github.com/muhuuh) chose the problem and directed the work.
- Claude agents wrote the proofs, the programs and the exposition. A second agent, which had not written it, read every part.
- The Lean files use [Mathlib](https://github.com/leanprover-community/mathlib4). See [NOTICE](NOTICE) and [LICENSE](LICENSE).

## How the proofs were found

The work began on 21 December 2026, and we found the proofs independently. We found result 1 on the morning of 22 December, before we knew the work of Chen, Hu and Xu, with our own bound in three dimensions. We saw their work around noon. The text now starts from their theorem. Result 3 and the case of at most 2d lines use their method.

| When | Step |
|---|---|
| 22 December | Result 1 for dimension 4, then for all dimensions up to 52. The turning point was that the last inequality involves only three lines and depends on the dimension in a simple way, so four computer checks cover 49 dimensions. |
| 22 December | Result 2, first for dimension 4 and then up to 52. |
| 22 December | At most 2d lines in every dimension, then result 3. The last open pattern, five lines with only acute angles, was closed with two exact certificates. |
| 24 December | Result 5. The attempt to write a short proof for Lean gave a stronger theorem than the first proof on paper. |
| 24 December | Result 4 in its present form. Writing the first proof out removed its only computer step. The search for a short Lean proof then improved the constant from 6 to 3.5. |
| 24 December | First publication on GitHub. Zenodo archives [version 1.0.0](https://github.com/muhuuh/fejes-toth-angle-sums/tree/v1.0.0): [DOI 10.5281/zenodo.25591957](https://doi.org/10.5281/zenodo.25591957). |

## How to cite

Cite version 1.0.0 using [DOI 10.5281/zenodo.25591957](https://doi.org/10.5281/zenodo.25591957) or the [citation file](CITATION.cff). For the conjecture, cite [Fejes Tóth](https://doi.org/10.1007/BF02063286). For the known cases, cite the papers in the table above.
