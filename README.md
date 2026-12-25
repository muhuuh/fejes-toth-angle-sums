# Fejes Tóth's conjecture · How to place lines so that their angles add up to the most

[![Lean check](https://github.com/muhuuh/fejes-toth-angle-sums/actions/workflows/lean.yml/badge.svg)](https://github.com/muhuuh/fejes-toth-angle-sums/actions/workflows/lean.yml) [![Program check](https://github.com/muhuuh/fejes-toth-angle-sums/actions/workflows/programs.yml/badge.svg)](https://github.com/muhuuh/fejes-toth-angle-sums/actions/workflows/programs.yml)

Take a handful of straight sticks that all pass through one point. Any two of them enclose an angle between 0° and 90°. **How do you place the sticks so that all these angles add up to as much as possible?**

You might spread them out evenly. With six sticks, the 15 angles then add up to 952°. But sticks may also lie on top of each other. Put the six in three piles of two along the edges of a box corner, and the sum is 1080°. In 1959, L. Fejes Tóth conjectured that in ordinary space nothing beats three such piles at right angles, as equal as possible, for any number of sticks.

The same question makes sense in a space of any dimension d, with d piles at right angles. Others have settled two and three dimensions. **In each of the dimensions 4 to 52, we prove the conjecture for all but finitely many numbers of lines. In every dimension, we prove it for two large families of arrangements with any number of lines, and the proof assistant Lean has checked this part.**

**New in this work** ([what "new" means](#the-results))

- **All very large numbers of lines** in each of the dimensions 4 to 52. Only finitely many numbers are left open there.
- **All multiples of the dimension** in dimensions 4 to 52, with the **complete list of all best arrangements**.
- **Every number of lines up to 12** in dimension 4, and up to 2d in every dimension d from 4 on.
- **Two large families of arrangements** with any number of lines, in every dimension from 4 on, checked by Lean. Only a [special case](#earlier-work-and-credit) of them was published before.

We found all of these results ourselves and independently, the first three on 22 December 2026 and the two families on 24 December 2026.

[Illustrated guide](ONE_PAGER.md) · [Full mathematical proof](part0_intro.md) · [Verify](VERIFY.md) · [Lean proofs](lean/README.md) · [History and credit](HISTORY.md) · [DOI 10.5281/zenodo.25591957](https://doi.org/10.5281/zenodo.25591957)

[![Six lines through one point of ordinary space turn from an even spread into three piles at right angles. The sum of the 15 angles between them grows from 952 to 1080 degrees.](figures/six-lines.gif)](ONE_PAGER.md)

[Still image](figures/six-lines.png) · [Recreate the pictures](figures/draw.py)

**Status.** Lean has checked the two families. The other results are written proofs, partly with computer checks. No mathematician has reviewed the work yet. The full conjecture is still open. [What Lean checked](#what-lean-checked) · [What remains open](#what-remains-open)

| Where to start | On this page | Details |
|---|---|---|
| A first encounter | [Nine sticks in four dimensions](#nine-sticks-in-four-dimensions) | [Illustrated guide](ONE_PAGER.md) |
| The mathematics | [The conjecture](#the-conjecture) · [The results](#the-results) · [Why it is hard](#why-it-is-hard) · [How the proofs work](#how-the-proofs-work) | [Full proof](part0_intro.md) |
| Verification | [What Lean checked](#what-lean-checked) · [Map of the files](#map-of-the-files) | [Check it yourself](VERIFY.md) |
| Context | [What remains open](#what-remains-open) · [Earlier work and credit](#earlier-work-and-credit) | [History](HISTORY.md) |

## Nine sticks in four dimensions

A space with four dimensions has room for four directions that are all at right angles to each other. So the conjecture asks for four piles. Two sticks in the same pile enclose 0°, two sticks in different piles enclose 90°. You only have to count the pairs.

Nine sticks go into piles of 3, 2, 2 and 2. There are 36 pairs. The pile of three contains 3 pairs and each pile of two contains 1, so 6 pairs count nothing. The other 30 pairs give 30 · 90° = 2700°.

| Sticks | Piles | Pairs | Pairs inside a pile | Sum of the angles | Can it be beaten? |
|---:|---|---:|---:|---:|---|
| 8 | 2, 2, 2, 2 | 28 | 4 | 2160° | **no** |
| **9** | 3, 2, 2, 2 | 36 | 6 | 2700° | **no** |
| **10** | 3, 3, 2, 2 | 45 | 8 | 3330° | **no** |
| **11** | 3, 3, 3, 2 | 55 | 10 | 4050° | **no** |
| 12 | 3, 3, 3, 3 | 66 | 12 | 4860° | **no** |

Every “no” in this table is proved here and new. [What “new” means](#the-results) · [More on the example](ONE_PAGER.md)

## The conjecture

Take N lines through one point of ℝᵈ, repetitions allowed. Two lines enclose an angle between 0° and 90°. Write N = dk + r with 0 ≤ r < d. Then d piles that are as equal as possible contain

```math
T_d(N)=d\ \frac{k(k-1)}2+rk
```

pairs of equal lines. **The conjecture says that the sum of all pairwise angles is at most 90° · (N(N − 1)/2 − T_d(N)).** The piles reach this value, so the bound would be sharp.

Fejes Tóth asked the question for d = 3. The plane and three-dimensional space are settled. [Exact statements](part0_intro.md#02-results)

## The results

| | Statement | Kind of proof | Found |
|---|---|---|---|
| **1** | For 4 ≤ d ≤ 52 the conjecture holds for **all N divisible by d**. More generally, two lines drawn independently from any one distribution on the lines of ℝᵈ have an average angle of at most (1 − 1/d) · 90°, and all distributions that reach it are listed | [Part 1](part1_measure.md), computer-assisted: interval arithmetic, two programs | 22 December 2026, **new**, the bound and the complete list of the best arrangements |
| **2** | For 4 ≤ d ≤ 52 the conjecture holds for **all N ≥ N₀(d)**, also when d does not divide N. **So only finitely many numbers are left open in each of these dimensions.** | [Part 2](part2_large_N.md), written proof that uses result 1 | 22 December 2026, **new** |
| **3** | In ℝ⁴ the conjecture holds for **all N ≤ 12**. In every dimension the same method gives **all N ≤ 2d** | [Part 3](part3_nine_to_eleven.md) ([second page](part3b_nine_to_eleven.md)), written proof. For 9 to 12 lines also two certificates that are checked in exact arithmetic | 22 December 2026, **new** for d ≥ 4, except at most d + 2 lines ([known](HISTORY.md#what-can-be-credited-to-this-work)) |
| **4** | In **every** dimension: take d mutually orthogonal lines, repeat each of them as often as you like, and add m more lines in any position. The bound holds if each of the d lines is repeated at least 3.5 · (m − 1) times, or if the m lines are copies of one line. A more general form allows arbitrary orthonormal bases of mutually orthogonal subspaces | [Part 4](part4_near_best_sets.md), written proof, **checked in Lean** | 24 December 2026, **new** for d ≥ 4 |
| **5** | In **every** dimension and for **every** N, the bound holds for two kinds of arrangements. (a) All lines are spanned by vectors with nonnegative coordinates in one common orthonormal basis. (b) Divide ℝᵈ into mutually orthogonal planes and lines. Take any lines inside the planes, any number of copies of the lines, and one more line in any position, repeated as often as you like | [Part 4, section 4.8](part4_near_best_sets.md#48-a-larger-family-splitting-the-lines), written proof, **checked in Lean** | 24 December 2026, **new** for d ≥ 4. We found the case of at most two nonzero coordinates in one common basis on 22 December 2026, and [B. Stone published it first](#earlier-work-and-credit) |

"New" means that, by our own work log, no proof was public when we found ours. For the multiples in dimensions 4 to 24, and for up to 2d lines, others published a proof one day before us, which we have not checked. [Dates, searches and exceptions](HISTORY.md#what-can-be-credited-to-this-work)

**Two consequences.** For 4 ≤ d ≤ 52 the orthonormal basis maximizes the average of the p-th power of the angle for every p ≥ 1, and for no p with 0 < p < 1. So the threshold exponent of Lim and McCann is 1 in these dimensions. And wherever the conjecture holds, the repeated orthonormal basis minimizes the sum of |⟨x,y⟩|ᵖ over all pairs for 0 < p ≤ 1. New here are, for example, nine, ten and eleven unit vectors in ℝ⁴, with the least values 6, 8 and 10. [Proofs and what was known](part0_intro.md#06-two-consequences)

## Why it is hard

**Spreading out does not help.** For many similar questions the best arrangement is as even as possible. Here it is not, but it comes close. Very many lines spread evenly in ordinary space enclose about 57.3° on average, the three piles 60°.

**There are many best arrangements.** In a plane, two piles at right angles are as good as any set of perpendicular pairs, turned against each other as you like. In four and more dimensions such planes can be combined. A proof has to be exact at all of these arrangements at once.

**Numbers that are not multiples need more.** The statement about averages in result 1 gives the exact bound only if d divides N. Otherwise it misses it by r(d − r)/(2d) right angles.

A computer search cannot settle the question, because there are infinitely many arrangements.

## How the proofs work

**1. Three lines at a time.** Fix one line z and project the others along z into the space of one dimension less. The bound there, together with functions of positive type, gives an inequality for each z. Averaging over z leaves one inequality about three lines. Three lines have only three parameters, whatever d is. A program cuts all cases into small boxes and checks each box with interval arithmetic. Four checks are enough for all 49 dimensions, because the inequality is linear in 2/(d − 2). [Part 1](part1_measure.md)

**2. Very many lines.** Counterexamples with more and more lines would come close to one of the best distributions of result 1. A direct estimate shows that lines which leave these structures cost more than they gain. Turán's theorem then gives the exact number. [Part 2](part2_large_N.md)

**3. A smallest counterexample.** Chen, Hu and Xu integrate over all directions. We prove their inequality for one more group of lines in ℝ⁴. A smallest counterexample to it has at most eight lines. Most patterns are closed by hand, and two exact certificates close the last one, five lines with only acute angles. [Part 3](part3_nine_to_eleven.md)

**4. Rounding to one basis.** Every line gets one of d orthogonal axes as a label, a fixed one for the lines of the given bases and a random one for the further lines. This makes at most d classes, so some number of pairs must share a class. The probability that two lines share a label is compared with their closeness, and the given bases pay for the difference. [Part 4](part4_near_best_sets.md)

**5. Splitting lines.** Write a line as a sum of orthogonal components and replace it by one of them. An inequality for the arcsine shows that one of the components does not lower the sum of the angles, if certain signs agree. Repeat this until every line lies in one of the orthogonal planes or lines, where the bound is known. [Section 4.8](part4_near_best_sets.md#48-a-larger-family-splitting-the-lines)

## What Lean checked

| Result | Statement in Lean | Proof |
|---|---|---|
| **Result 4**, general form: arbitrary orthonormal bases of mutually orthogonal subspaces, and m further lines | [`BasesOfPartsAndFurtherLines`](lean/Theorem4.lean#L61) | [theorem](lean/Theorem4.lean#L2065) |
| One orthonormal basis with any large enough multiplicities, and m further lines | [`MultipleAxesAndFurtherLines`](lean/Theorem4.lean#L74) | [theorem](lean/Theorem4.lean#L2068) |
| Any orthonormal bases and at most d arbitrary lines | [`BasesAndFewLines`](lean/Theorem4.lean#L47) | [theorem](lean/Theorem4.lean#L2063) |
| **Result 5**, general form: splitting lines into orthogonal components | [`Theorem5`](lean/Statement.lean#L63) | [theorem](lean/Final.lean#L2177) |
| Result 5 (a): nonnegative coordinates in one basis | [`NonnegativeCoordinates`](lean/Statement.lean#L76) | [theorem](lean/Final.lean#L2203) |
| Result 5 (b): any lines in orthogonal planes, and one more line | [`PlanesAndOneLine`](lean/Statement.lean#L110) | [theorem](lean/Final.lean#L2221) |
| The piles reach the bound, so it is sharp | [`BoundIsAttained`](lean/Statement.lean#L44) | [theorem](lean/Final.lean#L2164) |

[All fifteen theorems](lean/README.md#what-is-proved). Every proof uses only Lean's three standard axioms, `propext`, `Classical.choice` and `Quot.sound`, and there is no `sorry`.

Results 1 to 3 are written proofs, partly with computer checks. [What they rest on](part0_intro.md#05-what-a-reader-has-to-trust)

GitHub repeats the check whenever the Lean files change. The badge at the top shows the latest result. [Run it yourself](VERIFY.md) · [Recorded run on a laptop](verification/lean.txt)

## What remains open

In each of the dimensions 4 to 52, only finitely many numbers of lines are left.

- **Dimension 4:** 13, 14, 15, 17 lines and so on, up to N₀(4), for which this text gives no value.
- **Dimensions 5 to 52:** the numbers above 2d and below N₀(d) that are not multiples of d.
- **Dimensions from 53 on:** almost everything beyond 2d lines and results 4 and 5.

The next steps are a Lean proof of result 2 and a small value for N₀(4). If you find an error or an earlier proof, please open an issue.

## Map of the files

| File | Content |
|---|---|
| [ONE_PAGER.md](ONE_PAGER.md) | Illustrated guide for a general audience |
| [part0_intro.md](part0_intro.md) | Introduction, exact statements, what was known, references |
| [part1_measure.md](part1_measure.md) · [programs1/](programs1/) | Result 1: proof, programs and data |
| [part2_large_N.md](part2_large_N.md) | Result 2: proof |
| [part3_nine_to_eleven.md](part3_nine_to_eleven.md) · [second page](part3b_nine_to_eleven.md) · [programs3/](programs3/) | Result 3: proof, certificates and checkers |
| [part4_near_best_sets.md](part4_near_best_sets.md) · [programs4/](programs4/) | Results 4 and 5: proofs, and numerical tests that are not part of them |
| [lean/](lean/README.md) | Results 4 and 5 in Lean 4 |
| [VERIFY.md](VERIFY.md) · [verification/](verification/) | How to check the results, and recorded runs |
| [HISTORY.md](HISTORY.md) | Dates, credit and how the proofs were found |

## Earlier work and credit

- L. Fejes Tóth asked the question in [1959](https://doi.org/10.1007/BF02063286) for three dimensions.
- The plane was settled by [F. Fodor, V. Vígh and T. Zarnócz](https://doi.org/10.1007/s00013-015-0847-1) (2016) and by [D. Bilyk and R. W. Matzke](https://arxiv.org/abs/1801.07837) (2019), three-dimensional space by [S. Chen, Y. Hu and Z.-F. Xu](https://github.com/ZhefengXu/On-the-Fejes-Toth-problem-in-dimension-three) (2026). Result 3 uses the method of Chen, Hu and Xu, and result 1 starts from their theorem.
- The cases of d + 1 and d + 2 lines in every dimension were known from [M. Pelteshki and teammates](https://github.com/mpelteshki/climbing-to-the-frontier) (September 2026) and [S. Fujita](https://doi.org/10.6084/m9.figshare.35453830.v1) (21 December 2026, with all best arrangements).
- We found the bound for lines with at most two nonzero coordinates in one common basis on 22 December 2026, by our own work log. [B. Stone](https://github.com/blakestone-x/math) published this case first, later that day, with all best arrangements.
- [@muhuuh](https://github.com/muhuuh) chose the problem and directed the work. Claude agents wrote the Lean proofs and these pages, including the written proofs. [Contributors](HISTORY.md#contributors)

[Dates, evidence and other recent texts](HISTORY.md) · [All references](part0_intro.md#references)

To cite this work, use [DOI 10.5281/zenodo.25591957](https://doi.org/10.5281/zenodo.25591957) or the [citation file](CITATION.cff). For the cases above please cite the papers named there. The files are available under the [Apache License 2.0](LICENSE). [Notice](NOTICE)

**More proofs:** [Nikolov–Rafailov conjecture](https://github.com/muhuuh/nikolov-rafailov-lean) · [Lih–Wang permanent conjecture](https://github.com/muhuuh/lih-wang-permanent) · [Van de Lune–te Riele conjecture](https://github.com/muhuuh/power-sum-ratios-lean) · [Three primes in arithmetic progression](https://github.com/muhuuh/prime-progressions-lean) · [Erdős Problem 967](https://github.com/muhuuh/erdos-967-lean) · [Erdős Problem 122](https://github.com/muhuuh/erdos-122-lean) · [All results](https://github.com/muhuuh/open_math_solved)
