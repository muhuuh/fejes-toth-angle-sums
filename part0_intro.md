# Sums of angles between lines in dimensions four and higher

[Homepage](README.md) · [Illustrated guide](ONE_PAGER.md) · [Full proof](part0_intro.md) · [Verify](VERIFY.md) · [History and credit](HISTORY.md) · [DOI 10.5281/zenodo.25591957](https://doi.org/10.5281/zenodo.25591957)

*Version of 24 December 2026, by [@muhuuh](https://github.com/muhuuh) with Claude. No mathematician has reviewed it yet. Theorems 4 and 5 and their corollaries are proved in Lean (folder `lean/`), the other theorems are not.*

## 0.1 The question

Take $`N`$ lines through one point of $`\mathbb R^d`$. Two lines enclose an angle between $`0`$ and $`90`$ degrees. How large can the sum of all pairwise angles be?

L. Fejes Tóth [FT] asked this in 1959 for $`d=3`$. He conjectured that no arrangement beats an orthonormal basis with the $`N`$ lines divided over the $`d`$ axes as evenly as possible. The conjecture was later stated for every dimension (Petrov 2014 [Petrov]; Fodor, Vígh and Zarnócz 2016 [FVZ]; Bilyk and Matzke 2019 [BM]).

We measure angles in units of $`90`$ degrees and use the closeness

```math
\kappa(x,y)=1-\frac{2}{\pi}\arccos|\langle x,y\rangle|=\frac2\pi\arcsin|\langle x,y\rangle| ,
```

so $`\kappa=0`$ for orthogonal lines and $`\kappa=1`$ for equal lines. For $`V=(x_1,\dots,x_N)`$, repetitions allowed, let $`\kappa(V)=\sum_{i \lt j}\kappa(x_i,x_j)`$. Write $`N=dk+r`$ with $`0\le r \lt d`$ and

```math
T_d(N)=d\ \frac{k(k-1)}2+rk .
```

This is the number of pairs of equal lines in the balanced repeated basis. The conjecture says

```math
(C_{d,N})\qquad \kappa(V)\ \ge\ T_d(N)\quad\text{for all } V .
```

The version for measures is

```math
(M_d)\qquad \int\int\kappa(x,y)\ d\mu(x)\ d\mu(y)\ \ge\ \frac1d
```

for every probability measure $`\mu`$ on the lines of $`\mathbb R^d`$. It gives $`(C_{d,N})`$ for all $`N`$ divisible by $`d`$. For other $`N`$ it is weaker than the conjecture, by exactly $`r(d-r)/(2d)`$.

## 0.2 Results

**Theorem 1.** $`(M_d)`$ holds for $`4\le d\le 52`$, and we list all measures with equality. In particular $`(C_{d,N})`$ holds for these $`d`$ and all $`N`$ divisible by $`d`$. (Computer-assisted.)

**Theorem 2.** For every $`d`$ with $`4\le d\le 52`$ there is a number $`N_0(d)`$ such that $`(C_{d,N})`$ holds for all $`N\ge N_0(d)`$, whether $`d`$ divides $`N`$ or not. So in each of these 49 dimensions the conjecture is proved for all but finitely many $`N`$. (A written proof that uses Theorem 1 with its cases of equality. It gives no value for $`N_0(d)`$.)

**Theorem 3.** In $`\mathbb R^4`$, $`(C_{4,N})`$ holds for $`N=9,10,11`$. The proof also gives $`N\le 8`$ and $`N=12`$, so the conjecture holds in $`\mathbb R^4`$ for all $`N\le 12`$. The simplest case of the method gives $`(C_{d,N})`$ for all $`N\le 2d`$ in every dimension $`d\ge 2`$ (Corollary 3.2a in part 3). (Computer-assisted: two certificates of rational numbers, checked in exact arithmetic.)

**Theorem 4.** Let $`\mathbb R^d`$ be an orthogonal sum of subspaces $`W_s`$ of any dimensions. Let $`V`$ consist of $`q_s`$ arbitrary orthonormal bases of each $`W_s`$ and of $`m`$ further lines in any position. If all $`q_s`$ are at least $`\frac72(m-1)`$, or if the further lines are all equal, then $`\kappa(V)\ge T_d(N)`$. (By hand, also proved in Lean.) If all $`q_s`$ are equal and the bound is known for the $`m`$ further lines alone, a simpler remark says more: orthonormal bases of $`\mathbb R^d`$ can be added to every list for which the bound is known (Corollary 4.1). The simplest case with different numbers:

- $`V`$ consists of one orthonormal basis of $`\mathbb R^d`$ whose lines have any multiplicities $`\ge\frac72(m-1)`$, and of $`m`$ further lines in any position.

**Theorem 5.** Let $`\mathbb R^d`$ be an orthogonal sum of planes and lines, called the parts, and let $`x_s`$ be the projection of $`x`$ to the part number $`s`$. Let $`V`$ be a list of $`N`$ lines, given by vectors, such that for any two of these vectors $`x,y`$ no two of the numbers $`x_s\cdot y_s`$ have opposite signs. Then $`\kappa(V)\ge T_d(N)`$. (By hand, also proved in Lean.) Two examples, for every $`d`$ and $`N`$:

- all lines are spanned by vectors with coordinates $`\ge 0`$ in one common orthonormal basis;
- $`\mathbb R^d`$ is an orthogonal sum of planes $`E_i`$ and lines $`l_j`$, and $`V`$ consists of any lines inside the planes $`E_i`$, any numbers of copies of the $`l_j`$, and any number of copies of one further line in any position.

Part 4 has a more general form. It also proves the conjecture for all lists of lines in the cone $`x_1x_4=x_2x_3`$ of $`\mathbb R^4`$.

**Still open** are, for $`d=4`$, the numbers $`N=13,14,15,17,\dots`$ below $`N_0(4)`$; for $`5\le d\le 52`$ the numbers $`2d \lt N \lt N_0(d)`$ that $`d`$ does not divide; and for $`d\ge 53`$ almost everything beyond $`N\le 2d`$ and Theorems 4 and 5.

## 0.3 What was known

- **$`d=2`$:** Fodor, Vígh and Zarnócz [FVZ], Bilyk and Matzke [BM].
- **$`d=3`$:** all $`N`$, the version for measures and all cases of equality: S. Chen, Y. Hu and Z.-F. Xu [CHX], 19 December 2026, with Lean files. Before that $`N\le 6`$ (Fejes Tóth) and $`N=7`$ (Ben-Av, Chen, Goldberger and Okoudjou [BCGO]).
- **$`d\ge 4`$:** open in general. New here are Theorem 1 with the list of all measures with equality, Theorem 2, Theorem 3 with the case $`N\le 2d`$ (except $`N\le d+2`$, which was known), and Theorems 4 and 5, with a special case that is also in [St], see below. We found Theorems 1 to 3 independently on 22 December 2026. "New" means that, by our own work log, no proof was public when we found ours. For Theorem 1 with $`4\le d\le 24`$, and for $`N\le 2d`$, others published a proof one day before us, which we have not checked. [Dates, searches and exceptions](HISTORY.md#what-can-be-credited-to-this-work)
- **Some other recent texts**, which we have not checked: S. Fujita [Fu] ($`N=d+1`$ and $`d+2`$ in every dimension, with all cases of equality), B. Stone [St] (seven lines in $`\mathbb R^4`$, all sets whose lines have at most two nonzero coordinates in one common orthonormal basis, a reduction of $`N=d+k`$ with fixed $`k`$ to finitely many cases, and lists with at most eight different lines in $`\mathbb R^3`$), L. Eriksson [Er] (powers of the angle, and $`d=3`$ with $`N\le 9`$), two hackathon teams [Pe], [Pa] ($`N=d+1`$, $`d+2`$).
- **Powers of the angle:** Lim and McCann [LM1, LM2], Duncan [Du].

For $`d=2,3`$ Theorems 4 and 5 are contained in the known results. The general form of Theorem 5 in part 4 contains the lists in which every line has at most two nonzero coordinates in one common basis. We found the bound for these lists on 22 December 2026, by our own work log. B. Stone [St] published this case first, later that day, with all best arrangements. If you know of an earlier proof of a part that we mark as new, please tell us.

## 0.4 How the proofs work

**Theorem 1** is a three-point bound in the sense of Bachoc and Vallentin [BV], carried by induction on the dimension. Fix one line $`z`$ of the set and project the others along $`z`$ into the space of dimension $`d-1`$. The known bound there, and kernels that are positive semidefinite, give an inequality for each $`z`$. Averaging over $`z`$ leaves one inequality for three lines. Three lines have three parameters, whatever $`d`$ is. A program checks the inequality on boxes with interval arithmetic. It is enough to do this for four sets of constants, because the inequality is linear in $`2/(d-2)`$.

**Theorem 2.** If the conjecture failed for infinitely many $`N`$, the counterexamples would come close to an optimal measure of Theorem 1. These measures live on an orthogonal sum of planes and lines. A direct estimate shows that lines which leave this structure cost more than they gain. Turán's theorem gives the exact number.

**Theorem 3.** Chen, Hu and Xu integrate an inequality for one direction $`u`$ over all directions. We prove their inequality for $`k=2`$ in $`\mathbb R^4`$. There it is delicate: equality holds on a whole family of sets, and the same inequality fails in $`\mathbb R^5`$. A smallest counterexample to this inequality has at most eight lines. Most of the remaining patterns are closed by hand. Two exact certificates, sums of linear inequalities together with a finite check of cases, close the last one: five lines that are pairwise acute in the sense of part 3.

**Theorem 4.** We choose one of the given orthonormal bases in every $`W_s`$. Together they form an orthonormal basis of $`\mathbb R^d`$. Every line gets one of its $`d`$ axes as a label. For the lines of the given bases the labels are fixed, for the further lines they are random. The labels form a partition into at most $`d`$ classes, so at least $`T_d(N)`$ pairs have equal labels. Two further lines get the same label with a probability that we compare with their closeness $`\kappa`$, and the given bases pay for the difference. This proof was also carried out in Lean 4, see [lean/](lean/README.md).

**Theorem 5.** We replace the lines one after the other by one of their projections to the parts. An inequality for the arcsine shows that one of the projections does not increase the sum $`\kappa(V)`$, if the signs agree. At the end every line lies in some part, and for such lists the bound is known. This proof is in Lean 4 too.

## 0.5 What a reader has to trust

- The step from Theorem 1 to Theorem 2 is an ordinary written proof.
- Theorem 4 is checked by Lean, with Corollaries 4.1 and 4.2. Theorem 5 is checked by Lean, with its two examples, the cone in $`\mathbb R^4`$, and the bound for lines in coordinate planes that it uses. A reader has to compare the statements at the beginning of `lean/Theorem4.lean` and in `lean/Statement.lean` with the text.
- Theorem 1 rests on the bound $`(M_3)`$ of [CHX], where the induction over the dimension starts, on a program with interval arithmetic in double precision, and on the compiler, the C library and the processor. A second program, written separately, proves the same inequality. The positivity of the kernels is checked in exact rational arithmetic. The proof of positivity also uses two classical theorems [Sch], [MM].
- Theorem 3 rests on two certificates: sums of linear inequalities with rational multipliers, and a finite list of logical steps. One short program (about 170 lines, fractions only, no search) checks them. A second checker, written later, agrees. Everything else in that proof is written by hand.

## 0.6 Two consequences

Both follow in a few lines.

**Corollary A (powers of the angle).** Let $`\theta(x,y)=1-\kappa(x,y)`$ be the angle in units of $`90`$ degrees, and let $`4\le d\le 52`$. For every probability measure $`\mu`$ on the lines of $`\mathbb R^d`$ and every $`p\ge1`$

```math
\int\int\theta(x,y)^p\ d\mu(x)\ d\mu(y)\ \le\ 1-\frac1d .
```

For $`p \gt 1`$ equality holds exactly for the uniform measure on the $`d`$ lines of an orthonormal basis. For $`0 \lt p \lt 1`$ the inequality is false.

*Proof.* Since $`0\le\theta\le1`$, we have $`\theta^p\le\theta`$ for $`p\ge1`$, and Theorem 1 gives the bound. If equality holds and $`p \gt 1`$, then $`\theta`$ is $`0`$ or $`1`$ for almost all pairs. Since $`\theta`$ is continuous, this holds for all pairs of lines in the support of $`\mu`$. So the support consists of at most $`d`$ pairwise orthogonal lines, with masses $`w_1,\dots,w_d\ge0`$ (some may be $`0`$), $`\sum w_i=1`$, and $`\sum w_i^2=\frac1d`$. Hence all $`w_i=\frac1d`$. For $`p \lt 1`$ take the mass $`\frac2d`$ uniformly distributed on the lines of a plane and the mass $`\frac1d`$ on each of $`d-2`$ lines orthogonal to the plane and to each other. This measure has equality for $`p=1`$, and $`\theta^p \gt \theta`$ for almost all pairs in the plane. ∎

Lim and McCann [LM2] showed that there is a threshold exponent $`\ge1`$: above it the orthonormal basis is optimal, below it it is not. They also note the step from $`p=1`$ to $`p \gt 1`$. By Corollary A the threshold is exactly $`1`$ for $`4\le d\le52`$. This is new for $`25\le d\le52`$. For $`d=2`$ and $`d=3`$ it follows in the same way from the known bounds. For $`N`$ lines the same argument shows: if $`(C_{d,N})`$ holds, then for every $`p\ge1`$ the sum of $`\theta(x_i,x_j)^p`$ over all pairs is at most $`\frac{N(N-1)}2-T_d(N)`$. Eriksson [Er] has bounds of this kind for larger exponents $`p`$. We have not checked them.

**Corollary B (frame potentials).** Let $`0 \lt p\le1`$, and let $`(C_{d,N})`$ hold. Then for all unit vectors $`x_1,\dots,x_N`$ of $`\mathbb R^d`$

```math
\sum_{i \lt j}|\langle x_i,x_j\rangle|^p\ \ge\ T_d(N) .
```

If $`N\ge d`$, equality holds exactly for an orthonormal basis repeated as evenly as possible (up to signs).

*Proof.* Let $`t=\kappa(x_i,x_j)`$. Then $`|\langle x_i,x_j\rangle|^p=\sin^p\frac{\pi t}2\ge\sin\frac{\pi t}2\ge t`$, because the sine is strictly concave on $`[0,\frac\pi2]`$, and the last inequality is an equality only for $`t=0`$ and $`t=1`$. Now use $`(C_{d,N})`$. Equality needs $`t=0`$ or $`t=1`$ for every pair. Then the vectors form at most $`d`$ classes of equal lines, different classes are orthogonal, and $`T_d(N)`$ pairs lie inside the classes. This is the minimum for at most $`d`$ classes and is reached only by class sizes that differ by at most $`1`$. ∎

The sum over all ordered pairs $`(i,j)`$, which is $`N`$ plus twice the left side, is called the $`p`$-frame potential. Ehler and Okoudjou [EO, Theorem 3.5] proved the statement for $`N`$ divisible by $`d`$ and all $`0 \lt p \lt 2`$. Glazyrin and Park [GP] proved the bound for $`d\le N\le2d`$ (their bound for $`p=1`$ also gives $`p \lt 1`$), and they have a result for all $`N`$ in the case $`d=2`$. Ben-Av, Chen, Goldberger and Okoudjou [BCGO] have it for seven vectors in $`\mathbb R^3`$, also as a consequence of the bound for the angles. So Corollary B is new only for $`N \gt 2d`$ that $`d`$ does not divide. With Theorem 3 we get nine, ten and eleven vectors in $`\mathbb R^4`$. The minimum of the left side is $`6`$, $`8`$ and $`10`$. With Theorem 2 we get all $`N\ge N_0(d)`$ for $`4\le d\le52`$. For the special lists of Theorems 4 and 5 the inequality holds in every dimension.

## References

- [BCGO] R. Ben-Av, X. Chen, A. Goldberger, K. A. Okoudjou, *Fejes Tóth's angle-sum conjecture for at most seven lines in R^3, with an application to p-frame potentials*, arXiv:2612.31643 (2026).
- [Bi] P. Billingsley, *Convergence of Probability Measures*, 2nd edition, Wiley, 1999.
- [BM] D. Bilyk, R. W. Matzke, *On the Fejes Tóth problem about the sum of angles between lines*, Proc. Amer. Math. Soc. 147 (2019), 51–59, arXiv:1801.07837.
- [BV] C. Bachoc, F. Vallentin, *New upper bounds for kissing numbers from semidefinite programming*, J. Amer. Math. Soc. 21 (2008), 909–924, arXiv:math/0608426.
- [CHX] S. Chen, Y. Hu, Z.-F. Xu, *On the Fejes Tóth problem in dimension three*, December 2026, https://github.com/ZhefengXu/On-the-Fejes-Toth-problem-in-dimension-three.
- [Di] R. Diestel, *Graph Theory*, 5th edition, Springer, 2017.
- [Du] D. Duncan, *A dimension-free bound for powers of the projective angle*, December 2026, https://doi.org/10.5281/zenodo.24961769.
- [EO] M. Ehler, K. A. Okoudjou, *Minimization of the probabilistic p-frame potential*, J. Statist. Plann. Inference 142 (2012), 645–659, arXiv:1101.0140.
- [Er] L. Eriksson, AIRR working papers ARR-2026-6E1E6B75NP88BT5V and ARR-2026-6KWSA3PP4Q8SGSWY, 21 and 22 December 2026.
- [FT] L. Fejes Tóth, *Über eine Punktverteilung auf der Kugel*, Acta Math. Acad. Sci. Hungar. 10 (1959), 13–19.
- [FVZ] F. Fodor, V. Vígh, T. Zarnócz, *On the angle sum of lines*, Arch. Math. 106 (2016), 91–100.
- [GP] A. Glazyrin, J. Park, *Repeated minimizers of p-frame energies*, SIAM J. Discrete Math. 34 (2020), 2411–2423, arXiv:1901.06096.
- [LM1] T. Lim, R. J. McCann, *On Fejes Tóth's conjectured maximizer for the sum of angles between lines*, Appl. Math. Optim. 84 (2021), 3217–3227, arXiv:2007.08698.
- [LM2] T. Lim, R. J. McCann, *Maximizing expected powers of the angle between pairs of points in projective space*, Probab. Theory Related Fields 184 (2022), 1197–1214, arXiv:2007.13052.
- [Mi] C. Miranda, *Un'osservazione su un teorema di Brouwer*, Boll. Un. Mat. Ital. (2) 3 (1940), 5–7.
- [MM] J. E. Maxfield, H. Minc, *On the matrix equation X'X = A*, Proc. Edinburgh Math. Soc. (2) 13 (1962), 125–129.
- [Fu] S. Fujita, *The Higher-Dimensional Fejes Toth Angle-Sum Conjecture for m+1 and m+2 Lines via Geodesic Concavity and Hyperbolic Gauss-Bonnet*, figshare preprint, 21 December 2026, https://doi.org/10.6084/m9.figshare.35453830.v1.
- [Pa] N. Biscotti, S. Lazar, L. Pazienza, T. Volpini, *BAINSA Hackathon 2026, Track 3*, https://github.com/lorenzopazienza/bainsa-hackathon-2026.
- [Pe] M. Pelteshki and teammates, *Climbing to the frontier*, https://github.com/mpelteshki/climbing-to-the-frontier.
- [Petrov] F. Petrov, *Maximum sum of angles between n lines*, MathOverflow, question 173712 (2014).
- [Sch] I. J. Schoenberg, *Positive definite functions on spheres*, Duke Math. J. 9 (1942), 96–108.
- [St] B. Stone, *Math research*, folders Discrete-Geometry/Fejes-Toth-*, December 2026, https://github.com/blakestone-x/math.
