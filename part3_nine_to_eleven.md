# Part 3. Nine, ten and eleven lines in dimension four

[Homepage](README.md) · [Illustrated guide](ONE_PAGER.md) · [Full proof](part0_intro.md) · [Verify](VERIFY.md) · [History and credit](HISTORY.md)

*This part has two pages, because GitHub cannot display so many formulas on one page. Sections 3.0 to 3.6 are here, [sections 3.7 to 3.14](part3b_nine_to_eleven.md) are on the second page.*

*Everything needed is proved here, except standard facts of linear algebra and calculus, two theorems of graph theory, and the two finite computations of Section 3.9, which a program checks in exact arithmetic. The references are listed in part 0.*

Notation is that of the whole paper: $`\kappa(x,y)=\frac2\pi\arcsin|x\cdot y|`$ for unit vectors $`x,y`$, $`\kappa(V)=\sum_{i\lt j}\kappa(x_i,x_j)`$ for a list $`V`$ of $`N`$ lines (repetitions allowed), and $`T_d(N)=d\ k(k-1)/2+rk`$ for $`N=dk+r`$, $`0\le r\lt d`$.

Some letters are used again with another meaning in a later section. Each section says what they mean.

## 3.0 Statement

**Theorem 3.** In $`\mathbb R^4`$, $`\kappa(V)\ge T_4(N)`$ holds for all lists $`V`$ of $`N=9,10,11`$ lines. The proof below also gives $`N\le 8`$ and $`N=12`$, so it holds for all $`N\le 12`$.

The simplest case of the method, the inequality $`F_1\le|u|^2`$, works in every dimension. It gives the conjecture for all $`N\le 2d`$ (Corollary 3.2a).

Theorem 3 follows from an inequality for one vector $`u`$, which is then averaged over all directions of $`u`$. This method is due to Chen, Hu and Xu [CHX]. From them we take the pair cost $`H_{ij}`$ below, the averaging (Lemma 3.2) and the inequality $`F_1\le|u|^2`$ (part of Lemma 3.3). We prove these facts again, so that nothing has to be looked up.

**The quantities.** Let $`u\in\mathbb R^4`$ and let $`V=(x_1,\dots,x_n)`$ be unit vectors. We replace $`x_i`$ by $`-x_i`$ where necessary, so that $`a_i=u\cdot x_i\ge 0`$. Put $`t_i=a_i^2`$, $`c_{ij}=x_i\cdot x_j`$, $`c^+=\max(c,0)`$, $`L=|u|^2`$ and

```math
H_{ij}=\min_{p,q\ge 0}\Bigl[(a_i-p)^2+(a_j-q)^2+2c_{ij}^+\ pq\Bigr].\qquad\text{(3.1)}
```

We call $`H_{ij}`$ the *pair cost*. Let $`T(V)=\sum_i t_i`$, $`H(V)=\sum_{i\lt j}H_{ij}`$ and $`F_k(V)=kT(V)-H(V)`$.

**Theorem 3.1.** For every $`u\in\mathbb R^4`$ and every finite list $`V`$ of lines in $`\mathbb R^4`$

```math
F_2(V)=2\sum_i t_i-\sum_{i\lt j}H_{ij}\ \le\ 3|u|^2 .
```

**How the proof goes.** Section 3.1 derives Theorem 3 from Theorem 3.1. Sections 3.2 and 3.3 contain the main tool: we compare $`F_2`$ with sums of $`F_1`$ over subsets ("cells"). Section 3.4 shows that a smallest counterexample to Theorem 3.1 has at most eight lines, and that very few of them are "covered" by others. The remaining cases are four, five or six uncovered lines. Four lines are treated in Section 3.6, five lines in Sections 3.7 to 3.9, six lines in Section 3.10. The computer is needed only for five pairwise acute lines (Section 3.9).

## 3.1 Pair costs and the average over $`u`$

If $`a_i=0`$, then $`t_i=0`$ and $`H_{ij}=0`$ for all $`j`$. Such a line changes nothing in $`F_k`$ and may be dropped. **From now on all $`a_i`$ are positive.** Then the signs of the $`x_i`$ are fixed. A pair is *acute* if $`c_{ij}\gt 0`$.

We say that $`j`$ *covers* $`i`$ if $`c_{ij}\gt 0`$ and $`a_i\le c_{ij}a_j`$. For two equal lines this would hold in both directions; then we only say that the one with the smaller index covers the other. Following "is covered by" we never return to the same line, because $`a_i\le a_j`$ with equality only for equal lines. A pair is *free* if it is acute and none of the two lines covers the other, that is, $`a_i\gt c_{ij}a_j`$ and $`a_j\gt c_{ij}a_i`$. For a free pair $`c_{ij}\lt 1`$, and we put

```math
b_{ij}=\frac{a_i-c_{ij}a_j}{1-c_{ij}^2}\gt 0 .\qquad\text{(3.2)}
```

So $`b_{ij}x_i+b_{ji}x_j`$ is the orthogonal projection $`P_{ij}u`$ of $`u`$ to $`\mathrm{span}(x_i,x_j)`$. We have $`b_{ij}+c_{ij}b_{ji}=a_i`$, hence $`0\lt b_{ij}\lt a_i`$.

**Values of the pair cost.** Put $`L_{ij}=t_i+t_j-H_{ij}=\max_{p,q\ge 0}\bigl[2a_ip+2a_jq-p^2-q^2-2c_{ij}^+pq\bigr]`$.

* If $`c_{ij}\le 0`$, then $`H_{ij}=0`$ (take $`p=a_i`$, $`q=a_j`$).
* If $`j`$ covers $`i`$, then $`H_{ij}=t_i`$. The function in (3.1) is convex for $`0\le c_{ij}\le 1`$, and at $`p=0`$, $`q=a_j`$ its derivative in $`p`$ is $`2(c_{ij}a_j-a_i)\ge 0`$ and in $`q`$ it is $`0`$.
* If the pair is free, then the minimum is at $`p=b_{ij}`$, $`q=b_{ji}`$, and

```math
L_{ij}=|P_{ij}u|^2=t_j+\frac{(a_i-c_{ij}a_j)^2}{1-c_{ij}^2},\qquad H_{ij}=\frac{c_{ij}\bigl(2a_ia_j-c_{ij}(t_i+t_j)\bigr)}{1-c_{ij}^2}\gt 0 .\qquad\text{(3.3)}
```

In all cases $`0\le H_{ij}\le\min(t_i,t_j)`$, and there is a minimizer with $`0\le p\le a_i`$, $`0\le q\le a_j`$.

**Lemma 3.2 (average, [CHX]).** Let $`u`$ be uniformly distributed on the unit sphere of $`\mathbb R^d`$, $`d\ge 2`$. Then $`\mathbb E\ t_i=1/d`$ and $`\mathbb E\ H_{ij}=\kappa(x_i,x_j)/d`$.

*Proof.* The first formula is clear. If $`x_i=x_j`$, then $`H_{ij}=t_i`$ and $`\kappa=1`$. Let the lines be different and let $`\theta\in(0,\pi/2]`$ be their angle. $`H_{ij}`$ depends only on the projection $`v`$ of $`u`$ to the plane of the two lines. It is homogeneous of degree $`2`$ in $`v`$. The direction of $`v`$ is uniform and independent of $`|v|`$, and $`\mathbb E|v|^2=2/d`$. So we need the mean of $`H_{ij}`$ over unit vectors $`v`$ in the plane. The two lines divide the directions modulo $`\pi`$ into an arc of length $`\theta`$ and an arc of length $`\pi-\theta`$.

In the first arc $`v`$ makes angles $`\alpha`$ and $`\theta-\alpha`$ with the turned vectors $`x_i,x_j`$, and their product is $`\cos\theta`$. The pair is free (or $`\theta=\pi/2`$), $`L_{ij}=1`$, and $`H_{ij}=\cos^2\alpha+\cos^2(\theta-\alpha)-1=\cos\theta\cos(2\alpha-\theta)`$. The integral over $`\alpha\in[0,\theta]`$ is $`\cos\theta\sin\theta`$.

In the second arc let $`s`$ be the angle between $`v`$ and the nearer line. If $`s+\theta\le\pi/2`$, then the nearer line covers the other one and $`H_{ij}=\cos^2(s+\theta)`$. If $`s+\theta\gt\pi/2`$, the turned vectors have a product $`\le 0`$ and $`H_{ij}=0`$. The two sides together give $`2\int_\theta^{\pi/2}\cos^2 s\ ds=\frac\pi2-\theta-\sin\theta\cos\theta`$.

The sum is $`\frac\pi2-\theta=\frac\pi2\kappa`$. So the mean over the directions, an interval of length $`\pi`$, is $`\kappa/2`$, and $`\mathbb E\ H_{ij}=\frac2d\cdot\frac\kappa2`$. ∎

**Proof of Theorem 3 from Theorem 3.1.** For $`N\le 4`$ we have $`T_4(N)=0`$. Take the average of $`F_1(V)\le|u|^2`$ (Lemma 3.3 below) over the unit sphere of $`\mathbb R^4`$: $`\frac N4-\frac{\kappa(V)}4\le 1`$, so $`\kappa(V)\ge N-4`$. For $`4\le N\le 8`$ this is $`T_4(N)`$. The average of $`F_2(V)\le 3|u|^2`$ is $`\frac{2N}4-\frac{\kappa(V)}4\le 3`$, so

```math
\kappa(V)\ \ge\ 2N-12 .
```

For $`8\le N\le 12`$ this is $`T_4(N)`$: for $`N=8+r`$, $`0\le r\le 3`$, we have $`T_4(N)=4+2r`$, and $`T_4(12)=12`$. ∎

**Corollary 3.2a (at most $`2d`$ lines, every dimension).** Let $`d\ge 2`$ and $`N\le 2d`$. Then $`\kappa(V)\ge T_d(N)`$ for all $`N`$ lines $`V`$ in $`\mathbb R^d`$, repetitions allowed.

*Proof.* For $`N\le d`$ we have $`T_d(N)=0`$. Let $`d\le N\le 2d`$. The definitions of $`t_i`$, $`H_{ij}`$ and $`F_1`$ and the proof of $`F_1(V)\le|u|^2`$ (Lemma 3.3) make sense word for word in $`\mathbb R^d`$. By Lemma 3.2 the average of $`F_1(V)\le|u|^2`$ over the unit sphere of $`\mathbb R^d`$ is $`\frac Nd-\frac{\kappa(V)}d\le 1`$, so $`\kappa(V)\ge N-d`$. This is $`T_d(N)`$: for $`N=d+r`$ with $`0\le r\lt d`$ there are $`r`$ pairs of equal lines, and $`T_d(2d)=d`$. ∎

For Theorem 3 it remains to prove Theorem 3.1.

## 3.2 Cone values

Sets of lines are sets of indices; equal lines are allowed. We write $`S+c`$ and $`S-c`$ for $`S\cup\lbrace c\rbrace`$ and $`S\setminus\lbrace c\rbrace`$. For a set $`S`$ of lines let

```math
L_S=\max_{b_i\ge 0}\Bigl[2\sum_{i\in S}a_ib_i-\sum_{i\in S}b_i^2-2\sum_{i\lt j,\ i,j\in S}c_{ij}^+b_ib_j\Bigr],\qquad E_S=L_S-F_1(S).\qquad\text{(3.4)}
```

We call $`L_S`$ the *cone value* of $`S`$. For fixed other coefficients the best $`b_i`$ is $`(a_i-\sum_jc_{ij}^+b_j)^+`$. So there is a maximizer with $`0\le b_i\le a_i`$. Further:

* $`L_\emptyset=0`$, $`L_{\lbrace i\rbrace}=t_i`$, $`L_{\lbrace i,j\rbrace}=L_{ij}=t_i+t_j-H_{ij}`$. So $`E_S=0`$ if $`|S|\le 2`$.
* $`L_S\le L_{S'}`$ for $`S\subset S'`$.
* $`L_S\le L=|u|^2`$. For $`y=\sum b_ix_i`$ the bracket is at most $`2u\cdot y-|y|^2\le|u|^2`$.

**Lemma 3.3 (one more line).** Let $`S`$ be a set of lines and $`c`$ a further line. Then

```math
L_{S+c}\ \ge\ L_S+t_c-\sum_{r\in S}H_{rc},\qquad\text{that is}\qquad E_{S+c}\ge E_S .\qquad\text{(3.5)}
```

Hence $`E_S\ge 0`$ for all $`S`$, that is, $`F_1(S)\le L_S\le|u|^2`$.

*Proof.* The two forms agree because $`F_1(S+c)=F_1(S)+t_c-\sum_rH_{rc}`$. Let $`b`$ be a maximizer for $`S`$ with $`0\le b_r\le a_r`$. For $`r\in S`$ let $`(p_r,e_r)`$ be a minimizer in $`H_{rc}=(a_r-p_r)^2+(a_c-e_r)^2+2c_{rc}^+p_re_r`$ with $`0\le p_r\le a_r`$, $`0\le e_r\le a_c`$. Put $`e=\min_re_r`$ (and $`e=a_c`$ if $`S`$ is empty) and $`b_r'=\min(b_r,p_r)`$. We use the coefficients $`b'`$ on $`S`$ and $`e`$ at $`c`$ in $`L_{S+c}`$.

Write $`2a_rb_r-b_r^2=t_r-(a_r-b_r)^2`$. When we pass from $`b`$ to $`b'`$, the mutual terms $`-2c^+b_rb_s`$ do not get smaller, and the square of $`r`$ grows by at most $`(a_r-p_r)^2`$. So the value on $`S`$ is at least $`L_S-\sum_r(a_r-p_r)^2`$. The new line adds $`t_c-(a_c-e)^2-2\sum_rc_{rc}^+b_r'e`$. Here $`(a_c-e)^2\le\sum_r(a_c-e_r)^2`$, because $`e`$ is one of the $`e_r`$ (or $`e=a_c`$), and $`b_r'e\le p_re_r`$. Together this is (3.5). Now $`E_S\ge 0`$ follows from $`E_\emptyset=0`$ by adding the lines one at a time. ∎

**Lemma 3.4 (equality).** Let $`F_1(S)=|u|^2`$. Then every line of $`S`$ belongs to at most one free pair of $`S`$.

*Proof.* Let $`|S|\ge 2`$. For $`i\ne j`$ let $`(p_{ij},p_{ji})`$ be a minimizer in $`H_{ij}`$ with $`0\le p_{ij}\le a_i`$, and $`b_i=\min_jp_{ij}`$. Then

```math
\sum_{i\lt j}H_{ij}=\sum_i\sum_{j\ne i}(a_i-p_{ij})^2+2\sum_{i\lt j}c_{ij}^+p_{ij}p_{ji}\ \ge\ \sum_i(a_i-b_i)^2+2\sum_{i\lt j}c_{ij}^+b_ib_j .
```

So $`F_1(S)\le 2\sum a_ib_i-\sum b_i^2-2\sum c_{ij}^+b_ib_j\le L_S\le|u|^2`$. In case of equality at most one of the squares $`(a_i-p_{ij})^2`$, $`j\ne i`$, is different from $`0`$ for each $`i`$. For a free pair $`a_i-p_{ij}=c_{ij}b_{ji}\gt 0`$. ∎

## 3.3 Families of cells

Let $`R`$ be a set of lines none of which covers another one. A *family* for $`R`$ is a list $`S_1,\dots,S_m`$ ($`m\ge 1`$) of subsets of $`R`$, called *cells*. The family is *good* if

```math
F_2(R)\ \le\ \sum_{k=1}^mL_{S_k}+(3-m)|u|^2 .\qquad\text{(3.6)}
```

As $`L_S\le|u|^2`$, a good family gives $`F_2(R)\le 3|u|^2`$. It also leaves room for covered lines and for further lines, as the next two lemmas show.

**Covered lines.** Let $`V`$ be a set in which every line is covered by at most one other line. The lines covered by nobody are the *roots*. A covered line is a *child* of the line that covers it, its *parent*. The parent can be a root or a covered line. Two roots form a free pair or have $`c_{ij}\le 0`$. A root with children is called a *parent root*.

**Lemma 3.5 (children).** Let $`R`$ be the set of roots of $`V`$ and $`S_1,\dots,S_m`$ a good family for $`R`$. Suppose every covered line $`c`$ gets a number $`k(c)\in\lbrace 1,\dots,m\rbrace`$ such that

* the parent of $`c`$ is not in $`S_{k(c)}`$ if it is a root,
* $`k(c)\ne k(c')`$ if the parent of $`c`$ is the covered line $`c'`$.

Then $`F_2(V)\le 3|u|^2`$. Such numbers exist if every parent root is missing in at least one cell and, in addition, $`m\ge 2`$ or all parents are roots.

*Proof.* Put every covered line $`c`$ into the cell with number $`k(c)`$, one line after the other. Let $`S_k'`$ be the enlarged cells. By Lemma 3.3

```math
\sum_kL_{S_k'}\ \ge\ \sum_kL_{S_k}+\sum_ct_c-\sum^{\ast}H ,
```

where $`\sum^\ast`$ runs over the pairs with at least one covered line that lie together in an enlarged cell. Every covered line is in only one cell. So each pair occurs at most once, and a pair child and parent does not occur. On the other hand $`H_{cg}=t_c`$ if $`g`$ is the parent of $`c`$, and every covered line has one parent. So

```math
F_2(V)-F_2(R)=2\sum_ct_c-\sum_{\text{pairs with a covered line}}H=\sum_ct_c-\sum_{\text{those pairs, not child and parent}}H .
```

Hence $`F_2(V)\le\sum_kL_{S_k'}+(3-m)|u|^2\le 3|u|^2`$. The numbers $`k(c)`$ are chosen from the roots downward. ∎

**Lemma 3.6 (further lines).** Let $`S_1,\dots,S_m`$ be a good family for $`Q`$ and let $`Z`$ be a set of further lines, such that no line of $`Q\cup Z`$ covers another one. Suppose every $`z\in Z`$ is added to two different cells (two numbers $`k`$) such that

* every $`q\in Q`$ that is acute to $`z`$ is in at most one of these two cells,
* two acute lines of $`Z`$ have at most one cell in common.

Then the enlarged family is good for $`Q\cup Z`$.

*Proof.* Add the lines one after the other. By Lemma 3.3 the sum of the cone values grows by at least $`2\sum_{z\in Z}t_z`$ minus the pair costs of all pairs with a line of $`Z`$, each acute pair counted at most once. Pairs that are not acute cost nothing. So the sum grows by at least $`F_2(Q\cup Z)-F_2(Q)`$. ∎

**Partitions.** Let $`K_1,\dots,K_m`$, $`m\ge 3`$, be a partition of $`R`$ into classes (empty classes are allowed). Its cells are $`R\setminus K_1,\dots,R\setminus K_m`$.

**Lemma 3.7.** We have

```math
F_2(R)=\sum_{j=1}^mF_1(R\setminus K_j)-(m-3)F_1(R)+\sum_{\text{pairs inside classes}}H .
```

So the family of the cells is good if and only if

```math
\sum_{j=1}^mE_{R\setminus K_j}\ \ge\ (m-3)\bigl(|u|^2-F_1(R)\bigr)+\sum_{\text{pairs inside classes}}H .\qquad\text{(3.7)}
```

*Proof.* A line is in $`m-1`$ cells, and $`m-1-(m-3)=2`$. A pair from different classes is in $`m-2`$ cells, and $`m-2-(m-3)=1`$. A pair inside a class is in $`m-1`$ cells, which gives $`-2H+H=-H`$. Now insert $`F_1=L_S-E_S`$. ∎

We call the partition *good* if (3.7) holds. Every line of $`R`$ is missing in one cell of a partition. So Lemma 3.5 applies to every good partition of the roots, for any number of covered lines. Lemma 3.6 applies as follows.

**Corollary 3.8.** Let $`K_1,\dots,K_m`$ be a good partition of $`Q`$ and $`z`$ a further line that has at most two acute partners in $`Q`$, and such that no line of $`Q+z`$ covers another one. Then $`z`$ can be added to two cells such that the family is good for $`Q+z`$. Every line of $`Q+z`$ is missing in at least one cell.

*Proof.* The cells with numbers $`j`$ and $`k`$ can be used if the acute partners of $`z`$ are in $`K_j\cup K_k`$. As $`z`$ has at most two partners and $`m\ge 3`$, there are such $`j\ne k`$, and $`z`$ is missing in a third cell. ∎

**Lemma 3.9 (three colors).** Let every line of $`V`$ be covered by at most one other line. If the roots can be colored with three colors such that $`c_{ij}\le 0`$ for two roots of equal color, then $`F_2(V)\le 3|u|^2`$.

*Proof.* The three color classes form a partition with $`m=3`$ and pair costs $`0`$ inside the classes. So (3.7) holds, because $`E\ge 0`$. Use Lemma 3.5. ∎

## 3.4 A smallest counterexample

Suppose Theorem 3.1 is false. **Let $`n`$ be the smallest number of lines for which it fails.** The quotient $`F_2(V)/|u|^2`$ is a continuous function on the compact set of all $`(V,u)`$ with $`|u|=1`$ and $`n`$ lines; where $`a_i=0`$ this follows from $`0\le H_{ij}\le t_i`$. So it has a maximum $`\lambda=3+\varepsilon`$ with $`\varepsilon\gt 0`$. **We fix $`(V,u)`$ with $`|u|=1`$ where this maximum is attained.** The *acute graph* joins two roots if they are acute.

**Lemma 3.10.** (1) $`2t_i-\sum_{j\ne i}H_{ij}\ge\varepsilon`$ for every $`i`$. So all $`a_i\gt 0`$, and every line is covered by at most one other line.

(2) The acute graph is not 3-colorable. In particular there are $`r\ge 4`$ roots.

(3) $`\varepsilon\lt 2/n`$.

(4) $`n+r\le 12+4\varepsilon`$.

(5) $`r=4`$ and $`n\le 8`$, or $`r=5`$ and $`n\le 7`$, or $`r=6`$ and $`n=6`$.

*Proof.* (1) The left side is $`F_2(V)`$ minus the value without the line $`i`$, and this value is at most $`3`$. If two lines covered $`i`$, then $`\sum_jH_{ij}\ge 2t_i`$.

(2) This is Lemma 3.9.

(3) The sum of (1) over $`i`$ is $`n\varepsilon\le 2T(V)-2H(V)=2F_1(V)\le 2`$. If $`n\varepsilon=2`$, then $`F_1(V)=1=|u|^2`$. By Lemma 3.4 every root has at most one acute partner among the roots, since acute pairs of roots are free. Such a graph is 2-colorable, against (2).

(4) We keep $`V`$ and vary $`u`$. For $`w`$ near $`u`$ all products $`w\cdot x_i`$ are positive. If $`c_{ij}\le 0`$, then $`H_{ij}(w)=0`$. If the pair is free for $`u`$, then $`H_{ij}(w)=(w\cdot x_i)^2+(w\cdot x_j)^2-|P_{ij}w|^2`$. If $`j`$ covers $`i`$, then $`H_{ij}(w)=(w\cdot x_i)^2`$, except in the border case $`a_i=c_{ij}a_j`$, $`c_{ij}\lt 1`$, where by (3.3)

```math
H_{ij}(w)=(w\cdot x_i)^2-\bigl((w\cdot z_{ij})^+\bigr)^2,\qquad z_{ij}=\frac{x_i-c_{ij}x_j}{\sqrt{1-c_{ij}^2}},\quad z_{ij}\cdot u=0 .
```

So near the ray of $`u`$ we have $`F_2(w)=q(w)+\sum((w\cdot z_{ij})^+)^2`$ with a quadratic form $`q`$ and a sum over the border pairs. The trace of $`q`$ is $`2n`$ minus $`1`$ for each covering pair; a free pair contributes $`1+1-2=0`$. By (1) the number of covering pairs is the number $`n-r`$ of covered lines. So $`\mathrm{tr}\ q=n+r`$.

Let $`v\perp u`$ be a unit vector and $`s\gt 0`$ small. Add the inequality $`F_2(\cos s\ u\pm\sin s\ v)\le\lambda`$ for both signs. As $`q(u)=\lambda`$, this gives $`2\lambda\cos^2s+\sin^2s\ \bigl[2q(v)+\sum(v\cdot z_{ij})^2\bigr]\le 2\lambda`$. So $`q(v)+\frac12\sum(v\cdot z_{ij})^2\le\lambda`$. For $`v=u`$ this holds with equality. The sum over an orthonormal basis of $`\mathbb R^4`$ that contains $`u`$ is $`n+r+\frac12\cdot(\text{number of border pairs})\le 4\lambda=12+4\varepsilon`$.

(5) By (3) and (4) $`n+r\lt 12+8/n`$. With $`r\ge 1`$ this gives $`n\le 11`$. With $`r\ge 4`$ it gives $`n\lt 8+8/n`$, so $`n\le 8`$. For $`n=8`$ we get $`r\lt 5`$, for $`n=7`$ we get $`r\lt 5+8/7`$, so $`r\le 6`$. For $`n\le 6`$ we have $`r\le n`$. It remains to exclude $`n=7`$, $`r=6`$.

In this case let $`c`$ be the covered line, $`p`$ its parent and $`Q`$ the set of the five other roots. Let $`A_k(g)`$ be the average of $`F_1(S+g)`$ over all $`S\subset Q`$ with $`|S|=k`$. Then

```math
F_2(V)=\tfrac14F_2(V-c)+\tfrac1{10}\sum_{j\in Q}F_2(V-j)+\tfrac14\bigl[A_3(p)+A_4(p)+A_3(c)+A_4(c)\bigr]-\tfrac14\sum_{j\in Q}H_{cj} .\qquad\text{(3.8)}
```

To check this, compare coefficients; $`j,k`$ denote lines of $`Q`$. For $`t_p`$: $`\frac24+\frac{10}{10}+\frac24=2`$. For $`t_j`$: $`\frac24+\frac{4\cdot 2}{10}+\frac14\cdot 2\cdot(\frac35+\frac45)=2`$. For $`-H_{pj}`$: $`\frac14+\frac4{10}+\frac14(\frac35+\frac45)=1`$. For $`-H_{cj}`$: $`\frac4{10}+\frac14(\frac35+\frac45)+\frac14=1`$. For $`-H_{jk}`$: $`\frac14+\frac3{10}+\frac14\cdot 2\cdot(\frac3{10}+\frac35)=1`$. For $`t_c`$ and $`H_{pc}`$ we use $`H_{pc}=t_c`$: the left side has $`2t_c-H_{pc}=t_c`$, the right side has $`(\frac{10}{10}+\frac24)t_c-\frac5{10}H_{pc}=t_c`$.

By the choice of $`n`$ and by Lemma 3.3 the right side is at most $`\frac34+\frac{15}{10}+1=\frac{13}4`$. By (4) $`13\le 4\lambda`$. So there is equality everywhere, and $`F_1(S+p)=1`$ for all $`S\subset Q`$ with $`|S|=4`$. Any three roots lie in one of these sets $`S+p`$. By Lemma 3.4 no root has two acute partners, against (2). ∎

**Lemma 3.11 (graphs).** If $`r=4`$, then the four roots are pairwise acute. If $`r=5`$, then one of the following holds:

(i) four roots are pairwise acute and the fifth has at most two acute partners among them;

(ii) exactly one pair of roots is not acute;

(iii) all five roots are pairwise acute.

*Proof.* For $`r=4`$ a pair that is not acute gives a 3-coloring. Let $`r=5`$ and let $`N`$ be the graph of the pairs that are not acute. If $`N`$ had two disjoint edges or a triangle, there would be a 3-coloring. So any two edges of $`N`$ meet and $`N`$ has no triangle. Then all edges have a common point $`z`$. The four others are pairwise acute, and $`z`$ has $`4-|N|`$ acute partners. ∎

## 3.5 Three lines

**Pivot notation.** Let $`p,r`$ be a free pair. Put

```math
X^p_r=\frac{c_{pr}b_{rp}}{a_p},\qquad Y^p_r=t_pX^p_r=c_{pr}a_pb_{rp} .\qquad\text{(3.9)}
```

As $`c_{pr}b_{rp}=a_p-b_{pr}`$, we have $`0\lt X^p_r\lt 1`$. For a set $`T`$ of lines that form free pairs with $`p`$ the *X-sum* of $`T`$ at $`p`$ is $`\sum_{r\in T}X^p_r`$. We say that $`p`$ *beats* $`\lbrace r,s\rbrace`$ if $`c_{rs}\le c_{pr}c_{ps}`$. This means that the projections of $`x_r`$ and $`x_s`$ to the space orthogonal to $`x_p`$ are not acute.

If $`p`$ is fixed as the pivot, we scale $`u`$ such that $`a_p=1`$. This is allowed, because all our inequalities are homogeneous of degree $`2`$ in $`u`$. We then write $`c_r=c_{pr}`$, $`q_r=c_r^2`$, $`B_r=b_{rp}`$, $`X_r=X^p_r=c_rB_r`$. From (3.2) and (3.3):

```math
a_r=c_r+(1-q_r)B_r,\quad c_ra_r=1-(1-q_r)(1-X_r),\quad t_r-H_{pr}=(1-q_r)B_r^2,\quad H_{pr}=1-(1-q_r)(1-X_r)^2 .\qquad\text{(3.10)}
```

**Projection along the pivot.** Let $`T`$ be a set of lines without $`p`$ such that all pairs of $`T+p`$ are free. Let $`x_r'=(x_r-c_rx_p)/\sqrt{1-q_r}`$ be the projected lines and $`u'=u-x_p`$ the projected vector. A prime marks the quantities of the projected set. So

```math
a_r'=\sqrt{1-q_r}\ B_r\gt 0,\quad t_r'=t_r-H_{pr},\quad |u'|^2=|u|^2-1,\quad K_{rs}:=H_{rs}-H_{rs}' .
```

The pair $`r,s`$ has $`c_{rs}'\le 0`$ if and only if $`p`$ beats $`\lbrace r,s\rbrace`$. For $`b\ge 0`$ on $`T`$ let

```math
G(b)=\sum_{r\in T}(1-q_r)(2B_rb_r-b_r^2)-2\sum_{r\lt s}(c_{rs}-c_rc_s)b_rb_s .
```

This is $`2u'\cdot y'-|y'|^2`$ for the projection $`y'`$ of $`y=\sum b_rx_r`$. If $`y=\beta x_p+\sum b_rx_r`$, then $`2u\cdot y-|y|^2=1-(1-\beta-\sum c_rb_r)^2+G(b)`$. All products in $`T+p`$ are positive, so the maximum over $`\beta\ge 0`$ and $`b\ge 0`$ is

```math
L_{T+p}=\max_{b\ge 0}\Bigl[1+G(b)-\Bigl(\bigl(\textstyle\sum c_rb_r-1\bigr)^+\Bigr)^2\Bigr] .\qquad\text{(3.11)}
```

Further $`F_1(T+p)=1+\sum_{r}(t_r-H_{pr})-\sum_{r\lt s}H_{rs}`$, that is,

```math
F_1(T+p)=1+F_1'(T)-\sum_{r\lt s}K_{rs} .\qquad\text{(3.12)}
```

**Lemma 3.12.** Let $`p,r,s`$ be pairwise free. Let $`h_{rs}`$ be the pair cost (3.1) of $`a_r,a_s`$ with the product $`c_{pr}c_{ps}`$ in place of $`c_{rs}`$.

(a) If $`p`$ beats $`\lbrace r,s\rbrace`$ and $`X^p_r+X^p_s\le 1`$, then $`E_{prs}\ge H_{rs}`$.

(b) If $`c_{rs}\ge c_{pr}c_{ps}`$ and $`X^p_r+X^p_s\le 1`$, then $`E_{prs}\ge h_{rs}`$.

(c) If $`p`$ does not beat $`\lbrace r,s\rbrace`$, then $`E_{prs}\le K_{rs}`$.

*Proof.* Scale $`a_p=1`$.

(a) Take $`b=(B_r,B_s)`$ in (3.11). Then $`\sum c_ib_i=X_r+X_s\le 1`$ and $`G(b)\ge t_r'+t_s'`$, because $`c_{rs}-c_rc_s\le 0`$. So $`L_{prs}\ge 1+t_r'+t_s'=F_1(\lbrace p,r,s\rbrace)+H_{rs}`$.

(c) By (3.11) $`L_{prs}\le 1+L_{rs}'`$, and $`L_{rs}'=F_1'(\lbrace r,s\rbrace)`$. Now use (3.12).

(b) Let $`c_r\le c_s`$. We keep $`a_r,a_s,c_r,c_s`$ and replace the product of $`r`$ and $`s`$ by a variable $`c`$ in the interval $`[c_rc_s,c_{rs}]`$. Let $`L_2(c)`$ and $`L_3(c)`$ be the cone values (3.4) of $`\lbrace r,s\rbrace`$ and $`\lbrace p,r,s\rbrace`$ with this product, and $`d(c)=L_3(c)-L_2(c)`$. The pair $`r,s`$ is free for all these $`c`$. For $`c=c_{rs}`$ we have $`E_{prs}=d(c_{rs})-1+H_{pr}+H_{ps}`$. So we have to show

```math
d(c_{rs})\ \ge\ 1-H_{pr}-H_{ps}+h_{rs} .
```

*Step 1.* This holds for $`c=c_rc_s`$ in place of $`c_{rs}`$. By the computation in (a) $`L_3(c_rc_s)\ge 1+t_r'+t_s'`$, and $`L_2(c_rc_s)=t_r+t_s-h_{rs}`$.

*Step 2.* Let $`c^\ast=c_r/c_s`$. Then $`c_rc_s\le c^\ast\le 1`$. We show that $`d`$ does not decrease for $`c\le\min(c^\ast,c_{rs})`$. $`L_2`$ and $`L_3`$ are maxima of affine functions of $`c`$. So they are convex, and wherever the derivatives exist they are $`-2b_rb_s`$ and $`-2\hat b_r\hat b_s`$, where $`b`$ and $`(\hat\beta,\hat b_r,\hat b_s)`$ are maximizers. We need $`\hat b_r\hat b_s\le b_rb_s`$. This is clear if $`\hat b_r\hat b_s=0`$. Otherwise $`(\hat b_r,\hat b_s)`$ is the inner maximizer for the pair with $`a_r-c_r\hat\beta`$, $`a_s-c_s\hat\beta`$ in place of $`a_r,a_s`$. So

```math
\hat b_r=b_r-\hat\beta\ \frac{c_r-cc_s}{1-c^2}\le b_r,\qquad\hat b_s=b_s-\hat\beta\ \frac{c_s-cc_r}{1-c^2}\le b_s ,
```

because $`c\le c_r/c_s\le 1\le c_s/c_r`$.

*Step 3.* Let $`c_{rs}\gt c^\ast`$. We show $`d(c)\ge d(c^\ast)`$ for $`c^\ast\lt c\lt c_{rs}`$; the end point follows by continuity. The Gram determinant $`1-c^2-c_r^2-c_s^2+2cc_rc_s`$ of $`r,s,p`$ is concave in $`c`$. At $`c^\ast`$ it is $`(1-c^{\ast 2})(1-c_s^2)\gt 0`$, at $`c_{rs}`$ it is $`\ge 0`$. So it is positive for $`c^\ast\le c\lt c_{rs}`$. Therefore there are independent unit vectors in $`\mathbb R^3`$ with these products, and a vector whose products with them are $`a_r,a_s,1`$. The cone value $`L_3(c)`$ is at most the squared length of this vector (the *span value*), with equality if there is a maximizer with three positive coefficients.

At $`c^\ast`$ the parts of $`x_r`$ and $`x_p`$ orthogonal to $`x_s`$ are orthogonal to each other, because $`c_r-c^\ast c_s=0`$. So the span value is $`L_2(c^\ast)+L_{ps}-t_s`$, and

```math
d(c^\ast)\le L_{ps}-t_s .
```

Now let $`c^\ast\lt c\lt c_{rs}`$ and let $`(\hat\beta,\hat b_r,\hat b_s)`$ be a maximizer in $`L_3(c)`$.

- $`\hat\beta\gt 0`$. Otherwise $`(\hat b_r,\hat b_s)`$ is the maximizer $`b`$ of $`L_2(c)`$, and optimality at $`p`$ gives $`1\le c_rb_r+c_sb_s\le c_s(cb_r+b_s)=c_sa_s`$ (we used $`c_r=c^\ast c_s\le cc_s`$). But $`c_sa_s\lt 1`$, because the pair $`p,s`$ is free.
- $`\hat b_r\gt 0`$. Otherwise $`(\hat\beta,\hat b_s)=(b_{ps},b_{sp})`$, and optimality at $`r`$ gives $`a_r\le c\ b_{sp}+c_rb_{ps}\le c(b_{sp}+c_sb_{ps})=ca_s`$. But the pair $`r,s`$ is free.
- If also $`\hat b_s\gt 0`$, then $`L_3(c)`$ is the span value. The parts of $`x_r`$ and $`x_p`$ orthogonal to $`x_s`$ have the product $`c_r-cc_s\le 0`$ and positive products with $`u`$. So the span value is at least $`t_s+(L_2(c)-t_s)+(L_{ps}-t_s)`$. [For unit vectors $`f,g`$ with $`f\cdot g=\sigma\le 0`$ and $`\alpha=u\cdot f\ge 0`$, $`\beta=u\cdot g\ge 0`$ the span value is $`(\alpha^2+\beta^2-2\sigma\alpha\beta)/(1-\sigma^2)\ge\alpha^2+\beta^2`$.] Hence $`d(c)\ge L_{ps}-t_s\ge d(c^\ast)`$.
- If $`\hat b_s=0`$, then $`L_3(c)=L_{pr}`$, and optimality at $`s`$ reads $`a_s\le c\ b_{rp}+c_sb_{pr}`$. This remains true for larger $`c`$, and then $`(b_{pr},b_{rp},0)`$ is still optimal. So the $`c`$ of this kind form an interval that ends at $`c_{rs}`$. On it $`d(c)=L_{pr}-L_2(c)`$ does not decrease. At its left end $`d\ge d(c^\ast)`$, by continuity and by the previous item (or because the left end is $`c^\ast`$).

So $`d(c_{rs})\ge d(c_rc_s)`$ in all cases. ∎

**Lemma 3.13 (an X-sum above $`1`$).** Let $`p,q,r,s`$ be pairwise free and $`X^p_r+X^p_s\gt 1`$. Suppose that each of the pairs $`\lbrace r,q\rbrace`$ and $`\lbrace s,q\rbrace`$ is not beaten by $`p`$ or has an X-sum $`\gt 1`$ at $`p`$. Then

```math
E_{pqr}+E_{pqs}\ \ge\ H_{pq} .
```

*Proof.* Scale $`a_p=1`$, and put $`k_i=1-X_i`$. By (3.10) $`c_ia_i=X_i+q_ik_i\ge X_i`$ and $`1-H_{pi}=(1-q_i)k_i^2\le k_i^2`$. For every $`i,j`$ we have $`L_{pij}\ge L_{ij}`$, so

```math
E_{pij}\ge L_{ij}-F_1(\lbrace p,i,j\rbrace)=H_{pi}+H_{pj}-1 .\qquad\text{(3.13)}
```

*Both X-sums with $`q`$ are $`\gt 1`$.* By (3.13) it is enough that $`H_{pq}+H_{pr}+H_{ps}\ge 2`$, that is $`\sum(1-H_{pi})\le 1`$. This sum is at most $`k_q^2+k_r^2+k_s^2`$ with $`k_i\ge 0`$ and $`k_i+k_j\lt 1`$ for all pairs. Let $`k_1`$ be the largest of the three numbers. If $`k_1\le\frac12`$, the sum is at most $`\frac34`$. If $`k_1\gt\frac12`$, it is at most $`k_1^2+2(1-k_1)^2\le 1`$.

*Exactly one of them is $`\gt 1`$,* say $`X_r+X_q\gt 1\ge X_s+X_q`$. By (3.13) $`E_{pqr}\ge H_{pq}+H_{pr}-1`$, and by Lemma 3.12(b) $`E_{pqs}\ge h_{qs}`$. So $`h_{qs}\ge 1-H_{pr}`$ is enough. As $`c_q,c_s\le 1`$,

```math
h_{qs}=\min_{b,e\ge 0}\bigl[(a_q-b)^2+(a_s-e)^2+2c_qc_sbe\bigr]\ge\min_{y,z\ge 0}\bigl[(c_qa_q-y)^2+(c_sa_s-z)^2+2yz\bigr]=\min(c_qa_q,c_sa_s)^2 ,
```

with $`y=c_qb`$, $`z=c_se`$. And $`c_qa_q\ge X_q\gt 1-X_r=k_r`$, $`c_sa_s\ge X_s\gt 1-X_r=k_r`$. So $`h_{qs}\ge k_r^2\ge 1-H_{pr}`$.

*Both are $`\le 1`$.* By Lemma 3.12(b) it is enough that $`h_{rq}+h_{sq}\ge H_{pq}`$. We write $`1,2,3`$ for $`r,s,q`$. Let $`(b_1,e_1)`$ and $`(b_2,e_2)`$ be minimizers in $`h_{13}`$ and $`h_{23}`$, where $`e_i`$ belongs to line $`3`$. Put $`e=\min(e_1,e_2)`$, $`D_i=a_i-b_i`$ and $`\sigma=c_1b_1+c_2b_2\ge 0`$. Then

```math
h_{13}+h_{23}\ \ge\ D_1^2+D_2^2+(a_3-e)^2+2c_3e\sigma ,
```

because $`e`$ is one of the $`e_i`$. For every $`\sigma'\ge 0`$ we have $`H_{p3}\le(1-\sigma')^2+(a_3-e)^2+2c_3e\sigma'`$. If $`\sigma\ge 1`$, take $`\sigma'=1`$. If $`\sigma\lt 1`$, take $`\sigma'=\sigma`$. Then it remains to show $`(1-\sigma)^2\le D_1^2+D_2^2`$.

For given $`e_i`$ the best $`b_i`$ is $`(a_i-c_ic_3e_i)^+`$, so $`0\le D_i\le c_ic_3e_i\le c_3a_3\lt 1`$. By (3.10) $`c_ia_i=1-(1-q_i)k_i`$. So

```math
1-\sigma=1-\sum_{i=1,2}c_i(a_i-D_i)=-1+\sum_{i=1,2}(1-q_i)k_i+\sum_{i=1,2}c_iD_i ,
```

and $`k_1+k_2\lt 1`$. If we increase the $`k_i`$ until $`k_1+k_2=1`$, the right side does not get smaller. Then it is $`\sum(c_iD_i-q_ik_i)`$, and $`\sum q_ik_i\ge\min(q_1,q_2)`$, say $`=q_1`$. So $`0\lt 1-\sigma\le D_2+c_1D_1-c_1^2\le D_2+\frac14D_1^2`$. Finally $`(D_2+\frac14D_1^2)^2=D_2^2+D_1^2(\frac12D_2+\frac1{16}D_1^2)\le D_1^2+D_2^2`$, since $`D_i\le 1`$. ∎

**Lemma 3.14.** Let $`p,q,r`$ be pairwise free and $`p`$ not beat $`\lbrace q,r\rbrace`$. Then $`E_{pqr}\ge X^p_r\ H_{pq}`$.

*Proof.* Scale $`a_p=1`$. Put $`x=X_q`$, $`z=X_r`$, $`x'=1-x`$, $`z'=1-z`$, all in $`(0,1)`$. For this proof let $`g=c_{pq}^2`$, $`K=c_{pr}^2`$. By (3.10) $`H_{pq}=1-(1-g)x'^2`$ and $`H_{pr}=1-(1-K)z'^2`$.

*Case $`x+z\ge 1`$.* By (3.13) $`E_{pqr}-zH_{pq}\ge z'H_{pq}-(1-H_{pr})\ge z'(1-x'^2)-z'^2=z'(z-x'^2)\ge 0`$, because $`z\ge x'\ge x'^2`$.

*Case $`x+z\le 1`$.* By Lemma 3.12(b) $`E_{pqr}\ge h`$, where $`h`$ is the pair cost of $`a_q,a_r`$ with the product $`c_{pq}c_{pr}`$. Put $`P=c_{pq}a_q=1-(1-g)x'`$ and $`S=c_{pr}a_r=1-(1-K)z'`$. Then $`g\lt P\lt 1`$ and $`K\lt S\lt 1`$. So $`P\gt gS`$ and $`S\gt KP`$; this says that the pair is free for the product $`c_{pq}c_{pr}`$. By (3.3) $`(1-gK)h=2PS-KP^2-gS^2`$. We show

```math
D(z)=2PS-KP^2-gS^2-(1-gK)zH_{pq}\ge 0\qquad(0\le z\le 1).
```

$`P`$ and $`H_{pq}`$ do not depend on $`z`$, and $`S=K+(1-K)z`$. So $`D`$ is concave in $`z`$, and we only need the end points. For $`z=0`$: $`S=K`$ and $`D=K\bigl[1-(1-P)^2-gK\bigr]\ge K\bigl[1-(1-g)^2-g\bigr]=Kg(1-g)\ge 0`$. For $`z=1`$: $`S=1`$ and $`D=2P-KP^2-g-(1-gK)H_{pq}`$. This is linear in $`K`$. For $`K=0`$ it is $`(1-g)(1-x')^2\ge 0`$. For $`K=1`$ it is $`1-(1-P)^2-g-(1-g)\bigl(1-(1-g)x'^2\bigr)=0`$. ∎

## 3.6 Four lines

**Proposition 3.15.** Let $`Q`$ be a set of four pairwise free lines in $`\mathbb R^4`$. Then at least one of the following seven partitions of $`Q`$ is good:

* the six partitions $`\lbrace k,l\rbrace,\lbrace i\rbrace,\lbrace j\rbrace`$ ("$`k,l`$ merged"); by (3.7) this partition is good if and only if

```math
E_{ikl}+E_{jkl}\ \ge\ H_{kl} ;\qquad\text{(3.14)}
```

* the partition into four single lines ("singles"); it is good if and only if

```math
\sum_{r\in Q}E_{Q-r}\ \ge\ |u|^2-F_1(Q) .\qquad\text{(3.15)}
```

Here $`\mathbb R^4`$ may be replaced by any space of smaller dimension, because this is a subspace.

*Proof.* **Case 1: some $`p`$ beats a pair $`\lbrace k,l\rbrace`$ whose X-sum at $`p`$ is $`\le 1`$.** By Lemma 3.12(a) $`E_{pkl}\ge H_{kl}`$, and (3.14) holds for $`k,l`$.

**Case 2: Case 1 does not occur, and $`X^p_r+X^p_s\gt 1`$ for some $`p,r,s`$.** Let $`q`$ be the fourth line. A pair with X-sum $`\le 1`$ at $`p`$ is not beaten by $`p`$. So Lemma 3.13 applies and gives (3.14) for the merged pair $`p,q`$.

**Case 3: all X-sums of pairs are $`\le 1`$, nobody beats anybody, and $`c_{kl}\le x+y`$ for some pair,** where $`x=c_{ki}c_{li}`$, $`y=c_{kj}c_{lj}`$. Let $`h(c)`$ be the pair cost of $`a_k,a_l`$ with the product $`c`$. It is a minimum of affine functions of $`c`$, so it is concave, and $`h(0)=0`$. It does not decrease. By Lemma 3.12(b) $`E_{ikl}+E_{jkl}\ge h(x)+h(y)\ge h(x+y)\ge h(c_{kl})=H_{kl}`$ (extend $`h`$ to all $`c\ge 0`$ by the same formula (3.1)).

**Case 4: all X-sums of pairs are $`\le 1`$, and $`c_{kl}\gt c_{ki}c_{li}+c_{kj}c_{lj}`$ for all six pairs.** We show (3.15). First let the four lines be linearly independent. Let $`G`$ be their Gram matrix, $`M=G^{-1}`$ and $`\beta=Ma`$, so that $`u=\sum\beta_ix_i`$. **Here we use the dimension: four independent lines span $`\mathbb R^4`$.** So $`|u|^2=a^TMa`$.

*(4a) $`M_{kl}\lt 0`$ for $`k\ne l`$.* The parts of $`x_k`$ and $`x_l`$ orthogonal to $`x_i,x_j`$ have the product $`\bigl[c_{kl}(1-c_{ij}^2)-x-y+c_{ij}z\bigr]/(1-c_{ij}^2)`$ with $`x,y`$ as above and $`z=c_{ki}c_{lj}+c_{kj}c_{li}`$. $`M_{kl}`$ has the opposite sign. By assumption $`c_{ki}\gt c_{kj}c_{ij}`$, $`c_{kj}\gt c_{ki}c_{ij}`$, $`c_{li}\gt c_{lj}c_{ij}`$ and $`c_{lj}\gt c_{li}c_{ij}`$. This gives $`z\ge 2c_{ij}y`$ and $`z\ge 2c_{ij}x`$, so $`z\ge c_{ij}(x+y)`$. The bracket is at least $`(1-c_{ij}^2)(c_{kl}-x-y)\gt 0`$.

*(4b) For a triple $`\lbrace i,k,l\rbrace`$ the projection of $`u`$ to its span is $`b_ix_i+b_kx_k+b_lx_l`$ with all coefficients $`\ge 0`$. So $`L_{ikl}`$ is the squared length of this projection.* Project along $`x_i`$. With $`a_k'=a_k-c_{ik}a_i\gt 0`$, $`a_l'=a_l-c_{il}a_i\gt 0`$ and $`c'=c_{kl}-c_{ik}c_{il}\gt 0`$ we have $`a_k'=(1-c_{ik}^2)b_k+c'b_l`$ and the same for $`l`$. So $`b_k`$ and $`b_l`$ are not both $`\le 0`$. This holds for each two of the three lines. So at most one coefficient is negative. Suppose $`b_i\lt 0`$. Then $`b_k,b_l\gt 0`$, so $`b_k\le a_k'/(1-c_{ik}^2)=b_{ki}`$ (the number from (3.2)), and in the same way $`b_l\le b_{li}`$. So $`b_i=a_i-c_{ik}b_k-c_{il}b_l\ge a_i(1-X^i_k-X^i_l)\ge 0`$, a contradiction.

*(4c) A formula for the slack.* For $`D\subset Q`$ let $`M_D`$ and $`\beta_D`$ be the parts of $`M`$ and $`\beta`$ that belong to $`D`$. Let $`d_i=\sum_jM_{ij}x_j`$ be the dual vectors, so that $`d_i\cdot x_j=1`$ for $`i=j`$ and $`0`$ otherwise. The orthogonal complement of the span of $`Q\setminus D`$ is spanned by the $`d_i`$, $`i\in D`$, and $`d_i\cdot d_j=M_{ij}`$, $`u\cdot d_i=\beta_i`$. So the squared length of the projection of $`u`$ to the span of $`Q\setminus D`$ is $`|u|^2-N_D`$ with $`N_D=\beta_D^TM_D^{-1}\beta_D`$. For $`|D|\ge 1`$ this is $`L_{Q\setminus D}`$, by (4b) and because pairs are free. For $`D=\emptyset`$ it is $`|u|^2`$. As $`F_2(Q)=\sum_{i\lt j}L_{ij}-\sum_it_i`$, the singles are good if and only if

```math
I:=\sum_{r}L_{Q-r}-|u|^2-\sum_{i\lt j}L_{ij}+\sum_iL_{\lbrace i\rbrace}\ \ge\ 0,\qquad\text{and}\qquad I=\sum_{D\subset Q}(-1)^{|D|}N_D ,
```

because $`\sum_D(-1)^{|D|}|u|^2=0`$ (the term $`D=Q`$ belongs to the empty cell, whose cone value is $`0`$).

Write $`M_D=\Delta-P`$ with the diagonal part $`\Delta`$. By (4a) all entries of $`P`$ are $`\ge 0`$. The matrix $`\Delta^{-1/2}M_D\Delta^{-1/2}=1-\Delta^{-1/2}P\Delta^{-1/2}`$ is positive definite, so all eigenvalues of the symmetric matrix $`\Delta^{-1/2}P\Delta^{-1/2}\ge 0`$ are $`\lt 1`$. For a symmetric matrix with entries $`\ge 0`$ the spectral radius is an eigenvalue (in $`z^TAz`$ replace the entries of an eigenvector $`z`$ by their absolute values), so it is $`\lt 1`$. So $`M_D^{-1}=\sum_{m\ge 0}\Delta^{-1}(P\Delta^{-1})^m`$ converges absolutely. This says: $`N_D`$ is the sum of $`\beta_e\beta_f\ w(W)`$ over all walks $`W`$ inside $`D`$, where $`e,f`$ are the first and the last point, neighbors in the walk are different, and the weight $`w(W)\gt 0`$ is the product of $`1/M_{ii}`$ over all points and of $`|M_{ij}|`$ over all steps of the walk. A walk whose points form the set $`W_0`$ is counted in $`I`$ with the factor $`\sum_{D\supset W_0}(-1)^{|D|}`$. This is $`0`$ for $`W_0\ne Q`$ and $`1`$ for $`W_0=Q`$. Hence

```math
I=\sum_{\text{walks through all four lines}}\beta_{\text{first}}\ \beta_{\text{last}}\ w(W) .
```

*(4d) $`I\ge 0`$.* If all $`\beta_i\ge 0`$, this is clear. Let one of them be negative, say $`\beta_4\lt 0`$. In the projection of $`u`$ to the span of $`Q-j`$, $`j\in\lbrace 1,2,3\rbrace`$, the coefficient of $`x_4`$ is $`\beta_4+\beta_j|M_{4j}|/M_{jj}`$. By (4b) it is $`\ge 0`$. So $`\beta_j\gt 0`$ and $`\beta_j|M_{4j}|/M_{jj}\ge|\beta_4|`$ for $`j=1,2,3`$. The walks with a negative value have exactly one end at $`4`$. Let $`W`$ be such a walk that starts at $`4`$ and ends at $`e\ne 4`$. The three walks $`jW`$, $`j=1,2,3`$, that start with $`j`$ and then follow $`W`$, have the values $`\beta_j(|M_{4j}|/M_{jj})\ w(W)\beta_e\ge|\text{value of }W|`$. We charge one third of $`|\text{value of }W|`$ to each of them. In the same way we treat walks that end at $`4`$ and start elsewhere, with the walks $`Wj`$. A charged walk has both ends different from $`4`$, so its value is $`\ge 0`$. It is charged at most once from its first step and at most once from its last step, so at most $`\frac23`$ of its value. All other walks have values $`\ge 0`$. So $`I\ge 0`$.

**Dependent lines.** Let the four lines be dependent. They are the limit of independent quadruples of unit vectors in $`\mathbb R^4`$. The strict inequalities $`c_{ij}\gt 0`$ and $`a_i\gt c_{ij}a_j`$ remain true near the limit. For each of these quadruples one of the seven inequalities (3.14), (3.15) holds, so one of them holds for infinitely many. Both sides are continuous in the lines, so it holds in the limit. ∎

[Next: sections 3.7 to 3.14](part3b_nine_to_eleven.md)
