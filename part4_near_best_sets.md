# Part 4. The best known sets with further lines, in every dimension and for every number of lines

[Homepage](README.md) · [Illustrated guide](ONE_PAGER.md) · [Full proof](part0_intro.md) · [Verify](VERIFY.md) · [History and credit](HISTORY.md)

Notation is that of the whole paper. Lines are given by unit vectors, and repetitions are allowed. $`\kappa(x,y)=\frac{2}{\pi}\arcsin|x\cdot y|`$, so $`1-\kappa(x,y)`$ is the angle between the two lines, measured in units of a right angle. This angle satisfies the triangle inequality. $`\kappa(V)`$ is the sum of $`\kappa`$ over all pairs $`i\lt j`$ of the list $`V=(x_1,\dots,x_N)`$. $`T_d(N)=d\ k(k-1)/2+rk`$ for $`N=dk+r`$, $`0\le r\lt d`$.

## 4.0 Statement

Let $`d\ge 2`$ and let $`\mathbb{R}^d=W_1\oplus\dots\oplus W_c`$ be an orthogonal sum of subspaces of any dimensions $`\ge 1`$. We call the $`W_s`$ the *parts*. An *orthonormal basis* of $`W_s`$ is here the list of its $`\dim W_s`$ lines. If $`\dim W_s=1`$, this is just the line $`W_s`$. If $`\dim W_s=2`$, it is a pair of orthogonal lines.

**Theorem 4.** Let $`V`$ consist of

* $`q_s\ge 0`$ orthonormal bases of $`W_s`$ for $`s=1,\dots,c`$ (arbitrary bases, repetitions allowed),
* $`m`$ further arbitrary lines.

Let $`q`$ be the smallest of the numbers $`q_1,\dots,q_c`$. If the $`m`$ further lines are all equal (in particular if $`m\le 1`$), or if $`q\ge\frac72(m-1)`$, then $`\kappa(V)\ge T_d(N)`$ with $`N=|V|`$.

The numbers $`q_s`$ need not be equal. If they are all equal to $`q`$, then the special part of $`V`$ consists of $`q`$ orthonormal bases of $`\mathbb{R}^d`$. If the bound is also known for the $`m`$ further lines alone, for example for $`m\le d`$, then a much simpler fact says more: orthonormal bases of $`\mathbb{R}^d`$ can always be added to a list for which the bound is known (Corollary 4.1). The simplest case with different numbers is one orthonormal basis whose $`d`$ lines have any multiplicities $`\ge\frac72(m-1)`$, together with $`m`$ arbitrary lines (Corollary 4.2).

Section 4.8 has a second result, Theorem 5. Two consequences, for every $`d`$ and $`N`$: $`\kappa(V)\ge T_d(N)`$ holds if $`V`$ consists of any lines inside mutually orthogonal planes, any numbers of copies of the lines orthogonal to all these planes and to each other, and one further line with any multiplicity (Corollary 4.6), and it holds if all lines of $`V`$ are spanned by vectors with coordinates $`\ge 0`$ in one orthonormal basis (Corollary 4.4). The proof needs only Lemma 1, Lemma 2 and Corollary 4.3.

**Idea.** We attach to an orthonormal basis $`F`$ a random partition of $`V`$ into at most $`d`$ classes. A partition of $`N`$ lines into at most $`d`$ classes has at least $`T_d(N)`$ pairs inside its classes. So it is enough to find $`F`$ such that the expected number of these pairs is at most $`\kappa(V)`$. For the pairs of the special part of $`V`$ this holds pair of bases by pair of bases. Together the further lines $`t_1,\dots,t_m`$ bring a surplus of at least $`q\ (S(t_1)+\dots+S(t_m))`$ with numbers $`S(t_i)\ge 0`$. A pair $`t,t'`$ of further lines can cost at most $`\frac72(S(t)+S(t'))`$.

## 4.1 Frames, crosses and lines in coordinate planes

A *frame* is an orthonormal basis $`F=(f_1,\dots,f_d)`$. For a line $`y`$ put $`y_b=y\cdot f_b`$, $`\kappa_b(y)=\kappa(y,f_b)=\frac{2}{\pi}\arcsin|y_b|`$, and

```math
S(y)=\sum_{b=1}^d\kappa_b(y)-1 .
```

Let $`a(x)=\frac{2}{\pi}\arcsin\sqrt{x}`$ on $`[0,1]`$. Then $`\kappa_b(y)=a(y_b^2)`$. We use these facts:

* $`a(0)=0`$, $`a(\frac12)=\frac12`$, and $`a(1-x)=1-a(x)`$.
* $`a'(x)=\frac{1}{\pi}(x(1-x))^{-1/2}`$. So $`a`$ is increasing, and it is strictly concave on $`[0,\frac12]`$.
* On $`[0,\frac12]`$ the function $`a`$ is subadditive: $`a(x+x')\le a(x)+a(x')`$ if $`x+x'\le\frac12`$, with equality only if $`x=0`$ or $`x'=0`$.

**Lemma 1.** $`S(y)\ge 0`$ for every line $`y`$ and every frame. Equality holds if and only if $`y`$ lies in a coordinate plane $`\mathrm{span}(f_i,f_j)`$ (for $`d=1`$ always).

*Proof.* Let $`x_b=y_b^2`$, so $`\sum x_b=1`$. First case: all $`x_b\le\frac12`$. By concavity $`a(x)\ge x`$ on $`[0,\frac12]`$, with equality only at $`0`$ and $`\frac12`$. So $`\sum a(x_b)\ge 1`$, with equality only if two of the $`x_b`$ are $`\frac12`$ and the others are $`0`$. Second case: some $`x_b`$, say $`x_1`$, is larger than $`\frac12`$. The others have the sum $`1-x_1\lt\frac12`$. By subadditivity $`\sum_{b\ge 2}a(x_b)\ge a(1-x_1)=1-a(x_1)`$, with equality iff at most one of the $`x_b`$, $`b\ge 2`$, is not $`0`$. In both cases equality means that at most two coordinates are not $`0`$. Conversely, $`a(x)+a(1-x)=1`$. ∎

**Crosses.** Let $`i\lt j`$. The lines through $`0`$ in the plane $`\mathrm{span}(f_i,f_j)`$ form a circle of length $`2`$ if a right angle has length $`1`$. We give $`f_i`$ the position $`0`$ and $`f_j`$ the position $`1`$ on this circle $`\mathbb{R}/2\mathbb{Z}`$. Let $`U_{ij}`$ be uniform in $`(0,1)`$. All $`U_{ij}`$ are independent. Let $`y`$ be a line in this plane. Its *cross label* is $`i`$ if the position of $`y`$ lies in the arc $`(U_{ij}-1,U_{ij})`$, and $`j`$ otherwise. The pair of orthogonal lines at the positions $`U_{ij}`$ and $`U_{ij}-1`$ is called the *cross* of the axes $`i,j`$. (The two end points of the arc play no role, they are hit with probability $`0`$.) The axis $`f_i`$ always has the label $`i`$, and $`f_j`$ always has the label $`j`$. So the cross label of an axis does not depend on the plane, and every line that lies in some coordinate plane has a well defined cross label $`L(y)`$.

**Lemma 2.** Let $`y`$ and $`z`$ be lines, each of them in some coordinate plane of $`F`$. Then $`\mathbb{P}(L(y)=b)=\kappa_b(y)`$ for every axis $`b`$, and $`\mathbb{P}(L(y)=L(z))\le\kappa(y,z)`$. If $`y`$ and $`z`$ lie in the same coordinate plane, then equality holds.

*Proof.* *Same plane.* Let $`\delta=1-\kappa(y,z)\in[0,1]`$. The positions of $`y`$ and $`z`$ on the circle of length $`2`$ have the distance $`\delta`$. The labels differ iff exactly one of the two opposite points $`U_{ij}`$, $`U_{ij}-1`$ lies on the shorter arc between the positions. This pair of points is a uniformly distributed pair of opposite points, and the arc has length $`\delta\le 1`$. So the probability is $`\delta`$. With $`z=f_i`$ and $`z=f_j`$ we get the first claim for $`b=i`$ and $`b=j`$. For the other axes both sides are $`0`$.

*Two planes with one common axis,* say $`y\in\mathrm{span}(f_1,f_2)`$ and $`z\in\mathrm{span}(f_1,f_3)`$. The labels agree only if both are $`1`$. The crosses of the two planes are independent. So $`\mathbb{P}(L(y)=L(z))=uv`$ with $`u=\kappa_1(y)`$, $`v=\kappa_1(z)`$. On the other side $`|y\cdot z|=|y_1z_1|=\sin\frac{\pi u}{2}\sin\frac{\pi v}{2}`$. So we have to show

```math
\sin\frac{\pi uv}{2}\le\sin\frac{\pi u}{2}\ \sin\frac{\pi v}{2}\qquad(0\le u,v\le 1).\qquad\text{(4.1)}
```

If $`u=0`$ or $`v=0`$, this is trivial. Let $`\ell(w)=\log\sin(\frac{\pi}{2}e^{-w})`$ for $`w\ge 0`$. Then $`\ell(0)=0`$ and $`\ell'(w)=-\eta\cot\eta`$ with $`\eta=\frac{\pi}{2}e^{-w}`$. The function $`\eta\cot\eta`$ is decreasing on $`(0,\pi)`$, because its derivative is $`(\sin\eta\cos\eta-\eta)/\sin^2\eta\le 0`$. And $`\eta`$ is decreasing in $`w`$. So $`\ell'`$ is decreasing, $`\ell`$ is concave with $`\ell(0)=0`$, and $`\ell(w+w')\le\ell(w)+\ell(w')`$. Take $`u=e^{-w}`$, $`v=e^{-w'}`$.

*Two planes without a common axis.* The labels are different. ∎

**Counting.** Suppose that every line of $`V`$ gets a random label from $`\lbrace 1,\dots,d\rbrace`$. The labels form a random partition of $`V`$ into at most $`d`$ classes. Let $`C`$ be the expected number of pairs $`i\lt j`$ with $`L(x_i)=L(x_j)`$. The number of pairs inside the classes is smallest if the class sizes differ by at most $`1`$ (otherwise move a line from a largest to a smallest class). So

```math
C\ge T_d(N).\qquad\text{(4.2)}
```

**Corollary 4.1 (adding bases).** Let $`W`$ be a list of lines of $`\mathbb{R}^d`$ with $`\kappa(W)\ge T_d(|W|)`$. If any number of orthonormal bases of $`\mathbb{R}^d`$ is added to $`W`$, then the bound also holds for the new list.

*Proof.* Let $`B`$ be one orthonormal basis. By Lemma 1 $`\sum_{z\in B}\kappa(y,z)\ge 1`$ for every line $`y`$ of $`W`$. So $`\kappa(W\cup B)\ge\kappa(W)+|W|`$. On the other side $`T_d(N+d)=T_d(N)+N`$, because every class of a balanced partition gets one more element. ∎

For example, $`V`$ can consist of any orthonormal bases of $`\mathbb{R}^d`$ and at most $`d`$ arbitrary lines. By Corollary 3.2a in [part 3](part3_nine_to_eleven.md) even $`2d`$ arbitrary lines are allowed, and for $`d=4`$ up to $`12`$ by Theorem 3. In particular a counterexample with the smallest possible $`N`$ contains no $`d`$ pairwise orthogonal lines. If $`m\ge 2`$ further lines in Theorem 4 are not all equal, then all $`q_s\ge 1`$, and $`V`$ contains such lines. So for these $`m`$ Theorem 4 does not exclude a smallest counterexample. It says that $`V`$ itself satisfies the bound, also when this is not known for the list that is left after removing full bases.

**Corollary 4.3.** If all lines of $`V`$ lie in the $`d(d-1)/2`$ coordinate planes of one frame, then $`\kappa(V)\ge T_d(N)`$, for every $`N`$.

B. Stone [St] published this case first, with another method. We found it independently (see part 0).

*Proof.* Lemma 2 for every pair gives $`C\le\kappa(V)`$. Use (4.2). ∎

## 4.2 An inequality for one line

**Lemma 3.** Let $`x_1\ge x_2\ge\dots\ge x_d\ge 0`$, $`\sum x_b=1`$, $`d\ge 2`$. Put $`A=\sum_{j\ge 3}a(x_j)`$ and $`S=\sum_ba(x_b)-1`$. Then $`S\ge\frac49A`$.

*Proof.* We have $`A-S=1-a(x_1)-a(x_2)=a(1-x_1)-a(x_2)=a(x_2+x_3+\dots+x_d)-a(x_2)`$. Put $`w_j=x_2+\dots+x_{j-1}`$ for $`3\le j\le d`$. Then

```math
A-S=\sum_{j=3}^d\left[a(w_j+x_j)-a(w_j)\right].
```

Here $`x_j\le x_2\le w_j`$ and $`w_j+x_j\le 1-x_1\le 1-x_j`$. So the lemma follows from the inequality

```math
a(w+x)-a(w)\le\frac59\ a(x)\qquad\text{for }0\le x\le w\le 1-2x,\qquad\text{(4.3)}
```

which gives $`A-S\le\frac59A`$.

*Proof of (4.3).* For $`x=0`$ it is trivial. Let $`x\gt 0`$. Write $`x=\sin^2\xi`$, $`w=\sin^2\alpha`$ and $`w+x=\sin^2\beta`$ with angles in $`(0,\frac{\pi}{2})`$, and let $`\delta=\beta-\alpha\gt 0`$. The claim is $`\delta\le\frac59\xi`$. We have

```math
\sin^2\xi=\sin^2\beta-\sin^2\alpha=\sin\delta\ \sin(\alpha+\beta).
```

From $`w\ge x`$ we get $`\alpha\ge\xi`$ and $`\alpha+\beta=2\alpha+\delta\ge 2\xi+\delta`$. From $`w+x\le 1-x`$ we get $`\beta\le\frac{\pi}{2}-\xi`$ and $`\alpha+\beta=2\beta-\delta\le\pi-(2\xi+\delta)`$. So $`2\xi+\delta\le\frac{\pi}{2}`$ and $`\sin(\alpha+\beta)\ge\sin(2\xi+\delta)`$. Hence

```math
\sin^2\xi\ge\sin\delta\ \sin(2\xi+\delta).
```

The right side is increasing in $`\delta`$ as long as $`2\xi+\delta\le\frac{\pi}{2}`$. Suppose that $`\delta\gt\frac59\xi`$. Then $`\frac{23}9\xi\lt\frac{\pi}{2}`$ and $`\sin^2\xi\gt\sin\frac{5\xi}9\sin\frac{23\xi}9`$. We multiply by $`2`$ and use $`2\sin^2\xi=1-\cos 2\xi`$ and $`2\sin\frac{5\xi}9\sin\frac{23\xi}9=\cos 2\xi-\cos\frac{28\xi}9`$. With $`\zeta=2\xi`$ this says $`g(\zeta)\lt 0`$ for

```math
g(\zeta)=2\cos\zeta-1-\cos\frac{14\zeta}9 ,\qquad 0\lt\zeta\lt\zeta_1=\frac{9\pi}{23}.
```

But $`g\ge 0`$ on $`[0,\zeta_1]`$. To see this, note that $`\frac{14}9\zeta_1=\frac{14\pi}{23}\lt\pi`$, and that for $`0\lt\zeta\le\zeta_1`$ the sign of $`g'(\zeta)=\frac{14}9\sin\frac{14\zeta}9-2\sin\zeta`$ is the sign of $`\frac{\sin(14\zeta/9)}{\sin\zeta}-\frac97`$. This quotient is decreasing, because its logarithmic derivative is $`\frac1\zeta(\eta\cot\eta-\zeta\cot\zeta)`$ with $`\eta=\frac{14}9\zeta\gt\zeta`$, and $`\eta\cot\eta`$ is decreasing on $`(0,\pi)`$. So $`g'`$ changes its sign at most once, and from plus to minus. Hence the smallest value of $`g`$ on $`[0,\zeta_1]`$ is $`g(0)=0`$ or $`g(\zeta_1)`$. As $`\frac{14\pi}{23}=\pi-\frac{9\pi}{23}`$, we have $`g(\zeta_1)=3\cos\frac{9\pi}{23}-1`$. This is positive, because $`\frac{9\pi}{23}=1.2293..`$ and $`\arccos\frac13=1.2309..`$. This contradiction proves (4.3). ∎

The constant is almost the best one: at $`x_1=x_2=x_3=\frac13`$ we have $`S/A=.4478..`$.

## 4.3 The label of a further line

Let $`F`$ be a frame and $`t`$ any line. We number the axes such that $`|t_1|\ge|t_2|\ge\dots\ge|t_d|`$ (ties are broken in any way, but once and for all for each line). Let $`\hat t`$ be the line of the projection $`t_1f_1+t_2f_2`$ of $`t`$. It lies in the coordinate plane $`\mathrm{span}(f_1,f_2)`$, so it has a cross label $`L(\hat t)\in\lbrace 1,2\rbrace`$. Put $`A(t)=\sum_{j\ge 3}\kappa_j(t)`$.

**Label of $`t`$.** If $`A(t)=0`$, then $`t=\hat t`$ and $`L(t)=L(\hat t)`$. Let $`A(t)\gt 0`$. If $`L(\hat t)=b`$, then we keep this label, $`L(t)=b`$, with the probability

```math
\frac{\kappa_b(t)}{\kappa_b(\hat t)} .\qquad\text{(4.4)}
```

If the label is not kept, then $`L(t)`$ is drawn from the axes $`j\ge 3`$, with the probabilities $`\kappa_j(t)/A(t)`$. These draws are independent of the crosses and of the draws of all other lines; two copies of the same line also draw separately. All lines use the same crosses.

The quotient (4.4) is at most $`1`$, because $`|\hat t\cdot f_b|\ge|t\cdot f_b|`$ for $`b=1,2`$. Its denominator is not $`0`$ if $`L(\hat t)=b`$ (up to probability $`0`$), by Lemma 2.

**Lemma 4.** (a) $`\mathbb{P}(L(t)=b)\le\kappa_b(t)`$ for every axis $`b`$, and $`\sum_b(\kappa_b(t)-\mathbb{P}(L(t)=b))=S(t)`$.

(b) $`(1-\kappa(t,\hat t))+\mathbb{P}(L(t)\ne L(\hat t))\le\frac72S(t)`$.

*Proof.* For $`A(t)=0`$ we have $`t=\hat t`$, and Lemma 2 gives everything. Let $`A=A(t)\gt 0`$ and $`S=S(t)`$. By Lemma 1 $`S\ge 0`$.

(a) For $`b=1,2`$ Lemma 2 gives $`\mathbb{P}(L(t)=b)=\kappa_b(\hat t)\frac{\kappa_b(t)}{\kappa_b(\hat t)}=\kappa_b(t)`$. So a label $`j\ge 3`$ is drawn with the probability $`1-\kappa_1(t)-\kappa_2(t)=A-S`$, and $`\mathbb{P}(L(t)=j)=(A-S)\frac{\kappa_j(t)}A\le\kappa_j(t)`$. The second claim holds because the probabilities have the sum $`1`$.

(b) We have just seen that $`\mathbb{P}(L(t)\ne L(\hat t))=A-S`$. Let $`h=\sum_{j\ge 3}t_j^2`$. Then $`|t\cdot\hat t|=\sqrt{1-h}`$ and $`1-\kappa(t,\hat t)=1-a(1-h)`$. The numbers $`t_3^2,\dots,t_d^2,1-h`$ have the sum $`1`$, so Lemma 1 gives $`A+a(1-h)\ge 1`$. Hence $`1-\kappa(t,\hat t)\le A`$. Together the left side of (b) is at most $`2A-S`$. By Lemma 3, applied to the squares $`t_b^2`$, $`A\le\frac94S`$, and $`2A-S\le\frac72S`$. ∎

## 4.4 The cost of one pair

**Lemma 5.** For every frame and all lines $`t,t'`$ (two entries of the list $`V`$, equal or not)

```math
\mathbb{P}(L(t)=L(t'))\le\kappa(t,t')+\frac72\ (S(t)+S(t')).
```

*Proof.* The planes of $`\hat t`$ and $`\hat t'`$ may be different. By Lemma 2 and the triangle inequality for angles

```math
\mathbb{P}(L(\hat t)=L(\hat t'))\le\kappa(\hat t,\hat t')\le\kappa(t,t')+(1-\kappa(t,\hat t))+(1-\kappa(t',\hat t')).
```

And $`\mathbb{P}(L(t)=L(t'))\le\mathbb{P}(L(\hat t)=L(\hat t'))+\mathbb{P}(L(t)\ne L(\hat t))+\mathbb{P}(L(t')\ne L(\hat t'))`$. Apply Lemma 4 (b) to $`t`$ and to $`t'`$. ∎

## 4.5 Proof of Theorem 4

Let $`V_0`$ be the special part of $`V`$, that is the list of all lines of the given bases, and let $`t_1,\dots,t_m`$ be the further lines.

**Choice of the frame.** We choose an orthonormal basis $`F_s`$ of each part $`W_s`$, and $`F`$ is the union of the $`F_s`$. If $`q_s=0`$, then $`F_s`$ is any orthonormal basis of $`W_s`$. If $`q_s\ge 1`$, then $`F_s`$ is that one of the $`q_s`$ given bases $`B`$ of $`W_s`$ for which $`\sum_{i=1}^m\sum_{z\in B}\kappa(t_i,z)`$ is smallest. The smallest of $`q_s`$ numbers is at most their mean. So for every $`s`$

```math
q_s\sum_{i=1}^m\ \sum_{f_b\in F_s}\kappa_b(t_i)\ \le\ \sum_{i=1}^m\ \sum_{z\in V_0,\ z\in W_s}\kappa(t_i,z),\qquad\text{(4.5)}
```

where the last sum runs over the lines of the given bases of $`W_s`$.

**Labels.** In each given basis of $`W_s`$ the $`\dim W_s`$ lines get the $`\dim W_s`$ axes of $`F_s`$ as labels, in any order, each axis once. These labels are fixed, not random. The further lines get the labels of Section 4.3. Let $`C`$ be the expected number of pairs of $`V`$ with equal labels.

**Step 1: pairs of special lines.** Two lines of one basis have different labels, and $`\kappa=0`$. Two lines from different parts have different labels, and $`\kappa=0`$. Let $`B,B'`$ be two of the given bases of $`W_s`$. Then exactly $`\dim W_s`$ of the pairs $`(z,z')`$, $`z\in B`$, $`z'\in B'`$, have equal labels. On the other side Lemma 1, applied in the space $`W_s`$ to the line $`z`$ and the frame $`B'`$, gives $`\sum_{z'\in B'}\kappa(z,z')\ge 1`$ for every $`z\in B`$, so $`\sum_{z,z'}\kappa(z,z')\ge\dim W_s`$. So the special pairs contribute at least as much to $`\kappa(V)`$ as to $`C`$.

**Step 2: a further line against the special part.** In each given basis of $`W_s`$ there is exactly one line with the label $`L(t_i)`$ if $`L(t_i)\in F_s`$, and none otherwise. So

```math
\sum_{z\in V_0}\mathbb{P}(L(t_i)=L(z))=\sum_sq_s\sum_{f_b\in F_s}\mathbb{P}(L(t_i)=b).
```

We sum over $`i`$ and use (4.5). All brackets $`\kappa_b(t_i)-\mathbb{P}(L(t_i)=b)`$ are $`\ge 0`$ by Lemma 4 (a), and all $`q_s`$ are $`\ge q`$. So

```math
\sum_{i=1}^m\sum_{z\in V_0}\left[\kappa(t_i,z)-\mathbb{P}(L(t_i)=L(z))\right]\ \ge\ q\sum_{i=1}^m\sum_{b=1}^d\left(\kappa_b(t_i)-\mathbb{P}(L(t_i)=b)\right)=q\sum_{i=1}^mS(t_i).\qquad\text{(4.6)}
```

**Step 3: two further lines.** Let $`\mu_i`$ be the number of indices $`k`$ with $`t_k=t_i`$ as lines. If $`t_i=t_k`$, then $`\mathbb{P}(L(t_i)=L(t_k))\le 1=\kappa(t_i,t_k)`$. If $`t_i\ne t_k`$, we use Lemma 5. So

```math
\sum_{i\lt k}\left[\mathbb{P}(L(t_i)=L(t_k))-\kappa(t_i,t_k)\right]\le\frac72\sum_{i\lt k,\ t_i\ne t_k}(S(t_i)+S(t_k))=\frac72\sum_{i=1}^m(m-\mu_i)\ S(t_i).
```

**Step 4: sum.** Steps 1 to 3 give

```math
\kappa(V)-C\ \ge\ \sum_{i=1}^m\left(q-\frac72(m-\mu_i)\right)S(t_i).\qquad\text{(4.7)}
```

If all further lines are equal, then $`\mu_i=m`$, and the right side is $`\ge 0`$, because $`S\ge 0`$. If $`q\ge\frac72(m-1)`$, it is $`\ge 0`$ because $`\mu_i\ge 1`$. So $`\kappa(V)\ge C\ge T_d(N)`$ by (4.2). ∎

## 4.6 Consequences

**Corollary 4.2.** Let $`V`$ consist of the lines of one orthonormal basis of $`\mathbb{R}^d`$ with multiplicities $`n_1,\dots,n_d`$ and of $`m`$ arbitrary lines. If all $`n_b\ge\frac72(m-1)`$, then $`\kappa(V)\ge T_d(N)`$.

*Proof.* This is Theorem 4 with $`d`$ parts of dimension $`1`$. ∎

**Remark 1 (planes and lines).** All sets with $`\kappa(V)=T_d(N)`$ that we know are built from lines in mutually orthogonal planes and from copies of lines orthogonal to these planes and to each other. If the lines in each plane form orthogonal pairs, then Theorem 4 applies to such a set with $`m`$ further lines, if there are enough pairs and copies.

**Remark 2 (multiplicities of the further lines).** By (4.7) the condition $`q\ge\frac72(m-\mu)`$ is enough, where $`\mu`$ is the least multiplicity among the $`m`$ further lines.

**Remark 3 (equality).** Let $`m\ge 1`$, $`q\gt\frac72(m-\mu)`$ and $`\kappa(V)=T_d(N)`$. Then by (4.7) $`S(t_i)=0`$ for every further line and the chosen frame $`F`$. By Lemma 1 each further line lies in a coordinate plane of $`F`$. Also Step 1 must be an equality for every pair of bases of the same part. So each line of one of the bases lies in a coordinate plane of the other.

## 4.7 What the method does not give

* *Single pairs can cost.* For $`t=(1,1,1)/\sqrt3`$ and $`t'=(1,-1,0)/\sqrt2`$ in $`\mathbb{R}^3`$ we have $`\kappa(t,t')=0`$. Break the tie in $`t`$ in favor of the axes $`1,3`$. Then $`L(\hat t)`$ and $`L(t')`$ use different crosses, so $`L(t)`$ and $`L(t')`$ are independent. The line $`t'`$ has the labels $`1`$ and $`2`$ with probability $`\frac12`$ each, and $`t`$ has one of these two labels with probability $`1-\kappa_3(t)`$. So the labels are equal with probability $`\frac12(1-\kappa_3(t))=.304..`$. The surplus from the special part is needed.
* *The constant $`\frac72`$ is probably not sharp.* In numerical searches in dimensions $`3`$ to $`5`$ the quotient $`(\mathbb{P}(L(t)=L(t'))-\kappa(t,t'))/(S(t)+S(t'))`$ stayed below $`1+\sqrt2=2.414..`$. This is not a proof. A constant smaller than $`1+\sqrt2`$ is not possible in Lemma 5: let $`t`$ be spanned by $`(\varepsilon,-\varepsilon,1)`$, with the tie broken in favor of the axes $`2,3`$, and $`t'`$ by $`(1,0,-\varepsilon)`$. Then the quotient tends to $`1+\sqrt2`$ for $`\varepsilon\to 0`$.
* *Open:* is there a rule for the labels such that for every $`V`$ some frame $`F`$ has $`C\le\kappa(V)`$? This would prove the conjecture for all $`d`$ and $`N`$. We have neither a proof nor a counterexample.

## 4.8 A larger family: splitting the lines

Put $`\alpha(s)=\frac{2}{\pi}\arcsin s`$ for $`s\in[0,1]`$, so $`\alpha(s)=a(s^2)`$ with $`a`$ from Section 4.1. For lines spanned by vectors $`x,y\ne 0`$ we have $`\kappa(x,y)=\alpha\big(\frac{|x\cdot y|}{|x||y|}\big)`$. We use two facts:

```math
\alpha(s)\alpha(t)\le\alpha(st)\quad(s,t\in[0,1]),\qquad \alpha(s_1)+\dots+\alpha(s_n)\le\alpha(s_1+\dots+s_n)\quad(s_i\ge 0,\ s_1+\dots+s_n\le 1).\qquad\text{(4.8)}
```

The first one is (4.1), with $`s=\sin\frac{\pi u}2`$ and $`t=\sin\frac{\pi v}2`$. The second one holds because $`\alpha`$ is convex with $`\alpha(0)=0`$.

**Lemma 6 (splitting).** Let $`x,y`$ be unit vectors and $`x=x_1+\dots+x_n`$ with pairwise orthogonal vectors $`x_m\ne 0`$. Suppose that no two of the numbers $`x_1\cdot y,\dots,x_n\cdot y`$ have opposite signs. Put $`p_m=\alpha(|x_m|)/\sum_k\alpha(|x_k|)`$. Then

```math
\sum_{m=1}^np_m\ \kappa(x_m,y)\le\kappa(x,y).
```

*Proof.* We have $`\sum_k|x_k|^2=1`$. So the numbers $`|x_k|`$ are the coordinates of a unit vector of $`\mathbb{R}^n`$, and Lemma 1 gives $`\sum_k\alpha(|x_k|)\ge 1`$ (for $`n=1`$ this is clear). Hence $`p_m\le\alpha(|x_m|)`$, and by (4.8)

```math
\sum_mp_m\ \kappa(x_m,y)\le\sum_m\alpha(|x_m|)\ \alpha\Big(\frac{|x_m\cdot y|}{|x_m|}\Big)\le\sum_m\alpha(|x_m\cdot y|)\le\alpha\Big(\sum_m|x_m\cdot y|\Big)=\alpha(|x\cdot y|).
```

The condition on the signs gives $`\sum_m|x_m\cdot y|=|x\cdot y|\le 1`$. This allows the third step and is the last step. ∎

We call a set $`\mathcal G`$ of lines of $`\mathbb{R}^d`$ *good* if $`\kappa(W)\ge T_d(|W|)`$ for every finite list $`W`$ of lines from $`\mathcal G`$. By Corollary 4.3 the set of all lines in the coordinate planes of one frame is good.

**Theorem 5.** Let $`\mathcal G`$ be a good set of lines and let $`V=(v_1,\dots,v_N)`$ be a list of lines, given by unit vectors. Suppose that every $`v_i`$ is a sum of pairwise orthogonal vectors $`x_{i,m}\ne 0`$, $`m=1,\dots,n_i`$, which span lines of $`\mathcal G`$, such that for all $`i\lt j`$ no two of the numbers $`x_{i,m}\cdot x_{j,l}`$ ($`m\le n_i`$, $`l\le n_j`$) have opposite signs. Then $`\kappa(V)\ge T_d(N)`$.

*Proof.* We replace the lines one after the other, each one by one of its components $`x_{i,m}`$, and show that this can be done without increasing the sum. Suppose that this has been done for the lines before $`v_i`$. Let $`y_j`$, $`j\ne i`$, be the present unit vectors: for $`j\lt i`$ a positive multiple of a component of $`v_j`$, for $`j\gt i`$ the vector $`v_j`$ itself. By assumption, for each $`j\ne i`$ no two of the numbers $`x_{i,m}\cdot y_j`$, $`m\le n_i`$, have opposite signs. We apply Lemma 6 to $`v_i`$ and each $`y_j`$ and add:

```math
\sum_mp_m\sum_{j\ne i}\kappa(x_{i,m},y_j)\le\sum_{j\ne i}\kappa(v_i,y_j).
```

The left side is a mean over $`m`$. So for at least one $`m`$ we have $`\sum_{j\ne i}\kappa(x_{i,m},y_j)\le\sum_{j\ne i}\kappa(v_i,y_j)`$, and we replace $`v_i`$ by this component. At the end all lines are in $`\mathcal G`$, and the sum is at least $`T_d(N)`$. ∎

**Corollary 4.4 (coordinates $`\ge 0`$).** Suppose that there is an orthonormal basis such that every line of $`V`$ is spanned by a vector whose coordinates are all $`\ge 0`$. Then $`\kappa(V)\ge T_d(N)`$, for every $`d`$ and $`N`$.

*Proof.* Split every vector into its coordinates, $`x_{i,b}=(v_i\cdot f_b)f_b`$ (without the zeros). All products are $`\ge 0`$. ∎

**Corollary 4.5 (parts).** Let $`\mathbb{R}^d=W_1\oplus\dots\oplus W_r`$ be an orthogonal sum of planes and lines, and let $`x_s`$ be the projection of $`x`$ to $`W_s`$. Suppose that for any two entries $`x,y`$ of $`V`$ no two of the numbers $`x_1\cdot y_1,\dots,x_r\cdot y_r`$ have opposite signs. Then $`\kappa(V)\ge T_d(N)`$. In particular this holds if for any two different lines of $`V`$ there is at most one part to which both have a nonzero projection.

*Proof.* Choose a frame such that every $`W_s`$ is spanned by one or two of its axes, and split $`x`$ into the $`x_s\ne 0`$. For $`s\ne s'`$ we have $`x_s\cdot y_{s'}=0`$. For two entries that are the same line the condition always holds. ∎

**Corollary 4.6 (any lines in orthogonal planes, plus one line).** Let $`\mathbb{R}^d=E_1\oplus\dots\oplus E_s\oplus l_1\oplus\dots\oplus l_c`$ be an orthogonal sum of planes and lines. Let $`V`$ consist of any lines inside the planes $`E_i`$, any numbers of copies of the lines $`l_j`$, and any number of copies of one arbitrary line. Then $`\kappa(V)\ge T_d(N)`$.

*Proof.* Every line of $`V`$ except the arbitrary one lies inside a single part. Use the last sentence of Corollary 4.5. ∎

Corollary 4.6 has no condition on the lines inside the planes. It contains the case of Theorem 4 in which all parts have dimension at most two and all further lines are equal. It also covers sets with $`\kappa=T_d(N)`$ that Theorem 4 does not cover, for example three lines at $`60^\circ`$ to each other in a plane of $`\mathbb{R}^3`$ and two copies of the normal.

By Corollary 4.1 any orthonormal bases of $`\mathbb{R}^d`$ can be added to all lists of this section.

**Corollary 4.7 (blocks).** Let $`F`$ be a frame, and let $`A(y)`$ be the set of all axes $`b`$ with $`y\cdot f_b\ne 0`$. We say that two axes $`a\ne b`$ are *joined for* an entry $`x`$ of $`V`$ if $`a,b\in A(x)\cap A(y)`$ for some entry $`y`$ of $`V`$ that is a different line. Suppose that for every entry $`x`$ of $`V`$ each axis is joined for $`x`$ with at most one other axis. Then $`\kappa(V)\ge T_d(N)`$.

*Proof.* We divide $`A(x)`$ into *blocks*: two axes that are joined for $`x`$ form a block, and every other axis of $`A(x)`$ is a block by itself. By assumption the blocks are disjoint. We split $`x`$ into its projections $`x_B`$ to the spans of its blocks. They lie in coordinate planes. Let $`y`$ be a different line of $`V`$. We show that at most one of the numbers $`x_B\cdot y_{B'}`$ is not $`0`$. This is clear if $`A(x)\cap A(y)`$ has at most one element, since the blocks of $`x`$ are disjoint and the blocks of $`y`$ are disjoint. If it has two elements $`a,b`$, then they are joined for $`x`$ and for $`y`$. A third element would also be joined with $`a`$, against the assumption. So $`A(x)\cap A(y)=\lbrace a,b\rbrace`$ is a block of $`x`$ and a block of $`y`$, and only for these two blocks the product can be different from $`0`$. If $`x`$ and $`y`$ are the same line, they have the same blocks, and all products have the same sign or are $`0`$. ∎

**Example.** Let $`f_1,\dots,f_4`$ be a frame of $`\mathbb{R}^4`$. Let $`V`$ consist of any lines in $`\mathrm{span}(f_1,f_2)`$, any lines in $`\mathrm{span}(f_3,f_4)`$, any number of copies of one line in $`\mathrm{span}(f_1,f_2,f_3)`$ and any number of copies of one line in $`\mathrm{span}(f_1,f_2,f_4)`$. Then Corollary 4.7 applies.

**Products of planes.** For $`z,w\in\mathbb{R}^2`$ let $`z\otimes w=(z_1w_1,z_1w_2,z_2w_1,z_2w_2)\in\mathbb{R}^4`$. Then $`(z\otimes w)\cdot(z'\otimes w')=(z\cdot z')(w\cdot w')`$. A vector $`x\in\mathbb{R}^4`$ has the form $`z\otimes w`$ if and only if $`x_1x_4=x_2x_3`$.

**Corollary 4.8.** The set of all lines of $`\mathbb{R}^4`$ in the cone $`x_1x_4=x_2x_3`$ is good: if all lines of $`V`$ lie in this cone, then $`\kappa(V)\ge T_4(N)`$ for every $`N`$. In the same way the lines spanned by the products $`z^{(1)}\otimes\dots\otimes z^{(n)}`$ of $`n`$ vectors of $`\mathbb{R}^2`$ form a good set in $`\mathbb{R}^{2^n}`$.

*Proof.* Let $`x=z\otimes w`$ and $`x'=z'\otimes w'`$ with unit vectors $`z,w,z',w'`$. By (4.8) $`\kappa(z,z')\kappa(w,w')\le\alpha(|z\cdot z'||w\cdot w'|)=\kappa(x,x')`$. We choose two independent random crosses in $`\mathbb{R}^2`$ as in Section 4.1 and give the line $`x`$ a pair of labels: the label of $`z`$ from the first cross and the label of $`w`$ from the second cross. By Lemma 2 (same plane) the pairs of labels of $`x`$ and $`x'`$ are equal with probability $`\kappa(z,z')\kappa(w,w')\le\kappa(x,x')`$. There are $`4`$ possible pairs of labels. So at least $`T_4(N)`$ pairs of lines have equal labels, by (4.2), and the expected number of such pairs is at most $`\kappa(V)`$. For $`n`$ factors we use $`n`$ crosses and $`2^n`$ labels. ∎

Theorem 5 can also be used with this good set, if the condition on the signs holds. If we read $`x\in\mathbb{R}^4`$ as a matrix with two rows, then the singular value decomposition writes every $`x`$ as a sum of at most two orthogonal products.

**Parts of dimension three.** S. Chen, Y. Hu and Z.-F. Xu [CHX] proved the conjecture for $`d=3`$ and every $`N`$. If we use their theorem, then parts of dimension $`3`$ are allowed in Corollary 4.5 too. Indeed, let $`N_s`$ lines of a list lie in the part $`W_s`$ of dimension $`d_s`$, for all $`s`$. Then the sum is at least $`\sum_sT_{d_s}(N_s)`$. This is the number of pairs inside the classes of a partition of the list into at most $`d`$ classes, so it is at least $`T_d(N)`$. Hence the lines inside the parts form a good set. For $`\mathbb{R}^4`$ this gives:

**Corollary 4.9 (uses [CHX]).** Let $`e`$ be a unit vector of $`\mathbb{R}^4`$ and let $`V`$ be given by unit vectors with $`v_i\cdot e\ge 0`$. Suppose that $`v_i\cdot v_j\ge(v_i\cdot e)(v_j\cdot e)`$ for all $`i,j`$ with $`v_i\cdot e\gt 0`$ and $`v_j\cdot e\gt 0`$. Then $`\kappa(V)\ge T_4(N)`$.

*Proof.* Use the parts $`\mathbb{R}e`$ and $`e^\perp`$. The two products are $`(v_i\cdot e)(v_j\cdot e)\ge 0`$ and $`v_i\cdot v_j-(v_i\cdot e)(v_j\cdot e)`$. If one of the lines is orthogonal to $`e`$, the first product is $`0`$. ∎

**What this does not give.** The proof needs the condition on the signs. For $`x=(1,1)/\sqrt2`$, $`y=(1,-1)/\sqrt2`$ and the two coordinates as components the left side in Lemma 6 is $`\frac12`$, but $`\kappa(x,y)=0`$. Theorem 5 says nothing about a list for which no splitting satisfies the condition on the signs. Its proof cannot simply be extended to such lists: if $`V`$ has the smallest value of $`\kappa`$ for its $`N`$, then no replacement of a line makes the sum smaller, so every step would have to keep the sum unchanged. For general lists a new idea is needed.

The program `programs4/splitting.py` (not a part of the proof) tests Lemma 6 on random vectors and searches the smallest value of $`\kappa-T_d`$ in the families of Corollaries 4.4 and 4.8 and in a special family for Corollary 4.5 (two planes, projections $`(\cos t)z`$ and $`(\sin t)z`$). It finds no value below $`0`$ (up to rounding). Without the condition on the signs the difference of the two sides in Lemma 6 reaches $`.496`$. The output is in `programs4/splitting_output.txt`.

## 4.9 What is by hand and what a program checks

All proofs of Part 4 are by hand. They use no program and no result from the other parts of this paper. Only the examples after Corollary 4.1 use Corollary 3.2a and Theorem 3, and only Corollary 4.9 and the paragraph before it use [CHX]. The decimal numbers in the proof of (4.3) can be checked with a pocket calculator.

Both theorems and their corollaries are also proved in Lean 4 (folder `lean/`): Theorem 4 and Corollaries 4.1 and 4.2 in `Theorem4.lean`, Corollary 4.3, Theorem 5 and Corollaries 4.4 to 4.9 in `Final.lean`, Corollary 4.8 only for $`\mathbb{R}^4`$, and Corollary 4.9 with the theorem of [CHX] as a hypothesis. Remarks 2 and 3 and the statements about equality are not formalized.

Two programs (Python with numpy) are **not a part of the proof**. They are numerical tests in double precision. `programs4/check4.py` (two minutes) computes the probabilities of equal labels from the definitions in Sections 4.1 and 4.3, by summing over all outcomes of the crosses and draws. It compares both sides of Lemmas 1 to 5, of (4.2), (4.3), (4.7) and of Theorem 4 on random lines and random sets, and it repeats some tests with a wrong constant, which must fail. Its output was:

```
Lemma 1: least S (must be >= 0): 2.3e-07
Lemma 2: largest P(equal) - kappa (must be <= 0): 6.2e-13 ; largest error of the case of one plane: 2.3e-12
Lemma 3: least S/A (must be >= .44444): 0.44898
Lemma 4: (a) largest error: 3.3e-13 ; (b) largest quotient (must be <= 3.5): 3.4526
Lemma 5: largest quotient (must be <= 3.5): 1.8768
(4.3): least constant on a grid (must be <= .55556): 0.55215 ; control .55 fails: True
(4.7) on 15000 random sets, d = 2 to 5: least left side - right side (must be >= 0): -1.4e-11 ; control with 0 in place of 7/2 fails: True ; (4.2): least C - T (must be >= 0): -1.4e-14
Theorem 4 on 11010 of them: least kappa - T (must be >= 0): -5.7e-14 ; control with T + 1 fails: True
Section 4.7: quotient of Lemma 5 for (e,-e,1), (1,0,-e), e = .0001 (limit 2.41421): 2.4140
Section 4.7: t near (1,1,1), t' = (1,-1,0): P(equal) 0.3041, kappa 0.0003, S(t) 0.1755
Section 4.7: two uniform lines of R^4: P(equal) 0.2501 +- 0.0005, mean of kappa 0.29736
```

In the last line the probability is slightly larger than $`\frac14`$: for fixed crosses the two labels are independent and have the same law, so the probability is the mean of a sum of four squares of numbers with the sum $`1`$. It is smaller than the mean of $`\kappa`$. `programs4/splitting.py` tests Section 4.8, see there.
