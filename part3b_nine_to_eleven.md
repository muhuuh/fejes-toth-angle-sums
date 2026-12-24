# Part 3, second page. Nine, ten and eleven lines in dimension four

[Homepage](README.md) · [Illustrated guide](ONE_PAGER.md) · [Full proof](part0_intro.md) · [Verify](VERIFY.md) · [History and credit](HISTORY.md)

*Sections 3.7 to 3.14. The definitions and [sections 3.0 to 3.6](part3_nine_to_eleven.md) are on the first page.*

## 3.7 Five lines, one pair not acute

In this section $`x,y`$ are two lines, called the *base*, and $`v,l`$ two further lines. The pair $`v,l`$ may have any product. We put

```math
\Phi(x,y)=c_{vx}c_{lx}+c_{vy}c_{ly}-c_{xy}(c_{vx}c_{ly}+c_{vy}c_{lx}) .
```

**Lemma 3.16 (gluing).** Let all pairs of $`\lbrace v,l,x,y\rbrace`$ except possibly $`v,l`$ be acute, $`c_{xy}\lt 1`$, and $`\Phi(x,y)\ge 0`$. Then $`E_{vlxy}\ge E_{vxy}+E_{lxy}`$.

*Proof.* For $`s\in\mathbb R^2`$ let $`W(s)=\max_{b\ge 0}\bigl[2s\cdot b-b_x^2-b_y^2-2c_{xy}b_xb_y\bigr]`$. $`W`$ is convex and continuously differentiable with $`\nabla W=2b\ge 0`$, where $`b`$ is the maximizer. It is piecewise quadratic, and $`\frac12W''`$ is one of four matrices: the inverse of the Gram matrix of $`x,y`$, $`\mathrm{diag}(1,0)`$, $`\mathrm{diag}(0,1)`$, or $`0`$. Let $`s=(a_x,a_y)`$, $`f=(c_{vx},c_{vy})`$, $`g=(c_{lx},c_{ly})`$. For each of the four matrices $`A`$ we have $`f^TAg\ge 0`$; for the first one $`f^TAg=\Phi(x,y)/(1-c_{xy}^2)`$. Along every segment $`\nabla W`$ is continuous and piecewise linear, and on each piece its derivative is given by one of the four matrices $`2A`$. So for $`\xi,\eta\ge 0`$

```math
W(s-\xi f-\eta g)-W(s-\xi f)-W(s-\eta g)+W(s)=\int_0^1\int_0^1\xi\eta\ f^TW''(s-\sigma\xi f-\tau\eta g)\ g\ d\sigma d\tau\ \ge 0 . \tag{3.16}
```

Put $`D_v(\xi)=2a_v\xi-\xi^2+W(s-\xi f)-W(s)`$ and $`D_l(\eta)=2a_l\eta-\eta^2+W(s-\eta g)-W(s)`$. Then $`L_{vxy}-L_{xy}=\max_{\xi\ge 0}D_v(\xi)`$, and the same for $`l`$. Let $`\bar\xi,\bar\eta`$ be maximizers. As $`D_v'(\xi)\le 2a_v-2\xi`$, we have $`\bar\xi\le a_v`$, and $`\bar\eta\le a_l`$. By (3.16), for all $`\xi,\eta\ge 0`$,

```math
L_{vlxy}-L_{xy}\ \ge\ D_v(\xi)+D_l(\eta)-2c_{vl}^+\xi\eta .
```

$`D_v(\xi)+\xi^2`$ is convex. If $`\bar\xi\gt 0`$, then $`D_v'(\bar\xi)=0`$, and it follows that $`D_v(\bar\xi)-D_v(\xi)\le(\bar\xi-\xi)^2`$ for all $`\xi\ge 0`$. The same holds for $`l`$. Since $`F_1(vxy)+F_1(lxy)-F_1(vlxy)=F_1(xy)+H_{vl}=L_{xy}+H_{vl}`$, we get

```math
E_{vlxy}-E_{vxy}-E_{lxy}=H_{vl}+L_{vlxy}+L_{xy}-L_{vxy}-L_{lxy}\ \ge\ H_{vl}-\bigl[(\bar\xi-\xi)^2+(\bar\eta-\eta)^2+2c_{vl}^+\xi\eta\bigr] .
```

Let $`(P,R)`$ be a minimizer in $`H_{vl}`$ with $`0\le P\le a_v`$, $`0\le R\le a_l`$. Take $`\xi=P\bar\xi/a_v`$ and $`\eta=R\bar\eta/a_l`$ (if $`\bar\xi=0`$, then $`\xi=0`$). Then the bracket is at most $`(a_v-P)^2+(a_l-R)^2+2c_{vl}^+PR=H_{vl}`$. ∎

**Lemma 3.17 (path).** Let all pairs of $`\lbrace v,l,x,y\rbrace`$ except possibly $`v,l`$ be free. Suppose that $`x`$ beats $`\lbrace v,y\rbrace`$, $`y`$ beats $`\lbrace l,x\rbrace`$, $`X^x_y+X^x_v\le 1`$ and $`X^y_x+X^y_l\le 1`$. Then $`E_{vlxy}\ge H_{vy}+H_{lx}`$.

*Proof.* Let $`p_xx+p_yy`$ be the projection of $`u`$ to $`\mathrm{span}(x,y)`$, so $`p_x=b_{xy}`$, $`p_y=b_{yx}`$. Put $`B_v=b_{vx}\le a_v`$ and $`B_l=b_{ly}\le a_l`$. Let $`(P,R)`$ be a minimizer in $`H_{vl}`$ with $`0\le P\le a_v`$, $`0\le R\le a_l`$, and $`\xi=PB_v/a_v\le B_v`$, $`\eta=RB_l/a_l\le B_l`$. We use the vector

```math
p_xx+p_yy+\xi(v-c_{vx}x)+\eta(l-c_{ly}y) .
```

Its coefficient at $`x`$ is $`p_x-c_{vx}\xi\ge p_x-c_{vx}B_v=a_x(1-X^x_y-X^x_v)\ge 0`$. In the same way its coefficient at $`y`$ satisfies $`p_y-c_{ly}\eta\ge 0`$. The numbers $`k_v=c_{xy}c_{vx}-c_{vy}`$ and $`k_l=c_{xy}c_{ly}-c_{lx}`$ are $`\ge 0`$ by assumption. We compute $`(v-c_{vx}x)\cdot y=-k_v`$, $`(l-c_{ly}y)\cdot x=-k_l`$, $`u\cdot(v-c_{vx}x)=(1-c_{vx}^2)B_v`$ and $`(1-c_{vx}^2)B_v^2=t_v-H_{vx}`$, and the same for $`l`$. So the bracket in (3.4) for these coefficients is

```math
L_{xy}+(t_v-H_{vx})-(1-c_{vx}^2)(B_v-\xi)^2+(t_l-H_{ly})-(1-c_{ly}^2)(B_l-\eta)^2+2\xi p_yk_v+2\eta p_xk_l-2\xi\eta\bigl[c_{vl}^++c_{ly}k_v-c_{vx}c_{lx}\bigr] .
```

As $`c_{ly}\eta\le p_y`$, the term $`2\xi p_yk_v`$ is at least $`2\xi\eta c_{ly}k_v`$. So the value is at least

```math
L_{xy}+t_v+t_l-H_{vx}-H_{ly}-\bigl[(B_v-\xi)^2+(B_l-\eta)^2+2c_{vl}^+\xi\eta\bigr] ,
```

and the last bracket is at most $`(a_v-P)^2+(a_l-R)^2+2c_{vl}^+PR=H_{vl}`$. Hence $`L_{vlxy}\ge L_{xy}+t_v+t_l-H_{vx}-H_{ly}-H_{vl}=F_1(vlxy)+H_{vy}+H_{lx}`$. ∎

**Lemma 3.18 (gluing or path).** Let all pairs of $`\lbrace v,l,x,y\rbrace`$ except possibly $`v,l`$ be acute and $`c_{xy}\lt 1`$. If $`\Phi(x,y)\lt 0`$, then either $`x`$ beats $`\lbrace v,y\rbrace`$ and $`y`$ beats $`\lbrace l,x\rbrace`$, or $`y`$ beats $`\lbrace v,x\rbrace`$ and $`x`$ beats $`\lbrace l,y\rbrace`$.

*Proof.* $`\Phi=c_{lx}(c_{vx}-c_{xy}c_{vy})+c_{ly}(c_{vy}-c_{xy}c_{vx})`$. One of the brackets is negative. Let $`c_{vy}\lt c_{xy}c_{vx}`$; the other case is symmetric. Then $`x`$ beats $`\lbrace v,y\rbrace`$ and the first bracket is positive. If $`c_{lx}\gt c_{xy}c_{ly}`$, then $`\Phi\ge c_{ly}\bigl[c_{xy}c_{vx}-c_{xy}^2c_{vy}+c_{vy}-c_{xy}c_{vx}\bigr]=c_{ly}c_{vy}(1-c_{xy}^2)\gt 0`$, a contradiction. So $`y`$ beats $`\lbrace l,x\rbrace`$. ∎

**Proposition 3.19.** Let $`R=\lbrace v,l,i,j,k\rbrace`$ be five lines in $`\mathbb R^4`$ such that all pairs are free except $`v,l`$, and $`c_{vl}\le 0`$. Then $`R`$ has a good partition.

*Proof.* Let $`A=\lbrace i,j,k\rbrace`$ be the *core*; $`x,y,z`$ always denote the three core lines in some order. We use (3.7). Recall that $`H_{vl}=0`$ and that $`E`$ grows with the set (Lemma 3.3). We often apply Proposition 3.15 to $`v+A`$ or $`l+A`$. It returns a merged pair or singles.

**(M) A merged core pair closes the case.** If (3.14) holds for the core pair $`y,z`$ in $`v+A`$, then $`E_{xyz}+E_{vyz}\ge H_{yz}`$. The partition $`\lbrace y,z\rbrace,\lbrace x\rbrace,\lbrace v,l\rbrace`$ has the cells $`\lbrace x,v,l\rbrace`$, $`\lbrace v,l,y,z\rbrace`$, $`\lbrace x,y,z\rbrace`$, and $`E_{xyz}+E_{vlyz}\ge H_{yz}`$, so it is good. The same holds for $`l+A`$. By Lemma 3.12(a) this case also occurs if $`x`$, $`v`$ or $`l`$ beats $`\lbrace y,z\rbrace`$ with an X-sum $`\le 1`$.

**Case I: $`\Phi\ge 0`$ for all three core pairs.** Then Lemma 3.16 holds for all three bases in $`A`$. Apply Proposition 3.15 to $`v+A`$ and to $`l+A`$. If one of the two returns a merged core pair, use (M). Otherwise there are four possibilities.

(1) $`v+A`$ returns $`\lbrace x,v\rbrace`$ and $`l+A`$ returns $`\lbrace x,l\rbrace`$ with the same $`x`$. Partition $`\lbrace v,l,x\rbrace,\lbrace y\rbrace,\lbrace z\rbrace`$:

```math
E_{yz}+E_{vlxz}+E_{vlxy}\ge(E_{vxz}+E_{vxy})+(E_{lxz}+E_{lxy})\ge H_{vx}+H_{lx} .
```

(2) They return $`\lbrace y,v\rbrace`$ and $`\lbrace x,l\rbrace`$ with $`x\ne y`$. Partition $`\lbrace v,y\rbrace,\lbrace l,x\rbrace,\lbrace z\rbrace`$:

```math
E_{lxz}+E_{vyz}+E_{vlxy}\ge(E_{lxz}+E_{lxy})+(E_{vyz}+E_{vxy})\ge H_{lx}+H_{vy} .
```

(3) One returns singles, say $`v+A`$, and the other one $`\lbrace x,l\rbrace`$. Partition $`\lbrace x,l\rbrace,\lbrace v\rbrace,\lbrace y\rbrace,\lbrace z\rbrace`$:

```math
E_{vyz}+E_{l+A}+E_{vlxz}+E_{vlxy}\ge\bigl[E_{vyz}+E_{vxz}+E_{vxy}\bigr]+\bigl[E_{lxz}+E_{lxy}\bigr]+E_{l+A}\ge\bigl[|u|^2-F_1(v+A)-E_A\bigr]+H_{lx}+E_{l+A} .
```

This is at least $`|u|^2-F_1(R)+H_{lx}`$. Indeed $`F_1(R)-F_1(v+A)=F_1(l+A)-F_1(A)`$, because $`H_{vl}=0`$. So the difference is $`E_{l+A}+F_1(l+A)-E_A-F_1(A)=L_{l+A}-L_A\ge 0`$.

(4) Both return singles. Partition $`\lbrace v,l\rbrace,\lbrace x\rbrace,\lbrace y\rbrace,\lbrace z\rbrace`$: the sum of $`E`$ over the four cells is at least

```math
E_A+\bigl[|u|^2-F_1(v+A)-E_A\bigr]+\bigl[|u|^2-F_1(l+A)-E_A\bigr]=2|u|^2-F_1(R)-F_1(A)-E_A\ge|u|^2-F_1(R) ,
```

since $`F_1(A)+E_A=L_A\le|u|^2`$.

**Case II: $`\Phi(x,y)\lt 0`$ for some core pair.** By Lemma 3.18, after exchanging the names $`x,y`$ if necessary, $`x`$ beats $`\lbrace v,y\rbrace`$ and $`y`$ beats $`\lbrace l,x\rbrace`$.

**II.1: $`X^x_y+X^x_v\le 1`$ and $`X^y_x+X^y_l\le 1`$.** By Lemma 3.17 $`E_{vlxy}\ge H_{vy}+H_{lx}`$. Partition $`\lbrace v,y\rbrace,\lbrace l,x\rbrace,\lbrace z\rbrace`$.

**II.2: one of these X-sums is $`\gt 1`$.** The situation is symmetric under the exchange of $`(v,x)`$ and $`(l,y)`$. So let $`X^x_y+X^x_v\gt 1`$. Consider the pairs $`\lbrace y,z\rbrace`$ and $`\lbrace v,z\rbrace`$ at the pivot $`x`$.

(a) *$`x`$ beats $`\lbrace y,z\rbrace`$ with X-sum $`\le 1`$.* Use (M).

(b) *$`x`$ beats $`\lbrace v,z\rbrace`$ with X-sum $`\le 1`$.* By Lemma 3.12(a)

```math
E_{vxz}\ge H_{vz} . \tag{3.17}
```

Apply Proposition 3.15 to $`l+A`$. If it returns a merged core pair, use (M). If it returns $`\lbrace y,l\rbrace`$, take the partition $`\lbrace v,z\rbrace,\lbrace y,l\rbrace,\lbrace x\rbrace`$: $`E_{lxy}+E_{vxz}+E_{vlyz}\ge H_{vz}+(E_{lxy}+E_{lyz})\ge H_{vz}+H_{ly}`$. Three possible answers are left.

*Let $`\Phi(x,z)\ge 0`$.* By Lemma 3.16 and (3.17) $`E_{vlxz}\ge H_{vz}+E_{lxz}`$.
 - Answer $`\lbrace x,l\rbrace`$: partition $`\lbrace v,z\rbrace,\lbrace x,l\rbrace,\lbrace y\rbrace`$, $`E_{lxy}+E_{vyz}+E_{vlxz}\ge(E_{lxy}+E_{lxz})+H_{vz}\ge H_{lx}+H_{vz}`$.
 - Answer $`\lbrace z,l\rbrace`$: partition $`\lbrace v,l,z\rbrace,\lbrace x\rbrace,\lbrace y\rbrace`$, $`E_{vlyz}+E_{vlxz}\ge(E_{lyz}+E_{lxz})+H_{vz}\ge H_{lz}+H_{vz}`$.
 - Answer singles: partition $`\lbrace v,z\rbrace,\lbrace l\rbrace,\lbrace x\rbrace,\lbrace y\rbrace`$,

```math
E_{lxy}+E_{v+A}+E_{vlyz}+E_{vlxz}\ge\bigl[E_{lxy}+E_{lyz}+E_{lxz}\bigr]+E_{v+A}+H_{vz}\ge|u|^2-F_1(l+A)-E_A+E_{v+A}+H_{vz} .
```

 As in I(3) this is at least $`|u|^2-F_1(R)+H_{vz}`$, the difference is $`L_{v+A}-L_A\ge 0`$.

*Let $`\Phi(x,z)\lt 0`$.* Lemma 3.18 gives two possibilities for the base $`x,z`$. As $`x`$ beats $`\lbrace v,z\rbrace`$, we have $`c_{vz}\le c_{xz}c_{vx}`$. So $`z`$ does not beat $`\lbrace v,x\rbrace`$, since this would give $`c_{vx}\le c_{xz}c_{vz}\le c_{xz}^2c_{vx}`$. Hence $`z`$ beats $`\lbrace l,x\rbrace`$. We know $`X^x_z+X^x_v\le 1`$. If also $`X^z_x+X^z_l\le 1`$, then Lemma 3.17 for the base $`x,z`$ gives $`E_{vlxz}\ge H_{vz}+H_{lx}`$, and the partition $`\lbrace v,z\rbrace,\lbrace l,x\rbrace,\lbrace y\rbrace`$ is good. Now let $`X^z_x+X^z_l\gt 1`$. If $`z`$ beats $`\lbrace x,y\rbrace`$ with X-sum $`\le 1`$, use (M). If $`z`$ beats $`\lbrace l,y\rbrace`$ with X-sum $`\le 1`$, then $`E_{lyz}\ge H_{ly}`$, and the partition $`\lbrace v,z\rbrace,\lbrace l,y\rbrace,\lbrace x\rbrace`$ is good: $`E_{vxz}+E_{vlyz}\ge H_{vz}+H_{ly}`$. Otherwise Lemma 3.13 with the pivot $`z`$, the pair $`\lbrace x,l\rbrace`$ and the fourth line $`y`$ gives $`E_{xyz}+E_{lyz}\ge H_{yz}`$. This is a merged core pair in $`l+A`$; use (M).

(c) *Neither (a) nor (b).* Then Lemma 3.13 with the pivot $`x`$, the pair $`\lbrace y,v\rbrace`$ and the fourth line $`z`$ gives $`E_{xyz}+E_{vxz}\ge H_{xz}`$. This is a merged core pair in $`v+A`$; use (M). ∎

## 3.8 Five pairwise acute lines: a good pivot

**Proposition 3.20.** Let $`R`$ be five pairwise free lines in $`\mathbb R^4`$ and $`w\in R`$. Suppose $`w`$ beats no pair, and $`X^w_i+X^w_j\le 1`$ for all pairs $`i,j\in R-w`$. Then:

(i) For all $`p\ne q`$ in $`R-w`$

```math
F_2(R)\le|u|^2+L_{R-p}+L_{R-q}\qquad\text{or}\qquad F_2(R)\le 2|u|^2+L_{R\setminus\lbrace p,q\rbrace} .
```

(ii) For every $`p\in R-w`$ there is a $`q\in R-w`$, $`q\ne p`$, for which the first inequality holds.

*Proof.* Let $`A=R-w`$. Scale $`a_w=1`$ and use the notation of Section 3.5 with the pivot $`w`$. The four projected lines have $`a_i'\gt 0`$, and all their products are positive.

**Step 1 (projected lines).** We claim: for all $`p\ne q`$ in $`A`$

```math
F_2'(A)\le|u'|^2+L_{A-p}'+L_{A-q}'\quad\text{(3.18a)}\qquad\text{or}\qquad F_2'(A)\le 2|u'|^2+L_{A\setminus\lbrace p,q\rbrace}'\quad\text{(3.18b)},
```

and for every $`p`$ there is a $`q`$ with (3.18a).

If the four projected lines are pairwise free, then Proposition 3.15 (in the space orthogonal to $`x_w`$) gives a good partition of $`A`$. If $`p`$ and $`q`$ are in different classes $`K_p\ne K_q`$, then $`L_{A\setminus K_p}'\le L_{A-p}'`$ and $`L_{A\setminus K_q}'\le L_{A-q}'`$, the other $`m-2`$ cells have values $`\le|u'|^2`$, and $`(m-2)-(m-3)=1`$. This is (3.18a). If $`p,q`$ are in the same class, this class is $`\lbrace p,q\rbrace`$, $`m=3`$, and we get (3.18b). Every class has at most two lines, so for every $`p`$ there is a $`q`$ in another class.

Otherwise one projected line $`i`$ is covered by another one $`j`$. Let $`a,b`$ be the two others. Then $`H_{ij}'=t_i'`$ and

```math
F_2'(A)=F_1'(\lbrace j,a\rbrace)+F_1'(\lbrace j,b\rbrace)+F_1'(\lbrace a,b,i\rbrace)\le L_{ja}'+L_{jb}'+L_{abi}' .
```

The three sets are contained in $`A-i`$ and $`A-b`$; in $`A-i`$ and $`A-a`$; in $`A-j`$. So for each of the six choices of $`\lbrace p,q\rbrace`$ two different ones of the three sets avoid $`p`$ and $`q`$, respectively: for $`\lbrace i,j\rbrace`$ take $`ja`$ and $`abi`$, for $`\lbrace i,a\rbrace`$ take $`ja`$ and $`jb`$, for $`\lbrace i,b\rbrace`$ take $`jb`$ and $`ja`$, for $`\lbrace j,a\rbrace`$ take $`abi`$ and $`jb`$, for $`\lbrace j,b\rbrace`$ take $`abi`$ and $`ja`$, for $`\lbrace a,b\rbrace`$ take $`jb`$ and $`ja`$. The third set has a value $`\le|u'|^2`$. So (3.18a) holds for all $`p\ne q`$.

**Step 2 (back to $`R`$).** From $`t_i=t_i'+H_{iw}`$ and $`H_{ij}=H_{ij}'+K_{ij}`$ we get

```math
F_2(R)=3-S+F_2'(A),\qquad S=1-\sum_{i\in A}H_{iw}+\sum_{i\lt j,\ i,j\in A}K_{ij} .
```

For $`T\subset A`$ put $`e_T=1+L_T'-L_{T+w}`$. As $`|u|^2=1+|u'|^2`$, (3.18a) and (3.18b) give

```math
F_2(R)\le|u|^2+L_{R-p}+L_{R-q}+\bigl[e_{A-p}+e_{A-q}-S\bigr],\qquad F_2(R)\le 2|u|^2+L_{R\setminus\lbrace p,q\rbrace}+\bigl[e_{A\setminus\lbrace p,q\rbrace}-S\bigr] .
```

We show that both brackets are $`\le 0`$. For $`T\subset A`$ let $`X_T=\sum_{i\in T}X_i`$ and

```math
M(T)=\min_{y\ge 0}\Bigl[\sum_{i\in T}(1-q_i)(B_i-y_i)^2+\bigl(1-\textstyle\sum_{i\in T}c_iy_i\bigr)^2\Bigr] .
```

**Step 3 ($`e_T\le 0`$ if $`X_T\le 1`$, and $`e_T\le M(T)`$ if $`X_T\gt 1`$).** By (3.11), for every $`b\ge 0`$ on $`T`$,

```math
e_T\le L_T'-G(b)+\Bigl(\bigl(\textstyle\sum c_ib_i-1\bigr)^+\Bigr)^2 .
```

$`L_T'=\max_{b\ge 0}G(b)`$, because all products of the projected lines are positive. Let $`b^\ast`$ be a maximizer. Then $`b_i^\ast\le B_i`$, so $`\sum c_ib_i^\ast\le X_T`$. If $`X_T\le 1`$, take $`b=b^\ast`$: $`e_T\le 0`$. This includes all $`T`$ with two lines. (Also $`e_T\ge 0`$, but this is not needed.)

Let $`X_T\gt 1`$, let $`y`$ be the minimizer in $`M(T)`$ and $`\rho=\sum c_iy_i-1`$. The conditions for the minimum are $`(1-q_i)(B_i-y_i)=c_i\rho`$ if $`y_i\gt 0`$, and $`(1-q_i)B_i\le c_i\rho`$ if $`y_i=0`$. If $`\rho`$ were negative, all $`y_i`$ would be $`\gt B_i`$ and $`\rho\gt X_T-1\gt 0`$, a contradiction. So $`\rho\ge 0`$ and $`y_i\le B_i`$. Take $`b_i=\min(b_i^\ast,y_i)`$. Then $`(\sum c_ib_i-1)^+\le\rho`$. The mutual terms in $`G`$ do not get smaller when we pass from $`b^\ast`$ to $`b`$. The other terms are $`(1-q_i)\bigl[B_i^2-(B_i-b_i)^2\bigr]`$. They lose at most $`(1-q_i)(B_i-y_i)^2`$. So $`e_T\le M(T)`$.

**Step 4 ($`S\ge M(A)`$).** By Lemma 3.12(c),(b) $`K_{ij}\ge E_{wij}\ge h_{ij}`$ for all pairs of $`A`$. Let $`f_i`$, $`i\in A`$, be orthonormal vectors orthogonal to $`x_w`$ in a space of dimension $`5`$, and let $`\hat x_i=c_ix_w+\sqrt{1-q_i}\ f_i`$, $`\hat u=x_w+\sum_ia_i'f_i`$. Then $`\hat u\cdot\hat x_i=a_i`$ and $`\hat x_i\cdot\hat x_j=c_ic_j`$. By Lemma 3.3 (its proof holds in every dimension)

```math
\sum_it_i-\sum_{i\lt j}h_{ij}\ \le\ |\hat u|^2-\min_{y\ge 0}\Bigl|\hat u-\sum_iy_i\hat x_i\Bigr|^2=1+\sum_it_i'-M(A) .
```

As $`t_i-t_i'=H_{iw}`$, this says $`\sum h_{ij}\ge\sum H_{iw}-1+M(A)`$, so $`S\ge M(A)\ge 0`$.

So the second bracket of Step 2 is $`\le 0`$. For the first one it remains to show:

**Step 5.** *Let $`A=\lbrace p,q,a,b\rbrace`$, $`m_p=M(A-p)`$ if $`X_{A-p}\gt 1`$ and $`m_p=0`$ otherwise, and the same for $`q`$. Then $`M(A)\ge m_p+m_q`$.*

If $`X_A\le 1`$, then $`m_p=m_q=0`$. Let $`X_A\gt 1`$. Put $`Y_i=c_iy_i`$ and $`\omega_i=(1-q_i)/q_i`$. Then

```math
M(T)=\min_{Y\ge 0}\Bigl[\sum_{i\in T}\omega_i(X_i-Y_i)^2+\bigl(1-\textstyle\sum_{i\in T}Y_i\bigr)^2\Bigr] .
```

From now on $`Y`$ is the minimizer for $`T=A`$. Put $`D_i=X_i-Y_i`$ and $`\rho=\sum_AY_i-1`$. By Step 3 $`\rho\ge 0`$, $`D_i\ge 0`$, $`\omega_iD_i=\rho`$ if $`Y_i\gt 0`$, and $`\omega_iD_i\le\rho`$ if $`Y_i=0`$. Further let

```math
D_{ab}=D_a+D_b,\quad s=\omega_aD_a^2+\omega_bD_b^2\le\rho D_{ab},\quad\delta=1-X_a-X_b\ge 0,\quad\mu=1-Y_a-Y_b=\delta+D_{ab} .
```

So $`\rho=Y_p+Y_q-\mu`$ and $`M(A)=\omega_pD_p^2+\omega_qD_q^2+s+\rho^2`$. We use two bounds.

(B1) If $`\rho\ge Y_p`$, then $`m_p\le\omega_qD_q^2+s+(\rho-Y_p)^2`$. (Keep $`Y`$ on $`A-p`$.)

(B2) If $`\rho\lt Y_p`$ and $`X_{A-p}\gt 1`$, then $`m_p\le\theta_p^2(\omega_qD_q^2+s)`$, where $`\theta_p\in(0,1)`$ is defined by $`\sum_{i\in A-p}(X_i-\theta_pD_i)=1`$. (For $`\theta=1`$ this sum is $`1+\rho-Y_p\lt 1`$, for $`\theta=0`$ it is $`X_{A-p}\gt 1`$. Use $`X_i-\theta_pD_i\ge Y_i\ge 0`$ on $`A-p`$.)

The same bounds hold with $`p`$ and $`q`$ exchanged.

*(a) $`\rho\ge Y_p`$ and $`\rho\ge Y_q`$.* Then $`\rho-Y_p=Y_q-\mu\ge 0`$ and $`\rho-Y_q=Y_p-\mu\ge 0`$. By (B1) it is enough that

```math
s\le\rho^2-(\rho-Y_p)^2-(\rho-Y_q)^2=2Y_pY_q-\mu^2 .
```

And $`s\le\rho D_{ab}\le\rho\mu=\mu(Y_p+Y_q)-\mu^2\le 2Y_pY_q-\mu^2`$, because $`\mu\le Y_p`$ and $`\mu\le Y_q`$.

*(b)* $`\rho\lt Y_p`$ and $`\rho\ge Y_q`$ (the case with $`p,q`$ exchanged is the same). By (B1) $`m_q\le\omega_pD_p^2+s+(\rho-Y_q)^2\le M(A)`$. So let $`m_p\gt 0`$, hence $`X_{A-p}\gt 1`$.

If $`Y_q=0`$: the numbers $`X_a,X_b,\delta`$ at $`a,b,q`$ are $`\ge 0`$ and have the sum $`1`$, and $`\delta\lt X_q`$. So $`m_p\le\omega_q(X_q-\delta)^2\le\omega_qX_q^2`$. On the other hand $`M(A)=\omega_qX_q^2+\bigl[\omega_pD_p^2+s+\rho^2\bigr]`$, and the bracket is $`\ge M(A-q)\ge m_q`$.

If $`Y_q\gt 0`$: then $`\omega_qD_q=\rho`$. With $`\theta=\theta_p`$ we need, by (B1) and (B2),

```math
\theta^2s-(1-\theta^2)\rho D_q\ \le\ \rho^2-(\rho-Y_q)^2=Y_q(2\rho-Y_q) .
```

The right side is at least $`\rho Y_q`$. The definition of $`\theta`$ gives $`\theta D_{ab}=X_q-\theta D_q-\delta\le Y_q+(1-\theta)D_q`$. So the left side is at most $`\rho\bigl[\theta^2D_{ab}-(1-\theta^2)D_q\bigr]\le\rho\bigl[\theta Y_q+(1-\theta)D_q(\theta-1-\theta)\bigr]\le\rho Y_q`$.

*(c) $`\rho\lt Y_p`$ and $`\rho\lt Y_q`$.* Then $`Y_p,Y_q\gt 0`$ and $`\omega_pD_p=\omega_qD_q=\rho`$. If $`m_p=0`$ or $`m_q=0`$, the claim follows from (B2) for the other one. Otherwise we need

```math
\theta_p^2(\rho D_q+s)+\theta_q^2(\rho D_p+s)\ \le\ \rho D_p+\rho D_q+s+\rho^2 .
```

This is clear if $`\theta_p^2+\theta_q^2\le 1`$. If $`\theta_p^2+\theta_q^2\gt 1`$, then the difference of the two sides grows with $`s`$, so we may replace $`s`$ by $`\rho D_{ab}`$. We also replace $`\theta^2`$ by the larger number $`\theta`$ on the left. The definition of $`\theta_p`$ gives $`\theta_p(D_{ab}+D_q)=X_a+X_b+X_q-1=D_{ab}+D_q+Y_q-\mu`$, and in the same way $`\theta_q(D_{ab}+D_p)=D_{ab}+D_p+Y_p-\mu`$. If $`\rho=0`$, both sides are $`0`$. Otherwise left side minus right side, divided by $`\rho`$, is at most

```math
(D_{ab}+D_q+Y_q-\mu)+(D_{ab}+D_p+Y_p-\mu)-D_p-D_q-D_{ab}-\rho=D_{ab}-\mu=-\delta\le 0 ,
```

where we used $`Y_p+Y_q=\rho+\mu`$. ∎

## 3.9 Five pairwise acute lines: two certificates

Let $`R=\lbrace 0,1,2,3,4\rbrace`$ be five pairwise free lines in $`\mathbb R^4`$. A *longest* line is a line with the largest $`t_i`$.

**Proposition 3.21 (certificate A).** If a longest line beats a pair, then $`R`$ has a good partition.

**Proposition 3.22 (certificate B).** Let $`3`$ be a longest line. Suppose $`3`$ beats no pair, and each of the lines $`0,1,2`$ beats a pair or has a pair with an X-sum $`\gt 1`$. Then

```math
F_2(R)\le L_R+L_{R-3}+L_{R-4}\qquad\text{or}\qquad F_2(R)\le 2L_R+L_{R\setminus\lbrace 3,4\rbrace} .
```

Both statements follow from a finite list of linear inequalities between the numbers $`t_i`$, $`H_{ij}`$, $`Y^i_j`$, $`E_S`$ and $`|u|^2`$. We first prove these inequalities, then we explain the certificates.

### The inequalities

All pairs are free, and all numbers $`t_i`$, $`H_{ij}`$, $`Y^i_j`$, $`E_S`$ are $`\ge 0`$. The names in the last column are the names in the program. Four of them, `H<t`, `Y<t`, `H<YY` and `long3`, do not occur in the two certificates. The X-sums in the conditions are taken at the line $`p`$.

| | inequality | condition | name in the files |
|---|---|---|---|
| (R1) | $`H_{pr}\le t_p`$, $`\ Y^p_r\le t_p`$, $`\ H_{pr}=Y^p_r+Y^r_p`$ | none | `H<t`, `Y<t`, `H>YY`, `H<YY` |
| (R2) | $`L_S\le\lvert u\rvert^2`$, $`\ L_S\le L_{S+r}`$, $`\ E_S\le E_{S+r}`$ | none | `L<1`, `Lup`, `Eup` |
| (R3) | $`t_r\le t_p`$, $`\ Y^p_r\le Y^r_p`$, $`\ Y^p_r\le\frac12t_p`$ | $`t_p\ge t_r`$ | `long1`, `long2`, `long3` |
| (R4) | $`\sum_{r\in T}Y^p_r\ge t_p`$, or $`\le t_p`$ | X-sum of $`T`$ is $`\gt 1`$, or $`\le 1`$ | `sum>1`, `sum<1` |
| (R5) | $`E_{prs}\ge H_{rs}`$ | $`p`$ beats $`\lbrace r,s\rbrace`$, X-sum of $`r,s`$ is $`\le 1`$ | `S1` |
| (R6) | (3.14) or (3.15) for four lines | the partition is good | `merge`, `single` |
| (R7) | $`E_{pqr}+E_{pqs}\ge H_{pq}`$ | as in Lemma 3.13 | `C2` |
| (R8) | $`E_{vlxy}\ge E_{vxy}+E_{lxy}`$ | none of the two patterns of Lemma 3.18 | `glue` |
| (R9) | $`E_{vlxy}\ge H_{vy}+H_{lx}`$ | as in Lemma 3.17 | `path` |
| (R10) | $`E_{p+T}\ge\sum H_{ij}+\sum E_{pij}`$ | X-sum of the triple $`T`$ is $`\le 1`$ | `triple` |
| (R11) | $`\sum_{r\in T}E_{pqr}\ge H_{pq}`$ | X-sum of the triple $`T=R\setminus\lbrace p,q\rbrace`$ is $`\gt 1`$, $`p`$ beats no pair $`\lbrace q,r\rbrace`$, $`r\in T`$ | `XH` |

In (R10) the first sum runs over the pairs of $`T`$ that $`p`$ beats, the second sum over the pairs of $`T`$ that $`p`$ does not beat.

*Proof.* (R1) $`H_{pr}\le t_p`$ is known, $`X^p_r\lt 1`$ gives $`Y^p_r\le t_p`$. By (3.9) and (3.2) $`Y^p_r+Y^r_p=c_{pr}\bigl[a_p(a_r-c_{pr}a_p)+a_r(a_p-c_{pr}a_r)\bigr]/(1-c_{pr}^2)`$, and this is $`H_{pr}`$ by (3.3).

(R2) Section 3.2 and Lemma 3.3.

(R3) $`Y^p_r-Y^r_p=c_{pr}^2(t_r-t_p)/(1-c_{pr}^2)`$, and with $`c=c_{pr}`$, $`a_r\le a_p`$, $`X^p_r=c(a_r/a_p-c)/(1-c^2)\le c(1-c)/(1-c^2)=c/(1+c)\lt\frac12`$.

(R4) is the definition. (R5) is Lemma 3.12(a). (R6) is (3.14), (3.15). (R7) is Lemma 3.13.

(R8) If none of the two patterns of Lemma 3.18 holds, then $`\Phi(x,y)\ge 0`$, and Lemma 3.16 applies.

(R9) is Lemma 3.17.

(R11) By Lemma 3.14 $`\sum_rE_{pqr}\ge\sum_rX^p_rH_{pq}\ge H_{pq}`$.

(R10) Scale $`a_p=1`$ and use Section 3.5. If $`b\ge 0`$ on $`T`$ and $`\sum c_ib_i\le 1`$, then (3.11) and (3.12) give

```math
E_{p+T}\ \ge\ G(b)-F_1'(T)+\sum_{i\lt j,\ i,j\in T}K_{ij} .
```

If $`p`$ beats $`\lbrace i,j\rbrace`$, then $`H_{ij}'=0`$ and $`K_{ij}=H_{ij}`$. Otherwise $`K_{ij}\ge E_{pij}`$ by Lemma 3.12(c). So it is enough to find $`b`$ with $`0\le b_i\le B_i`$ and $`G(b)\ge F_1'(T)`$; then $`\sum c_ib_i\le\sum X_i\le 1`$. Let $`T=\lbrace v,l,x\rbrace`$ and $`c_{ij}'`$ the products of the projected lines.

* *$`p`$ beats no pair of $`T`$.* All $`c_{ij}'\gt 0`$. Take the maximizer $`b`$ of $`G`$ on $`b\ge 0`$. Then $`b_i\le B_i`$ and $`G(b)=L_T'\ge F_1'(T)`$ by Lemma 3.3.
* *$`p`$ beats all three pairs.* Take $`b=B`$. All mutual terms are $`\ge 0`$, so $`G(B)\ge\sum t_i'=F_1'(T)`$.
* *$`p`$ beats $`\lbrace v,l\rbrace`$ and $`\lbrace v,x\rbrace`$, not $`\lbrace l,x\rbrace`$.* Take $`b_v=B_v`$ and for $`(b_l,b_x)`$ the maximizer of the pair $`l,x`$ in the projection. Then $`G(b)\ge t_v'+L_{lx}'=F_1'(T)`$.
* *$`p`$ beats $`\lbrace v,l\rbrace`$, but not $`\lbrace v,x\rbrace`$ and not $`\lbrace l,x\rbrace`$.* We work with the projected unit vectors and coefficients $`\beta_i=\sqrt{1-q_i}\ b_i`$. Let $`\beta_v`$ be the coefficient of $`v`$ in a maximizer of the pair $`v,x`$, let $`\beta_l`$ be the coefficient of $`l`$ in a maximizer of the pair $`l,x`$, and $`\beta_x=(a_x'-P-R)^+`$ with $`P=c_{vx}'\beta_v\ge 0`$, $`R=c_{lx}'\beta_l\ge 0`$. All these coefficients are at most $`a_i'`$, so $`b_i\le B_i`$. With $`g(s)=(s^+)^2`$ and because $`c_{vl}'\le 0`$

```math
G(b)\ge\bigl[2a_v'\beta_v-\beta_v^2+g(a_x'-P)\bigr]+\bigl[2a_l'\beta_l-\beta_l^2+g(a_x'-R)\bigr]+g(a_x'-P-R)-g(a_x'-P)-g(a_x'-R) .
```

The two brackets are $`L_{vx}'`$ and $`L_{lx}'`$. As $`g`$ is convex, $`g(s-P-R)-g(s-P)-g(s-R)+g(s)\ge 0`$. So $`G(b)\ge L_{vx}'+L_{lx}'-t_x'=F_1'(T)`$, because $`H_{vl}'=0`$. ∎

### What the certificates say

Scale $`|u|=1`$. Every set $`R`$ determines the truth values of finitely many *switches*:

* $`b(p;r,s)`$: $`p`$ beats $`\lbrace r,s\rbrace`$;
* $`x(p;T)`$: the X-sum of $`T`$ at $`p`$ is $`\gt 1`$, for pairs and triples $`T`$;
* $`m(k,l;Q)`$ and $`s(Q)`$: for the four lines $`Q`$, (3.14) holds for $`k,l`$, and (3.15) holds;
* in B also $`o(p,r)`$: $`p`$ stands before $`r`$ in a fixed order of the lines by length, the longest first, equal lengths in any order.

The switches satisfy the following *logic clauses*:

* Two lines of a triple do not both beat the other two: $`c_{rs}\le c_{pr}c_{ps}`$ and $`c_{ps}\le c_{pr}c_{rs}`$ would give $`c_{rs}\le c_{pr}^2c_{rs}`$.
* If a pair has an X-sum $`\gt 1`$ at $`p`$, then every triple that contains it has one.
* For every four of the five lines one of the seven switches $`m,s`$ is true. This is Proposition 3.15.
* At a longest line no pair has an X-sum $`\gt 1`$, by (R3).
* In A we call the longest line $`0`$ and a pair that it beats $`\lbrace 3,4\rbrace`$.
* In B line $`3`$ beats nobody; for each of $`0,1,2`$ one switch $`b`$ or $`x`$ with a pair is true; $`o`$ is an order. The names $`0,1,2`$ are given such that $`0`$ stands before $`1`$ and $`1`$ before $`2`$.

Suppose the proposition is false for $`R`$. Then all partitions of $`R`$ into at least three classes fail (in A), or both inequalities of Proposition 3.22 fail (in B). Let $`\mathrm{eps}\gt 0`$ be the smallest amount by which they fail. This gives finitely many further linear inequalities. For a partition: $`F_2(R)-\sum_jL_{R\setminus K_j}+(m-3)-\mathrm{eps}\ge 0`$ (name `part`). In B: $`F_2(R)-L_R-L_{R-3}-L_{R-4}-\mathrm{eps}\ge 0`$ and $`F_2(R)-2L_R-L_{R\setminus\lbrace 3,4\rbrace}-\mathrm{eps}\ge 0`$ (names `cells1`, `cells2`).

**An item** of a certificate is a list of inequalities of the form "expression $`\ge 0`$" from the table and from the last paragraph, with positive rational multipliers. The program adds them up. In the sum all unknowns and the constant $`|u|^2=1`$ have coefficients $`\le 0`$, and $`\mathrm{eps}`$ has a coefficient $`\lt 0`$. As all unknowns are $`\ge 0`$ and $`\mathrm{eps}\gt 0`$, this is a contradiction. So the conditions of the inequalities in the item are not all true. This is a clause for the switches. The program does the same after renamings of the five lines: the 24 permutations that fix $`0`$ in A and the 6 permutations that fix $`3`$ and $`4`$ in B. The inequalities of an item use only that line $`0`$ (in A) or line $`3`$ (in B) is a longest line, and in B the special role of $`3`$ and $`4`$. So they stay true after these renamings, if the conditions are renamed too.

**The refutation.** The logic clauses and the clauses of the items together cannot be satisfied. The file contains a proof of this: a list of further clauses that ends with the empty clause. Each of them comes with a list of earlier clauses. If one assumes that the new clause is false, then the listed clauses, read in the given order, force one truth value after the other and end in a contradiction. The program checks exactly this. So no set $`R`$ exists for which the proposition is false.

**Example** (an item of certificate A with two inequalities). Suppose $`1`$ beats $`\lbrace 2,4\rbrace`$, $`4`$ beats $`\lbrace 1,3\rbrace`$, and both pairs have X-sums $`\le 1`$ at these pivots. By (R9) with $`x,y,v,l=1,4,2,3`$ we have $`E_{1234}\ge H_{24}+H_{13}`$. The partition $`\lbrace 0\rbrace,\lbrace 1,3\rbrace,\lbrace 2,4\rbrace`$ is good if $`E_{1234}+E_{024}+E_{013}\ge H_{13}+H_{24}`$. So it is good, and its failure by $`\mathrm{eps}\gt 0`$ is impossible. In the file this is the item `[["1","part 0 13 24"],["1","path 14 23"]]`. The clause says that one of the four assumptions is false. The other items are of the same kind, with up to 25 inequalities.

| | certificate A | certificate B |
|---|---|---|
| items | 33 | 446 |
| renamings | 24 | 6 |
| largest denominator of a multiplier | 4 | 10 |
| logic clauses | 102 | 136 |
| steps of the refutation | 53 | 3322 |

Section 3.12 describes the program. ∎ (Propositions 3.21 and 3.22)

**Proposition 3.23.** Let every line of $`V`$ be covered by at most one other line. Let $`V`$ have exactly five roots, let them be pairwise acute, and let there be at most two covered lines. Then $`F_2(V)\le 3|u|^2`$.

*Proof.* Let $`R`$ be the set of roots; they are pairwise free. Let $`l`$ be a longest root.

(a) *$`l`$ beats a pair.* Use Proposition 3.21 and Lemma 3.5.

(b) *$`l`$ beats no pair, and there is a root $`w`$ that is not a parent root and satisfies the assumptions of Proposition 3.20.* If there are two parent roots $`p,q`$, then each of them has exactly one child and there are no other covered lines. By Proposition 3.20(i) the family $`R-p,R-q`$ ($`m=2`$) or the family $`R\setminus\lbrace p,q\rbrace`$ ($`m=1`$) is good, and Lemma 3.5 applies. If there is only one parent root $`p`$, choose $`q`$ as in Proposition 3.20(ii). The family $`R-p,R-q`$ is good, $`p`$ is missing in the first cell, and $`m=2`$. So Lemma 3.5 applies, also if one covered line is the child of the other one. If there is no covered line, every good family is enough.

(c) *$`l`$ beats no pair, and there is no root as in (b).* By (R3) the X-sums of pairs at $`l`$ are $`\lt 1`$. So $`l`$ satisfies the assumptions of Proposition 3.20. Hence $`l`$ is a parent root. Call it $`3`$. If there is a second parent root, call it $`4`$, otherwise let $`4`$ be any other root. The roots $`0,1,2`$ are not parent roots, so each of them beats a pair or has a pair with an X-sum $`\gt 1`$. By Proposition 3.22 the family $`R,R-3,R-4`$ or the family $`R,R,R\setminus\lbrace 3,4\rbrace`$ is good. Both have $`m=3`$, and $`3`$ and $`4`$ are missing in at least one cell. Use Lemma 3.5. ∎

## 3.10 Six lines

In this section $`(V,u)`$ is the maximum from Section 3.4 with $`n=r=6`$. So $`|u|=1`$, there are six roots and no covered lines, all acute pairs are free, and $`F_2(V)=\lambda=3+\varepsilon`$ with $`\varepsilon\gt 0`$. Let $`N`$ be the graph on the six lines that joins the pairs which are **not** acute.

**Lemma 3.24.** Every line has at least two acute partners.

*Proof.* Near the ray of $`u`$ the function $`F_2`$ is a quadratic form of $`u`$, because all pairs keep their type. Its gradient at the maximum over the sphere is $`2\lambda u`$. The gradient of $`t_i`$ is $`2a_ix_i`$, that of $`L_{ij}=|P_{ij}u|^2`$ is $`2(b_{ij}x_i+b_{ji}x_j)`$. So

```math
\lambda u=\sum_ig_ix_i,\qquad g_i=2a_i-\sum_{j\text{ acute to }i}(a_i-b_{ij}) .
```

As $`a_i(a_i-b_{ij})=Y^i_j\le H_{ij}`$, Lemma 3.10(1) gives $`a_ig_i\ge\varepsilon\gt 0`$. Multiply by $`x_i`$ and drop the terms with $`c_{ij}\le 0`$: $`\lambda a_i\le g_i+\sum_{j\text{ acute to }i}c_{ij}g_j`$. If $`i`$ has no acute partner, then $`\lambda a_i\le 2a_i`$. If $`j`$ is the only one, then $`g_i=a_i+b_{ij}`$, $`g_j\le a_j+b_{ji}`$ and $`b_{ij}+c_{ij}b_{ji}=a_i`$. So $`\lambda a_i\le 2a_i+c_{ij}a_j\lt 3a_i`$. Both contradict $`\lambda\gt 3`$. ∎

**Lemma 3.25 (rotations).** Join two lines if they are exactly orthogonal, and call the connected components of this graph *pieces*. For a free pair put

```math
\psi_{ij}=\frac{H_{ij}+c_{ij}^2(1-2L_{ij})}{1-c_{ij}^2} .
```

Then the sum of $`\psi_{ij}`$ over all acute pairs whose lines are in different pieces is at most $`2\varepsilon`$.

*Proof.* We keep $`u`$ and rotate the lines of one piece by $`\exp(sB)`$, where $`B`$ is one of the six infinitesimal rotations of the coordinate planes of an orthonormal basis. Orthogonal pairs are in the same piece and remain orthogonal. All other pairs keep their type for small $`s`$. So $`F_2`$ is a smooth function of $`s`$ with a maximum at $`s=0`$, and its second derivative is $`\le 0`$. We add these second derivatives for the six $`B`$ and for all pieces.

*Two facts.* For a smooth function $`\varphi`$ on $`S^3`$ the sum of the second derivatives of $`\varphi(\exp(sB)x)`$ over the six $`B`$ does not depend on the orthonormal basis. If $`x`$ is a vector of the basis, three rotations fix $`x`$, and the three others move it along three orthogonal great circles. So the sum is the sum of the second derivatives along three orthogonal great circles through $`x`$.

(i) If $`\varphi`$ is a quadratic form, this sum is $`\sum_{e\perp x}\bigl(2\varphi(e)-2\varphi(x)\bigr)=2\ \mathrm{tr}\ \varphi-8\varphi(x)`$.

(ii) Let $`i,j`$ be a free pair and $`\varphi(x)=L_{ij}`$ as a function of $`x=x_i`$. Write $`x=\cos\theta\ x_j+\sin\theta\ \omega`$ with $`\omega\perp x_j`$, and $`v=u-a_jx_j`$. By (3.3) $`\varphi=t_j+(v\cdot\omega)^2`$. Along the great circle through $`x_j`$ this is constant. In a direction $`\eta`$ orthogonal to $`x_j`$ and $`\omega`$ the vector $`\omega`$ turns by an angle $`\tau`$ with $`\tan\tau=\tan s/\sin\theta`$, and the second derivative is $`\bigl(2(v\cdot\eta)^2-2(v\cdot\omega)^2\bigr)/\sin^2\theta`$. The sum over two such directions that are orthogonal to each other is $`\bigl(2|v|^2-6(v\cdot\omega)^2\bigr)/\sin^2\theta=(2+4t_j-6L_{ij})/(1-c_{ij}^2)`$, since $`|v|^2=1-t_j`$ and $`(v\cdot\omega)^2=L_{ij}-t_j`$.

Now $`F_2=2T-\sum(t_i+t_j-L_{ij})=-3T+\sum_{i\lt j}L_{ij}`$, where $`L_{ij}=t_i+t_j`$ for pairs that are not acute. By (i) every $`t_i`$ contributes $`2-8t_i`$. If both lines are rotated together, $`L_{ij}`$ depends only on the rotated vector $`u`$; by (i) it contributes $`4-8L_{ij}`$. For a pair that is not acute and in different pieces the contribution is the same, $`(2-8t_i)+(2-8t_j)`$. For a free pair in different pieces it is, by (ii) for $`i`$ and for $`j`$,

```math
\frac{4+4(t_i+t_j)-12L_{ij}}{1-c_{ij}^2}=\frac{4-8L_{ij}+4H_{ij}}{1-c_{ij}^2}=4-8L_{ij}+4\psi_{ij} .
```

The total is $`-3\sum_i(2-8t_i)+\sum_{i\lt j}(4-8L_{ij})+4\sum\psi_{ij}=24-8F_2(V)+4\sum\psi_{ij}=-8\varepsilon+4\sum\psi_{ij}`$, and it is $`\le 0`$. ∎

**Lemma 3.26.** For a free pair let $`m_{ij}=\min(H_{ij},\ t_i-H_{ij},\ t_j-H_{ij})\gt 0`$. Then $`\psi_{ij}\ge\frac34m_{ij}`$.

*Proof.* Let $`\alpha\ge\beta`$ be the angles between $`P_{ij}u`$ and the two lines. As the pair is free, $`P_{ij}u`$ lies between them, so $`\alpha,\beta\gt 0`$ and $`\alpha+\beta\lt\pi/2`$ is the angle of the lines. Write $`L=L_{ij}\le 1`$, $`c=\cos(\alpha+\beta)`$, $`s=2\sin\alpha\sin\beta`$. Then $`\cos(\alpha-\beta)=c+s`$, the $`t`$ of the two lines are $`L\cos^2\alpha`$ and $`L\cos^2\beta`$, and

```math
H=L(\cos^2\alpha+\cos^2\beta-1)=Lc(c+s) .
```

The two numbers $`t-H`$ are $`L\sin^2\beta`$ and $`L\sin^2\alpha`$, so $`m=\min\bigl(Lc(c+s),L\sin^2\beta\bigr)`$. Further

```math
\psi=\frac{(H-c^2L)+c^2(1-L)}{1-c^2}\ \ge\ \frac{Lcs}{1-c^2} .
```

If $`c\ge\frac13`$, then $`c/(1-c^2)\ge\frac38`$ and $`\psi\ge\frac38Ls\ge\frac34L\sin^2\beta`$, because $`\sin^2\beta\le s/2`$.

Let $`c\lt\frac13`$, $`y=1-c^2`$ and $`\varrho=\sin\beta/\sin\alpha\in(0,1]`$. By the law of cosines in the triangle with angles $`\alpha`$, $`\beta`$, $`\pi-\alpha-\beta`$ we have $`y=\sin^2\alpha\ (1+\varrho^2+2\varrho c)`$. So $`s=2\varrho y/(1+\varrho^2+2\varrho c)`$. If $`\varrho\le 8c/(3y)`$, then $`\frac34L\sin^2\beta=\frac38L\varrho s\le Lcs/y\le\psi`$. If $`\varrho\gt\varrho_0:=8c/(3y)`$, we show $`\psi\ge\frac34H`$. It is enough that $`4s\ge 3y(c+s)`$, that is $`s(1+3c^2)\ge 3cy`$, that is

```math
2\varrho-3c(1+\varrho^2)\ge 0 .
```

This is concave in $`\varrho`$. At $`\varrho=1`$ it is $`2-6c\gt 0`$. At $`\varrho=\varrho_0`$ it is $`\frac c{3y^2}(80y-9y^2-64)`$. The bracket is concave in $`y`$, it is $`0`$ for $`y=\frac89`$ and $`7`$ for $`y=1`$, so it is $`\ge 0`$ for $`\frac89\le y\le 1`$. ∎

**Lemma 3.27 (costs of a coloring).** Color the six lines with three colors such that every color class contains at most one acute pair. Let $`M`$ be the set of these acute pairs of equal color. Then $`\varepsilon\le\sum_{ij\in M}m_{ij}`$.

*Proof.* For any three sets $`B_1,B_2,B_3`$ of lines let $`n_i`$ be the number of these sets that contain $`i`$, and $`n_{ij}`$ the number of them that contain both $`i`$ and $`j`$. Counting gives

```math
F_2(V)=\sum_{k=1}^3F_1(B_k)+\sum_i(2-n_i)t_i+\sum_{i\lt j}(n_{ij}-1)H_{ij} . \tag{3.19}
```

Start with $`B_k`$ = the set of all lines that do not have color $`k`$. For some of the pairs $`ij\in M`$ we *move* one of the two lines, say $`i`$: if $`k`$ is the color of the pair, $`i`$ is taken out of the two sets that contain it and put into $`B_k`$ only. After this $`n_i=1`$ for the moved lines and $`n_i=2`$ for the others. A pair in $`M`$ has $`n_{ij}=2`$ if none of its lines is moved, and $`n_{ij}=0`$ if one of them is moved, because $`B_k`$ does not contain the partner. Other pairs of equal color have $`H_{ij}=0`$. A pair of different colors has $`n_{ij}=1`$ if at most one of its lines is moved, and $`n_{ij}=0`$ if both are. So by (3.19) and $`F_1\le 1`$

```math
3+\varepsilon=F_2(V)\le 3+\sum_{ij\in M}\bigl(H_{ij}\ \text{or}\ t_i-H_{ij}\ \text{or}\ t_j-H_{ij}\bigr) ,
```

where we are free to choose one of the three numbers for each pair of $`M`$. ∎

**Corollary 3.28.** There are no three colorings as in Lemma 3.27 whose sets $`M_1,M_2,M_3`$ are pairwise disjoint and contain only pairs that lie in different components of $`N`$.

*Proof.* Orthogonal pairs are edges of $`N`$. So lines in different components of $`N`$ are in different pieces. By Lemmas 3.27, 3.26 and 3.25

```math
3\varepsilon\le\sum_{M_1\cup M_2\cup M_3}m_{ij}\le\frac43\sum\psi_{ij}\le\frac83\varepsilon .
```

This contradicts $`\varepsilon\gt 0`$. ∎

**Proposition 3.29.** The case $`n=r=6`$ does not occur.

*Proof.* By Lemma 3.10(2) $`V`$ is not a union of three sets of pairwise non-acute lines.

**First tool.** *Five of the lines have exactly one non-acute pair, and the sixth line has at most two acute partners.* Then $`F_2(V)\le 3`$ by Proposition 3.19 and Corollary 3.8. So this does not occur.

**Second tool.** *Four lines $`Q`$ are pairwise acute, and the two others, $`y`$ and $`z`$, have sets $`A,B\subset Q`$ of acute partners in $`Q`$ with $`|A|,|B|\le 2`$.* By Proposition 3.15 $`Q`$ has a good partition with $`m\ge 3`$ classes. The line $`y`$ can be added to the cells $`Q\setminus K_j`$ and $`Q\setminus K_k`$ if $`A\subset K_j\cup K_k`$. If $`y,z`$ are not acute, then Lemma 3.6 gives $`F_2(V)\le 3`$. Let $`y,z`$ be acute. Then they must not use the same two cells. If $`A`$ lies in one class (this includes $`|A|\le 1`$), there are at least two possible choices for $`y`$, so we can avoid the choice for $`z`$. The same holds for $`B`$. If both $`A`$ and $`B`$ have their two lines in different classes, then the choices are determined; they agree only if $`A\cup B\subset K_j\cup K_k`$. This is impossible if $`A\cap B=\emptyset`$, because then $`A\cup B=Q`$. So the only remaining possibility is: *$`y,z`$ are acute, $`|A|=|B|=2`$ and $`A\cap B\ne\emptyset`$.*

**The list.** We now go through all graphs $`N`$.

*(I) Five lines are pairwise acute.* All edges of $`N`$ contain the sixth line, and by Lemma 3.24 there are at most three. So $`N`$ is empty or a star with one, two or three edges.

*(II) Not (I), but five lines, say $`0,1,2,3,4`$, have exactly one non-acute pair, say $`34`$.* By the first tool line $`5`$ has at least three acute partners. So it has at most two neighbors in $`N`$. If it has none, or exactly one and this is $`3`$ or $`4`$, then dropping $`3`$ or $`4`$ leaves five pairwise acute lines. The other possibilities are: one neighbor in $`\lbrace 0,1,2\rbrace`$, then $`N`$ consists of two disjoint edges; the neighbors $`3,4`$, then $`N`$ is a triangle; one neighbor in $`\lbrace 3,4\rbrace`$ and one in $`\lbrace 0,1,2\rbrace`$, then $`N`$ is a path with three edges; two neighbors in $`\lbrace 0,1,2\rbrace`$, then $`N`$ is a path with two edges and a disjoint edge.

*(III) Not (I) or (II), but four lines $`Q`$ are pairwise acute.* Then each of the two others has at most two acute partners in $`Q`$. By the second tool $`y,z`$ are acute, $`|A|=|B|=2`$, $`A\cap B\ne\emptyset`$. If $`A=B`$, then $`N`$ is a cycle with four edges. If $`|A\cap B|=1`$, then $`y`$ and $`z`$ have exactly one common neighbor in $`N`$, and $`N`$ is a path with four edges.

*(IV) No four lines are pairwise acute.* We show that $`N`$ is a cycle with five edges and a single point.

$`N`$ has no triangle. Suppose $`\Delta`$ is a triangle of $`N`$ and $`a,b,c`$ are the other lines. They are pairwise acute, otherwise there is a 3-coloring. Each line of $`\Delta`$ has a neighbor among $`a,b,c`$ in $`N`$, since no four lines are pairwise acute. None of $`a,b,c`$ is a neighbor of all of $`\Delta`$, otherwise there is a 3-coloring with a class of four lines. There are no three disjoint edges between $`\Delta`$ and $`\lbrace a,b,c\rbrace`$, otherwise there is a 3-coloring. By Hall's theorem [Di] two lines $`d,e`$ of $`\Delta`$ have only one neighbor in $`\lbrace a,b,c\rbrace`$ together, or the three lines of $`\Delta`$ have at most two neighbors together. In both cases two lines $`d,e`$ of $`\Delta`$ have a common neighbor, say $`a`$. The third line $`f`$ of $`\Delta`$ is not a neighbor of $`a`$, so it is a neighbor of $`b`$, say. Then $`\lbrace d,e,a\rbrace,\lbrace f,b\rbrace,\lbrace c\rbrace`$ is a 3-coloring, a contradiction.

$`N`$ has no three disjoint edges, otherwise there is a 3-coloring. By Tutte's theorem [Di] there is a set $`S`$ of lines such that $`N\setminus S`$ has more than $`|S|`$ components with an odd number of points, and then at least $`|S|+2`$ by parity. Points from different components are acute, so there are at most three components, and $`|S|\le 1`$. A component with three or more points contains two acute lines, because $`N`$ has no triangle. If $`|S|=1`$, there are three odd components with five points, so their sizes are $`1,1,3`$, and there are four pairwise acute lines. If $`|S|=0`$, the sizes are $`1,1,4`$ or $`1,2,3`$ or $`3,3`$ or $`1,5`$. In the first three cases there are four pairwise acute lines. In the last case the component with five points has no triangle and no three pairwise acute lines. So every point has at most two neighbors and at most two non-neighbors in it, and it is a cycle.

**The end.** Eleven graphs $`N`$ are left. For each of them the following table gives three colorings that contradict Corollary 3.28. The lines are $`0,\dots,5`$, and $`01\vert 23\vert 45`$ means the color classes $`\lbrace 0,1\rbrace,\lbrace 2,3\rbrace,\lbrace 4,5\rbrace`$.

| $`N`$ | edges of $`N`$ | $`M_1`$ from | $`M_2`$ from | $`M_3`$ from |
|---|---|---|---|---|
| empty | none | 01, 23, 45 from 01\|23\|45 | 02, 14, 35 from 02\|14\|35 | 03, 15, 24 from 03\|15\|24 |
| one edge | 45 | 01, 23 from 01\|23\|45 | 02, 13 from 02\|13\|45 | 03, 12 from 03\|12\|45 |
| star, two edges | 35, 45 | 01, 23 from 01\|23\|45 | 02, 13 from 02\|13\|45 | 03, 12 from 03\|12\|45 |
| star, three edges | 25, 35, 45 | 02, 13 from 02\|13\|45 | 03, 14 from 03\|14\|25 | 04, 12 from 04\|12\|35 |
| two disjoint edges | 23, 45 | 01 from 01\|23\|45 | 02, 13 from 02\|13\|45 | 03, 12 from 03\|12\|45 |
| triangle | 34, 35, 45 | 01 from 01\|2\|345 | 02 from 02\|1\|345 | 12 from 0\|12\|345 |
| path, three edges | 24, 35, 45 | 01 from 01\|24\|35 | 02, 13 from 02\|13\|45 | 03, 12 from 03\|12\|45 |
| path, two edges, and an edge | 12, 35, 45 | 01, 23 from 01\|23\|45 | 03 from 03\|12\|45 | 04 from 04\|12\|35 |
| cycle, four edges | 23, 24, 35, 45 | 01 from 01\|23\|45 | 02, 13 from 02\|13\|45 | 03, 12 from 03\|12\|45 |
| path, four edges | 13, 24, 35, 45 | 01 from 01\|24\|35 | 02 from 02\|13\|45 | 05 from 05\|13\|24 |
| cycle, five edges | 12, 13, 24, 35, 45 | 01 from 01\|24\|35 | 02 from 02\|13\|45 | 03 from 03\|12\|45 |

In every row the three sets are disjoint, all other pairs inside color classes are edges of $`N`$, and the two lines of each pair in $`M_1,M_2,M_3`$ are in different components of $`N`$. ∎

*Check by computer.* There are 156 graphs with six points up to renaming. For 37 of them the acute graph is not 3-colorable. The program `six_roots.py` lists these 37 graphs and finds for each of them the argument that closes it: 6 by the first tool, 18 by the second tool, 2 by Lemma 3.24, and the 11 graphs of the table by Corollary 3.28.

## 3.11 End of the proof of Theorem 3.1

Suppose Theorem 3.1 is false and take $`(V,u)`$ from Section 3.4. By Lemma 3.10(1) every line is covered by at most one other line. By Lemma 3.10(5) there are four, five or six roots.

* *Four roots.* By Lemma 3.11 they are pairwise acute, hence pairwise free. Proposition 3.15 gives a good partition, and Lemma 3.5 gives $`F_2(V)\le 3`$.
* *Five roots.* Then $`n\le 7`$, so there are at most two covered lines. In case (i) of Lemma 3.11 use Proposition 3.15 for the four pairwise acute roots, then Corollary 3.8 for the fifth root and Lemma 3.5 for the covered lines. In case (ii) use Proposition 3.19 and Lemma 3.5. In case (iii) use Proposition 3.23.
* *Six roots.* Then $`n=6`$, and this is excluded by Proposition 3.29.

In all cases we have a contradiction to $`F_2(V)=3+\varepsilon`$. So Theorem 3.1 holds, and with Section 3.1 also Theorem 3. ∎

## 3.12 The programs

The folder `programs3` contains the following files. All programs use Python 3 (we used 3.13.15). Only `test_rows.py` needs a further package.

| file | content |
|---|---|
| `check_certificates.py` | exact check of certificates A and B (Propositions 3.21 and 3.22), integers and fractions only |
| `certificate_A.json`, `certificate_B.json` | the items (multipliers as fractions, names of the inequalities) and the refutations |
| `six_roots.py` | cross-check of the list of graphs in Section 3.10 |
| `second_checker.py` | second checker for both certificates, not part of the proof |
| `compare_and_damage.py` | compares the two checkers and damages the certificates at random, not part of the proof |
| `test_rows.py` | floating-point test of the inequalities on random sets, not part of the proof (needs numpy) |
| `README.md` | how to run, expected output, SHA-256 of the files above |

`check_certificates.py` contains the table of Section 3.9 as a function `row`: a name with line numbers gives a linear expression and its conditions. The file does not contain expressions, only names and multipliers. So a wrong inequality cannot come from the certificate files. The function `check_item` adds the inequalities of an item and checks the signs of the sum. The function `logic` writes down the logic clauses. The function `follows` checks one step of the refutation. How the certificates were found plays no role for the proof.

**Runs** (24 December 2026, Python 3.13.15, Windows 11, one thread). `python check_certificates.py`, 9 seconds:

```
certificate A: 33 items, 24 renamings, 792 checked combinations, largest denominator 4, 102 logic clauses, refutation with 53 steps: CORRECT
certificate B: 446 items, 6 renamings, 2676 checked combinations, largest denominator 10, 136 logic clauses, refutation with 3322 steps: CORRECT
```

`python six_roots.py`, 1 second, last line:

```
graphs with 6 vertices: 156, not 3-colorable: 37, closed by (a) 6, (b) 18, (c) 2, (d) 11, open 0
```

`python test_rows.py 3000 1` and `python test_rows.py 3000 2`, 3 minutes each, last lines:

```
rows below -1e-9: 0, false logic clauses: 0, smallest best slack of the claims: A 1.43e-01, B 1.09e-01
rows below -1e-9: 0, false logic clauses: 0, smallest best slack of the claims: A 1.38e-01, B 6.66e-02
```

**A second checker.** `second_checker.py` was written by another AI agent from the table and the list in Section 3.9. Its author had read `check_certificates.py` and took from it the order of the numbers in a name and the order of the clauses, but no other code. `python second_checker.py` (3 seconds) accepts both certificates. `python second_checker.py solve` (5 seconds) does not use the refutations in the files: a small solver finds that the clauses contradict each other.

As a control we damaged both certificates at random (A 160 times, B 80 times: multipliers, inequalities, line numbers, literals, steps, hints). Both checkers gave the same answer every time. Both refused 236 changes; the other 4 only wrote the same inequality in another way. `python compare_and_damage.py` repeats this in 15 minutes. It also compares the meaning of all 7828 names of inequalities in the two programs and finds no difference.

**SHA-256.**

```
78727879d8c442d593a89ffd3d3589c2b97a24747116d2cbdd2443f1cf9e2ce5  check_certificates.py
e5e5fde62adab495c655569caf522be0497b1d0f095f86a45360b117c41ecce9  certificate_A.json
0548d5ed289f969b90818968fe08b1ca5ddb521829459204df1bde6fb641f867  certificate_B.json
4f98aa49dddf80a514e8bf0280327b7aefbd17f9c211cada4b604985a10b89c3  six_roots.py
8651dbf0012699cb19c8dcfec3a78dc166ac473b411873c7993ef423b6fc9fcc  test_rows.py
dc02ebf47badac64616f9207a33f3ab05a3896a420f8076a4ebc13d457ca22c9  second_checker.py
1214afc0c077424c88e62da88c7cc9cdfc5e7875d3cf4794331aee1b6b444252  compare_and_damage.py
```

## 3.13 What is by hand, what a program checks, what a reader has to trust

**By hand.** Sections 3.1 to 3.8, the inequalities (R1) to (R11) and the logic clauses in Section 3.9, Section 3.10 with the table of eleven graphs, Section 3.11.

**By a program.** Only this: for each item of the two certificates the sum of the listed inequalities has the claimed signs, and the resulting clauses together with the logic clauses contradict each other. This is a computation with fractions with small denominators and a finite check of clauses. In principle certificate A can be checked by hand.

**What a reader has to trust.**

* That the function `row` and the function `logic` say the same as the table and the list in Section 3.9. These are about 80 lines, and they have to be read. The second checker agrees with them, but its author had read them.
* The Python interpreter with its modules `fractions`, `json` and `itertools`, and the computer.
* The hand proofs. So far only AI agents of one project have read them. No proof assistant has checked them.

The program `test_rows.py` tests the inequalities, the logic clauses and the two propositions on random sets. It found no violation. A test is not a proof.

## 3.14 Two remarks

**The inequality is sharp in $`\mathbb R^4`$.** Let $`e_1,e_2,e_3,f`$ be an orthonormal basis and $`0\le p\lt 1`$. Take the six lines $`y_i=e_i`$, $`x_i=\sqrt{1-p}\ e_i+\sqrt p\ f`$ and the vector

```math
u=\frac{\sqrt{1-p}}{1+p}(e_1+e_2+e_3)+\frac{2\sqrt p}{1+p}\ f .
```

Then $`u\cdot x_i=1`$, $`u\cdot y_i=\sqrt{1-p}/(1+p)`$ and $`|u|^2=(3+p)/(1+p)^2`$. The line $`x_i`$ covers $`y_i`$, so $`H(x_i,y_i)=(1-p)/(1+p)^2`$. For $`i\ne j`$ we have $`x_i\cdot x_j=p`$, $`H(x_i,x_j)=2p/(1+p)`$, and all other pairs are orthogonal. So

```math
F_2=6+\frac{3(1-p)}{(1+p)^2}-\frac{6p}{1+p}=\frac{9+3p}{(1+p)^2}=3|u|^2 .
```

There is equality for every $`p`$. So there is no room for rough estimates.

**The inequality is false in $`\mathbb R^5`$.** Let $`e_1,\dots,e_4,f`$ be an orthonormal basis of $`\mathbb R^5`$. Take the eight lines $`y_i=e_i`$, $`x_i=\sqrt{7/8}\ e_i+\sqrt{1/8}\ f`$, $`i=1,\dots,4`$, and

```math
u=\tfrac45(e_1+e_2+e_3+e_4)+\bigl(\sqrt 8-\tfrac45\sqrt 7\bigr)f .
```

Then $`u\cdot y_i=\frac45`$, $`u\cdot x_i=1`$ and $`|u|^2=\frac{64}{25}+8+\frac{112}{25}-\frac{16}5\sqrt{14}=\frac{376}{25}-\frac{16}5\sqrt{14}`$. The line $`x_i`$ covers $`y_i`$, because $`\frac45\le\sqrt{7/8}`$, so $`H(x_i,y_i)=\frac{16}{25}`$. The six pairs $`x_i,x_j`$ are free with $`x_i\cdot x_j=\frac18`$ and $`H=2-\frac2{1+1/8}=\frac29`$. All other pairs are orthogonal. So

```math
F_2=2\cdot 4\Bigl(1+\frac{16}{25}\Bigr)-4\cdot\frac{16}{25}-6\cdot\frac29=\frac{692}{75},\qquad 3|u|^2=\frac{1128}{25}-\frac{48}5\sqrt{14} .
```

Now $`\frac{692}{75}\gt\frac{1128}{25}-\frac{48}5\sqrt{14}`$ is equivalent to $`\sqrt{14}\gt\frac{673}{180}`$, that is to $`14\cdot 180^2=453600\gt 452929=673^2`$, which is true. So Theorem 3.1 is false for $`d=5`$, and hence for every $`d\ge 5`$. This does not refute the conjecture for $`2d\lt N\lt 3d`$ lines. It only shows that the inequality for each single $`u`$ cannot prove it there. In our proof the dimension enters in three places: in the trace in Lemma 3.10(4), in Case 4 of Proposition 3.15, and in Lemma 3.25.
