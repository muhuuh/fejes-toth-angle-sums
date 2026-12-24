# Part 1. The bound for measures in dimensions 4 to 52

[Homepage](README.md) · [Illustrated guide](ONE_PAGER.md) · [Full proof](part0_intro.md) · [Verify](VERIFY.md) · [History and credit](HISTORY.md)

**What is used but not proved here.** No step is known to fail.

1. The bound $`(M_3)`$ in $`\mathbb R^3`$: the mean of $`\kappa`$ over two independent lines is at least $`1/3`$. It is a theorem of Chen, Hu and Xu [CHX]. The induction starts there.
2. Two classical theorems: Schoenberg's theorem on positive definite functions on spheres [Sch], and the theorem of Maxfield and Minc on nonnegative positive semidefinite matrices of size at most four [MM].
3. The inequality for three lines (Proposition 1.12) is proved by a computer in double precision interval arithmetic. The accuracy of the C library functions sin, cos, arcsin, arctan is trusted. It was tested on samples, not proved. The compiler and the processor are trusted too. Section 1.18 has the full list.

Some letters are used again with another meaning in a later section. Each section says what they mean.

## 1.1 Statement

Lines go through the origin of $`\mathbb R^d`$ and are given by unit vectors. The unit of angle is $`90`$ degrees unless we say "radians". For two lines $`x,y`$ let

```math
\alpha(x,y)=\frac2\pi\arccos|\langle x,y\rangle|\in[0,1],\qquad \kappa(x,y)=1-\alpha(x,y)=\frac2\pi\arcsin|\langle x,y\rangle| .
```

A measure is a Borel measure on the compact space of lines of $`\mathbb R^d`$. For $`N`$ lines $`V=(x_1,\dots,x_N)`$, repetitions allowed, let $`\kappa(V)=\sum_{i \lt j}\kappa(x_i,x_j)`$. For $`N=dk+r`$ with $`0\le r \lt d`$ let $`T_d(N)=\frac{dk(k-1)}2+rk`$.

**Theorem 1.** Let $`4\le d\le 52`$ and let $`\mu`$ be a probability measure on the lines of $`\mathbb R^d`$.

(a) We have

```math
(M_d)\qquad \int\int\kappa(x,y)\ d\mu(x)\ d\mu(y)\ \ge\ \frac1d .
```

(b) Equality holds if and only if there is an orthogonal decomposition $`\mathbb R^d=V_1\oplus\dots\oplus V_r`$ into lines and planes with these three properties. The measure $`\mu`$ is carried by the lines that lie in one of the $`V_i`$. The lines in $`V_i`$ have mass $`\dim V_i/d`$. For each plane $`V_i`$ the restriction of $`\mu`$ to the lines of $`V_i`$ is invariant under the quarter turn of $`V_i`$.

(c) Let $`d`$ divide $`N`$. Then $`\kappa(V)\ge T_d(N)`$ for all $`N`$ lines $`V`$ in $`\mathbb R^d`$, repetitions allowed. Equality holds if and only if $`\mathbb R^d`$ is an orthogonal sum of lines and planes such that each of these lines occurs exactly $`N/d`$ times in $`V`$, and each of these planes contains exactly $`2N/d`$ lines of $`V`$, counted with multiplicity, which form a multiset that is invariant under the quarter turn of the plane.

The proof is an induction on $`d`$. The step uses $`(M_{d-1})`$ and an inequality for three lines. Three lines have three parameters in every dimension, and the inequality does not contain $`d`$. A program proves it for four sets of constants. All $`d`$ from $`4`$ to $`52`$ follow by interpolation.

**By hand:** sections 1.2 to 1.9, all lemmas in sections 1.10 to 1.13, and sections 1.15 to 1.17. **By exact rational arithmetic:** the positivity in section 1.6. **By interval arithmetic in double precision:** the claims in sections 1.10 to 1.13 that are marked "(boxes)".

The method is the three-point method of Bachoc and Vallentin [BV].

## 1.2 Averaging over a third line

**Lemma 1.1.** Suppose that for every line $`z`$ there is a function $`K_z(x,y)=K_z(y,x)`$ of two lines, continuous in $`(x,y,z)`$, such that

- (P) $`\int\int K_z(x,y)\ d\nu(x)\ d\nu(y)\ge0`$ for every line $`z`$ and every finite positive measure $`\nu`$,
- (I) $`F(x,y,z):=\alpha(x,y)+\alpha(y,z)+\alpha(z,x)+K_z(x,y)+K_x(y,z)+K_y(z,x)\le 3\left(1-\frac1d\right)`$ for all lines $`x,y,z`$.

Then $`(M_d)`$ holds. If $`\mu`$ has equality in $`(M_d)`$, then $`F=3(1-1/d)`$ for all $`x,y,z`$ in the support of $`\mu`$.

*Proof.* Integrate $`F`$ over $`\mu^3`$. The three terms $`\alpha`$ give $`3\int\int\alpha\ d\mu\ d\mu`$. Each of the three terms $`K`$ gives a number that is at least $`0`$ by (P). So

```math
3\int\int\alpha\ d\mu\ d\mu\ \le\ \int\int\int F\ d\mu^3\ \le\ 3\left(1-\frac1d\right) ,
```

and $`\kappa=1-\alpha`$. If the outer terms are equal, then $`F=3(1-1/d)`$ almost everywhere for $`\mu^3`$. $`F`$ is continuous and the support of $`\mu^3`$ is the third power of the support of $`\mu`$, so this holds on the whole support. ∎

## 1.3 The functions

**Piecewise linear functions.** Let $`h_0=0`$, $`h_1=\frac18`$, $`h_2=\frac14`$, $`h_3=\frac12`$ and $`L_c=h_{c+1}-h_c`$, so $`L_0=L_1=\frac18`$ and $`L_2=\frac14`$. The cell $`c\in\lbrace0,1,2\rbrace`$ is $`[h_c,h_{c+1}]`$, and its mirror cell is $`[1-h_{c+1},1-h_c]`$. For $`t\in[0,1]`$ let

- $`w_c(t)=\min\big(\max(\min(t,1-t)-h_c,\ 0),\ L_c\big)`$,
- $`l_c(t)`$ = length of the part of $`[0,t]`$ that lies in the cell $`c`$ or in its mirror cell.

So $`w_c(1-t)=w_c(t)`$, $`l_c(t)+l_c(1-t)=2L_c`$, $`l_c(0)=w_c(0)=w_c(1)=0`$, $`l_c(1)=2L_c`$, $`\sum_cw_c(t)=\min(t,1-t)`$ and $`\sum_cl_c(t)=t`$. For $`P,S\in[0,1]`$ let

```math
b_c(P,S)=\min(w_c(P),w_c(S))-\frac{w_c(P)\ w_c(S)}{L_c},
```

and let $`\varepsilon(P,S)=-1`$ if $`\frac12`$ lies strictly between $`P`$ and $`S`$, and $`\varepsilon(P,S)=1`$ otherwise. If $`P=\frac12`$ or $`S=\frac12`$, then $`b_c(P,S)=0`$ for all $`c`$. So $`\varepsilon b_c`$ is continuous.

**The kernels.** Put

```math
e(t)=\big(l_0(t),l_1(t),l_2(t),\cos\pi t-1\big),\qquad o(t)=\big(w_0(t),w_1(t),w_2(t),\sin\pi t\big),\qquad l(t)=\big(l_0(t),l_1(t),l_2(t)\big).
```

The constants are two numbers $`\eta,m`$, symmetric matrices $`N_2,N_3`$ of size $`4`$ and $`N_M`$ of size $`3`$, and vectors $`t_2,t_3,t_M\in\mathbb R^3`$. The vectors $`e(t),o(t),l(t)`$ are used as columns. The constants define

```math
A_2(P,S)=e(P)^TN_2\ e(S)+\varepsilon(P,S)\sum_ct_{2,c}\ b_c(P,S),
```

```math
A_3(P,S)=o(P)^TN_3\ o(S)+\sum_ct_{3,c}\ b_c(P,S),
```

```math
M(P,S)=l(P)^TN_M\ l(S)+\varepsilon(P,S)\sum_ct_{M,c}\ b_c(P,S).
```

With $`g_0(t)=\cos\pi t-1+2t`$ let

```math
E(P,S)=\frac\eta4\big(g_0(P)+g_0(S)\big)+\frac{1+\eta}2\big(|1-P-S|-|P-S|\big)-\frac\eta2\cos\pi P\cos\pi S,
```

```math
O(P,S)=(1+\eta)\min(P,S,1-P,1-S)-\frac\eta2\sin\pi P\sin\pi S .
```

All these functions are symmetric and continuous on $`[0,1]^2`$. Moreover

```math
O(0,S)=A_2(0,S)=A_3(0,S)=M(0,S)=0,\qquad O(1,S)=A_3(1,S)=0. \tag{1.1}
```

## 1.4 The constants

There are four sets of constants. All numbers are rational. They are printed as fractions in four short files.

| set | $`d`$ | $`\eta`$ | $`m`$ | file | SHA-256 of the file |
|---|---|---|---|---|---|
| X4 | 4 | 1/2 | 1/2 | `data/X4.json` | `3b9a225a226171cb064bfdba8375920b0581876ad9b359a158c11f69650993c9` |
| X8 | 8 | 1/2 | 5/6 | `data/X8.json` | `3cd557f4d5c8f725bcbcfb227cf06ff1b2e0ea048d5a1afc0101a385e553e495` |
| Y8 | 8 | 1 | 2/3 | `data/Y8.json` | `80bea553f51a8602bb1595a0967802993f8f08077eb5675b83e73a7c7f3cf61e` |
| Y52 | 52 | 1 | 24/25 | `data/Y52.json` | `8b2548e5d966f16ccf22e0e2ddb70f835265f4b2b48daf2c6a479013cd46bfcb` |

The keys in the files are `n` $`=d`$, `nodes` $`=(h_0,\dots,h_3)`$, `eta`, `m`, `N2`, `t2`, `N3`, `t3`, `NM`, `tM`. How the constants were found does not matter for the proof.

**Relations.** Let $`a_1=-(N_2\ e(1))_0`$ and $`m_1=-(N_M\ l(1))_0`$. Here $`e(1)=(\frac14,\frac14,\frac12,-2)`$ and $`l(1)=(\frac14,\frac14,\frac12)`$, and the index $`0`$ is the index of $`l_0`$. We use five exact relations.

- (E1) $`\eta=\frac{d-2}2(1-m)`$.
- (E2) $`A_2(1,1)=1-m`$ and $`M(1,1)=m`$.
- (E3) $`A_2(1,S)+M(1,S)=E(1,S)+\frac12+\frac{1-m}4\ g_0(S)`$ for all $`S\in[0,1]`$.
- (E4) $`1+\eta=t_{2,0}+t_{M,0}`$.
- (E5) $`2(a_1+m_1)=m-3-3\eta`$.

*(E3) as a finite list of equations.* We have $`b_c(1,S)=0`$ and $`g_0(S)=(\cos\pi S-1)+2\sum_cl_c(S)`$ and $`g_0(1)=0`$, so

```math
E(1,S)=\frac\eta4g_0(S)+\frac{1+\eta}2(2S-1)+\frac\eta2\cos\pi S .
```

Compare the coefficients of $`1`$, $`l_c(S)`$ and $`\cos\pi S-1`$ in (E3). The constant term is $`-\frac{1+\eta}2+\frac\eta2+\frac12=0`$. So (E3) is equivalent to

```math
(N_2\ e(1))_c+(N_M\ l(1))_c=\frac{3+3\eta-m}2\quad(c=0,1,2),\qquad (N_2\ e(1))_3=\frac{3\eta}4+\frac{1-m}4 .\tag{1.2}
```

(E5) is the case $`c=0`$ of (1.2). So (E5) follows from (E3). We list it because we use it by itself.

(E2), (1.2), (E4), (E5) and (E1) are equations between rational numbers. The programs of section 1.6 check them exactly for all sets that we use.

**Interpolation.** For $`4\le d\le 8`$ let

```math
X(d)=t\cdot X4+(1-t)\cdot X8,\qquad t=\frac{8-d}{2(d-2)},
```

and for $`8\le d\le52`$ let

```math
X(d)=t\cdot Y8+(1-t)\cdot Y52,\qquad t=\frac3{22}\cdot\frac{52-d}{d-2} .
```

This means that $`m,N_2,N_3,N_M,t_2,t_3,t_M`$ are the convex combinations with weights $`t`$ and $`1-t`$, and $`\eta`$ is unchanged ($`\eta`$ is the same at both ends). For $`d=8`$ there are two sets, X8 and Y8. Each of them works.

**Lemma 1.2.** (i) $`X(d)`$ satisfies (E1) to (E5) for the dimension $`d`$. (ii) For fixed $`\eta`$ the functions $`E`$ and $`O`$ are fixed, and $`A_2,A_3,M`$ are affine in the other constants. So every expression that is affine in $`(A_2,A_3,M)`$ takes for $`X(d)`$ the convex combination of its values at the two ends.

*Proof.* (ii) is clear from the definitions. For fixed $`\eta`$, the relations (E2) to (E5) are affine in $`(m,N_2,N_3,N_M,t_2,t_3,t_M)`$, so they pass to convex combinations. (E1) says $`1-m=\eta\nu`$ with $`\nu=2/(d-2)`$. This is linear in $`\nu`$. The values of $`\nu`$ for $`d=4,8,52`$ are $`1,\frac13,\frac1{25}`$. The weights are chosen such that $`\nu(d)=t+\frac{1-t}3`$ in the first case and $`\nu(d)=\frac t3+\frac{1-t}{25}`$ in the second case. ∎

## 1.5 The kernels $`K_z`$ in dimension $`d`$

Let $`d\ge4`$, let constants with (E1) to (E5) be given, and put

```math
\beta=\frac{d-2}{d-1},\qquad c_d=\frac12-\frac1d,
```

```math
C_2=\frac{d-2}{d-1}A_2,\qquad C_3=\frac{d-2}{d+1}A_3,\qquad C_1=O-C_3,\qquad C_0=c_d+E-\beta(A_2+M).
```

Let $`P_2,P_3`$ be the Gegenbauer polynomials of $`\mathbb R^{d-1}`$ with value $`1`$ at $`1`$:

```math
P_2(s)=\frac{(d-1)s^2-1}{d-2},\qquad P_3(s)=\frac{(d+1)s^3-3s}{d-2}.
```

Fix a line $`z`$. For lines $`x,y`$ choose unit vectors with $`\langle x,z\rangle\ge0`$ and $`\langle y,z\rangle\ge0`$. Let $`P=\alpha(x,z)`$ and $`S=\alpha(y,z)`$. Let $`\psi\in[0,2]`$ be the angle between the orthogonal projections of the two vectors to $`z^\perp`$, in units of $`90`$ degrees, and let $`\psi'=\min(\psi,2-\psi)`$. This is the angle between the two projected lines. We write $`\cos\psi`$ for the cosine of this angle. Define

```math
K_z(x,y)=C_0+C_1\cos\psi+C_2\ P_2(\cos\psi)+C_3\ P_3(\cos\psi)+M\ (\beta-\psi') ,
```

where $`C_0,C_1,C_2,C_3,M`$ are taken at $`(P,S)`$.

*This is well defined and continuous.* If $`x=z`$ or $`y=z`$, then $`\psi`$ is not defined, but by (1.1) all functions that multiply an expression in $`\psi`$ are $`0`$ there. If $`x`$ is orthogonal to $`z`$, the vector $`x`$ is defined only up to its sign. The change of sign replaces $`\cos\psi`$ by $`-\cos\psi`$ and leaves $`\psi'`$ unchanged. The odd terms have the factors $`C_1(1,S)=C_3(1,S)=0`$. So $`K_z(x,y)`$ is a continuous function of the three lines, and it is symmetric in $`x,y`$.

**Lemma 1.3 (reduced form).** We have

```math
K_z(x,y)=c_d+E+O\cos\psi-\sin^2\psi\ A_2-\sin^2\psi\cos\psi\ A_3-M\psi' .
```

Hence $`F(x,y,z)-3\left(1-\frac1d\right)=G(x,y,z)`$ with

```math
G=\alpha(x,y)+\alpha(y,z)+\alpha(z,x)-\frac32+k_z(x,y)+k_x(y,z)+k_y(z,x),\qquad k=E+O\cos\psi-\sin^2\psi\ A_2-\sin^2\psi\cos\psi\ A_3-M\psi' .
```

*Proof.* We have $`1-P_2(s)=\frac{d-1}{d-2}(1-s^2)`$ and $`s-P_3(s)=\frac{d+1}{d-2}s(1-s^2)`$. With $`s=\cos\psi`$ the definition gives

```math
K_z=(C_0+C_2+\beta M)+(C_1+C_3)s-C_2(1-P_2(s))-C_3(s-P_3(s))-M\psi' ,
```

and $`C_0+C_2+\beta M=c_d+E`$, $`C_1+C_3=O`$. The second statement follows from $`3c_d=\frac32-\frac3d`$. ∎

**The dimension does not occur in $`G`$.** Three lines and their projections span at most three dimensions. So $`G`$ is a function of the triple of lines alone, and it depends only on $`\eta,m,N_2,N_3,N_M,t_2,t_3,t_M`$. By Lemma 1.2 (ii),

```math
G_{X(d)}=t\ G_{X4}+(1-t)\ G_{X8}\quad(4\le d\le8),\qquad G_{X(d)}=t\ G_{Y8}+(1-t)\ G_{Y52}\quad(8\le d\le52). \tag{1.3}
```

## 1.6 Positivity: condition (P)

A continuous symmetric function $`k`$ on $`[0,1]^2`$ is called *positive semidefinite* if $`\int\int k(P,S)\ d\nu(P)\ d\nu(S)\ge0`$ for all finite signed measures $`\nu`$ on $`[0,1]`$.

**Lemma 1.4.** Suppose that $`A_2,A_3,C_0,C_1`$ are positive semidefinite, that $`M`$ is a finite sum, or an integral, of products $`b(P)b(S)`$ of bounded functions $`b\ge0`$ with $`b(0)=0`$, and that $`(M_{d-1})`$ holds. Then $`K_z`$ satisfies (P).

*Proof.* The function $`P_k(\langle u,v\rangle)`$ is positive semidefinite on the unit sphere of $`z^\perp=\mathbb R^{d-1}`$ (Schoenberg [Sch]). Products of positive semidefinite functions are positive semidefinite. So the first four terms of $`K_z`$ give at least $`0`$. (Lines $`x=z`$ have no direction $`u`$, but there $`C_1=C_2=C_3=0`$, so $`u`$ can be chosen freely.) For the last term take one product $`b(P)b(S)`$. Let $`\nu'`$ be the image of the measure $`b(\alpha(x,z))\ d\nu(x)`$ on the lines of $`z^\perp`$ under the projection. The line $`z`$ itself does not matter because $`b(0)=0`$. Then

```math
\int\int b(P)\ b(S)\ (\beta-\psi')\ d\nu\ d\nu=\int\int\Big(\kappa(x',y')-\frac1{d-1}\Big)d\nu'(x')\ d\nu'(y')\ \ge\ 0
```

by $`(M_{d-1})`$, because $`\beta=1-\frac1{d-1}`$ and $`\kappa=1-\psi'`$ for the projected lines. ∎

**The four kernels in a common form.** From $`\min(P,S,1-P,1-S)=\sum_c\min(w_c(P),w_c(S))`$ we get

```math
\min(P,S,1-P,1-S)=\sum_c\Big(b_c(P,S)+\frac{w_c(P)w_c(S)}{L_c}\Big). \tag{1.4}
```

For $`r\in[0,\frac12]`$ let $`\chi_r(s)=\frac12\big(1[s \gt r]+1[s \gt 1-r]\big)`$. Then

```math
4\int_{h_c}^{h_{c+1}}\chi_r(P)\ \chi_r(S)\ dr=\frac{l_c(P)\ l_c(S)}{L_c}+\varepsilon(P,S)\ b_c(P,S), \tag{1.5}
```

```math
|1-P-S|-|P-S|=1-2\sum_cl_c(P)-2\sum_cl_c(S)+2\sum_c\Big(\frac{l_c(P)l_c(S)}{L_c}+\varepsilon(P,S)\ b_c(P,S)\Big). \tag{1.6}
```

*Proof of (1.5).* Let $`u(s)`$ be the length of $`[0,s]`$ in the cell $`c`$ and $`u^{\ast}(s)`$ the length of $`[0,s]`$ in the mirror cell, so $`l_c=u+u^{\ast}`$ and $`w_c=u-u^{\ast}`$. Write $`L=L_c`$ and let $`P\le S`$. If $`S\le\frac12`$, then $`u^{\ast}=0`$ and both sides are $`\min(u(P),u(S))`$. If $`P\le\frac12 \lt S`$, then $`u(S)=L`$, the left side is $`u(P)+\max(0,u(P)+u^{\ast}(S)-L)`$, and the right side is $`\frac{u(P)(L+u^{\ast}(S))}L-\min(u(P),L-u^{\ast}(S))+\frac{u(P)(L-u^{\ast}(S))}L=2u(P)-\min(u(P),L-u^{\ast}(S))`$, which is the same. If $`\frac12 \lt P`$, write $`p=u^{\ast}(P)`$, $`s=u^{\ast}(S)`$. The left side is $`L+p+s+\min(p,s)`$. The right side is $`\frac{(L+p)(L+s)}L+\min(L-p,L-s)-\frac{(L-p)(L-s)}L=2(p+s)+L-\max(p,s)`$, which is the same.

*Proof of (1.6).* By (1.5) the last sum is $`4\int_0^{1/2}\chi_r(P)\chi_r(S)\ dr`$. Let $`P\le S`$. For $`S\le\frac12`$ it is $`P`$, for $`P\le\frac12 \lt S`$ it is $`P+\max(0,P+S-1)`$, and for $`\frac12 \lt P`$ it is $`2P+S-1`$. The right side of (1.6) is then $`1-2S`$, or $`1-2S+2\max(0,P+S-1)`$, or $`2P-1`$. In all three cases this is the left side. ∎

Put $`\varphi=(1,l_0,l_1,l_2,\cos\pi t-1)`$. With $`g_0=(\cos\pi t-1)+2\sum_cl_c`$, (1.4) and (1.6) we get

```math
C_1(P,S)=o(P)^TQ_1\ o(S)+\sum_c\tau_{1,c}\ b_c(P,S),\qquad C_0(P,S)=\varphi(P)^TQ_0\ \varphi(S)+\varepsilon(P,S)\sum_c\tau_{0,c}\ b_c(P,S),
```

- $`\tau_{1,c}=1+\eta-\frac{d-2}{d+1}t_{3,c}`$ and $`\tau_{0,c}=1+\eta-\beta(t_{2,c}+t_{M,c})`$;
- $`Q_1=\mathrm{diag}\left(\frac{1+\eta}{L_0},\frac{1+\eta}{L_1},\frac{1+\eta}{L_2},-\frac\eta2\right)-\frac{d-2}{d+1}N_3`$;
- $`Q_0`$ is the sum of two matrices. The entries of the first one are $`1-\frac1d`$ at $`(1,1)`$, $`-1-\frac\eta2`$ at $`(1,l_c)`$, $`-\frac\eta4`$ at $`(1,\cos)`$, $`\frac{1+\eta}{L_c}`$ at $`(l_c,l_c)`$, $`-\frac\eta2`$ at $`(\cos,\cos)`$, and $`0`$ else. The second one is $`-\beta N_2`$ on the last four functions minus $`\beta N_M`$ on $`l_0,l_1,l_2`$.

So each of $`A_2,A_3,C_1`$ has the form of the next lemma, and $`C_0`$ has this form with one more function, the constant $`1`$.

**Lemma 1.5.** Let $`g(t)=\cos\pi t-1`$ and $`p_c=l_c`$ (*even case*), or $`g(t)=\sin\pi t`$ and $`p_c=w_c`$ (*odd case*). Let

```math
k(P,S)=f(P)^TQ\ f(S)+\sum_c\tau_c\ \varepsilon^{\ast}(P,S)\ b_c(P,S),\qquad f=(p_0,p_1,p_2,g),
```

with $`\varepsilon^{\ast}=\varepsilon`$ in the even case, $`\varepsilon^{\ast}=1`$ in the odd case, and $`\tau_c \gt 0`$. Put

```math
\sigma_c=\frac{g(h_{c+1})-g(h_c)}{L_c},\qquad n_c=\int_{h_c}^{h_{c+1}}(g'(t)-\sigma_c)^2dt,\qquad \Sigma=\sum_c\frac{n_c}{\tau_c}.
```

Let $`Q'`$ be the matrix of the quadratic form $`Q`$ in the basis $`p_0,p_1,p_2,r`$, where $`g=\sum_c\sigma_cp_c+r`$. If $`Q'`$ with $`\frac1\Sigma`$ added at the place $`(r,r)`$ is positive semidefinite, then $`k`$ is positive semidefinite.

*Proof.* The function $`\sum\sigma_cp_c`$ is linear between the points $`h_c`$ and $`1-h_c`$ and agrees with $`g`$ there. In the even case one uses $`g(t)+g(1-t)=2g(\frac12)`$. So $`r`$ vanishes at all these points. It satisfies $`r(1-t)=-r(t)`$ in the even case and $`r(1-t)=r(t)`$ in the odd case.

Let $`\nu`$ be a finite signed measure on $`[0,1]`$. Let $`\hat\nu`$ be the measure on $`[0,\frac12]`$ that we get from $`\nu`$ by the map $`t\mapsto\min(t,1-t)`$, where in the even case the part of $`\nu`$ on $`(\frac12,1]`$ is first multiplied by $`-1`$. Then $`\int r\ d\nu=\int r\ d\hat\nu`$, and $`\int\int\varepsilon^{\ast}b_c\ d\nu\ d\nu=\int\int b_c\ d\hat\nu\ d\hat\nu=:B_c`$, because $`b_c(P,S)`$ depends only on $`\min(P,1-P)`$ and $`\min(S,1-S)`$.

For $`u,v`$ in the cell $`c`$ we have $`b_c(u,v)=\min(u-h_c,v-h_c)-\frac{(u-h_c)(v-h_c)}{L_c}`$. So $`\int\partial_tb_c(t,u)\ q'(t)\ dt=q(u)`$ for every $`q`$ on the cell that vanishes at its end points and has a square integrable derivative. If $`u`$ or $`v`$ is not in the open cell, then $`b_c(u,v)=0`$. Let $`r_c`$ be $`r`$ on the cell $`c`$ and $`0`$ elsewhere, let $`y_c=\int r_c\ d\hat\nu`$ and $`\theta_c(t)=\int b_c(t,u)\ d\hat\nu(u)`$. Then

```math
y_c=\int r_c'(t)\ \theta_c'(t)\ dt,\qquad \int\theta_c'(t)^2dt=B_c,\qquad\text{so}\quad y_c^2\le n_cB_c .
```

With $`y=\sum y_c=\int r\ d\nu`$ the inequality of Cauchy and Schwarz gives $`\sum\tau_cB_c\ge\sum\frac{\tau_c}{n_c}y_c^2\ge\frac{y^2}\Sigma`$. So $`\int\int k\ d\nu\ d\nu\ge v^TQ'v+\frac{y^2}\Sigma`$, where $`v=\int(p_0,p_1,p_2,r)\ d\nu`$ has the last entry $`y`$. ∎

The numbers $`n_c`$ are explicit: $`n_c=\frac{\pi^2L_c}2\mp\frac\pi4(\sin2\pi h_{c+1}-\sin2\pi h_c)-\sigma_c^2L_c`$, with $`-`$ in the even case and $`+`$ in the odd case.

**Lemma 1.6 (the constant function in $`C_0`$).** Let $`k_0=\varphi(0)+(d-1)\varphi(1)=\big(d,\ 2(d-1)L_0,\ 2(d-1)L_1,\ 2(d-1)L_2,\ -2(d-1)\big)`$. Then $`Q_0k_0=0`$. If $`\varphi_{\ast}^TQ_{\ast}\varphi_{\ast}+\varepsilon\sum\tau_{0,c}b_c`$ is positive semidefinite, where $`\varphi_{\ast}=(l_0,l_1,l_2,\cos\pi t-1)`$ and $`Q_{\ast}`$ is $`Q_0`$ without its first row and column, then $`C_0`$ is positive semidefinite.

*Proof.* We have $`b_c(0,S)=b_c(1,S)=0`$. So $`\varphi(S)^TQ_0k_0=C_0(0,S)+(d-1)C_0(1,S)`$. By (1.1) and (E3),

```math
C_0(0,S)=c_d+E(0,S),\qquad C_0(1,S)=c_d+E(1,S)-\beta\Big(E(1,S)+\frac12+\frac{1-m}4g_0(S)\Big).
```

As $`(d-1)(1-\beta)=1`$, $`(d-1)\beta=d-2`$ and $`d\ c_d=\frac{d-2}2`$, the sum is $`E(0,S)+E(1,S)-\frac{(d-2)(1-m)}4g_0(S)`$. From the definition, $`E(0,S)+E(1,S)=\frac\eta2g_0(S)`$. So the sum is $`g_0(S)\left(\frac\eta2-\frac{(d-2)(1-m)}4\right)=0`$ by (E1). The five functions in $`\varphi`$ are linearly independent, so $`Q_0k_0=0`$.

Let $`\nu`$ be a finite signed measure on $`[0,1]`$ with total mass $`\nu_0`$, and let $`\tilde\nu=\nu-\frac{\nu_0}d(\delta_0+(d-1)\delta_1)`$. The value of $`\int\int C_0`$ is the same for $`\nu`$ and for $`\tilde\nu`$, because $`Q_0k_0=0`$ and $`b_c`$ vanishes if one variable is $`0`$ or $`1`$. The total mass of $`\tilde\nu`$ is $`0`$. So the constant function does not contribute, and the assumption applies to $`\tilde\nu`$. ∎

**Lemma 1.7 (the kernel $`M`$).** Let $`t_{M,c}\ge0`$ and $`N_M^{\ast}=N_M-\mathrm{diag}(t_{M,c}/L_c)`$. Suppose that $`N_M^{\ast}`$ is positive semidefinite and that all entries of the matrix $`W=\big(l(u)^TN_M^{\ast}\ l(v)\big)`$, $`u,v\in\lbrace\frac18,\frac14,\frac34,\frac78\rbrace`$, are nonnegative. Then $`M`$ is a sum of products as in Lemma 1.4.

*Proof.* By (1.5),

```math
M(P,S)=l(P)^TN_M^{\ast}\ l(S)+\sum_c4t_{M,c}\int_{h_c}^{h_{c+1}}\chi_r(P)\ \chi_r(S)\ dr .
```

The second part is an integral of products of functions $`\chi_r\ge0`$ with $`\chi_r(0)=0`$. For the first part: $`W`$ is positive semidefinite of size $`4`$ with entries $`\ge0`$, so $`W=\sum_jc_jc_j^T`$ with finitely many vectors $`c_j\ge0`$ (Maxfield and Minc [MM]). Since $`l(\frac18)+l(\frac78)=l(\frac14)+l(\frac34)`$, the vector $`(1,-1,-1,1)`$ is in the kernel of $`W`$. So it is orthogonal to every $`c_j`$, that is $`c_j(\frac18)+c_j(\frac78)=c_j(\frac14)+c_j(\frac34)=:\gamma_j`$. Let $`\bar c_j`$ be the function on $`[0,1]`$ that is linear between the points $`0,\frac18,\frac14,\frac12,\frac34,\frac78,1`$ and has the values $`0,\ c_j(\frac18),\ c_j(\frac14),\ \frac{\gamma_j}2,\ c_j(\frac34),\ c_j(\frac78),\ \gamma_j`$ there. It is nonnegative and $`\bar c_j(0)=0`$. The function $`l`$ is linear between the same points, and $`l(0)=0`$, $`l(\frac12)=\frac12(l(\frac14)+l(\frac34))`$, $`l(1)=l(\frac18)+l(\frac78)`$. So $`l(P)^TN_M^{\ast}l(S)=\sum_j\bar c_j(P)\bar c_j(S)`$ at all pairs of these points, and then on $`[0,1]^2`$, because both sides are linear in each variable between the points. ∎

**Proposition 1.8 (exact computation).** For $`d=4,\dots,52`$ and the constants $`X(d)`$ of section 1.4 (for $`d=8`$ with X8 and with Y8) the relations (E1) to (E5) hold, all $`\tau_c`$ that occur are positive, the $`4\times4`$ matrices of Lemma 1.5 for $`A_2,A_3,C_1`$ and for $`C_0`$ (Lemma 1.6) are positive definite, and the assumptions of Lemma 1.7 hold.

*Proof.* By the program `positivity_exact.py`. It uses only fractions. The numbers $`\pi`$, $`\sin`$, $`\cos`$ at the points $`\pi h_c`$ and $`2\pi h_c`$ are enclosed in intervals with rational end points (Machin's formula, Taylor series, width of the interval for $`\pi`$ below $`10^{-40}`$), and Gaussian elimination in this arithmetic has only positive pivots. The program treats each $`d`$ separately. (For $`A_2,A_3,M`$ the ends would be enough, by convexity. For $`C_0`$ and $`C_1`$ this argument is not available, because their formulas contain $`d`$ also through $`c_d`$, $`\frac{d-2}{d-1}`$ and $`\frac{d-2}{d+1}`$.) A second program, `positivity_exact_2.py`, was written separately and gives the same result. ∎

The smallest pivots are $`0.00035`$ for $`A_2`$ and $`0.00014`$ for $`C_0`$, both at $`d=52`$. The intervals for the pivots are narrower than $`10^{-40}`$, so this is not a question of accuracy. For the exact matrix $`N_M^{\ast}`$ the smallest pivot is $`0.00011`$ ($`d=52`$), and the smallest entry of $`W`$ is $`1/500000`$ ($`d=8`$ with X8). The formula for $`X(d)`$ with $`d=53`$ (a negative weight) gives constants that do not satisfy the conditions.

**Conclusion.** For $`4\le d\le52`$: if $`(M_{d-1})`$ holds, then the kernels $`K_z`$ built from $`X(d)`$ satisfy (P).

## 1.7 Three lines

$`F`$ and $`G`$ do not depend on the order of the three lines. So we may name them such that

```math
A\le B\le C',\qquad A=\alpha(x,z),\quad B=\alpha(y,z),\quad C'=\alpha(x,y).
```

Take unit vectors with $`\langle x,z\rangle\ge0`$ and $`\langle y,z\rangle\ge0`$. Let $`C\in[0,2]`$ be the angle between the vectors $`x`$ and $`y`$, so $`C'=\min(C,2-C)`$. We say that the triple has *type* $`\sigma=1`$ if $`C\le1`$ and $`\sigma=-1`$ if $`C\ge1`$. Let $`\psi_z`$ be the angle at $`z`$ of the spherical triangle $`xyz`$. Small letters $`a=\frac\pi2A`$, $`b=\frac\pi2B`$, $`c=\frac\pi2C`$ mean radians in this section and in section 1.8. If $`A \gt 0`$ let

```math
q=\cot\frac{\psi_z}2 .
```

**Lemma 1.9 (domain).** (i) If $`A=0`$, then $`G=0`$.

(ii) If $`A \gt 0`$, then $`\psi_z`$ is at least $`60`$ degrees, so $`0\le q\le\sqrt3`$.

(iii) For $`A \gt 0`$ we have $`\cos c=\cos(a+b)+2\sin a\sin b\ \frac{q^2}{1+q^2}`$. For fixed $`A,B`$ the angle $`C`$ is strictly decreasing in $`q`$. The triples with these $`A,B`$ correspond to the $`q\ge0`$ with $`B\le C\le2-B`$. They form an interval, and $`C=B`$ at its upper end.

(iv) The three lines are coplanar if and only if $`A=0`$ or $`q=0`$. If $`q=0`$, then $`C=A+B`$.

*Proof.* (i) Now $`x=z`$ and $`C'=B`$. By (1.1), $`k_z(x,y)=k_x(y,z)=E(0,B)`$, and $`k_y(z,x)=E(B,B)+O(B,B)`$, because there $`\psi=0`$. We have $`E(0,B)=\frac\eta4g_0(B)+\frac{1+\eta}2(1-2B)-\frac\eta2\cos\pi B`$ and $`E(B,B)+O(B,B)=\frac\eta2g_0(B)+\frac{1+\eta}2-\frac\eta2`$. So

```math
G=2B-\frac32+\eta g_0(B)+(1+\eta)(1-2B)-\eta\cos\pi B+\frac12=0 .
```

(ii) We have $`\cos c=\cos a\cos b+\sin a\sin b\cos\psi_z`$, and $`C\ge C'\ge B`$ gives $`\cos c\le\cos b`$. So

```math
\cos\psi_z\le\frac{\cos b\ (1-\cos a)}{\sin a\sin b}=\tan\frac a2\cot b\le\tan\frac a2\cot a=\frac12\Big(1-\tan^2\frac a2\Big)\le\frac12 .
```

(iii) Put $`\cos\psi_z=-1+\frac{2q^2}{1+q^2}`$ into the same formula. The condition $`C'\ge B`$ is $`B\le C\le2-B`$. (iv) For $`A \gt 0`$ also $`B \gt 0`$, and the lines are coplanar if and only if $`\psi_z`$ is $`0`$ or $`180`$ degrees. The value $`0`$ is excluded by (ii). The rest is (iii) for $`q=0`$. ∎

**Lemma 1.10 (half angles).** Let $`s=\frac{a+b+c}2`$ and $`\delta=\frac{a+b-c}2\ge0`$, and let $`\psi_x,\psi_y`$ be the angles of the triangle at $`x`$ and $`y`$. For $`A \gt 0`$

```math
\sin\delta\ \sin s=\sin a\sin b\ \frac{q^2}{1+q^2},\qquad \tan\frac{\psi_x}2=q\ \frac{\sin(s-a)}{\sin s},\qquad \tan\frac{\psi_y}2=q\ \frac{\sin(s-b)}{\sin s},
```

and $`s-a=b-\delta`$, $`s-b=a-\delta`$.

*Proof.* $`2\sin\delta\sin s=\cos(s-\delta)-\cos(s+\delta)=\cos c-\cos(a+b)`$. This gives the first formula. In a spherical triangle the product of the tangents of two half angles is $`\sin(s-w)/\sin s`$, where $`w`$ is the side between them. The side between $`x`$ and $`z`$ is $`a`$, the side between $`y`$ and $`z`$ is $`b`$, and $`\tan\frac{\psi_z}2=\frac1q`$. ∎

## 1.8 The deviation form

**Lemma 1.11.** Let $`A \gt 0`$, $`D=A+B-C`$, $`e_z=q`$, $`e_x=\tan\frac{\psi_x}2`$, $`e_y=\tan\frac{\psi_y}2`$. Then $`D\ge0`$ and

```math
G=(1+\eta)\Big[D+2\min\big((A+B-1)_+,\ D\big)\Big]+\eta\sin\frac{\pi D}2\Big[\sin\pi\Big(C+\frac D2\Big)-\sin\pi\Big(A-\frac D2\Big)-\sin\pi\Big(B-\frac D2\Big)\Big]
```

```math
\qquad+\ V(A,B;q,1)+V(A,C';e_x,-\sigma)+V(B,C';e_y,-\sigma),
```

where, with $`u_+=\max(u,0)`$,

```math
V(P,S;e,\varsigma)=\varsigma\ O(P,S)\frac{2e^2}{1+e^2}-A_2(P,S)\frac{4e^2}{(1+e^2)^2}+\varsigma\ A_3(P,S)\frac{4e^2(1-e^2)}{(1+e^2)^3}-M(P,S)\min\Big(\frac4\pi\arctan e,\ 2-\frac4\pi\arctan e\Big).
```

*Proof.* At $`z`$ we have $`\psi=\psi_z=2-\frac4\pi\arctan q`$. At $`x`$ and $`y`$ we have $`\psi=\frac4\pi\arctan e`$ if $`\sigma=1`$. If $`\sigma=-1`$, the vector $`y`$ is replaced by $`-y`$ at $`x`$, and $`x`$ by $`-x`$ at $`y`$, so $`\psi=2-\frac4\pi\arctan e`$. In all cases $`\cos\psi=-\varsigma\frac{1-e^2}{1+e^2}`$ with $`\varsigma=1`$ at $`z`$ and $`\varsigma=-\sigma`$ at $`x`$ and $`y`$, and $`\sin^2\psi=\frac{4e^2}{(1+e^2)^2}`$. So each $`k`$ is equal to $`E(P,S)-\varsigma\ O(P,S)+V(P,S;e,\varsigma)`$. It remains to compute

```math
G_0=A+B+C'-\frac32+(E-O)(A,B)+(E+\sigma O)(A,C')+(E+\sigma O)(B,C').
```

From $`\min(P,S,1-P,1-S)=\frac12(1-|P-S|-|1-P-S|)`$ we get

```math
E+O=\frac\eta4(g_0(P)+g_0(S))+\frac{1+\eta}2(1-2|P-S|)-\frac\eta2\cos\pi(P-S),
```

```math
E-O=\frac\eta4(g_0(P)+g_0(S))+\frac{1+\eta}2(2|1-P-S|-1)-\frac\eta2\cos\pi(P+S).
```

*Type $`\sigma=1`$, $`C'=C`$.* The terms with $`g_0`$ give $`\frac\eta2(\cos\pi A+\cos\pi B+\cos\pi C)+\eta(A+B+C)-\frac{3\eta}2`$. With $`|1-A-B|=1-A-B+2(A+B-1)_+`$ the terms with $`\frac{1+\eta}2`$ give $`(1+\eta)\left(\frac32-2C+2(A+B-1)_+\right)`$. So the part of $`G_0`$ without cosines is $`(1+\eta)\left(D+2(A+B-1)_+\right)`$. Since $`C\le1`$, $`(A+B-1)_+\le D`$. The cosines give

```math
\frac\eta2\big[\cos\pi A+\cos\pi B+\cos\pi C-\cos\pi(A+B)-\cos\pi(C-A)-\cos\pi(C-B)\big]. \tag{1.7}
```

Here $`C-B=A-D`$, $`C-A=B-D`$, $`A+B=C+D`$, and $`\cos\pi A-\cos\pi(A-D)=-2\sin\frac{\pi D}2\sin\pi(A-\frac D2)`$, and in the same way for the other two pairs. This is the second term of the lemma.

*Type $`\sigma=-1`$, $`C'=2-C`$.* Now $`A+B\ge C\ge1`$. Also $`A+C'=2-(C-A)\ge1`$, because $`C-A\le B\le1`$, and $`B+C'\ge A+C'\ge1`$. So the three absolute values $`|1-P-S|`$ are $`A+B-1`$, $`A+C'-1`$, $`B+C'-1`$. The part without cosines is

```math
(1+\eta)\Big(A+B+C'-\frac32\Big)+\frac{1+\eta}2\big(4(A+B+C')-9\big)=3(1+\eta)(A+B+C'-2)=3(1+\eta)D,
```

and $`A+B-1\ge A+B-C=D`$, so $`\min((A+B-1)_+,D)=D`$. The cosines are again (1.7), because $`\cos\pi C'=\cos\pi C`$ and $`\cos\pi(A+C')=\cos\pi(C-A)`$. ∎

For $`q=0`$ every term is $`0`$. So $`G=0`$ for coplanar triples.

## 1.9 The inequality for three lines

**Proposition 1.12.** For each of the four sets X4, X8, Y8, Y52 we have $`G\le0`$ for all triples of lines. Moreover $`G \lt 0`$ unless the three lines are coplanar or one of them is orthogonal to the other two.

With the names of section 1.7: $`G=0`$ if $`A=0`$ or $`q=0`$ (coplanar). If $`B=1`$, then $`C'=1`$ and $`y`$ is orthogonal to $`x`$ and $`z`$. Then $`G=0`$ too, see Lemma 1.17. So the proposition says

```math
G \lt 0\quad\text{if}\quad A \gt 0,\ q \gt 0,\ B \lt 1 .
```

From here on $`a=1-A`$, $`b=1-B`$, $`g=1-C'`$. These are again in units of $`90`$ degrees, and the radians of sections 1.7 and 1.8 are not used any more. So $`0\le g\le b\le a`$.

We divide the domain $`\lbrace A \gt 0,q \gt 0,b \gt 0\rbrace`$ into four regions. The numbers $`a_0`$ and $`\lambda`$ depend on the set.

- **Crossing region:** $`A\le\frac1{16}`$ and $`b\le\frac1{16}`$.
- **Tube:** $`\frac1{32}\le A\le1-\frac{a_0}2`$ and $`b\le\min\left(\frac1{64},\frac A\lambda,\frac{1-A}\lambda\right)`$.
- **Frame region:** $`a\le a_0`$.
- **Main chart:** all other points.

| set | X4 | X8 | Y8 | Y52 |
|---|---|---|---|---|
| $`\lambda`$ | 16 | 8 | 16 | 8 |
| $`a_0`$ | 1/16 | 1/32 | 1/16 | 1/16 |

These are the regions of the first program. The second program uses other numbers, see section 1.14. Proposition 1.12 follows from Claim 1.13, Lemma 1.16, Lemma 1.19 and Lemma 1.22.

## 1.10 Main chart

Let $`A \gt 0`$, $`q \gt 0`$ and

```math
R=\frac G{A\ q} .
```

**Claim 1.13 (boxes).** $`R \lt -10^{-9}`$ for all points of the main chart.

*Why $`R`$ and not $`G`$.* $`G`$ vanishes for $`A=0`$ and for $`q=0`$, so $`G \lt 0`$ cannot be proved on boxes that touch these sets. $`R`$ has no such zeros. The program computes $`R`$ by formulas without a division by zero. We use the coordinates $`\left(\rho,B,q\right)`$ with $`\rho=\frac AB\in[0,1]`$, $`B\in[0,1]`$, $`q\in[0,\sqrt3]`$. With radians $`\bar a=\frac\pi2A`$, $`\bar b=\frac\pi2B`$, $`\bar c=\frac\pi2C`$ and $`s,\delta`$ as in Lemma 1.10,

```math
\sin\delta=A\ q\ \omega,\qquad \omega=\frac\pi2\cdot\frac{\sin\bar a}{\bar a}\cdot\frac q{1+q^2}\cdot\frac{\sin\bar b}{\sin s},\qquad \frac D{Aq}=\frac4\pi\ \omega\ \frac{\arcsin(Aq\omega)}{Aq\omega},
```

```math
e_x=qX,\quad X=\frac{\sin(s-\bar a)}{\sin s},\qquad e_y=q\rho Y,\quad Y=\frac{\sin(s-\bar b)}{\rho\sin s} .
```

A term of $`V(P,S;e,\varsigma)`$ has a factor $`O,A_2,A_3`$ or $`M`$, which vanishes at $`P=0`$ and is divided by $`P`$, and a factor in $`e`$ that is at least of first order. For the pair $`(A,B)`$ the quotient $`V/(Aq)`$ is formed as a product: the kernel divided by $`A`$, times the factor divided by $`q`$. For $`(A,C')`$ the same with $`e_x=qX`$. For $`(B,C')`$ one uses $`\frac{e_y}{Aq}=\frac YB`$ and $`\frac{e_y^2}{Aq}=\frac{e_yY}B`$, and the kernels are divided by $`B`$. All quotients are written with $`\frac{\sin x}x`$, $`\frac{\arcsin x}x`$, $`\frac{\arctan x}x`$.

*One term is replaced.* Near $`A+B=1`$, $`q=0`$ the term $`2\min((A+B-1)_+,D)/(Aq)`$ has very large slopes. In boxes where the program cannot decide which of the two numbers is smaller, it may replace the minimum by $`D`$. As $`1+\eta \gt 0`$, this gives a function $`\hat R\ge R`$.

Section 1.14 says which boxes the program accepts.

## 1.11 Crossing region

Let $`0 \lt A\le\frac1{16}`$ and $`0 \lt b\le\frac1{16}`$, where $`b=1-B`$. Near $`A=b=0`$ the function $`\min(A,b)`$ occurs in the kernels. We use two charts, $`(A,\frac bA,q)`$ for $`b\le A`$ and $`(\frac Ab,b,q)`$ for $`A\le b`$, with $`q\in[0,\frac74]`$.

**Claim 1.14 (boxes).** In both charts the region is covered by boxes such that for each box and each type $`\sigma`$ one of these two statements holds: $`R \lt 0`$ at all points of the domain in the box that have the type $`\sigma`$; or $`\frac{\partial R}{\partial q} \gt 0`$ at all these points, at fixed $`(A,B)`$, for all one-sided derivatives of the formula for the type $`\sigma`$. (Points with $`C=1`$ have both types.)

**Claim 1.15 (isosceles triples).** Let $`0 \lt A\le\frac1{16}`$, $`0 \lt b\le\frac1{16}`$ and $`C=B=1-b`$. Then $`G \lt 0`$.

**Lemma 1.16.** $`R \lt 0`$ in the crossing region.

*Proof from the two claims.* Fix $`(A,B)`$. By Lemma 1.9 the domain is an interval in $`q`$, and at its upper end $`q_1`$ we have $`C=B`$. Suppose $`R\ge0`$ at some $`q_0`$ of the interval. $`R`$ is continuous. As long as $`R\ge0`$, the second statement holds for all boxes and types to which the point $`(A,B,q)`$ belongs, so $`R`$ is strictly increasing there. Hence $`R`$ stays $`\ge0`$ up to $`q_1`$. So $`R\ge0`$ at $`C=B`$. This contradicts Claim 1.15, because $`q_1 \gt 0`$. ∎

*Proof of Claim 1.15.* Here $`\sigma=1`$ and $`C'=C=B`$. The triangle is isosceles, so $`\psi_x=\psi_z`$. From the cosine rule,

```math
x_0:=\cos\psi_z=\cos\psi_x=\tan\frac{\pi A}4\tan\frac{\pi b}2\ \ge0,\qquad \sin\frac{\psi_y}2=\frac{\sin(\pi A/4)}{\cos(\pi b/2)} .
```

Consider $`k_z(x,y)`$ and $`k_x(y,z)`$. Both have $`P=A\le\frac18`$ and $`S=1-b\ge\frac78`$. So $`\varepsilon=-1`$, $`b_1=b_2=0`$ and $`b_0(P,S)=\min(A,b)-8Ab`$. Put $`\mu=\min(A,b)`$. The function $`\mu`$ occurs in each of the two terms with the coefficient

```math
-(1+\eta)+(1+\eta)x_0+(1-x_0^2)\ t_{2,0}-(1-x_0^2)x_0\ t_{3,0}+t_{M,0}\Big(1-\frac2\pi\arcsin x_0\Big).
```

(The first term comes from $`|1-P-S|-|P-S|=|A-b|-(1-A-b)`$ and $`|A-b|=A+b-2\mu`$.) By (E4) this is $`x_0k_1`$ with

```math
k_1=(1+\eta)-x_0\ t_{2,0}-(1-x_0^2)\ t_{3,0}-\frac2\pi\ t_{M,0}\frac{\arcsin x_0}{x_0} .
```

So $`G=G_s+T`$ with $`T=2\mu x_0k_1`$, and $`G_s(A,b)`$ is analytic on $`[0,\frac1{16}]^2`$. For $`A=0`$ we have $`G=0`$ (Lemma 1.9) and $`T=0`$, so $`G_s(0,b)=0`$ for all $`b`$. For $`b=0`$ we have $`G=0`$ (Lemma 1.17) and $`T=0`$, so $`G_s(A,0)=0`$ for all $`A`$.

*First way.* From $`G_s(0,b)=0`$ we get, for every $`b`$ where $`\mu`$ is differentiable,

```math
\partial_bG(A,b)=A\Big[\frac1A\int_0^A\partial_A\partial_bG_s(A',b)\ dA'+\partial_b\frac{T(A,b)}A\Big]. \tag{1.8}
```

The program shows that the bracket is negative (**boxes**). It divides $`[0,\frac1{16}]^2`$ into $`32\times32`$ cells. Fix a strip in $`b`$, and let $`H_i`$ be an upper bound of $`\partial_A\partial_bG_s`$ on the $`i`$-th cell of the strip. If $`A`$ is in the $`i`$-th cell, the mean of the step function $`H`$ over $`[0,A]`$ is monotone in $`A`$ on this cell. So it is at most the larger one of $`\frac1{i-1}\sum_{j \lt i}H_j`$ and $`\frac1i\sum_{j\le i}H_j`$. Add an upper bound of $`\partial_b(T/A)`$. Since $`G(A,0)=0`$ and $`G`$ is Lipschitz in $`b`$, we get $`G(A,b) \lt 0`$ for $`b \gt 0`$.

*Second way* (second program). From $`G_s(0,b)=G_s(A,0)=0`$ the quotient $`\frac{G_s}{Ab}`$ is the mean of $`\partial_A\partial_bG_s`$ over $`[0,A]\times[0,b]`$. The program bounds this mean in the same way with $`256\times256`$ cells and adds a bound of $`\frac T{Ab}`$. ∎

## 1.12 Tube

Let $`\frac1{32}\le A\le1-\frac{a_0}2`$. Write $`g=1-C'=tb`$ with $`t\in[0,1]`$. For fixed type $`\sigma`$ the triple is given by $`(A,b,t)`$. With radians $`\bar a=\frac\pi2A`$, $`\bar b=\frac\pi2b`$, $`\bar g=\frac\pi2g`$ (now $`\bar b`$ belongs to $`b=1-B`$) the cosines of $`\psi`$ in $`k_z,k_x,k_y`$ are

```math
\frac{\sigma\sin\bar g-\cos\bar a\sin\bar b}{\sin\bar a\cos\bar b},\qquad \frac{\sigma\sin\bar b-\cos\bar a\sin\bar g}{\sin\bar a\cos\bar g},\qquad \frac{\sigma\cos\bar a-\sin\bar b\sin\bar g}{\cos\bar b\cos\bar g}. \tag{1.9}
```

*Proof.* The scalar products of the vectors of section 1.7 are $`\langle x,z\rangle=\cos\bar a`$, $`\langle y,z\rangle=\sin\bar b`$, $`\langle x,y\rangle=\sigma\sin\bar g`$. At $`x`$ and at $`y`$ one vector changes its sign if $`\sigma=-1`$. ∎

In the domain, $`\sigma`$ times the second and $`\sigma`$ times the third cosine are $`\ge0`$, because $`g\le b`$ and $`\cos\bar a\ge\sin\bar b`$ (which is $`A\le B`$). The first cosine is $`\le0`$ for $`\sigma=-1`$ and can have both signs for $`\sigma=1`$. So $`\psi'=1-\frac2\pi\arcsin|\cos\psi|`$ has one smooth branch for $`\sigma=-1`$ and two for $`\sigma=1`$.

**Lemma 1.17.** If $`b=0`$, then $`G=0`$.

*Proof.* Now $`b=g=0`$, and the three cosines are $`0,0,\sigma\cos\bar a`$. By (E3), $`k_z=k_x=E(A,1)-A_2(A,1)-M(A,1)=-\frac12-\frac{1-m}4g_0(A)`$. By (E2) and $`E(1,1)=\frac12`$, $`O(1,1)=A_3(1,1)=0`$, we get $`k_y=\frac12-(1-m)\sin^2\bar a-mA`$. With $`\sin^2\bar a=\frac12(1-\cos\pi A)`$,

```math
G=A+2-\frac32-1-\frac{1-m}2(\cos\pi A-1+2A)+\frac12-\frac{1-m}2(1-\cos\pi A)-mA=0 .
```

∎

**Claim 1.18 (boxes).** At fixed $`(A,t,\sigma)`$ we have $`\frac{\partial G}{\partial b} \lt 0`$ at all points of the tube, for each smooth branch that occurs there.

**Lemma 1.19.** $`G \lt 0`$ in the tube.

*Proof.* Fix $`(A,t,\sigma)`$. The triples in question are given by $`C\le A+B`$, that is $`b-\sigma tb\le A`$, and by $`A\le B`$, that is $`b\le1-A`$. (The other conditions of a spherical triangle, $`C\ge B-A`$ and $`A+B+C\le4`$, always hold here.) Both conditions pass from $`b`$ to every smaller $`b`$, and so does the condition that defines the tube. So the segment from $`(A,0,t)`$ to $`(A,b,t)`$ stays in the tube. On it $`G`$ is continuous and piecewise smooth, because $`b-\sigma tb\le2b\le\frac A4`$. So the triples stay away from coplanar ones, and the three cosines stay away from $`\pm1`$, where $`\arcsin`$ is not smooth. $`G=0`$ at $`b=0`$ by Lemma 1.17, and $`G`$ decreases by Claim 1.18. ∎

The bound in the program is of second order: the value of $`\frac{\partial G}{\partial b}`$ at the center of a box plus the sum of the bounds of the second derivatives times the half widths.

The second program treats $`\frac GA`$ in the variables $`\left(A,\frac bA,t\right)`$ and shows that the derivative with respect to $`\frac bA`$ is negative.

## 1.13 Frame region

Let $`0 \lt a\le a_0`$, where $`a=1-A`$. Then $`0\le g\le b\le a`$. The cosines are (1.9) with $`\cos\bar a`$ replaced by $`\sin\frac{\pi a}2`$ and $`\sin\bar a`$ replaced by $`\cos\frac{\pi a}2`$. For each type $`\sigma`$ and each branch of $`|\cos\psi_z|`$ the formula for $`G`$ is an analytic function of $`(a,b,g)`$ near $`0`$, when we use for the kernels the formulas that are valid for $`P=1-p`$, $`S=1-s`$, $`0\le s\le p\le\frac18`$. *Branch 1* is $`|\cos\psi_z|=\sigma\cos\psi_z`$. *Branch 2* is $`\sigma=1`$ and $`|\cos\psi_z|=-\cos\psi_z`$. We write $`G`$ also for these analytic functions.

**Lemma 1.20.** In both branches $`G(a,0,0)=0`$ for all $`a`$. The gradient of $`G`$ at $`(0,0,0)`$ is $`0`$ in branch 1 and $`(0,0,-2m)`$ in branch 2.

*Proof.* The first statement is Lemma 1.17. In first order at $`0`$:

- the angles give $`-(a+b+g)`$;
- for $`0\le s\le p`$, $`E(1-p,1-s)=\frac12-\frac\eta2(p+s)-(1+\eta)p+\dots`$, and the pairs $`(p,s)`$ are $`(a,b),(a,g),(b,g)`$, so the three terms $`E`$ give $`-\eta(a+b+g)-(1+\eta)(2a+b)`$;
- $`O(1-p,1-s)`$ and the three cosines are of first order, so the terms with $`O`$ and $`A_3`$ and all $`\cos^2\psi`$ are of second order;
- $`A_2(1-p,1-s)=1-m+a_1(p+s)+t_{2,0}\ s+\dots`$ and $`M(1-p,1-s)=m+m_1(p+s)+t_{M,0}\ s+\dots`$, so $`-\sum(A_2+M)`$ gives $`-2(a_1+m_1)(a+b+g)-(t_{2,0}+t_{M,0})(b+2g)`$, and $`t_{2,0}+t_{M,0}=1+\eta`$ by (E4);
- $`\psi'=1-\frac2\pi\arcsin|\cos\psi|`$, and in branch 1 the numbers $`\frac2\pi|\cos\psi|`$ are $`g,b,a`$ in first order for $`k_z,k_x,k_y`$, so $`-\sum M\psi'`$ gives also $`m(a+b+g)`$.

The sum is $`(a+b+g)\big(-1-\eta-2(1+\eta)-2(a_1+m_1)+m\big)`$. This is $`0`$ by (E5). In branch 2 the term $`mg`$ becomes $`-mg`$. ∎

Let $`b=\beta a`$ and $`g=tb`$ with $`\beta,t\in[0,1]`$. Let

```math
\mathcal E(a',\beta,t)=\int_0^1\Big[G_{ab}+t\ G_{ag}+s\beta\big(G_{bb}+2t\ G_{bg}+t^2G_{gg}\big)\Big](a',\ s\beta a',\ s\beta ta')\ ds ,
```

where the subscripts are second partial derivatives.

**Claim 1.21 (boxes).** (i) In branch 1, for both types, $`\frac1a\int_0^a\mathcal E(a',\beta,t)\ da' \lt 0`$ for all $`0 \lt a\le a_0`$ and $`\beta,t\in[0,1]`$. (ii) In branch 2, $`\frac1a\int_0^a\mathcal E(a',\beta,t)\ da'-\frac{2mt}{a_0} \lt 0`$ for all $`0 \lt a\le a_0`$, $`\beta\in[0,1]`$ and $`0\le t\le1.01\sin\frac{\pi a_0}2`$.

**Lemma 1.22.** $`G \lt 0`$ in the frame region if $`b \gt 0`$.

*Proof.* Taylor's formula along the segment from $`(a,0,0)`$ to $`(a,b,g)`$ gives $`G(a,b,g)=\int_0^1\big[b\ G_b+g\ G_g\big](a,sb,sg)\ ds`$, because $`G(a,0,0)=0`$. Taylor's formula along the segment from $`0`$ to $`(a,sb,sg)`$ gives

```math
G_b(a,sb,sg)=\int_0^1\big[a\ G_{ab}+sb\ G_{bb}+sg\ G_{bg}\big](ra,rsb,rsg)\ dr ,
```

and the same for $`G_g`$, with the additional term $`-2m`$ in branch 2. We divide by $`ab`$ and put $`a'=ra`$:

```math
\frac{G(a,b,g)}{ab}=\frac1a\int_0^a\mathcal E(a',\beta,t)\ da'\quad\Big(-\frac{2mt}a\ \text{ in branch 2}\Big).
```

In branch 1 this is negative by Claim 1.21. Branch 2 is needed only for $`\cos\psi_z \lt 0`$, that is $`\sin\frac{\pi g}2 \lt \sin\frac{\pi a}2\sin\frac{\pi b}2`$. As $`\sin(t\bar b)\ge t\sin\bar b`$, this gives $`t \lt \sin\frac{\pi a}2\le\sin\frac{\pi a_0}2`$. And $`-\frac{2mt}a\le-\frac{2mt}{a_0}`$. ∎

*How the program proves Claim 1.21.* It covers the rectangle of the $`(\beta,t)`$ by boxes. For one box it divides $`[0,a_0]`$ into cells $`0=c_0 \lt c_1 \lt \dots \lt c_n=a_0`$ and computes an upper bound $`H_i`$ of $`\mathcal E`$ for $`a'`$ in the $`i`$-th cell and $`(\beta,t)`$ in the box. The integral over $`s`$ is divided into pieces. On each piece the second derivatives are enclosed, and the weights $`1`$ and $`s`$ are integrated exactly. For $`a`$ in the $`i`$-th cell the mean of the step function $`H`$ over $`[0,a]`$ is monotone in $`a`$, so it is at most the larger one of its values at $`c_{i-1}`$ and $`c_i`$. So it is enough that $`\sum_{j\le i}H_j(c_j-c_{j-1}) \lt 0`$ for all $`i`$. If this fails, the box is divided, or the cells are made finer.

## 1.14 The programs

**First program** (`program_1/`, C++ and Python). *Intervals.* All numbers are double precision intervals. The result of every operation is widened outward by the relative amount $`2.3\cdot10^{-16}`$ plus $`10^{-300}`$, which is more than the rounding error of one operation. The values of sin and cos of the C library are trusted to an absolute error of $`4\cdot10^{-16}`$, the functions $`\frac{\sin x}x`$, $`\frac{\arcsin x}x`$, $`\frac{\arctan x}x`$ computed from them to $`2\cdot10^{-15}`$, and their derivatives to $`2\cdot10^{-14}`$ or $`10^{-13}`$, and $`\arcsin x`$ to $`10^{-15}`$. The constants enter as pairs of doubles around the exact fractions.

*Derivatives.* The program computes with a function also an enclosure of its three partial derivatives over the box (forward differentiation). At a kink, that is a minimum, a maximum or a corner of a piecewise linear function, it takes the smallest interval that contains the derivatives of all pieces that the box may meet. If the box may contain points of both types $`\sigma=1`$ and $`\sigma=-1`$, it takes the smallest interval that contains both results.

*Mean value step.* On each box the formula for $`R`$ (or $`\hat R`$) is a continuous function, also at points of the box that do not belong to the domain. There a pair $`(P,S)`$ with $`P \gt S`$ or $`S \gt 1`$ can occur. For it the programs use the formulas with $`\min(P,1-S)`$ in place of $`\min(P,S,1-P,1-S)`$, with $`b_c`$ formed from $`\min(P,1-S)`$ in the same way, and with $`\varepsilon=-1`$ exactly if $`P\le\frac12\le S`$. This is continuous, because $`b_c=0`$ for $`P=\frac12\le S`$ and for $`S=\frac12\ge P`$. At $`C=1`$ the formulas of the two types agree. The case $`S \gt 1`$ occurs only in the second program, which uses the formula of one type on the whole box. There the cell next to $`1`$ is continued linearly, $`w_0(S)=1-S`$ and $`l_0(S)=2L_0-(1-S)`$. In the first program $`S=C'\le1`$ always. Let $`p_0`$ be the center of the box, $`\ell_i`$ the half widths and $`p`$ a point of the domain in the box. Along the segment from $`p_0`$ to $`p`$ the function is continuous and has a right derivative everywhere, and this derivative is $`\sum_id_i(p-p_0)_i`$ with numbers $`d_i`$ in the computed intervals $`\Delta_i`$. (This is proved by induction over the operations. For $`\min(u,v)`$ the right derivative is that of $`u`$ or that of $`v`$.) So

```math
R(p)\le R(p_0)+\sum_i\max|\Delta_i|\ \ell_i . \tag{1.10}
```

The same holds with $`\hat R`$ in place of $`R`$ on the right side, because $`R\le\hat R`$. The program uses (1.10) also to sharpen the enclosures of five intermediate quantities, for example of $`C`$. If an interval $`\Delta_i`$ is not finite, (1.10) is not used. An operation that is not defined on the whole box gives an infinite interval or "not a number", and neither of them leads to acceptance.

*Rules.* A box of the main chart is accepted if one of these holds.

1. The enclosures show that it has no point of the domain ($`C \lt B`$ or $`C \gt 2-B`$ on the whole box).
2. It lies completely in the crossing region, in the tube or in the frame region.
3. The upper end of the enclosure of $`R`$ or $`\hat R`$, or the right side of (1.10), is less than $`-10^{-9}`$.

In the crossing charts rule 2 does not exist, and there is one more rule.

4. The lower end of the enclosure of $`\frac{\partial R}{\partial q}`$ is larger than $`10^{-6}`$.

A box that is not accepted is halved. If a box became narrower than $`2\cdot10^{-6}`$ it would be reported as open. The result is 0 open boxes. Boxes of the tube are accepted if the bound of $`\frac{\partial G}{\partial b}`$ is less than $`-10^{-7}`$ or if they have no point in the tube. For the frame region the bound of the mean must be less than $`-10^{-7}`$.

**Results of the first program.** The table gives the number of accepted boxes. There are 0 open boxes in every row. The numbers with a decimal point are the proved upper bounds of the bracket in (1.8) and of the means in Claim 1.21, rounded up.

| region | X4 | X8 | Y8 | Y52 |
|---|---|---|---|---|
| main chart (Claim 1.13) | 633,006 | 817,086 | 687,257 | 512,938 |
| crossing, $`b\le A`$ (Claim 1.14) | 19,395 | 63,103 | 20,244 | 108,585 |
| crossing, $`A\le b`$ (Claim 1.14) | 9,977 | 6,402 | 9,698 | 33,450 |
| isosceles, $`32\times32`$ cells (Claim 1.15) | -0.0359 | -0.0382 | -0.0412 | -0.0346 |
| tube, $`\sigma=1`$ (Claim 1.18) | 2,156 | 6,236 | 1,868 | 8,237 |
| tube, $`\sigma=-1`$ (Claim 1.18) | 799 | 3,761 | 896 | 12,117 |
| frame, $`\sigma=1`$, branch 1 (Claim 1.21) | 274; -0.0071 | 269; -0.0048 | 364; -0.00047 | 330; -0.00045 |
| frame, $`\sigma=1`$, branch 2 (Claim 1.21) | 256; -0.0337 | 256; -0.0528 | 256; -0.0286 | 258; -0.00033 |
| frame, $`\sigma=-1`$ (Claim 1.21) | 256; -0.0604 | 256; -0.0660 | 256; -0.0568 | 256; -0.0461 |

The last line of the output for each set is `PROVED (all parts closed)`. One set takes 30 to 60 seconds with 4 threads.

**Second program** (`program_2/`, C++ and Python). It was written separately and proves the same proposition with other means.

- *Own arithmetic.* Every operation is widened by the relative amount $`4.5\cdot10^{-16}`$ plus $`10^{-300}`$. The library functions sin, cos, arcsin, arctan are trusted to an absolute error of $`10^{-15}`$. The function $`\frac{\sin\sqrt y}{\sqrt y}`$ and its first two derivatives are computed from their series with an error bound that the code computes. The functions $`\frac{\arctan\sqrt y}{\sqrt y}`$, $`\frac{\arcsin\sqrt y}{\sqrt y}`$ and their derivatives are computed from their series near $`0`$ and from closed formulas elsewhere. Their errors are trusted to be below the bounds that the code adds, which are between $`3\cdot10^{-15}`$ and $`10^{-12}`$.
- *Own formulas* for the geometry of a triple, for the kernels and for $`R`$. The two types $`\sigma=1`$ and $`\sigma=-1`$ are treated one after the other. For each type the formula of this type is used on the whole box and at the center, and rules 1, 3, 4 are applied to it (rule 4 with $`0`$ in place of $`10^{-6}`$). A box is accepted if each of the two types is accepted, or by rule 2.
- *Other regions.* The frame region is $`a\le\frac1{32}`$. The tube is $`\frac1{16}\le A\le\frac{31}{32}`$ with $`b\le\frac A{32}`$ for $`A\le\frac78`$ and $`b\le\frac A{128}`$ for $`A\ge\frac78`$. The crossing region is the same. All lemmas of sections 1.11 to 1.13 hold for these regions with the same proofs.
- *Other local criteria:* the second way in the proof of Claim 1.15, the derivative of $`\frac GA`$ with respect to $`\frac bA`$ in the tube, and other cells in the frame region (12 octaves with 8 or more cells each).
- A box is accepted only if the proved bound is less than $`-10^{-9}`$. Results that are "not a number" are refused explicitly.

The table gives the number of all boxes that were examined, including those that were divided. There are 0 open boxes in every row.

| region | X4 | X8 | Y8 | Y52 |
|---|---|---|---|---|
| main chart, 28,672 root boxes | 25,146,916 | 44,086,364 | 30,931,140 | 43,069,118 |
| crossing, $`b\le A`$ | 49,634 | 273,972 | 55,086 | 291,746 |
| crossing, $`A\le b`$ | 14,272 | 44,002 | 13,172 | 58,188 |
| isosceles, bound for $`\frac G{Ab}`$ | -0.0564 | -0.0726 | -0.0674 | -0.0644 |
| tube, $`\sigma=1`$, two branches | 2,206; 2,030 | 1,548; 4,138 | 3,726; 3,010 | 1,468; 2,674 |
| tube, $`\sigma=-1`$ | 3,850 | 8,878 | 7,616 | 5,210 |
| frame, $`\sigma=1`$, two branches | 256; 1,024 | 258; 1,024 | 258; 1,024 | 266; 1,024 |
| frame, $`\sigma=-1`$ | 256 | 256 | 256 | 256 |

The local parts take 15 to 110 seconds for each set. The main chart has 143,233,538 boxes for the four sets together and takes longer: 8 minutes for X4 with 8 processes. The other sets have up to 1.8 times as many boxes. Its result is stored with one line for each of the 28,672 root boxes in `records/`. `prove.py ... verify` checks that every root box occurs exactly once, that no box is open, and that the largest bound is less than $`-10^{-9}`$. `prove.py ... sample 40` computes every 40th line again (717 root boxes and about 200,000 boxes for each set). All recomputed lines agree with the record in every digit. The records themselves were made with a version of the program that did not yet refuse "not a number" explicitly. All 28,672 root boxes of all four sets were then computed again with a version that does refuse it. That value never occurred, and all numbers of boxes were the same. Later we changed one rounding step in the frame region and simplified one line. After that we ran all local parts and the sample again, with the same numbers.

**What the two programs share.** The four data files; the reduction by hand in sections 1.5 to 1.13, in particular Lemma 1.11 and the idea of the four regions; the compiler, the C library, Python, and the processor. They share no code.

## 1.15 Proof of Theorem 1 (a)

Let $`4\le d\le52`$ and suppose that $`(M_{d-1})`$ holds. For $`d=4`$ this is $`(M_3)`$, a theorem of [CHX]. Take the constants $`X(d)`$. By Proposition 1.8 and Lemmas 1.4 to 1.7, condition (P) of Lemma 1.1 holds. By (1.3), $`G_{X(d)}`$ is a convex combination of the functions $`G`$ of two of the four sets, and both are $`\le0`$ by Proposition 1.12. By Lemma 1.3 this is condition (I). So $`(M_d)`$ holds by Lemma 1.1. ∎

**Remark 1.1 (strictness).** For a triple that is neither coplanar nor of the form "one line orthogonal to the other two", both ends in (1.3) are negative. So

```math
F(x,y,z) \lt 3\left(1-\frac1d\right)\quad\text{for all these triples and all }4\le d\le52. \tag{1.11}
```

**Remark 1.2 (what is used in $`\mathbb R^3`$).** Only the inequality $`(M_3)`$ is used, not its cases of equality. It is enough to know it for $`N`$ lines and all $`N`$ that are divisible by $`3`$, because the uniform measures on such sets are weakly dense in the probability measures and $`\kappa`$ is continuous.

## 1.16 Proof of Theorem 1 (b): the cases of equality

**Lemma 1.23 (the plane).** For every probability measure $`\rho`$ on the lines of a plane, $`J(\rho):=\int\int\kappa\ d\rho\ d\rho\ge\frac12`$, with equality if and only if $`\rho`$ is invariant under the quarter turn.

*Proof.* Describe a line by its angle $`\varphi`$ in radians, modulo $`\pi`$. For $`|\varphi|\le\frac\pi2`$ two lines at the angle $`\varphi`$ have $`\kappa=1-\frac2\pi|\varphi|`$. The Fourier series of this function with period $`\pi`$ is

```math
\kappa=\frac12+\frac4{\pi^2}\sum_{j=1,3,5,\dots}\frac{\cos2j\varphi}{j^2} .
```

So $`J(\rho)=\frac12+\frac4{\pi^2}\sum_{j\ \mathrm{odd}}\frac1{j^2}\left|\int e^{2ij\varphi}d\rho\right|^2`$. This is $`\frac12`$ if and only if the Fourier coefficients of order $`2j`$ vanish for all odd $`j`$. The quarter turn multiplies the coefficient of order $`2j`$ by $`(-1)^j`$, so this is the invariance under the quarter turn. ∎

*Proof of (b).* Let $`\mu`$ have equality in $`(M_d)`$. By Lemma 1.1 and (1.11), any three lines in the support of $`\mu`$ are coplanar, or one of them is orthogonal to the other two.

Call two different lines of the support *linked* if they are not orthogonal. Let $`x,y,z`$ be different lines of the support, $`x`$ linked to $`y`$ and $`y`$ linked to $`z`$. Then none of the three is orthogonal to both others. So $`x,y,z`$ are coplanar. If $`z`$ is linked to a further line $`u`$ of the support, then $`y,z,u`$ are coplanar too, and $`y,z`$ span the plane, so $`u`$ lies in the same plane. Hence each connected component of this graph lies in a plane or is a single line. Lines of different components are orthogonal.

Let $`V_i`$ be the span of the $`i`$-th component and $`d_i=\dim V_i\in\lbrace1,2\rbrace`$. The $`V_i`$ are orthogonal to each other, so there are finitely many and $`\sum d_i\le d`$. The $`i`$-th component is the set of all lines of the support that lie in $`V_i`$, because the lines of the other components are orthogonal to $`V_i`$. So it is closed. Let $`m_i`$ be its mass. Then $`\sum m_i=1`$. Moreover $`m_i \gt 0`$, because a line of the support has only neighborhoods of positive mass, and the other components are finitely many closed sets that do not contain it. Let $`\rho_i`$ be the restriction of $`\mu`$ to the $`i`$-th component, divided by $`m_i`$. Lines of different components have $`\kappa=0`$. So

```math
\frac1d=\int\int\kappa\ d\mu\ d\mu=\sum_im_i^2J(\rho_i)\ \ge\ \sum_i\frac{m_i^2}{d_i}\ \ge\ \frac{\left(\sum m_i\right)^2}{\sum d_i}\ \ge\ \frac1d .
```

Here $`J(\rho_i)=1`$ if $`d_i=1`$, and $`J(\rho_i)\ge\frac12`$ if $`d_i=2`$. The second inequality is that of Cauchy and Schwarz. So there is equality everywhere. The third inequality gives $`\sum d_i=d`$. The second one gives $`m_i=\frac{d_i}d`$. The first one gives $`J(\rho_i)=\frac12`$ for the planes, and Lemma 1.23 applies.

Conversely, let $`\mu`$ be as described in (b). Then $`\int\int\kappa\ d\mu\ d\mu=\sum_i\left(\frac{d_i}d\right)^2\frac1{d_i}=\frac1d`$. ∎

## 1.17 Proof of Theorem 1 (c): $`N`$ lines

Let $`V=(x_1,\dots,x_N)`$ and let $`\mu`$ be the uniform measure on $`V`$, with multiplicities. Then

```math
\int\int\kappa\ d\mu\ d\mu=\frac{N+2\kappa(V)}{N^2} .
```

So $`(M_d)`$ says

```math
\kappa(V)\ \ge\ \frac{N^2}{2d}-\frac N2\qquad\text{for all }N. \tag{1.12}
```

If $`N=dk`$, the right side is $`\frac{dk(k-1)}2=T_d(N)`$. The case of equality is (b) for this $`\mu`$. If $`N=dk+r`$ with $`0 \lt r \lt d`$, the right side of (1.12) is smaller than $`T_d(N)`$ by $`\frac{r(d-r)}{2d}`$. ∎

## 1.18 What a reader has to trust

- **Mathematics used without proof:** $`(M_3)`$ from [CHX], Schoenberg's theorem [Sch], and the theorem of Maxfield and Minc [MM].
- **The positivity of the kernels and (E1) to (E5)** are checked in exact arithmetic with fractions, by two programs. Here one trusts Python and about 110 to 120 lines of code in each of the two programs.
- **Proposition 1.12** rests on box programs in double precision. One trusts that the code computes the formulas of sections 1.8 to 1.13; that every operation of the processor is rounded correctly and that the compiler does not change the order of the operations (it is called with `-ffp-contract=off` and without fast-math options); and the errors of the C library that are stated in section 1.14. The script `test_library_functions.py` compares the enclosures of these functions with values of 40 digits at 20,000 random points for each function. All true values lie inside. This is a test, not a proof.
- **Two programs.** The second program is not a formal proof either, but an error in one of the two programs would have to be matched by an error in the other. Section 1.14 says what they share.
- **The formulas** were compared with the definition by numbers: `check_formulas.py` computes $`F-3(1-\frac1d)`$ from vectors in $`\mathbb R^d`$ and from Lemma 1.11 for 360,000 random triples in the dimensions $`4,6,8,20,52`$, and it compares both box programs with Lemma 1.11 at 1,000 to 3,000 random points for each region and each set.
- The text and all programs were written by AI agents. No part is formalized.

## 1.19 Files and commands

All files are in the folder `programs1/`. The file `programs1/README.md` lists the commands, and `programs1/logs/` contains the complete output. We used Python 3.13.15, clang 22.1.4 and Windows 11 on an x86-64 processor.

| command | proves | last line | time |
|---|---|---|---|
| `python positivity_exact.py` | Proposition 1.8 | `ALL CONDITIONS HOLD for d = 4..52` | 9 s |
| `python positivity_exact_2.py` | Proposition 1.8 | `ALL CONDITIONS HOLD ...`, then 4 of 4 controls and $`d=53`$ refused | 1 s |
| `python program_1/prove.py data/X4.json 4 16 16` | Proposition 1.12 for X4 | `PROVED (all parts closed)` | 28 s |
| `python program_1/prove.py data/X8.json 4 8 32` | Proposition 1.12 for X8 | `PROVED (all parts closed)` | 58 s |
| `python program_1/prove.py data/Y8.json 4 16 16` | Proposition 1.12 for Y8 | `PROVED (all parts closed)` | 39 s |
| `python program_1/prove.py data/Y52.json 4 8 16` | Proposition 1.12 for Y52 | `PROVED (all parts closed)` | 42 s |
| `python program_2/prove.py data/X4.json local 4` (and X8, Y8, Y52) | the same, all regions except the main chart | `ALL LOCAL PARTS CLOSED` | 15, 37, 37, 100 s |
| `python program_2/prove.py data/X4.json verify records/main_chart_X4.csv.gz` (and X8, Y8, Y52) | the record of the main chart is complete | `MAIN CHART CLOSED` | 1 s |
| `python program_2/prove.py data/X4.json sample 40 4 records/main_chart_X4.csv.gz` (and X8, Y8, Y52) | 717 lines of the record are computed again | `... lines that differ from the record: 0` | 10 to 12 s |

SHA-256 of the program files (the data files are in section 1.4; `programs1/SHA256SUMS.txt` lists all files):

| file | SHA-256 |
|---|---|
| `positivity_exact.py` | `8fd3e2b83a40f9a5c1260e944b27bdca16b421e50c29c3bf49b68fa1fba5e920` |
| `positivity_exact_2.py` | `905f6f8e7a25ad441c6edb1d8a6330f5b5dc07bbe368df06f195c9cfa5c96a16` |
| `program_1/interval_jets.h` | `069c0f423dc049d6c5c3df5464fa67493c821be29687abccc4ce647364c38ce2` |
| `program_1/kernels.h` | `a61d73584995070fe857724821a0d291cec80bde040bd0e025aec11a16302c94` |
| `program_1/main_chart.cpp` | `49ca839372d59a29e5b35d1aaf2c4b462fad834209aa1603d6f08023c32c12f5` |
| `program_1/local_regions.cpp` | `60cc62b6708bd4e8a864405156100c3747feca286512932e2258289385d8efa2` |
| `program_1/prove.py` | `8ffde0cdb09ceb7e7a2d81a717911ee10a4fa6ae4cdd99992571eaa94b5ad1c6` |
| `program_1/build.sh` | `0a2262837ce57ba2aa6bd98c18b97adb550ae9490b11a78738e31824efbef245` |
| `program_2/intervals_and_jets.h` | `6453fc7b75a122f1a3788d1977cb3eabb2dc00a6fdc93806f10056e9b605d2a5` |
| `program_2/boxes.cpp` | `3524ad8e9d444241ebfb06d83910b9ac809bc35559693ae3959cc0182e3574dc` |
| `program_2/prove.py` | `1c28ee535abbdecfdae4ebffa9c2b316a918e31adb411d4f47bb06961150c738` |
| `program_2/build.sh` | `2c4ff458a4887229d11e0f1c9e615c9a6bfd425adeac5ba194b0d207006f918d` |
| `records/main_chart_X4.csv.gz` | `83fda719d22c4f6c1253905f31b88c4496f6ac33a0682dd8ad7759c31c1a7127` |
| `records/main_chart_X8.csv.gz` | `0e88e11e15787fecece4e21fc47a1e38c2b60e414a785290751456480d6c8114` |
| `records/main_chart_Y8.csv.gz` | `8c607c543689e100271db0b6affb00c40df76a54881224e3818cfdbc05cd94b8` |
| `records/main_chart_Y52.csv.gz` | `1ab99ca21f413b714da4ce0809e4ddff85daa725e2d8f43d42e324ea660405f5` |

## References for Part 1

- [BV] C. Bachoc, F. Vallentin, *New upper bounds for kissing numbers from semidefinite programming*, J. Amer. Math. Soc. 21 (2008), 909–924.
- [CHX] S. Chen, Y. Hu, Z.-F. Xu, *On the Fejes Tóth problem in dimension three*, December 2026, https://github.com/ZhefengXu/On-the-Fejes-Toth-problem-in-dimension-three.
- [MM] J. E. Maxfield, H. Minc, *On the matrix equation X'X = A*, Proc. Edinburgh Math. Soc. (2) 13 (1962), 125–129.
- [Sch] I. J. Schoenberg, *Positive definite functions on spheres*, Duke Math. J. 9 (1942), 96–108.
