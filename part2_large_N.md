# Part 2. All large numbers of lines

[Homepage](README.md) · [Illustrated guide](ONE_PAGER.md) · [Full proof](part0_intro.md) · [Verify](VERIFY.md) · [History and credit](HISTORY.md)

**Theorem 2.** Let $`4\le d\le 52`$. There is a number $`N_0(d)`$ such that $`\kappa(V)\ge T_d(N)`$ for every $`N\ge N_0(d)`$ and all $`N`$ lines $`V`$ in $`\mathbb R^d`$, repetitions allowed.

The proof is written by hand. It uses Part 1 (the bound for measures and the list of all measures with equality) and nothing else that a computer has checked. It argues by contradiction and compactness, so it gives no value for $`N_0(d)`$. Sections 2.1 to 2.4 hold for every $`d\ge 3`$ for which the statements of Part 1 are known, that is for every $`d`$ with

- **(I1)** the mean of $`\kappa`$ over two independent lines with the same law is at least $`1/d`$, for every probability measure on the lines of $`\mathbb R^d`$;
- **(I2)** if the mean is $`1/d`$ for the measure $`\nu`$, then $`\mathbb R^d`$ is an orthogonal sum of lines and planes $`V_i`$ with $`\nu(V_i)=\dim V_i/d`$, $`\nu`$ is carried by the lines that lie in one of the $`V_i`$, and the restriction of $`\nu`$ to the lines of a plane $`V_i`$ is invariant under the quarter turn of $`V_i`$.

## 2.0 Notation

In this part angles are in radians. For lines $`x,y`$, given by unit vectors, put $`f(x,y)=\arccos|x\cdot y|\in[0,\pi/2]`$, so $`f=\frac\pi2(1-\kappa)`$. For an $`N`$-tuple $`X`$ let $`S(X)=\sum f(x,y)`$ over all pairs. Let $`e_d(N)=\binom N2-T_d(N)`$. This is the number of edges of the balanced complete $`d`$-partite graph with $`N`$ vertices, and for $`N=dk+r`$, $`0\le r \lt d`$,

```math
e_d(N)=\Big(1-\frac1d\Big)\frac{N^2}2-\frac{r(d-r)}{2d}.
```

With $`c_d(N)=\frac\pi2 e_d(N)`$ the conjecture $`(C_{d,N})`$ says $`S(X)\le c_d(N)`$. If $`N`$ things are divided into at most $`d`$ classes, then at most $`e_d(N)`$ pairs lie in different classes (Turán's theorem [Di, Theorem 7.1.1]). We use this all the time.

(I1) for the uniform measure on $`X`$ says

```math
S(X)\le\frac\pi2\Big(1-\frac1d\Big)\frac{N^2}2\qquad\text{for every }N.\qquad\text{(2.0)}
```

$`C`$ and $`c`$ are positive constants that may change from line to line.

## 2.1 Two facts about orthonormal bases

Lemma 2.1 is Lemma 1 of Part 4, and Lemma 2.2 is Lemma 2 with Corollary 4.3 of Part 4. We repeat them in radians, so that this part can be read alone. For Lemma 2.2 see also Stone [St].

**Lemma 2.1.** Let $`d\ge2`$. For a unit vector $`v\in\mathbb R^d`$ we have $`\sum_i\arccos|v_i|\le(d-1)\frac\pi2`$, with equality if and only if at most two of the $`v_i`$ are different from $`0`$.

*Proof.* For $`d=2`$ there is always equality, because $`\arccos|\cos t|+\arccos|\sin t|=\pi/2`$.

$`d=3`$: let $`a_i=\arccos|v_i|\in[0,\pi/2]`$, so $`\sum\cos^2a_i=1`$. From $`\cos^2a_2\le1-\cos^2a_1=\sin^2a_1`$ we get $`a_1+a_2\ge\pi/2`$. So $`a^{\ast}:=\pi-a_1-a_2\in[0,\pi/2]`$. For three numbers with sum $`\pi`$ we have $`\cos^2a_1+\cos^2a_2+\cos^2a^{\ast}=1-2\cos a_1\cos a_2\cos a^{\ast}\le1=\sum\cos^2a_i`$. Hence $`\cos a^{\ast}\le\cos a_3`$, so $`a_3\le a^{\ast}`$. Equality holds if and only if $`\cos a_1\cos a_2\cos a^{\ast}=0`$ and $`a^{\ast}=a_3`$, so some $`v_i=0`$. Conversely, if some $`v_i=0`$, then the sum is $`\pi`$ by the case $`d=2`$.

Step from $`d-1`$ to $`d`$, $`d\ge4`$: let $`r=(v_{d-1}^2+v_d^2)^{1/2}`$. The case $`d=3`$ for the unit vector $`(v_{d-1},v_d,(1-r^2)^{1/2})`$ gives $`\arccos|v_{d-1}|+\arccos|v_d|\le\pi-\arccos(1-r^2)^{1/2}=\frac\pi2+\arccos r`$, with equality if and only if $`v_{d-1}=0`$ or $`v_d=0`$ or $`r=1`$. The induction hypothesis for $`(v_1,\dots,v_{d-2},r)`$ gives $`\sum_{i\le d-2}\arccos|v_i|+\arccos r\le(d-2)\frac\pi2`$. Add the two. If equality holds, at most two of $`v_1,\dots,v_{d-2},r`$ are different from $`0`$. If $`r=0`$ we are done. If $`r=1`$, then $`v_1=\dots=v_{d-2}=0`$ and we are done. If $`0 \lt r \lt 1`$, then one of $`v_{d-1},v_d`$ is $`0`$ and at most one of $`v_1,\dots,v_{d-2}`$ is not $`0`$, and we are done. The converse is clear. ∎

**Lemma 2.2 (random crosses).** Let every line of $`X`$ lie in a coordinate plane $`\mathrm{span}(e_i,e_j)`$ of one orthonormal basis $`e_1,\dots,e_d`$. Choose $`t_{ij}`$, $`i \lt j`$, independent and uniform in $`(-\pi/4,\pi/4)`$. Give a line of the plane $`(e_i,e_j)`$, $`i \lt j`$, at signed angle $`\varphi`$ from $`e_i`$ (mod $`\pi`$) the color $`i`$ if $`|\varphi-t_{ij}| \lt \pi/4`$ mod $`\pi`$, and the color $`j`$ otherwise. Then $`f(x,y)\le\frac\pi2P(x,y\text{ have different colors})`$ for all pairs. Hence $`S(X)\le c_d(N)`$.

*Proof.* A line on $`e_i`$ always gets the color $`i`$, so the rule does not depend on the plane in which we see it.

*One plane.* The two lines at the angles $`t_{ij}\pm\pi/4`$ form a cross which is uniform modulo a quarter turn. It separates $`x`$ and $`y`$ with probability $`f(x,y)/(\pi/2)`$, and separated means different colors.

*Two planes with exactly one common axis* $`e_i`$: let $`p,p'\in[0,\pi/2]`$ be the angles of $`x,y`$ from $`e_i`$. The line $`x`$ has color $`i`$ with probability $`1-2p/\pi`$, the line $`y`$ with probability $`1-2p'/\pi`$, and these events are independent. No other color is common to both. So $`\frac\pi2P(\text{different})=p+p'-\frac2\pi pp'`$. On the other hand $`f(x,y)=\arccos(\cos p\cos p')`$. We claim

```math
\arccos(\cos p\cos p')\le p+p'-\frac2\pi pp'\qquad(p,p'\in[0,\pi/2]).\qquad\text{(2.1)}
```

The left side is convex in $`p`$: for $`0 \lt p' \lt \pi/2`$ its derivative is $`\cos p'\sin p\ (\sin^2p'+\cos^2p'\sin^2p)^{-1/2}`$, which increases with $`\sin p`$, and for $`p'\in\lbrace0,\pi/2\rbrace`$ the left side is linear in $`p`$. The right side is linear in $`p`$. Both sides are $`p'`$ at $`p=0`$ and $`\pi/2`$ at $`p=\pi/2`$. This proves (2.1).

*Two planes without a common axis:* $`f=\pi/2`$ and the colors are always different.

Now sum over all pairs. For every outcome at most $`e_d(N)`$ pairs have different colors. ∎

The case of one plane gives: *for $`b`$ lines in a plane, $`\sum f\le\frac\pi2\lfloor b^2/4\rfloor`$.* We call this the planar bound.

## 2.2 Reduction by compactness

Suppose that the theorem fails for $`d`$. Then there are infinitely many $`N`$ with an $`N`$-tuple $`X=X_N`$ such that $`S(X_N) \gt c_d(N)`$.

**Every line has a large sum.** For $`x\in X`$ let $`U(x)`$ be the sum of $`f(x,\cdot)`$ over the other lines. By (2.0) for $`N-1`$ lines,

```math
U(x)=S(X)-S(X\setminus x)\ge\frac\pi2\Big(1-\frac1d\Big)N-C\qquad\text{for every }x\in X.\qquad\text{(2.2)}
```

**The limit measure.** Let $`\mu_N`$ be the uniform measure on $`X_N`$. For a subsequence $`\mu_N\to\nu`$ weakly, and $`\int\int f\ d\nu\ d\nu=\lim 2S(X_N)/N^2=\frac\pi2(1-\frac1d)`$. So the mean of $`\kappa`$ for $`\nu`$ is $`1/d`$, and (I2) applies. Call a measure on the lines of a plane a *cross* if it is $`\frac12(\delta_u+\delta_{u^\perp})`$. If the normalized restriction of $`\nu`$ to a plane is a cross, we replace this plane by the two lines $`u,u^\perp`$. So

```math
\mathbb R^d=V_1\oplus\dots\oplus V_p\oplus W,\qquad W=\mathrm{span}(e_1,\dots,e_q),\qquad 2p+q=d,
```

```math
\nu=\sum_{s=1}^p\frac2d\ \rho_s+\sum_{i=1}^q\frac1d\ \delta_{e_i},
```

where the sum is orthogonal, the $`e_i`$ are orthonormal, $`\rho_s`$ is a probability measure on the lines of the plane $`V_s`$ that is invariant under the quarter turn, and **no $`\rho_s`$ is a cross**.

**All lines are near a small set.** Let $`U_\nu(x)=\int f(x,y)\ d\nu(y)`$. The functions $`f(\cdot,y)`$ are Lipschitz with constant $`1`$, so $`U(x)/N-U_\nu(x)\to0`$ uniformly in $`x`$. Because of the quarter turns, $`U_\nu(x)`$ is the mean, over independent $`u_s`$ with law $`\rho_s`$, of $`\frac1d\sum_{g\in F}f(x,g)`$, where $`F`$ is the orthonormal basis made of the $`e_i`$ and all $`u_s,u_s^\perp`$. By Lemma 2.1 this is at most $`\frac1d(d-1)\frac\pi2`$. Equality holds if and only if, for almost all and hence (closed condition) for all $`u_s\in\mathrm{supp}\ \rho_s`$, the vector $`x`$ has at most two coordinates different from $`0`$ in $`F`$. Let $`Z`$ be the set of these $`x`$. By (2.2) all lines of $`X_N`$ are within some $`\varepsilon_N\to0`$ of the compact set $`Z`$. We claim

```math
Z=V_1\cup\dots\cup V_p\cup Z_W,\qquad Z_W=\bigcup_{i \lt j}\mathrm{span}(e_i,e_j)
```

($`Z_W`$ is the line $`e_1`$ if $`q=1`$ and empty if $`q=0`$).

*Proof.* Let $`x\in Z`$. If $`x\in W`$, at most two of its coordinates are not $`0`$, so $`x\in Z_W`$. If $`x\notin W`$, some component $`x_s\in V_s`$ is not $`0`$. Suppose $`x\ne x_s`$. Then $`x`$ has in every basis $`F`$ a coordinate different from $`0`$ outside $`V_s`$. So $`x_s`$ has only one coordinate different from $`0`$ in $`(u_s,u_s^\perp)`$, for every $`u_s\in\mathrm{supp}\ \rho_s`$. So $`x_s`$ is parallel to $`u_s`$ or to $`u_s^\perp`$ for all these $`u_s`$, and $`\rho_s`$ is a cross, a contradiction. So $`x\in V_s`$. The converse is clear. ∎

**Two cases.** If $`p\ge1`$, section 2.3 gives a contradiction. If $`p=0`$, then $`\nu`$ is uniform on an orthonormal basis, all lines of $`X_N`$ are near its coordinate planes and all but $`o(N)`$ are near its axes, $`(1/d+o(1))N`$ at each axis. Then Proposition 2.3 gives a contradiction.

**Proposition 2.3 (near an orthonormal basis).** Let $`d\ge3`$. There are $`\varepsilon,\varepsilon_1,\eta \gt 0`$ and $`N_1`$, depending on $`d`$, such that the following holds for $`N\ge N_1`$. Let $`e_1,\dots,e_d`$ be an orthonormal basis such that all lines of the $`N`$-tuple $`X`$ are within $`\varepsilon_1`$ of the union of the coordinate planes $`\mathrm{span}(e_i,e_j)`$, all but $`\eta N`$ of them are within $`\varepsilon`$ of the axes, and each axis has between $`(1/d-\eta)N`$ and $`(1/d+\eta)N`$ of these near lines. Then $`S(X)\le c_d(N)`$.

The proposition is proved in section 2.4. It needs neither (I1) nor (I2). We also use it in section 2.3, for lines in $`W=\mathbb R^q`$.

## 2.3 The case with a plane, $`p\ge1`$

**Groups.** For large $`N`$ the lines of $`X=X_N`$ fall into the groups $`\mathcal X_1,\dots,\mathcal X_p`$ (lines near $`V_s`$; their number $`b_s`$ satisfies $`b_s/N\to2/d`$) and $`\mathcal Z`$ (lines near $`Z_W`$; their number $`a`$ satisfies $`a/N\to q/d`$; empty if $`q=0`$). Let $`V_{\mathrm{pl}}=V_1\oplus\dots\oplus V_p`$. With $`u(\varphi)`$ the unit vector of $`V_s`$ at azimuth $`\varphi`$ we write

```math
x=((1-|h|^2)^{1/2}u(\varphi),\ h)\quad(x\in\mathcal X_s,\ h=h_x\in V_s^\perp),\qquad z=((1-|g|^2)^{1/2}\hat z,\ g)\quad(z\in\mathcal Z,\ g=g_z\in V_{\mathrm{pl}}),
```

where $`\hat z\in W`$ is a unit vector. The components of $`h_x`$ are $`h_x^t\in V_t`$ ($`t\ne s`$) and the numbers $`h_x^i=h_x\cdot e_i`$. The components of $`g_z`$ are $`g_z^s\in V_s`$. All $`|h|,|g|`$ are at most $`\varepsilon=\varepsilon_N\to0`$. The distribution of the azimuths of $`\mathcal X_s`$ tends to $`\rho_s`$. The $`\hat z`$ are within $`\varepsilon`$ of the coordinate planes of $`W`$. For every fixed $`\delta' \gt 0`$ all but $`o(N)`$ of the $`\hat z`$ are within $`\delta'`$ of the axes, $`(1/d+o(1))N`$ of them at each axis.

**Constants of $`\nu`$.** A measure $`\rho`$ on the lines of a plane that is invariant under the quarter turn has only atoms of mass at most $`1/2`$, and an atom of mass $`1/2`$ only if it is a cross. For a vector $`v\neq 0`$ of the plane, $`\int|v\cdot u|\ d\rho=\frac12\int(|v\cdot u|+|v\cdot u^\perp|)\ d\rho\ge\frac12|v|`$, with equality only if $`v`$ is parallel or orthogonal to $`\rho`$-almost all $`u`$, that is only if $`\rho`$ is a cross. No $`\rho_s`$ is a cross. So by compactness there are $`\delta_0\in(0,\pi/8]`$ and $`\gamma_0,\lambda_0\in(0,1/4]`$ such that for all $`s`$

- (arc) every closed arc (mod $`\pi`$) of length at most $`\delta_0`$ has $`\rho_s`$-mass at most $`\frac12-2\gamma_0`$;
- (proj) $`\int|v\cdot u|\ d\rho_s(u)\ge|v|/(2-2\lambda_0)`$ for all $`v\in V_s`$.

Put $`1+c_0=\min\lbrace 1/(1-2\gamma_0),\ 1/(1-\lambda_0)\rbrace \gt 1`$. In this section the constants $`C`$ may depend on $`\nu`$. The order of the choices is: $`\nu`$, then $`\delta`$, then $`\eta`$ (with $`\delta'=\eta\delta`$), then $`N\to\infty`$; $`o(1)`$ refers to $`N\to\infty`$ with the rest fixed.

**A good rotation.** Let $`T=\sum|x\cdot y|`$ over all pairs of lines from different groups, and $`w_x=\sum|x\cdot y|`$ over all $`y`$ in other groups than $`x`$, so $`\sum_xw_x=2T`$. Different groups are nearly orthogonal, so $`T=o(N^2)`$. For $`s=1,\dots,p`$, one after the other, choose two lines $`x_{s1},x_{s2}\in\mathcal X_s`$ with

```math
w_{x_{sj}}\le C\frac TN,\qquad|x_{sj}\cdot x_{tl}|\le C\frac T{N^2}\ (t \lt s,\ l=1,2),\qquad\text{azimuths of }x_{s1},x_{s2}\text{ at distance}\ge\delta_0/2 .
```

This is possible. With $`C`$ large, the first two conditions together exclude at most $`b_s/8`$ lines of $`\mathcal X_s`$; for the second one use $`\sum_{y\in\mathcal X_s}|x_{tl}\cdot y|\le w_{x_{tl}}\le CT/N`$. If the other lines of $`\mathcal X_s`$ all had azimuths at distance less than $`\delta_0/2`$ from each other, at least $`\frac78b_s`$ azimuths would lie in one arc of length $`\delta_0`$. But for large $`N`$ such an arc contains at most $`\frac58b_s`$ of them, by (arc).

Let $`V_1'=\mathrm{span}(x_{11},x_{12})`$, and let $`V_s'`$ be the projection of $`\mathrm{span}(x_{s1},x_{s2})`$ to the orthogonal complement of $`V_1'\oplus\dots\oplus V_{s-1}'`$. By induction on $`s`$, every unit vector of $`V_s'`$ is a combination of $`x_{s1},x_{s2}`$ with coefficients at most $`C`$ plus a vector of length at most $`CT/N^2`$. Indeed, for $`t \lt s`$ the projection of $`x_{sj}`$ to $`V_t'`$ has length at most $`C(|x_{sj}\cdot x_{t1}|+|x_{sj}\cdot x_{t2}|)+CT/N^2\le CT/N^2`$, and the angle between $`x_{s1}`$ and $`x_{s2}`$ is bounded from below. The planes $`V_s'`$ are orthogonal to each other and tend to $`V_s`$. Rotate $`X`$ by a rotation that tends to the identity and maps $`V_s'`$ to $`V_s`$ for all $`s`$. Everything said above stays true (with a new $`\varepsilon_N\to0`$), and $`T`$, $`w_x`$ do not change. Now for every line $`y\notin\mathcal X_s`$ the projection of $`y`$ to $`V_s`$ has length at most $`C(|x_{s1}\cdot y|+|x_{s2}\cdot y|)+CT/N^2`$. Sum over $`y`$:

```math
\sum_{z\in\mathcal Z}|g_z|\le C\frac TN,\qquad\sum_{x\in\mathcal X_s}|h_x^t|\le C\frac TN\quad(t\ne s).
```

For $`h_x^W=(h_x^1,\dots,h_x^q)`$ let $`x\in\mathcal X_s`$, fix $`i`$, and let $`z`$ run through the lines of $`\mathcal Z`$ with $`|\hat z-e_i|\le c'`$ (sign of $`z`$ with $`\hat z\cdot e_i \gt 0`$), where $`c'`$ is a small constant. For large $`N`$ there are at least $`N/(2d)`$ of them. From

```math
x\cdot z=(1-|g_z|^2)^{1/2}\sum_jh_x^j(\hat z\cdot e_j)+(\text{terms with }g_z,\text{ at most }|g_z|)
```

we get $`\frac12|h_x^i|\le|x\cdot z|+Cc'|h_x^W|+|g_z|`$. Take the mean over $`z`$ and sum over $`i`$: $`|h_x^W|\le\frac CN(w_x+\sum_z|g_z|)+Cc'|h_x^W|`$. For small $`c'`$ the last term is absorbed. Sum over $`x`$. Altogether

```math
N\Big(\sum_{s}\sum_{x\in\mathcal X_s}|h_x|+\sum_{z\in\mathcal Z}|g_z|\Big)\le C\ T.\qquad\text{(2.3)}
```

($`T=0`$ is allowed.)

**Bounds for pairs.** For $`x,x'\in\mathcal X_s`$ let $`f_2\in[0,\pi/2]`$ be the angle of the lines $`u(\varphi),u(\varphi')`$ of the plane.

(i) With representatives such that $`u(\varphi)\cdot u(\varphi')\ge0`$: $`f(x,x')\le f_2+(1+C\varepsilon^2)|h-h'|`$.

*Proof.* Go first from $`(ru(\varphi),h)`$ to $`(ru(\varphi'),h)`$, $`r^2=1-|h|^2`$. The inner product is $`r^2\cos f_2+|h|^2\ge\cos f_2`$, so the angle is at most $`f_2`$. Then go from $`(ru(\varphi'),h)`$ to $`(r'u(\varphi'),h')`$ by lifting the segment from $`h`$ to $`h'`$. The square of the element of length is $`|dh|^2+(h\cdot dh)^2/(1-|h|^2)\le|dh|^2/(1-\varepsilon^2)`$. ∎

(i′) If $`f_2\ge\delta'`$, then $`f(x,x')\le f_2+C\varepsilon(|h|+|h'|)/\delta'`$.

*Proof.* $`|x\cdot x'|\ge rr'\cos f_2-|h||h'|\ge\cos f_2-s`$ with $`s=(|h|+|h'|)^2`$, because $`rr'\ge1-\max(|h|,|h'|)^2`$. The function $`\arccos`$ is decreasing and concave on $`[0,1]`$, so $`f(x,x')\le f_2+s/\sin f_2`$. (If $`s \gt \cos f_2`$, use $`f\le\frac\pi2=\arccos0`$ and the same inequality with $`\cos f_2`$ in place of $`s`$.) Moreover $`s\le2\varepsilon(|h|+|h'|)`$, and $`\sin f_2\ge\frac2\pi\delta'`$. ∎

(ii) For $`z,z'\in\mathcal Z`$ the same two bounds hold with $`g,g'`$ in place of $`h,h'`$ and with $`f(\hat z,\hat z')`$ in place of $`f_2`$. The proofs used only that the first components lie in a subspace and the second ones in its orthogonal complement.

(iii) For lines of different groups $`f(x,y)=\frac\pi2-\arcsin|x\cdot y|\le\frac\pi2-|x\cdot y|`$.

(iv) For $`x\in\mathcal X_s`$, $`y\in\mathcal X_t`$, $`s\ne t`$: $`x\cdot y=h_x^t\cdot u(\varphi_y)+h_y^s\cdot u(\varphi_x)+O(\varepsilon(|h_x|+|h_y|))`$. For $`x\in\mathcal X_s`$ and $`z\in\mathcal Z`$ with $`|\hat z-e_i|\le2\delta'`$: $`x\cdot z=h_x^i+g_z^s\cdot u(\varphi_x)+O((\varepsilon+\delta')(|h_x|+|g_z|))`$.

**Arcs and axis clusters.** Let $`0 \lt \delta\le\delta_0/2`$, $`0 \lt \eta \lt 1`$, $`\delta'=\eta\delta`$. Cut the circle of directions (mod $`\pi`$) of each $`V_s`$ into arcs $`J`$ of equal length in $`(\delta/2,\delta]`$. For a random offset two lines with $`f_2 \lt \delta'`$ are separated with probability at most $`2\eta`$. So there are offsets such that the sum of $`|h|+|h'|`$ over the separated pairs of $`\mathcal X_s`$ with $`f_2 \lt \delta'`$ is at most $`2\eta b_s\sum_{\mathcal X_s}|h|`$. Within one arc we take the representatives with azimuth in a fixed interval of length at most $`\delta`$; then $`u(\varphi)\cdot u(\varphi')\ge0`$ for all pairs of lines of the arc.

Let $`Z_i`$ be the set of the $`z\in\mathcal Z`$ with $`\hat z`$ within $`2\delta'`$ of $`e_i`$, and $`a_i`$ its number, $`a_i/N\to1/d`$. Let $`O`$ be the set of the $`z\in\mathcal Z`$ with $`\hat z`$ not within $`\delta'`$ of any axis; $`|O|=o(N)`$. If $`f(\hat z,\hat z') \lt \delta'`$, then both lines lie in one $`Z_i`$ (if one of them is within $`\delta'`$ of $`e_i`$) or both lie in $`O`$.

Use the first bounds in (i), (ii) for the pairs in one arc, for the separated pairs with $`f_2 \lt \delta'`$, for the pairs in one $`Z_i`$ and for the remaining pairs in $`O`$. Use the second bounds for all other pairs in one group. By (2.3) the pairs in $`O`$ cost at most $`C|O|\sum|g|=o(1)T`$, and

```math
S(X)\le\frac\pi2\cdot n_{\mathrm{diff}}+\sum_s\sum_{\text{pairs in }\mathcal X_s}f_2+\sum_{\text{pairs in }\mathcal Z}f(\hat z,\hat z')+H-T+\mathrm{Err},\qquad\text{(2.4)}
```

where $`n_{\mathrm{diff}}`$ is the number of pairs from different groups, $`\mathrm{Err}\le C(\varepsilon+\varepsilon/\delta'+\eta+o(1))T`$, and $`H=\sum_s\sum_J\sum_{\text{pairs in }J}|h-h'|+\sum_i\sum_{\text{pairs in }Z_i}|g-g'|`$. By the triangle inequality

```math
H\le\sum_{s\ne t}H^{st}+\sum_{s,i}(H^{si}+H^{is}),
```

```math
H^{st}=\sum_{J\subset V_s}\sum_{\text{pairs in }J}|h^t-h'^t|,\qquad H^{si}=\sum_{J\subset V_s}\sum_{\text{pairs in }J}|h^i-h'^i|,\qquad H^{is}=\sum_{\text{pairs in }Z_i}|g^s-g'^s| .
```

**Energy inequality.** For $`a`$ real numbers $`s_i`$ and $`k`$ real numbers $`s_j'`$

```math
\sum_{i,j}|s_i-s_j'|\ \ge\ \frac ka\sum_{\text{pairs}}|s_i-s_{i'}|+\frac ak\sum_{\text{pairs}}|s_j'-s_{j'}'| .
```

*Proof.* For a threshold let $`p,q`$ be the shares of the $`s_i`$ and of the $`s_j'`$ above it. Then $`p(1-q)+q(1-p)-p(1-p)-q(1-q)=(p-q)^2\ge0`$. Multiply by $`ak`$ and integrate over the threshold. ∎

**Two consequences of weak convergence.** Let $`n_J`$ be the number of lines in the arc $`J`$ of $`V_s`$ and $`u_J`$ a direction in $`J`$. By (arc), $`n_J\le(\frac12-\gamma_0+o(1))b_s`$ for all arcs of length at most $`\delta`$ and all offsets. (Otherwise a sequence of arcs with a share larger than $`\frac12-\gamma_0+c`$ would converge to a closed arc of length at most $`\delta`$ whose closed neighborhoods have $`\rho_s`$-mass at least $`\frac12-\gamma_0+c`$.) By (proj), $`\sum_Jn_J|v\cdot u_J|\ge b_s|v|\big(\frac1{2-2\lambda_0}-C\delta-o(1)\big)`$ for all $`v\in V_s`$.

**Plane against plane.** Let $`s\ne t`$, $`J`$ an arc of $`V_s`$, $`J'`$ an arc of $`V_t`$, both with at least one line. The energy inequality for the numbers $`h_x^t\cdot u_{J'}`$ ($`x\in J`$) and $`-h_y^s\cdot u_J`$ ($`y\in J'`$) gives

```math
\sum_{x\in J,y\in J'}|h_x^t\cdot u_{J'}+h_y^s\cdot u_J|\ge\frac{n_{J'}}{n_J}\sum_{\text{pairs in }J}|(h^t-h'^t)\cdot u_{J'}|+\frac{n_J}{n_{J'}}\sum_{\text{pairs in }J'}|(h^s-h'^s)\cdot u_J| .
```

Sum over $`J'`$ with $`J`$ fixed. The factor in front of $`|h^t-h'^t|`$ is at least $`\frac{b_t}{b_s}\big(\frac1{2-2\lambda_0}-C\delta-o(1)\big)/(\frac12-\gamma_0+o(1))\ge(1+c_0)(1-C\delta-o(1))`$, because $`b_s/b_t\to1`$. The second terms are treated in the same way. With (iv), (2.3) and $`T_{st}=\sum_{\mathcal X_s\times\mathcal X_t}|x\cdot y|`$ we get

```math
T_{st}+C(\delta+\varepsilon)T\ \ge\ (1+c_0)(1-C\delta-o(1))(H^{st}+H^{ts}) .
```

**Plane against axis.** Let $`J`$ be an arc of $`V_s`$ and take the numbers $`g_z^s\cdot u_J`$ ($`z\in Z_i`$) and $`-h_x^i`$ ($`x\in J`$):

```math
\sum_{x\in J,z\in Z_i}|g_z^s\cdot u_J+h_x^i|\ge\frac{n_J}{a_i}\sum_{\text{pairs in }Z_i}|(g^s-g'^s)\cdot u_J|+\frac{a_i}{n_J}\sum_{\text{pairs in }J}|h^i-h'^i| .
```

Sum over $`J`$. In the first terms the factor is at least $`\frac{b_s}{a_i}\big(\frac1{2-2\lambda_0}-C\delta-o(1)\big)`$, and $`b_s/a_i\to2`$, so it is at least $`\frac1{1-\lambda_0}-C\delta-o(1)`$. In the second terms $`\frac{a_i}{n_J}\ge\frac{a_i}{(\frac12-\gamma_0+o(1))b_s}\to\frac1{1-2\gamma_0}`$. With $`T_{si}=\sum_{\mathcal X_s\times Z_i}|x\cdot z|`$

```math
T_{si}+C(\delta+\delta'+\varepsilon)T\ \ge\ (1+c_0)(1-C\delta-o(1))(H^{si}+H^{is}) .
```

The sums $`T_{st}`$ ($`s \lt t`$) and $`T_{si}`$ belong to different pairs of lines. So they add up to at most $`T`$, and

```math
(1+C(\delta+\delta'+\varepsilon))\ T\ \ge\ (1+c_0)(1-C\delta-o(1))\ H.\qquad\text{(2.5)}
```

**End of the case $`p\ge1`$.** By (2.5), $`H-T\le-c_1T+(C\delta+o(1))T`$ with $`c_1=c_0/(1+c_0) \gt 0`$. Choose $`\delta`$, then $`\eta`$, then $`N`$ large, so that all errors together are at most $`\frac{c_1}2T`$. Then $`H-T+\mathrm{Err}\le0`$. By the planar bound $`\sum_{\text{pairs in }\mathcal X_s}f_2\le\frac\pi2\lfloor b_s^2/4\rfloor`$. Moreover $`\sum_{\text{pairs in }\mathcal Z}f(\hat z,\hat z')\le\frac\pi2e_q(a)`$ (read $`e_1=0`$): this is trivial for $`q\le1`$, it is the planar bound for $`q=2`$, and for $`q\ge3`$ it is Proposition 2.3 in $`W=\mathbb R^q`$ for the $`a`$ lines $`\hat z`$, which fulfill its hypotheses for large $`N`$. So $`S(X)`$ is at most $`\frac\pi2`$ times the number of edges of a complete multipartite graph with $`N`$ vertices and at most $`2p+q=d`$ classes. So $`S(X)\le c_d(N)`$, a contradiction. ∎

## 2.4 Near an orthonormal basis: proof of Proposition 2.3

**Order of the constants.** First the constants $`C`$ of 2.4.2 and 2.4.3, which depend only on $`d`$; then $`\omega`$ and $`c_{\ast}=\frac1{25(d-2)}`$ (Lemma 2.10, depending only on $`d`$); then $`\vartheta\le\omega`$; then $`\varepsilon,\varepsilon_1,\eta\le\omega`$ depending on $`\vartheta`$; then $`N_1`$ depending on all of them.

### 2.4.1 Coordinates, normalization, the random coloring

Put $`n=N/d`$. The *near* lines are the lines within $`\varepsilon`$ of the axes; $`N_i`$ is the set of the near lines at $`e_i`$. These sets are fixed now and do not change under the rotation below. The other lines are the *outliers*, at most $`d\eta n`$ of them. We call the sets $`N_i`$, and also the sets $`C_i`$ defined below, *clusters*.

*Coordinates.* A line $`x`$ whose nearest axis is $`e_i`$ is represented with $`x\cdot e_i \gt 0`$, and $`x_l:=\arcsin(x\cdot e_l)`$ for $`l\ne i`$. So $`|x_l|\le\pi/4`$, because $`|x\cdot e_l|\le x\cdot e_i`$.

*Normalization.* For parameters $`\varphi_{ij}`$, $`i \lt j`$, with $`|\varphi_{ij}|\le3\varepsilon`$ let $`R_\varphi`$ be the exponential of the skew matrix that maps $`e_i\mapsto\varphi_{ij}e_j`$, $`e_j\mapsto-\varphi_{ij}e_i`$, summed over $`i \lt j`$. It adds $`\varphi_{ij}+O(\varepsilon^2)`$ to $`x_j`$ for $`x\in N_i`$ and to $`-y_i`$ for $`y\in N_j`$. Consider the $`d(d-1)/2`$ pooled families

```math
\mathcal F_{ij}=\lbrace x_j:x\in N_i\rbrace\cup\lbrace-y_i:y\in N_j\rbrace,\qquad i \lt j,
```

over near lines only. Their medians (the mean of the two middle values if the number is even) are continuous functions of $`\varphi`$, equal to a value of size at most $`\varepsilon`$, plus $`\varphi_{ij}+O(\varepsilon^2)`$. By the Poincaré–Miranda theorem some $`\varphi`$ makes all medians $`0`$, and then $`|\varphi_{ij}|\le\varepsilon+O(\varepsilon^2)`$. After this rotation the near lines have distance at most $`C\varepsilon`$ from the axes and all lines have distance at most $`\varepsilon_1+C\varepsilon`$ from the coordinate planes. We rename these numbers $`\varepsilon`$ and $`\varepsilon_1`$. *Now* let $`C_i`$ be the set of the lines whose nearest axis is $`e_i`$ (ties broken in any way). Then $`N_i\subset C_i`$, and

> **(M)** in each family $`\mathcal F_{ij}`$ at most half of the members are positive and at most half are negative.

*Type and $`m`$.* For $`x\in C_i`$ let $`k(x)`$ be the index $`l\ne i`$ with the largest $`|x_l|`$, ties broken once and for all by a fixed order. We say that $`x`$ has *type* $`k=k(x)`$. The coordinate $`x_k`$ is its *large* coordinate, the other $`d-2`$ coordinates are its *small* coordinates, and

```math
m(x):=\sum_{l\ne i,k}|x_l| .
```

Each small coordinate is at most $`\varepsilon_1`$ in absolute value. Indeed, $`x`$ is within $`\varepsilon_1`$ of a plane $`\mathrm{span}(e_p,e_{p'})`$, and $`i\in\lbrace p,p'\rbrace`$ because $`x\cdot e_i\ge d^{-1/2}`$. Say $`p=i`$. Then $`|x_l|\le\varepsilon_1`$ for $`l\ne i,p'`$; and if $`p'\ne k`$, then $`|x_{p'}|\le|x_k|\le\varepsilon_1`$. Near lines have all coordinates at most $`\varepsilon`$. Put $`\hat\varepsilon=\max(\varepsilon,\varepsilon_1)`$.

*The random coloring.* The $`t_{ij}`$, $`i \lt j`$, are independent and uniform in $`(-\pi/4,\pi/4)`$; put $`t_{ji}=t_{ij}`$. For $`i \lt j`$ we say that $`t_{ij}`$ *turns* $`x\in C_i`$ if $`x_j \gt 0`$ and $`t_{ij} \lt -\pi/4+x_j`$, or $`x_j \lt 0`$ and $`t_{ij} \gt \pi/4-|x_j|`$. It turns $`y\in C_j`$ if it would turn a line of $`C_i`$ with $`j`$-th coordinate $`-y_i`$. So $`t_{il}`$ turns $`x\in C_i`$ with probability $`2|x_l|/\pi`$. The color of $`x\in C_i`$ is $`i`$ if none of its $`d-1`$ thresholds $`t_{il}`$ turns it. Otherwise it is the index $`l`$ with the largest $`|x_l|`$ among those $`l`$ for which $`t_{il}`$ turns $`x`$ (same order for ties). For lines in the coordinate planes ($`m=0`$) this is the coloring of Lemma 2.2. (For $`y\in C_j`$ in the plane $`(e_i,e_j)`$, $`i \lt j`$, the angle from $`e_i`$ is $`\pi/2-y_i`$.) Put

```math
\mathrm{law}(x,y)=\frac\pi2\ P(x,y\text{ have different colors}).
```

For each outcome let $`\ell\ge0`$ be $`e_d(N)`$ minus the number of pairs with different colors, and let $`L=\frac\pi2\mathbb E\ell\ge0`$ ($`\mathbb E`$ is the expectation). Then

```math
S(X)=c_d(N)-L-\sum_{\text{pairs}}(\mathrm{law}-f).\qquad\text{(2.6)}
```

So we must show $`L+\sum_{\text{pairs}}(\mathrm{law}-f)\ge0`$.

*Two formulas.* For $`x,x'\in C_i`$ exactly one of them is turned by $`t_{il}`$ with probability $`2|x_l-x_l'|/\pi`$. For $`x\in C_i`$, $`y\in C_j`$ exactly one of them is turned by $`t_{ij}`$ with probability $`2|x_j+y_i|/\pi`$. (The two sets of turning thresholds are intervals at the same end of $`(-\pi/4,\pi/4)`$, or at different ends and disjoint, because each has length at most $`\pi/4`$.)

*Reflections.* The reflection $`e_l\mapsto-e_l`$ changes the sign of $`x_l`$ for $`x\notin C_l`$ and of all coordinates of the lines in $`C_l`$, and turns $`t_{il}`$ into $`-t_{il}`$ for all $`i`$. It preserves $`f`$, the law, $`m`$, types and (M).

*Metric.* In the coordinates $`(a_l)_{l\ne i}`$ of $`C_i`$, with $`s_l=\sin a_l`$, $`c_l=\cos a_l`$ and $`\chi^2=1-\sum s_l^2`$, the element of length on the sphere is $`ds^2=\sum c_l^2da_l^2+\chi^{-2}(\sum s_lc_lda_l)^2`$. The coefficient of $`da_l^2`$ is $`1+s_l^2(\sum_{k\ne l}s_k^2)/\chi^2`$, and that of $`da_lda_k`$ ($`l\ne k`$, each order counted) is $`s_lc_ls_kc_k/\chi^2`$. Let $`\tau(a)`$ be the product of the two largest $`|a_l|`$. Where all $`|a_l|\le\pi/4+\varepsilon`$ and all but one are at most $`C\hat\varepsilon`$, we have $`\chi^2\ge1/3`$ and hence

```math
ds^2\le(1+C\tau^2)|da|^2+C\tau\sum_{l\ne k}|da_l||da_k| .\qquad\text{(2.7)}
```

### 2.4.2 Bounds for single pairs

In this section $`\hat\varepsilon`$ is smaller than a positive constant that depends only on $`d`$.

**Lemma 2.4.** $`\mathrm{law}-f\ge-3(m(x)+m(y))`$ for *all* pairs.

*Proof.* Let $`\hat x`$ be $`x`$ with all small coordinates replaced by $`0`$. On the straight way in coordinates from $`x`$ to $`\hat x`$ we have $`\tau\le C\varepsilon_1`$, so $`f(x,\hat x)\le1.01\ m(x)`$ by (2.7), and $`f(x,y)\le f(\hat x,\hat y)+1.01(m(x)+m(y))`$. With the same thresholds the colors of $`x`$ and $`\hat x`$ differ only if the threshold of a small coordinate turns $`x`$. This has probability at most $`\frac2\pi m(x)`$, so $`\mathrm{law}(x,y)\ge\mathrm{law}(\hat x,\hat y)-m(x)-m(y)`$. And $`\mathrm{law}(\hat x,\hat y)\ge f(\hat x,\hat y)`$ by Lemma 2.2. ∎

**Lemma 2.5 (one cluster).** Let $`x,x'\in C_i`$, $`x'`$ near, $`u_l=|x_l-x_l'|`$, $`|u|_1=\sum u_l`$, $`|u|=(\sum u_l^2)^{1/2}`$, $`e_2(u)=\sum_{l \lt k}u_lu_k`$, and

```math
\mu(x,x'):=|u|_1-\max_lu_l,\qquad\Phi(u)=|u|_1-\frac2\pi e_2(u)-|u| .
```

Then $`\mathrm{law}-f\ge\Phi(u)-C\hat\varepsilon(m(x)+m(x')+\mu)`$ and $`\Phi(u)\ge(\frac32-\sqrt2-C\hat\varepsilon)\mu`$. In particular, for small $`\hat\varepsilon`$,

```math
\mathrm{law}-f\ \ge\ 0.08\ \mu(x,x')-C\hat\varepsilon(m(x)+m(x')) .
```

*Proof.* *The law.* Let $`A`$ ($`A'`$) be the set of the $`l`$ such that $`t_{il}`$ turns $`x`$ ($`x'`$). Then $`P(A=A')=\prod(1-2u_l/\pi)\le1-\frac2\pi|u|_1+\frac4{\pi^2}e_2(u)`$. Suppose $`A\ne A'`$ and the colors agree. Then the color is some $`c\in A\cap A'`$, and one of $`A,A'`$ contains a further $`l\ne c`$. If $`l\in A`$: since $`c`$ has the largest $`|x_c|`$ in $`A`$, $`l\ne k(x)`$ and $`x_l`$ is small; $`t_{il}`$ turns $`x`$ and $`t_{ic}`$ turns $`x'`$; these events are independent, and the probability is at most $`\varepsilon|x_l|`$. If $`l\in A'`$: in the same way $`x_l'`$ is small for $`x'`$, both $`t_{il}`$ and $`t_{ic}`$ turn $`x'`$, and the probability is at most $`\varepsilon|x_l'|`$. Sum over $`c`$ and $`l`$: at most $`C\varepsilon(m(x)+m(x'))`$. So $`\mathrm{law}\ge|u|_1-\frac2\pi e_2(u)-C\varepsilon(m(x)+m(x'))`$.

*The angle.* $`f`$ is at most the length of the straight segment in the coordinates. Let $`u_\ast=u_{l_0}`$ be the largest $`u_l`$. Then $`\sum_{l\ne k}u_lu_k\le2u_\ast\mu+\mu^2\le C|u|\mu`$. With $`\tau^{\ast}`$ the maximum of $`\tau`$ on the segment, (2.7) gives a length of at most $`(1+C\tau^{{\ast}2})|u|+C\tau^{\ast}\mu`$. On the segment all coordinates except the one with index $`k(x)`$ are at most $`\hat\varepsilon`$, so $`\tau^{\ast}\le C\hat\varepsilon`$. Also, all coordinates except one are at most $`m(x)+m(x')+\mu`$ on the segment, so $`\tau^{\ast}\le C(m(x)+m(x')+\mu)`$. It is enough to see this at the two ends. If $`l_0=k(x)`$, take the exception $`k(x)`$: for $`l\ne l_0`$ we have $`|x_l|\le m(x)`$ and $`|x_l'|\le m(x)+u_l`$ with $`u_l\le\mu`$. If $`l_0=k(x')`$, exchange the roles. If $`l_0`$ is neither, take the exception $`k(x)`$: for $`l\ne k(x),k(x')`$ both $`|x_l|\le m(x)`$ and $`|x_l'|\le m(x')`$; and $`l=k(x')\ne k(x)`$ has $`|x_l|\le m(x)`$, $`|x_l'|\le m(x)+u_l`$ with $`l\ne l_0`$, so $`u_l\le\mu`$. Hence $`C\tau^{{\ast}2}|u|+C\tau^{\ast}\mu\le C\hat\varepsilon(m(x)+m(x')+\mu)`$ and $`f\le|u|+C\hat\varepsilon(m(x)+m(x')+\mu)`$.

*The bound for $`\Phi`$.* Let $`D=u_\ast`$. The function $`(D^2+\sum_{l\ne l_0}u_l^2)^{1/2}-(\sqrt2-1)\sum_{l\ne l_0}u_l`$ is convex on the cube $`0\le u_l\le D`$, so its maximum is attained at a vertex. At a vertex with $`r`$ coordinates $`D`$ it is $`D((1+r)^{1/2}-(\sqrt2-1)r)\le D`$, because $`(1+r)^{1/2}`$ is concave in $`r`$ and equality holds for $`r=0,1`$. So $`|u|\le D+(\sqrt2-1)\mu`$. Next, $`e_2(u)\le D\mu+C\hat\varepsilon\mu`$ and $`D\le\pi/4+\varepsilon`$ (if $`l_0\ne k(x)`$, all $`u_l`$ are at most $`2\hat\varepsilon`$; if $`l_0=k(x)`$, the others are). So $`\Phi\ge D+\mu-(\frac12+C\hat\varepsilon)\mu-D-(\sqrt2-1)\mu=(\frac32-\sqrt2-C\hat\varepsilon)\mu`$, and $`\frac32-\sqrt2 \gt 0.085`$. ∎

**Two clusters.** Let $`x\in C_1`$, $`y\in C_2`$ (the other cases are the same after renaming), $`p_l=2|x_l|/\pi`$, $`q_l=2|y_l|/\pi`$ for $`l\ge3`$. Then

```math
\frac\pi2P(\text{same color})\le\frac2\pi\sum_{l\ge3}|x_ly_l|+\prod_{l\ge3}(1-p_l)(1-q_l)\cdot|x_2+y_1|+C(|x_2|m(x)+|y_1|m(y)).\qquad\text{(2.8)}
```

*Proof.* Both have the color $`l\ge3`$ only if $`t_{1l}`$ turns $`x`$ and $`t_{2l}`$ turns $`y`$, which has probability at most $`p_lq_l`$. There remains the event that both have the color $`1`$ or both have the color $`2`$. Let $`A_x`$ ($`A_y`$) be the event that some $`t_{1l}`$ turns $`x`$ (some $`t_{2l}`$ turns $`y`$), $`l\ge3`$. Outside $`A_x\cup A_y`$ the colors are equal if and only if $`t_{12}`$ turns exactly one of the two lines. The thresholds are independent, so this gives the second term. On $`A_x`$ the line $`x`$ does not have the color $`1`$, so both have the color $`2`$. So $`t_{12}`$ turns $`x`$ and wins against all $`l\ge3`$ that turn $`x`$. So these $`l`$ are small for $`x`$, and the probability is at most $`C|x_2|m(x)`$. On $`A_y`$ in the same way both have the color $`1`$, and the probability is at most $`C|y_1|m(y)`$. ∎

Also

```math
x\cdot y=\chi_x\sin y_1+\chi_y\sin x_2+\sum_{l\ge3}\sin x_l\sin y_l,\qquad\text{(2.9)}
```

```math
\chi_x=x\cdot e_1=\Big(\cos^2x_2-\sum_{l\ge3}\sin^2x_l\Big)^{1/2},\qquad \chi_y=y\cdot e_2=\Big(\cos^2y_1-\sum_{l\ge3}\sin^2y_l\Big)^{1/2},
```

and $`f-\mathrm{law}=\frac\pi2P(\text{same color})-\arcsin|x\cdot y|`$.

**Lemma 2.6.** If all coordinates of $`x\in C_1`$ and $`y\in C_2`$ are at most $`\varepsilon`$ in absolute value ($`\varepsilon`$ small), then $`f-\mathrm{law}\le1.7\sum_{l\ge3}|x_ly_l|+C\varepsilon(m(x)+m(y))`$.

*Proof.* $`0\le\cos x_2-\chi_x\le C\sum_{l\ge3}x_l^2`$, and the same for $`\chi_y`$. Since $`\cos x_2\sin y_1+\cos y_1\sin x_2=\sin(x_2+y_1)`$,

```math
\arcsin|x\cdot y|\ge|x_2+y_1|-(1+C\varepsilon)\sum_{l\ge3}|x_ly_l|-C\sum_{l\ge3}x_l^2|y_1|-C\sum_{l\ge3}y_l^2|x_2| .
```

With $`P=\sum p_l`$, $`P'=\sum q_l`$ we have $`\prod(1-p_l)(1-q_l)\le1-\frac12(P+P')`$. Now $`x_l^2|y_1|\le x_l^2|x_2+y_1|+x_l^2|x_2|`$. The first part is at most $`C\varepsilon p_l|x_2+y_1|`$ and is absorbed by $`\frac12P|x_2+y_1|`$. In the second part, if $`l\ge3`$ is small for $`x`$, then $`x_l^2|x_2|\le\varepsilon^2|x_l|\le\varepsilon^2m(x)`$; if $`l=k(x)`$, then $`x_2`$ is small and $`x_l^2|x_2|\le\varepsilon^2m(x)`$. The same holds for $`y`$. In (2.8), $`|x_2|m(x)\le\varepsilon m(x)`$ and $`|y_1|m(y)\le\varepsilon m(y)`$. Finally $`1+2/\pi \lt 1.64`$. ∎

**Lemma 2.7.** Let $`x\in C_1`$ have type $`2`$ (its large coordinate points to the axis of $`y`$), and let $`y\in C_2`$ be near. Then $`f-\mathrm{law}\le C\hat\varepsilon m(x)+3m(y)`$.

*Proof.* As in Lemma 2.4, replacing $`y`$ by $`\hat y`$ costs at most $`(1.01+1)m(y)`$. Here $`m(x)=\sum_{l\ge3}|x_l|`$. We use $`\arcsin(t-s)\ge\arcsin t-Cs`$ for $`0\le s\le t\le\sin(\pi/4+\varepsilon)`$.

($`\alpha`$) $`\hat y`$ lies in the plane $`(e_1,e_2)`$, with coordinate $`w=y_1`$ (or $`\hat y=e_2`$). Then $`\hat y`$ has the color $`1`$ or $`2`$, and it is turned if and only if $`t_{12}`$ turns it. "Both $`2`$": $`t_{12}`$ does not turn $`\hat y`$ and turns $`x`$. "Both $`1`$": $`t_{12}`$ turns $`\hat y`$ and does not turn $`x`$. So $`\frac\pi2P(\text{same color})\le|x_2+w|`$. By (2.9) $`|x\cdot\hat y|\ge|\sin(x_2+w)|-(\cos x_2-X)|\sin w|\ge|\sin(x_2+w)|-C\varepsilon m(x)^2`$, and $`|x_2+w|\le\pi/4+\varepsilon`$. So $`f-\mathrm{law}\le C\hat\varepsilon m(x)`$ for the pair $`x,\hat y`$.

($`\beta`$) $`\hat y`$ lies in the plane $`(e_2,e_l)`$, $`l\ge3`$, with coordinate $`w=y_l`$. Then $`\hat y`$ never has the color $`1`$. "Both $`2`$": $`t_{2l}`$ does not turn $`\hat y`$ and $`t_{12}`$ turns $`x`$; the probability is $`(1-q_l)\frac2\pi|x_2|`$ with $`q_l=2|w|/\pi`$. "Both $`l`$": at most $`p_lq_l`$. So $`\frac\pi2P(\text{same color})\le(1-q_l)|x_2|+\frac2\pi|x_lw|`$. And $`|x\cdot\hat y|\ge\cos w\sin|x_2|-|x_lw|`$. The inequality (2.1) with $`p=|w|`$, $`p'=\pi/2-|x_2|`$ says $`\arcsin(\cos w\sin|x_2|)\ge(1-q_l)|x_2|`$. So $`f-\mathrm{law}\le C|x_lw|\le C\varepsilon m(x)`$ for the pair $`x,\hat y`$. ∎

### 2.4.3 Three tools

Let $`G=\sum(\mathrm{law}-f)`$ over all pairs in the same cluster $`C_i`$ with at least one near line, $`\Delta=\sum\mu`$ over the same pairs, $`M=\sum m(x)`$ over all lines, and

```math
Q=L+G .
```

(The sign of $`G`$ is not known at this point.)

**Lemma 2.8 (levels).** Let $`i \lt j`$, $`0 \lt \sigma \lt 1`$, and for $`s\in(0,\pi/4)`$ let $`u(s)=|\lbrace x\in N_i:x_j \gt s\rbrace|`$ and $`v(s)=|\lbrace y\in N_j:-y_i \gt s\rbrace|`$. If $`|u-v|\ge\sigma n`$ on a set of $`s`$ of measure $`\lambda`$, then $`L\ge c\sigma^2n^2\lambda`$, provided $`\varepsilon,\eta\le c\sigma`$ and $`N\ge N(\sigma)`$. The same holds with $`u=|\lbrace x_j \lt -s\rbrace|`$, $`v=|\lbrace-y_i \lt -s\rbrace|`$.

*Proof.* Let $`n_1,\dots,n_d`$ be the class sizes of an outcome. Then $`\ell=\frac12\sum(n_i-N/d)^2-\frac{r(d-r)}{2d}\ge\frac14(n_i-n_j)^2-\frac d8`$, and $`\ell\ge0`$. With probability at least $`1-C\varepsilon`$, independently of $`t_{ij}`$, the other thresholds turn no near line. Take $`t_{ij}=-\pi/4+s`$ with $`s`$ in the given set. It turns exactly the near lines counted in $`u(s)`$ and $`v(s)`$, so $`n_i-n_j=|N_i|-|N_j|-2(u-v)+O(\eta n)`$. Since $`||N_i|-|N_j||\le2d\eta n`$, we get $`|n_i-n_j|\ge2\sigma n-C\eta n\ge\sigma n`$. (For the second version $`t_{ij}=\pi/4-s`$.) ∎

**Lemma 2.9 (control by $`Q`$).** For $`\hat\varepsilon,\eta`$ small and $`N`$ large:

(a) $`nM\le CQ`$ and $`\Delta\le CQ`$. So $`Q\ge0`$, $`G\ge-C\hat\varepsilon nM\ge-CQ`$ and $`L\le CQ`$.

(b) Let $`0 \lt \vartheta \lt 1`$, $`\rho_0 \gt 0`$, $`i,j,k`$ different. If at least $`\vartheta n`$ lines $`x`$ of $`N_i`$ have $`|x_k|\ge\rho_0`$ and at least $`\vartheta n`$ lines $`y`$ of $`N_j`$ have $`|y_k|\ge\rho_0`$, then $`Q\ge c\vartheta^2n^2\rho_0`$. (Here "$`\hat\varepsilon,\eta`$ small and $`N`$ large" may depend on $`\vartheta`$.)

*Proof of (a).* Every line is in at most $`1.1n`$ of the pairs of $`G`$. By Lemma 2.5, summed, $`0.08\Delta\le G+C\hat\varepsilon nM`$. Let $`x\in C_i`$ with $`\alpha=m(x) \gt 0`$ ($`x`$ may be an outlier). Then at least two coordinates are at least $`\alpha'=\alpha/(d-2)`$ in absolute value: the large one and the largest small one, with indices $`j`$ and $`k`$. After reflections $`a=x_j\ge\alpha'`$ and $`b=x_k\ge\alpha'`$. For $`x'\in N_i`$ write $`a'=x_j'`$, $`b'=x_k'`$.

*First case: fewer than $`n/4`$ lines $`x'`$ of $`N_i`$ have $`a'\le\alpha'/8`$.* Then $`u:=|\lbrace x'\in N_i:x_j' \gt s\rbrace|\ge(\frac34-C\eta)n`$ for $`0 \lt s \lt \alpha'/8`$. The pooled family of the pair $`i,j`$ has at most $`(2+C\eta)n`$ members. So by (M) at most $`(1+C\eta)n`$ of them have the sign that belongs to $`x_j' \gt 0`$. Hence with the partner number $`v`$ of Lemma 2.8 we have $`u+v\le(1+C\eta)n`$ and $`u-v\ge n/4`$ for all these $`s`$, and Lemma 2.8 gives $`L\ge cn^2\alpha`$. *The same* holds if fewer than $`n/4`$ lines $`x'`$ have $`b'\le\alpha'/8`$.

*Second case:* there are at least $`n/4`$ lines $`x'\in N_i`$ with $`a'\le\alpha'/8`$ and at least $`n/4`$ lines $`x''\in N_i`$ with $`b''\le\alpha'/8`$. For each $`(x',x'')`$ one of the pairs $`(x,x')`$, $`(x,x'')`$, $`(x',x'')`$ differs by at least $`\alpha'/4`$ in both coordinates $`j`$ and $`k`$: if the first two fail, then $`|b-b'| \lt \alpha'/4`$ and $`|a-a''| \lt \alpha'/4`$, so $`a''-a' \gt 5\alpha'/8`$ and $`b'-b'' \gt 5\alpha'/8`$. If a pair differs by at least $`\alpha'/4`$ in two coordinates, then its $`\mu`$ is at least $`\alpha'/4`$. Sum over the at least $`n^2/16`$ pairs $`(x',x'')`$.

In all cases

```math
n\alpha\le C\sum_{x'\in N_i}\mu(x,x')+\frac Cn(\Delta+L).
```

Sum over all $`x`$: $`nM\le C(\Delta+L)\le C(12.5\ G+L)+C\hat\varepsilon nM`$. Absorb the last term and use $`L\ge0`$: $`nM\le C(12.5\ G+12.5\ L)=12.5\ C\ Q`$. In particular $`Q\ge0`$. Then $`0.08\Delta\le G+C\hat\varepsilon nM\le Q+C\hat\varepsilon nM\le CQ`$. Since $`\Delta\ge0`$, also $`G\ge-C\hat\varepsilon nM\ge-CQ`$ and so $`L=Q-G\le CQ`$.

*Proof of (b).* Near lines have coordinates at most $`\varepsilon`$, so $`\rho_0\le\varepsilon`$. At least $`\vartheta n/2`$ lines of $`N_i`$ have $`x_k\ge\rho_0`$ (or $`\le-\rho_0`$). By Lemma 2.8 for the pair $`i,k`$ with $`\sigma=\vartheta/4`$, either $`L\ge c\vartheta^2n^2\rho_0`$, and we are done because $`L\le CQ`$, or for some $`s\in(\rho_0/2,\rho_0)`$ at least $`\vartheta n/4`$ lines $`z\in N_k`$ have $`|z_i|\ge s\ge\rho_0/2`$. In the same way $`\vartheta n/4`$ lines $`z\in N_k`$ have $`|z_j|\ge\rho_0/2`$. If at least $`\vartheta n/8`$ of the lines in one of these two groups have $`m\ge\rho_0/8`$, then $`nM\ge c\vartheta n^2\rho_0`$, and (a) finishes the proof. Otherwise there are $`\vartheta n/8`$ lines in each group with $`m \lt \rho_0/8`$. In the first group $`z_i`$ is then the large coordinate and $`|z_j| \lt \rho_0/8`$; in the second group it is the other way round. So a line of the first and a line of the second group differ by at least $`3\rho_0/8`$ in both coordinates $`i,j`$, and $`\mu\ge3\rho_0/8`$. So $`\Delta\ge c\vartheta^2n^2\rho_0`$, and (a) finishes the proof. ∎

### 2.4.4 One line against its neighbors

**Lemma 2.10.** There is $`\omega \gt 0`$, depending only on $`d`$, such that the following holds if $`\varepsilon,\varepsilon_1,\eta,\vartheta\le\omega`$ and $`N\ge1/\omega`$. Let $`x\in C_i`$ have type $`k`$ and $`\alpha=m(x) \gt 0`$, and let $`\mathcal J=\lbrace1,\dots,d\rbrace\setminus\lbrace i,k\rbrace`$. Let $`\mathcal A\subset N_i`$ and $`\mathcal B_j\subset N_j`$ ($`j\in\mathcal J`$) contain all but at most $`\vartheta n`$ lines of $`N_i`$ and $`N_j`$. If $`Q\le\omega n^2\alpha`$, then with $`c_{\ast}=\frac1{25(d-2)}`$

```math
E:=\sum_{j\in\mathcal J}\sum_{y\in\mathcal B_j}(f-\mathrm{law})(x,y)\ \le\ (1-c_{\ast})\cdot\mathrm{Gain},\qquad\mathrm{Gain}:=\sum_{x'\in\mathcal A}(\mathrm{law}-f)(x,x') .
```

The point is this. The line $`x`$ can lose in $`d-2`$ clusters at the same time, but only its own cluster pays. It works because the limit laws below form a matching, so that the $`d-2`$ losses use $`d-2`$ different small coordinates of $`x`$, while the gain is a sum over the small coordinates.

*Proof.* Suppose that the lemma is false. If we rename the axes, then $`t_{ij}`$ changes its sign for every pair whose order is reversed, and so do the members of the family $`\mathcal F_{ij}`$. The $`t_{ij}`$ stay independent and uniform. So $`f`$, the law, $`m`$, the types, (M), $`L`$ and $`Q`$ do not change, except for the order that is used for ties, and nothing below depends on that order. So we may take $`i=1`$, $`k=3`$, $`\mathcal J=\lbrace2,4,\dots,d\rbrace`$. There is a sequence of configurations with $`\varepsilon,\varepsilon_1,\eta,\vartheta\to0`$, $`N\to\infty`$, $`Q/(n^2\alpha)\to0`$, for which the conclusion fails. We do not write the index of the sequence. After reflections $`x_l\ge0`$ for all $`l`$. Put $`b:=x_3`$. Then $`\alpha\le(d-2)\varepsilon_1\to0`$ and $`|\mathcal A|/n\to1`$, $`|\mathcal B_j|/n\to1`$. Pass to a subsequence such that $`x_j/\alpha\to a_j\in[0,1]`$ ($`j\in\mathcal J`$), so $`\sum_{\mathcal J}a_j=1`$; $`b\to b_0\in[0,\pi/4]`$; $`b/\alpha\to B\in(0,\infty]`$, so $`B\ge\max a_j`$. Put $`p_0=2b_0/\pi\le1/2`$.

**Step 1: limits of the clusters at scale $`\alpha`$.** Let $`P_i`$ be the uniform distribution of $`(z_l/\alpha)_{l\ne i}`$, $`z\in N_i`$; for $`i=j\in\mathcal J`$ add the further coordinate $`z_3\sin b/\alpha`$. These are measures on powers of the compact interval $`[-\infty,\infty]`$. Pass to a subsequence for which they converge weakly. The limits are again called $`P_i`$, the limit variables are $`\xi_l^{(i)}`$ ($`l\ne i`$) and, for $`i=j\in\mathcal J`$, $`w^{(j)}`$. We have $`|w^{(j)}|\le|\xi_3^{(j)}|`$ with the same sign.

(S1) By Lemma 2.9 (a) the mean of $`m/\alpha`$ over near lines is at most $`CQ/(n^2\alpha)\to0`$. So $`P_i`$-almost surely at most one of the $`\xi_l^{(i)}`$ is not $`0`$. (The second largest $`|\xi_l|`$, truncated at $`1`$, is a continuous function, and its integral is at most the limit of the mean of $`m/\alpha`$.)

(S2) By Lemma 2.8 and $`L\le CQ`$: for $`i \lt l`$ and fixed $`R,\sigma`$ the set of the $`s\in(0,R)`$ with $`|u(\alpha s)-v(\alpha s)|\ge\sigma n`$ has measure at most $`CQ/(\sigma^2n^2\alpha)\to0`$. So $`P_i(\xi_l^{(i)} \gt s)=P_l(-\xi_i^{(l)} \gt s)`$ and $`P_i(\xi_l^{(i)} \lt -s)=P_l(-\xi_i^{(l)} \lt -s)`$ for almost all $`s \gt 0`$. So $`\xi_l^{(i)}`$ and $`-\xi_i^{(l)}`$ have the same distribution $`\Lambda_{il}`$ on $`[-\infty,\infty]`$. By (M), and since $`(0,\infty]`$ is open, $`\Lambda_{il}((0,\infty])\le\frac12`$ and $`\Lambda_{il}([-\infty,0))\le\frac12`$. For $`i \gt l`$ let $`\Lambda_{il}`$ be the image of $`\Lambda_{li}`$ under $`s\mapsto-s`$. Then $`\xi_l^{(i)}`$ has the distribution $`\Lambda_{il}`$ for all $`i\ne l`$, and the two bounds by $`\frac12`$ hold for all $`i\ne l`$.

(S3) For each cluster $`i`$ there is at most one $`l`$ with $`P_i(\xi_l^{(i)}\ne0) \gt 0`$. For if this holds for $`l`$ and $`l'`$, there are $`s_0,c' \gt 0`$ such that far out in the sequence at least $`c'n`$ lines of $`N_i`$ have $`|z_l| \gt s_0\alpha`$ and at least $`c'n`$ have $`|z_{l'}| \gt s_0\alpha`$. By (S1) all but $`o(n)`$ of them have $`m\le s_0\alpha/2`$, so in the first group $`|z_{l'}|\le s_0\alpha/2`$ and in the second $`|z_l|\le s_0\alpha/2`$. A line of the first and a line of the second group differ by at least $`s_0\alpha/2`$ in both coordinates. So $`\Delta\ge c'^2n^2s_0\alpha/4`$, against $`\Delta\le CQ=o(n^2\alpha)`$.

By (S2) and (S3) **the pairs $`\lbrace i,l\rbrace`$ with $`\Lambda_{il}\ne\delta_0`$ form a matching of $`\lbrace1,\dots,d\rbrace`$**: no index is in two of them.

**Step 2: passage to the limit.** Put $`\gamma(x')=(\mathrm{law}-f)(x,x')/\alpha`$ and $`e(y)=(f-\mathrm{law})(x,y)/\alpha`$. By Lemma 2.5 $`\gamma\ge-C\hat\varepsilon(1+m(x')/\alpha)`$, and by Lemma 2.4 $`e\le3(1+m(y)/\alpha)`$. The means of $`m/\alpha`$ tend to $`0`$. As $`\vartheta\to0`$, a uniform random line of $`\mathcal A`$ (of $`\mathcal B_j`$) has scaled coordinates with limit distribution $`P_1`$ ($`P_j`$). By Skorokhod's theorem we may take copies whose scaled coordinates converge almost surely, and for a further subsequence $`m/\alpha\to0`$ almost surely. Fatou's lemma for $`\gamma+C\hat\varepsilon(1+m/\alpha)\ge0`$ and for $`-e+3(1+m/\alpha)\ge0`$ gives

```math
\liminf\frac{\mathrm{Gain}-E}{n\alpha}\ \ge\ \int\gamma_{\ast}\ dP_1+\sum_{j\in\mathcal J}\int e_{\ast}^{(j)}\ dP_j,\qquad\text{(2.10)}
```

where $`\gamma_{\ast}`$ (and $`e_{\ast}^{(j)}`$) at a point is any lower bound for $`\liminf\gamma`$ (for $`\liminf(-e)`$) along lines whose scaled coordinates converge to this point and for which $`m/\alpha\to0`$. The value $`e_{\ast}\ge-3`$ can always be taken. Also $`\limsup E/(n\alpha)\le3(d-2)`$.

*Lower bounds for $`\gamma`$.* Let $`u_l=|x_l-x_l'|`$ and $`u_l/\alpha\to u_l^0\in[0,\infty]`$. All $`x_l'\to0`$, so $`u_3\to b_0`$. Always $`\liminf\gamma\ge0`$. Let $`\psi(u)=|u|_1-|u|`$. It does not decrease in any $`u_l`$, and $`\psi(u)\ge(2-\sqrt2)(|u|_1-\max u_l)`$ by the bound for $`|u|`$ in the proof of Lemma 2.5.

(g1) If $`b_0=0`$: $`\liminf\gamma\ge\psi(\bar u)`$ for every finite $`\bar u`$ with $`\bar u_l\le u_l^0`$. (All $`u_l\to0`$ and $`e_2(u)\le C\max(u)\mu`$, so by Lemma 2.5 $`\gamma\ge\psi(u/\alpha)-o(1)(1+\mu/\alpha)\ge(1-o(1))\psi(u/\alpha)-o(1)`$. Then use that $`\psi`$ is monotone.)

(g2) If $`u_3^0=\infty`$: $`\liminf\gamma\ge(1-p_0)\sum_{j\in\mathcal J}u_j^0`$, to be read as $`\infty`$ if some $`u_j^0=\infty`$. (If all $`u_j^0`$ are finite, put $`v=u_3`$ and $`s=\sum_{\mathcal J}u_j=O(\alpha)`$. Then $`\Phi(u)\ge v+s-\frac2\pi vs-s^2-(v+\frac{s^2}{2v})`$, $`v\to b_0`$, $`s^2/(v\alpha)\to0`$, and the error in Lemma 2.5 is $`o(1)\alpha`$. If some $`u_j^0=\infty`$, then $`\mu/\alpha\ge\min(u_3,u_j)/\alpha\to\infty`$ and $`\gamma\ge0.08\mu/\alpha-o(1)`$.)

**Step 3: $`B \lt \infty`$.** Then $`b\to0`$ and all coordinates of $`x`$ are $`O(\alpha)`$. Lemma 2.6 (with $`\varepsilon`$ replaced by $`\max(\varepsilon,b)`$) gives $`e(y)\le C\sum_l|x_l||y_l|/\alpha+o(1)(1+m(y)/\alpha)`$, so $`\limsup e\le0`$ on all clusters $`j\in\mathcal J`$. For the gain (g1) applies. With $`P_1`$-mass at least $`\frac12`$ the only coordinate of $`\xi^{(1)}`$ that can be different from $`0`$ is $`\le0`$. There $`u_j^0\ge a_j`$ for $`j\in\mathcal J`$ and $`u_3^0\ge B`$, so $`\liminf\gamma\ge\psi(a,B)\ge(2-\sqrt2)\sum_{\mathcal J}a_j=2-\sqrt2`$, because $`B\ge\max a_j`$. So $`\liminf(\mathrm{Gain}-E)/(n\alpha)\ge1-1/\sqrt2 \gt 0.29`$.

**Step 4: $`B=\infty`$.** Now $`\alpha/b\to0`$. *Upper bound for $`e`$ on the cluster $`j\in\mathcal J`$.* In (2.8), (2.9), with $`2`$ replaced by $`j`$, the line $`x`$ has type $`3`$ and $`|x_l|\le\alpha`$ for $`l\in\mathcal J`$. So

```math
e(y)\le\frac1\alpha\Big[\frac2\pi b|y_3|+\Big(1-\frac{2b}\pi\Big)|x_j+y_1|-|x\cdot y|\Big]+o(1)\Big(1+\frac{m(y)}\alpha\Big),\qquad\text{(2.11)}
```

```math
x\cdot y=\chi_x\sin y_1+\chi_y\sin x_j+\sin b\sin y_3+O(\varepsilon\alpha),\qquad \chi_x=\cos b+O(\alpha^2),\quad \chi_y=1+O(\varepsilon^2) .
```

(The terms $`|x_ly_l|`$, $`l\notin\lbrace1,3,j\rbrace`$, are at most $`\varepsilon\alpha`$; $`|x_j|m(x)\le\alpha^2`$; $`|y_1|m(y)\le\varepsilon m(y)`$.) We need three situations.

(e0) $`y_1/\alpha\to0`$ and $`y_3/\alpha\to0`$: $`\limsup e\le(1-p_0)a_j-a_j=-p_0a_j`$.

(e1) $`y_3/\alpha\to0`$, $`y_1/\alpha\to\zeta`$: $`\limsup e\le(1-p_0)|a_j+\zeta|-|a_j+\zeta\cos b_0|`$ if $`\zeta`$ is finite, and $`\limsup e\le3`$ always.

(e3) $`y_1/\alpha\to0`$, $`y_3\sin b/\alpha\to w`$: let $`r_b=\frac2\pi\frac b{\sin b}\le\frac1{\sqrt2}`$ (since $`b\le\pi/4`$) and $`r_{\ast}=\lim r_b`$. If $`w`$ is finite, $`\limsup e\le j(w):=r_{\ast}|w|+(1-p_0)a_j-|a_j+w|`$. If $`w=\pm\infty`$, then $`e\to-\infty`$, because $`r_b \lt 1`$. For $`w\ge0`$, $`j(w)\le-p_0a_j`$. For $`w \lt 0`$, $`j(w)\le(r_{\ast}+1-p_0)a_j`$, with the maximum at $`w=-a_j`$.

*Case (i): $`\Lambda_{13}\ne\delta_0`$.* By the matching $`\Lambda_{1j}=\Lambda_{3j}=\delta_0`$ for all $`j\in\mathcal J`$. So (e0) holds almost surely on every cluster $`j\in\mathcal J`$, and the clusters contribute at least $`\sum p_0a_j=p_0`$ to (2.10). For the gain: with mass at least $`\frac12`$ we have $`\xi_3^{(1)}\le0`$, and there $`u_3^0=\infty`$ and $`u_j^0=a_j`$, so $`\liminf\gamma\ge1-p_0`$; elsewhere $`\liminf\gamma\ge0`$. So $`\liminf(\mathrm{Gain}-E)/(n\alpha)\ge\frac12(1-p_0)+p_0\ge\frac12`$.

*Case (ii): $`\Lambda_{13}=\delta_0`$.* Then $`\xi_3^{(1)}=0`$ and $`u_3^0=\infty`$ almost surely, and (g2) gives $`\int\gamma_{\ast}\ dP_1=(1-p_0)\sum_{j\in\mathcal J}\int|a_j-s|\ d\Lambda_{1j}(s)`$. There is at most one $`j=j_1\in\mathcal J`$ with $`\Lambda_{1j}\ne\delta_0`$ and at most one $`j=j_3\in\mathcal J`$ with $`\Lambda_{3j}\ne\delta_0`$, and $`j_1\ne j_3`$ if both exist (matching). We compare the $`j`$-th part of the gain with the loss on the cluster $`j`$.

- $`j\ne j_1,j_3`$: the gain part is $`(1-p_0)a_j`$, and (e0) holds almost surely. The difference is at least $`(1-p_0)a_j+p_0a_j=a_j`$.
- $`j=j_1`$: $`y_3/\alpha\to0`$ almost surely, and (e1) holds with $`-\zeta`$ distributed as $`\Lambda=\Lambda_{1j}`$. If $`\Lambda(\lbrace\pm\infty\rbrace) \gt 0`$ or $`\int|s|\ d\Lambda=\infty`$, then $`\int\gamma_{\ast}=\infty`$, while $`\limsup E/(n\alpha)\le3(d-2)`$; so $`\liminf(\mathrm{Gain}-E)/(n\alpha)=\infty`$ and we are done. Otherwise the terms with $`1-p_0`$ cancel, and the difference is at least $`\int|a_j-s\cos b_0|\ d\Lambda(s)\ge a_j\Lambda([-\infty,0])\ge\frac12a_j`$.
- $`j=j_3`$: $`y_1/\alpha\to0`$ almost surely, and (e3) holds. Here $`w \lt 0`$ implies $`\xi_3^{(j)} \lt 0`$, which has mass at most $`\frac12`$. The loss is at most $`-p_0a_j+\frac12(1+r_{\ast})a_j`$, the gain part is $`(1-p_0)a_j`$, so the difference is at least $`\frac12(1-r_{\ast})a_j\ge\frac12(1-\frac1{\sqrt2})a_j \gt 0.146\ a_j`$.

Sum over $`j\in\mathcal J`$ with $`\sum a_j=1`$: $`\liminf(\mathrm{Gain}-E)/(n\alpha) \gt 0.146`$.

**Step 5.** In all cases $`\mathrm{Gain}-E\ge0.14\ n\alpha`$ and $`E\le3.1(d-2)n\alpha`$ far out in the sequence. The conclusion fails, so $`E \gt (1-c_{\ast})\mathrm{Gain}`$. Then $`\mathrm{Gain} \gt 0`$ (otherwise $`(1-c_{\ast})\mathrm{Gain}\ge\mathrm{Gain} \gt E`$), and

```math
0.14\ n\alpha\le\mathrm{Gain}-E \lt c_{\ast}\mathrm{Gain} \lt \frac{c_{\ast}}{1-c_{\ast}}E\le\frac{3.1(d-2)}{25(d-2)-1}n\alpha\le\frac{3.1}{24}n\alpha \lt 0.13\ n\alpha,
```

a contradiction. ∎

### 2.4.5 End of the proof of Proposition 2.3

The constants are chosen in the order given at the beginning of section 2.4. The word "small" stands for a factor that is as small as we like after these choices (a sum of terms $`C\vartheta/\omega`$, $`C\eta/\omega`$, $`C\hat\varepsilon`$, $`C\varepsilon\vartheta^{-2}`$, $`C\eta`$, $`C\vartheta`$). By Lemma 2.9 (a), $`nM\le CQ`$, $`\Delta\le CQ`$ and $`Q\ge0`$.

**Rare lines.** For $`i\ne k`$ let $`\beta_{ik}`$ be the $`\lceil\vartheta n/(d-1)\rceil`$-th largest value of $`|x_k|`$, $`x\in N_i`$. So at least $`\vartheta n/(d-1)`$ lines of $`N_i`$ have $`|x_k|\ge\beta_{ik}`$ and at most $`\vartheta n/(d-1)`$ have $`|x_k| \gt \beta_{ik}`$. A line $`x\in C_i`$ of type $`k`$ is *rare* if it is an outlier or $`|x_k| \gt \beta_{ik}`$. For each $`i`$ there are at most $`\vartheta n`$ near rare lines in $`C_i`$, and in total at most $`d(\vartheta+\eta)n`$ rare lines.

**Pairs in two clusters**, $`x\in C_i`$, $`y\in C_j`$, $`i \lt j`$. Call a line of $`C_i\cup C_j`$ *free* (for this pair of clusters) if it is rare and its type is not in $`\lbrace i,j\rbrace`$.

- (a) $`x`$ free, $`y`$ near: the pair is given to $`x`$. This means that $`f-\mathrm{law}`$ of this pair is counted in the sum $`E(x)`$ below.
- (b) $`y`$ free, $`x`$ near and not free: the pair is given to $`y`$.
- (c) $`x,y`$ near and not free. Lemma 2.6: $`f-\mathrm{law}\le1.7\sum_{k\ne i,j}|x_ky_k|+C\varepsilon(m(x)+m(y))`$. If $`x`$ is not of type $`k`$, then $`|x_ky_k|\le\varepsilon m(x)`$; if $`y`$ is not of type $`k`$, then $`|x_ky_k|\le\varepsilon m(y)`$. If both are of type $`k`$, both are not rare, so $`|x_ky_k|\le\varepsilon\min(\beta_{ik},\beta_{jk})`$, and by Lemma 2.9 (b) with $`\rho_0=\min(\beta_{ik},\beta_{jk})`$ (if this is positive) and $`\vartheta/(d-1)`$ in place of $`\vartheta`$ we have $`n^2\rho_0\le C\vartheta^{-2}Q`$. The sum over all pairs (c) is at most $`C\varepsilon nM+C\varepsilon\vartheta^{-2}Q\le\text{small}\cdot Q`$.
- (d) One line is an outlier whose type is in $`\lbrace i,j\rbrace`$ (so it is the index of the other cluster), the other line is near. Lemma 2.7 with the outlier in the role of $`x`$: $`f-\mathrm{law}\le C\hat\varepsilon m(\text{outlier})+3m(\text{near line})`$. Each outlier is in at most $`Cn`$ such pairs and each near line in at most $`C\eta n`$. So the sum is at most $`C\hat\varepsilon nM+C\eta nM\le\text{small}\cdot Q`$.
- (e) $`x`$ and $`y`$ are both outliers, or $`y`$ is a free outlier and $`x`$ is near and free. Lemma 2.4: $`f-\mathrm{law}\le3(m(x)+m(y))`$. Every line is in at most $`C(\eta+\vartheta)n`$ such pairs. So the sum is at most $`C(\eta+\vartheta)nM\le\text{small}\cdot Q`$.

Every pair is in exactly one class. Both near: (a), else (b), else (c). Only $`x`$ an outlier: (a) if its type is not in $`\lbrace i,j\rbrace`$, else (d). Only $`y`$ an outlier: if its type is not in $`\lbrace i,j\rbrace`$, (e) when $`x`$ is free and (b) when it is not; else (d). Both outliers: (e).

**Pairs in one cluster.** For two outliers $`\sum(\mathrm{law}-f)\ge-C\eta nM\ge-\text{small}\cdot Q`$ by Lemma 2.4. The other pairs make up $`G`$.

**Rare lines and Lemma 2.10.** For a rare $`x\in C_i`$ of type $`k`$ let $`E(x)`$ be the sum of $`f-\mathrm{law}`$ over the pairs given to $`x`$, and $`\mathrm{Gain}(x)=\sum(\mathrm{law}-f)(x,x')`$ over the $`x'\in N_i`$ that are not rare. The line $`x`$ is given pairs only with clusters $`C_j`$, $`j\in\mathcal J=\lbrace1,\dots,d\rbrace\setminus\lbrace i,k\rbrace`$. There the partners are all lines of $`N_j`$ (in (a), $`i \lt j`$) or all lines of $`N_j`$ that are not free (in (b), $`j \lt i`$), so all but at most $`\vartheta n`$. The lines of $`N_i`$ that are not rare are all but at most $`\vartheta n`$. So Lemma 2.10 applies whenever $`\alpha=m(x) \gt 0`$ and $`Q\le\omega n^2\alpha`$, and gives $`E(x)\le(1-c_{\ast})\mathrm{Gain}(x)`$. Call these rare lines good and the other rare lines bad.

Bad lines have $`\alpha=0`$ or $`\alpha \lt Q/(\omega n^2)`$. By Lemma 2.4 $`E(x)\le Cn\alpha+3\sum_{y\text{ near}}m(y)\le\frac C{\omega n}Q+3M`$. There are at most $`d(\vartheta+\eta)n`$ of them, so $`\sum_{\text{bad}}E(x)\le C(\vartheta+\eta)(Q/\omega+nM)\le\text{small}\cdot Q`$. By Lemma 2.5 $`\mathrm{Gain}(x)\ge-C\hat\varepsilon(nm(x)+M)`$, so $`\sum_{\text{bad}}\mathrm{Gain}(x)\ge-\text{small}\cdot Q`$.

The pairs $`(x,x')`$ in the sums $`\mathrm{Gain}(x)`$ are all different ($`x`$ is rare, $`x'`$ is not), and they are pairs of $`G`$. Let $`G_{\mathrm{rest}}`$ be the sum of $`\mathrm{law}-f`$ over the pairs of $`G`$ that do not occur in them. By Lemma 2.5 $`G_{\mathrm{rest}}\ge-C\hat\varepsilon nM\ge-\text{small}\cdot Q`$.

**Sum.** Let $`\mathcal G=\sum_{\text{good}}\mathrm{Gain}(x)`$ and $`\mathcal G'=\sum_{\text{bad}}\mathrm{Gain}(x)`$. Then $`Q=L+\mathcal G+\mathcal G'+G_{\mathrm{rest}}`$ and

```math
L+\sum_{\text{pairs}}(\mathrm{law}-f)\ \ge\ L+\mathcal G+\mathcal G'+G_{\mathrm{rest}}-(1-c_{\ast})\mathcal G-\text{small}\cdot Q
```

```math
=c_{\ast}Q+(1-c_{\ast})(L+\mathcal G'+G_{\mathrm{rest}})-\text{small}\cdot Q\ \ge\ (c_{\ast}-\text{small})\ Q\ \ge\ 0,
```

because $`L\ge0`$, $`\mathcal G',G_{\mathrm{rest}}\ge-\text{small}\cdot Q`$ and $`Q\ge0`$. By (2.6) $`S(X)\le c_d(N)`$. ∎

This finishes the proof of Theorem 2. ∎

## 2.5 What is used, and what is missing for an explicit number

*Used from Part 1:* (2.0) for $`N-1`$ lines in (2.2), the fact that $`1/d`$ is the minimum for measures, and the list (I2) of the measures with equality. All three enter only in section 2.2. *Used from textbooks:* Turán's theorem [Di], the Poincaré–Miranda theorem [Mi], weak compactness of probability measures and Skorokhod's representation theorem [Bi], Fatou's lemma. No number that a program has computed enters sections 2.1 to 2.4.

*Missing for an explicit $`N_0(d)`$:* a quantitative form of (I2), that is a bound for the distance of a measure from the list in terms of its deficit; a quantitative border between the cases $`p\ge1`$ and $`p=0`$, because $`c_0\to0`$ when all $`\rho_s`$ tend to crosses; rates for the terms $`o(1)`$ in section 2.3; and a version of Lemma 2.10 without a sequence. All other steps give constants that can be written down. We expect the resulting number to be very large, far beyond the first open case $`N=13`$ in $`\mathbb R^4`$.
