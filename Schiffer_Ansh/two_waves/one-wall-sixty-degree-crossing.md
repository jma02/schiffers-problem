# Testing a 60-degree crossing from one wall

Fix $k>0$ and any two distinct incident plane waves in the plane, including opposite directions. Suppose the full complex far fields of two bounded sound-soft obstacles with $C^2$ walls and connected exteriors agree for each wave. Consider a crossing of their walls on the boundary of the unbounded common exterior, at which the acute angle of the tangent lines is $60^\circ$.

**One consequence.** Neither wall can have a circular arc at the crossing. In fact, on either wall it is impossible that the signed curvature is nonzero and its first three arclength derivatives are all zero there. The other wall need not have any symmetry.

Here is the general test. Choose either wall as the first. Use orthonormal coordinates, reflecting the plane if necessary, in which the first tangent is horizontal and the second makes an angle $+\pi/3$ with it modulo $\pi$. Orient the first wall to the right and take counterclockwise turning as positive. Let $K$ be its signed curvature in physical coordinates. All derivatives below are with respect to oriented arclength. They exist under the matching hypothesis by [analyticity at an exposed crossing](../scratchpad2/transverse-crossing-descent.md).

**Theorem.** Rescale lengths by $k/2$, so the new wavenumber is 2. In these coordinates the curvature and its derivatives are $\kappa^{(a)}=(2/k)^{a+1} K^{(a)}$. At the crossing put

$$
 u=-2\kappa,\qquad
 m=\frac{\kappa''+\sqrt3\,u\kappa'+5u^3}{6(1+u^2)},\qquad
 W=\frac{\kappa'}{\sqrt3}+\frac34mu-u^2 .
\tag{1}
$$

Then

$$
\begin{aligned}
 B&=15Wmu-21Wu^2
 +\frac38(-80W^2+15m^2u^2-98mu^3-90mu+74u^4),\\
 (6m+u)\left(B-\frac{\kappa'''}{\sqrt3}\right)
    &=(90m+30u^3+65u)W .
\end{aligned}
\tag{2}
$$

Thus the first wall usually prescribes its own third curvature derivative if a matching crossing is to exist. When $6m+u=0$ and $u\ne0$, the test requires $W=0$ since $90m+30u^3+65u=(50+30u^2)u$. Equation (2) itself includes inflection points. Simultaneously reversing the two tangent rays changes the signs of $u,m$ and leaves $W,\kappa'''$ unchanged.

**Example.** If $\kappa'=\kappa''=0$ and $t=u^2>0$, then $m/u=5t/(6(1+t))$. Equation (2) reduces to

$$
 \kappa'''=
 \frac{5\sqrt3\,t(9t^3+30t^2+148t+52)}{4(t+1)(6t+1)}>0 .
\tag{3}
$$

This proves the stated exclusion, even when neither component is globally analytic.

## Why the fourth real solution matters

The [earlier calculation through degree $n+6$](sixty-degree-crossing.md) determined derivatives of the second wall using the first. We continue to degree $n+9$. We give the recurrence and its polynomial evaluation explicitly, with an [exact arithmetic check](check_one_wall_sixty.py).

By the [continuation and independence argument](orthogonal-crossing.md), the two complex total fields give four independent real solutions of the Helmholtz equation in a disk about the crossing, vanishing on both arcs. The leading homogeneous term of each combination is harmonic and vanishes on both tangents. It is therefore a multiple of $\operatorname{Im}(w^n)$ with $3\mid n$, $n>0$. Elimination of equal leading terms gives four distinct orders. Indeed the subspace of solutions vanishing to each successive order drops by at most one dimension and their intersection is zero by analyticity.

Use the normalized conformal chart $F$ from the earlier calculation, with $F(0)=0$, $F'(0)=1$, carrying the real axis onto the first wall. Write $F'(w)=\sum_{p\ge1}a_p w^{p-1}$. At step $d$ a real precomposition $w\mapsto w+c w^{d+1}$ changes the degree $d$ angular coefficient of the inverse image of the second wall by $-c\sin(d\pi/3)$. Up to $d=9$ remove each coefficient with $3\nmid d$. At multiples of three instead impose $\Re a_{d+1}=0$, since that coefficient changes by $(d+1)c$. Thus the second ray in the chart has angle

$$
 \pi/3+e_3\rho^3+e_6\rho^6+e_9\rho^9+O(\rho^{10}),\qquad \rho=|w|.
$$

Write $\iota=i\sqrt3$. Equations (5) and (7) of the [earlier calculation](sixty-degree-crossing.md), at wavenumber 2, give $e_3=e_6=0$ and allow us to write

$$
\begin{aligned}
 a_p&=e^{-i(p-1)\pi/6} b_p,\\
 (b_1,\ldots,b_8)&=(1,u,V+\iota W,-m,r+\iota j,z+\iota D,\iota C,H+\iota I),\\
 V&=(3mu-u^2)/4,\qquad r=5mu/16 .
\end{aligned}
\tag{4}
$$

Here all coefficient parameters are real. The imaginary parts in $b_3,b_5$ are written as $\sqrt3 W,\sqrt3 j$ to simplify the arithmetic below.

Normalize the leading term to $w^n-v^n$, with $v=\bar w$ on the plane. In the pulled-back Helmholtz equation the mixed derivative in $w,v$ equals $-F'(w)\overline{F'(\bar v)}$ times the solution. Starting with the leading term, every monomial $c w^a v^b$ therefore contributes the following mixed terms at later degrees, retaining only degrees up to $n+9$:

$$
 -\frac{c\,a_p\bar a_q}{(a+p)(b+q)} w^{a+p}v^{b+q},\qquad p,q\ge1.
\tag{5}
$$

At each degree $n+d$ below $n+9$, add pure powers so the two straight-ray traces vanish. Put $\omega=e^{-2\pi i/3}$. For every mixed monomial $c w^a v^b$ at that degree subtract

$$
 c\big((1-\beta)w^{n+d}+\beta v^{n+d}\big),\qquad
 \beta=\begin{cases}
 (\omega^b-1)/(\omega^d-1)&3\nmid d,\\
 1/2&3\mid d.
 \end{cases}
\tag{6}
$$

For $d=3,6$ the coefficient of $w^{n+d}-v^{n+d}$ is free. We may take it zero for computing the trace difference at $n+9$. Indeed an added term of order $n+3$ contributes the earlier degree-six difference with starting order $n+3$, and similarly for $n+6$ and the degree-three difference. Both vanish identically for every starting multiple of three by (4) and the earlier proof.

Let $E_9$ be the sum of the mixed coefficients at $n+9$ times $\omega^b-1$. It is the second straight-ray trace divided by $e^{i(n+9)\pi/3}$ minus the first. Pure powers cannot change it. The angular change of the second ray contributes $2in e^{-9i\pi/3}e_9=-2in e_9$ from the leading term alone. Consequently

$$
 E_9/(in)=2e_9 .
\tag{7}
$$

**Polynomial calculation.** Set $X=n(n+9)$. For the coefficients (4), the recurrence (5)–(6) gives

$$
 \frac{E_9}{in}=\frac{P(X)}{(X+8)(X+14)(X+20)},\qquad \deg P\le2,
\tag{8}
$$

where

$$
\begin{aligned}
 P(-8)&=\frac3{10}(600D-1260I-390Wm+65Wu+252ju),\\
 P(-14)&=\frac3{14}(360Cu+420D-210Wm+21Wu^3+91Wu+168ju),\\
 P(-20)&=\frac3{10}(90Wm+30Wu^3+65Wu-72jm-12ju).
\end{aligned}
\tag{9}
$$

Here are details for reproducing the finite expansion. In a term starting from $w^n$ or $-v^n$, exactly one exponent carries the formal $n$. At each integration record the factor $n+s$ in its denominator. The recorded offsets $s$ strictly increase along a term's successive integrations, since the pure powers in (6) put the current total degree in one exponent. The other denominator factor is a positive integer. Thus one can use the common denominator $\prod_{s=1}^8(n+s)$.

For a check using rational pairs with $\iota^2=-3$, replace $a_p$ by $(3-\iota)^{p-1}b_p$ and the minus sign in (5) by $-12$. This multiplies all terms at shift $d$ by $(2\sqrt3)^d$. Sum the terms at shift nine with their weights $\omega^b-1$, multiplying each by the missing denominator factors. The real part cancels. Divide the coefficient of $\iota$ by $41472n(n+3)(n+6)$, using $(2\sqrt3)^9=41472\sqrt3$. After inserting $V,r$ from (4), the result is a polynomial in $n$. Reducing by $n^2=X-9n$ gives zero coefficient of $n$ and a quadratic in $X$ with the three values (9). This procedure is implemented in the linked check with symbolic $n$ throughout.

By (7)–(8), the polynomial $P(X)-2e_9(X+8)(X+14)(X+20)$ has four distinct roots. Consequently $e_9=0$ and $P=0$. The last line of (9) gives a condition independent of $b_6,b_7,b_8$:

$$
 12(6m+u)j=(90m+30u^3+65u)W .
\tag{10}
$$

Along the first wall set $A+iT=\log F'$ on the real axis, taking the logarithm zero at the origin. The speed is $e^A$ and the tangent angle is $T$. Expanding (4) through $a_5$ and applying $e^{-A}\partial_x$ successively to $T$ gives at zero

$$
\begin{aligned}
 \kappa&=-u/2,\qquad
 \kappa'=\sqrt3(W-3mu/4+u^2),\\
 \kappa''&=6m(1+u^2)-\sqrt3\,u\kappa'-5u^3,\qquad
 \kappa'''=\sqrt3(B-12j).
\end{aligned}
$$

These equalities and (10) prove (1)–(2).

## How many frequencies can pass the test at one point?

Fix just the first wall, a point on it with $K\ne0$, and one of the two possible tangent lines of a $60^\circ$ crossing. Assume the wall is $C^5$ there and use the same orientation convention as above. The competitor and the two incident directions may vary with $k$.

**Corollary.** At most three positive wavenumbers can give such a matching crossing, with the following possible exception. Writing $U=-2K$ in physical units, the exceptional derivatives are

$$
 K'=\sqrt3\,U^2,\qquad K''=-8U^3,\qquad K'''=\frac{111\sqrt3}{4}U^4.
\tag{11}
$$

In this exceptional case (2) alone imposes no frequency restriction. If neither choice of tangent line satisfies (11), the union of the two lists has at most six entries.

**Proof.** Put

$$
 t=(2U/k)^2,\quad
 p=\frac{K'}{\sqrt3 U^2}-1,\quad
 L=\frac{K''+\sqrt3\,U K'+5U^3}{6U^3},\quad
 R=\frac{K'''}{\sqrt3 U^4}.
$$

Then $u^2=t$, $\lambda=m/u=Lt/(1+t)$ and $v=W/t=p+3\lambda/4$. Dividing the difference of the two sides of (2) by $ut$ gives

$$
\begin{aligned}
 G(t,\lambda)={}&(6\lambda+1)
 \left[t\left((15\lambda-21)v+
 \frac38(-80v^2+15\lambda^2-98\lambda+74)-R\right)
 -\frac{270}{8}\lambda\right]\\
 &-(90\lambda+30t+65)v .
\end{aligned}
$$

The $\lambda^2$ coefficient inside the parentheses multiplying $t$ is $45/4-30(3/4)^2+45/8=0$. Thus $G$ is affine in $t$ and at most quadratic in $\lambda$. It follows that

$$
 J(t)=(1+t)^2G(t,Lt/(1+t))
$$

is a polynomial of degree at most three. It has $J(0)=-65p$. If $J$ vanishes identically, $p=0$ and evaluating the polynomial at $-1$ gives $45L^2=0$. With $p=L=0$ the polynomial is $t(1+t)^2(111/4-R)$. This proves exactly (11). Otherwise the map from positive $k$ to positive $t$ is injective, giving the bound. $\square$

**What worked.** Four distinct orders force (8) to vanish identically. Evaluating the numerator at $-20$ removes all the higher coefficients of the other wall. This step is what makes the frequency list independent of the competitor.

**Limit of the argument.** The point and crossing line are fixed in the frequency count. The crossing could move with frequency. Passing (2) does not construct a pair, and this calculation gives no test for a nested pair or a different angle.
