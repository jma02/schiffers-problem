# Two close directions chosen before either measurement

The [angular variation theorem](two-waves-under-small-angular-variation.md) uses two different axes to cut down the common zeros on a sphere. Its proof degenerates as the two directions approach one another. Here we use the derivative of the limiting field with respect to the incident direction. This also gives a result in dimension two.

Let $n\ge2$. As before use bounded closed sound-soft solids with $C^2$ boundary and connected exterior. Scale lengths by the fixed wavenumber and choose the origin. Fix $0<s<R_0<R$ with $\lambda_1(B_s)>1$ and fix $\tau>0$. For $D\subset B_{R_0}$ take $h_D$ zero on $D$, one on $S_R$ and harmonic in between. Denote its average over $S_r$ by $\bar h_D(r)$.

**Theorem.** There are $\varepsilon,\theta_0>0$ depending only on these parameters and dimension with the following property. If
$$
   \int_{B_s}h_D\ge\tau,\qquad
   \|h_D-\bar h_D(|\cdot|)\|_{L^2(B_R)}<\varepsilon,               \tag{1}
$$
then the full complex far fields for **any** two directions $d_1,d_2$ with
$$
              0<\arccos(d_1\cdot d_2)<\theta_0                    \tag{2}
$$
identify $D$ against every admissible competitor. The choice can precede both measurements.

**Corollary.** In $n\ge3$ one may instead prescribe any upper angle $\pi-\delta$ with $0<\delta<\pi$ and allow all positive separations up to this angle, taking $\varepsilon$ also dependent on $\delta$. Indeed (2) treats small angles, and the remaining compact interval is covered by the [two-axis theorem](two-waves-under-small-angular-variation.md) with a positive lower bound on the sine.

Both results concern exact measurements. The division used below can amplify measurement errors without bound.

## 1. Passing to an angular derivative

If the theorem fails, there are distinct matching solids $D_j,E_j$ with the error in (1) tending to zero and positive separations $\theta_j\to0$. After a rotation we can take the first direction to be $d$ and the second $d\cos\theta_j+v\sin\theta_j$ with $v\perp d$ a fixed unit vector. Consider the fields for the first wave and for the difference of the waves divided by $\theta_j$. By linearity the patterns for both of these still match. The incident parts converge smoothly on compact sets to
$$
           e^{ix\cdot d},\qquad i(x\cdot v)e^{ix\cdot d}.          \tag{3}
$$

We use [Sections 1 and 2 of the angular variation proof](two-waves-under-small-angular-variation.md#1-what-a-radial-limit-implies). The auxiliary functions converge along a subsequence to a radial $h$ positive for $r>b$ with $0\le b<s$ and zero for $0<r<b$. Extend $h$ beyond $R$ by continuing its increasing or constant outer radial harmonic expression. The two sequences of total fields extended by zero converge along a further subsequence weakly in local $H^1$, strongly in local $L^2$ and almost everywhere to $U,V$. The relevant details of the extension of that proof are as follows.

* For each incident sequence the compactness proof needs only smooth convergence of its incident parts on fixed annuli. If a field norm diverges, normalization makes the limiting incident part zero. The outer representation applies to the outgoing remainder. The bound confining the competitors uses only the first, unscaled incident plane wave.
* On $r>b$ each spherical coefficient $u$ of degree $l$ satisfies
$$
    d(r^{n-1}u')=(l(l+n-2)r^{n-3}-r^{n-1})u\,dr
                                 +u\,h^{-1}d(r^{n-1}h').           \tag{4}
$$
  The endpoint condition $u(b)=0$ if $b>0$ follows from estimate (5) there in every dimension. In dimension two, if $b=0$ and $l\ge1$, use $\int_0^\rho |u|^2\,dr/r<\infty$ directly from the angular energy in place of Hardy's inequality. For $l=0$ write $w(y)=u(e^{-y})$. Then $w'\in L^2$ for large $y$, $w(y)=O(\sqrt y)$ by integration, and $y|w'(y)|^2\to0$ along a sequence. Hence $r\bar u u'\to0$ along that sequence. These facts give the same zero imaginary flux and uniqueness for each coefficient with prescribed incoming part. The high-degree estimate (8) there uses only $l\ge1$.
* The spherical expansion and its angular derivatives on any compact radial interval converge uniformly on compact subsets of the complex angular variable. Indeed (8) permits an arbitrarily large comparison radius and hence arbitrarily fast exponential decay in degree on that interval. In dimension two the zonal polynomials are $\cos(l\arccos z)$ and obey the same exponential bounds.

In particular for $r>b$ there is a function $F$ continuous in $r$ and entire in $z$ with
$$
     U(r\omega)=F(r,z),\qquad V(r\omega)=(\omega\cdot v)F_z(r,z),
                   \qquad z=\omega\cdot d .                       \tag{5}
$$
For the second identity, rotate the limiting first field so its incidence direction moves along $d\cos\theta+v\sin\theta$. Each fixed degree transforms in a finite-dimensional space, so its derivative satisfies the same equation (4) and the same homogeneous endpoint requirements, with the incoming part of the second wave in (3). Uniqueness of the coefficients proves (5). No differentiation of the varying obstacles is involved. For every $r>b$, $F(r,\cdot)$ is nontrivial by the high angular orders in (8) of the cited proof.

## 2. Repeated angular zeros

Set
$$
       p(r)=r^{n-1}h(r)^2,\quad t(r)=\int_{R}^{r}\frac{ds}{p(s)},
                \qquad Y(t(r),z)=F(r,z)/h(r) .
$$
On $r>b$ the new coordinate is strictly increasing and $C^1$. Equation (4) gives
$$
       Y_{tt}+\frac{p(r)^2}{r^2}
          \big((1-z^2)Y_{zz}-(n-1)zY_z\big)+p(r)^2 Y=0.          \tag{6}
$$
Indeed $p(u/h)'=r^{n-1}(h u'-u h')$, so the measure terms cancel on differentiation. Each angular coefficient in $t$ now has a continuous second derivative. Equation (6) holds classically also after any number of angular derivatives. On compact intervals the uniform expansions from Section 1 give uniform convergence for the function and the right side for its second derivative, also after angular differentiation. Integrating twice, with the two endpoint values to fix the affine part, justifies the assertion.

**Lemma.** The set of radii $r>b$ where either $F(r,1)F(r,-1)=0$ or $F(r,\cdot)$ has a multiple real zero in $(-1,1)$ is at most countable.

Fix a multiplicity $m\ge2$ for an interior zero and suppose points of exactly this multiplicity accumulate at a point $(t_*,z_*)$ of the same multiplicity. Here multiplicity is the order in $z$. Write $Y_j=\partial_z^j Y$. Multiplying $Y_{m-1}$ by a constant phase and taking its real part gives a real function with nonzero $z$ derivative at the point. Its nearby zeros lie on a real $C^2$ graph $z=\zeta(t)$ by the implicit function theorem. Thus along a sequence of distinct $t$ tending to $t_*$ both $Y_{m-1}(t,\zeta(t))$ and $Y_{m-2}(t,\zeta(t))$ vanish. The first has zero first derivative and the second has zero first and second derivatives at $t_*$ by Taylor expansion. Consequently there
$$
 \begin{aligned}
       (Y_{m-1})_t&=-\zeta'Y_m,\\
       0&=(Y_{m-2})_{tt}+2\zeta'(Y_{m-1})_t+(\zeta')^2Y_m
              =(Y_{m-2})_{tt}-(\zeta')^2Y_m .
 \end{aligned}
$$
On the other hand (6) differentiated $m-2$ times in $z$ gives
$$
        \left((\zeta')^2+\frac{p(r)^2}{r^2}(1-z_*^2)\right)Y_m=0 ,
$$
which is impossible at this interior point. For each fixed $m$ the set is therefore discrete in itself and countable by second countability.

At a fixed endpoint $z_*=\pm1$ take any multiplicity $m\ge1$. If points of that multiplicity accumulate at another of the same multiplicity, $(Y_{m-1})_{tt}=0$ there by Taylor expansion in $t$. But (6) differentiated $m-1$ times now gives
$$
               (Y_{m-1})_{tt}
                 =\frac{p(r)^2}{r^2}(2m+n-3)z_*Y_m\ne0 .
$$
This gives countability also at the endpoints. There are no zeros of infinite multiplicity, so taking the countable union proves the lemma.

## 3. Why the exceptional radii do not allow a wall

Outside the countable set the common zeros in (5) require
$$
           \omega\cdot d=z,\qquad \omega\cdot v=0
$$
for one of finitely many $z\in(-1,1)$. On a circle there are no such points. In $n\ge3$ their deletion leaves the sphere connected by the argument for (10) in the [two-axis proof](two-waves-under-small-angular-variation.md#3-use-of-both-waves-and-conclusion).

To finish, apply the comparison of that same section. In detail, (1) gives $\limsup |D_j|\le |B_b|<|B_s|$. A competitor contained in $D_j$ is excluded by Faber–Krahn as there. Otherwise a bounded component of the true fluid outside the closure of the unbounded common exterior has volume greater than $|B_s|$. The two fields on it vanish on its boundary. Extend their restrictions by zero and take limits $W_1,W_2$ along a common subsequence. The first limit is nonzero in $L^2$ outside $B_{b+\delta}$ for $0<\delta<s-b$ since $U$ is nonzero almost everywhere there, the volumes outside this ball stay bounded below and all the components stay in a fixed ball. Wherever $r>b$ and the pair $(U,V)$ is nonzero, the quotient
$$
                 \frac{W_1\bar U+W_2\bar V}{|U|^2+|V|^2}
$$
is locally $H^1$ and takes only the values zero and one almost everywhere. It thus has a locally constant representative.

For a radius outside the countable set this representative has one value on the sphere off the common zeros. The same holds at an exceptional radius. Given any two points with nonzero pairs there, continue them at their fixed angles to a sufficiently close nonexceptional radius. By continuity and local constancy each retains its value. The values agree on the nearby sphere. Thus on every sphere with $r>b$ the value is single, and it varies locally constantly with the radius since there is always a nonzero point. Compact support forces the value zero everywhere, contradicting the nonvanishing of $W_1$. This completes the proof.

**What worked.** Dividing by $h$ and changing the radial variable in (6) restores two classical radial derivatives even when the radial equation has a measure coefficient. The multiplicity argument only needs a sequence of repeated zeros, without a prior smooth parametrization of a zero curve.

**Limitations.** The angular derivative identity (5) uses a radial limiting equation. For a general obstacle the incident derivative need not be a spatial rotation of the field. Opposite directions do not yield the derivative in (3). The [checks](check_repeated_angular_zeros.py) test the coordinate change and the differentiated equation at ordinary and endpoint zeros.
