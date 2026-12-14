# Two poles on a path through a planar gap

Let $K,W$ be bounded Jordan domains in the plane with $\overline K\subset W$. Compare the two sound-soft obstacles $K\cup A$ and $W\cup A$, where $A$ may be empty or consist of common components at positive distance outside $\overline W$. Both obstacles have $C^2$ boundaries and connected exteriors. Write $E$ for the exterior of $K\cup A$.

Let $F$ map $a<|t|<1$ conformally onto the gap $W\setminus\overline K$, taking the inner rim to $\partial K$. Assume it is holomorphic and one-to-one on a neighborhood of the closed annulus.

**Theorem.** Suppose there is a ray from zero along which $F$ has holomorphic continuation from the annulus in both directions, with the following properties.

* On the outward part $|t|>a$ the continued values lie in $E$.
* In the determination along the ray the map has a pole at infinity and a pole or a regular value at zero. Both expansions may be in fractional powers. Precisely, after a fixed finite root substitution at either end we require a convergent Laurent series with finite principal part.

Then for every $k>0$ and every incident direction $d$,

$$
                u^\infty_{K\cup A}(\cdot,d)
                  \ne u^\infty_{W\cup A}(\cdot,d).
\tag{1}
$$

In particular no two prescribed waves, even opposite ones, can agree on this pair. A rational map with a pole at infinity needs only the ray and exterior conditions. The orders and locations of poles away from the ray are unrestricted. The continued map can fold and need not be univalent outside the original collar. In the inward direction $|t|<a$ **no physical access** is required.

The ray can be bent as follows. Set $l=\log(1/a)$ and let $\theta$ be a continuous piecewise smooth **real-valued** function of period $2l$. Replace the two halves of the ray by

$$
  t_+(s)=a e^{s+i\theta(s)},\qquad
  t_-(s)=a e^{-s+i\theta(s)},\qquad s\ge0 .
\tag{2}
$$

Continue $F$ along each path and use the same assumptions on their ends. The exterior condition is $F(t_+(s))\in E$ for $s>0$. The periodicity in (2) ensures that the two outward determinations used below agree.

This criterion complements [the rational gap test](rational-maps-of-the-gap.md), which does not require the specified access but restricts pole orders. The [algebraic exterior-level result](all-algebraic-exterior-levels.md) uses a univalent exterior map with a simple pole at infinity. Here even the outward leading term can have arbitrary positive rational order. When the two orders are equal, making just the outer relation an ordinary Laurent series no longer suffices. We perform a second comparison at the inner relation.

**Example.** Put $a=1/2$ and take

$$
       F(t)=t+\varepsilon\left(a^4t^2+t^{-2}+(t+3)^{-2}\right),
                            \qquad 0<\varepsilon\le 10^{-3}.
\tag{3}
$$

On $0.49\le|t|\le1.01$ the perturbation before multiplication by $\varepsilon$ has divided differences bounded by $2a^4(1.01)+2/(0.49)^3+2/(1.99)^3<18$, by factoring differences. The map is regular and univalent there. On the positive ray from $a$ outwards it is real and strictly increasing by direct differentiation. The inner boundary meets the real axis only at $F(a),F(-a)$, by conjugation and injectivity on the circle, and $F(-a)<F(a)$. Thus the positive ray after $a$ maps outside $\overline K$. One may take any allowed $A$ missing the image of this ray. The poles at zero, infinity and $-3$ are all double. The coefficients in (3) are chosen to include the borderline in Section 4 for horizontal incidence.

## 1. Getting the two zeros on the same determination

Assume equal patterns. Write $U$ for the total field of $K\cup A$. Rellich's lemma and the boundary condition give zero trace also on $\partial W$. In the independent complex coordinates $X=x_1+i x_2$, $Y=x_1-i x_2$, put

$$
    p=k^2/4,\qquad \eta=ik(d_1-i d_2)/2,\qquad
       \sigma=ik(d_1+i d_2)/2 .
$$

Here $d_1,d_2$ are the coordinates of one direction $d$. We have $U_{XY}=-pU$ and incident term $e^{\eta X+\sigma Y}$ with $\eta\sigma=-p$.

Let $b>0$ be the pole order at infinity in the original variable, and $b_0\ge0$ the order at zero, set to zero for a regular value. They can be rational. Write

$$
 \begin{gathered}
    L=bl,\quad m=b_0/b,\quad F^\#(t)=\overline{F(\bar t)},\\
    P(z)=F(a e^{z/b}),\qquad Q(z)=F^\#(a e^{-z/b}).
 \end{gathered}
$$

Along $z=b(s+i\theta(s))$ these are the outward value and the conjugate of the inward value. On the continued right half-plane for $\Re z$ sufficiently large,

$$
 P(z)=A_+e^z(1+O(e^{-z/d_0})),\qquad
 Q(z)=A_-e^{mz}(1+O(e^{-z/d_0}))\quad(m>0)
\tag{4}
$$

for nonzero $A_\pm$ and a common integer $d_0$ with $m d_0\in\mathbb Z$. The corrections are convergent series in $e^{-z/d_0}$. For $m=0$ use the bounded series for $Q$. We follow unwrapped arguments on all fixed finite intervals.

We claim that one continued field $H(X,z)$ satisfies

$$
 H_{Xz}=-pQ'(z)H,\qquad H(P(z),z)=H(P(z+2L),z)=0 ,
\tag{5}
$$

with the two horizontal points on the same lift at infinity, separated in logarithmic $X$ by $2L+o(1)$. At each fixed sufficiently far $z_0$,

$$
     H(X,z_0)=e^{\eta X+\sigma Q(z_0)}
                          +O\!\left(e^{C\sqrt{|X|}}\right).
\tag{6}
$$

The bounds in (6) are uniform over each fixed interval of lifted horizontal angles.

First continue from the physical outer rim with the second zero in (5). For $-l\le s\le0$, use the same periodic formula for $\theta(s)$. Then $P(z+2L)=F(a e^{s+2l+i\theta(s)})$ follows the outward path from the outer rim, and the conjugate of $Q(z)$ moves from the outer to the inner rim inside the gap. The physical Green formula on the two exterior covers gives this continuation and preserves the outer zero by analyticity. At $s=0$ these determinations are compatible with the physical inner zero. Indeed the two paths in the gap from the inner to the outer rim have angle functions $\theta(s)$ and $\theta(-s)$ for $0\le s\le l$. They have identical real endpoint angles and are homotopic there with fixed endpoints. Thus there is no extra turn in the two coordinates. The inner rim is analytic and the local Dirichlet solution extends through it. The mixed equation transports this germ to any compact horizontal path, as in [the two-level continuation argument, Section 1](two-levels-at-a-branched-center.md).

For $s\ge0$ the horizontal points $P(z)$ and $P(z+2L)$ are on the same path at parameters $s,s+2l$. Continue the horizontal derivative $D=H_X$ by

$$
               D_z(X,z)=-p Q'(z)\int_{P(z)}^X D(S,z)\,dS .
\tag{7}
$$

Primitives use the horizontal exterior cover, with the inner germ attached at the start. On any compact part of the path use fixed chains of disks with interior joints containing the relevant horizontal paths. On these chains the primitive is bounded in supremum norm, so the linear equation continues the solution by iteration. Recover $H$ by the primitive from the first zero. The other zero persists by analytic continuation. This works through critical points of the parameter maps. On the terminal part, the change of lifted logarithm of $P$ from $z$ to $z+2L$ is $2L+o(1)$ by (4) and the real periodicity in (2). Thus both endpoints are on the intended determinations. The same continuation works over every compact subset of the terminal right half-plane, which is simply connected.

Finally at a starting physical vertical coordinate the scattered horizontal trace has growth $O(e^{C\sqrt{|X|}})$ by the Green kernel with the other coordinate fixed, including compact loops. On changing the vertical coordinate along any compact path, subtract the incident solution first. The rectangle formula [(6) of the rational gap test](rational-maps-of-the-gap.md) costs a polynomial times $e^{C\sqrt{1+|X|}}$ on horizontal paths of length $O(1+|X|)$. This proves (6). No control on all the other determinations of a rational map has been used.

## 2. Reduction to equal orders

For $m\ne1$ use [Sections 2–6 of the branched-center proof](two-levels-at-a-branched-center.md) on (4)–(7). We spell out the dependence on the leading expansion of $P$, since it now too can have fractional lower powers.

If $m<1$, take $z=\log t+i\theta$ with $\eta A_+e^{i\theta}=\alpha>0$. Up to $t=T$ the variation of $Q$ is $o(T)$ and that of $P$ through $e^{2L}T$ is $O(T)$. The derivatives in $t$ have these orders by convergence of the series. Subtracting the incident derivative in (7) gives a source $p Q' \exp(\eta P+\sigma Q)$. The ordered triangle iteration in Section 2 there bounds the derivative error between the two horizontal endpoints by $\exp(\alpha T+o(T))$, since (6) bounds the initial error and the series costs at most $\exp(2\sqrt{p\,O(T)o(T)})$. Integrating between the zeros gives this same upper bound for the outer incident term, whose logarithmic modulus is $\alpha e^{2L}T+o(T)$. This is impossible.

For $m>1$ the strip proof there applies with the common denominator $d_0$ in (4). Here is a check of each place where the outward map enters.

* With $V(w,s)=H(P(w+s),w-s)$, $0\le s\le L$, both endpoints are zero. Its equation is $V_{ww}-V_{ss}+k^2 P'(w+s)Q'(w-s)V=0$. The coefficient has leading term $k^2m A_+ A_- e^{(m+1)w-(m-1)s}$ and a convergent relative series in $e^{-w/d_0}$ with constant term one. Thus the interval of angles of length $2\pi d_0$ with positive leading coefficient at both ends and the estimates (4), (7), (8) of that proof are unchanged. In particular no periodicity of $V$ is needed.
* For $x_j(t)=P(\log t+i\theta+2jL)$, $j=0,1$, one has $x_j'(t)=A_+e^{i\theta+2jL}(1+O(t^{-1/d_0}))$, with differentiable error of derivative $O(t^{-1-1/d_0})$. The compact-shift bound and the increasing majorant ratio in (5)–(6) there therefore hold with the same leading constants. The initial horizontal bound needed for that majorant is (6) above.
* The finite-interval Fourier argument in Sections 4–6 there uses the lattice $d_0^{-1}\mathbb Z$, the leading coefficient just given and lower shifts $m+1-j/d_0$ with coefficients bounded by $C^{1+j}$ through two $s$ derivatives. These estimates follow from the convergent product series for $P'Q'$. Thus the coefficient bounds (11)–(13) there have the same errors, and the two incompatible bounds for the growth on the strip follow without any change in the remaining estimates.

This rules out unequal orders. For the rest of the proof $m=1$.

## 3. The first relation and the two growth bounds

Choose $s_0^2=-p A_+e^{2L}/A_-$ and change variables by

$$
    x=-pX/s_0,\quad y=s_0Y,\quad
        \rho=e^{-L}\in(0,1),\qquad \lambda=-\eta s_0/p .
$$

Write the continued field as $U$ in these coordinates. It is holomorphic on the product of the lifted exteriors of large disks by inversion of (4) in logarithmic coordinates. It satisfies

$$
 U_{xy}=U,\qquad U(x_1(y),y)=U(x_2(y),y)=0,\qquad
 x_1(y)\sim\rho^2 y,\quad x_2(y)\sim y .
\tag{8}
$$

Each $x_j$ has a convergent expansion in fractional powers at infinity. At fixed $y_0$ the horizontal trace is a nonzero constant times $e^{\lambda x}$ plus $O(e^{C\sqrt{|x|}})$.

We use two steps from [the algebraic exterior-level proof](all-algebraic-exterior-levels.md). These steps stop before the inference there that the original map has an ordinary pole.

1. The strip energy and transform calculation in Sections 1–2 there gives $|\lambda|\le1$. Moreover the transform of a vertical trace, with a fixed horizontal base and the positive vertical ray translated to start sufficiently far out, extends to the logarithmic cover of $|s|>\rho$. In a small sector around that ray the trace and its derivative have bounds $C_{\rho'}e^{\rho' |y|}$ for every $\rho'>\rho$. To check the inputs, the functions in the strip there are
   $f(w)=-pP(w-\log(s_0 A_-))/s_0$ and $g(w)=s_0 Q(w-\log(s_0 A_-))$.
   Their leading terms are $\rho^2 e^w,e^w$ and their relative errors, with derivatives, are $O(e^{-\Re w/d_0})$. These are exactly the estimates used in (4)–(5) of that proof. The integral (7) there requires only an asymptotically straight relation with a convergent fractional expansion. A compact horizontal change in the vertical trace multiplies its transform by a nonvanishing $e^{\Delta x/s}$ and adds a term holomorphic off zero, by the transformed mixed equation. It preserves the sector bounds with an arbitrarily small increase of the exponent.
2. Section 3 there through the Gaussian calculation (12)–(15) implies that the outer relation has the form
   $x_2(y)=y+\delta_2(1/y)$ with $\delta_2$ holomorphic at zero. Indeed the horizontal rate obeys $|\lambda|\le1$, and the vertical trace has the strict bound with $\rho'<1$. The function in (11) there cannot vanish identically since its horizontal term has a pole at $1/\lambda$ where the vertical term is regular. On the two determinations obtained by changing both coordinate signs, the equation for $q=\tfrac12\log(x/y)$ at $R=2\sqrt{xy}$ forces integer powers of $1/R$ or a nonzero real leading coefficient at $R^{-1/2}$. The latter cannot persist after a half turn, and the exceptional $\lambda=\pm1$ are excluded by (15) there. This uses just the fractional expansions and the two bounds, with no assumption on the inverse of the original $P$ beyond (4).

The new issue is that an ordinary outer relation between $x$ and $y$ does not by itself imply an ordinary inner relation.

Use [the comparable-pole transform](../scratchpad2/equal-track-laplace-test.md) on $x_2$ in (8). The formulas there use $-\lambda$ for the coefficient of the mixed equation in that note. For $U_{xy}=U$ one substitutes $+1$ as that coefficient throughout, equivalently changing the sign of the first coordinate. With translated base coordinates and $h$ the vertical trace, its transform

$$
                 H(s)=\int_0^\infty e^{-s v}h(v)\,dv
$$

continues along paths avoiding $0,\lambda$, and on approach to $\lambda$ has the form

$$
                     H(s)=\frac{C_1}{s-\lambda}
                         +O(1+|\log|s-\lambda||),\qquad C_1\ne0 .
\tag{9}
$$

This holds also with the horizontal base moved to the inner point at the same vertical base. The multiplier above is nonzero there. The estimate is uniform on each fixed slit neighborhood on a chosen lift. In fact in (5)–(6) of the comparable-pole calculation the kernels are bounded there after summing the factorial majorants and the inhomogeneous terms have at most simple poles before integration. Following a fixed outer arc and then a radius gives the logarithm with a uniform constant by the bounded-kernel integral inequality. This also gives boundary values on each side of a chosen short slit away from the endpoint. The strict vertical continuation in step 1 now forces

$$
                                  |\lambda|\le\rho .
\tag{10}
$$

All these assertions apply on either determination after the sign change, with the corresponding sign of $\lambda$.

## 4. A second Gaussian comparison at the inner relation

Use new coordinates $\xi=x/\rho,\ v=\rho y$ with a translation at a sufficiently large positive vertical value on the inner relation. More precisely subtract the values of both new coordinates at that point. The equation remains $U_{\xi v}=U$ and now the inner relation is asymptotic to $\xi=v$. Both traces start at zero. Put

$$
                   \alpha=\rho\lambda,\qquad \mu=\lambda/\rho.
$$

The horizontal trace is $A_1(e^{\alpha\xi}-1)+u_0(\xi)$ with $A_1\ne0$ and $|u_0|\le C e^{C\sqrt{|\xi|}}$ on bounded turns. We have $|\alpha|\le\rho^2<1$. The vertical transform $H_1$ in these coordinates has (9) at $\mu$ with a nonzero coefficient and continues off $0,\mu$. In particular $|\mu|\le1$.

Here are the vertical bounds required for this new normalization. For any $a'>\max(0,\Re\mu)$ the vertical trace $h_1(v)$ and its derivative are bounded by $C e^{a'|v|}$ in some small sector about the positive real axis. To verify this, both are initially of at most exponential growth on bounded turns, by the two-trace estimate in [the rational gap proof, Section 1](rational-maps-of-the-gap.md), or the two triangles in [the branched-center proof, Section 2](two-levels-at-a-branched-center.md). At large $|s|$ in $|\arg s|\le\pi/2+\epsilon$ one has $H_1(s)=O(|s|^{-2})$ by rotating the integration ray to $-\arg s$. The vertical base was chosen large and positive so these rays lie in the translated exterior charts, and $h_1(0)=0$. Use small successive rotations where the decaying sectors overlap. Invert first on a vertical line far to the right. Move its middle portion to a line at real part strictly between $\max(0,\Re\mu)$ and $a'$, bending the two remote ends out to rays in the stated sector with negative real part. This avoids both singularities. On a sufficiently small sector in $v$ the finite part costs less than $e^{a'|v|}$ and both tails decay. The derivative bound follows by Cauchy estimates with a small margin.

If $\mu\ne1$, take $a'<1$. With

$$
     R=2\sqrt{\xi v},\qquad q=\tfrac12\log(\xi/v),
$$

we have a convergent fractional series $q\to0$ along the inner zero. On approach to positive real $R$, the same Gaussian comparison as in step 2 now has amplitude

$$
    M(t)=tH_1(t)+\int_0^\infty e^{-z/t}u_0'(z)\,dz
                              +\frac{A_1\alpha t}{1-\alpha t}.
\tag{11}
$$

It is holomorphic near $t=1$ and not identically zero. The last term has a genuine pole at $1/\alpha$ of modulus greater than one. The first term continues there by (9) in the new coordinates, and the second continues by rotating its terminal ray. Thus the derivation of (12)–(14) in [the Gaussian comparison](all-algebraic-exterior-levels.md) applies here. In brief, the zero forces the Gaussian integral of $M(e^{q+i\theta})$ near $\theta=0$ to be exponentially small after dividing out $e^R$ and multiplying by $\sqrt R$. The two strict rates $|\alpha|<1$, $a'<1$ justify extending the trace integrals on that small interval. With $j$ the finite vanishing order at $t=1$, the lowest homogeneous part in $q,R^{-1/2}$ is proportional to the degree $j$ monic Hermite polynomial evaluated at $q\sqrt R$, times $R^{-j/2}$. The simple real roots give the alternatives

$$
 \begin{split}
 &q\text{ has only integer powers of }1/R,\quad\text{or}\\
 &q=b_* R^{-1/2}+O(R^{-1}),\qquad b_*\in\mathbb R\setminus\{0\}.
 \end{split}
\tag{12}
$$

If $\mu\ne\pm1$, this applies on both determinations. A half turn multiplies a nonzero coefficient in the second alternative by $\pm i$ and the translations change $q$ only by $O(1/R)$. Thus only the first alternative is possible. Inversion of $v=R e^{-q}/2$ gives, back in (8),

$$
                  x_1(y)=\rho^2 y+\delta_1(1/y)
$$

with a holomorphic correction. The comparable-pole transform at this relation would give a genuine pole term at $\rho^2\lambda$, whereas (9) is regular there since $0<\rho<1$ and $\lambda\ne0$. Use the same vertical translation for both and move the horizontal base as before. This contradiction proves (1) except for $\mu=\pm1$.

**Consequence for two waves before considering the borderline.** For a fixed choice of $s_0$, the number $\mu=-\eta s_0/(p\rho)$ is a fixed nonzero multiple of $d_1-i d_2$. Thus the exceptional possibilities lie on at most one unoriented incident axis. Two nonparallel directions already suffice.

## 5. The aligned borderline

It remains to treat $\mu=\pm1$. On the determination with $\mu=-1$ the strict bound used in (11) holds, so (12) applies. On the determination with $\mu=1$ we therefore have

$$
                q=i b_*R^{-1/2}+O(R^{-1}),\qquad b_*\in\mathbb R,
\tag{13}
$$

now allowing $b_*=0$. We use the nonzero pole term in (9), with the variables of Section 4.

Write $h_1(v)=C_2(e^v-1)+r(v)$ with $C_2\ne0$ the coefficient of the pole at 1. Thus $r(0)=0$ and its transform is $H_1(s)-C_2/(s(s-1))$. For $v$ on a small sector about the positive real axis,

$$
 |r'(v)|\le C e^{\Re v}\frac{\log(2+|v|)}{1+|v|}.
\tag{14}
$$

Indeed the transform is $O(1+|\log|s-1||)$ near 1 on a fixed slit and remains $O(|s|^{-2})$ at the remote ends. In the inversion just used, pass to a line a short distance to the left of 1, still right of zero, following both banks of a short horizontal slit ending at 1. A small end circle disappears by the logarithmic estimate. The line and the bent tails save a fixed exponential on a small sector. The slit integrals and their derivatives are bounded by a constant times

$$
 e^{\Re v}\int_0^{\epsilon_0} e^{-u\Re v}(1+|\log u|)\,du
                     \le C e^{\Re v}\frac{\log(2+|v|)}{1+|v|} .
$$

This proves (14), using local regularity for bounded $v$.

The two-trace formula for $U_{\xi v}=U$ uses $J(z)=\sum_{\ell\ge0} z^\ell/(\ell!)^2$. Decompose the field into the horizontal contribution, the vertical contribution with trace $r$, and the one with trace $C_2(e^v-1)$. Along (13), $\xi=R e^q/2$, $v=R e^{-q}/2$ and $\Re v=R/2+O(1)$. On the circle $t=e^{q+i\theta}$,

$$
 J(\xi v)=\frac1{2\pi i}\oint e^{tv+\xi/t}\frac{dt}{t},
                \qquad tv+\xi/t=R\cos\theta .
$$

Use this same circle in the two trace integrals. For the horizontal integral integrate over $z=u\xi$, $0\le u\le1$. Its derivative data have a rate strictly below one since $|\alpha|<1$. On $|\theta|\le\theta_0$ small the subtraction $u R\cos\theta/2$ dominates that cost. Outside this interval, after removing $e^R$, both endpoint exponents at $u=0,1$ are strictly negative multiples of $R$, hence so are all exponents between them. This gives $O(e^R/\sqrt R)$ as in the earlier Gaussian comparison.

For the vertical remainder the integral is $\int_0^v J(\xi(v-z))r'(z)\,dz$. On $z=uv$, (14) shows that the exponential part after removing $e^R$ is at most

$$
      \exp\big(-R(1-u/2)(1-\cos\theta)+O(1)\big).
$$

The other factors in the $u$ integral cost at most
$C R\int_0^1\log(2+Ru)/(1+Ru)\,du=O(\log^2(2+R))$.
The $\theta$ integral thus gives $O(e^R\log^2(2+R)/\sqrt R)=o(e^R)$.

Finally the contribution from $C_2(e^v-1)$ is

$$
           \frac{C_2}{2\pi i}\oint
               e^{t\xi+v/t}\frac{t}{1-t}\frac{dt}{t},
                       \qquad |t|=e^{-c_0/\sqrt R},\quad c_0>0 .
$$

This solves the equation, has zero horizontal trace and the stated vertical trace, directly by the exponential series. It is the integral (15) of [the earlier calculation](all-algebraic-exterior-levels.md) with the coordinates interchanged. For clarity, on $t=e^{(-c_0+i u)/\sqrt R}$ its exponent is $R\cosh(\log t+q)$. Subtracting $R$ gives the limit $(-c_0+i u+i b_*)^2/2$. The real part is bounded above by $C-c_3u^2$ for $|u|\le\pi\sqrt R$ with $c_3>0$, and $\sqrt R |1-t|$ is bounded below. Dominated convergence therefore gives, after division by $C_2 e^R$,

$$
 \frac1{2\pi}\int_{\mathbb R}
       \frac{e^{(-c_0+i u+i b_*)^2/2}}{c_0-i u}\,du
     =\frac1{\sqrt{2\pi}}\int_0^\infty e^{-s^2/2-i b_*s}\,ds .
$$

For the equality insert the integral of $e^{-s(c_0-i u)}$ and do the Gaussian integral. Its real part is $e^{-b_*^2/2}/2>0$. The other two contributions are $o(e^R)$, contradicting the inner zero. This completes the proof. $\square$

The [checks](check_two_poles_path.py) verify the constants of (3), both directions of the normalization, the swapped contour identity, the limiting integral and a logarithmic remainder model.

**What worked.** Following one physical path keeps both zeros on compatible determinations. The comparison at the outer relation makes an ordinary transform calculation possible. That calculation bounds the vertical rate sharply enough for a second comparison on the inner relation. The pole term also decides the equality case where a strict growth estimate alone would fail.

**What remains.** The hypothesis on the outward path is substantive. A continued map may return into $K$ or hit auxiliary obstacles. The theorem does not treat all rational gap maps, arbitrary gaps, or nonnested walls.
