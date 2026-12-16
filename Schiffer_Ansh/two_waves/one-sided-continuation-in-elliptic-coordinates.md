# Zero arcs from one plane wave in elliptic coordinates

The conclusion below uses no reflection condition at the segment. In particular, the field need not vanish there. This gives another proof of [the one-wave segment theorem](one-wave-near-any-segment.md) and allows other boundary conditions at the segment.

**Theorem.** Fix $a>0$, write $s=x+i\theta$ and $\Phi(s)=a\cosh s$. Suppose a complex-valued smooth function $V$ on the whole $s$-plane is $2\pi i$ periodic and satisfies
$$
 \Delta V+|\Phi'|^2 V=0,\qquad
       |V(s)|+|\nabla V(s)|\le C\exp(Ce^{|x|}).                    \tag{1}
$$
For $x$ sufficiently large assume
$$
      V(s)=\exp(i d\cdot\Phi(s))+U^s(\Phi(s)),                     \tag{2}
$$
where the complex plane is identified with the real plane, $d$ is a real unit direction and $U^s$ is an outgoing Helmholtz solution at wavenumber one outside a disk. Then every nontrivial real analytic arc on which $V=0$ has constant $x$.

For $x>0$ this says the arc lies on a confocal ellipse. In fact at most one value of $x$ can support such an arc. We prescribe no behavior like (2) at the negative end. The proof controls the sum of inverse squares over a possibly infinite set of complex roots.

## 1. Estimates for the two complex variables

Write $T_+(s,t)$ and $T_-(s,t)$ for the entire continuations of $V(s)$ and $\overline{V(s)}$ from $t=\bar s$. They exist by [formula (4) of the two-wave segment proof](two-nonparallel-waves-near-any-segment.md#1-two-independent-complex-coordinates) applied to (1). The only period needed here is $(s,t)\mapsto(s+2\pi i,t-2\pi i)$. Thus we may work in
$$
    (u,L)\in\mathbb C^*\times\mathbb C,\qquad
    u=e^s,\quad v=e^t=e^L/u,\quad L=s+t.
$$
Use the notation $z=\Phi(s)$, $w=\Phi(t)$, $d=d_1+i d_2$ in complex coordinates. Put
$$
   P_\pm=\exp\big(\pm i(\bar d z+d w)/2\big),\qquad Z_\pm=T_\pm-P_\pm .
$$
At a joint zero $T_+=T_-=0$ we have $Z_+Z_-=1$.

Here are the estimates we will use. Set $x=\log|u|$, $y=\log|v|$, $X=\Re L$. For $x$ large positive,
$$
 \log |Z_\pm|\le C(1+\sqrt{|u|}+N+\sqrt{|u|N}),
                  \qquad N=1+e^{|y|}+|L|.                         \tag{3}
$$
The proof of [estimate (7) of the two-wave segment proof](two-nonparallel-waves-near-any-segment.md#2-controlling-the-real-part-of-the-logarithm) applies. On a horizontal path from fixed large real part in the first variable the physical Green representation gives a bound $C\exp(C\sqrt{|u|})$ for the remainder with second parameter fixed at the conjugate starting point. The other path, with the first parameter fixed and the second traveling via the imaginary axis, has ordinary and developed lengths $O(N)$. In the integral formula (4) there the additional cost under (1) for the field and its derivative on that path is at most $C\exp(C N)$. Thus the trace on the second path has that same bound with a larger constant. The mixed equation $(Z_\pm)_{st}=-\Phi'(s)\Phi'(t)Z_\pm/4$ gives (3) by iteration, with factor at most $\sum_{j\ge0}(C|u|N)^j/(j!)^2$. Conjugate interchange gives the same estimate with $u,v$ interchanged and $d$ conjugated.

Comparing the two incident moduli with (3) at joint zeros yields
$$
   \frac{|\Im(\bar d u)|}{|u|}
        \le C\left(\frac{N}{|u|}+\sqrt{\frac{N}{|u|}}\right).
                                                                    \tag{4}
$$
Indeed $z=a(u+1/u)/2$ and $|w|\le a e^{|y|}$. Since
$$
                  \frac{e^{|y|}}{|u|}
                   =\max(e^X/|u|^2,e^{-X}),                       \tag{5}
$$
on compact subsets of $X>B$ for $B$ large, all sufficiently large $u$ at joint zeros are in sectors of half-angle $\pi/8$ about $\pm d$. The same holds for $v$ about $\pm\bar d$.

A useful stronger exclusion holds for $|\Im L|<1$. For each fixed $K>1$ there are no joint zeros with
$$
                      K^{-1}\le |u| e^{-X/2}\le K                 \tag{6}
$$
once $X$ is sufficiently large. Indeed use the outgoing and incoming Green formulas on a fixed large source circle. For any source point $b$, the continued argument of the Hankel kernel satisfies
$$
       \sqrt{(z-b)(w-\bar b)}=\frac a2 e^{L/2}+O_K(1).
$$
The logarithms are those in (10) of the two-wave segment proof since $x,y$ are both large and positive. There is no additional turn. The estimate holds for the difference from the leading term also after one source derivative. By the [large-argument Hankel bounds](https://dlmf.nist.gov/10.17#i) for the two signs,
$$
       |Z_\pm|\le C_K e^{-X/4}
                   \exp\big(\mp\Im((a/2)e^{L/2})\big).
$$
The opposite exponentials cancel in the product, contradicting $Z_+Z_-=1$. This is why (6) holds throughout a strip of fixed width, even when the individual remainders are large.

## 2. Reaching the strip

Take the normalization $\mathcal X$ of a closed irreducible joint zero curve in $(u,L)$ on which $L$ is nonconstant. We will show that it cannot enter $X>B$. First, if it enters this half-plane, its projection is dense there.

Indeed take any relatively compact connected domain in the half-plane meeting the image. By (4)–(5) a fixed sufficiently large $u_0$ perpendicular to $d$ and a neighborhood of $u_0$ are omitted over this domain. Define on it
$$
     m(L)=\sup_{\mathcal X\text{ over }L}
                         \log\left|\frac{u}{(u-u_0)^2}\right|,
$$
with value $-\infty$ at empty fibers. This function is bounded above. The expression being maximized tends to $-\infty$ at both ends $|u|\to0,\infty$, so the supremum is attained at every nonempty fiber and is upper semicontinuous by closedness and properness of normalization. It satisfies the submean inequality locally. At a maximizing point use a local coordinate $\zeta$ in which $L=L_0+\zeta^l$ and average over a small circle in $\zeta$. Its image traverses the circle in $L$ exactly $l$ times. Thus $m$ is subharmonic and finite somewhere, so cannot be $-\infty$ on an open subset. This proves density by choosing the domain to contain both a point of the image and any desired small disk in the half-plane.

Consequently a curve entering the half-plane meets every sufficiently far right strip
$$
                    \mathcal S=\{X>X_0,\ |\Im L|<1\}.
$$
By (6) the portion over this strip splits into two relatively open and closed parts $|u|>|v|$ and $|v|>|u|$. At least one is nonempty. Take the first, using conjugate interchange of the curve if needed. On this part $|u|e^{-X/2}\to\infty$ uniformly as $X\to\infty$ by (6), and by (4)–(5) the sector widths about $\pm d$ tend uniformly to zero.

## 3. A holomorphic sum even for infinitely many sheets

On the first part define
$$
             F(L)=\sum_{\mathcal X\text{ over }L,\ |u|>|v|}
                                    (d/u)^2 ,                     \tag{7}
$$
counting local multiplicities for the projection on the normalization. We prove this sum is holomorphic and
$$
                           |F(L)|\le C e^{-X/2}.                   \tag{8}
$$

Fix a sufficiently large constant $K_0$. For $A\ge K_0 e^{X/2}$ write $u=A\eta$. For $1/8<|\eta|<8$ there is a uniform upper bound
$$
            \log|T_+(A\eta,L)|\le C A ,
        \qquad \log|T_+(-i A d,L)|\ge c A                         \tag{9}
$$
where the second inequality is at the single indicated point. Here $T_+$ is written as a function of $(u,L)$. The bounds follow from (3). Indeed $N/A$ can be made uniformly small by (5) on taking $K_0$ and then $X_0$ large. At $\eta=-i d$ the logarithm of the incident modulus is $aA/4+O(N+1)$, so the remainder cannot cancel the incident term. These bounds continue to hold for $L'$ in a fixed small disk about $L$ with the same $A$, allowing $|\Im L'|<2$ and increasing the constants and thresholds as needed.

We give details of the two counting estimates following from (9). The negative part of $\log|T_+(A\eta,L')|$ has integral $O(A)$ on $1/4\le|\eta|\le4$ uniformly for these $L'$. To see this, $C A-\log|T_+|$ is nonnegative superharmonic with value $O(A)$ at the point in (9). The mean inequality bounds its integral on a fixed disk there. Cover the compact annulus by a finite chain of overlapping disks inside the larger annulus. At each step choose a point with value $O(A)$ in a fixed smaller overlap by the integral bound, and use the mean inequality from there on an enlarged disk containing the next small disk. The disks can be taken of one sufficiently small radius with consecutive centers at most half that radius apart, so the enlarged disks stay inside the larger annulus. This gives the asserted bound.

* At each $L'$ the number of roots on $1\le|\eta|\le2$, with multiplicity, is at most $C A$. Indeed the planar Laplacian of $\log|T_+|$ in $\eta$ counts roots with factor $2\pi$, by factoring at the zeros. Test against a smooth cutoff supported in the compact annulus above and use the integral bound. The projection multiplicities on our curve are bounded by these root multiplicities. This follows by counting on nearby regular fibers in disjoint small disks around the roots and using the argument principle to pass to the given fiber.
* Over a smaller disk in $L'$ the area on the normalized curve in this shell, measured in the scaled coordinates $(\eta,L')$, is at most $C A$. The area from projection to $L'$ is bounded by the first count integrated over the disk. For projection to $\eta$, use Jensen's formula in $L'$ centered at $L$. At each $\eta$ with $T_+(A\eta,L)\ne0$ the number of roots in the smaller disk is at most $C'(C A-\log|T_+(A\eta,L)|)$, choosing its radius half that of the larger disk. Integrate over $\eta$ and use the integral bound. Exceptional $\eta$ have area zero. Both projection area identities follow by change of variables on the regular local branches, since the Euclidean area on a holomorphic curve is the sum of its two projected area elements. Isolated singularities or branch points have zero area.

Now sum over dyadic shells $A\le |u|\le 2A$. By (6) we can take the first radius $K_0 e^{X/2}$ for every $L$ on increasing $X_0$. Each shell contributes at most $C/A$ in absolute sum, proving (8).

For holomorphy, multiply each summand by a smooth radial cutoff $\chi(u/A)$ equal to one up to radius one and zero beyond radius two. Here $A$ is a constant tending to infinity on any fixed small disk in $\mathcal S$. The cut-off sums are continuous by properness on compact subsets after the cutoff, and local branch counting. They converge uniformly on that disk by the shell bounds. To check the distributional Cauchy–Riemann equation, integrate the cut-off sum against $\bar\partial\varphi\wedge dL$ for a smooth test $\varphi$ supported in the disk. Pull the integral back to the normalization. Integration by parts there leaves, up to sign, only
$$
          \int \varphi (d/u)^2\,\bar\partial\chi(u/A)\wedge dL .
$$
There is no boundary at $|u|=|v|$ by (6). In coordinates $(\eta,L)$ the differentiated cutoff is uniformly bounded and supported on the shell. The integral is $O(A^{-2} A)$ by the area bound. It tends to zero, proving holomorphy of (7).

Choose the threshold for the strip to satisfy all the preceding estimates before selecting a nonempty part in Section 2. The summands in (7) have positive real part and their arguments tend uniformly to zero as $X\to\infty$. Thus $\Re F\ge0$ and it is positive somewhere. By the minimum principle it is positive throughout the strip. The principal $\log F$ is holomorphic there with imaginary part tending uniformly to zero. The interior gradient estimate for that imaginary part on disks of radius $1/2$ and the Cauchy–Riemann equations give
$$
                     |(\log F)'(X)|\longrightarrow0
                     \quad (X\to+\infty,\ X\text{ real}).
$$
It follows that $\log|F(X)|=o(X)$, impossible by (8). Hence no curve with nonconstant $L$ enters $X>B$.

## 4. Only an upper bound is needed

Suppose there is a real analytic zero arc. We briefly recall why it yields a closed irreducible analytic curve $Y$ in $(u,v)\in(\mathbb C^*)^2$. By [Section 3 of the two-wave segment proof](two-nonparallel-waves-near-any-segment.md#3-descending-the-common-zeros-to-two-punctured-planes),
$$
               T_\pm=G_\pm(u,v)+L M_\pm(z,w).                     \tag{10}
$$
This uses just the physical Green representation (2), the [logarithmic term in the Hankel kernel](https://dlmf.nist.gov/10.8#E2) and continuation. The functions $M_\pm$ are entire in $z,w$, the functions $G_\pm$ holomorphic on the punctured product. If either $M$ is nonzero the minor $G_+ M_- -G_- M_+$ is nontrivial by the real-ray argument (12) there, which needs only (2).

Complexify the arc with $v=\bar u$ on the arc and choose $L=\log(uv)$ real there. If both $M$ vanish along this germ, take the irreducible component through the germ of $G_+=G_-=M_+=M_-=0$. Otherwise take the component of the zero minor containing the germ. On its normalization the quotient $-G_\pm/M_\pm$ for a denominator nonzero on a subgerm has exponential $uv$ by continuation. It has no poles because $uv$ is holomorphic and nonvanishing. Thus both equations hold with that logarithm everywhere on the normalization. This gives $Y$ in either case. If $uv$ is nonconstant the lifted germs in $(u,L)$ belong to closed irreducible joint zero curves with nonconstant $L$. In the first case every logarithm works. By Sections 2–3,
$$
                         |uv|\le e^B\quad\text{on }Y.             \tag{11}
$$

To see the force of this one-sided bound, define on $\mathbb C^*$ the supremum of $|uv|$ over the fiber at $u$, taking zero for an empty fiber. The function is upper semicontinuous and the supremum is attained whenever positive. Indeed for $u$ in a compact annulus $|v|$ stays bounded above by (11), and escape to $v=0$ only gives zero. On the normalization the projection to $u$ is nonconstant by the original real arc. The same local submean argument as in Section 2 proves subharmonicity, with the inequality automatic at zero. The bounded subharmonic function extends over zero and is constant by Liouville's theorem. Its positive constant value is attained on $Y$. By the maximum modulus principle $uv$ is constant, a contradiction.

On the physical arc $uv=e^{2x}$, so $x$ is constant. If two distinct levels supported arcs they would be whole zero circles in $(x,\theta)$ by analyticity. Expanding in the periodic eigenbasis of $-\partial_\theta^2+(a^2/2)\cos(2\theta)$ as in [Section 4 of the two-wave segment proof](two-nonparallel-waves-near-any-segment.md#4-a-confocal-ellipse-cannot-be-a-zero-wall) gives only finitely many angular modes. In fact all eigenvalues larger than the maximum of $(a^2/2)\cosh(2x)$ between the two levels are excluded by integration by parts of the radial equation with both endpoint values zero. This contradicts (2), whose angular traces tend weakly to zero but have nonvanishing norm as $x\to+\infty$. This proves the theorem. $\square$

**What worked.** Opposite exponential factors in the two Green kernels give a strip of fixed width. Counting zeros and projected area makes the inverse-square sum holomorphic even if roots escape. The one-sided maximum argument avoids any conditions on the incident field at the negative end.

**What did not suffice.** An estimate only on the real axis would give no fixed disks for the gradient estimate. Finite fibers cannot be assumed before controlling escape. The whole-plane extension and the growth in (1) are hypotheses. The theorem alone does not supply them for an arbitrary obstacle. The [checks](check_one_sided_continuation.py) test the Green kernel product, sector geometry and an infinite-sheet model for the cutoff estimate.
