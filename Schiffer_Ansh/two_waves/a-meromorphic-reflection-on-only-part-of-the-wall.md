# A meromorphic reflection on only part of the wall

Let $D$ be a bounded nonempty closed sound-soft solid in the plane with $C^2$ boundary and connected exterior $E$. Identify the plane with $\mathbb C$. Suppose finitely many pairwise disjoint closed regular analytic arcs or whole analytic boundary components leave a **nonempty** remainder of $\partial D$ containing no open analytic arc. Assume a single function $S$, meromorphic on a neighborhood of $\overline E$ in the sphere, has no pole on $\partial D$ and satisfies
$$
       S(z)=\bar z\quad\text{on the listed arcs and components},
       \qquad S(z)=\sigma z+O(1)\quad(z\to\infty).                 \tag{1}
$$
The finite poles in the exterior may have any orders. In particular $S$ need not be injective. The equality in (1) is only imposed on the specified pieces.

**Theorem.** Fix $k>0$. Let $D'$ be any admissible sound-soft competitor with $C^2$ boundary and connected exterior. Suppose the complex far fields satisfy
$$
       u^\infty_D(\hat x,d_j,k)=u^\infty_{D'}(\hat x,d_j,k)
                         \qquad(\hat x\in S^1).
$$
Then $D'=D$ in either of the following cases.

* There is one prescribed incident direction and $|\sigma|<1$.
* There are two distinct prescribed directions, including possibly opposite ones, with no restriction on $\sigma$.

For example the arcs may lie on a single circle of center $c\notin\partial D$ and radius $a$. Use $S(z)=\bar c+a^2/(z-c)$. **One wave suffices even if the center is in the fluid.** The [earlier partial circle proof](partial-circular-walls.md) required the center to lie inside the solid for a single circle. That proof also treats some families of different circles, which (1) does not cover.

Another example consists of pieces of an ellipse with semiaxes $a>b>0$ centered at zero and horizontal major axis. It suffices that the focal segment lie in the interior of $D$. The branch at infinity in
$$
 S(z)=\frac{(a^2+b^2)z-2ab\sqrt{z^2-(a^2-b^2)}}{a^2-b^2},
 \qquad \sqrt{z^2-(a^2-b^2)}\sim z
$$
has $\sigma=(a-b)/(a+b)<1$. Substitution on $z=a\cos v+ib\sin v$ gives $\bar z$. One can change the rest of the wall, subject to the hypotheses, and include other components with no analytic arcs.

For the completely analytic case see the [full boundary theorem](one-wave-and-a-meromorphic-schwarz-function.md). We will use local comparisons from that proof, but the surface here has a boundary. In particular we cannot use the equalities of mean increments of different pole heights from a closed surface. We give the replacement below. When there are no joins use [the result without analytic arcs](../scratchpad2/green-heights-and-arbitrary-planar-walls.md). If $S$ is affine, all joins lie on one line by (1), and the [straight segment theorem](straight-segments-and-nonanalytic-walls.md) applies. In the rest of the proof $S$ is nonconstant and nonaffine.

## 1. Continuing across the indicated arcs

Join the front copy of $E$ to its conjugate back along the indicated open arcs and full components, matching physical points. Fill the two infinities provisionally, and add the unjoined edges. The resulting compact bordered surface $Y$ has the reflection $\tau$ interchanging the two halves. At a join use an analytic flattening and its conjugate. At an endpoint the one-sided flattening and its conjugate form a slit chart and a square root gives the boundary chart as in [Section 1 of the segment proof](straight-segments-and-nonanalytic-walls.md). Denote front infinity by $P$ and back infinity by $Q=\tau P$. Choose an interior point $b$ of a join as base point. Define
$$
 A(t)=
 \begin{cases}
 z-b&\text{on the front},\\
 \overline{S(z)}-b&\text{on the back over }z,
 \end{cases}
 \qquad B(t)=\overline{A(\tau t)}.
$$
These are meromorphic in the interior by (1) and gluing. They are bounded with bounded derivatives in the compactification charts near the remaining boundary. At ordinary unjoined points use the original plane coordinate from the appropriate side. At endpoints the coordinate derivatives are $O(|s|)$ in the square root chart $s$.

Write $r_j$ for the finite poles of $S$ in the front, of orders $m_j$, and $s_j=\tau r_j$. From the interior delete $P,Q,r_j,s_j$ and, in reflected pairs, any remaining critical points of $A,B$. This is a finite list by the continuation hypothesis. Denote the punctured interior by $Y_0$ and its universal disk by $M$. The additional deletions only avoid critical coordinate charts. We retain all continuations on the lifts, even at coincident plane points.

Use independent coordinates $X=A(t),Y'=B(u)$, with $t,u$ first on $M$ and also denoting their projections to $Y_0$. The zero identity supplied by a join is $u=t$. The physical section uses $u=\tau t$. For incident direction $d$ a unit complex number, remove the constant incident phase at the base. The measured total field and its physical conjugate have incident terms
$$
        e^{\pm(\alpha X+\beta Y')},\qquad
        \alpha=ik\bar d/2,\quad\beta=ikd/2,\quad
        \alpha\beta=-\lambda=-k^2/4.
$$
Use both signs of each measured field. For each row $U$, $U_{XY'}=-\lambda U$.

We specify the continuation inputs in detail since multiple traversals of even a single join can change the field. The argument of [Section 1 on the full double](two-prescribed-waves-on-the-double-of-the-exterior.md) gives all rows on $M\times M$. Along the diagonal one has
$$
 U(t,u)=\int_u^t J((A(t)-A(v))(B(u)-B(v)))\,\omega(v),
 \qquad J(x)=\sum_{l\ge0}\frac{(-\lambda x)^l}{(l!)^2},
 \quad\omega(v)=U_t(v,v)\,dv.                                    \tag{2}
$$
On the front the horizontal trace is available from the physical layer formula. On the back the vertical trace is available. Differentiating (2) with one endpoint fixed continues $\omega$ by an integral equation with leading coefficient one. When a front path goes between joins, compare simultaneous continuation with using the same first path and its reflected second path. Their difference at the final second coordinate is entire in $X$ with growth $C\exp(C\sqrt{1+|X|})$, by the rectangular characteristic formula and cancellation of the common first history. The comparison on a back path gives an entire change in $Y'$ instead. These arguments use only the two endpoint joins. Subdivision at crossings and the loop argument in that section therefore apply unchanged. On a compact prefix of length $\ell$, including turns placed at fixed cutoff circles, the overall cost for the changes is $C\exp(C\ell)$. Here and below constants are for the fixed obstacle and fields.

For uniformity as paths finish near the remaining boundary, one can take a finite set of compact generating loops and fixed accesses to the boundary charts, followed by a bounded final path in a chart. The loops account for at most $C(1+\ell)$ generators by a finite cover of the compact core with the end disks removed. Moving the unjoined sides a little inwards in their collars preserves this bound. In an endpoint chart the last path can be taken with at most one crossing, using a fixed point on the open join for that crossing. For the native trace the physical single layer on the entire $C^2$ boundary has uniformly bounded logarithmic integral and continuous first derivatives from the fluid side on fixed determinations, as in [Section 2 of the partial circle proof](partial-circular-walls.md). Near an open join the contour can be moved slightly into the material there. The bounded variations of $A,B$ on the final paths and (2) give the same compact estimates for the continuations. In particular no fixed interior contour displacement near an endpoint is needed.

For use at the punctures, call a trace small at size $R$ if it is bounded by $\exp(C(1+\ell+\sqrt R))$ on a bounded final angular window. Here are the precise local data from [Section 1 of the full boundary theorem](one-wave-and-a-meromorphic-schwarz-function.md).

1. At $t=P$ the horizontal trace minus $e^{\pm\alpha X}$ is small at $|X|$. At $u=Q$ use the vertical trace minus $e^{\pm\beta Y'}$. For a simultaneous diagonal continuation to $P$, $B$ is finite nonconstant there if $\sigma=0$. Otherwise
$$
                 A=cB+\Delta(B),\qquad c=1/\sigma,                \tag{3}
$$
where $\Delta$ is holomorphic at infinity and nonconstant because $S$ is nonaffine. The vertical trace at $P$ is the one obtained by (2) from the horizontal trace up to small changes. For (3) use the [two simple poles estimate](equal-pole-small-traces.md). These statements include the reflected version at $Q$.
2. At $r_j$ the pole is in $B$, with $A$ finite regular. At $s_j$ the pole is in $A$, with $B$ finite regular. Both traces cost at most a small bound with $R$ the size of the pole. In particular at $u=s_j$ the vertical trace is a regular germ plus $M_0(0,y)$, where $y=B(u)-B(s_j)$ and
$$
        (M_0)_{Xy}=-\lambda M_0,\qquad M_0(A(u),y)=0 ,
$$
with $M_0$ entire in $X$ for each lifted $y$. This follows by comparing with the native back path. Changes entire in the vertical variable give regular terms, and the horizontal changes continued by (2) supply $M_0$. The ordered primitive estimate of [the multiple pole proof](rational-exteriors-with-multiple-poles.md) uses bounded variation on the finite side and $O(1+R)$ on the other, regardless of the order. At the additional critical points both coordinates are regular as functions of the surface parameter and (2) has no singularity.
3. For comparing very different sizes we only need a crude bound $\exp(C(1+\ell+R^2))$ on both traces, where $R$ is one plus the larger pole size. For clarity, take the given native trace on a final ray and solve for the other trace from the diagonal zero in the rectangular formula. The variations of both coordinates are $O(R)$. In the variation parameter $v$ of the unknown trace's coordinate the integral kernel is bounded by $CR\exp(C\sqrt{R(v-v')})$ for $v'\le v$, using the series for $J'$ and the bound on the other coordinate. In the supremum norm weighted by $\exp(-K R v)$ its integral has norm at most $C\int_0^\infty\exp(C\sqrt{x}-Kx)\,dx<1/2$ for fixed large $K$. The known trace and histories cost $\exp(C(1+\ell+R))$ on the right. Removing the weight gives the claimed estimate, also for compact changes by using their given entire trace.

For later use, a slice with one variable fixed, even at an ordinary unjoined edge on a fixed access, cannot vanish identically in the other variable. Continue the other variable to its ordinary incident infinity on a growing ray. After subtraction of the plane the compact histories and small trace have only $\exp(O(\sqrt R))$ growth by the rectangular formula. The same test works for the cosine quadrature, since the reciprocal plane decays.

## 2. What the unjoined boundary gives

Suppose an analytic arc of simultaneous zeros is reached on a physical section in an open half, away from the deleted points, with $u=\tau t$. We will derive a contradiction. Use the universal disk $\mathbb D$ of the normalization of the irreducible common curve in $M\times M$ through a regular piece of this arc. Both projections into $M$ are nonconstant, so the universal cover is indeed a disk. The original surface projections are denoted by $t,u$ as above.

The following boundary facts will be used.

* Put the hyperbolic metric on the surface obtained by enlarging the unjoined boundary slightly, retaining all punctures. Its universal disk contains $M$, since the enlargement is by collars and preserves the fundamental group. The distances $l_1,l_2$ in this larger disk from fixed base lifts are bounded on $\mathbb D$ by a positive harmonic function $L$ with square integrable boundary density, which we take at least one. Paths to the two lifts can be chosen with compact prefix lengths at most $\exp(C L)$ followed, if necessary, by one radial segment in a puncture chart.
* Almost everywhere on the unit circle, **both** projections have radial limits on the ordinary unjoined edges of $Y$.

For the first assertion apply [the distance lemma for a bordered surface](disk-arrays-with-nowhere-analytic-components.md), Section 1, with the sum $g$ of the Dirichlet Green functions of the **filled** bordered surface, one pole at each deleted point. The proof works for any finite list. In detail, $g$ is $\log(1/|z_a|)+O(1)$ near each pole in a centered parameter $z_a$. For the enlarged metric the density is comparable there to $1/(|z_a|\log(1/|z_a|))$. Add to $\sqrt{1+g}$ a positive solution of the smooth Dirichlet Poisson problem with right hand side $-1$ on the filled enlargement. The resulting $\phi\ge1$ satisfies $\Delta_{\rm hyp}\phi\le-c_0\phi$ and $|\nabla_{\rm hyp}\phi|\le C\phi$ on $Y_0$. In the enlarged covering disk with coordinate $v$ centered at the base, $D_0=-\log(1-|v|^2)$ has hyperbolic Laplacian one and gradient of norm at most one. Thus $e^{\eta D_0}\phi$ is superharmonic for small $\eta>0$. Pullback gives bounded exponential means of $D_0$, and $1+D_0$ is subharmonic and comparable to one plus distance. This proves the asserted majorant by weak compactness in $L^2$. The path estimate follows by retracting the added collars and projecting end excursions to fixed cutoff circles. Along a path of length $O(1+l_i)$ the logarithm of the logarithm of inverse puncture distance increases by at most $O(1+l_i)$. Projection costs at most $\exp(C(1+l_i))$ per unit length, including turns.

In particular the radial limits in the enlarged disks are interior almost everywhere by Fatou's theorem and the exponential means. The countably many endpoint lifts have preimages of measure zero by boundary uniqueness. If both limits were in $M$, local properness of normalization, finite fibers and connectedness of the tail cluster set would give convergence in the normalization. A covering chart would then give convergence inside $\mathbb D$ along a radius ending on the unit circle.

We spell out the exclusion of one ordinary unjoined limit with the other free. This is the point where assuming only (1) requires some care. At an ordinary unjoined point the coordinate $q$ on the original fluid side and the opposite coordinate $m(q)$, given by $S$ or its conjugated formula after translation, are holomorphic local variables through the edge except at finitely many critical points. Omit the lifts of those points as for endpoints. Use an access crossing joins finitely often and then ending in this edge patch. The trace in the last half is related to the native one by the chain of equations (14)–(17) of [Section 4 of the disk array proof](disk-arrays-with-nowhere-analytic-components.md). Here is the verification for this chain.

At the first crossing continue the zero identity using the opposite path that went to the crossing on the physical section and then follows the same surface path. On this latter part the two plane coordinates are $A,B$. The opposite trace now needs one fewer crossing. Repeat up to a native trace, with its possible entire layer period. On the final small patch the successive maps $x_j(q)$ of that proof simply alternate between $q$ and $m(q)$, in coordinates with translated bases. There is no assumption that $S$ has a global inverse. Each adjacent pair obeys its zero identity as a germ. Cutting the two history integrals at a fixed interior point gives precisely (15) there, with its holomorphic fixed-history term and the same integrals using $x_j,x_{j+1}$. The maps extend across this patch with nonzero derivative. The opposite free lift has an ordinary plane coordinate by the critical point deletions.

In particular the isolating circle and power sum argument of that proof applies by the slice test and edge regularity of Section 1. It supplies, over a shorter edge interval, a common graph $T$ with nonzero opposite derivative vector. The physical normal derivative vector has nonconstant real projective ratio on every interval by Cauchy uniqueness. The differentiated identities (16)–(17) there use only the displayed chain, the mixed equation, and holomorphic $x_j$ with nonzero derivatives. In the dependent case the ratio extends by reflection, and if the last scalar bracket in (17) vanishes it already expresses the conjugate boundary coordinate holomorphically from the other side. Otherwise the analytic differential system of that proof continues the boundary coordinate. Thus each alternative gives an analytic subarc of the unjoined edge, impossible. This proves the second boundary fact.

For a deleted point $a$ let $g_a$ be its positive Dirichlet Green function on $Y$ with logarithmic coefficient one. Then $g_a(t),g_a(u)$ are positive harmonic on $\mathbb D$ with radial limit zero almost everywhere. We will need the **individual** lifts of each pole. On $M$ take the positive harmonic height $H_b$ for a lift $b$ of the puncture $a$, normalized as the real part of the half-plane coordinate $Z$ in a right half-plane with deck translation $2\pi i$. Thus $e^{-Z}$ is a centered parameter near the puncture. In a deep lifted end $H_b=\log(1/|z_a|)+O(1)$. The lifted ends $\{H_b>T_0\}$ are disjoint for a sufficiently large common $T_0$. See [the puncture coordinates](paired-cusps-of-a-common-zero-curve.md), Section 1. On our parameter disk we have
$$
              g_a(t)=\sum_{b\ {\rm over}\ a} H_b(t),\qquad
              g_a(u)=\sum_{b\ {\rm over}\ a} H_b(u),               \tag{4}
$$
where $H_b$ is evaluated on the chosen lift of the projection.

Indeed on $M$, $g_a$ dominates any finite sum of $(H_b-T_0)_+$ for $b$ over $a$, increasing $T_0$ by a constant if necessary. Their least harmonic majorants on $M$ are the $H_b$ themselves. To see this simultaneously for any finite sum, take Poisson extensions from expanding circles in $M$. Each discarded $\min(H_b,T_0)$ is bounded and tends to zero almost everywhere because $H_b$ is a multiple of a disk Poisson kernel. Thus $g_a$ dominates the full sum. The nonnegative harmonic difference is bounded, since in each deep lift a single term accounts for $g_a$ up to a uniform constant. Pulled back to $\mathbb D$ it has zero radial limits almost everywhere and hence vanishes. This proves (4). All individual height measures on $\mathbb D$ are therefore nonzero and singular. Within either projection they are mutually singular for distinct lifts, since two different heights cannot both tend to infinity, and a positive singular Poisson integral tends to infinity radially almost everywhere for its own measure.

## 3. Comparing a single lift of front infinity

Fix any lift of $P$ on the first side and write $H$ for its height pulled back to $\mathbb D$. With $a$ ranging over all deleted points put
$$
                V=\sum_a m(a)g_a(u),\qquad
 m(r_j)=m(s_j)=m_j,\quad m(a)=1\ \text{otherwise}.
$$
We first prove
$$
                            H\le C(L+V).                           \tag{5}
$$
In fact near this deep lift $R=|X|\asymp e^H$. The sizes of both coordinates over the second projection and the variations on its terminal ray are $O(1+e^V)$. If $H>C_1(L+V)$ with $C_1$ large, then
$$
                         |\Re(\alpha X)|<|\alpha| R/2 .           \tag{6}
$$
Otherwise choose a growing sign. Subtract its full incident wave from the rectangular formula for $U$. By Section 1 the log of one plus the modulus of the remainder is at most
$$
     C\left(1+\exp(C L)+\sqrt R+e^{2V}+\sqrt{R(1+e^V)}\right).
$$
Here the product under the last square root is from $J$ and its derivatives, and the prefix bound includes total variations on the compact histories. This is smaller than $|\alpha|R/2-O(1+e^V)$ for large $C_1$, a contradiction.

On each component of $H>C_1(L+V)$, (6) confines a determination of $\log X$ to $|\Im\log X-\theta|<\pi$ for some fixed $\theta$. Subtract
$$
          \epsilon\big(\Re((\log X-i\theta)^2)+\pi^2\big)
$$
from $H-C_1(L+V)$, take the positive part on the component and extend by zero. This bounded subharmonic function has radial limit zero almost everywhere, since it is at most $H$. It vanishes. Letting $\epsilon$ decrease to zero proves (5).

The measure of $H$ is singular, and $L$ has absolutely continuous measure. By (4)–(5) the former must be absolutely continuous relative to the sum of the individual second measures. Hence it has a common part with at least one **fixed** second lift. We record the local comparisons used to identify that lift. This also specifies which parts of the full boundary results are needed here.

For two specified lifts with common singular mass one has the [comparison on all scales](affine-comparison-on-every-scale.md), (1)–(3), at a positive finite differentiation ratio of the two measures. In particular the two complex heights can be centered at $R_0+o(R_0)$ and $qR_0+o(R_0)$ for $R_0\to\infty$ and real $q>0$, retaining the imaginary constants of the lifts. On each fixed comparison disk the increments agree up to the factor $q$ and $o(1)$, with missed projections of length $o(1)$. In its proof the boundary comparison on a restricted component uses only that bounded complex heights of those two fixed lifts keep both projections in compact subsets of the covering disks. Properness on the normalization and lifting a final chart give the same radial-limit argument here. At these lifts compact prefixes cost $O(1+|\Im Z_1|+|\Im Z_2|)$ in length, where $Z_i$ are their half-plane coordinates. All extra turns can be placed on cutoff circles. Thus in the comparison windows the length is $o(R_0)$. The local parameters are analytic functions of $e^{-Z_i}$ with nonzero first derivatives at zero.

* A deleted regular point cannot be the second end. At the comparison points rotate the first logarithm by a bounded amount to make a signed incident term grow. The second traces cost only $\exp(O(1+R_0))$ there, contradicting the plane estimate of (6) with these fixed accesses.
* At $u=Q$ both ordinary traces are incident plus small. [Section 4 of the comparison proof](affine-comparison-on-every-scale.md) gives points with $XY'>0$ real and comparable moduli, after excluding unequal rates. The [oscillatory estimate (4)](separating-the-two-exterior-measures.md) then contradicts the reciprocal incident moduli.
* At $u=s_j$ apply [the finite coordinate proposition](repeated-poles-at-finite-coordinates.md) with $y$ and $M_0$ of Section 1. At $u=r_j$ the second coordinate grows with a small trace and no incident term. Use [Section 2 of the full boundary proof](one-wave-and-a-meromorphic-schwarz-function.md) with the physical logarithm of the second coordinate equal to $m_j Z_2$ plus a constant and exponentially small error. These tests use only one measured wave, its conjugate, the two indicated pole charts and the trace estimates. In particular the proper projections in the saddle comparisons are in products of the two fixed lifted end charts.
* At $u=P$ with $\sigma=0$, [the original reflected end comparison](one-wave-original-reflected-end.md) forces $t=u$. Its hypotheses hold since $B$ is finite and nonconstant there, and a bounded phase adjustment in the comparison disk gives a growing sign for the larger of $A(t),A(u)$. The identity continues back to the initial arc, where $t$ and $u$ are in opposite open halves.

This already proves the impossibility of the proposed arc when $\sigma=0$. For $\sigma\ne0$ the only remaining partner is above $P$.

## 4. A simple pole at infinity

We give a comparison on the bordered surface that avoids a global algebraic relation between the projections. First we claim
$$
                              g_P(t)\le g_P(u).                     \tag{7}
$$
For every fixed pair of lifts at $P$ sharing mass the density ratio of their height measures is one on the common part. Indeed (3) makes both physical poles simple. The unequal-size comparisons of [Section 2 of the simple pole calculation](simple-pole-at-zero.md) and, for the exceptional opposite directions, [Section 3 of the contact proof](two-waves-for-all-rational-exteriors-with-simple-center.md) force comparable sizes. A ratio of heights different from one would give exponential separation of the moduli throughout the fixed comparison disk, where a bounded rotation can make a signed exponent in the larger coordinate grow. More explicitly, for $|\sigma|<1$ we have $|c|>1$ and apply the one-wave comparison at the start of [Section 3 of the full boundary proof](one-wave-and-a-meromorphic-schwarz-function.md). For the two-wave assertion we can use the local exclusions at the end of [Section 2 on the full double](two-prescribed-waves-on-the-double-of-the-exterior.md). They already remove this pair unless $d_1=-d_2$ and $c=d_1^2$, where the cited contact proof gives comparability. These local tests precede the algebraic step on the compact double. Their inputs are the nonconstant correction in (3), the two incident signs for each available field, the small changes and the fixed lift comparison. They require no other pole on the surface.

By (5) and the exclusions, every first measure over $P$ is absolutely continuous relative to the sum of the second ones over $P$. The density calculation makes it the restriction of that sum to its support in the measure theoretic sense. The first measures are mutually singular, as are the second ones. Summing and using (4) proves (7).

In fact equality holds in (7). Suppose otherwise. Choose on $\mathbb D$ a holomorphic function $F$ with
$$
                        \Re F=g_P(u)-g_P(t)>0 .
$$
The strict inequality follows from the minimum principle. Fix one pair of lifts sharing mass. Use the same local parameter $z_P$ at $P$ for the two projections. Near this pair,
$$
 F=\log z_P(t)-\log z_P(u)+f(z_P(u))-f(z_P(t))+i\gamma,             \tag{8}
$$
where $g_P=-\log|z_P|+\Re f(z_P)$ near $P$ and $\gamma$ is a fixed real constant. This holds with fixed lifted logarithms, even if the preimage of the two neighborhoods is disconnected. Indeed choose a holomorphic primitive with real part $g_P$ on the covering disk $M$ once and for all. On each fixed deep lift it has the displayed expression up to a single imaginary constant. Subtract the two primitives after composition.

The function
$$
                    W=\log(1-e^{-F+i\gamma})
$$
is holomorphic with imaginary part in $(-\pi/2,\pi/2)$ since the logarithm argument has positive real part. Its real part therefore has bounded square means. For instance the means of the squares of the real and imaginary parts of $W-W(0)$ agree on each concentric circle. There is a positive harmonic function $B_0$ with square integrable boundary density majorizing $|\Re W|$, by taking the Poisson integral of the absolute boundary values of $\Re W$.

We recall exactly the local precision needed in the comparison windows. For our fixed pair at $P$ there are points with
$$
 \begin{split}
 H&\to\infty,\qquad B_0=o(H),\\
 |z_P(t)|,\ |z_P(u)|&\asymp e^{-H},\qquad
 |z_P(t)-z_P(u)|\le C e^{-(1+\epsilon)H}                         \tag{9}
 \end{split}
$$
for some fixed $\epsilon>0$. We justify both the extra bound and the use of the local estimates.

Take the first lift measure as reference in [Section 2 of the contact proof](two-waves-for-all-rational-exteriors-with-simple-center.md). Its selection (5)–(8) works on the original parameter disk, taking the two measures to be those of the chosen lifts. At a differentiation point on their common part the second density is one. The measure of $B_0$ has density zero relative to the first since it is absolutely continuous with respect to arclength. Thus one uses $d=0$ and no potential term in (5) there. After recentering, the mass of $B_0$ and the norm of the difference of the two measures are arbitrarily small relative to the first mass. Estimate (7) there deletes the large values of $B_0$ at the centers, and adding $B_0/(\delta R_0)$ to the barrier for the comparison disk deletes the set $B_0\ge\delta R_0$ at the selected points. The increase at the center tends to zero by taking the center bound $\delta^2 R_0$ and then $\delta\downarrow0$. This gives the same missed-projection estimates on any needed fixed disk with $B_0=o(R_0)$. Here $H=R_0+O(1)$ on the selected disk, with unwrapped imaginary parts $o(R_0)$.

For $|c|>1$ use the local estimate (4) of [Section 3 of the full boundary proof](one-wave-and-a-meromorphic-schwarz-function.md). In its notation $R^2=cY'/X$ and $\min_\pm|R\mp1|=O(K^{-1/20})$ for $K=|\sqrt{-\lambda XY'}|\asymp e^H$ at the selected phase. For the remaining two-wave case $c=d_1^2$, $d_2=-d_1$, use (9) of [Section 3 of the contact proof](two-waves-for-all-rational-exteriors-with-simple-center.md) with $\rho=1/4$. It gives $|\log(s/\alpha)|\le K^{-3/4}$ up to a constant for a choice of sign, where $s^2=-\lambda Y'/X$ and $\alpha^2=-\lambda/c$. In both uses the fixed phase is selected by the missed-projection estimate with the extra bound on $B_0$. The subsequent circle and proper projection arguments concern the full zero curve and only conclude an estimate at that selected point. They do not need $B_0$ bounded along the auxiliary paths. In particular
$$
           cY'/X=1+O(e^{-H/20}).
$$
The leading coefficients of $A,B$ at $P$ have ratio $c$. The simple pole expansions therefore give (9) with $\epsilon=1/20$.

Exponentiating (8) now gives $|1-e^{-F+i\gamma}|=O(e^{-\epsilon H})$ at (9), independent of all integer turns. This contradicts $|\Re W|\le B_0=o(H)$. Thus (7) is equality.

On the initial physical arc $g_P(u)=g_Q(t)$ by reflection. But on the front $g_P-g_Q$ is positive. It vanishes on all the joins and unjoined edges and has just one positive logarithmic pole at front infinity. Apply the minimum principle after excising a small disk there. On the back the difference is negative by reflection. This contradicts equality on either open half and finishes the exclusion of such arcs.

## 5. From the arc exclusion to the obstacles

If $D'$ has any material outside $D$, follow a path to infinity in $E$ starting in its interior and take a last exit. Rellich uniqueness makes the total fields coincide on the unbounded common exterior. On a small patch of $\partial D'$ in $E$ bordering it the total fields of $D$ vanish. There is a regular analytic subarc by the isolated critical zeros of a nontrivial real Helmholtz solution. Avoid the finite deletions. This is the forbidden arc on the front.

Suppose $D'\subsetneq D$. Connectedness of the exterior of $D'$ gives an open piece of $\partial D$ disjoint from $D'$, by a path from the missing interior to infinity. It cannot contain an open interval of the unjoined remainder. The analytic field of $D'$ would give an analytic zero subarc there. Thus choose a missing open join and take the base $b$ there. Starting just through that join, follow a path in the open back toward $Q$ with $u=\tau t$, avoiding the finite deletions. The physical plane point is $b+A(t)$. Until it reaches $D'$, the continued physical field agrees with the competitor by analytic continuation in the local plane charts. A first contact at any regular point gives the forbidden arc on the back, by local equality on the free side and the Dirichlet condition. Consequently the entire punctured open back maps into the free exterior of $D'$, since every point there can be reached by such a path.

There is a direct contradiction even if the back misses $D'$ altogether. Continue **both** parameters along the same back path, so the identity $U(t,t)=0$ holds by (2). On this path the horizontal trace at the base is the physical horizontal trace of $D'$ along $A(t)$, since its path is free. The vertical trace at the base is the physical vertical trace of $D$ along $B(t)$, since this is the conjugate exterior coordinate on the back. These assertions concern independent characteristic traces, and use the equality of germs at the chosen missing piece. For the latter trace start with a locally displaced contour on the analytic piece.

If $\sigma=0$, $X=A(t)$ tends to a finite point, which after adding $b$ is in the open exterior of $D'$. Indeed a full punctured neighborhood of that point is covered by $b+A(t)$, by the local power expansion at $Q$. No boundary point of a $C^2$ solid has such a neighborhood free of material. The horizontal trace is therefore regular on the final access. Take a ray of $Y'=B(t)$ on which one signed incident term grows exponentially. Subtract the full plane in the rectangular formula. The vertical remainder is small and the horizontal path bounded with finite length on this access. The remainder costs at most $C\exp(C\sqrt{|Y'|})$. This contradicts the zero identity.

If $\sigma\ne0$, $A,B$ both have simple poles at $Q$. Choose the final approach so that $XY'=A(t)B(t)$ is positive real tending to infinity. This is possible using the reciprocal square root of the product as a local coordinate. The moduli are comparable and the lifted angles bounded on this fixed approach. The two direct traces just identified are their incident terms plus small traces, on fixed accesses with bounded angular adjustments. Apply [the oscillatory estimate (4)](separating-the-two-exterior-measures.md) to each sign after subtraction of the plane. The remainders are $O((XY')^{-1/4})$. The two incident moduli are reciprocal, a final contradiction.

**What worked.** The unjoined edges supply positive Green functions with zero radial values. Their decomposition (4) gives an exact comparison of the two projections. The logarithm in Section 4 converts near equality at a fixed pair of lifts into a contradiction to strict ordering. The last step uses traces from two different obstacles, each on its own free path.

**Scope and checks.** The proof uses the local pole comparisons linked above. It does not give a continuation formula for unrelated analytic arcs, allow a pole on a remaining boundary edge, or decide arbitrary obstacles. The [checks](check_partial_reflection.py) verify the examples, the local ratios in (9), the lifted phase cancellation and the two choices of final approach. They do not certify the analytic estimates.
