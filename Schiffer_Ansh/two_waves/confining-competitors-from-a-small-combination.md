# Confining all competitors from a small combination of two measured patterns

Take planar sound-soft obstacles with $C^2$ boundaries and connected exteriors. We impose **no component bound** on either solid. Use closed material, fix the wavenumber and work in coordinates $kx$ so that the wavenumber is one. Let $K$ be a known compact convex set containing the true obstacle $D$. The competitor may be anywhere.

For any two prescribed distinct incident directions $d_1,d_2$ let $F_1,F_2$ denote the full complex far fields. Write
$$
  \tau=|d_2-d_1|/2,\quad e=(d_2-d_1)/(2\tau),\quad c=(d_1+d_2)/2,
  \qquad
  G_0=(F_1+F_2)/2,\qquad G_1=(F_2-F_1)/(2i\tau).
$$
Let $K_s=\{x:\operatorname{dist}(x,K)<s\}$.

**Theorem 1.** For every $s>0$ there exists $\epsilon(K,s)>0$ such that
$$
       \min_{|A|^2+|B|^2=1}\|A G_0+B G_1\|_{L^2(S^1)}
                                   <\epsilon(K,s)                 \tag{1}
$$
forces **every obstacle matching both patterns to be contained in $K_s$**. The threshold is uniform in the pair, including arbitrarily close directions and exact opposites. The coefficients in (1) are complex. The minimum is the square root of the smaller eigenvalue of the measured Gram matrix.

**Corollary.** For each of the following enclosures there exists $\epsilon(K)>0$ for which (1) implies uniqueness against every admissible competitor.

* $K$ lies in a disk of radius $j_{3,1}=6.38016189\ldots$, the first positive zero of $J_3$.
* The seventh Dirichlet eigenvalue of $\operatorname{int}K$ is strictly greater than one.
* $|K|\le 4\pi j_{0,1}^2$, where $j_{0,1}$ is the first positive zero of $J_0$.

In particular a sufficiently small first pattern alone, **as a test on the data**, guarantees uniqueness from the two prescribed patterns under any of these hypotheses. Indeed $F_1=G_0-i\tau G_1$. The second pattern is still part of the equality being tested. The enclosure is one-sided. In the original coordinates the disk condition is $kR\le j_{3,1}$ and the eigenvalue and area tests compare with $k^2$ and $4\pi j_{0,1}^2/k^2$, respectively.

The corollary follows from Theorem 1 by choosing $s$ small. For the disk endpoint use the [uniform surplus at the seventh disk eigenvalue](a-uniform-gap-at-the-seventh-disk-eigenvalue.md), Theorem 1. For the second condition, the seventh eigenvalue stays above one since $K_s$ fits in a dilation of $K$ by a factor tending to one about any fixed interior point. Indeed if $K$ contains a disk of radius $l$ centered there, take factor $1+s/l$ by convexity. For distinct matching obstacles a nonempty region of disagreement would have at least seven Dirichlet eigenvalues through one, by the deduction following Theorem 2 of the same proof. Such a region is contained in $K_s$ since the latter is convex and contains both obstacles. For the last condition use the strict area surplus in the [four nodal domains proof](four-nodal-domains.md), equation (1), and $|K_s|\to|K|$.

We first give a quantitative geometric test in **every dimension $n\ge2$**. Then we prove the planar far-field assertion. The threshold in (1) is qualitative.

## 1. A test on the field outside the enclosure

For a nontrivial complex combination the incident wave and scattered wave are denoted by $P,w$, where
$$
 P(x)=e^{ic\cdot x} h(e\cdot x),\qquad
 h(t)=A\cos(\tau t)+B\frac{\sin(\tau t)}{\tau},\qquad
 m(t)=\sqrt{|h(t)|^2+|h'(t)|^2}.
$$
Here $m>0$ by the scalar equation $h''=-\tau^2 h$. The far field of $w$ is $A G_0+B G_1$. Take $0<s\le1$. In any dimension the following condition suffices to put every matching competitor inside $K_s$:
$$
 \sup_{\operatorname{dist}(x,K)\ge s/2}
     \frac{(|w(x)|^2+|\partial_e w(x)|^2)^{1/2}}{m(e\cdot x)}
                           <s/100 .                               \tag{2}
$$
These exterior values are uniquely determined by the far field since the exterior of $K$ is connected. This use of continuation assumes exact data. The proof of (2) as a sufficient test also works if the supremum is restricted to a ball already known to contain the competitors. In that version the supremum only tests the field at possible material points.

Suppose $x_0$ belongs to a competitor $H$ and has distance at least $s$ from $K$. Let $N$ be the unit direction from a nearest point of $K$ toward $x_0$. Convexity gives
$$
                     N\cdot(x_0-y)\ge s\qquad(y\in K).
$$
Take $v$ along the projection of $N$ to $e^\perp$, normalized to unit length, or any unit $v\perp e$ if the projection is zero. Put $t_0=e\cdot x_0$. Throughout the region
$$
        v\cdot x\ge v\cdot x_0,\qquad |e\cdot x-t_0|\le s/2,       \tag{3}
$$
the distance to $K$ is at least $s/2$. Indeed $N$ is a linear combination of $v,e$ with nonnegative $v$ coefficient. The same clearance holds on the ray in direction $v$ from each such point.

On each of the intervals $[t_0+s/4,t_0+s/2]$ and $[t_0-s/2,t_0-s/4]$ one endpoint $t$ satisfies
$$
                         |h(t)|\ge (s/100)m(t).                   \tag{4}
$$
To see this write the endpoints in increasing order $u,u+l$, $l=s/4$. The first-order system for $(h,h')$ has matrix of operator norm at most one, so $m(u+l)\le e^l m(u)\le2m(u)$. If (4) fails at both endpoints, $|h'(u)|\ge m(u)/2$. But
$$
      |h'(u)|\,\frac{\sin(\tau l)}{\tau}
        \le |h(u+l)|+|h(u)| < (3s/100)m(u)
$$
is impossible since $\sin(\tau l)/\tau\ge l/2$.

Pick such levels $t_-<t_0<t_+$. Neither endpoint section of (3) at these two levels can meet $H$. If it did, maximize $v\cdot x$ among its material points. Its outward ray parallel to $v$ avoids both obstacles. The total $P+w$ for $D$ vanishes there by equality in the unbounded common exterior and the zero trace of the competitor. This contradicts (2) and (4).

Now maximize $v\cdot x$ on the compact part of $H$ in $t_-\le e\cdot x\le t_+$. It contains $x_0$, so at the maximum we are in (3), strictly between the two levels. The point is exposed by the same ray and is an unconstrained local support point of $H$. Thus $e$ is tangent to its wall. In a small neighborhood the local fluid side of that wall is connected, avoids $D$ and meets the unbounded common exterior, so $P+w$ vanishes along the wall. Its derivative in direction $e$ also vanishes at the support point. Since $c\cdot e=0$, this gives
$$
                |w|^2+|\partial_e w|^2=|h|^2+|h'|^2 ,
$$
contradicting (2). The proof used only matching for this combination, except that a prior radius bound, if used, can come from a separate matched wave.

For example in any dimension, if $\lambda_5(K_s)>1$, condition (2) suffices for uniqueness from the pair. A nonempty connected region of disagreement would lie in $K_s$ and have four independent real Dirichlet eigenfunctions at one by [the real rank argument](two-prescribed-eigenspaces.md), Experiment 1. The first Dirichlet eigenvalue on a connected bounded open set is simple, so at least five eigenvalues would be at most one. In the plane use the stronger tests above.

## 2. From a small far field to the exterior estimate in the plane

If Theorem 1 fails we can shrink $s$ to be at most one. Choose examples with unit minimizing coefficients, left hand side of (1) tending to zero, and matching competitors reaching distance at least $s$ from $K$. All competitors lie in a fixed ball $B_T$ by the [one-wave enclosure](linear-one-wave-enclosure.md), Theorem 1, using just the first pattern. This bound is uniform in the directions and in the number of components. We use the enclosure only to have a fixed compact region on which to estimate (2).

Pass to convergent $c,e,\tau,A,B$, now writing a subscript $j$ for the sequence. The incident waves $P_j$ converge smoothly on compact sets to a nonzero $P$ of the displayed form, interpreting the sine quotient as $t$ at $\tau=0$. Indeed $|h(0)|^2+|h'(0)|^2=1$. On $|t|\le T$ we even have $m_j(t)\ge e^{-T}$ by the same first-order system as in Section 1.

We claim that $w_j\to0$ smoothly on compact subsets of the exterior of $K$. To check the behavior far out, the [uniform planar exterior estimate](unrestricted-planar-enclosure.md) and the [angular derivative bound](counting-directions-at-one-point.md), Section 1, give uniform bounds there for the scattered fields of unit plane waves and their first derivatives in incident angle. Integrate the latter along the shorter angular arc, whose length divided by chord length is at most $\pi/2$. This also bounds the scattered divided differences in $w_j$. Equivalently one may use the [direct divided difference argument](continuation-across-one-inner-arc.md), Section 1. Interior estimates now give smooth subsequential convergence on compact sets far out. The outgoing representation from a fixed large circle passes the radiation condition and far field to the limit. By (1) along this sequence and Rellich's lemma the limiting scattered field is zero there.

To propagate inwards take two fixed phases independent modulo $\pi$ for which both rotated real parts of $P$ are nonzero as functions. At most one phase modulo $\pi$ is forbidden. The corresponding real parts of $P_j+w_j$ vanish on the material and converge to nonzero solutions in the far exterior. Use the [sequential fluid disk estimate](planar-doubling-along-fluid-paths.md), Sections 1, 2 and 4, for each. A finite chain of disks in the connected exterior of $K$ propagates boundedness to every compact subset there. Interior compactness and uniqueness of continuation identify both limiting real parts with those of $P$. Inverting the two phases proves the claim. This step uses the zero Dirichlet data of the **total** fields.

It follows that (2) restricted to $B_T$ holds eventually, since its numerator tends uniformly to zero on the indicated compact set and its denominator has a positive lower bound there. This contradicts the selected competitors and proves Theorem 1.

**What worked.** A pair of transverse sections excludes long competing walls near a zero line of a coherent wave. At a supporting point the value and one tangential derivative cannot both be small for that wave. The planar estimate passes from far-field smallness to this test without a component bound.

**Limit.** For large convex enclosures the confinement theorem alone leaves competitors inside the enclosure. The proof of a direction-uniform threshold in the far-field $L^2$ norm uses a planar propagation estimate. The test in (2) uses exterior continuation and need not be stable under measurement noise.

[Checks](check_transverse_confinement.py) cover the endpoint estimate, the supporting half-space calculation and the scaling and normalization. The limiting argument and the earlier spectral results are separate.
