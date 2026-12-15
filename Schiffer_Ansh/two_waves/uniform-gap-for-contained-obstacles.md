# A uniform gap for contained obstacles and any fixed finite list of incident waves

Let $K$ be the closure of a nonempty bounded Lipschitz open set in $\mathbb R^n$, $n\ge2$, with connected exterior $E$. Fix $k>0$ and any finite list of distinct incident directions. Allow **every nonzero complex linear combination** of their plane waves. Write $F_K(I)$ for the full complex sound-soft far field at incident field $I$. A competitor $H$ is a closed bounded solid with $C^2$ boundary and connected exterior. Either solid may have several components.

**Theorem.** There is $\delta>0$, depending only on $K,k$ and the list, such that
$$
 H\subset K,\qquad H\ne K,\qquad F_H(I)=F_K(I)
 \quad\Longrightarrow\quad
                \max_{p\in\partial K}\operatorname{dist}(p,H)\ge\delta.       \tag{1}
$$
In particular this holds for either of two prescribed waves, for all their mixtures and for a competitor matching both. The missing material can include a cavity of arbitrary volume at any resonance. The conclusion requires a ball of fixed radius **centered on the old boundary** that misses the competitor. A volume lower bound alone would allow a large cavity connected to infinity by a passage of arbitrarily small width.

The proof needs only that the total fields on $E$ belong to a fixed finite-dimensional space. Thus the same argument works for a finite-dimensional space of entire incident Helmholtz solutions, provided the nonzero inputs have nontrivial total fields. For plane waves this follows from their distinct frequencies and the decay of the scattered field, by averaging on a ray separating the frequencies.

## 1. What happens on a smooth patch

Suppose there are proper competitors $H_i$ and incidents as in (1) with
$$
             \sup_{\partial K}\operatorname{dist}(p,H_i)\longrightarrow0.    \tag{2}
$$
Let $u_i$ be their total fields extended by zero in $H_i$. By Rellich's lemma, connectedness and containment, on $E$ these are the total fields of $K$ for the corresponding inputs. Thus
$$
                         u_i=0\quad\text{on }\partial K.                     \tag{3}
$$
Indeed their continuous extensions from the individual smooth obstacles have zero exterior trace there. A continuous function with zero trace on a Lipschitz graph vanishes everywhere on that graph.

On any connected relatively open $C^2$ patch $S$ of $\partial K$, each $H_i$ either contains the entire patch in its boundary or misses the entire patch. At contact the two graphs are tangent, with the same material side by containment. The [tangent contact argument, Section 2](../scratchpad/finitely-many.md) applies locally to a nontrivial real component of $u_i$ on the lower wall and its zeros (3) on the upper graph. To recall the argument, rescale at lower-wall centers by the positive heights of a sequence of gaps approaching contact. Uniform boundary doubling and Dirichlet Caccioppoli for the harmonic lift give a nonzero harmonic limit with polynomial growth above a plane, vanishing there and on a parallel plane at distance one. Odd reflection gives a harmonic polynomial. Two such planes force periodicity and then zero. Thus contact is open on $S$, and it is closed there as well.

In fact **every sufficiently late $H_i$ contains $S$**. Otherwise consider the infinite subsequence missing $S$. Choose finitely many fields from it whose restrictions to $E$ form a basis for the span of the subsequence. Around any one point of $S$ these chosen fields are all analytic on a common ball disjoint from their own solids. They continue every field in the subsequence to that ball from $E$ by linear combination.

Normalize each vector of basis coefficients to norm one, rescaling the physical field by the same factor. Take a convergent subsequence. The limiting combination is nontrivial on $E$, extends across the patch and vanishes on it. Its normal derivative cannot vanish throughout the patch, by uniqueness from zero Cauchy data (or extension by zero and interior uniqueness). At a point with nonzero derivative choose a real projection and a transverse coordinate with strictly positive derivative. On a small graph box that derivative stays positive for all late continued combinations, by convergence in $C^1$. Since they all vanish on the graph, they have no other zeros in the box.

By (2) a late solid in this subsequence meets the box arbitrarily close to its central boundary point. Join a point just above the graph to such a point of the solid by a segment inside the box. Up to first contact the physical field agrees with its continuation by interior uniqueness. At contact this continuation vanishes. This is impossible since the solid misses the graph. This proves the assertion for $S$. The index after which it holds can depend on $S$.

For a $C^2$ boundary the proof is already complete. Its finitely many connected components are all covered eventually, and the connected exterior of $H_i$ cannot have a point inside $K$ if $\partial K\subset H_i\subset K$. The next step handles a Lipschitz graph even when there is no given decomposition into finitely many smooth pieces.

## 2. A positive gap forces a smooth patch coming into the contact point

Use coordinates $(y,z)\in\mathbb R^{n-1}\times\mathbb R$ with $K$ locally below a Lipschitz graph $z=f(y)$. At a contact point, translated to zero, the boundary of $H_i$ is also a graph $z=g(y)$, with $g\le f$ and the same material side. Indeed the open upper cone $z>\operatorname{Lip}(f)|y|$ misses the solid. Its directions have nonnegative scalar product with the exterior normal of $H_i$ at zero, so the vertical component of that normal is strictly positive. Write $\ell(y)=Dg(0)y$.

Suppose $f>g$ in an open cone of base directions for all small positive radii. We prove that in some smaller cone the graph of $f$ is a connected smooth patch down to arbitrarily small positive radii, with
$$
                  \lim_{s\downarrow0} f(s\xi)/s>\ell(\xi)                    \tag{4}
$$
for at least one direction in the patch. Here and below the tip itself is omitted.

Let $v$ be a nontrivial real component of $u_i$. At the lower wall we have, for some integer $m\ge1$ and a nonzero homogeneous harmonic polynomial $P$,
$$
 v(x)=P(x)+o(|x|^m),\qquad \nabla v(x)=\nabla P(x)+o(|x|^{m-1})              \tag{5}
$$
up to that wall. These are the value and gradient estimates of [Kenig and Zhao, Theorem 1.1, equations (1.2)–(1.4)](https://arxiv.org/pdf/2107.06324), applied locally to $e^{kt}v(x)$ in the product of the smooth exterior chart with an interval. The chart is $C^2$, hence $C^1$-Dini, the lift is nontrivial and harmonic with zero wall values, and one may take the frequency bound at a fixed small scale for this function. Its leading polynomial is independent of $t$, since multiplication by $e^{kst}$ does not affect the leading term on dilation by $s$. In particular $P$ is harmonic in the original variables. It vanishes on $z=\ell(y)$, and $P_z(y,\ell(y))$ is not identically zero by Cauchy uniqueness on the plane.

Take a small ball of base vectors $\xi$ away from zero, inside the specified cone, with $P_z(\xi,\ell(\xi))\ne0$. For each such $\xi$ the bounded continuous function $s\mapsto f(s\xi)/s$ has a limit $r(\xi)$ as $s\downarrow0$. Indeed all limit values are roots of the nonzero polynomial $P(\xi,\cdot)$ by (3) and (5). Two different limits would give all intermediate values as limits. The limit satisfies $r(\xi)>\ell(\xi)$. Equality would give, by Rolle's theorem between the two distinct zeros $g(s\xi)$ and $f(s\xi)$ at base $s\xi$, a zero of $P_z$ at $(\xi,\ell(\xi))$ via (5). Convergence is uniform on compact subballs by the common Lipschitz bound.

There is a point of this ball where $P_z(\xi,r(\xi))\ne0$. To see this, choose a point where the multiplicity $j$ of the vertical root $r(\xi)$ is minimal on the ball. The implicit function theorem applied to $\partial_z^{j-1}P$ gives a smooth graph locally, necessarily $r$ by continuity and minimality. If $j\ge2$, the value of $P$ and its vertical derivative vanish on this graph, so the full gradient vanishes there by tangential differentiation. This contradicts Cauchy uniqueness for $P$.

Shrink to a connected open ball of vectors with compact closure on which this derivative is bounded away from zero. By (5), $v_z(s\xi,f(s\xi))\ne0$ there for all sufficiently small $s>0$. The upper graph lies strictly in the fluid of $H_i$. By (3) it is locally the analytic implicit graph of $v=0$ at each of these points. The base points $s\xi$ form a connected open set reaching arbitrarily close to zero. This proves the patch assertion and (4).

## 3. Comparing two supporting planes

By Section 1, all sufficiently late $H_j$ cover the single patch just constructed. They contain its tip by closedness. In the same coordinates their lower graphs through the tip all have the same tangent linear function $L$, since their values agree with $f$ at $s\xi$ for an open set of vectors and every sufficiently small $s>0$. Thus $L(\xi)=r(\xi)$ there. In particular $L\ne\ell$ by (4).

On some other open cone of vectors $\ell>L$ with a strictly positive margin on its unit directions. Fix one such late $H_j$. Its graph is strictly below $f$ in this cone at small radii, since $f\ge g$ and $g$ has linear part $\ell$. Apply Section 2 to $H_j$ at the same point. A second smooth patch forces the tangent linear function of all sufficiently late obstacles to differ from $L$, whereas the first patch forces it to equal $L$. This contradiction excludes a positive gap on a cone at any contact.

If the contact set of $H_i$ on $\partial K$ were not relatively open, a graph chart would contain a contact with points of $f>g$ arbitrarily close. Take one such base point sufficiently close to the contact and a ball about it of radius equal to its distance to $\{f=g\}$, staying in the chart. At a nearest contact the open ball contains a truncated cone of positive gap, just excluded. Thus contact is open and closed on each boundary component.

A compact Lipschitz boundary has finitely many connected components by a finite cover by connected graph patches. On each component either some $H_i$ covers it, making it smooth, or every $H_i$ misses it. In the second case the component is locally contained in the zero set of one nontrivial real analytic field, by (3) for any fixed $i$. It has a smooth open patch. Indeed among points of a graph chart choose a point of minimum vanishing order $m$ for that field on the graph. A derivative of order $m-1$ vanishes on the graph and has nonzero gradient at the point. Its smooth zero hypersurface contains a relatively open patch of the graph and locally agrees with it. For example the tangent plane of the smooth hypersurface projects onto the whole base, by taking limits of secants of the Lipschitz graph in every base direction. Apply the implicit function theorem. Section 1 now contradicts the second case. Consequently every component is covered eventually, proving (1).

**What worked.** Comparing a second supporting plane at the same point eliminates a possible change of slope at a corner. No uniform bound on the number or size of the competitors' boundary charts is needed.

**Where this stops.** The radius is obtained by contradiction. A single smaller obstacle missing a sufficiently large part of the old boundary could still pass the test even with both prescribed waves. The proof also needs the zero condition (3). Mere closeness to an arbitrary limiting set does not imply it.

[Checks](check_uniform_gap.py) illustrate the two slopes at a corner, the need to select a simple root of the leading polynomial and the distinction between a volume gap and (1).
