# A single analytic arc of uniform length is necessary for two prescribed waves

A finite set of smooth nonanalytic points can suffice for uniqueness even if the boundary is analytic at **every other point**. We give a uniform version that does not require smoothness everywhere.

Use the planar sound-soft problem for bounded nonempty $C^2$ obstacles with connected exteriors. Call a point of a wall smooth if it has a relatively open $C^\infty$ neighborhood on that wall. An analytic point likewise has a real analytic neighborhood.

**Theorem.** Let $\mathcal K$ be a compact family of true obstacles in the topology of regular $C^2$ parametrizations of the boundary components. Fix $B>0$. There is a length $\ell>0$ depending only on $\mathcal K,B$ with the following property. Take $D\in\mathcal K$, an arbitrary other admissible $D'$, $0<k\le B$, and any distinct $d_1,d_2\in S^1$. If $D'\ne D$ and
$$
        u_D^\infty(\hat x,d_j,k)=u_{D'}^\infty(\hat x,d_j,k)
                 \quad(\hat x\in S^1,\ j=1,2),
$$
there is an open arc $I\subset\partial D$ of length at least $\ell$ on which **every smooth point is analytic**. In particular, if $D$ is smooth there is a single real analytic arc of length at least $\ell$.

The length can be chosen to work throughout a $C^2$ neighborhood of $\mathcal K$. There is no restriction on the size or number of components of $D'$, and no lower bound on the separation of the directions. Opposite directions are included.

### Proof

The family lies in a common disk of some radius $R$. The [one-sided planar radius bound](../scratchpad/planar-nicholson-radius.md) excludes all distinct matches for $kR\le1/80$ because logarithmic capacity is monotone. It remains to treat a compact positive band.

We use the projection and compactness argument in [Sections 1–2 of the distribution theorem](distributed-nonanalytic-points.md). We detail the change in the proof since the order of the quantifiers concerning smooth points is important. If the present assertion fails, take matching pairs with true obstacles $D_n\to D_0$ in $C^2$, frequencies tending to $k_0>0$ and first directions tending to $d_0$. Every open true wall arc of length at least $1/n$ must contain a smooth nonanalytic point. There is no assumption of a uniform smooth neighborhood at such points.

Consider the continued common zero curves used in Section 1 of that proof. They start from real zero arcs about points in a fixed compact part of the limiting fluid. Use the component of the bounded logarithm range $P<T$ in that section. Its coordinate bound is uniform for large $n$ with $T$ fixed and sufficiently large. The claim needed for Section 2 is that for each fixed $\delta>0$, eventually no such component has a limit pair with one coordinate on the wall and the other at distance at least $\delta$ inside its fluid.

If the claim fails, Section 1 gives, after passage to a subsequence and interchange of coordinates if necessary, a product chart $U_n\times Q$. The first factor is a strip in the true exterior based on a wall interval $I_n$ of length bounded below independently of $n$. The second is a disk strictly in the conjugate exterior. One continued scalar field is nonzero on $U_n\times\partial Q$ and on the corresponding wall times $\partial Q$, and a joint germ is present inside. For clarity, the fixed size of this chart comes from convergence of the **first** field on a bounded determination, and nonvanishing on a circle around the limiting free coordinate. It does not require independent limiting directions.

The scalar zero component carrying the joint germ projects properly with finite fibers onto $U_n$. All four rows vanish on it by continuation. Every point of $I_n$ is thus approached by joint zeros on a fixed determination with the other coordinate free. One can lift an approaching path avoiding critical values as in the distribution proof. Its cluster set in $Q$ is connected and lies in a finite fiber, hence is a point. At each smooth point of $I_n$, apply the [contact theorem](analyticity-at-a-contact-with-one-free-coordinate.md) to this particular $D_n$ and its two distinct directions. It proves analyticity at that very point. This contradicts the choice of $D_n$ because $|I_n|>1/n$ eventually. Thus the claim holds.

Section 2 of the distribution proof uses just this claim, with no further smoothness test. In brief, the two exterior Green functions in the two coordinates have difference tending to zero on compact subdisks of the normalized curves by its estimate (3). The normal derivative of the limiting exterior Green function then vanishes on the regular separating arcs of the limiting discrepancy. The positive-area and integration-by-parts argument there contradicts its pole. The alternative of no discrepancy in the true exterior gives a whole analytic true wall component, whose length has a uniform positive lower bound. This contradicts the choice of the sequence too.

For the neighborhood assertion, otherwise one could choose such a violating sequence within $C^2$ distance $1/n$ of $\mathcal K$, with the same $1/n$ bound on possible arcs. It has a subsequence converging to a member of $\mathcal K$. The proof just given applies unchanged, enlarging the common disk if needed. This proves the theorem.

### Finitely many points that work throughout a frequency band

Fix **any** admissible planar obstacle $D_0$ and $B>0$. There is a $C^2$ neighborhood of $D_0$ and, on each parameter circle, a finite collection of disjoint open intervals with the following property. If a nearby wall has at least one smooth nonanalytic point in each of these intervals, then every pair of distinct directions chosen in advance identifies that obstacle at every $0<k\le B$. Elsewhere it need only be $C^2$.

Indeed shrink the neighborhood so the parametrization speeds have a common upper bound $M$. Take equally spaced parameters on each circle, and disjoint intervals about them so small that any selection of one point per interval has consecutive circular gaps less than $\ell/M$. Arcs avoiding all the selected points have length less than $\ell$. Apply the theorem. This argument uses only location and smooth nonanalyticity at the selected points. It imposes no lower bound on the size of a departure from analyticity.

**Construction.** The condition is realizable arbitrarily close to $D_0$ with only finitely many nonanalytic points. Approximate each regular parametrization in $C^2$ by a real analytic periodic parametrization, for example by convolution with the periodic heat kernel. Small perturbations preserve regularity, embeddedness and disjointness and give the same nesting of the curves by the tubular neighborhood theorem. Write $c(t)$ for such a parametrization of period $2\pi$ and $\nu(t)$ for its analytic unit normal. Choose an integer $N$ giving the spacing above, with marked points $2\pi j/N$. On this component use
$$
 c_\epsilon(t)=c(t)+\epsilon f_N(t)\nu(t),\qquad
 f_N(t)=
 \begin{cases}
  \exp(-1/\sin^2(Nt/2)),& t\notin (2\pi/N)\mathbb Z,\\
  0,& t\in (2\pi/N)\mathbb Z.
 \end{cases}
$$
Each fixed $f_N$ is smooth, analytic off those $N$ points and flat at each of them. Every sufficiently small nonzero $\epsilon$ works. In the analytic tubular coordinates of $c$, analyticity of the perturbed curve at a marked point would make the height analytic by the inverse function theorem. Its Taylor series there vanishes but the height is nonzero arbitrarily close, a contradiction. Thus exactly the marked points are nonanalytic. For smooth $D_0$ the approximation can be made in any prescribed finite number of derivatives, and if $D_0$ is analytic the initial approximation is unnecessary. The construction preserves strict positive curvature if present by sufficiently small $C^2$ change.

**What changed.** The earlier two-wave criterion excluded a uniformly long arc with no *accumulation* of nonanalytic points. It was silent for a finite exceptional set, however well distributed. The quadratic continuation result now excludes individual smooth nonanalytic points on the projected interval. The [checks](check_isolated_boundary_points.py) illustrate the spacing and flat profile. The proof supplies no numerical threshold for the number of points and gives no decision for fully analytic true walls.
