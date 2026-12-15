# Pairing at the nonanalytic part of the wall

Let $D$ be a bounded nonempty planar sound-soft obstacle with **smooth** boundary and connected exterior $E$. Fix $k>0$ and two different incident plane wave directions. They may be opposite. Write
$$
   \Sigma=\{a\in\partial E:\partial E\text{ is not real analytic at }a\},
   \qquad E^*=\{\bar z:z\in E\},\quad
   \Sigma^*=\{\bar z:z\in\Sigma\}.
$$
Thus $\Sigma$ is compact. Complexify the four real components of the two total fields in the independent variables $z=x_1+i x_2$, $w=x_1-i x_2$. Take the complex curves of joint zeros on each common determination, project them down to $E\times E^*$, discard isolated joint zeros and denote the union by $\mathcal C$. In this note
$$
                            F=\overline{\mathcal C}
                 \ \subset\ \overline E\times\overline{E^*}
$$
includes all limiting pairs, even at two wall points. It is compact by the [one-wave bound](one-wave-up-to-rough-walls.md).

**Theorem.** All the following assertions hold with the coordinates interchanged as well.

1. If $(a,b)\in F$, $a\in\Sigma$ and $b\notin\Sigma^*$, then $a$ is isolated in $\Sigma$. This includes $b$ **on an analytic wall arc**.
2. For every compact $Q\subset\overline{E^*}\setminus\Sigma^*$,
$$
     \#\big(F\cap(\Sigma\times Q)\big)<\infty,\qquad
     \sup_{w\in Q}\#\{z\in\overline E:(z,w)\in F\}<\infty .         \tag{1}
$$
   The second bound counts all first coordinates including boundary points, uniformly across all determinations. Either bound holds with $Q$ replaced by all points at any prescribed positive distance from $\Sigma^*$ by compactness of $F$.
3. If $\Sigma$ has no isolated points, then on $F$ one has
$$
                   z\in\Sigma\quad\Longleftrightarrow\quad
                                   w\in\Sigma^*.                  \tag{2}
$$
   If also $\Sigma\ne\varnothing$, for every sequence $(z_j,w_j)$ in $F$,
$$
       \operatorname{dist}(z_j,\Sigma)\to0
                \quad\Longleftrightarrow\quad
                     \operatorname{dist}(w_j,\Sigma^*)\to0.        \tag{3}
$$
   Without the no-isolated-points hypothesis, the pairs violating (2) form at most a countable set, with accumulation possible only in $\Sigma\times\Sigma^*$.

These statements apply in particular to every continued complexification of a real analytic arc of a proposed rival exposed in $E$ to the common unbounded exterior. Equal far fields give joint zeros there by Rellich uniqueness. The theorem does not require that all other arcs of the true wall be nonanalytic.

## 1. An analytic patch supplies a full coordinate disk

Fix $(a,b)\in F$ with $b\notin\Sigma^*$. If $b\in E^*$ we already have an open disk in that coordinate. If $\bar b$ is an analytic wall point, the physical solution extends analytically through a small patch there by analytic Dirichlet regularity. Move the integration wall slightly into the material near $\bar b$, within the region of extension, by a smooth deformation supported on that patch. Green's representation for the outgoing field on the displaced surface gives the same solution in the original exterior. If $a$ is another analytic wall point one can displace near both. For overlapping patches use a displacement positive near both points. This argument is detailed for the layer and continuation equations in [Section 2 of the finite continuation proof](finitely-many-continuations-from-physical-arcs.md).

Consequently in the second variable there is a full disk about $b$, even when the original fluid occupies only one side. In a product chart at the pair, the reference column $V^0$ extends to that disk and is smooth to the first edge if $a\in\Sigma$. For smoothness one may use the physical edge formula (4) of [the smooth wall proof](one-branch-at-a-smooth-wall.md), integrating along a second-coordinate path ending in the enlarged disk. The path can approach $b$ in the original fluid before the final short extension. Changes of determination are the same entire regular Bessel layers as on the original product. Also a nonzero holomorphic equation containing all continued joint curves extends to this enlarged product with the first coordinate in the open fluid, and in both variables through the wall if both points are analytic. Indeed the [elimination equation](eliminating-all-component-windings.md) uses only finitely many operations on the reference functions, their derivatives and logarithms about points inside the bodies. Those points can be fixed away from the displacements. Nontriviality persists by restriction to the original product.

If $a\notin\Sigma$ as well, this already gives a local uniform bound on the number of first coordinates over $w$, including limiting pairs. In the full bidisk divide the nonzero containing equation by the largest factor $(w-b)^j$ common to all its coefficients in the $z$ variable. No curve under consideration is contained in a constant-coordinate line, by [Section 1 of the finite continuation proof](finitely-many-continuations-from-physical-arcs.md). Thus the divided equation still vanishes on the germs and on their limits. Its restriction to $w=b$ is nontrivial, and the argument principle on an isolating circle in $z$ gives a uniform bound.

## 2. A finite choice of determinations near a mixed pair

It remains to consider $a\in\Sigma$, $b\notin\Sigma^*$. We justify the finite choice of actual determinations in the enlarged disk, since the continued germs need not remain in the original product during this local argument.

On the chart use the equations $V^0+P_m$ of [Section 1 of the finite continuation proof](finitely-many-continuations-from-physical-arcs.md). Here $m$ is the integer vector of logarithmic windings and $P_m$ depends linearly on it. Drop components with zero layers for both waves. Normalize the equations by $(1+|m|^2)^{1/2}$. In the compact closure of the normalized parameters each limiting column has the form $c V^0+P_v$ with $c\ge0$, $c^2+|v|^2=1$. None vanishes identically in the second variable at $z=a$. For $c>0$ this follows by continuation to an incident growth ray. For $c=0$ it follows by the conjugation symmetry and independence of the retained regular layers as in the cited proof. Both arguments apply by restriction to the original fluid part of the disk.

For each limiting parameter, choose a row nontrivial on that line and a small circle about $b$ on which it has no zeros. This property persists in a neighborhood of the parameter and for $z$ on a small closed one-sided patch at $a$. Use a finite subcover. Restrict the original pair neighborhood so that the second coordinates of interest lie inside all the circles. In each of these finitely many choices, every actual scalar zero curve inside the circle projects properly with finite fibers over the open first-coordinate patch. This follows from the contour polynomial or the argument principle. On the normalization, each connected component containing a joint germ projects onto that patch, since the projection is nonconstant and proper. The other equations on that determination persist along the component by the identity theorem.

Choose a common interior sample $z_*$ in the patch at which the containing equation is nontrivial as a function of $w$. It exists by nontriviality on the product. Even when the continued curve crosses the former second wall, the extended containing equation still vanishes along it by the identity theorem. At $z_*$ there are only finitely many points inside the closed circle on that equation, with finitely many local irreducible branches. For each reached branch choose one actual determination carrying the joint germ on it. That determination carries the joint identities back along every such normalized continuation through the branch, since the product chart has single-valued reference functions. This proves local coverage by a finite list of actual determinations. In particular any limiting pair in a smaller neighborhood is approached on one fixed determination from the list.

## 3. Local isolation and a count including the edge

For one chosen determination with joint germs approaching $(a,b)$, the argument of [isolated contacts](isolated-contacts-and-analytic-continuation.md) applies with the enlarged second disk. We detail the scope of that use.

* The local finite splitting in [Sections 1–3 and 5 of the compact partner proof](finite-partners-over-compact-sets.md) requires a full second disk, the physical Dirichlet lift at $a$, and a path from that lift to the remote disk. These have just been supplied. A joint germ initially in the original fluid gives a joint component over the whole first-coordinate half-patch by the proper projection in Section 2 above. The growth argument excluding an identically zero first-coordinate row with the second coordinate fixed at $b$ still applies at a wall value because the original layer logarithm there is integrable. Equivalently one can use the displaced layer. For the one-wave real rows used there the two incident phases have a growing ray. The nontriviality in the other variable for every nonzero row also follows from its finite order on the physical lift and continuation along the path.
* The integer-power theorem, the coefficient comparisons, the convergence and flat-error proofs use the mixed equation on this same product, real symmetry at the physical corner, and the prescribed boundary trace on the first wall. In these proofs $b$ occurs as the endpoint of the path and the center of a holomorphic disk. It differs from the physical second coordinate $\bar a$, since $a\in\Sigma$ and $b\notin\Sigma^*$. This preserves the nonzero factors from the translated value $b-\bar a$, including the determinant in (12) of [the convergence proof](convergence-when-all-derivative-ratios-agree.md). No physical boundary condition on the remote disk was used.
* Consequently the [finite first difference](excluding-agreement-to-every-order.md) and the [isolation argument](isolated-contacts-and-analytic-continuation.md) apply. They give analyticity on both punctured sides of $a$ and a unique arriving graph on this determination in the enlarged product. In particular they prove part 1. The original joint set might occupy only portions of that graph.

For the second assertion of (1), translate and rotate at $a$. Each of the finitely many determinations accumulating at the pair has one such graph
$$
                  w=b+t(z),\qquad t(z)=\lambda z^N+O(z^{N+1}),
                      \qquad \lambda\ne0 .
$$
The expansions hold with one-sided first derivatives as in [the coefficient proof](two-more-coefficients-at-a-smooth-wall.md). After shrinking the patch the function $t(z)/(\lambda z^N)$ lies close to one and has bounded first derivative up to the edge. Take the holomorphic $N$-th root near one. In a conformal chart $z=Z(\tau)$ of the first fluid with $Z(0)=0$, $Z'(0)=1$, the function
$$
                  Z(\tau)\left(\frac{t(Z(\tau))}
                                   {\lambda Z(\tau)^N}\right)^{1/N}
$$
has derivative uniformly close to one on the **closed** half-disk. It is injective there by integration on segments. Thus there are at most $N$ preimages of each $w$, including diameter points, on this local graph. The finite list in Section 2 now gives the local uniform bound. Determinations with no accumulating germs at the pair can be omitted by shrinking once more.

## 4. Compactness and simultaneous approach

The closed subset $F\cap(\overline E\times Q)$ is compact. Finitely many neighborhoods from Sections 1–3 give the uniform bound of (1). If infinitely many distinct pairs of $F\cap(\Sigma\times Q)$ occurred, pass to a converging subsequence with limit $(a,b)$ in the same set. By part 1 their first coordinates would eventually all equal $a$. Section 3 gives finitely many local graphs with a single value over $a$ on each, a contradiction. This proves the other bound of (1).

When $\Sigma$ has no isolated points, part 1 rules out $z\in\Sigma$, $w\notin\Sigma^*$, and reflection with interchange rules out the reverse. To see (3), a subsequence approaching just one set and staying a positive distance from the other would have a convergent subsequence violating (2). In general, use (1) with the two coordinates in either order and clearances $1/n$ for positive integers $n$. This gives countability of the exceptional pairs. Any sequence of distinct exceptions of one type has its other coordinate approaching the corresponding nonanalytic set, which proves the accumulation assertion. If $\Sigma$ is empty there are no exceptions.

**What changed.** The analytic continuation through the second wall allows the isolating circles and the interior sample to cross that wall. The count uses the extended containing equation at the sample, so it controls the original germs without an assumption on their winding numbers. The result does not assert pairing at two analytic points, nor does it exclude a common zero curve ending at two nonanalytic points. In particular (3) alone does not identify the obstacle.
