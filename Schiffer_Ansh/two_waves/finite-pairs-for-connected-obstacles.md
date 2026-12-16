# Finitely many failing pairs for a fixed connected planar obstacle

Fix $k>0$. Use planar sound-soft obstacles, taken closed, bounded and nonempty, with $C^2$ boundary and connected exterior. Write $u_D^\infty(\hat x,d)$ for the full complex far field for the incident wave $\exp(ikx\cdot d)$. For a fixed obstacle $D$ let
$$
 \begin{split}
 \mathcal B(D,k)=\{(d_1,d_2)\in S^1\times S^1:\ &d_1\ne d_2,\
       \exists K\ne D\ \text{admissible such that}\\
      & u_K^\infty(\hat x,d_j)=u_D^\infty(\hat x,d_j)
               \quad(\hat x\in S^1,\ j=1,2)\}.
 \end{split}                                                       \tag{1}
$$
The same $K$ must work for both incidences. It may vary with the pair.

**Theorem.** If $D$ is connected, $\mathcal B(D,k)$ is finite. More generally the conclusion holds if every component of $D$ with entirely real analytic boundary meets the boundary of the convex hull of $D$. There is no restriction on the number of components, location, size or convexity of the competing obstacles.

**Corollary.** Under the same hypothesis, there is an $\epsilon(D,k)>0$ such that **every** choice in advance satisfying
$$
                         0<|d_1-d_2|<\epsilon(D,k)                 \tag{2}
$$
identifies $D$ among all admissible competitors. The bound is independent of the first direction. There are also only finitely many angles of separation in $[0,\pi]$ at which any ordered pair can fail, and only finitely many distinct competing obstacles for all pairs combined.

These conclusions include the possibility of opposite waves in (1), and take account of pairs that approach the diagonal. They use no distribution of incident angles. The number in (2) may depend on the unknown obstacle. This does not give a single universal choice of two directions for the class of connected obstacles.

## Proof

We give the componentwise conclusion. For an arbitrary fixed $D$, except at finitely many ordered pairs, every competitor matching both waves is contained in $D$ and agrees exactly with $D$ on every component that meets the boundary of the convex hull of $D$. Here and below the hull is that of the **whole** fixed obstacle.

First recall the reductions of [the finite-limit theorem, Sections 1 and 4](finitely-many-limiting-directions.md).

* Only finitely many directions allow a competitor protruding outside $D$, by [the exterior angular theorem](../scratchpad/soft-angular-exceptional-rivals.md). Each such direction occurs in finitely many pairs because of [the finite list for a fixed pattern](../scratchpad/finitely-many.md) and the fact that each distinct competitor matches at only finitely many directions. For the latter one uses independent total fields in a fixed bounded region of disagreement, as in [the eigenspace argument](two-prescribed-eigenspaces.md).
* For a contained competitor each component of $D$ is unchanged or its remaining material is strictly inside it. A changed component has real analytic boundary since the matching field continues across its entire rim and vanishes there. If several components change, all except any one may be restored while preserving both matching patterns. Use the matching field inside the chosen component and the true field outside, which agree in the common exterior and along the rim. Path access from the inside to the rim ensures connected exterior.

Suppose infinitely many pairs have contained competitors changing a component that meets the hull boundary. Take a subsequence with one such component $D_i$ fixed and the other components restored, both angle sequences individually distinct and both converging. This is possible by finiteness of the component count, compactness and the finite rows and columns in (1). There is no need to assume the two limits are different. Write $K_j$ for the resulting competitors.

By the uniform collar argument in Section 2 of the finite-limit theorem, pass to a Hausdorff limit of their material inside $D_i$ with positive clearance from its rim. An empty limit is impossible by the same theorem, or the empty choice can occur for at most finitely many pairs since the restored competitor is then fixed. Take the strip of paths in that proof. We describe how to choose it so that its finite stops all occur outside the conjugated convex hull.

Write $D^*=\{\bar x:x\in D\}$ in complex planar coordinates and $H=\operatorname{conv}D^*$. Choose $a\in D_i^*\cap\partial H$ and a supporting line at $a$. Since the component boundary is regular this is its tangent line. Let $n$ be the outward supporting unit normal. There is an $r_0>0$ so small that $o=a-r_0 n$ lies inside $D_i^*$ and the radial rays about $o$ near direction $n$ meet the local rim transversely, at a smooth radius $r(s)$ depending on the ray angle $s$, with $r(0)=r_0$. Here the directions are $n e^{is}$ and the outward points of these rays near the rim are in the true exterior.

The initial Schwarz graph of this analytic rim is regular in a fixed collar of $a$, sends the outer side inside $D_i$, and stays clear of the limiting material there by the positive clearance. Thus all nearby paths reach a common radius $r_1>r_0$ still in this collar. Indeed first choose $r_1-r_0$ small on the central path and then narrow the angle interval. We can ensure
$$
      r(s)<r_1,\qquad
      (o+r_1 n e^{is}-a)\cdot n=r_1\cos s-r_0>0 .                  \tag{3}
$$
The dot denotes the real Euclidean inner product. Hence from radius $r_1$ onward the straight rays are outside $H$.

Choose a radius larger than a disk about $o$ containing $H$ and, beyond it, rotate the narrow sector smoothly with radius to put its final rays in the required large-growth sector of the limiting first incidence. The rays in the finite-limit proof can be taken radial from the original coordinate origin at large radii. For precision, after the rotation use the formula
$$
                   w(s,r)=o(r)+r n e^{i(s+\theta(r))} ,
$$
where $\theta$ is already constant and $o(r)$ moves smoothly from $o$ to zero with $|o'(r)|<1/2$. Start this change so far out that $r-|o|$ exceeds $\sup_{x\in H}|x|$, and use the line segment of centers. Before the change the center is $o$, with $\theta=0$ until the initial radial stage is complete. The distinct circles are disjoint since the center speed is less than one. The transverse Jacobian has absolute value at least $r/2$, since varying the angle with radius contributes only tangential velocity. The strip is therefore embedded, has the required regularity and ends on the required radial rays. It remains outside $H$ after (3).

For this strip, a positive length set of labels has good finite stops by [Section 2 of the finite-limit theorem](finitely-many-limiting-directions.md). The argument uses only the initial collar, the exterior strip, and the final growth sector. Any such stop has a free mark $w_b$ strictly outside $H$. But [the straight segment theorem](straight-zero-segment-at-limiting-pairs.md) and [the reflection obstruction](finite-reflection-lines-at-limiting-pairs.md) imply that almost every such mark lies on a line for which **both** half-lines from $w_b$ meet $D^*$. If this happens, $w_b$ belongs to the segment joining one point of $D^*$ on each side, hence to $H$. This is impossible. The contradiction proves the componentwise conclusion.

If every component with real analytic rim meets the hull boundary, no component can be changed outside the finite set of pairs just obtained. In particular a connected $D$ always meets the boundary of its own convex hull. This proves the theorem.

For (2) take the minimum of $|d_1-d_2|$ over the finite set (1), or take any number greater than two for an empty set. The remaining assertions follow by taking the finitely many angle differences and using the finite list for the first direction of each pair.

**What worked.** The collar allows a whole strip to leave the convex hull before stopping is possible, even when the component touches a supporting line in only one point. Reflection would put the terminal free mark back inside that hull.

**Where this stops.** For arbitrary disconnected $D$ an accumulating sequence could still change a component strictly inside the convex hull of the other components. Even for connected $D$, finiteness of (1) leaves the possibility of isolated failing pairs. The proof does not compute a uniform separation threshold from $k$ alone.

[Finite checks](check_exposed_pairs.py) test the collar inequalities, the transverse Jacobian and the segment argument. They test only the geometry.
