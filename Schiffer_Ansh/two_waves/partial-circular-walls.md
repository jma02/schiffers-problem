# Partial circular arcs on planar walls

**Single-circle theorem.** Let $D$ be a bounded planar sound-soft solid with $C^2$ boundary and connected exterior. Suppose the boundary outside finitely many disjoint closed arcs of one circle contains no open real analytic arc. Suppose the center of that circle is in the interior of $D$. Then a single prescribed traveling plane wave of any positive wavenumber identifies $D$ against every admissible sound-soft competitor. The disk bounded by the circle need not be contained in $D$. The arcs can belong to the same boundary component as the nonanalytic parts.

Here and below use closed solids. We give a version with several supporting circles. Write
$$
       I_j(z)=c_j+\frac{r_j^2}{\bar z-\bar c_j},\qquad I_j(\infty)=c_j
$$
for reflection in the circle of center $c_j$ and radius $r_j$. List each distinct circle once. A reduced composition has no two consecutive equal indices. Put
$$
    \mathcal P=\{I_{j_1}\cdots I_{j_m}(\infty):
              m\ge1,\ j_a\ne j_{a+1}\}.
$$

**Theorem.** Suppose finitely many pairwise disjoint closed circular arcs or whole circles on $\partial D$ leave a nonempty remainder containing no open real analytic arc. If
$$
                    \overline{\mathcal P}\subset\operatorname{int}D
                    \quad\text{on the Riemann sphere},             \tag{1}
$$
then for every $k>0$ and $d\in S^1$,
$$
      u_D^\infty(\hat x,d)=u_{D'}^\infty(\hat x,d)
                \quad(\hat x\in S^1)\quad\Longrightarrow\quad D'=D
$$
for all admissible $D'$. Either wave of a prescribed pair therefore suffices, including opposite directions.

With no arcs the [result for walls without analytic arcs](../scratchpad2/green-heights-and-arbitrary-planar-walls.md) applies, so assume there is at least one join. For one supporting circle (1) says exactly $c_1\in\operatorname{int}D$. If the remainder is empty in the single-circle statement, the Jordan wall is the full circle and the [disk result](../scratchpad/soft-disk-angular-fibers.md) applies. With several circles of disjoint closed disks, an easy sufficient condition for (1) is that $D$ contain all those disks. Indeed after the innermost step the image is a center, and each further step sends the preceding closed disk into a compact subset of the new open disk. There are finitely many ordered pairs. Another sufficient test is to find closed bounded sets $B_j\subset\operatorname{int}D$ with $c_j\in B_j$ and $I_i(B_j)\subset B_i$ for every $i\ne j$. These sets can be much smaller than the supporting disks.

We prove the theorem by extending the [proof for disks and other components](disk-arrays-with-nowhere-analytic-components.md), referred to below as the disk proof. Two changes are needed. A reflection can leave the original material altogether, so different copies of the exterior must be kept apart even at coincident plane points. Also the ends of the circular arcs require separate boundary charts and estimates. All equation numbers prefixed by D below refer to the disk proof.

## 1. The surface and its coordinates

Let $E=\mathbb C\setminus D$. Glue $E$ and its conjugate copy along the open arcs and the specified full circles, matching physical points, and leave the remaining walls, the arc endpoints and the two infinities out. Denote this surface by $Y$ and its universal cover by $M$. Near each join one chart is given by the coordinate of the first copy and the holomorphic circle map of the conjugate coordinate on the other copy. The orientations refer to the complex structures on the copies. Even when the fluid locally lies on the inside of a circle, reflection puts the two sides on opposite sides of the arc. The joining construction is local.

Filling the two punctures and adding the remaining boundary gives a compact bordered surface. The [endpoint argument for straight segments, Section 1](straight-segments-and-nonanalytic-walls.md) applies without change. In a conformal flattening with the join on a positive radius the conjugate flattening agrees there. The two are holomorphic together by gluing across that radius. At an endpoint a square root gives the boundary chart. The physical coordinate derivative on either side is bounded there and vanishes to first order in the sense $O(|s|)$ for square-root coordinate $s$. The joins form finitely many smooth compact disjoint curves in this compactification, the open ones meeting the boundary transversely.

Consequently the sum $g$ of Green functions with logarithmic poles at the two punctures is positive on $Y$, zero on the remaining boundary and has zero normal derivative at the joins by symmetry. At an endpoint it is $O(\sqrt h)$ with gradient $O(1/\sqrt h)$ at physical distance $h$. The enlarged-cover distance $l$ of the straight-segment proof has all the properties established there. In particular on a parameter disk $1+l$ has a harmonic majorant with $L^2$ density and almost all radii have free or ordinary boundary limits for a nonconstant projection, excluding the lifted endpoints.

A path to a given lift may be taken with a compact-range prefix of length at most $\exp(C(1+l))$, followed if necessary by a single radial segment in its final copy. Length here uses the original coordinates of the copies. Moreover the prefix can have at most $C(1+l)$ crossings. Indeed before radial projection the path has length $O(1+l)$ in the enlarged hyperbolic metric on the surface, by the collar adjustment of Section 1 of the straight-segment proof. On a fixed compact set containing the joins this controls length in the compactification charts. Take disjoint strips around the joins, rectangles up to the boundary at an endpoint and annular collars at full circles. Each complete traversal between opposite long sides costs a fixed positive length. In a rectangle replace intervals returning to the same long side by paths on that side and traversals by paths crossing once, retaining the endpoints and staying off the missing short ends. In annular collars use lifted rectangles to retain longitudinal winding. These operations have bounded length cost in the charts, preserve homotopy, and work also for initial and final partial traversals. One can first use a piecewise transverse path. End excursions lie away from the strips.

Develop a first coordinate on $M$ starting in the original $E$. On moving into another copy across a circular arc use the holomorphic map between opposite coordinate planes given by that circle. Thus in the physical variable the coordinate is a composition of the $I_j$ applied to the original point of $E$. The analogous construction starts in the conjugate copy for the second variable. The charts continue consistently along paths by their transition formulas, giving single-valued coordinates on the covers. The following estimate ensures that these coordinates have no poles there.

**Uniform estimate.** Every nonempty reduced composition $F$ has the form
$$
            F(z)=a+\frac{b}{z-p_0}
     \quad\text{or}\quad F(z)=a+\frac{b}{\bar z-\bar p_0},
      \qquad a,p_0\in\mathcal P,\qquad 0<|b|\le C.                \tag{2}
$$
Indeed $a=F(\infty)$ and $p_0=F^{-1}(\infty)$ are finite by (1), since the inverse word is reduced. For two or more circles choose $i$ different from the rightmost index. Then $F(c_i)$ belongs to $\mathcal P$ by appending $I_i$, and $|b|=|F(c_i)-a|\,|c_i-p_0|$ is uniformly bounded by compactness. For one circle only one letter remains. This proves (2). Hence every such map is bounded with bounded derivative on a fixed neighborhood of $\overline E$ in the finite plane, since the poles have positive distance from it. On a ray $z=te^{i\theta}$ for large $t$ we have
$$
              |F(z)-a|\le C/t,\qquad
              |(d/dt)F(z)|\le C/t^2.                            \tag{3}
$$
An empty reduction gives the original coordinate. Thus adjacent steps in a word cannot both give a large coordinate, and whenever an intermediate coordinate is large its remaining word reduces to the identity. No injectivity of the whole developed surface in the plane is needed. This proves precisely the bounded-prefix and final-ray coordinate estimates used in the disk proof, including (D5).

## 2. Continuing the zero arcs

We detail the application of the disk proof since the two-copy surface now permits overlapping images. Use its two real quadratures of the total field and its base points $b,\bar b$ in the two coordinates. On the original copy use the single layer over the **whole** $C^2$ wall. The bounds on the original traces in Section 2 of the disk proof apply up to that wall. Indeed logarithms on a fixed compact-range path of length $L$ have argument cost $O(1+L)$ by comparing with a fixed point inside each component and a final interior normal segment. The real logarithmic singularity is uniformly integrable along the $C^2$ wall. Thus the traces cost $C(1+L)$ on prefixes, and the scattered parts cost $C(1+L)e^{C\sqrt t}$ on the final physical ray by the Hankel series. At ordinary wall limits the first derivatives are continuous on each fixed path determination by the [Cauchy integral argument](../scratchpad2/finite-wall-free-characteristic.md).

Across an open join analytic Dirichlet regularity gives local continuation. At the first crossing the zero identity on the complexified circle holds on the germ since the arc has positive length. In the two opposite coordinate planes it reads $U(z,\bar c_j+r_j^2/(z-c_j))=0$, interchanging and conjugating the constants if needed. To continue a first trace use this identity in the characteristic formula (D3). The opposite path follows the conjugate physical prefix up to the crossing and follows the circle map of the rest of the developed path thereafter. On the opposite copy this last part is represented by the same points of the original exterior, exchanging the two sides. It therefore has one fewer crossing, including when some later crossing uses a different arc on the same circle. Every pole is excluded by (2) or by the empty reduction. The resulting integral equation for the first trace is of the second kind with integrals along the path up to the evaluation point. Ordered iteration as in Section 2 of the disk proof continues it, by induction on crossings. This procedure keeps the whole path, including its initial determination. It never equates two values merely because their plane coordinates coincide. It works on a neighborhood of each compact path by taking crossing charts at the open joins. Monodromy on the universal covers and (D3) now give a holomorphic pair on the product.

Here are the remaining estimates from the disk proof and the hypotheses for their use.

* The length of **every** intermediate prefix in the developed coordinates is at most $C\exp(C(1+l))$ by (2) and Section 1, since the same physical paths are used before developing. Together with the linear bound on crossings, the integral equation gives (D4), namely the prefix bound $\exp(\exp(C(1+l)))$. Differentiation gives continuous first derivatives along fixed ordinary boundary charts, just as for (D4).
* On the final ray each intermediate coordinate is either the original large one or satisfies (3). Thus the integral operators (D6) satisfy the weighted estimates (D7)–(D10). In particular two consecutive inverse maps cancel **in the homogeneous operators only**, by equality of the coordinates and the bases two steps apart. This works for different arcs on the same circle, since these operators use only the final ray. The history terms stay in the error. After reduction, a large coordinate has the original incident term exactly. For a bounded coordinate there is one large-to-bounded transfer followed by bounded-to-bounded transfers. On a fixed prefix and an incident sign with $\lambda=\Re\mu>0$ in the notation of (D8), the resulting trace is
$$
    A_0 e^{\mu t}+O(e^{\lambda t}/t+e^{\rho t}),
                 \qquad A_0\ne0,\quad 0<\rho<\lambda,               \tag{4}
$$
  by (D10) with the threshold below $\lambda$. The coefficient is nonzero because the first transfer multiplies the leading term by a nonzero exponential and each subsequent one changes its sign.
* Section 3 of the disk proof uses only (D3)–(D10), the path bounds and the harmonic majorant. It confines the angle in either end to a proper sector on each connected piece where that coordinate's Green function exceeds the other's by a sufficiently large harmonic majorant of $1+l(P)+l(Q)$. The final-ray coordinate there is the original coordinate of the end on $Y$. No identification of developed images is needed to choose it. That section also gives nontriviality of each first-component slice at a fixed opposite point up to ordinary boundary lifts, by taking the free variable to the original infinity.
* At an ordinary remaining boundary point the argument of Section 4 of the disk proof applies. The finitely many successive maps along any fixed path extend with nonzero derivative at the point by (2). The original wall has no analytic subarc there. Equations (D14)–(D17) use a local physical patch, a fixed finite sequence of circle maps, and a free opposite lift. In particular (D15) holds separately for each adjacent pair because the crossing identity held as a germ. The argument allowing a holomorphic error in the first trace accounts for arbitrary winding in the initial exterior. It excludes a joint zero path with one ordinary boundary limit and one free limit. It imposes no relation between the positions of the physical and the developed walls.

For clarity, apply these conclusions to any real analytic arc of zeros on a diagonal lift, where the two points are conjugate lifts. This includes the original exterior and also a reflected copy reached by continuation on conjugate paths. Complexify the arc, normalize its joint zero curve and use its universal covering disk as in Section 5 of the disk proof. There is such a disk since the two projections lift to the larger covering disks and are nonconstant. The two pullbacks of $g$ have zero radial limits almost everywhere. Indeed both projections have limits excluding the lifted endpoints almost everywhere. Two free limits contradict convergence in the normalization followed by a covering chart, and just one free limit was excluded above. On the positive excess above the harmonic majorant, the angular confinement allows the squared logarithm penalty of Section 5 of the disk proof. Explicitly subtract $\epsilon(\Re((\log\xi-i\theta_*)^2)+\pi^2)$ with the argument within $\pi$ of $\theta_*$ on the sector, take the positive part there and extend by zero. This is bounded subharmonic with zero radial limits almost everywhere. Letting $\epsilon\downarrow0$ and exchanging the variables bounds the difference of the Green functions by a harmonic function with $L^2$ density. The difference is therefore zero by its radial limits.

Local holomorphic primitives with real part $g$ in the two variables now differ by an imaginary constant, conjugating the second primitive. Thus the harmonic conjugate of $g$ is constant on the original diagonal arc. As in (D18) we have
$$
               \partial_\nu g=0\quad\text{on the zero arc}.        \tag{5}
$$
This is a local assertion on the chosen copy and also holds in any conformal or anticonformal coordinate for that copy. At a smooth real zero arc it suffices to apply it at regular points of a nontrivial real component, since its critical zeros are isolated locally.

## 3. Ruling out either material difference

Write $G$ for the unbounded common exterior. The two total fields agree there by Rellich uniqueness and continuation. If $D'$ is not contained in $D$, $E\setminus\overline G$ is bounded, open and nonempty. On its boundary lying in $E$ the field of $D$ vanishes on a local arc of $\partial D'$ by taking limits through $G$. Thus (5) applies. On the rest of its boundary either $g$ or its normal derivative vanishes away from the finitely many endpoints. Integrating the divergence of $g\nabla g$ forces zero energy, impossible since $g$ is nonconstant in the connected exterior. The finite-perimeter and endpoint cutoff justification in [Section 4 of that proof](straight-segments-and-nonanalytic-walls.md) applies since the same estimates hold at endpoints.

Hence $D'\subseteq D$. If they differ then an open patch of $\partial D$ is missing from $D'$ by a path to infinity in the connected exterior of $D'$. This patch cannot meet the open nonanalytic remainder since the competitor's analytic field would give an analytic zero subarc. Take a missing open circular subarc, with reflection $I_j$. Use just the neighboring copy in the plane,
$$
                  V=I_j(E).
$$
This is bounded since $c_j\in\operatorname{int}D$ and it has a puncture at $c_j$. Its other boundary consists of the images of the original $C^2$ walls. It has a full punctured neighborhood of $c_j$. In $V\setminus D'$ take the component $O$ bordering the missing subarc on the reflected side. It is nonempty by the local reflection chart. Along any path into $O$ starting through this subarc, the continuation on conjugate paths agrees on the physical diagonal with the field of $D'$ by analytic continuation from the original exterior. Here we use the actual continued solution, with no geometric odd reflection formula for a circular wall.

The puncture cannot be in $\overline O$. Otherwise there is an open cone at it in $O$ by the $C^2$ competitor boundary or absence of material locally. Take the image under $I_j$ of a final ray inside this cone, with fixed prefix through the subarc. Choose the ray and sign to have $\Re\mu>0$. The first coordinate in the reflected copy is bounded, so (4) forces exponential growth of the corresponding trace with the other coordinate fixed at its base. But the diagonal field and first derivatives stay bounded by regularity for $D'$. In (D3) differentiate in each coordinate, keeping the other fixed, and then evaluate on the diagonal path. The two partial derivatives there are bounded since they are linear combinations of the physical derivatives in the developed plane. All the kernel derivatives are bounded on the two paths, which have bounded developed coordinates and finite length. Hence the modulus of each trace derivative is bounded by a constant times one plus the sum of the two current trace moduli and their integrals in arc length, as in Section 5 of the disk proof. Integration and Gronwall bound both traces up to the puncture. This contradicts (4).

Finally use the harmonic function $g$ of the neighboring copy in the plane coordinate on $V$. The only possible puncture is now away from $\overline O$. Along the original images of all joins it has zero normal derivative, and along the remaining wall images it is zero. On $\partial O\cap V$ a local arc of the competitor is a zero arc for a fixed local continuation from $O$, so (5) gives zero normal derivative. The same energy argument, with endpoint estimates preserved by the regular circle map there, forces zero energy on $O$. This is impossible and proves the theorem.

## Checks and scope

The [finite checks](check_partial_circular_walls.py) test the reflection formula, the bounded-set test for (1), and cancellation of a repeated supporting circle. The [operator checks](check_many_disks_and_rough.py) are unchanged. The estimates for arbitrary compositions use (2), independently of the tests.

Allowing overlaps of developed images works because all continuations keep their lifts. The important restriction is the location of the images of infinity. The proof does not apply if those images accumulate on a free part of the exterior or the boundary. Nor does it treat arbitrary curved analytic arcs.
