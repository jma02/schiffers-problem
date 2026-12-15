# One wave rules out a round gap with arbitrarily many round holes

Let $k>0$ in the plane. Consider a bounded sound-soft obstacle with $C^2$ boundary and connected exterior. Use a nonzero incident field
$$
                     p(x)=\sum_{j=1}^N a_j e^{ik d_j\cdot x}
$$
with distinct real unit directions and nonzero complex coefficients. In particular $N=1$ is allowed. Write $U$ for the total field.

**Theorem 1.** Let $W$ be a closed disk and let $D_1,\ldots,D_m$ be pairwise disjoint closed disks strictly inside $W$. The region
$$
               O=\operatorname{int} W\setminus\bigcup_{i=1}^m D_i
$$
cannot be in the physical exterior with $U=0$ on all of $\partial O$. Boundary values are taken from $O$. An arbitrary finite number of holes is allowed. No conditions are imposed on the obstacle elsewhere.

**Theorem 2.** Let $K$ be an arbitrary fixed compact sound-soft solid with $C^2$ boundary and connected exterior, or the empty set. Let $A,B$ be arbitrary finite unions of pairwise disjoint closed disks in the exterior of $K$, with no restriction between the two lists. Assume $K\cup A$ and $K\cup B$ are admissible obstacles. Then
$$
              u^\infty_{K\cup A}(\cdot,p)=u^\infty_{K\cup B}(\cdot,p)
                          \quad\Longrightarrow\quad A=B .                   \tag{1}
$$
In particular this tests a single pair at any frequency, even when neither scatterer is a disk array. We need only one of two prescribed directions. The arbitrary material must be common to both obstacles.

The analytic issue in Theorem 1 is that the infinite point of the physical coordinate may be an accumulation point of the reflected circles. In this case the proof compares two paths to one nearby **finite** point. The possibly different values after a loop have estimates along further paths even outside the region where all the original fields are known to continue.

## 1. A trace on a circular region

Suppose the field in Theorem 1 exists. Use the independent coordinates $z=x_1+i x_2$, $w=x_1-i x_2$, and put $\kappa=k^2/4$. Then $U_{zw}=-\kappa U$. Fix $b\in O$. For the two characteristic traces use the same geometric plane by writing
$$
              F_+(z)=U(z,\bar b),\qquad
              F_-(z)=\overline{U(b,\bar z)} .                               \tag{2}
$$
Throughout, a path in this plane means its conjugate for the actual second coordinate. Both traces are initially holomorphic near $b$.

The field is analytic through all the circles from the side of $O$. One may use the [annulus continuation formula, Section 3](continuation-through-a-ring-of-balls.md) at the inner boundaries and its reversed version at the outer one. In log radius about a circle, the fundamental radial solution of order $\ell$ with data $(0,1)$ grows like $\sinh(\ell s)/\ell$ to leading order at each fixed $s\ne0$ in a short interval on either side. Thus the same argument with the supplied side at negative $s$ works at the outer boundary. Only an arbitrarily small collar is needed.

Both traces continue along every path in the physical exterior, and through these collars on paths from $O$. Indeed physical Green layers give kernels with squared distance $(z-a)(w-\bar a)$ to a source $a$. For the collars one can also use the Green formula on a slightly larger circular region with its boundaries in the analytic extension. Continuing a logarithm permits continuation of each kernel, by the [order-zero Bessel series](https://dlmf.nist.gov/10.8). After a closed path in $O$ the difference of the continued germ and the initial one is entire in its variable and bounded by $C\exp(C\sqrt{1+|z|})$, also for its first derivative. Each changed logarithm contributes an integral of the entire regular Bessel series or a layer derivative, with fixed winding numbers. We will use this fact for loops inside the circular region only.

At physical infinity choose a ray on which a single incident exponent in $F_+$ has strictly largest real part with positive growth. This is possible on an open interval of ray angles by taking the maximizing direction of any one term. In complex notation the $z$ coefficients are $ik\bar d_j/2$ and have equal modulus. On a physical access path with such a final ray $z=\xi s$, $|\xi|=1$, the derivative of $F_+$ along the ray has positive exponential rate:
$$
       \lim_{s\to\infty}s^{-1}\log |(d/ds)F_+(\xi s)|>0 .                    \tag{3}
$$
The scattered part and its derivative are $O(\exp(C\sqrt s))$ there by the outgoing Green layers for the actual obstacle. The fixed coordinate gives a nonzero factor on every incident exponential.

## 2. Reflection along paths and estimates at their ends

For each boundary circle of center $c_i$ and radius $a_i$, including the outer circle indexed by zero, write
$$
       I_i(z)=c_i+\frac{a_i^2}{\bar z-\bar c_i}.
$$
Fix a path $\beta_i$ from $b$ to the circle, in $O$ except at the end. With $*$ denoting concatenation and inverse on paths denoting reversal, define
$$
 L_i=\beta_i*(I_i\beta_i^{-1}),\qquad
                  \mathcal R_i\gamma=L_i*(I_i\gamma).                       \tag{4}
$$
The latter starts at $b$ when $\gamma$ starts at $b$.

We recall how to use the [circular reflection identity](common-disks-and-meromorphic-gaps.md) and give the growth and loop details needed here. On the circle the complexified zero says $U(X,Y)=0$ with
$$
                        Y=\bar c_i+a_i^2/(X-c_i).
$$
For $J(v)=\sum_{l\ge0}(-\kappa v)^l/(l!)^2$ the formula for the left side is
$$
\begin{aligned}
 U(b,\bar b)J((X-b)(Y-\bar b))
 &+\int_b^X J((X-u)(Y-\bar b))\,dU(u,\bar b)\\
 &+\int_{\bar b}^Y J((X-b)(Y-v))\,dU(b,v).
\end{aligned}                                                               \tag{5}
$$
It follows by checking both traces and the mixed equation. Carry both coordinates from the base to the circle by the physical access. Let the first then follow $\beta_i^{-1}*\gamma$ and the second follow its image under the displayed fractional linear map. On the first coordinate the initial access cancels, and on the second the geometric path is exactly (4). Differentiating the identity along the paired paths gives a Volterra equation of the second kind for the unknown trace derivative, since $J(0)=1$. Bounded kernels on compact histories give a convergent iteration with factorial bounds, locally holomorphic at every endpoint by solving on a short final disk. Thus continuation on $\gamma$ implies continuation of the other trace on $\mathcal R_i\gamma$, provided neither coordinate meets infinity. The signs can be exchanged, by conjugating the equation for the physical conjugate field. One can start at any point on the circle reached through $O$.

For clarity call a trace derivative on a final path $z=M(s)$ of **zero exponential rate** if it is bounded by $C_\epsilon e^{\epsilon s}$ for every $\epsilon>0$ along sufficiently large real $s$. The derivative is with respect to $s$ and $M$ is any nonconstant fractional linear function, including an affine one. Constant changes of scale of $s$ and factors bounded by a polynomial do not affect this property. We need two consequences of (5).

* On paired final paths related by a circle inversion, the two derivatives have zero exponential rate together.
* For two different finite histories followed by the same paired paths, the **differences** of the derivatives also have this equivalence. Moreover the difference equation can be continued by itself wherever the input difference continues and the two coordinates stay finite.

To check these statements, subtract histories for the second assertion before differentiating. All terms over the fixed prefixes in (5) are entire in the two endpoints, with derivatives of zero exponential rate along the paired tails. Indeed at most one coordinate tends to infinity, with at most linear growth, so the $J$ arguments are $O(s)$ on those prefixes. If both endpoints are finite, the remaining differentiated kernels on $S\le u\le s$ are $O(s^{-2})$ because both endpoint derivatives are $O(s^{-2})$. Their integral operators have small norm on a late tail with the weight $e^{-\epsilon s}$.

If one coordinate goes to infinity it is affine in $s$, say $a s+a_0$, and the other is $b_0+O(1/s)$ with derivative $O(s^{-2})$. Subtract the constant anchors in (5). The estimates for [the two edge operators, Section 3](one-wave-at-every-circular-crossing.md) apply with $\lambda=\epsilon$ in the weight. The constant offset in the affine coordinate cancels from its differences and makes only a vanishing kernel perturbation on the other side. In brief, one operator approaches the identity in the weighted norm and the other approaches the identity plus convolution with $v\mapsto A J'(Av)$ for a constant $A$. The latter has inverse with $A$ replaced by $-A$, since their Laplace multipliers are $e^{-\kappa A/l}$ and $e^{\kappa A/l}$. The kernel errors tend to zero in norm by domination by a polynomial times $\exp(C\sqrt v-\epsilon v)$ in the lag $v$. Inversion on a late tail works for each $\epsilon>0$. The uniqueness of the Volterra solution on every finite segment identifies it with the continuation. This proves both statements. In particular the second does not require the two separate inputs to exist on an extension of the path when their difference does.

## 3. Where finite paths can be reflected

On the sphere take the disjoint closed disks consisting of the $m$ inner disks and the **outside** of $W$ including infinity. In this section disk means one of these spherical disks. Let $g$ run through all finite words of the inversions, including the identity, reducing equal successive letters by cancellation. The images of $\overline O$ are the closed tiles. Their interiors are disjoint and adjacent tiles meet on their common circle. The tile adjacency graph is a tree. The points missed by the tiles form a compact totally disconnected set $\Lambda$.

Here are details. Send a point of $O$ to infinity by a fractional linear change of coordinate for this geometric argument only. The disks become ordinary disjoint bounded closed disks, and the conjugated circle inversions are inversions in their images. Each inversion exchanges the two sides of its circle and contracts Euclidean distances on each other disk by a common factor strictly less than one. This follows from the distance formula for inversion and positive separation. At depth $l$ the remaining closed disks are the images of a last disk under the first $l-1$ letters of reduced words of length $l$. They are disjoint and shrink uniformly. Infinite addresses thus give the compact set $\Lambda$ described above, with unique addresses. The tree and local finiteness off $\Lambda$ follow by the same construction. All statements transfer back to the original coordinates. In particular $\Lambda$ and
$$
                              P=\{g(\infty)\}
$$
are invariant under each inversion. If $\infty\notin\Lambda$, $P$ is locally finite off $\Lambda$, allowing also points on seams. If $\infty\in\Lambda$, then $P\subset\Lambda$.

Choose $b$ and the accesses in the root avoiding $P$. Both traces continue along any path in the complement of $\Lambda\cup P$. Indeed for a path crossing a first circle, pair the remaining path with its inverse in that circle. The paired path back in the root has one fewer crossing. Use (5) from the first crossing with the true physical germ on the circle and solve for the desired trace. More explicitly the known path follows the original prefix in the root and then the inverted suffix, so induction applies. The same argument handles backtracking. The paths can be treated in finitely many tile charts by compactness, with the seam charts obtained from (5) on short paths through the circle. In particular tangencies can be handled by subdivision in these charts. This is continuation along paths, without any assumption of single valuedness.

If $\infty\notin\Lambda$, take a physical path from $b$ to infinity with a terminal ray as in (3), avoiding $\Lambda\cup P$ at finite points. Such paths exist. A compact totally disconnected planar set does not block paths in any open connected region between points off that set. For example partition the set into finitely many disjoint compact pieces of diameter less than the clearance of an initial polygonal path, enclose the pieces separately in finite unions of small grid squares, and detour around the filled connected clusters that meet the path. Each cluster has small diameter, and the outer detours can be made with a positive margin. Take the diameter also smaller than the distances of the endpoints to the deleted set. This argument works in a bounded chart for the compact part of the path. Here the additional isolated points have no accumulations off $\Lambda$. A sufficiently late ray lies in one tile by local finiteness at infinity and a choice of direction transverse to any seam there.

Reflect this path back into the root by the finite crossing induction. It has only finitely many crossings after choosing a piecewise smooth transverse compact prefix. Every transformed final path is fractional linear in $s$ or its conjugate along the real parameter. The final root path ends at a finite point of $\overline O$ and the root trace is regular there, including on its approached determination by the collar formula. Section 2 propagates zero exponential rate back to (3), impossible. This includes $m=0$.

## 4. When the reflected circles accumulate at infinity

Now $\infty\in\Lambda$. For two spherical disks the only infinite addresses alternate, so each point of $\Lambda$ is fixed by $I_0 I_1$. Fixing infinity means the centers coincide. In that concentric annulus expand in angular modes. Only finitely many modes occur, since each nonzero projection belongs to the finite-dimensional Dirichlet eigenspace on the annulus and distinct orders are orthogonal. Each radial solution continues for positive radius and decays at infinity by the fixed-order [Bessel asymptotics](https://dlmf.nist.gov/10.17). Thus the physical total decays at infinity by continuation in the connected exterior with the common center omitted. This contradicts the nonzero plane sum, for example by averaging its squared modulus on large balls.

Suppose there are at least three spherical disks. First we prove a fact about loops based at $b$ in the complement of $\Lambda$.

**Loop differences.** After any such loop, the difference of a trace and its initial germ continues along every path avoiding $P$, and its derivative has zero exponential rate on every fractional linear tail avoiding $P$ at finite parameter values. This includes tails meeting $\Lambda\setminus P$.

In this assertion the derivative on the tail can be used instead of the trace throughout. Continuation of a derivative gives continuation of the primitive by integration. Loops with the property for both signs form a subgroup. For a concatenation, continue the first difference along the second loop and add the second difference. For the inverse, continue the original difference along the reverse loop and change sign. Root loops have the property by the Green formula in Section 1.

If a loop $\gamma$ has the property then so does
$$
                        L_i*(I_i\gamma)*L_i^{-1}.                           \tag{7}
$$
In (5) compare the history with the input loop $\gamma$ to the one with a constant input path. The two output histories at $I_i(b)$ are $L_i*(I_i\gamma)$ and $L_i$. To continue their difference along any further path avoiding $P$, the corresponding input difference is available along its inverse image because $P$ is invariant. The second assertion of Section 2 continues the difference alone and transfers the rate bound on every final fractional linear tail. Returning on $L_i^{-1}$ proves (7), with signs exchanged. These paths avoid $P$ since all the tile paths miss $\Lambda$.

Every loop off $\Lambda$ has compact image in a finite subtree of tiles with collars. The fundamental group there is generated by the loops in individual tiles transported from their bases, by attaching successive leaves along connected collars. The base paths can be taken to be the successive images of the paths $L_i$ along the word for a tile. Hence the transported generators are obtained from root loops by repeated (7). Homotopic paths give the same germs by analytic continuation off $\Lambda$. This proves the loop assertion. In particular two paths in the complement of $\Lambda$ from $b$ to the same point give a difference with this property there, by returning on the second path and then retracing it.

**A finite image near infinity.** There is a finite word $g$ with $g(\infty)\ne\infty$ arbitrarily close to infinity on the sphere. Indeed take a long prefix of the infinite address of infinity. Append a letter different from both the last letter and the next address letter. If needed append one more letter different from the preceding one and the first address letter. This is possible with three or more disks. Acting by this word on infinity concatenates the word and the original address without cancellation. It changes the address, but leaves the long prefix unchanged.

Take such a word with $g(\infty)$ in the physical fluid far outside the obstacle. Choose a ray of (3) missing $P$ for finite positive parameters, possible since $P$ is countable. It can be chosen to contain a point $z_0$ outside $\Lambda$ sufficiently far out that the whole image of the remaining ray under $g$ lies in a small fluid disk around $g(\infty)$. Indeed in any sufficiently distant open sector there is a ball outside the closed totally disconnected set $\Lambda$, and an open interval of directions hitting the ball.

Reach $z_0$ from $b$ in the physical fluid off $\Lambda$ by the path construction of Section 3. Then follow the ray. The physical continuation has (3) even if the ray itself meets $\Lambda$. Apply (4) successively in the order of action of the letters of $g$. Every finite part of the resulting path has continuation by (5), since the starting path and its transformed copies avoid $P$. One obtains one of the traces on a path to $g(z_0)$ off $\Lambda$, followed by the fractional linear tail $g(\xi s)$. By the two-way estimate of Section 2 this continuation cannot have zero exponential rate.

On the other hand reach $g(z_0)$ by a physical path off $\Lambda$ from $b$, and take the same tail in the small fluid disk. That continuation is regular through $g(\infty)$ by the physical Green formula. The loop assertion shows that the difference continues along this tail with zero exponential rate. The tail was chosen to miss $P$, which is enough even when it meets the limit set. Hence the first continuation also has zero exponential rate. This contradiction finishes Theorem 1.

## 5. From a circular region to equality of the disk lists

Suppose the far fields agree in (1). Let $G$ be the unbounded component outside $A\cup B$. Removing $K$ leaves the part reached from infinity connected. Indeed each component of $K$ that lies in $G$ can be bypassed in a thin connected outer collar avoiding all disks. Thus equality of the totals from Rellich's lemma reaches every point of $\partial G$ from the fluid side, since the disks are separated from $K$.

At any meeting of two distinct boundary circles on $\partial G$ the real analytic germs of the totals extend across their own circles and agree by continuation from the open fluid. Distinct tangent zero circles are impossible. To see this take a nonzero real component of the field. Its first homogeneous term is harmonic, with simple angular zeros. After dividing by the corresponding radial power the implicit function theorem gives at most one zero arc in each tangent ray direction.

A transverse meeting is also impossible. We explain why [the single-plane-wave crossing proof](one-wave-at-every-circular-crossing.md) works for the finite sum $p$. The real and imaginary parts of the common total are independent. Otherwise after multiplication by a constant phase its imaginary part would vanish on the connected physical exterior of one obstacle with a disk wall. The imaginary part of the phased incident sum would then decay and vanish identically by averaging over expanding balls. The remaining scattered field would be real and outgoing, hence zero. The entire incident sum would vanish on a whole circle. Its restriction to the disk would have only finitely many angular orders by finite Dirichlet multiplicity. Those regular radial modes extend to all space and decay at infinity, impossible for $p$. This proves the independence needed for the local arithmetic restriction in the crossing proof.

Choose a ray on which a single incident term in the characteristic trace has strictly dominant positive real exponent, as in (3). The transfer of the leading coefficient in [equation (9) of the crossing proof](one-wave-at-every-circular-crossing.md) works also with a complex exponent $l$ of positive real part in the ray parameter. The inverse estimates use the weight with $\Re l$, and the transform uses $l$ itself by absolute convergence. Equivalently take the maximizing ray of the selected term and avoid finitely many poles on the compact access path. The other incident terms are exponentially smaller there. The same impossible algebraic phase in equation (11) follows. This excludes every transverse meeting on $\partial G$.

Every circle meeting $\partial G$ therefore lies in it in full. The intersection with $\partial G$ is relatively closed and is relatively open as well, since locally only this circle is present, counting identical copies once. These boundary circles enclose disjoint disks because $G$ is unbounded. Their connected outside is precisely $G$ by the absence of any further boundary there. Every remaining disk must lie in one of those disks and cannot touch its circle.

If the lists differ, some outer disk $W$ occurs in just one of the lists. Indeed a disk common to both cannot contain another from either list. On the opposite side all disks in $W$ are strictly inside, and the total field on that side vanishes on $\partial W$ by equality from $G$. It vanishes on the inner circles by its own boundary conditions. This is exactly the configuration excluded by Theorem 1. Hence (1) holds.

**What worked.** The two possible behaviors of infinity need different arguments. In a finite tile, reflection of the actual trace to the bounded original region suffices. At a limit point one reflects only finitely many times to another point of the physical exterior. The extra comparison of loop differences permits the tail to cross the limit set. Together with the crossing calculation this eliminates every change in a list of disk components, with arbitrary common material.

**Where this stops.** A region with a genuinely noncircular changing boundary has no such system of circle inversions in its physical coordinates. The assertion about $K$ requires it to be unchanged. No identification of an arbitrary change of shape is inferred.

[Checks](check_round_gap.py) test finite and infinite addresses, the choice of a nearby finite image and the inversion identities in both geometries.
