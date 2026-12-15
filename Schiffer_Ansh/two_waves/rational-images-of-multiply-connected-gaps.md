# Noncircular regions with several holes from rational maps

Let $O$ be the interior of a disk with $m\ge2$ pairwise disjoint closed disks removed, all strictly inside the outer disk. Suppose a rational function $F$ is holomorphic and one-to-one with nonzero derivative on a neighborhood of $\overline O$. Write $C=F(O)$.

**Theorem.** Suppose either

* all poles of $F$ on the sphere are simple, or
* $F$ has just one pole on the sphere, of arbitrary order.

Then no total field for a nonzero finite sum of plane waves at any $k>0$ can vanish on $\partial C$ with $C$ in the fluid of an admissible planar sound-soft obstacle. We use bounded $C^2$ solids with connected exterior. Zero values are taken continuously from $C$.

In particular let $K$ consist of the closed holes of $C$ and let $W$ be the closure of $C$ with its holes filled. Allow any common auxiliary material $A$ separated from $W$ outside it, subject to admissibility. Then **each one** of two prescribed incident waves distinguishes
$$
                              K\cup A,\qquad W\cup A .
$$
Indeed Rellich uniqueness would give the required outer zero for the first total field, and the inner zeros are the Dirichlet condition. The result also applies when only one region of disagreement has this form.

For example, in the unit disk remove any finite number $m\ge2$ of disjoint closed disks strictly inside it and apply
$$
                  F(t)=t+\epsilon t^N,\qquad
                   N\ge2,\qquad 0<|\epsilon|<1/N .                         \tag{1}
$$
The derivative of the correction has modulus strictly less than one on a slightly larger disk, so the line segment integral proves injectivity there. All boundary curves are noncircular. A polynomial mapping a circle into a circle must, after centering the two circles, be a monomial. Otherwise the highest and lowest nonzero powers give a nonzero Fourier coefficient of the squared modulus. For (1) the centered polynomial has both a nonzero first derivative at each center and degree $N$. Even when one of the removed disks is centered at zero, so that reflected images can accumulate at the pole of this polynomial, the conclusion holds.

**More general pole condition.** Denote inversion in each of the $m+1$ parameter circles by $I_i$. An orbit is the set of images of a point by finite words in these inversions. It suffices that in each orbit containing poles of $F$,

1. all poles there have the same order $M$, which can depend on the orbit, and
2. if $M>1$ no two poles in that orbit are related by a single $I_i$.

A pole cannot be on a defining circle, so this includes one pole of arbitrary order.

## 1. Passing from one parameter to the reflected one

Suppose such a total field $U$ exists. Write $z=x_1+i x_2$, $w=x_1-i x_2$ as independent coordinates. Take a base $b\in O$, $F^\#(v)=\overline{F(\bar v)}$, and consider
$$
                       V(t,v)=U(F(t),F^\#(v)).
$$
We use the two traces with $v=\bar b$ and $t=b$, respectively, conjugating the argument and value of the second to record both paths in the same geometric parameter plane. They have the physical Green representations near the base. The field extends through each wall from $C$ by local analytic Dirichlet regularity, since the boundary curves are analytic. One may also use the [local Fourier continuation](finite-laurent-annulus-exclusion.md) in a thin parameter annulus around each circle. Green contours in a slightly enlarged region then give trace continuations on the original region and its collars. Each trace difference after a loop in $O$ is an entire function of its physical coordinate of growth $O(\exp(C_1\sqrt{1+|z|}))$ composed with the coordinate map, by the logarithmic Green formula.

The complexified zero identity on the circle of center $c_i$ and radius $a_i$ is $V(t,J_i(t))=0$ with
$$
           J_i(t)=\bar c_i+\frac{a_i^2}{t-c_i}
                         =\overline{I_i(t)} .
$$
Thus in the two path variables the coordinate functions at a reflection are
$$
                 B(t)=F(t),\qquad D(t)=F^\#(J_i(t)).                        \tag{2}
$$
The formula is read on the sphere, using a local chart at infinity. Derivatives of $B,D$ may vanish. The continuation and growth tools are [Sections 1–3 of the rational annulus proof](rational-maps-of-the-gap.md). We give the details of their use because the number of circles and the limit set have changed.

Let $P$ be the union of the orbits of the poles of $F$. Call a trace difference small if it continues on all paths off a **finite** subset of $P$ and near each deleted point $a$ obeys, on each determination over each bounded interval of lifted angles,
$$
         |f(t)|\le C_\epsilon\exp(\epsilon/r^M)\qquad(\epsilon>0),            \tag{3}
$$
where $r$ is the modulus of a local coordinate vanishing at $a$, and $M$ is its orbit order. This property is preserved under the inversions with conjugation, since they are local analytic or antianalytic changes of coordinates with nonzero derivative. In particular (3) holds for the original loop differences.

Here are the two operations on germs used in following a path.

* Change the fixed trace coordinate along a compact history. This introduces at most the poles of the varying map, and preserves (3), by the two-coordinate formula (6) of the rational annulus proof. Indeed the image length of a path to distance $r$ with a radial end and bounded turns is $O(1+r^{-M})$. In the other coordinate the length stays bounded. The cost is a polynomial times $\exp(C_2 r^{-M/2})$. Variation estimates for the given germ follow from (3) by Cauchy estimates on smaller disks and a slightly enlarged interval of angles.
* At the circle base, after changing the anchors to that point, transport a trace across the zero identity. In independent path parameters $s,t$ the equation is $V_{st}=-k^2 B'(s)D'(t)V/4$ in the new coordinates, with zero diagonal. The diagonal integral (5) of the rational annulus proof gives continuation of either trace from the other wherever $B,D$ are holomorphic. At a point in $P$ let their pole orders be $l_1,l_2$, taking zero for a regular value. Each is zero or $M$. If $l_1+l_2<2M$, the variation cost given in (4) there is at most a polynomial times $\exp(C_3 r^{-(l_1+l_2)/2})$, which preserves (3). If $l_1=l_2=M$, our hypothesis gives $M=1$. The two physical coordinates have the relation $X=cY+\delta(1/Y)$ with $c\ne0$ and $\delta$ holomorphic at zero. The equal simple pole estimate of Section 2 there gives (3) in either direction. This last step uses all bounded intervals of lifted angles, since a bound on just one ray would not suffice for that estimate.

These statements apply to an individual input having (3) near an endpoint, without requiring global smallness. They also show that each operation carries globally small differences to globally small differences. For precision about histories, after a loop in the varying coordinate, a change of the fixed anchor adds an extra compact history integral entire in the other physical coordinate with at most square-root exponential growth. For the diagonal operation both paired histories return to the circle base. The new local solution and the old one both vanish on the diagonal there. Subtracting, the input of their difference is the original trace difference plus the compact history term from the second coordinate. The output is obtained by the same diagonal operation and then subtracting the compact history term from the first coordinate. This is the loop calculation in [Section 3 of the annulus proof](rational-maps-of-the-gap.md). Consequently continuing the difference requires deleting at most its finite exceptional set, its reflected images and the finitely many poles in (2). The operations can be iterated a finite number of times without deleting the closure of the full orbit.

## 2. Finite reflection paths and loop differences

As in [Sections 2–4 of the circular region proof](a-round-gap-with-any-number-of-holes.md), the images of $\overline O$ under reduced words in the inversions form a tree of tiles, leaving a compact totally disconnected set $\Lambda$ of infinite addresses. The construction uses only the parameter circles. All circle seams miss $\Lambda$. Off $\Lambda$ the tiles are locally finite, and $P$ is locally finite there too, since the orbit of a pole outside $\Lambda$ is finite in each compact family of tiles. A point on a seam belongs to two adjacent tiles. Orbits of poles in $\Lambda$ stay in $\Lambda$.

Choose the base and the fixed circle access paths $\beta_i$ in $\overline O$ avoiding $P$, with only the final point on the chosen circle. Define
$$
              L_i=\beta_i*(I_i\beta_i^{-1}),\qquad
              \mathcal R_i\gamma=L_i*(I_i\gamma) .
$$
Here $*$ is path concatenation and the inverse on a path means reversal. Transport through the zero identity on a path from the circle following $\beta_i^{-1}*\gamma$ gives the opposite trace on $\mathcal R_i\gamma$. This is precisely (4) of the circular region proof, with (2) as the coordinate maps. In particular the operation is reversible on the two trace germs for the estimates in Section 1.

Both traces continue along paths off $\Lambda\cup P$ by induction on the number of seam crossings. At the first crossing use the physical germ on that circle and reflect the suffix, reducing the number of crossings by one. This works with backtracking and with a finite subdivision into seam charts. The initial portion in the original tile uses the physical access and can include loops there. A compact path off $\Lambda\cup P$ requires only finitely many charts.

The difference after any loop off $\Lambda\cup P$ is small in the sense of Section 1. To verify the topology here, use a finite subtree containing the loop, removing its finitely many points of $P$. Neighboring tiles are attached along connected collars with any deleted seam points removed. If a puncture lies **on** a seam, take both adjacent tiles in the subtree when the loop goes around it. Include a small loop about each such puncture among the generators. Each generator can be taken in one tile slightly enlarged across its seams, with the punctures removed. Indeed the overlaps of these enlarged tiles are connected punctured collars, and one applies the union theorem for fundamental groups successively along the tree. The enlarged root has analytic collar continuations, so its loop differences are small, including for a small loop about a deleted point in that collar. The transported generators in another enlarged tile are obtained by iterating
$$
                        \gamma\longmapsto L_i*(I_i\gamma)*L_i^{-1}.
$$
One may shrink the root collars once so that only adjacent tiles overlap after transport. Such collars exist by the positive gaps and reflection in each circle. Section 1 gives preservation of smallness under this operation. Addition of continued differences gives closure under products and inverses of loops. This proves the assertion, also for the difference between any two paths from the root base to the same point off $\Lambda\cup P$.

## 3. Following the plane wave to a pole

Lift a physical fluid path from $F(b)$ towards infinity by the inverse germ of $F$ at $b$. Take its final ray so one incident term in the first characteristic trace has strictly largest real exponent with positive growth. The path can avoid the finite critical values of the rational map, choosing a regular initial value as well. Away from these values the inverse branches lift every compact part of the path by the finite covering property of rational maps. The lift tends to a pole $a$ of order $M$, with a convergent expansion in the inverse $M$-th root of the physical coordinate. On its terminal arc the first trace has
$$
                       \liminf_{r\downarrow0} r^M\log|f(t)|>0              \tag{4}
$$
by the physical Green formula in the exterior. The scattered contribution at fixed second coordinate has at most square-root exponential growth in $|F(t)|$. We can vary the ray angle slightly in an open interval, retaining this property on the same local sheet.

We will use compact access paths in the open preimage of the physical fluid. On a compact part with endpoints outside $\Lambda\cup P$ one can detour around this compact totally disconnected set in that open preimage, as in [Section 3 of the circular proof](a-round-gap-with-any-number-of-holes.md). Such changes do not affect (4). They are physical paths after applying $F$, and the incoming exponential is single valued while the outgoing Green bound holds on each of these fixed histories.

**Pole in a finite tile.** Suppose $a\notin\Lambda$. The final arc can be taken within one tile near $a$, by local finiteness and choosing a nontangent terminal direction if $a$ is on a seam. There are no other nearby deleted points. Reach the terminal arc by a path avoiding $\Lambda\cup P$ with finitely many transverse crossings. Fold this path back into the root by the finite crossing induction in Section 2. The folded endpoint lies in the closed original region, with a regular trace there, including in a collar chart. Transport this regular terminal germ back through the finitely many reflections. Section 1 gives (3) at each stage at the corresponding orbit point. All needed bounded turns are allowed: the folded germ starts on a full neighborhood and at each step the two rational coordinates are holomorphic on a punctured neighborhood. The diagonal integral continues along every lifted turn there. Hence (3) holds on the actual terminal arc, contradicting (4).

**Pole in the limit set.** Suppose $a\in\Lambda$. There are at least three defining circles. Take a finite word $g$ such that $g(a)$ is distinct from but arbitrarily close to $a$. In the address of $a$ retain a long prefix, append a letter different from the last one and from the next address letter, and if needed append one more to prevent cancellation against the first letter of the address. Acting by this word gives the required distinct point. Take it so close that $g(a)$ is in a punctured neighborhood of $a$ containing no other pole and mapped by $F$ entirely into the physical exterior. Thus $F$ is regular in the sense of having finite holomorphic values near $g(a)$.

Choose a starting point $t_0$ on the late terminal arc outside $\Lambda\cup P$ so that its image under $g$ and the rest of the transformed arc lie in a small disk around $g(a)$ in this punctured neighborhood. We can choose the arc to miss $P$ except at the limiting endpoint, by avoiding the countably many ray directions of the nonzero finite values $F(P)$. The open sector of possible lifts contains a small ball disjoint from $\Lambda\cup P$ arbitrarily close to $a$, so this choice of $t_0$ is possible.

Reach $t_0$ from $b$ in the preimage of the physical exterior off $\Lambda\cup P$. Transform the path and its terminal arc by the successive $\mathcal R_i$ giving $g$. The transformed prefix lies off $\Lambda\cup P$. The trace along the rest exists by the individual diagonal operations, even if the arc meets $\Lambda$. Compare with another access to $g(t_0)$, first reaching $t_0$ as above and then joining to $g(t_0)$ in the punctured neighborhood off $\Lambda\cup P$. The second access has a regular physical continuation on the small disk through $g(a)$. On the transformed terminal arc the two traces differ by a small germ by Section 2. Indeed that difference continues away from just a finite subset of $P$, and the transformed arc misses $P$ until its endpoint.

It follows that the transformed trace has the full local bound (3) at $g(a)$ on every bounded turn. Transfer back along the finite sequence of paired identities by Section 1. At a late point on each terminal arc the identities are identities of germs. Their reverse transport therefore continues the preceding trace throughout a lifted punctured neighborhood, giving the full bound (3) with the same orbit order at every step. In particular it gives (3) at $a$ on the original arc, contrary to (4). This proves the theorem.

**What worked.** One can perform the circle reflections in the parameter plane even when the associated physical map is many-to-one away from the given region. Loop differences only need finitely many deleted points for each comparison. This allows a terminal path that approaches an accumulation of reflected boundaries.

**Where this stops.** The proof uses rational continuation of the map on the sphere. In particular it gives no replacement for that continuation when the map has a natural boundary. Multiple poles of different orders on one orbit and neighboring multiple poles are outside the general sufficient condition. For a region with just one hole the accumulation argument using three letters is unavailable. The earlier [rational annulus theorem](rational-maps-of-the-gap.md) gives separate cases there.

[Checks](check_rational_round_gap.py) verify examples of the pole conditions, the separated polynomial walls and a polynomial pole in the limit set.
