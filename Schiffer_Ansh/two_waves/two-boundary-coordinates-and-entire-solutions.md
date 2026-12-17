# Two boundary coordinates and entire solutions of the Helmholtz equation

Let $D$ be a bounded nonempty planar sound-soft obstacle with smooth boundary and connected exterior $E$. Prescribe $k>0$ and two distinct incident directions, possibly opposite. Throughout, $\Sigma$ is the set of points of $\partial E$ with no real analytic wall neighborhood, and a star on a set means complex conjugation. Use the column $V$ of four real quadratures complexified in $z=x_1+ix_2$, $w=x_1-ix_2$ on simultaneous determinations.

Write $\mathcal C$ for the union of projected joint zero curves in $E\times E^*$ over all determinations, without isolated zeros. Use $\mathcal C_p$ for just the components of the normalization carrying physical zero arcs, projected back down, following the [finite continuation proof](finitely-many-continuations-from-physical-arcs.md). In particular $\mathcal C_p$ includes the continuations from exposed rival arcs when both patterns agree.

**Theorem 1.** On $F=\overline{\mathcal C}$,
$$
                         z\in\Sigma\quad\Longleftrightarrow\quad
                         w\in\Sigma^*.                              \tag{1}
$$
There are no exceptions for isolated nonanalytic points. If $\Sigma\ne\varnothing$, approach to one of these sets along a sequence in $F$ forces approach to the other.

**Theorem 2.** Suppose the numbers of distinct first coordinates over fixed second coordinates in $\overline{\mathcal C_p}$ are not uniformly bounded. Then at some $a\in\Sigma$ the following hold.

* The Taylor series of the wall in tangent coordinates converges, giving a real analytic arc through $a$.
* Four linearly independent real solutions of $\Delta u+k^2u=0$ on the **entire plane** vanish on that arc. Their Taylor series at $a$ are precisely those of the four physical quadratures. Each has an entire extension in $(z,w)\in\mathbb C^2$, with
$$
        |u(z,\bar a)|\le C\exp(C\sqrt{|z-a|}),\qquad
        |u(a,w)|\le C\exp(C\sqrt{|w-\bar a|}).                     \tag{2}
$$

The same conclusion holds if the coordinates are interchanged. Thus unless the wall has such a nonanalytic point there is a **uniform finite bound in both directions**, even as both coordinates tend to the boundary. The normalized components carrying physical arcs then have finite total Euclidean area in the two complex coordinates.

For example, the uniform bound holds if every nonanalytic point has divergent wall Taylor series. Another sufficient condition is that at each nonanalytic point with convergent Taylor series the resulting arc lies on a real analytic Jordan curve bounding a domain on which the Dirichlet eigenspace at $k^2$ has dimension less than four. Different points may use different curves. This follows from the real analytic identity theorem along the curve and the independence of the restrictions to any open set.

## 1. Proof of (1)

Consider a pair $(a,b)\in F$ with $a\in\Sigma$, $b\notin\Sigma^*$. Sections 1–2 of the [pairing proof](pairing-at-the-nonanalytic-set.md) give a full second-coordinate disk about $b$ and a fixed determination carrying joint curves approaching the pair. This applies even if $\bar b$ lies on an analytic patch of the wall. In that case the integral surface can be displaced locally through that patch, since the physical fields extend there. The contour and finite-branch argument then takes place in the enlarged disk. In particular the reduction does not require a bounded sequence of winding numbers.

Apply the [analyticity theorem](analyticity-at-a-contact-with-one-free-coordinate.md). To detail the extension when $\bar b$ is an analytic wall point, Section 3 of the pairing proof already provides all its inputs through the finite first difference, using the enlarged disk. The subsequent all-order division and quadratic obstruction use only these expansions, $b-\bar a\ne0$ and the mixed equation. The two arc continuations in the analyticity theorem use the lower physical chart at $a$ and holomorphic evaluation near $b$, supplied by this same enlargement. No boundary condition on the displaced surface is used. Thus $a$ is analytic, a contradiction. Reflection gives (1). Compactness of $F$ by the [coordinate bound](one-wave-up-to-rough-walls.md) proves the assertion about sequences.

## 2. Unbounded counts force a flat axis

By the finite continuation proof the physical components are finite in number. They are covered by finitely many coordinate charts with a finite list of actual determinations per chart, including at both walls. Use smaller charts with closure inside the larger ones relative to the closed exteriors. At every limiting pair the corresponding column still vanishes for one of the listed determinations by continuity.

We recall why all required one-sided derivatives extend to the two walls in a fixed chart. Near a physical corner $(a,\bar a)$ the physical fields are smooth by boundary regularity, and the pure first-variable axis derivatives follow by integrating the mixed equation from the physical edge, as in (4) of the [smooth wall proof](one-branch-at-a-smooth-wall.md). Equivalently, the restrictions of $\partial_z^j V$ to the physical slice are the ordinary Wirtinger derivatives of the physical fields there. For a fixed $z$ in the fluid, transport them along the second-coordinate path using
$$
        \partial_w\partial_z^j V=-p\partial_z^{j-1}V,
                      \qquad p=k^2/4,\quad j\ge1 .                \tag{3}
$$
Start with continuity of $V$ on the closed product from the layer formula. Paths from $\bar z$ to the target can be taken through fixed nearby interior points, with uniformly bounded lengths, varying continuously up to the endpoints in the smooth one-sided charts. Choose their windings for the desired determination. Induction in (3) gives continuous pure $z$ derivatives, uniformly up to both walls. The same reasoning applies to $w$, and mixed derivatives follow from the equation. A real row or any fixed linear combination is allowed.

If at a pair $(a,b)$ on the closure some entry of $V(z,b)$ has a nonzero $j$-th derivative at $a$, there are at most $j$ distinct nearby $z$ zeros of that entry for every nearby $w$. For a wall point use a regular smooth conformal half-disk in the first variable, taking the first nonzero derivative, whose order is unchanged. For an interior point use a disk. On a smaller convex closed half-disk or disk the $j$-th derivative stays within half the modulus of its value at the center from that value, uniformly for $w$ close enough. The divided difference at $j+1$ distinct zeros would be zero. But it is the simplex integral of this derivative, with total mass $1/j!$, so cannot vanish. This formula holds up to the edge by approximation from inside. For $j=0$ there are no zeros.

Consequently, by finite covering, unbounded counts imply a pair and an actual determination for which
$$
                  \partial_z^j V(a,b)=0\quad(j=0,1,2,\ldots).       \tag{4}
$$
If $a$ is interior or an analytic wall point, (4) would give an identically vanishing coordinate line by ordinary continuation, displacing the layer at the analytic point if necessary. This is impossible by the coordinate-line argument of Section 1 of the finite continuation proof, valid also for the other fixed coordinate on a wall. Thus $a\in\Sigma$ and (1) gives $b\in\Sigma^*$. The axis $(z,b)$ here need not be on the physical lift.

## 3. From a flat axis to entire physical Taylor series

Represent the determination in (4) by continuing the physical lift at $a$ along a second-coordinate path from $\bar a$ to $b$ through the fluid except at the endpoints. Indeed each logarithmic change is a sum of the two coordinate windings around the corresponding obstacle component and can be realized in this coordinate alone. This includes a loop if $b=\bar a$. Reverse the path and let its length be $L$. With $I$ integration along it starting from $b$, (3)–(4) give at the physical end
$$
   \partial_z^j V(a,\bar a)=(-p)^j (I^j V(a,\cdot))(\bar a),\qquad
   |\partial_z^j V(a,\bar a)|\le C(pL)^j/j! .                     \tag{5}
$$
The estimate integrates over an ordered simplex of path parameters. The conjugate estimate holds for $\partial_w^j$ by reality on the physical slice. In particular the pure Taylor series have denominators at least $(j!)^2$ after division by the Taylor factorial. Summing gives (2), for example by bounding $\sum x^j/(j!)^2$ by $\exp(2\sqrt x)$.

For each row prescribe the two pure Taylor series as axes meeting at $(a,\bar a)$ and solve $U_{zw}=-pU$ by double integration. This gives an entire solution. On any closed bidisk the $l$-th iterated double integral is bounded by the initial supremum times $(pR_1 R_2)^l/(l!)^2$ for the two radii $R_1,R_2$. The mixed Taylor coefficients are those of the physical field by recursion. Real symmetry on the axes gives a real solution on the plane. Independence follows since no nonzero real combination of the physical quadratures vanishes to infinite order at the physical point, by [independence](two-prescribed-eigenspaces.md) and the finite physical order in the [matching-orders proof](matching-orders-at-a-wall.md).

Take tangent coordinates $(x,y)$ at $a$ with wall $y=\phi(x)$ and $\phi(0)=\phi'(0)=0$. For one real entire row $U$ let $h$ be the degree of its first nonzero homogeneous term. It is harmonic by the equation, and vanishes in the tangent direction by the Dirichlet trace. In two dimensions that directional zero is simple, by the sine and cosine formula for a homogeneous harmonic polynomial. Thus $x^{-h}U(x,xv)$ is analytic near $(0,0)$ with nonzero $v$ derivative there. The formal series $\phi(x)/x$ solves this equation by equality of the Taylor series with the physical field. The analytic implicit function theorem gives convergence. Every other entire row also vanishes on this analytic arc by its Taylor identity. This proves the two conclusions without asserting equality of $\phi$ with its Taylor sum.

Finally, a uniform bound $N$ on each fiber of the projected physical curves bounds the area counted on their normalization. Outside the discrete crossings and critical values, normalization introduces no multiplicity. The induced area in $\mathbb C^2$ is the sum of the pullbacks of plane area by the two coordinate projections. If both coordinate images lie in disks of radius $R$ the area formula gives at most $2N\pi R^2$. This proves Theorem 2.

**What worked.** The mixed equation transports the flat initial derivatives along a path of bounded length, producing the extra factorial in (5). The [checks](check_entire_boundary_data.py) verify the recursions and the tangent calculation. The partner bound concerns continuations starting from physical arcs. Statement (1) alone applies to all projected curves. Neither argument excludes every pair of simultaneous nonanalytic boundary limits.
