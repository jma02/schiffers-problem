# Counting prescribed directions across different obstacles in dimension three and higher

Consider sound-soft scattering in $\mathbb R^n$, $n\ge3$, at fixed $k>0$. Obstacles are bounded solids with $C^2$ boundary and connected exterior. We allow finitely many components and use closed solids when taking complements. Write $U_D(d)$ for the total field of $D$ for the incident wave $e^{ikd\cdot x}$, $|d|=1$.

Suppose a pair of distinct obstacles $D,D'$ gives the same full complex far fields at two distinct directions in $P$. If $G$ is their unbounded common exterior, take a nonempty connected component $C$ of
$$
             (\mathbb R^n\setminus D)\setminus\overline G .
$$
Exchange the two obstacles if necessary. The two fields for $D$ belong to $H^1_0(C)$ upon restriction. In fact they vanish on the native wall and on the remainder of the boundary by taking limits of the equal fields from $G$. Truncating each real and imaginary part away from zero gives the zero trace even for rough $C$.

**Fix $C$ and allow $D,D'$ and $P$ all to change.** Let $V$ be the real Dirichlet eigenspace on $C$ at $k^2$ and $h=\dim_{\mathbb R} V$. We will only need $C$ to be nonempty, bounded, connected and open, contained in the exterior of $D$, with both restricted fields in $H^1_0(C)$. In particular the conclusions apply whenever these conditions hold, regardless of how the two zero walls were obtained. The signs in $P$ matter, including for opposite waves.

## 1. What follows for the directions

Assume that every connected component of $D$ is convex. There is **no convexity assumption on $D'$**. Set $s=n-1$. If each $D$ is itself convex, take $s=n$ instead.

There is a second setting with exactly the same conclusions. Take $D=K\cup A$, $D'=W\cup A$, $K\Subset W$ fixed, $C=\operatorname{int}(W)\setminus K$ the connected open gap with the walls omitted. Allow $A$ to vary outside and separated from $W$. Impose the convex component condition only on $A$, with $s=n$ if each $A$ has at most one component. The fixed central solids need no convexity. In both settings all counts and sizes can vary subject to the stated conditions.

**Theorem.** For any $t\le s$ of these experiments, with pairs $P_1,\ldots,P_t$,
$$
        h\ \ge\ 2\left|\bigcup_{i=1}^t P_i\right|.                           \tag{1}
$$
More precisely the span in $V$ of all their real and imaginary parts has **even** dimension. If $h\le 2s+1$, both conclusions hold for the **whole family at once**, with no restriction on its cardinality. In this range there is a well-defined linear map on the real span which sends each restricted real or imaginary part to the corresponding signed coordinate in a space of complex coefficient vectors as specified in Section 3. In particular different realizations of a direction do not need to have the same far field.

Here are consequences for just two experiments in any $n\ge3$.

* For $h\le7$ any two pairs have a direction in common. Moreover there is a nonzero complex combination of their common incident waves giving **the same complex total field on $C$ and the same scattered field near infinity** for the two different choices of $D$. If the pairs differ, the shared direction itself gives that equality.
* For $h\le5$ every experiment has the **same signed pair**, and for each of the two directions the complex totals agree on $C$ and near infinity across all the experiments.
* In dimension three, for a single convex $D$ in each experiment or a single convex auxiliary piece per experiment in the fixed gap setting, $h\le7$ permits at most three directions across the entire family. At $h=6,7$ with three directions, the total for each direction is independent on $C$ and near infinity of which experiment uses it. In fact the global real span then has dimension six and the coefficient map is injective.

**Test on one proposed comparison.** Center coordinates at the centroid of $C$. In the first setting let $\mathcal G$ be the orthogonal symmetries of $C$, with no symmetry required of $D$ or $D'$. In the second use common symmetries of $K,W$. A single matching pair $P$ requires
$$
       2|g_1P\cup\cdots\cup g_tP|\le h
             \qquad(g_i\in\mathcal G,\quad t\le s).                          \tag{2}
$$
For $h\le 2s+1$ put $T=\bigcup_{g\in\mathcal G}gP$. The eigenspace must contain two independent copies of the permutation action on $T$. This means there are $2|T|$ independent real eigenfunctions indexed by the directions in two lists, and each symmetry permutes each list as it permutes the directions.

For example, **central symmetry of $C$ in the first setting excludes every nonopposite prescribed pair when $h\le7$**. The same holds for centrally symmetric $K,W$ about the same center in the second setting, with arbitrarily many convex auxiliary pieces of arbitrary size and placement. For an involution interchanging the directions there must be at least two even and two odd eigenfunctions, even outside the range $h\le 2s+1$. For an involution fixing both directions there must be four even ones. For an involution fixing just one direction and moving the other, four even and two odd ones are needed. These last three tests use just the two experiments in that orbit.

## 2. Why these different exteriors permit comparison

The complement of a union of $t<n$ finite families of compact convex sets, disjoint within each family, is connected. The same holds for at most $n$ individual compact convex sets. Here are details to cover tangencies and degenerate intersections.

If there were a bounded complementary component, choose a point $x$ in it. Enlarge all pieces by a sufficiently small positive open neighborhood, retaining convexity and disjointness within each family, and still missing $x$. For $t<n$ the resulting open union has zero homology in every degree $j\ge t$, using real coefficients. For $t=1$ this follows by contractibility of each component. Add the last family to the first $t-1$. Their intersection is again a union of $t-1$ disjoint-within-family collections of open convex sets, by intersecting each earlier piece with each member of the last family. The Mayer–Vietoris sequence gives the assertion by induction since the intersection has zero homology in degree $j-1\ge t-1$. For $t$ individual convex sets the same induction with reduced homology gives vanishing for $j\ge t-1$ when $t\ge2$. Indeed the intersection at the step $t=2$ is empty or connected, and at later steps is a union of at most $t-1$ individual sets. These are the usual open-set sequences in [Hatcher, Algebraic Topology, Section 2.2](https://pi.math.cornell.edu/~hatcher/AT/ATpage.html).

In either case this gives zero in degree $n-1$. But a sufficiently fine cubical grid gives a cycle in the enlarged union enclosing $x$. Take all closed grid cubes meeting the original bounded component, orient them consistently and sum their boundaries, with $x$ off the grid faces. Each surviving face is within twice a cube diameter of the original union, since the adjacent cube misses the component. The cycle is nonzero in the homology of $\mathbb R^n\setminus\{x\}$, as all cubes except the one containing $x$ have boundaries null there, and that last boundary generates. This is a contradiction.

In the fixed gap setting we remove $K$ as well. This preserves a path from $C$ to infinity. In fact each component of $K$ has connected boundary by the connected exterior assumption and smoothness. A path can be detoured in its outer collar, separated from the auxiliary pieces. Thus in both settings the common fluid component containing $C$ reaches infinity.

## 3. Every real relation gives a complex relation

For the experiments under consideration, put
$$
       u_i(b_i)=\sum_{d\in P_i}b_{i,d} U_{D_i}(d),\qquad
       p(x)=\sum_i\sum_{d\in P_i} b_{i,d}e^{ikd\cdot x}
$$
for complex coefficients. Suppose $\sum_i\Re u_i(b_i)=0$ on $C$. For now $t\le s$. Continue the real equality to infinity by Section 2. Since the scattered fields decay, $\Re p$ tends to zero and is identically zero by averaging its square over expanding balls. The sum of scattered fields is outgoing and purely imaginary at large radii. It is also incoming, hence zero by Rellich's lemma. Therefore
$$
                  \sum_i u_i(b_i)=p\quad\text{on } C,\qquad
                  p|_C\in H^1_0(C).                                         \tag{3}
$$

We claim $p=0$. The real exponential sum $-ip$ is supported on at most $2n$ directions, so there are at most $n$ opposite pairs. If their representatives fail to span the space, there is a direction of constancy. The zero extension of the restriction to $C$ still has zero weak derivative in that direction by (3). Compact support forces it to vanish. Otherwise after an invertible affine change of variables the function is
$$
                         \sum_{j=1}^n a_j\cos y_j,\qquad a_j>0 .
$$
Every positive point has a path to infinity with values bounded below by a positive constant. Move each coordinate to a nearest maximum one at a time, then vary a coordinate with smallest coefficient. The sum of the others strictly exceeds that coefficient since $n\ge3$. There is an analogous negative path. Such a path starting inside $C$ is impossible even for a rough boundary. For example take a bounded connected open tube about a compact initial segment reaching outside $\overline C$, on which the function is bounded away from zero. Divide its zero extension from $C$ by the smooth nonzero function on this tube. The resulting $H^1$ function is the indicator of $C$ there. Its weak derivative vanishes by differentiating its square, yet it takes both values on open sets. This proves the claim.

Independence of distinct exponentials now gives
$$
            \sum_{i:\,d\in P_i}b_{i,d}=0\quad\text{for every }d,
           \qquad \sum_i u_i(b_i)=0\quad\text{on }C
                        \text{ and near infinity}.                           \tag{4}
$$
In particular the real kernel in the input coefficients is closed under multiplication by $i$. Thus the image of the real map $(b_i)\mapsto\sum_i\Re u_i(b_i)|_C$ has even real dimension. The rule sending this image to the vector of grouped complex coefficients on the left of (4) is well defined and onto, as a real-linear map. Concretely $\Re U_D(d)$ goes to the coordinate vector at $d$ and $\Im U_D(d)$ goes to $-i$ times that vector. This proves (1). In the two-experiment case the kernel has real dimension at least $8-h$. Each input pair by itself maps injectively. Consequently a nonzero kernel gives the common mixture asserted above, and a kernel of dimension at least three has complex dimension at least two and identifies both fields separately.

## 4. Passing to any number of experiments

Start with one experiment, contributing four dimensions. Repeatedly add an experiment whose span is not contained in the span so far. Each addition through $s$ experiments contributes at least two dimensions by evenness. Reaching $s$ would give at least $2s+2$, impossible if $h\le 2s+1$. Thus at most $s-1$ experiments span the entire family. The coefficient map on them works for each further experiment by applying (4) with just that one added. In fact a real relation expressing any one additional field in terms of the spanning experiments lifts to a complex relation on $C$ and near infinity by (4). Substitution proves (4) for every finite relation in the whole family.

Finally apply the results to the orbit under symmetries. Centering the coordinates multiplies each incident term by a constant phase, which is harmless. The coefficient map commutes with the symmetry actions by covariance of the scattering problem. On the orthogonal complement of its kernel within the span, using the real $L^2(C)$ inner product, it is an equivariant isomorphism onto the complex coefficient vectors regarded as a real space. The real and imaginary coordinate lists give the two copies. The same argument works for a subgroup with at most $s$ distinct transformed experiments, regardless of $h$.

**What worked.** The real dimension grows in steps of two because every real relation between experiments already gives a complex one. This permits comparison of an unlimited family even when its full union might disconnect the exterior. Unlike the [small auxiliary set theorem](one-possible-small-auxiliary-set.md), these direction tests impose no area or volume bound.

**Where this stops.** Equality for a common incident field does not identify the auxiliary material by this argument. With larger multiplicity the bound for small subfamilies persists but the spanning argument can run out of connected comparisons. In the plane even two families of disjoint disks may enclose a bounded fluid region.

[Finite checks](check_convex_arrangements.py) cover the counting, the involutions and the thresholds in Section 4.
