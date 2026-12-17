# Interior concentration at the fifth ball level

Use bounded sound-soft obstacles with $C^2$ boundaries and connected exteriors in $\mathbb R^n$, $n\ge3$. Both are contained in a ball of radius $R$. Write $B$ for the unit ball and $\alpha_n=\sqrt{\lambda_5(B)}$ as in [the opening theorem](one-opening-at-the-fifth-ball-eigenvalue.md).

**Theorem 1.** For each positive integer $m$ there is $\eta(n,m)>0$ such that if each obstacle is the union of at most $m$ star-shaped pieces, then **any two distinct incident directions chosen in advance**, including opposite directions, identify the obstacle within this class for
$$
                             kR\le\alpha_n+\eta(n,m).
$$
The pieces can overlap and can have unrelated centers. No uniform lower bound on a kernel radius, volume or separation is required. In fact, if only $D$ has the stated representation, every distinct matching obstacle in the ball must be contained in $D$. Thus for a strictly nested pair it suffices to bound the number of star-shaped pieces of just the smaller one. We use open obstacles and allow the pieces to cover their material up to sets of measure zero. In a piece with center $z$ we require $z+t(x-z)$ to belong to the material for every point $x$ of the piece and $0<t<1$. This holds in particular for the usual definition of star-shaped pieces contained in the open obstacle.

Here is a necessary condition with no such geometry assumption. Scale the enclosing ball to $B$, denote the frequencies by $\kappa_j=k_j R_j$ and let $L=\alpha_n^2$. Suppose distinct matching pairs exist with $\kappa_j\to\alpha_n$. For one obstacle $D_j$ of each pair, assume the other is not contained in $D_j$, interchanging them if needed. Let $\Omega_j$ be a nonempty connected component of the exterior of $D_j$ minus the closure of the unbounded common exterior. It exists by the open material difference and is unique on this side for large $j$ by [equation (2) of the opening theorem](one-opening-at-the-fifth-ball-eigenvalue.md).

For a relatively closed set $S\subset B$ use the following precise condition:
$$
 \begin{gathered}
 \text{For every compact }C\subset B\setminus S
 \text{ there exist } h_j\in H^1_0(B)\text{ with}\\
 0\le h_j\le1,\qquad
 h_j=1\text{ a.e. on }C\setminus\Omega_j,\qquad
                      \|h_j\|_{H^1(B)}\longrightarrow0 .             \tag{1}
 \end{gathered}
$$
Below we prove in addition that every smooth function supported compactly in $B\setminus S$ can be approximated strongly in $H^1_0(B)$ by functions of $H^1_0(\Omega_j)$. This extra assertion includes any internal cuts of zero volume. In particular (1) controls the material of $D_j$.

**Theorem 2.** Pass to a subsequence on which the first five eigenvalues of $\Omega_j$ converge. Let $p$ count their limits strictly below $L$.

* If $n\ge4$, then $p=1$ and (1) holds with $S=\varnothing$.
* If $n=3$, after further extraction there are only the following alternatives.

| $p$ | Set $S$ sufficient for (1) |
|---|---|
| $4$ | The empty set |
| $2$ | One plane through the origin |
| $1$ | The zero cone of a real nonzero traceless quadratic form |

In particular $p=3$ is impossible. For $p=4$ in dimension three and for $n\ge4$, every fixed Dirichlet eigenvalue of $\Omega_j$ tends to the corresponding ball eigenvalue. These statements allow a thin layer near $\partial B$. In fact the opening theorem shows that the much weaker bounded-energy condition with vanishing $L^2$ norm cannot hold for the material on any fixed open patch across that sphere.

## 1. Transporting a cutoff to the sphere

The proof of [the opening theorem](one-opening-at-the-fifth-ball-eigenvalue.md), Sections 1–2, gives unit functions $\phi_j\in H^1_0(\Omega_j)$ converging strongly in $H^1_0(B)$ to a nonzero ball eigenfunction $\phi$ at $L$. All extensions are by zero. This part of that proof uses no opening once the region on this side has been specified. In the open ball the zero set of $\phi$ is the zero set of a nonzero homogeneous polynomial $P$, linear for $n\ge4$ and a traceless quadratic for $n=3$. The radial factor has no internal zero.

Suppose the one-sided conclusion of Theorem 1 fails along a sequence with $\kappa_j\le\alpha_n+1/j$. The five-mode bound gives $\kappa_j\to\alpha_n$. Let the centers of the at most $m$ pieces of $D_j$ be $z_{ij}$, repeating centers if necessary. Pass to $z_{ij}\to z_i\in\overline B$. For each $i$ the affine image of the sphere by $x\mapsto (x+z_i)/2$ cannot be contained in $\{P=0\}$. Indeed the directions from zero to this translated sphere contain a nonempty open set and $P$ is homogeneous. The zero set on the original sphere thus has empty interior by analyticity. Choose one point $x_*$ of the sphere outside all these finitely many zero sets and different from all $z_i$. All midpoints $(x_*+z_i)/2$ lie strictly inside $B$.

There is a fixed open ball $P_*$ about $x_*$ such that for large $j$ every map $T_{ij}x=(x+z_{ij})/2$ sends $P_*$ to a compact subset of $B$ where $|\phi|\ge c>0$. On the material $\phi_j=0$ almost everywhere. The functions
$$
              h_j(x)=\max_i \min\{1,c^{-1}|(\phi_j-\phi)(T_{ij}x)|\}
                      \quad(x\in P_*)
$$
equal one almost everywhere on $D_j\cap P_*$ by the midpoint property. Null sets pull back to null sets under each invertible affine map. The $H^1$ norm tends to zero by strong convergence, change of variables and the fixed number of pieces. This contradicts [Theorem 2 of the opening proof](one-opening-at-the-fifth-ball-eigenvalue.md). It proves Theorem 1. Only the midpoint property was needed.

## 2. How many ball modes are forced?

Let $l$ be the number of ball eigenvalues strictly below $L$. Thus $l=4$ in three dimensions and $l=1$ for $n\ge4$. By domain monotonicity $p\le l$. In three dimensions the ground mode stays strictly below $L$ in the limit by Section 2 of the opening proof. For now in higher dimensions allow $p=0$.

For all large $j$ the first $p$ eigenvalues are strictly below $\kappa_j^2$. The four independent physical modes at $\kappa_j^2$ therefore give a subspace of dimension $p+4$ together with these lower modes. Its intersection with the orthogonal complement of the $l$ lower **ball** modes has dimension at least $p+4-l$. Every unit vector there has energy in $[L,\kappa_j^2]$. Take $p+4-l$ orthonormal choices. By compactness and the energy squeeze, after extraction they converge strongly in $H^1_0(B)$ to orthonormal ball eigenfunctions at $L$. Denote these functions by $\phi_i$ and their approximants in $H^1_0(\Omega_j)$ by $\phi_{ij}$.

Where these limiting functions have no common zero we get (1) directly. On a compact set of this kind $\sum_i|\phi_i|\ge c>0$. Take
$$
                     h_j=\min\{1,c^{-1}\sum_i|\phi_{ij}-\phi_i|\}.
$$
To approximate a smooth function $f$ supported there, treat the two signs separately. If $0\le f\le M\sum_i|\phi_i|$, use
$$
              \left(f-M\sum_i|\phi_{ij}-\phi_i|\right)_+ .          \tag{2}
$$
It converges strongly in $H^1$ and is bounded by $M\sum_i|\phi_{ij}|$. To check membership in $H^1_0(\Omega_j)$ for fixed $j$, take minima with nonnegative compactly supported approximants of that last bound and use continuity of the lattice operations in $H^1$.

If the common zeros outside a relatively closed $S$ are contained in finitely many linear subspaces of codimension at least two, they may be ignored. Use the logarithmic cutoff of Section 2 of the opening proof in two transverse variables for each such subspace, choosing a containing subspace of codimension two when necessary. The cutoff tends to one in $H^1(B)$ and vanishes in a neighborhood of those exceptional sets. Products with a smooth test supported away from $S$ are then approximable by (2), followed by a diagonal choice. For (1), add a compactly supported cutoff equal to one near the exceptional sets on $C$, of arbitrarily small $H^1$ norm, to the cutoff for the remaining compact set. Clip at one and use a diagonal choice again.

For $n\ge4$ there are at least three independent linear polynomials and their common zeros have codimension at least three. Hence one may take $S=\varnothing$. Whenever $S$ is empty, the approximation just proved yields convergence of every fixed eigenvalue: approximate a finite trial basis first by smooth functions compactly supported in $B$, then by (2) with the indicated cutoffs. The resulting upper bounds by min–max, together with domain monotonicity, give convergence. In particular $p=l=1$ for $n\ge4$.

## 3. The three-dimensional alternatives

In this case there are at least $p$ independent traceless quadratics as in Section 2. For $p=1$ the zero cone of the first suffices. For $p\ge2$ consider their common zeros.

If the first quadratic has rank three, a real invertible linear transformation and a change of sign reduce its zero equation to $x_1^2+x_2^2=x_3^2$. All nonzero lines in the cone have representatives $(\cos t,\sin t,1)$. The restriction of a second quadratic to this circle is a trigonometric polynomial of degree at most two. If identically zero, comparison of its constant, first and second harmonics gives proportionality to the first quadratic, which is impossible. Thus only finitely many lines remain.

Otherwise the first quadratic has rank two since its trace is zero. Its zero set consists of two planes through the origin. On each, the other quadratics either vanish identically or leave only finitely many common lines. Two independent quadratics cannot vanish on both planes, since each would be divisible by both defining linear forms. Moreover, for a given plane the space of traceless quadratics vanishing identically on it has dimension two: it consists of $(a\cdot x)(b\cdot x)$ with $a$ a fixed normal and $a\cdot b=0$.

Consequently for $p\ge3$ we can take $S=\varnothing$, forcing $p=4$ by spectral convergence. For $p=2$ the same reasoning rules out the finite-lines case and leaves just one possible plane. This proves Theorem 2. $\square$

**What worked.** A single ball mode suffices to transfer the small interior cutoff to a boundary patch using finitely many midpoint maps. Several independent ball modes reduce the possible internal material further by restricting it to their common zero set except for sets of vanishing cutoff cost.

**Limits.** These are restrictions on sequences approaching the fifth level. They do not assert existence of any of the alternatives in the table. The midpoint proof does not cover an unbounded number of unrelated centers, or a larger star-shaped obstacle with an arbitrary strictly contained rival.

[Checks](check_interior_concentration.py) cover the midpoint maps, the dimension counts for quadratics and the codimension-two cutoff cost.
