# Finding the largest possible obstacle by polynomial least squares

Let $D\subset\mathbb R^n$, $n\ge2$, be a bounded nonempty sound-soft obstacle with $C^2$ boundary and connected exterior $E$. It can be disconnected. Fix $k>0$ and two different prescribed directions $a,b$, possibly opposite. Form the real function
$$
                   h=|U_a|^2+|U_b|^2\quad\text{in }E
$$
from the two total fields of $D$. Choose $R$ so large that $\overline D\subset B_R$ and $h>0$ near $\{|x|\ge R\}$. Write $L=B_R\cap E$. Competitors have the same two full complex far fields as $D$.

For $m=0,1,\ldots$ compute
$$
    T_m=\min_{\deg P\le m}\int_L(1-\operatorname{div}(hP))^2\,dx ,   \tag{1}
$$
over real **vector polynomials** of total degree at most $m$. This replaces the choice of hyperplanes and weights in [the slice tests](current-balance-on-every-slice.md) by ordinary least squares.

* For every $m$, $T_m$ bounds the volume of the union of the parts of all competitors protruding outside $D$. Below a positive threshold it proves all competitors are contained in $D$.
* Adding $|D|$ to the limiting residual gives the volume of a set determined by the two far fields, independent of which matching obstacle supplies the fields in (1). The residual functions recover the extra region in $L^2$.
* Suppose at every joint zero, including on the native wall, at least one of the four real gradients is nonzero. Then the interior of the recovered closed set is the largest admissible obstacle with the two patterns. If $D$ is already largest under this hypothesis, a **finite** test proves it.

One needs the exterior fields of a reference candidate for (1). The test for being largest leaves open the possibility of a smaller competitor.

## 1. What the residual computes

Write $V=\{x\in E:h(x)>0\}$, let $V_\infty$ be its unbounded connected component and let $V_1,\ldots,V_s$ be its bounded connected components. Put $M=V_1\cup\cdots\cup V_s$. The far annulus gives a unique $V_\infty$ and $M\subset L$. Analyticity and nonvanishing near infinity imply that $\{h=0\}\cap E$ has measure zero.

Each $V_i$ supports the four real fields as independent Dirichlet eigenfunctions for $k^2$, by truncation away from zero and [the independence proof](two-prescribed-eigenspaces.md), also at opposite incidence. A sign-changing combination exists by taking one orthogonal to the positive first eigenfunction. Applying Faber–Krahn to the sign sets as in [the slice estimates](current-balance-on-every-slice.md) gives
$$
    |V_i|\ge v_n:=2|B_1|(j_{n/2-1,1}/k)^n ,
$$
where $j_{\nu,1}$ is the first positive zero of $J_\nu$. This proves finiteness.

**Theorem 1.** For any real $g\in L^2(L)$, let $r_m(g)=g-\operatorname{div}(hP_m)$ for a least-squares minimizer with target $g$ in place of $1$. Then
$$
   r_m(g)\longrightarrow
     \sum_{i=1}^s \mathbf1_{V_i}\frac{1}{|V_i|}\int_{V_i}g\,dx
                    \quad\text{in }L^2(L).                       \tag{2}
$$
In particular
$$
   T_m\downarrow |M|,\qquad
   \|r_m(1)-\mathbf1_M\|_{L^2(L)}^2=T_m-|M| .                      \tag{3}
$$

**Proof.** Let $Y$ be the closed linear span of $\operatorname{div}(hP)$ for polynomial vectors $P$ in the real Hilbert space $L^2(L)$. We show
$$
                      Y^\perp=\operatorname{span}
                             \{\mathbf1_{V_i}:1\le i\le s\}.       \tag{4}
$$
For each $i$ extend $h|_{V_i}$ by zero to all of space. This is $C^1$ and compactly supported. Indeed at every boundary point $p$ all four fields vanish and have bounded gradients on the fluid side, so $h(x)=O(|x-p|^2)$ there and $\nabla h(x)\to0$. At a native wall use a $C^1$ local extension of the fields in a boundary chart. Integration of the divergence on all of space gives zero on $V_i$, proving one inclusion.

Conversely suppose $q\perp Y$. We can use any global $C^1$ vector field in place of $P$ by simultaneous polynomial approximation of the values and first derivatives on $\overline B_R$. For example, cut off beyond a larger ball, convolve with a narrow Gaussian, and truncate the Taylor series of the resulting entire function on the fixed ball. Both $h$ and its gradient are bounded on $L$. Taking $P=X/h$ for smooth $X$ compactly supported in $V\cap L$, extending by zero, gives
$$
                              \int_L q\,\operatorname{div}X=0 .
$$
Thus $q$ is constant almost everywhere on each component of $V\cap L$. The portion $V_\infty\cap L$ is connected since any path going outside can be brought back into the full annulus just inside the sphere. Its constant is zero. Indeed take a smooth radial vector field supported near $\partial B_R$ with nonzero outward flux there and divide by $h$ on that annulus. The resulting test has nonzero integral of $\operatorname{div}(hP)$ on $V_\infty\cap L$ and vanishes on all other components. This proves (4). The vectors in (1) must be **free at the outer sphere**.

The polynomial images through degree $m$ are nested finite-dimensional spaces with dense union in $Y$. Their orthogonal projections converge strongly to the projection onto $Y$ by best approximation. Subtracting from $g$ proves (2). For $g=1$ the limit is $\mathbf1_M$, orthogonal to $r_m(1)-\mathbf1_M$ at every finite $m$. This gives (3).

Use columns $\partial_j(hx^\alpha)$, $|\alpha|\le m$, $1\le j\le n$. One solves the Gram equations with dependent columns allowed. The fitted function is unique. For target $1$ the right hand entries are $\int_{\partial B_R}h x^\alpha\nu_j\,dS$, since $h=0$ on $\partial D$. A single trial vector whose integral in (1) is rigorously bounded from above suffices for an exclusion test. No inversion of a nearly singular matrix has to be certified.

## 2. A set common to every matching obstacle

**Theorem 2.** The open set $V_\infty$ and hence its closed complement $F$ depend only on the two patterns and the fixed incident waves. Every matching obstacle has its closure in $F$ and
$$
         |F|=|D|+\lim_m T_m,\qquad
         \left|\bigcup_{D'}(D'\cap E)\right|\le T_m
                    \quad\text{for every }m .
$$
In particular define
$$
 \tau_n=
 \begin{cases}
     4\pi j_{0,1}^2/k^2,& n=2,\\
     v_n,& n\ge3 .
 \end{cases}                                                       \tag{5}
$$
If $T_m<\tau_n$ for some $m$, every competitor is contained in $D$.

**Proof.** Fix any competitor $D'$ and let $G$ be the unbounded component of the joint exterior. Rellich's lemma and unique continuation identify both total fields in $G$. A boundary point of $G$ in $E$ lies on the wall of $D'$ and has both fields of $D$ zero, by taking limits from $G$. Thus $V_\infty$ cannot leave $G$ along a path from infinity. The same argument interchanging the candidates shows that the two unbounded components of the respective nonzero sets coincide. This proves the invariance. The volume assertions follow from (3), since $F\cap E$ agrees with $M$ up to a null set.

If $D'$ protrudes, $D'\cap E$ contains an open ball and belongs to $E\setminus\overline G$. Any nonempty component of the latter has volume at least $\tau_n$ by the [four nodal domains theorem](four-nodal-domains.md) in the plane and the sign-set argument in Section 1 otherwise. All these components lie in $F\cap E$. Thus $T_m\ge\tau_n$ at every degree. Absence of a protrusion gives $D'\subset D$ by regular openness.

**Converse for comparing two candidates.** For each candidate put $b_m(D)=1$ on $\overline D$ and $b_m(D)=r_m(1)$ in $L$. Use the same sufficiently large $R$ for both, without assuming any agreement. Then
$$
 \begin{aligned}
   &\text{both full complex patterns agree}\\
   &\qquad\Longleftrightarrow\
        \lim_{m\to\infty}\|b_m(D)-b_m(D')\|_{L^2(B_R)}=0 .
 \end{aligned}
$$
In particular each candidate enters this criterion only through its material and the **sum of the two squared moduli** in its exterior.

Indeed $b_m(D)\to\mathbf1_F$ in $L^2(B_R)$ by (3). Only the reverse implication needs proof. Let $V_\infty'$ denote the analogous unbounded component for $D'$. The limit implies that $V_\infty$ and $V_\infty'$ agree up to measure zero, hence have the same closure by openness. Set
$$
                      Q=\operatorname{int}\overline{V_\infty}
                       =\operatorname{int}\overline{V_\infty'}.
$$
This open set is connected since it contains a connected dense subset. It contains all sufficiently distant points and is inside both exteriors by regular openness. Both pairs of total fields vanish on $\partial Q$. In fact a frontier point for $Q$ belongs to $\overline{V_\infty}$, so it lies on the native wall or in $E$. In $E$ a point with $h>0$ would have a connected neighborhood in $V$ meeting $V_\infty$, hence would be interior to $Q$. This proves the trace statement for $D$ and the other side is identical.

For clarity, no smoothness of $\partial Q$ is needed. For either wave the difference $w$ of total fields in $Q$ is outgoing, continuous to zero on the finite boundary and locally of finite energy up to it. For a real smooth compactly supported cutoff $\chi$, the product $\chi w$ belongs to $H^1_0(Q)$ by truncating its two real parts away from zero. Testing the Helmholtz equation with this product and taking imaginary parts gives
$$
                       \int_Q \operatorname{Im}(\bar w\nabla w)
                                      \cdot\nabla\chi\,dx=0 .
$$
Choose a radial cutoff equal to one out to a sphere containing the boundary. The imaginary flux across larger spheres is constant by Green's identity, hence zero by this formula. The outgoing asymptotic makes that flux $k$ times the squared far-field norm, up to a strictly positive normalization. Thus the far-field difference vanishes. This proves the converse including at irregular frontiers.

There is a shorter comparison when the two functions $h$ can be compared on a nonempty open subset of $G$. Equality there is also equivalent to agreement of the patterns. Indeed it continues throughout $G$ by real analyticity. For a unit vector $\theta$ with $1-\theta\cdot a$ and $1-\theta\cdot b$ positive and distinct, expand the difference of intensities at $x=r\theta$ and multiply by $r^{(n-1)/2}$. This gives
$$
   0=2\Re\sum_{d\in\{a,b\}}
           e^{ikr(1-\theta\cdot d)} c_{n,k}
           (u_D^\infty-u_{D'}^\infty)(\theta,d)+o(1),
$$
where $c_{n,k}\ne0$ accounts for the far-field normalization. Multiply by the negative exponential of either frequency and average on $R<r<2R$ as $R\to\infty$. Only the selected complex coefficient survives. Continuity fills in the omitted observation directions. This uses total-field intensities, including interference with the incident waves. The least-squares comparison instead uses only the limiting regions, discarding the size of $h$ wherever it is positive.

**Corollary.** If every connected material component of $D$ has volume **less than** $\tau_n$, the test $T_m<\tau_n$ proves full uniqueness for these two prescribed waves. There is no restriction on the sum of the component volumes or on the competitor.

Indeed, for $D'\subsetneq D$ the whole exterior of $D$ is the unbounded joint exterior. A nonempty component on the other side of the comparison lies in the exterior of $D'$ inside $D$, hence inside a single material component. This contradicts the same lower bound. More generally, once containment is known, any independent exclusion of proper contained competitors suffices.

## 3. When the test for being largest is exact

**Theorem 3.** Assume
$$
  |U_a|^2+|U_b|^2+|\nabla U_a|^2+|\nabla U_b|^2>0
                  \qquad\text{on }\overline E.                    \tag{6}
$$
Then $D_*=\operatorname{int} F$ is an admissible matching obstacle with $|D_*|=|F|$. Every matching obstacle is contained in $D_*$. The following are equivalent.

1. $D$ is the largest obstacle giving the two patterns.
2. $T_m<\tau_n$ for some finite degree $m$.
3. $\lim_m T_m=0$.

In particular under (6) and the component bound in the corollary, uniqueness at the prescribed pair is equivalent to the existence of a finite passing test. If uniqueness fails under these two assumptions, there is a strictly larger matching obstacle.

**Proof.** At the native wall the nonzero gradient in (6) belongs to at least one real field, is normal there and gives a collar with no common zero on the fluid side, by compactness. Consequently $Z=\{h=0\}\cap E$ is compact in $E$. At each $p\in Z$, one real field with nonzero gradient has zero set locally a regular analytic graph in a connected graph box. The other three fields restricted to that graph are real analytic. There are two possibilities.

* All three vanish identically on the graph. Locally $Z$ is exactly the graph.
* At least one restriction is nontrivial. Then $Z$ lies in the graph with empty relative interior there. The complement of $Z$ in the box is path connected. The two sides can be joined through a missing point of the graph and every other missing point has an open neighborhood in the complement.

The points of the first type form a relatively open and closed part of $Z$. Indeed in a box of the second type no open piece of a hypersurface can belong to $Z$, since such a piece would be open in the graph. Hence the first part is a compact embedded analytic hypersurface, possibly empty, with finitely many connected components by the local graphs and compactness. Each is disjoint from the others and from $\overline D$.

Consider the components of $E$ after removing just these whole hypersurfaces. Removing also the remaining points of $Z$ cannot disconnect any such component. For a path joining two points off $Z$, cover the path in the component by boxes of the second type and balls missing $Z$, subdivide it accordingly and choose intermediate points off $Z$ in successive open overlaps. Each piece then joins up inside the local complement. Thus $V_\infty$ is obtained from the unbounded region after removal of the whole hypersurfaces by deleting at most this residual closed set of empty interior.

By separation, the boundary of that unbounded region consists of disjoint whole boundary components of $D$ and whole analytic hypersurfaces of the first type. More explicitly, each connected compact embedded hypersurface in $\mathbb R^n$ separates a bounded inside from an unbounded outside. Among the finite collection comprising these hypersurfaces and the native boundary components, fill the outermost ones, discarding any surrounded by another. Their closed insides are pairwise disjoint, with connected common exterior, since paths can detour along their outer collars. That exterior is the unbounded region in question.

Consequently $D_*$ consists precisely of these open insides. The exceptional points of the second type in the unbounded region add no interior to $F$. At such a point every sufficiently small box meets $V_\infty$. In particular one must distinguish the closed set $F$ from the closure of its interior at those points. On $\partial D_*$ both fields vanish, and the exterior of $D_*$ is contained in $E$. Restricting the fields of $D$ to that exterior proves equality of both patterns by exterior uniqueness. Every matching open obstacle lies in $F$ and hence in $D_*$. Moreover $|D_*|=|F|$, since the residual part of $Z$ has measure zero.

Thus if $D$ is largest, (3) and Theorem 2 give $\lim T_m=0$. A zero limit gives a finite passing test since $\tau_n>0$, and Theorem 2 proves the last implication.

## 4. Exact checks and a limitation of finite degrees

In a planar model let $L$ be $1<|x|<3$, put $u=|x|^2$ and use
$$
                    h=(u-1)^2\big((u-4)^2+\delta^2\big).
$$
These polynomial models test (1)–(4) only. No Helmholtz solution is claimed. For $\delta=0$ the extra circle separates an annulus of area $3\pi$ from the outside. For every $\delta>0$ that annulus belongs to the unbounded component. Thus $T_m/\pi$ tends to $3$ and $0$, respectively.

Rotation and reflection averaging of $P$ preserves its degree and cannot increase the squared error by convexity and invariance. A vector polynomial equivariant under these transformations is $x p(u)/2$, as is seen by restriction to the horizontal axis and reflection. Thus (1) reduces to fitting $1$ on $1<u<9$ by $(u h p)'$ with $\deg p\le(m-1)/2$. The [rational arithmetic checks](check_least_squares_volume.py) give the following values for $T_m/\pi$ rounded to six decimals.

| $\delta$ | $m=1$ | $m=5$ | $m=11$ | $m=19$ |
|---|---:|---:|---:|---:|
| $0$ | 5.657803 | 3.852431 | 3.476845 | 3.345628 |
| $1/2$ | 5.641534 | 3.753012 | 3.250485 | 2.965404 |
| $2$ | 5.419216 | 2.431915 | 0.433770 | 0.075548 |

**What worked.** The residual identifies the volume hidden from infinity without tracing any zero curve. Using the residual function retains enough information to compare two candidates exactly in the limit. In the regular case the zero sheets give the actual largest matching obstacle.

**What stopped.** A large residual at one finite degree is inconclusive. In the model every fixed-degree Gram matrix after radial reduction is nonsingular since $(u h p)'=0$ forces $p=0$. Thus at any fixed degree the residual varies continuously as $\delta\to0$, although the limiting volume jumps. This rules out a degree bound uniform over these models for distinguishing limiting volumes by a threshold between $0$ and $3\pi$. It says nothing about a uniform degree bound for physical fields. Without (6) the boundary of $\operatorname{int} F$ may a priori have singular points, so the test for producing an admissible larger obstacle needs further argument. The results neither exclude all larger obstacles for the physical pair of plane waves nor construct a two-wave counterexample.
