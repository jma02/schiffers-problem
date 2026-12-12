# Sending two prescribed waves together at equal strength

Fix $k>0$, $n\ge2$ and a nonempty bounded sound-soft obstacle $D$
with $C^2$ boundary and connected exterior $E_D$. Allow disconnected
material. Write $F_D(P)$ for the full complex far-field pattern for
incident field $P$. Every comparison below is with **all** obstacles
$H$ in this class unless otherwise specified. Set
$$
 P(x)=e^{ikd_1\cdot x},\qquad Q(x)=e^{ikd_2\cdot x}
$$
for any two distinct unit directions, possibly opposite.

**Theorem 1.** There is an at most countable set $Z\subset\mathbb C$
depending on $D,k,d_1,d_2$ such that for every $z\notin Z$ and every
$H$,
$$
 F_H(P+zQ)=F_D(P+zQ)
 \quad\Longleftrightarrow\quad
 F_H(P)=F_D(P)\ \text{and}\ F_H(Q)=F_D(Q).                 \tag{1}
$$
In particular one can take $z=e^{i\alpha}$ in **any prescribed open
arc** of the unit circle. For equal strengths and opposite directions
the incident field is, up to a constant phase, a standing wave
$2\cos(kd_1\cdot x-\alpha/2)$.

**Theorem 2.** For every complex $z$, even an exceptional one, there
are only finitely many matches of $D$ for $P+zQ$. All matches for all
$z$ lie in a common ball. As $z$ varies, the **union** of these lists
is at most countable. Among the matches containing $D$, the union is
**finite**, so (1) for such matches has only finitely many exceptional
weights.

Thus if the two columns together identify $D$, one illumination of
the indicated form also identifies it outside the countable set. If
the columns admit a common competitor, no relative phase removes it.
The statement compares candidate sets. It does not recover the two
separate patterns by algebraically splitting their sum.

[The earlier argument for a coherent illumination](../../scratchpad/coherent-pencil.md)
uses two real parameters and leaves open the possibility that **every**
weight on a specific circle is exceptional. Its continuation and
comparison arguments will be useful here. The step that handles a
prescribed circle is the following property of the scattered waves.

## 1. The quotient of the two total fields has real rank two somewhere

For this section and Section 2 we allow $P,Q$ to be any two
linearly independent finite complex sums of incident plane waves
at $k$, provided **at least one** has nonzero scattered pattern for
$D$. A single plane wave always does, since otherwise its total
field would equal the plane wave throughout the exterior and could
not vanish on the wall.

Write $f=P+w_P,\ g=Q+w_Q$ for the reference total fields. For a pair
of complex functions $a,b$ put
$$
 L(a,b)=b\nabla a-a\nabla b,\qquad
 J(a,b)=L(a,b)\wedge\overline{L(a,b)} .
$$
Here $v\wedge w$ denotes the list of minors $v_iw_j-v_jw_i$ for
$i<j$. Where $b\ne0$, $J=0$ exactly when $a/b$ has real differential
of rank at most one. We claim
$$
                    J(f,g)\not\equiv0\quad\text{in }E_D.       \tag{2}
$$

Suppose the opposite. Write $L=L(P,Q)$ and $s=(n-1)/2$. For a
unit vector $\theta$ set $A=F_D(P)(\theta)$ and $B=F_D(Q)(\theta)$,
with the common normalization $w_P(r\theta)=r^{-s}e^{ikr}(A+O(1/r))$.
Put $R_\theta=BP-AQ$. At $x=r\theta$, the outgoing expansion and
its spatial derivative give
$$
 L(f,g)=L(x)+r^{-s}e^{ikr} M_\theta(x)+o(r^{-s}),\qquad
 M_\theta=\nabla R_\theta-ik\theta R_\theta .
                                                               \tag{3}
$$
Indeed $\nabla w_P=ik\theta r^{-s}e^{ikr}A+O(r^{-s-1})$, and
similarly for $Q$, by differentiating the outgoing kernel with
sources in a fixed ball. The products of scattered terms are
$O(r^{-2s})$. Notice that $L$ and $M_\theta$ are finite sums of
exponentials in $x$.

First $L\wedge\bar L$ tends to zero along every ray, so it is
identically zero. We use the elementary fact that a finite sum
of exponentials of distinct real frequencies tending to zero has
all coefficients zero, by averaging against each frequency. On
a ray chosen to separate the projections of the finitely many
distinct frequency vectors this recovers the spatial coefficients.
Next multiply the remaining identity by $r^s$. We obtain
$$
 e^{ikr}(M_\theta\wedge\bar L)(r\theta)
   +e^{-ikr}(L\wedge\overline{M_\theta})(r\theta)=o(1).
$$
Outside finitely many proper hyperplane sections of the sphere,
the frequencies in the two groups are disjoint and the projections
within either group separate distinct vectors. In fact a collision
between the groups requires $(\xi-\eta)\cdot\theta=\pm 2k$ for
vectors from fixed finite sets. The same averaging now gives
$M_\theta(x)\wedge\bar L(x)=0$ for all $x$, and by continuity
for **every** $\theta$.

Choose an open ball where $Q\ne0$ and $L\ne0$. Such a ball exists
by independence and analyticity. On it,
$$
  0=M_\theta\wedge\bar L
    =R_\theta\,\big(\nabla Q/Q-ik\theta\big)\wedge\bar L,
$$
because $\nabla R_\theta=(B/Q)L+R_\theta\nabla Q/Q$.
For every $\theta$ in a nonempty open set at least one of $A,B$
is nonzero. Then $R_\theta$ is not identically zero, so the second
factor vanishes throughout the ball. Subtracting at different
$\theta$ forces all differences of points of a spherical open set
to be parallel to $\bar L(x)$ at any fixed point of the ball.
Those differences span $\mathbb R^n$, a contradiction. This proves
(2). The outgoing terms are essential. For the two bare plane
waves $P/Q$ has real rank one everywhere.

## 2. Why the exceptional set is countable

Start from the germs of $f,g$ outside a ball containing $D$.
Consider finite chains of overlapping open balls with rational
centers and radii, starting in this exterior. Continue along a
chain by solutions on whole balls agreeing on successive overlaps.
Different chains can give different continuations. There are only
countably many chains.

If $f+zg$ continues along a particular chain at two distinct weights,
both $f,g$ continue there by subtraction. Exclude the sole weight
of every chain where precisely one weight works. On each remaining
chain carrying both fields, use the same letters $f,g$ on its last
ball. By (2) and analytic continuation the real analytic scalar
$$
                       G=\sum_{i<j}|J(f,g)_{ij}|^2             \tag{4}
$$
is not identically zero on that ball.

Whenever $f+zg=0$ along a regular hypersurface patch, $G=0$ on
the patch. Indeed $L(f,g)$ annihilates all tangents, including
at points where both fields vanish. To count the possible $z$
on a patch where $g$ is nonzero somewhere, use all lines parallel
to a coordinate axis with rational transverse coordinates. Record
the values $-f/g$ at the isolated zeros of $G$ on those lines
where $g\ne0$. This is countable. It captures every such $z$.
Take a smaller graph patch with $g\ne0$ over a coordinate hyperplane.
In a graph cylinder some point has $G\ne0$ by analyticity. Thus
one of the specified lines intersects the graph and has a nonzero
value of $G$ in the cylinder. Its zero on the graph is isolated.
Exclude all the recorded weights on all the chains. For each
remaining weight a zero patch on any such continuation is a
common zero patch of $f,g$.

Here are the comparison details to account for competitors that
extend the fields into the material of $D$. For each obstacle $H$
realizing some remaining weight choose one such weight $z_H$ and
denote its physical total field by $u_H$. For two such obstacles
$H,K$ let $O$ be the unbounded component of $E_H\cap E_K$.
Then $u_H=0$ on $\partial O$. At its own wall this is the boundary
condition. At a point in $E_H\cap\partial K$ take a small ball
inside $E_H$ meeting the wall of $K$ in a graph patch with the
local fluid side in $O$, shrinking the chart as needed. Continue
from infinity along a path in $O$ to this side and into the ball
using a chain as above. The combination with weight $z_H$ continues
by $u_H$ and Rellich's lemma, so both fields continue. The
combination with weight $z_K$ agrees on the local fluid side with
$u_K$, hence vanishes on the patch. It is therefore a common
zero patch, proving the assertion for $u_H$. The same applies
to $u_K$.

If $H,K$ differ, one of $E_H\setminus\overline O$,
$E_K\setminus\overline O$ contains a nonempty open component.
It supports the respective physical field as a nonzero Dirichlet
eigenfunction. Zero boundary values give $H^1_0$ membership by
truncating the real and imaginary parts away from zero. Vanishing
on an open set would propagate to infinity, contradicting the
nonzero incident sum by the ray argument. Every such component
has volume at least $v=c_n k^{-n}>0$. For example, for a normalized
zero-extended eigenfunction at least half its Fourier mass lies in
$|\xi|\le\sqrt2 k$ by Plancherel, and the squared modulus of its
unitary Fourier transform is at most the volume divided by $(2\pi)^n$.

We recall the [countable volume comparison](../../scratchpad/two-soft-waves.md).
Every admissible $H$ fits between two finite unions of closed rational
balls $K_-,K_+$ with $K_-\subset H$, $\overline H\subset K_+$ and
$$
             |\operatorname{fill}(K_+)\setminus K_-|<v ,
$$
where filling adjoins all bounded complementary components.
Indeed choose an arbitrarily thin outer collar of the compact
$C^2$ wall whose outer complement is still connected, by moving
the wall along its normals. Cover $\overline H$ in this enlargement
and cover all but arbitrarily small volume of $H$ from within.
Filling the outer cover stays in the enlargement. Two distinct
obstacles fitting the same pair would have the preceding component
inside the displayed set, which is impossible.

Thus the union of matches over the remaining weights is at most
countable. Each member failing one of the two separate equalities
can match at only one weight by linearity. Exclude these weights
too. This proves (1), including the stated extension to two finite
sums with at least one nonzero scattered pattern.

**Corollary.** Fix finitely many distinct plane-wave directions.
For each direction prescribe any nonempty open arc of allowed
phases. The phases can be chosen in these arcs, all amplitudes
one, so the matches of the single sum are precisely the matches
of all the separate patterns. Choose the first phase freely,
then apply (1) at each step to the sum already chosen and the
next plane wave. They are independent and the next plane wave
scatters. At each step only countably many choices must be avoided.
The choices can even work simultaneously for a specified countable
family of references, by taking the union of the countable exclusions.

## 3. A common enclosing ball for two plane-wave components

Return to the original plane waves. Normalize to incident field
$aP+bQ$ with $|a|^2+|b|^2=1$. The scattered part
$w=a w_P+b w_Q$ and its gradient tend uniformly to zero at infinity
over all such coefficients. Choose a basis of real unit vectors
$\nu_1,\ldots,\nu_n$, none parallel to $d_1-d_2$. For each
$\nu=\pm\nu_i$ choose a unit $e\perp\nu$ with
$e\cdot(d_1-d_2)\ne0$.

At a point $x$ maximizing $\nu\cdot x$ on a matching solid, if
the support value is beyond a ball containing $D$, the reference
field vanishes on a wall patch about $x$. The adjacent fluid side
meets the free supporting half-space. The tangential derivative
in direction $e$ vanishes there as well, so
$$
 \begin{pmatrix}1&1\\ik e\cdot d_1&ik e\cdot d_2\end{pmatrix}
 \binom{aP(x)}{bQ(x)}=-\binom{w(x)}{\partial_e w(x)}.           \tag{5}
$$
The matrix is invertible and the input vector has norm one.
Consequently these support values are bounded above uniformly in
$a,b$ and the matching solid. The intersection of the finitely many
resulting half-spaces is bounded and lies in some $B_R$. This argument still works when the incident
field has infinitely many zero planes.

For each fixed weight the
[finite-list proof](../../finite_list_short.tex#L354)
now applies inside $B_R$. To make the dependence on the illumination
explicit, the shared-wall argument uses a nontrivial real component
of the total field and the local Dirichlet equation. These are
available for the normalized incident sum. At every split of a
finite family, retain one branch and proceed to a leaf. An increase
of the common exterior gives a disjoint open region in the leaf's
fluid with zero boundary values of its field. A step without
increase retains a whole common material component. A discarded
member has fluid just inside it, with zero boundary values on
that fluid region by agreement in the outside collar. These latter
regions lie in distinct material components of the leaf, disjoint
from the earlier fluid regions. The volume cost is at least $v$
per step, as above. The binary tree has depth at most $|B_R|/v$,
giving a uniform finite bound per weight. Combined with (1) and
the one-wave finite list, this proves countability of the union
in Theorem 2.

**Two consequences of finiteness at every weight.**

* If a family of obstacles has both column differences from a
  fixed member in one common complex line of patterns, that family
  is finite. Indeed write the two differences as $c_1 V,c_2 V$
  with $V$ of unit norm. Conservation of flux gives
  $(c+a)^*(c+a)=a^*a$ for a fixed row $a$, with $c=(c_1,c_2)$,
  by [the flux calculation](countability-from-variation-of-the-far-fields.md#1-energy-conservation-gives-a-scalar-equation-for-all-the-walls).
  In particular every $c$ annihilates a fixed nonzero column
  in $\ker a$. Thus every member has the same pattern for one
  fixed nonzero mixture. This improves countability to finiteness
  in that case, including when one coefficient vanishes.
* After measuring any fixed nonzero mixture of these two planes,
  a single further plane wave suffices if its direction can be
  chosen using the first data. Indeed for each distinct pair in
  the finite list there are only finitely many matching directions.
  On a nonempty discrepancy region for that pair the total fields
  for any finite selection of matching directions are independent
  Dirichlet eigenfunctions at $k^2$, by the same boundary and ray
  arguments. The eigenspace is finite-dimensional. Avoid the
  finite union of these finite sets.

## 4. Only finitely many larger matches over all weights

We give two local facts to handle possible singular points.

**Local fact 1.** Two connected compact embedded $C^1$ hypersurfaces
without boundary in an open set, each lying in the zero set of a
nontrivial real analytic Helmholtz solution there, coincide if
they share a relatively open patch. The solutions may be different
and are assumed nontrivial near the surfaces.

Here are details. If the interior of agreement on the first surface
has a boundary point on it, the tangent planes agree there by
continuity. Use graphs $t=h_i(y)$ at that point, and let $S$ be
the relative frontier of $\operatorname{int}\{h_1=h_2\}$ in the
parameter disk. At each point of $S$ the heights and first derivatives
agree. Restrict to a nonempty relatively open part of $S$ where
the vanishing orders $m_1,m_2$ of the respective solutions at the
graph points are constant. This is possible by minimizing each
order successively, since a nonzero derivative stays nonzero.
If both orders are one, the graphs are analytic there by the implicit
function theorem and agree on a nearby open patch, a contradiction.

Otherwise take a solution of order $m\ge2$ at a chosen point of
this part. Its leading homogeneous polynomial is nonzero harmonic
by the equation. The gradients of the derivatives of order $m-1$
span at least two dimensions there. Otherwise the polynomial
would be a multiple of a single linear form to the power $m$,
which is not harmonic. One of the derivatives thus has nonzero
tangential differential on the graph. It vanishes along $S$ near
that point by the constant order. The implicit function theorem
in the parameters puts $S$ locally inside a $C^1$ hypersurface.
In a smaller graph box each of its two sides is either entirely
in the interior of agreement or disjoint from it. One side must
be in it since the center is a frontier point. Both cannot be,
by continuity.

Center at that point, subtract the common linear tangent graph
from the height coordinate, and let $P_i$ be the leading polynomials
in these coordinates. They vanish on $t=0$ and
$\partial_t P_i(y,0)$ is not identically zero. Indeed in the
original orthonormal coordinates a nonzero harmonic polynomial
cannot have zero value and normal derivative on a hyperplane,
by successive differentiation of its equation. The height
direction is transverse. Choose a vector $v_0$ pointing strictly
into the agreeing side in parameter space, with both derivatives
nonzero at $(v_0,0)$. For each solution substitute
$(y,t)=(s v,s b)$ and divide by $s^{m_i}$. The result is analytic
in $(s,v,b)$ at $(0,v_0,0)$, with value $P_i(v,b)$ at $s=0$.
Its root near $b=0$ is a unique analytic function of $(s,v)$.
Both graphs use these roots since their heights are $o(|y|)$.
The roots agree for small positive $s$ and $v$ near $v_0$,
hence also for small negative $s$. This gives an open patch of
agreement on the other side, a contradiction. The interior of
agreement therefore has no frontier. Connectedness and compactness
give equality of the two surfaces.

**Local fact 2.** Near each point of a connected open set, the
complement of the zeros of a nontrivial real analytic scalar has
only finitely many components in a suitably small neighborhood.
For clarity, argue by induction on dimension, the one-variable
case following from isolated zeros. At a zero choose a line on
which the analytic germ is nonzero and use it as the last coordinate.
In a sufficiently small complex circle on this line the only zero
is the central one. For nearby real transverse coordinates the
roots inside this circle, with multiplicity, form a monic polynomial
with real analytic coefficients. Indeed their power sums are the
contour integrals of powers of the last coordinate times the
logarithmic derivative divided by $2\pi i$.

Let $l$ be the maximum number of distinct complex roots in the
transverse neighborhood. The number of distinct roots is the rank
of the matrix of power sums $(s_{i+j})_{0\le i,j<m}$, where $m$
is the degree and $s_0=m$. This follows by factoring into a
Vandermonde matrix on the distinct roots, the diagonal matrix of
multiplicities and the transpose. Choose an $l$-rowed minor not
identically zero. By induction choose a smaller transverse
neighborhood on which the complement of its zeros has finitely
many components. On each, distinct roots cannot split or merge,
so the number of real roots is constant by conjugation and they
are continuous in increasing order. They divide the real vertical
interval into finitely many connected open strips over that
component. Every component of the full nonzero set in the cylinder
meets one of these strips since the excluded base has empty
interior. This proves the fact.

**Application to the outer walls.** Suppose $D\subset H$ and
$H$ matches at one weight. The total field $f+zg$ of $D$ vanishes
on $\partial H$ by exterior agreement. By the
[nested contact argument](../../scratchpad/finite-soft-fiber.md)
each connected wall of $H$ is either a wall of $D$ or entirely
in $E_D$. The argument applies unchanged to this illumination.
At a transition between contact and positive separation the lower
Dirichlet field has zeros at both ends of each short vertical
segment above a one-sided open cone. The boundary expansion used
in that argument forces the leading harmonic polynomial of a
nontrivial real component and its normal derivative to vanish on
the tangent plane, which is impossible.

Each new wall $\Gamma\subset E_D$ bounds a solid component $W$
of $H$, since its exterior is connected. The open set
$W\setminus\overline D$ is nonempty and its boundary has zero
values of $f+zg$. Hence it has volume at least $v$. Choose a
thin closed enlargement of $\overline D$ by distance $\epsilon>0$
whose complement is connected and whose additional volume is less
than $v$. If $\Gamma$ were contained in the enlargement, so would
be $W$, since the connected unbounded complement avoids $\Gamma$.
This contradicts the volume bound. Thus every new wall meets
the same compact subset of $E_D$,
$$
             \overline B_R\cap\{x:\operatorname{dist}(x,D)
                                      \ge\epsilon\},
$$
using the ball from (5).

On every new wall $G=0$ by (4), irrespective of the weight.
Cover the compact set by finitely many neighborhoods from Local
fact 2 for $G$ in $E_D$. In each neighborhood the bounded side of
a new wall contains or misses each component of $\{G\ne0\}$.
These finitely many choices determine the local wall, because
the chosen open components are dense on its bounded side within
the neighborhood and a $C^1$ solid is the interior of its closure.
Thus two walls meeting the same neighborhood with the same choices
share an open patch. By Local fact 1 they are identical, using
for each a nontrivial real or imaginary component of its respective
total field. There are only finitely many new walls. The original
compact smooth boundary also has finitely many components, so
only finitely many larger matches are possible. Each that fails
the joint test matches at at most one weight, finishing Theorem 2.
$\square$

**Check.** The [disk calculation](check_coherent_rank.py) computes
the absolute minor in (2) at $(1.7,0.62)$ for a unit disk at $k=1$.
With the first direction along the first axis and second angles
$\pi,\pi/2,0.01$, the results are about $0.0367$, $7.32\cdot10^{-5}$
and $3.99\cdot10^{-8}$. The free plane-wave values vanish, and
raising the maximum angular order from 16 to 27 changed the disk
values by less than $10^{-22}$. The argument above uses the exact
far-field expansion.

**What worked and what remains.** The leading incident quotient
can have rank one, but the first outgoing term forces rank two
somewhere. This is enough to count the relative phases even on
a prescribed circle. For larger matches every new wall is in the
reference fluid, which makes a finite count possible. For smaller
or crossing competitors the incident sums can continue through
parts of the reference material on different paths. The proof
gives countability in that situation. It leaves precisely the
common competitors of the two separate waves untouched.
