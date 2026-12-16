# Finiteness over mixtures with arbitrary hidden cavity volume

Fix a bounded nonempty planar sound-soft obstacle $D$ with $C^2$
boundary and connected exterior, $k>0$ and any two distinct directions,
including opposite directions. Write $P,Q$ for the corresponding
incident plane waves and $F_D$ for the full complex far field.
Consider all admissible $H$ with

$$
     F_H(\alpha P+\beta Q)=F_D(\alpha P+\beta Q)
                  \qquad\text{for some }[\alpha:\beta]\in\mathbb{CP}^1 .
                                                                  \tag{1}
$$

Use closed solids, with any finite number of components.

**Theorem 1.** Let $K$ be a nonempty compact planar set with
connected complement $E$. Suppose $\partial K$ is locally a
continuous graph with the interior of $K$ on one side. There is
$\epsilon>0$ such that the only possible $H$ satisfying (1) and

$$
       \sup_{x\in H}\operatorname{dist}(x,K)<\epsilon,\qquad
       \sup_{x\in\partial K}\operatorname{dist}(x,H)<\epsilon     \tag{2}
$$

is $H=K$. There is **no restriction on the volume of the fluid
inside $K$**, on its spectrum, on the connectivity of intersections
of exteriors, or on the number and size of components of $H$.

The same conclusion holds under the following more general condition.

* In each open ball $V$ about a point $x\in\partial K$, in every
  component of $E\cap V$ with $x$ in its closure, there is a bounded
  Jordan domain $O$ contained in that component with a nondegenerate
  open boundary arc contained in $\partial K$.

It is enough to require the condition for arbitrarily small balls
at each point. In particular a continuous graph gives such domains
by taking a small rectangle cut by the graph on the indicated
side. The condition also permits two exterior sides along a slit.
Only the existence of a subarc is required, with no length bound.

**Corollary.** Suppose a family of planar competitors has the
property that for every Hausdorff limit of their closed solids,
filling the bounded complementary components yields a set $K$
as above. Then only finitely many family members satisfy (1).
Outside finitely many ratios the list in the family is exactly
the list matching both waves separately. This follows from the
common enclosing ball, compactness of nonempty compact subsets
of that ball, and $\partial K$ being contained in the original
Hausdorff limit. A competitor not matching both columns can match
at just one ratio by linearity.

The earlier [proof with inaccessible fluid](mixtures-with-inaccessible-fluid.md)
needed a small bound on the amount of hidden fluid. The
[hidden mode tests](two-hidden-modes-from-above.md) still allowed
unbounded energy at resonances. Here the estimates needed to
exclude openings are local.

## 1. Analytic fields in the limiting exterior

If Theorem 1 fails, take a sequence of competitors $H_i\ne K$
satisfying (2) with $\epsilon\to0$. A fixed $H$ repeated infinitely
would satisfy $\partial K\subset H\subset K$, hence $H=K$ by
connectedness of its exterior. We can use distinct obstacles.
The [finite list for one mixture](one-equal-amplitude-measurement.md)
allows passage to distinct ratios. After extraction and interchanging
$P,Q$ if needed, write the normalized incidents as $I_0+t_i Q$,
where $I_0=P+z_*Q$ and $0\ne t_i\to0$. Write $u_i$ for the
corresponding total field of $H_i$, extended by zero in $H_i$.
Define

$$
        E_i=\mathbb R^2\setminus H_i,\quad
        G_i=\text{unbounded component of }E\cap E_i .
$$

Every compact subset of $E$ is eventually in $G_i$, by a finite
cover by balls and finitely many connecting paths to the outer
region. There are single-valued analytic solutions $a,b$ on $E$
with

$$
                       u_i=a+t_i b\quad\text{on }G_i.             \tag{3}
$$

Indeed on the outside of a large ball they are the total fields
of $D$ for $I_0,Q$ by Rellich uniqueness. On each path in $E$
from there use two sufficiently late $u_i$ and solve the two
linear equations. Choices agree by continuation along the path,
and two paths can be tested with the same sufficiently late pair.
This proves (3) also for early indices by continuation on $G_i$.

We use two earlier facts.

* By [the quotient rank lemma](one-equal-amplitude-measurement.md),
  the real differential of $a/b$ has rank two somewhere. Equivalently
  the real and imaginary parts of $b\nabla a-a\nabla b$ have
  nonzero determinant somewhere. This determinant is analytic
  throughout $E$, so cannot vanish on an open subset.
* By [the simultaneous access argument, equation (5)](mixtures-with-inaccessible-fluid.md),
  if $i\ne j$ and $x\in\partial K\cap\overline{G_i\cap G_j}$ then
  $u_i(x)u_j(x)=0$. Its proof only needs (2). If both were nonzero
  they would continue $a,b$ across $x$ from the common access.
  First contacts with late solids from that side would give
  infinitely many patches of different constant ratios on the
  same nontrivial analytic determinant zero set. The polynomial
  argument there excludes this even for shrinking patches.

The complex doubling estimate in
[the planar fluid disk theorem](planar-doubling-along-fluid-paths.md)
applies to $u_i$ since all obstacles are in a common ball and the
incident directions are fixed. Passing to the limit on compact
disks in $E$ gives

$$
                \sup_{B(p,2r)}|a|\le C\sup_{B(p,r)}|a|
               \quad\text{if }\overline{B(p,4r)}\subset E,       \tag{4}
$$

in any fixed bounded region. Indeed (3) converges there. This
estimate uses no bounds on the fields inside the hidden cavities.

## 2. Excluding openings

We claim that every retained index satisfies

$$
                      u_i=0\quad\text{on }\partial K\cap\overline{G_i}.
                                                                  \tag{5}
$$

Otherwise choose a small ball $V$ about a point of failure with
$u_i$ nonzero on its closure. Then $V\subset E_i$, and $G_i\cap V$
is a union of components of $E\cap V$. For a continuous graph
chart this gives a whole smaller exterior side in $G_i$.

For the general condition in the theorem, the possibility of
different components approaching the point needs care. Take one
component of $G_i\cap V$ containing a point sufficiently close
to the center. Join that point to the center by a straight segment
and stop at its first meeting $x'$ with $\partial K$. This occurs
strictly inside $V$, possibly at the center. For a sufficiently
small ball about $x'$ contained in $V$ the terminal part of that
segment lies in a single component of its intersection with $E$.
Apply the hypothesis at $x'$ to this component. We therefore have
a Jordan domain $O\subset G_i\cap V$ with an open boundary arc
$S\subset\partial K$.

Use a conformal coordinate $\phi$ from above an interval to $O$
along $S$ as in [the local current theorem](current-on-a-rough-arc.md).
Shrinking the interval and the working half disk is allowed. There
are constants $C,P_0>0$ such that

$$
                        |a(\phi(s+it))|\le C t^{-P_0}.           \tag{6}
$$

For details, start at a fixed small height in this chart, where
there is a compact bound. At height $t$ the image of a disk of
radius $t/2$ contains a disk of radius $t|\phi'|/8$ about its
center image by the Koebe quarter theorem. By the distortion
theorem the images along a vertical descent to height $t/2$
have comparable derivative magnitudes and lie along a curve
of length at most $C t|\phi'|$, using disks in a slightly
larger chart. Thus a bounded number of overlapping physical
disks with fourfold enlargements in $O$ propagate bounds by
(4) between the two heights. One may take radius a sufficiently
small fixed multiple of $t|\phi'|$ along this step, using
further doublings at the endpoint to start the next step.
Iteration proves (6).

For $j\ne i$ clip $u_j$ to $G_j$ within $E$, setting the field
to zero elsewhere there. Call the result $h_j$. It is continuous
because the relative boundary of $G_j$ in $E$ lies on the zero
wall $\partial H_j$. In the chart $h_j\circ\phi$ tends continuously
to zero on the interval for each fixed $j\ne i$, by simultaneous
access and $u_i\ne0$. Throughout $O$ where $h_j$ is not zero,

$$
           h_j=(1-t_j/t_i)a+(t_j/t_i)u_i .
                                                                  \tag{7}
$$

Consequently (6) also bounds the clipped fields uniformly with
a larger constant. For $w_j=|h_j\circ\phi|$ one has

$$
                \Delta w_j\ge-k^2|\phi'|^2 w_j                   \tag{8}
$$

in the chart. This is the modulus inequality on the chosen fluid
side extended by zero. It follows, for example, by smooth convex
approximations vanishing at small moduli, whose supports locally
stay away from the boundary of the selected open set.

We show that (6) improves to a uniform bound up to a shorter
interval. Work in a small half disk and write $d$ for distance
to its **circular** edge, namely its radius minus distance to its
center. Maximize $d^{P_0}w_j$ on the closed half disk. A positive
maximum is at an interior point $z=s+it$. On the disk of radius
$\eta d(z)$ about it, restricted to the upper half, $w_j$ is
bounded by $M=(1-\eta)^{-P_0}w_j(z)$.

If $t<\eta d(z)/8$, take the upper half disk of radius
$\eta d(z)/2$ centered at $s$. On it $w_j$ is bounded by $M$
and vanishes on the diameter. By (8),

$$
                  w_j+\tfrac14 k^2 M |\phi-\phi(z)|^2
$$

is subharmonic. Comparison with the harmonic measure of the
semicircle gives

$$
             w_j(z)\le M\left[C t/(\eta d(z))
                                  + k^2\operatorname{diam}(O)^2/4\right].
$$

The harmonic measure bound follows by scaling to a unit half
disk and odd reflection near the center of the diameter. The
initial ball $V$ may be chosen so small that the second term is
below $1/8$. Take $\eta$ so that $(1-\eta)^{-P_0}<2$. This gives
$t\ge c_0 d(z)$ for fixed $c_0>0$, also when the displayed
comparison was not needed. Then (6) and (7) bound the weighted
maximum uniformly. On a smaller half disk $w_j$ is uniformly
bounded. The same harmonic measure estimate on fixed smaller
half disks shows uniform decay to zero on the diameter, by first
making the oscillation of $\phi$ small by continuity and then
taking $t$ sufficiently small.

At each fixed interior point of the chart $h_j$ eventually agrees
with $a+t_j b$. We have thus proved that $a$ extends continuously
by zero along the indicated arc from $O$.

Finally start at a fixed small height in the chart and descend
vertically at each $s$ of a shorter closed interval. The start is
in $G_j$ for every late $j$. There must be a first exit **above**
the diameter. Otherwise (7) on the approach would have limit
$(t_j/t_i)u_i\ne0$, contradicting the zero trace of $h_j$.
Here (7) holds throughout $O\cap G_j$ by (3), including at
interior zeros. At the exit point the ratio $a/u_i$ equals

$$
                           \lambda_j=-t_j/(t_i-t_j).
$$

The heights tend uniformly to zero by compact inclusion in $G_j$.
These are distinct nonzero constants. The field $u_i$ cannot
have constant phase on an open disk. Such a phase would continue
to infinity, forcing its incident part to have that same real
line of values by outgoing decay and averaging. The rotated
scattered part would then be real and outgoing, hence zero.
A nonzero real standing combination of two distinct plane waves
can only occur at opposite incidence and has parallel straight
zero lines, which cannot contain a whole closed obstacle boundary.

The [local current theorem](current-on-a-rough-arc.md) now
forces $a/u_i$ to have rank at most one on an open subset.
By (3) and $t_i\ne0$ this contradicts the quotient rank lemma.
This proves (5).

## 3. Containment from the zero traces

The remaining argument requires no chart condition on $K$.
Take a large disk $B$ enclosing everything with a margin.
Extend each $h_i=u_i 1_{G_i}$ by zero in $B\setminus G_i$.
By (5) and the native wall condition this is a continuous
$H^1(B)$ function with local zero Dirichlet trace on the
whole boundary of $G_i$. For instance truncate away from zero
inside $G_i$ after a cutoff in $B$. The truncated functions have
support away from the boundary, and removing the truncation
gives the assertion with gradients restricted to $G_i$.
In particular $\chi h_i\in H^1_0(B\cap E)$ for every smooth
cutoff $\chi$ supported in $B$.

For functions with outer collar values in the span of $a,b$
write

$$
  q(h,l)=\int_B(\nabla h\cdot\nabla\bar l-k^2 h\bar l),\qquad
  J(h,l)=q(h,l)-\int_{\partial B}\partial_r h\,\bar l .
$$

The form $J$ is Hermitian since the outer data come from
the single reference obstacle, by Green's formula there.
We have $J(h_i,h_i)=0$ by the equation on $G_i$ and the
zero trace just proved, testing first after a cutoff and
accounting for the outer collar by Green's identity.

Use the following compactness observation twice. A sequence with
bounded outer data in this span, zero $J$ on the diagonal and
pointwise bounded values in $B$ is bounded in $H^1(B)$. Otherwise
divide by a diverging norm. Compactness gives a subsequence
converging in $L^2$ and almost everywhere, necessarily to zero.
The gradient norms then tend to zero by the energy identity,
a contradiction.

First, $h_i$ tends pointwise to $a$ extended by zero off $E$,
since each point in $E$ is eventually in $G_i$. Hence this
extended $a$ belongs to $H^1(B)$ and has local zero trace in
$E$ by weak closure. Its equation in $E$ implies
$J(a,l)=0$ for all such tests $l$ with local zero trace there
and zero extension outside $E$. This includes $a$ and the $h_i$.
Thus $(h_i-a)/t_i$ has zero diagonal $J$, fixed outer data and
pointwise limit $b$ extended by zero. The same reasoning gives
$b\in H^1(B)$ with local zero trace in $E$ and $J(b,l)=0$.
This does not require compactness of the unrestricted Sobolev
space on the possibly irregular exterior.

Now $a+t_i b-h_i$ lies in $H^1_0(B)$ and has zero $q$ energy.
Its nonzero set is contained in $(E\cap B)\setminus G_i$, of
area tending to zero by dominated convergence. Hence this
difference is zero for every sufficiently late $i$. Indeed,
otherwise normalize to unit $L^2$ norm and use the fixed gradient
norm $k$ and compactness, contradicting the shrinking supports.
Since $a+t_i b$ cannot vanish on an open set in $E$, the solid
$H_i$ has no interior point in $E$. It is the closure of its
interior, so

$$
                         H_i\subset K\quad\text{eventually}.      \tag{9}
$$

## 4. Finishing even for nonsmooth $K$

From now on $G_i=E$, and by (5) all late $u_i$ vanish on
$\partial K$. Also $K$ is the closure of its interior. Indeed
(9) puts each solid in that closure, and the second distance
bound in (2) then puts $\partial K$ there too.

We detail why the boundary now consists locally of finitely
many smooth arcs and possible junctions. Fix a late index $i_0$
and take a nontrivial real part after rotating its total field.
The boundary $\partial K$ lies on the native wall of $H_{i_0}$
or on the zeros of this real field in its exterior. Near a fluid
zero the first nonzero Taylor term is a planar homogeneous
harmonic polynomial. Its zeros on the unit circle are simple.
The scaled functions and their angular derivatives converge
uniformly there to the polynomial and its angular derivative.
Thus on every sufficiently small circle there is exactly one
zero near each such direction and no others. These zeros describe
finitely many smooth arcs in a punctured neighborhood.

The same argument works at a native wall point, on the fluid
side. Use the planar expansion and gradient estimate obtained
from [Kenig and Zhao, Theorem 1.1](https://arxiv.org/pdf/2107.06324)
as in [the contained obstacle proof](uniform-gap-for-contained-obstacles.md).
Indeed one applies it to the harmonic lift $\exp(kt)v(x)$
of the real field $v$ on a product chart, which is $C^2$ and
hence $C^1$-Dini. The leading term is independent of the added
variable by the form of the lift and vanishes on the tangent
line. On the small circle the fluid is an arc approaching the
corresponding semicircle. The tangential limiting zero directions
are already accounted for by the two endpoints on the native
wall. Monotonicity from the angular derivative excludes further
zeros tending to these directions.

Thus a small punctured disk is divided by the candidate arcs,
including the native wall when present, into finitely many
connected sectors. Each sector lies entirely in $E$ or entirely
in $\operatorname{int}K$. The actual boundary there consists
of exactly those arcs separating the two choices, because $K$
is regular closed. The center is in their closure if it is a
boundary point, again by regular closedness. By compactness
there is a finite collection of connected smooth open arcs
of $\partial K$ whose closures cover $\partial K$.

On each such arc $S$, a late $H_i$ contains all of $S$ in
its boundary or misses all of it. At a contact the two smooth
curves are tangent by containment. Zeros in the fluid approaching
along this tangent are impossible by the preceding native-wall
argument applied to $H_i$. Thus contact is open on the arc,
and it is closed there as well.

In fact only finitely many indices can miss $S$. Otherwise choose
two of those indices, with distinct ratios. Near any fixed point
of $S$ their physical fields are analytic on a common ball, so
(3) continues $a,b$ there from the exterior side. Both vanish
on $S$. Somewhere on a smaller subarc the normal derivative of
$a$ is nonzero by Cauchy uniqueness. Rotate and project to a
real part with strictly positive derivative in a fixed transverse
direction on a small graph box there. The same holds for the
continued $a+t_i b$ for all late indices. Since they vanish on
the graph, they have no other zero in that box. But a late
solid missing the arc must approach its center by (2).
Follow a segment inside the box from an exterior point to first
contact with this solid. By continuation from $E$ its physical
field agrees along the segment with the analytic expression up
to contact. This produces a zero off the graph, a contradiction.

The finite cover now gives $\partial K\subset H_i\subset K$
eventually. Connectedness of $E_i$ forces equality, contradicting
the choice of sequence and proving Theorem 1.

[Checks](check_accessible_limit.py) cover the clipping algebra,
the harmonic comparison on a half disk and the angular simplicity
used in the contact test.

**What worked.** An earlier field nonzero at an alleged opening
controls all the later clipped fields in the same chart. Thus
one can obtain the zero limit on that chart even if the global
energy is unbounded. The compactness step in Section 3 is used
only after all accessible openings have been excluded.

**Where this stops.** A limiting exterior might provide no Jordan
domain with an arc on the limiting set near an opening. The
argument has not eliminated such limits. Finiteness over mixtures
also allows an obstacle matching both waves separately.
