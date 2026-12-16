# Stability of the two-wave crossing test under uniform perturbations

Fix $k>0$ and distinct incident directions $d_1,d_2$ in the
plane. A match means equality of the full complex far fields
for both incident waves. The sound-soft obstacles are bounded
nonempty closed solids with $C^2$ boundary and connected
exterior. Only the **first** obstacle is required in advance
to lie in a fixed ball $B_R$.

Take two fixed $C^2$ arcs crossing transversely at $x_0$ and
choose a fluid side of each. Let $h$ be the real dimension
of the real analytic solution germs of
$$
                  (\Delta+k^2)f=0
$$
vanishing on both arcs. The result concerns $h<4$.

Here is the precise meaning of closeness.

* Cut out a small Jordan region $O_i$ on the indicated side of
  each arc, $i=1,2$. Near $x_0$ it is the whole local side.
  The wall occupies an open parameter interval $I_i$ of a fixed
  Jordan parametrization of $\partial O_i$, containing the
  parameter of $x_0$. The regions may be taken by cutting each
  side with the same small disk. Take an open disk $B$ with
  closure strictly in their common sector near the crossing.
  The local overlap next to $x_0$ belongs to the component of
  $O_1\cap O_2$ containing $B$.
* For a comparison of actual obstacles $D_1,D_2$, require
  Jordan regions $O_i'$ in their respective exteriors whose
  boundary parametrizations differ uniformly by less than
  $\epsilon$ from the indicated ones, and whose arcs at
  parameters $I_i$ lie on $\partial D_i$. Also require $B$
  to be in the unbounded common exterior. The regions need
  only record a fluid patch. Their remaining edges are arbitrary
  cuts in the fluid. No derivative control of the parametrizations
  is assumed.

**Theorem 1.** There exists $\epsilon>0$ excluding a match in
each of the following cases.

1. $d_1,d_2$ are not opposite.
2. They are opposite, and a path from the center of $B$ to
   infinity has distance at least a fixed $\rho>0$ from **one**
   of the obstacles. This need not be a path in the common
   exterior. In particular it suffices that one obstacle be
   star-shaped.
3. They are opposite and, writing $F_1,F_2$ for the two far
   fields of the first obstacle, one has a fixed positive
   lower bound on
   $$
         \min_{|c|=1}\|c F_1-\bar c F_2\|_{L^2(S^1)} .           \tag{1}
   $$
   If $h\le2$, a fixed positive lower bound on
   $\|F_1\|_{L^2}+\|F_2\|_{L^2}$ already suffices. If $h\le1$
   neither bound is needed.

For the star-shaped assertion take the ray from a star center
through the center of $B$. Dilations about that star center by
factors at least one send the open fluid disk $B$ into the same
exterior, so one may use its radius as clearance.

In particular the theorem applies at every template crossing
of genuine circular arcs with angle $p\pi/q$ in lowest terms
for $2\le q\le20$ by the
[four-order proof](circular-crossings-by-reduction.md), and for
prime $q\le43$ by the [prime calculation](prime-angle-crossings.md)
and the [small denominators](circular-arcs-at-a-crossing.md).
One arc may be straight when $q\ge3$. An irrational multiple of
$\pi$ gives $h=0$ by the harmonic leading term. The perturbed
walls need not be circular or have the same angle. Neither
the location of an actual intersection nor its transversality
is prescribed.

For example, for any fixed two distinct plane waves, the
result excludes matching **convex** obstacles sufficiently
close to two transversely intersecting disks at the indicated
angles. One may use Hausdorff distance of the solids in this
example. Indeed the convex solids contain and are contained
in the concentric disks with radii decreased and increased by
the Hausdorff error, by the supporting half-plane description.
Their continuous radial graphs converge uniformly to the circles.
Take the patches between fixed radial directions, the moving
wall and a slightly larger concentric circular arc, completing
them by radial segments. The disk $B$ stays accessible by an
outward ray in the common exterior sector, shrinking it if
needed. In the limiting pair choose a vector making positive
dot product with both outward normals at the intersection, and
place $B$ a little way along it so both supporting lines are
strictly behind $B$. The corresponding half planes still
separate the perturbed obstacles from that ray with a margin.

## 1. Passing zero data to a limiting wall

We give details since the walls could oscillate increasingly
rapidly. Consider Jordan regions $O_m$ whose Jordan
parametrizations $\gamma_m$ converge uniformly to the Jordan
parametrization $\gamma$ of $O$. Write $I$ for a parameter
interval as above. Suppose $f_m$ are real or complex Helmholtz
solutions in $O_m$, continuous with zero values on the indicated
arc, locally uniformly bounded on compact subsets of $O$ and
converging there to $f$. Compact subsets of $O$ are eventually
in $O_m$ by the winding number. Suppose also that for a fixed
constant $C$,
$$
  \sup_{B(p,2r)}|f_m|\le C\sup_{B(p,r)}|f_m|,\qquad
                    \overline{B(p,4r)}\subset O_m.               \tag{2}
$$
Then near an interior point of the limiting arc where the
wall is $C^2$, $f$ tends continuously to zero and has finite
Dirichlet energy on the local side.

Choose Riemann maps $\phi_m$ of the disk onto $O_m$, normalized
at the same interior point with positive derivative. By the
Jordan boundary correspondence they extend homeomorphically
to the closed disk. They converge uniformly there to the
likewise normalized $\phi$ for $O$. Here is a proof of this
last assertion. The maps and their inverses on interior compact
sets have normal subsequences. The derivatives at the central
points have uniform upper and positive lower bounds by the
enclosing and enclosed disks and Schwarz's lemma. The open
mapping theorem, convergence of the boundaries and the inverse
identities give inverse limiting maps between the interiors.
In more detail the forward limit is in $\overline O$ by winding
numbers and hence in $O$ by openness. The inverse limit is
strictly in the unit disk by the maximum principle. The
normalizations give uniqueness.

For uniformity at the parameter circle, at any point $\xi$
there choose a circular arc in the disk centered at $\xi$
with radius between $\delta$ and $\sqrt\delta$. By the area
estimate in [Section 2 of the local pieces proof](locally-connected-mixture-limits.md)
one can choose it with image length at most
$C_0/\sqrt{|\log\delta|}$, uniformly in $m,\xi$, since the
areas are bounded. Its endpoints are close, so the shorter
**in parameter** of the two joining arcs of $\gamma_m$ has
small diameter uniformly. Indeed the parametrizations are
uniformly equicontinuous, and points separated in circular
parameter by any fixed positive amount have images uniformly
separated by injectivity of the limit and compactness.
The short image curve and this joining arc bound a region
of small diameter by the convex hull property. This is
the image of the cap near $\xi$, since the other region
contains the fixed interior point a definite distance
from the boundaries. Thus the oscillation on the cap of
radius $\delta$ tends uniformly to zero. This proves uniform
convergence on the closed disk.

Under these maps smaller compact subintervals of the parameter
circle corresponding under $\phi$ to the interior of the
specified wall arc map to the indicated moving wall for large
$m$. This follows from uniform convergence of both choices of
parametrization and the same separation property. Change disk
coordinates to work above a real interval and keep the notation
$\phi_m$. Put $w_m=|f_m\circ\phi_m|$.
On a sufficiently small upper half disk,
$$
       w_m\le C_1 t^{-N},\qquad
       \Delta w_m\ge-k^2|\phi_m'|^2 w_m,\qquad w_m(s,0)=0,       \tag{3}
$$
where $z=s+it$. Indeed at a fixed small height there is a
uniform bound by interior convergence. For the power bound,
halve the height repeatedly. Koebe distortion and the quarter
theorem give a bounded chain of physical disks at each halving,
with radii comparable to $t|\phi_m'(z)|$ and fourfold enlargements
in $O_m$. Apply (2) along the chain as in
[Section 2 of the cavity volume proof](mixtures-at-arbitrary-cavity-volume.md).
The modulus inequality follows by convex approximation.

By uniform continuity of the maps, make the physical diameters
of these half disks so small that $k^2$ times the squared
diameter is less than $1/2$. The weighted maximum argument of
that section now applies uniformly to (3). In brief, maximize
$d^N w_m$ with $d$ the radius minus distance to the center of
the half disk. Within distance $\eta d$ of a maximizer $z$
one has $w_m\le M=(1-\eta)^{-N}w_m(z)$. If the height $t$
is below $\eta d/8$, use the subharmonic function
$w_m+k^2 M|\phi_m-\phi_m(z)|^2/4$ on the half disk of radius
$\eta d/2$ centered on the diameter below $z$. Comparison with
the harmonic measure of its circular edge yields
$$
 w_m(z)\le M\big(C_2 t/(\eta d)+
           k^2\operatorname{diam}(\phi_m(\text{half disk}))^2/4\big).
$$
Taking $(1-\eta)^{-N}<2$ bounds $d/t$ at any positive maximum.
The first inequality in (3) now bounds the weighted maximum
uniformly. With this uniform bound on a smaller strip, apply
the same comparison on fixed small half disks, first shrinking
their image diameters by uniform equicontinuity and then
letting $t$ tend to zero. This gives continuous zero boundary
values in the limit.

Finally on a smaller physical disk about the wall point the
only edge of $O_m$ present is the specified arc and the fields
are uniformly bounded there. For the bound, any contrary
sequence tending to the point pulls back by the uniform
convergence and injectivity of $\phi$ to its unique boundary
parameter. For a smooth real cutoff $\chi$ in this disk,
testing with $\chi^2 f_m$ gives
$$
 \int_{O_m}\chi^2|\nabla f_m|^2\le
          \int_{O_m}(2k^2\chi^2+4|\nabla\chi|^2)|f_m|^2 .
$$
One may first use the test with $f_m$ replaced by
$(1-\delta/|f_m|)_+ f_m$, taken zero at zeros, and then let
$\delta\downarrow0$. Alternatively in the present application
each field has finite energy and zero trace along its smooth
native boundary. The truncation for an arbitrary continuous
solution gives the same bound by monotone convergence of the
weighted gradient term, dropping the nonnegative derivative
of the multiplier. Interior convergence and exhaustion give
finite energy for $f$. This proves the assertion.

## 2. Keeping four independent real solutions

Argue by contradiction with a sequence of matches as
$\epsilon\downarrow0$. The
[uniform planar enclosure](unrestricted-planar-enclosure.md)
puts the second obstacles in a common ball too.
For direction $d_j$ write $U_{i,m,j}$ for the physical
total field of obstacle $i$ in comparison $m$. By Rellich
uniqueness the two fields for a given $j$ agree on $B$.
Take the real combinations
$$
 f_{i,m}(c)=\Re\big(c_1 U_{i,m,1}+c_2 U_{i,m,2}\big),
             \qquad c=(c_1,c_2)\in\mathbb C^2 .
$$
The coefficient space has real dimension four and maps
injectively into functions on $B$ by
[real independence](two-prescribed-eigenspaces.md).

Suppose first that the directions are nonopposite. Choose a
real basis of coefficients depending on $m$ making the four
common restrictions orthonormal in $L^2(B)$. The
[uniform fluid disk theorem](planar-doubling-along-fluid-paths.md)
gives (2) on both physical sides for **all** these choices,
regardless of how large the coefficients become. Interior
estimates on $B$ give a uniform bound on a smaller disk.
Along any compact path in either $O_i$, a finite chain of
disks with fourfold enlargements still inside propagates that
bound by (2). This gives uniform bounds on every compact subset
and thus smooth subsequential convergence on compact subsets
by elliptic estimates. In particular convergence holds on
$\overline B$ and preserves orthonormality.

The limiting solutions agree on the indicated overlap component
by analytic continuation from $B$. Section 1 gives finite energy
and zero values up to each wall including the crossing. Hence
they give four independent real solutions on the union of the
local sides with the required zero values on all four arms.
The [analytic continuation through a transverse crossing](../scratchpad2/transverse-crossing-descent.md)
applied in pairs gives analytic germs on a full disk about
$x_0$. A linear relation among these germs would continue to
$B$. This contradicts $h<4$.

## 3. Opposite directions

Write $d_2=-d_1$. We give the two distinct ways of preventing
loss of real independence in the limit.

**A passage in one exterior.** Take the same exterior along
a subsequence. The far exterior bounds of
[Theorem 2 of the enclosure proof](unrestricted-planar-enclosure.md)
give smooth subsequential convergence of the two physical fields
on compact sets sufficiently far away. The limiting corrections
are outgoing, for example by passing the exterior Green
representation on a fixed large circle to the limit. Their
far fields converge uniformly by the same representation.

A path with the stated clearance gives a fixed passage after
taking a subsequence. Indeed truncate at first contact with a
fixed sufficiently large circle and take a Hausdorff limit of
the compact connected paths. This is a connected compact set
meeting both the center of $B$ and the circle. Its open
$\rho/3$ neighborhood is connected and eventually in the
chosen exterior. Use (2) for the individual **complex** fields
to propagate bounds on this neighborhood from the outside
to $B$, then on both patches. The complex version holds for
opposite incidence as well. Extract locally smooth limits as
in Section 2. Section 1 applies directly to these complex
fields, so their real and imaginary parts have the required
boundary properties.

If a real combination vanished on $B$, continue this relation
to infinity in the limiting passage. The real incident part
must tend to zero there at infinity in the full outer region,
hence vanish identically by the two exponential frequencies.
The outgoing combination of the scattered parts is now purely
imaginary and hence zero, by the radiation condition and
Rellich's lemma. By continuation along the passage and through
the overlap, the corresponding **complex** combination is just
its incident part on both local sides. But then that incident
part must vanish on both transverse arcs. A nonzero sum of two
opposite exponentials has zeros either nowhere or on parallel
straight lines. This is impossible. Thus we again have four
real solutions and the same contradiction.

**A test using the measured amplitudes.** No uniform passage
is needed here. As above, pass to smooth limits in the far
exterior, with limiting far fields $F_1^*,F_2^*$. The kernel
of the map from the four real coefficients to the limiting
real total fields there consists exactly of
$$
          (c,-\bar c)\quad\text{with}\quad
                    c F_1^*-\bar c F_2^*=0.                      \tag{4}
$$
Indeed decay first forces a purely imaginary incident part,
then the outgoing argument gives (4), and the reverse follows
by Rellich. Bound (1) excludes a nontrivial kernel. A positive
lower bound on the sum of the two norms leaves a kernel of
dimension at most one, since vanishing of the expression for
both $c=1$ and $c=i$ forces both limiting patterns to vanish.
In any case the kernel has dimension at most two.

Fix a real complement of the kernel. Its dimension $r$ is
strictly greater than $h$ under the respective assumptions,
and $r\ge2$. We have a uniform doubling bound on this
complement on each physical side. Otherwise take violating
coefficient vectors of length one and pass to a convergent
subsequence. The limiting real field far away is nonzero
by injectivity there, on both sides by the match. Apply
[Sections 1–2 of the fluid disk proof](planar-doubling-along-fluid-paths.md)
to this sequence of real fields. Those sections only require
smooth convergence to a nonzero field outside a fixed disk,
giving a contradiction. Now choose orthonormal restrictions
on $B$ using this complement as in Section 2. The same argument
gives $r$ independent real analytic germs at $x_0$, again
a contradiction.

[Checks](check_crossing_stability.py) test the real rank in (4),
the angular cap estimate and a family of uniformly convergent
perturbations with unbounded derivatives.

**What worked.** Local orthonormalization keeps the four
solutions independent even when the fields at the crossing
are very weak. Uniform boundary correspondence and doubling
preserve their zero data. In particular, the finite algebraic
calculations for exact circles exclude whole neighborhoods of
wall shapes.

**Where this stops.** This gives existence of a neighborhood
with no explicit radius. It does not handle arbitrary limiting
arcs supporting four independent local germs. For opposite
directions and $h=2$ or $3$, a collapsing passage together
with loss of the indicated far-field bound is not excluded.
Strictly nested limits have no crossing.
