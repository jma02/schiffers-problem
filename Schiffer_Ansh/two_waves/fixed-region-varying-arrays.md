# Keep the region between the walls fixed and vary all the other obstacles

Consider sound-soft scattering in $\mathbb R^n$, $n\ge2$, at $k>0$.
Obstacles are nonempty bounded open solids with $C^2$ boundaries and
connected exteriors. The number of their components is unrestricted.

**Theorem.** Fix a nonempty bounded connected open set $C$. Suppose the
real Dirichlet eigenspace on $C$ at $k^2$ has dimension **exactly four**.
Consider all triples

$$
                    (D,\{d_1,d_2\},D')
 \tag{1}
$$

with $D\ne D'$, $d_1\ne d_2$, and the following properties.

1. The two full complex far fields of $D$ agree with those of $D'$ at
   the respective directions $d_1,d_2$.
2. $C$ lies in the exterior of $D$, and the two total fields of $D$
   vanish on $\partial C$, using their continuous exterior traces.

There are only **finitely many triples** under either of the following
separate hypotheses.

* $D$ is contained in a fixed ball $B_R$ with a margin.
* The number of connected components of $\partial D$ is bounded.
  Their sizes and locations are unrestricted.

There is no prescribed far field or prescribed direction in this
statement, and neither bound is needed on $D'$. Without either bound
on $D$ there are at most countably many triples.

In particular take two fixed walls $K\Subset W$ with
$C=W\setminus\overline K$ connected and having the stated multiplicity.
One can vary the common auxiliary obstacle $A$ disjoint from $\overline W$
and the two incident directions, setting

$$
                     D=K\cup A,\qquad D'=W\cup A .
 \tag{2}
$$

Assume the closures of the auxiliary and central parts are separated
and the obstacles are admissible. Equality of the patterns gives the
required zeros by Rellich's lemma. Thus within a fixed ball only
finitely many choices of the **whole array and both directions** can
work. The same holds for arrays of at most a fixed number of disks
anywhere in the plane, with their radii and centers all free. Even
without either bound there is no nonconstant continuous
family of such choices on an interval. Use the Hausdorff metric on
closed solids and the usual metric on unordered pairs of directions.
A connected countable subset of a metric space is a singleton, by
taking distances from any one of its points.

For a general comparison a component of the region of disagreement
in the [four-solution argument](two-prescribed-eigenspaces.md) satisfies
the trace condition in item 2. One must keep the **same** $C$ throughout
the theorem. Merely keeping its multiplicity constant is insufficient
for this proof.

## 1. A common path determines the signed directions and both patterns

In fact we first study $D$ and the two waves with the vanishing property
alone, without requiring a competitor. For each such choice write
$E_i=\mathbb R^n\setminus\overline{D_i}$ and $U_{i,s}$ for its two
physical total fields, $s=1,2$. The index $i$ labels a choice of
obstacle and directions. Its data consist of the unordered pair

$$
 \mathcal P_i=\{(d_{i,s},u_{D_i}^\infty(\cdot,d_{i,s})):s=1,2\}.
$$

Write $H_{ij}$ for the component of $E_i\cap E_j$ **containing $C$**.
This component can be bounded. On $C$ the real and imaginary parts of
the two fields belong to $H^1_0(C)$, even when the boundary is irregular.
For a real part $v$ use the approximants
$(v-t)_+-(-v-t)_+$ with compact support in $C$ and let $t\downarrow0$.
The fields have finite energy there by the exterior boundary regularity
of $D_i$. These four functions are independent by the
[real independence proof](two-prescribed-eigenspaces.md), including for
opposite directions. They are therefore a basis of the **same** real
space for every choice $i$.

It follows that the four real fields of choice $j$ are an invertible
constant real linear transformation of the four for $i$ on $C$.
Unique continuation extends the transformation to $H_{ij}$. Every
boundary point of $H_{ij}$ belongs to at least one of the two obstacle
boundaries. By continuity and invertibility **all four fields from
either side vanish on its whole boundary**.

If $H_{ij}$ is unbounded, then

$$
                         \mathcal P_i=\mathcal P_j .
 \tag{3}
$$

To check the signs of the directions, on the exterior of a large ball
write either field $U$ from choice $j$ as

$$
 U=\sum_{s=1}^2 \big(a_s U_{i,s}+b_s\overline{U_{i,s}}\big).
 \tag{4}
$$

The incident terms agree as a trigonometric identity, since their
difference tends to zero at infinity. This follows by averaging
against the distinct frequencies on a generic ray. After removing the
incident terms, the sum of the two conjugated scattered fields with
coefficients $b_s$ is both incoming and outgoing. It is zero. The
scattered fields at two distinct directions are complex linearly
independent. Otherwise continuation to the physical boundary would
give a nonzero combination of the two incident waves vanishing there.
Dividing by one exponential, the other exponential with frequency
$k(d_{i,1}-d_{i,2})$ would be constant on $\partial D_i$, hence in
$D_i$ by following perpendicular lines to the boundary. This is
impossible. Thus $b_1=b_2=0$. The incident identity in (4) now picks
exactly one of the two signed directions with coefficient one. This
also gives equality of the corresponding far fields, proving (3).

**Consequence for arrays.** If all choices in (2) leave a common path
from $C$ to infinity, at most one pair of directions and one pair of
patterns can occur. The [finite-list theorem](../scratchpad/finitely-many.md)
for just one of those measurements makes the number of obstacles
finite even without a radius bound. Pairwise paths suffice. Different
choices may nevertheless block one another, even when each of their
exteriors separately is connected.

## 2. What happens when the common path is blocked

Take one representative $i$ for each distinct $\mathcal P_i$. Hence
all $H_{ij}$ for distinct representatives are bounded by (3), and
are contained in $B_R$. We prove finiteness by counting these bounded
open sets. Two details are needed.

**No three representatives can satisfy**

$$
                      H_{ij}=H_{i\ell}=H_{j\ell}=H .
 \tag{5}
$$

Indeed cover $\partial H$ by a minimal subcollection of the finitely
many connected boundary components of $D_i,D_j$. On every selected
component $\Gamma$ there is an open patch on $\partial H$ missed by
the other selected components. To see this, take a point missed by
them, use a small graph chart, and note that the connected exterior
side meets $H$ and has no boundary of $H$ in it. It lies in $H$.

Each such patch is covered by the boundaries of the other two
obstacles besides its owner, by (5). One of the two contains an open
subpatch, since these are relatively closed sets. The common-patch
lemma in [Section 2 of the finite-list proof](../scratchpad/finitely-many.md)
identifies the whole connected components. Here that lemma is used
with $H$ in place of the unbounded exterior. Its proof is local.
Take one nonzero real field from the first basis and the corresponding
linear combination from the second basis. They agree on the common
exterior side in $H$ and both vanish on their own walls. These are
the hypotheses of the tangent graph and propagation argument there.
The boundary estimate for the harmonic lift $e^{ks}v(x)$ is the
local doubling inequality of [Kenig and Zhao, Remark 2.5,
equation (2.8)](https://ems.press/content/serial-article-files/39111#page=6).
Neither this estimate nor propagation along the patch uses a path to
infinity.

Consequently every selected component occurs in at least two of the
three obstacles. Any two selected components occur together in some
one obstacle, so distinct ones are disjoint. By the same graph chart
argument $\partial H$ is both relatively open and relatively closed
on each selected component, hence contains each whole component.
For any such closed connected hypersurface the owning obstacle's
connected exterior lies on its unbounded side. Thus $H$ lies outside
each selected surface. This is impossible for a bounded component
with exactly these surfaces as boundary. Indeed the common outside
of finitely many disjoint closed connected hypersurfaces is connected
and unbounded. Discard nested insides and detour around each remaining
bounded inside in its thin connected outer collar. In this common
outside $H$ would be nonempty, open and relatively closed. This proves
the assertion about (5).

**A volume cost.** Set

$$
 v_k=2\omega_n(j_{n/2-1,1}/k)^n,\qquad
 M=\lfloor |B_R|/v_k\rfloor ,
$$

where $\omega_n$ is the unit ball volume and $j_{\nu,1}$ is the first
positive zero of $J_\nu$. In $E_i$ let $Z_i$ be the simultaneous zero
set of the four real fields. Every component of $E_i\setminus Z_i$
is either contained in $H_{ij}$ or disjoint from it, since
$\partial H_{ij}\cap E_i\subset Z_i$. Every bounded such component
has volume at least $v_k$. All four fields vanish on its boundary and
restrict to independent Dirichlet eigenfunctions by continuation and
the truncation argument. The ground state on a connected set is
simple, so a real eigenfunction here must change sign. Each sign has
the volume of at least one ground-state ball by Faber–Krahn. In the
plane one can use the [larger four-solution bound](two-prescribed-eigenspaces.md)
throughout.

The components included in $H_{ij}$ determine it. Their union is dense
there by analyticity, and $H_{ij}=\operatorname{int}\overline{H_{ij}}$.
Indeed each exterior is regular open by the boundary charts, finite
intersections preserve this property, and a ball in the interior of
the closure of a component must then lie in the intersection and
meet the component.

**Counting.** For an explicit bound put

$$
 N(0)=1,\qquad
 N(m)=1+\sum_{s=1}^{m}\binom ms N(m-s).
 \tag{6}
$$

There are at most $N(M)$ distinct data pairs. To prove this, start
with any finite selection of representatives. Initially set $H_0$
empty. At a later stage consider a group in which all pairwise
$H_{ij}$ strictly contain the same regular open $H_0$, with $C\subset H_0$
when $H_0$ is nonempty. The four fields of every member vanish on
$\partial H_0$. Let $m=\lfloor |B_R\setminus H_0|/v_k\rfloor$.

Choose a member $i$. Group the rest by the exact value $H=H_{ij}$.
For this fixed $i$ the components of $E_i\setminus Z_i$ included in
$H_0$ are already determined. Every strict enlargement to $H$ adds
at least one component, by regular openness and density. There are
at most $m$ potential additional components contained in $B_R$ outside
$H_0$, by the volume cost. Thus at most $\binom ms$ groups add exactly
$s$ components, and their respective new regions cost at least $sv_k$
in extra volume each.

Within any such group, $H_{j\ell}$ contains $H$ since both exteriors
contain this connected set containing $C$. Containment is strict by
the impossibility of (5). All group members have zero traces on
$\partial H$ by comparison with $i$. Hence we can use $H$ as the
next $H_0$ and the remaining integer is at most $m-s$. This proves
(6) by induction, since for $m=0$ no other representative can remain,
and $N$ is increasing. The bound for finite selections proves the
bound for the whole family.

For each of the finitely many data pairs the one-wave finite-list
theorem, applied to either measurement, leaves only finitely many
possibilities for both $D$ and $D'$. Taking a countable union over
integer radii proves countability without a common ball.

**An extra restriction for (2).** If two choices have different data
pairs, their bounded $H_{ij}$ contains $C$ and a full fluid collar of
$\partial W$. Each nonempty component of
$H_{ij}\setminus\overline W$ therefore carries four independent
Dirichlet eigenfunctions at $k^2$. Its boundary lies in
$\partial H_{ij}\cup\partial W$, where all four fields vanish.
In particular $|B_R\setminus\overline W|\ge v_k$ is necessary, and
the fifth Dirichlet eigenvalue of that available region is at most
$k^2$ by the min-max principle. The stronger planar area bound applies
here too.

## 3. Replacing the radius by a bound on the number of components

Still take one representative per distinct data pair. Fix any one
representative $i$. There are only finitely many possible $H_{ij}$
for this fixed $i$, even without a radius bound on the others.
Indeed $U_{i,1}$ is nonzero outside a ball enclosing $D_i$ because its
scattered part tends to zero. Every $H_{ij}$ is bounded and its whole
boundary is in that ball by the zero traces proved in Section 1.
The set itself is then inside the ball, for instance by maximizing
the distance to the center on its compact closure. Counting the
components of $E_i\setminus Z_i$ inside this particular ball as in
Section 2 gives the desired finiteness. The bound may depend on $i$.

Now suppose infinitely many representatives remain. Select one of
them as $i$. After discarding $i$ and passing to an infinite subset
we have

$$
                         H_{ij}=H
             \quad\text{for every remaining }j .
$$

Some point of $\partial H$ lies in $E_i$. Otherwise $H$ would be
relatively closed as well as open in the connected unbounded $E_i$.
Near that point, $\partial H$ consists of a smooth patch of
$\partial D_j$ for any one remaining $j$, with exterior side in $H$.
Indeed the chart lies inside $E_i$ and its connected fluid half meets
$H$. Every other remaining obstacle contains this same patch in its
boundary with the same exterior side. For two remaining indices
$j,\ell$, the component $H_{j\ell}$ contains $H$, so the change of
basis on $H_{j\ell}$ applies next to the patch. The common-patch
argument from Section 2 shows that **one whole connected boundary
component is shared by all remaining obstacles**.

This component is new. Its patch in $E_i$ prevents it from belonging
to $D_i$, whereas all components fixed in earlier steps belonged to
every member of the group from which $i$ was selected. After $m$
selections the surviving infinite subset therefore has at least $m$
distinct complete boundary components in common. A uniform component
bound makes this impossible. Finiteness of the
triples follows from the finite-list theorem as before.

In particular, in any sequence of distinct triples with the fixed
$C$, both the enclosing radii and the numbers of boundary components
of $D$ must tend to infinity. For (2) the [disjoint array
argument](disjoint-auxiliary-arrays.md) adds that some auxiliary
material must still meet a fixed ball for every nonempty array.

**Consequence for symmetry.** If a connected group of rotations about
a fixed point preserves $C$, it preserves each realizing obstacle
$D,D'$ and fixes each of the two directions. Indeed simultaneous
rotation of any triple gives a continuous family of triples for the
same $C$ and $k$, all satisfying a common radius bound on $D$. Its
image in the finite set is a singleton. Connectedness also prevents
interchange of the two distinct directions. This conclusion about
the entire geometry uses exact multiplicity four. The
[infinitesimal rotation argument](two-prescribed-symmetries.md) gives
the direction restriction also at higher multiplicities.

## 4. What survives at higher multiplicity

For **any** finite dimension $h$ of the real Dirichlet eigenspace on
the fixed $C$, there are at most countably many individual incident
directions whose physical total field for **some** obstacle vanishes
on $\partial C$ with $C$ in its exterior. No radius bound is needed.
Each family of exteriors with a single common connected open passage
from $C$ to the outside of a ball, including the entire outside of
that ball, gives at most $h$ directions. Indeed take one field for
each distinct direction. A complex linear relation on $C$ continues
to infinity through the passage. Averaging the distinct incident
exponentials as above kills every coefficient. Thus restriction to
the complexified eigenspace gives the bound.

To cover all possibilities, fix a point of $C$, choose integer balls
enclosing the respective obstacles, and take finite chains of open
balls with rational centers and radii in the fluid joining the point
to the outside of the chosen ball. Each obstacle permits such a chain
by connectedness. There are only countably many choices of ball and
chain. In particular a continuous change in direction on an interval
cannot be achieved by varying the exterior obstacles alone.

**Choosing the relative angle before observing either wave.** Suppose
that, in a proposed class of comparisons, every two-wave ambiguity
would have a region as in item 2 of the theorem of the form

$$
                          x_0+sQ C_0 ,
$$

where $Q$ is orthogonal, $s>0$ and $C_0$ belongs to a given countable
list of bounded connected open sets. No multiplicity bound is required.
There is a **countable set of angles** outside which every prescribed
pair distinguishes every comparison in the class. Indeed transform
back to $C_0$. The frequency becomes $ks$ and the directions become
$Q^T d_j$, up to harmless constant phase factors in the waves. The
number $(ks)^2$ must be a Dirichlet eigenvalue on $C_0$, giving only
countably many possibilities. At each of these frequencies Section 4
gives a countable set of directions in the normalized coordinates.
The angles between pairs of them form a countable set, unchanged on
returning to physical coordinates. One can therefore select an angle
in any prescribed nonempty open interval in $(0,\pi)$ before
measuring anything.

For a **finite** list, an upper bound on $ks$, and a bound on the
number of boundary components of $D$, assume further that none of the
allowed eigenvalues has multiplicity above four. Then the exceptional
angles form a **finite** set. There are only finitely many eigenvalues
in the range, multiplicities below four are excluded by independence,
and Section 3 applies at each remaining eigenvalue after normalization.
In particular all sufficiently small positive angles work uniformly
for this class, without using the first measurement. This assertion
provides no numerical lower bound for the first exceptional angle.

**What worked and what remains.** At multiplicity four, the basis
property transfers the entire set of zero traces between two different
experiments, even across a bounded common component. This makes the
count in (6) possible. At higher multiplicity the two four-dimensional
subspaces can differ. The countable-direction argument then supplies
neither finiteness of obstacles nor a uniform bound in a ball. The
theorem still allows isolated examples at multiplicity four, and it
does not constrain constructions that vary the central region along
with the auxiliary obstacles.
