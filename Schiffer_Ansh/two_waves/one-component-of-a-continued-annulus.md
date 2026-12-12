# One component must produce all the measured fields

Work in the plane at fixed $k>0$. Let $K,W$ be bounded Jordan domains
with $\overline K\subset W$, and let $A$ consist of finitely many
pairwise separated bounded Jordan domains outside $\overline W$, with
positive separation from it. Allow $A$ to be empty. Take admissible
sound-soft obstacles $K\cup A$ and $W\cup A$ with connected exteriors.
Suppose the region between the two walls has a conformal parametrization

$$
 F:\{a<|t|<b\}\longrightarrow W\setminus\overline K
$$

regular and one-to-one on a neighborhood of the closed annulus, taking
the inner circle to $\partial K$. Assume $F$ is holomorphic on
$\mathbb C^*=\mathbb C\setminus\{0\}$. Both ends can be essential
singularities. In particular we allow infinitely many positive and
negative Laurent coefficients.

**Theorem.** Suppose the two full far fields agree for each of a
nonempty finite list of incident plane waves. There is **one component**
$B$ of $K\cup A$ such that scattering by $B$ alone gives the same
total fields on the exterior of $K\cup A$ for every wave on the list.
For every other component the fields extend through it as Helmholtz
solutions vanishing on its boundary.

In particular, for two distinct prescribed directions every removed
component must have a Dirichlet eigenspace of real dimension at least
four at $k^2$. If $K$ is removed, the same is true of $W$. If any two
components of $K\cup A$ have multiplicity less than four (including
zero), matching is impossible. Even for a single direction, two or
more common disks of arbitrary radii are impossible. Combining the
result with the earlier single-disk theorem excludes even one disk.

The proof uses both walls to extend the total field to the punctured
parameter plane, then keeps track of which local solutions there give
the same physical solution. Using all fields together ensures a common
choice of $B$.

## 1. A surface carrying the physical fields

Let $E=\mathbb C\setminus\overline{K\cup A}$ and let $U$ be the vector
of the total fields on $E$. By Rellich's lemma and the connectedness
assumptions, $U$ vanishes on both walls. By the
[Fourier extension in Section 2](finite-laurent-annulus-exclusion.md),
which allows infinite Laurent series, $U\circ F$ on the annulus
extends to a real analytic vector $V$ on $\mathbb C^*$ satisfying

$$
             \Delta V+k^2|F'|^2 V=0.
 \tag{1}
$$

We prove that there are holomorphic maps

$$
 G:\mathbb C^*\to\mathbb C^*,\qquad
 \sigma:E\to\mathbb C^*,\qquad
 H:\mathbb C^*\to\mathbb C
 \tag{2}
$$

and a real analytic vector $T$ on $\mathbb C^*$ with

$$
 \begin{gathered}
 H\circ G=F,\quad H\circ\sigma=\mathrm{id},\quad
 T\circ G=V,\quad T\circ\sigma=U,\quad
 \Delta T+k^2|H'|^2T=0,\\
 G=\sigma\circ F\quad(a<|t|<b),\qquad
 H(\xi)=c\xi+c_0+O(1/\xi)\quad(\xi\to\infty),\quad c\ne0 .
 \end{gathered}
 \tag{3}
$$

Here is the construction, including the points where $F'=0$.
Take local charts from the pairs $(F,V)$ and $(\mathrm{id},U)$.
Their first coordinate is the physical projection and the second is
the field. About any point we can write the pair in a local complex
coordinate $u$ as

$$
               (z_0+u^m,\ P(u)), \qquad m\ge1 .
$$

Let $d$ be the size of the subgroup of $m$-th roots of unity under
which the germ of $P$ is invariant. Replace $u$ by $u^d$ and $m$ by
$m/d$. The field in this new coordinate is real analytic. Indeed if
$P=\sum p_{ij}u^i\bar u^j$, then

$$
 4ij\,p_{ij}=-k^2m^2p_{i-m,j-m}\quad (i,j>0)
$$

with negative subscripts giving zero. The pure terms have indices
divisible by $d$ by invariance. The recursion gives divisibility of
both indices of every nonzero term. The descended field solves the
same equation with the new projection, by change of variables off
zero and continuity at zero. We now have a chart in which no
nonidentity rotation preserving the projection preserves the field
as a germ.

Identify points of these reduced charts precisely when a local
biholomorphism takes one pair of germs to the other, preserving both
projection and field. At ordinary points this says that the fields as
functions of physical position agree nearby. Each small reduced chart
embeds in the resulting space. Indeed two different points with equal
projection in the same centered disk differ by an $m$-th root of
unity, and agreement on a neighborhood would imply invariance on the
whole disk. The identifications are open and holomorphic on overlaps.

For the Hausdorff property, only centers over the same $z_0$ require
checking. If two such centers of degrees $m_1,m_2$ cannot be separated,
there are identified points approaching them. With
$l=\operatorname{lcm}(m_1,m_2)$, write the physical projection as
$z_0+\zeta^l$. Up to fixed roots of unity after passing to a
subsequence, the two parameters are $\zeta^{l/m_i}$. Agreement near
an identified ordinary pair gives equality of the two pulled-back
fields on a disk about zero by real analytic continuation. Among
the $l$-th roots of unity the invariance subgroup of each pulled-back
field has size exactly $l/m_i$ by reduction. Thus $m_1=m_2$ and
the centers themselves are identified. This proves separation.
There is a countable atlas since the two original domains admit
countable covers by these coordinate disks and the reductions map
open sets to open sets.

We have obtained a connected Riemann surface $S$ carrying the
projection $H$ and field $T$. The original domains map holomorphically
to it by $G,\sigma$, agreeing on the annulus in the sense of (3).
It is noncompact since $H$ is nonconstant and holomorphic into
$\mathbb C$. By the
[uniformization theorem](https://people.math.harvard.edu/~lurie/937notes/937Lecture34.pdf#page=1)
its simply connected cover must be the plane or the disk. The
nonconstant entire map $G\circ\exp$ lifts to this cover and rules out
the disk by Liouville's theorem. A freely acting discrete group of
plane automorphisms consists of translations, since every affine
automorphism with slope different from one has a fixed point. A
rank-two lattice would give a compact surface. Thus $S$ is the plane
or the punctured plane.

In either coordinate $\sigma$ is injective by $H\circ\sigma=\mathrm{id}$.
Near physical infinity it cannot have an essential singularity, by
injectivity and Casorati-Weierstrass applied with a disk of values
already covered elsewhere. Its limit cannot belong to $S$ since
$H(\sigma(z))=z$. In the punctured case invert the coordinate if
necessary so that the limit is infinity. The pole is simple by
injectivity, hence the inverse $H$ has the expansion in (3). If
$S$ were the plane, $H$ would be affine. Then $T\circ H^{-1}$
would extend $U$ through the whole plane. Subtracting each incident
plane would give an entire outgoing solution, necessarily zero,
contradicting the Dirichlet trace. Thus $S=\mathbb C^*$ and (2)–(3)
follow.

## 2. Filling all but one hole

Draw a disjoint smooth Jordan loop in $E$ tightly around each
component, oriented counterclockwise, and enclose them all in a
large circle. The images under $\sigma$ of the small loops are
disjoint positively oriented Jordan curves with disjoint interiors.
Indeed $\sigma$ is conformal and injective on the exterior of these
loops including infinity and fixes infinity on the sphere. The
exterior side therefore maps to the exterior side of each image.
The point zero is inside exactly one image. Equivalently, the winding
of the large image about zero is one by the expansion at infinity,
and is the sum of the small windings by the argument principle.

For any other loop $\Gamma$, $H$ is holomorphic on and inside
$\sigma(\Gamma)$ and maps the boundary bijectively onto $\Gamma$.
The argument principle gives one preimage counted with multiplicity
for every point inside $\Gamma$, and none for exterior points.
Openness excludes an interior point mapping to the boundary. Thus
the inverse continues $\sigma$ conformally throughout the hole.
Composing with $T$ gives the desired extension of all fields. These
extensions agree on the physical collars by (3) and the identity
theorem. Keeping only the component $B$ enclosed by the exceptional
loop gives the same incident and outgoing fields, and the original
zero trace on $\partial B$. Exterior uniqueness proves the claim.

In particular, for a parameter circle in the original annulus
the winding of $G$ about zero is $1$ if $B=K$ and $0$ otherwise.
The corresponding physical loop surrounds $K$ alone. We will use
this conclusion even if $G$ is far from injective elsewhere.

## 3. Consequences for two waves and for disks

The extended solutions on a removed component have zero trace and
are independent in their four real and imaginary parts for two
distinct waves. Any real relation there would propagate throughout
the exterior of $B$ and contradict the
[independence argument including opposite waves](two-prescribed-annulus.md).
If $K$ is removed this applies also to the whole of $W$, since the
field already vanishes on $\partial W$.

No disk can be removed even for one wave. A regular solution in a
disk with zero trace is a finite sum of regular cylindrical harmonics
about its center. Indeed orders $|m|$ larger than $k$ times the radius
are excluded by the radial energy identity, and regularity excludes
the singular radial solutions. Such a finite sum extends to an entire
field decaying at infinity, whereas the total field has modulus tending
to one there. Continuation gives a contradiction. Therefore at most
one disk can occur among the components of $K\cup A$.

If a disk occurs, it must therefore be $B$. But then $B$ and
$W\cup A$ would be distinct obstacles having the same pattern for a
single plane wave, excluded by the
[single-ball uniqueness theorem](../scratchpad/soft-disk-angular-fibers.md).
More generally any component already known to be identifiable from
one of these directions cannot play the role of $B$.

**Outcome.** This excludes all constructions using even one
auxiliary disk whenever the common annulus map is holomorphic on the
punctured plane. The result also reduces any number of matched plane
waves to one and the same remaining component. It does not exclude
a second zero wall around that one component, or a separate component
on whose boundary its fields already vanish. An annulus map defined
only on a collar need not provide the entire map used in Section 1.
