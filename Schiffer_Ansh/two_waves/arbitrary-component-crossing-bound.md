# Counting crossings on any number of planar components

Fix $k>0$, a planar sound-soft obstacle $D\subset B_R$ and one
incident direction $d$. Use bounded closed solids with $C^2$
boundary and connected exterior. Consider all obstacles $H$
giving the same complete complex far field for that wave.
In particular the bounds apply to every simultaneous match
for two prescribed waves, with no separation requirement.

Call a transverse crossing of $\partial D,\partial H$ exposed
when it is on the boundary of the unbounded common exterior.
Its angle is $p_x\pi/q_x$ in lowest terms, $q_x\ge2$, by
[continuation through the crossing](../scratchpad2/transverse-crossing-descent.md)
and the leading harmonic term. Supplementary angles give
the same denominator. Select any finite set of distinct exposed
points $x$, using any one matching competitor at each point.
Put $S=\max(1,kR)$. For a component $A$ of the reference solid
write
$$
               b_A=\sum_{x\in\partial A}(q_x-1)
$$
over the selected points.

**Theorem 1.** With an absolute constant $C$,
$$
                      \sum_A (b_A-2)_+\le C S^4 .               \tag{1}
$$
In particular all possible crossing denominators are bounded by
$3+CS^4$. The sum of the denominators over all distinct exposed
points with $q_x\ge4$ is at most $4CS^4$, without counting a
point more than once. If several choices are possible, one may
use the largest denominator at each point.

**Theorem 2.** If for each selected point the competitor used
there has connected joint exterior with $D$, then
$$
                       \sum_x q_x\le C' S^4 .                    \tag{2}
$$
This counts the union over **all** such competitors, including
right-angle crossings. There is no a priori size bound on the
competitors, component count bound on either side, or convexity
assumption. For a connected reference (2) already follows
from (1) without the joint exterior condition.

The [earlier crossing count](crossings-from-exterior-fields.md)
counts on one component at a time and gives sharper estimates
for special shapes. Here we need a uniform large-circle count
independent of the reference shape and a planar count with a
vertex for each of several components.

## 1. Finding a moderately large circle with few zeros

Translate, rotate and scale so $k=1$ and $D\subset B_S(0)$.
Write $U=e^{id\cdot x}+w$ for the total field. We prove that
for every $|c|=1$, the real field $f=\Re(cU)$ has at most
$C S^4$ distinct zeros on some circle
$$
                       A S^2<r<2 A S^2                          \tag{3}
$$
where $A$ is a sufficiently large absolute constant. The radius
can depend on the field. In particular this circle encloses $D$.

Use [Theorem 2 of the planar enclosure estimate](unrestricted-planar-enclosure.md).
In the expansion
$$
 w=\sum_{m\in\mathbb Z}a_m H_{|m|}^{(1)}(r)e^{im\theta}
$$
we have $\sum_m|a_m|^2\le C S^4$ and
$$
              \sup_{|x|=4S} (|w|+|\nabla w|)
                                    \le \exp(C S^4\log(2S)).      \tag{4}
$$
For (4) apply the cited circle bound with enclosing radii
between $S$ and $2S$, then use the interior gradient estimate
in the resulting annulus.

We need both upper and lower bounds on the angular trace.
If $d$ makes angle $\alpha$ and $m>0$, its real incident
coefficient at frequency $m$ is $b_m J_m$ where
$b_m=e^{-im\alpha}\Re(c i^m)$. Choose a parity for which
$|b_m|\ge1/\sqrt2$. There is a positive index of that parity
with $m\le C_1 S^4$ and $|a_m|\le1/4$, by the square sum
bound with a sufficiently large absolute $C_1$. Hence for
the Fourier coefficient $f_m$,
$$
 f_m(r)=\frac{b_m+c a_m}{2}H_m^{(1)}(r)
       +\frac{b_m+\bar c\,\bar a_{-m}}{2}H_m^{(2)}(r),
$$
the coefficient of the outgoing Hankel function has absolute
value bounded below by a positive constant.

For real $r\ge1$ the Hankel functions of orders zero and one
are bounded. The order recurrence and derivative formula
$H_{m+1}=2mH_m/r-H_{m-1}$, $H_m'=mH_m/r-H_{m+1}$ give
$$
       |H_m^{(2)}(r)|+|(H_m^{(2)})'(r)|
                          \le \exp(C(m+1)\log(2+m)).
$$
For example one may propagate a bound on consecutive orders
by a factor $2m+1$ at each step. The
[Hankel Wronskian](https://dlmf.nist.gov/10.5.E5)
has modulus $4/(\pi r)$. Pairing $f_m$ with $H_m^{(2)}$ at
$r=3AS^2/2$ therefore gives
$$
           |f_m(r)|+|f_m'(r)|\ge\exp(-C S^4\log(2S)).
$$
The interior gradient estimate on unit disks bounds the left
side by a constant times the supremum of $|f|$ in (3).
Consequently there is a point $(r_0,\theta_0)$ there with
$$
              |f(r_0,\theta_0)|\ge\exp(-C S^4\log(2S)).          \tag{5}
$$

At this radius the angular trace extends holomorphically to
$|\Im\theta|\le L=4\pi+\log(2S)$ with bound
$\exp(C S^4\log(2S))$. To see this, use the exterior Green
representation on the circle $|y|=4S$ with (4).
For $e(\theta)=(\cos\theta,\sin\theta)$ the squared distance
in the kernel becomes
$$
              r_0^2+|y|^2-2r_0 e(\theta)\cdot y .
$$
With $A$ fixed sufficiently large it differs from $r_0^2$
by at most $r_0^2/2$ throughout the strip, since
$|e(\theta)|\le C e^L$. The square root is holomorphic there
and stays within a fixed multiple of $r_0$ in the right half
plane, with modulus at least $r_0/\sqrt2$. The order zero
Hankel function and its derivative are bounded there by
$\exp(C r_0)$, directly by integrating the Bessel equation
along the straight segment from $r_0$ with bounded system
coefficients. The additional factor for a normal derivative
is bounded by $C e^L$. The incident exponential is bounded by
$\exp(Cr_0 e^L)$. For the real part use
$(cU(\theta)+\bar c\,\overline{U(\bar\theta)})/2$.

Jensen's inequality for zeros centered at $\theta_0$ now
bounds the number of zeros in the disk of radius $L/2$ by
$C S^4\log(2S)$, using (5) and the preceding upper bound.
Each distinct zero in a period has at least $\lfloor L/(2\pi)\rfloor$
real translates in that closed disk. Dividing gives the claimed
$C S^4$ count. The growing strip is what removes the logarithm.

## 2. Counting at all components simultaneously

Take $c=1$, for example. For each crossing the analytic
continuation of $f$ to a full disk has positive order $n_x$
divisible by $q_x$. It cannot vanish identically since the
incident part does not decay. In a small fluid semicircle
there are $n_x$ sectors in order with alternating strict signs,
as follows from the homogeneous leading sine polynomial.
One can take a radial spoke in the middle of each sector,
of strict sign except at the crossing. Make the neighborhoods
pairwise disjoint.

On each material component with $b_A>2$, read these lists
in cyclic boundary order, orienting each consistently with
the boundary. Keep one spoke per run of identical signs.
There are then an even number $m_A$ of spokes with alternating
signs, and
$$
                m_A\ge\sum_{x\in\partial A}(n_x-1)\ge b_A .
$$
In particular $m_A\ge4$. Ignore the other components.
Let $M$ be the number of retained components and $N$ the
number of different connected sign domains in the physical
exterior reached by the retained spokes. All the crossing
data use the **same real field of $D$** even though the
competitors can differ.

There is a planar bipartite graph with $M+N$ vertices and
$\sum m_A$ edges. In the material join the crossing points
of each component to an interior vertex by an embedded star
in boundary order. Each component is a closed Jordan region
since the boundary is smooth and the exterior connected.
Inside each open sign domain join its spoke endpoints by
an embedded tree. Stop each spoke at first contact with
that tree. Contract the trees and the material stars, keeping
the exterior spokes as edges. Signs alternate at every material
vertex in the resulting cyclic order, since the spokes at
a crossing were consecutive and the star approached from
inside the material.

In each connected component of this graph a two-edge face
between parallel edges is impossible, since consecutive edges
at the material vertex end in domains of opposite signs.
A two-edge face traversing one bridge twice would require
a whole connected component with just that edge. Thus all
faces have length at least four, with bridges counted twice.
Applying Euler's formula separately to the connected components
gives
$$
            \sum_A(b_A-2)_+\le\sum_{A:\,b_A>2}(m_A-2)\le 2N .      \tag{6}
$$
This also holds for the empty graph.

Each of the $N$ sign domains confined inside the circle found
in Section 1 costs area at least $\pi j_{0,1}^2$ by
Faber–Krahn at frequency one. Indeed truncation of the signed
field away from zero on the domain gives the zero Sobolev
trace and the Rayleigh quotient is one. Every other domain
has a path from a retained spoke to that circle with strict
sign. These domains use distinct connected arcs of the
nonzero circle trace. Their number is therefore at most
one plus its zero count. The area enclosed is at most
$4\pi A^2 S^4$, giving $N\le C S^4$ and (1).

For a point with $q_x\ge4$, $q_x\le4(q_x-3)$.
On each component the sum of these $q_x-3$ is at most
$(b_A-2)_+$. This proves the stated corollary for all such
points.

The same argument also bounds the sum of $n_y-1$ over the
interior singular zeros of $f$ in $B_S\setminus D$ where
$n_y$ is the vanishing order. Indeed at each such point
one may add a vertex with $2n_y$ alternating spokes, increasing
the left hand cost in (6) by $2n_y-2$. Use finite subsets first.

## 3. Connected joint exteriors

If $A$ contains a chosen crossing point with competitor $H$,
then $A$ has an open material difference from $H$ in the
exterior of $H$ by transversality. With connected joint exterior,
each component of $\operatorname{int}D\setminus H$ is a
Dirichlet region at $k^2$ for the total field of $H$.
Indeed that field vanishes on the boundary in the fluid of
$H$ by equality with the field of $D$ from the joint exterior,
and it vanishes on its own wall. Truncations away from zero
give the zero trace and the field is nontrivial by continuation.
In particular one such region lies inside $A$, so in the
scaled coordinates $|A|\ge\pi j_{0,1}^2$. This argument needs
only **one** of the selected competitors at each component.

Consequently at most $S^2/j_{0,1}^2$ components have a chosen
crossing in this case. Adding back the two units per component
in (1), and using $q_x\le2(q_x-1)$, proves (2).

[Checks](check_component_crossings.py) test parity selection,
the outgoing coefficient, the complex distance bound and the
per-component counting inequalities.

**What worked.** On a circle of radius comparable to $S^2$
one can use a complex angular strip of width comparable to
$\log(2S)$. A Wronskian bound prevents the entire real trace
from being too small throughout that annulus. A graph with
multiple material vertices then accounts for the crossings
using one circle for the whole obstacle.

**Where this stops.** For arbitrary disconnected joint
exteriors the estimate allows a cost of two per material
component. Thus (1) alone does not bound the total number
of points of denominator two or three as the component
count varies. Neither count excludes a single permitted
crossing or a nested pair.
