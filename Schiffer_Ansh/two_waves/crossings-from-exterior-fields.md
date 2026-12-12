# Counting all exposed crossings from the measured exterior fields

Let $D$ be a bounded planar sound-soft obstacle with $C^2$ boundary
and connected exterior. Fix $k>0$ and two distinct incident plane
waves. Consider **all** admissible competitors with the same two
full complex patterns. Take any nonempty finite set $P$ of distinct
points on one boundary component of $D$ where a competitor crosses
it transversely on the frontier of the unbounded common exterior.
The competing obstacle may vary with the point. At a point with
several crossings select one, and write its angle in lowest terms
as $p_x\pi/q_x$. The angle is rational in units of $\pi$ as recalled
below. Replacing the angle by its supplement leaves $q_x$ unchanged.
Set

$$
 B_h(P)=\sum_{x\in P}(q_x-1)+(h-1)\max_{x\in P}q_x .
 \tag{1}
$$

Here $h=4$ uses two waves and $h=2$ uses just the first. Write
$j=j_{0,1}$ for the first positive zero of $J_0$.

**Theorem 1.** Suppose $D$ lies strictly inside the circle of radius
$a$ about the origin. Let $V$ be the real span of the four real
and imaginary parts of the total fields of $D$. Write $z(f,b)$
for the number of distinct zeros of $f$ on the circle of radius
$b$, with value infinity for an identically zero trace. For every
$a'>a$,

$$
  1+\left\lceil B_4(P)/2\right\rceil
   \ \le\ \sup_{0\ne f\in V}\ \inf_{a<b<a'}
      \left(\frac{k^2(\pi b^2-|D|)}{\pi j^2}
                          +\max(1,z(f,b))\right)<\infty .
 \tag{2}
$$

The circle traces can be recovered from the two measured patterns
by the outgoing Fourier expansion outside an enclosing disk. One
can omit the subtraction of $|D|$ if the area is unknown. The same
statement holds for one wave with $B_2$ and the span of its two
real components. In particular (2) allows opposite directions.

**Theorem 2.** Assume $D$ is a Jordan domain star-shaped about an
interior point, contained in a disk of radius $R$ about that point.
Write $K=\operatorname{conv}(\overline D)$ and $S=\max(1,kR)$.
There is an absolute constant $C$ such that

$$
 1+\left\lceil B_2(P)/2\right\rceil
       \le \frac{k^2(|K|-|D|)}{\pi j^2}+C S^{5/3}.
 \tag{3}
$$

In particular for a convex $D$ both the number of exposed crossing
points and the largest denominator are $O(S^{5/3})$. This controls
the union of the points over all competitors, without bounds on
their sizes or shapes. The result is uniform even for a single
prescribed wave. For two waves (3) holds with $B_4$ in place of
$B_2$ and constant $C_\delta$ whenever

$$
                       S|d_1+d_2|\ge \delta>0 .
 \tag{4}
$$

There is no lower bound on $|d_1-d_2|$. For opposite or nearly
opposite directions the one-wave estimate still applies and
$B_4\le2B_2+1$. The constants in (3) are qualitative.

## 1. From a crossing to several regions of constant sign

At each chosen crossing all the native fields extend analytically
and are zero on both wall arcs by
[analyticity at an exposed transverse crossing](../scratchpad2/transverse-crossing-descent.md).
The real span has dimension $h$ by
[independence for two waves](two-prescribed-eigenspaces.md), with
the same proof for one. Every nonzero combination has a leading
homogeneous harmonic polynomial at the crossing. Its degree $n_x$
is positive, and it vanishes on both tangent lines. Thus the angle
is rational in units of $\pi$, $q_x\ge2$, and $q_x$ divides $n_x$.
At any one degree the space of possible leading terms is at most
one-dimensional by vanishing on the first line.

At a point maximizing $q_x$ cancel successively the possible terms
of degrees $q_x,2q_x,\ldots,(h-1)q_x$. This costs at most $h-1$
real linear conditions. A surviving nonzero $f$ has order at least
$h q_x$ there, and order at least $q_y$ at every other selected point
$y$. In particular

$$
                       \sum_{x\in P}(n_x-1)\ge B_h(P).
 \tag{5}
$$

In disjoint little exterior half-neighborhoods mark $n_x$ points
of alternating sign in order on a small semicircle at each crossing.
This follows from the leading sine polynomial by using the middle
of each sector. The radii can be as small as desired. Read the
marks cyclically along the component, reversing each local list
as necessary to follow the same orientation. The number of sign
changes, including the return to the start, is even and at least
the sum in (5). Keep one mark from each run. If the resulting count
is $2l$, these marks meet at least $l+1$ different nodal domains
of $f$ in the whole exterior.

Here are details of the last assertion. Draw spokes from a point
inside the material component to the retained marks. For the
exterior portion use the rays from the corresponding crossing to
the marks, on which the signs are strict except at the crossing.
Keep the rays meeting at the crossing. Join the crossing points on the **material**
side by an embedded star from the interior point, in boundary order.
Join marks belonging to the same exterior sign domain by a tree
inside that domain. Stop each exterior spoke at first contact with
its tree. The trees avoid the material since they lie in the open
exterior. Contract each tree and contract the material star,
including the crossing points, to one vertex. The exterior spokes
at each crossing are consecutive in the resulting cyclic order,
since the edge to the interior star lies on the material side.
This gives a planar bipartite graph with $2l$ edges, alternating
signs at the central vertex, and no face of length two. Euler's
formula proves the count, just as in the
[interior sector argument](four-nodal-domains.md). The construction
with the material star needs no separation of the starting points.

Any of these domains lying wholly in $B_b$ has area at least
$\pi j^2/k^2$ by extension of the restriction by zero and
Faber–Krahn. Indeed the field vanishes on its finite boundary and
truncations away from zero are compactly supported in the domain.
Every other domain has a path from a mark to the circle with
strict sign, so their number is at most $\max(1,z(f,b))$ when the
trace is nontrivial. This proves the first inequality of (2).
For each unit coefficient vector there is some $b\in(a,a')$ with
nontrivial trace by unique continuation. On that fixed circle
the zero count stays bounded in a neighborhood of the vector
by holomorphic extension in the angle and the argument principle
on small disks around the finitely many real zeros. Compactness
of the coefficient sphere proves finiteness.

## 2. Uniform control outside a star-shaped obstacle

Scale to $k=1$, translate the star center to zero, and continue to
write $D,K$ for the scaled sets. Thus $D\subset B_S$. Write $f$
as the real part of a complex total field $U=p+w$ with incident
combination $p$ and outgoing $w$. We choose a normalization below
so that $|p|+|\nabla p|\le C$ on $B_{4S}$.

First we record the uniform estimates

$$
 \|U\|_{H^1(B_{3S}\setminus\overline D)}
       + \|r^{-1}\partial_\theta w\|_{L^2(r>4S)}\le C S .
 \tag{6}
$$

Take a smooth radial cutoff $\chi$ equal to one up to $2S$ and
zero beyond $3S$, by scaling a fixed cutoff. Let $v=w+\chi p$.
It is outgoing, zero on $\partial D$ and satisfies
$(\Delta+1)v=F=2\nabla\chi\cdot\nabla p+p\Delta\chi$ with
$\|F\|_2\le C$. Put

$$
  Mv=x\cdot\nabla v+(1/2-i\max(r,4S))v .
$$

By differentiation the divergence of
$2\Re(\overline{Mv}\nabla v)+x(|v|^2-|\nabla v|^2)$ equals
$2\Re(\overline{Mv}F)$ plus

$$
 \begin{cases}
 |\nabla v|^2+|v|^2,&r<4S,\\
 |\partial_r v-iv|^2+r^{-2}|\partial_\theta v|^2,&r>4S .
 \end{cases}
$$

The vector field is continuous at the joining circle. Its flux
at infinity tends to zero by the outgoing expansion, as in the
[exterior multiplier calculation](../scratchpad/winding-error.md).
The flux out of the fluid at the obstacle is
$-(x\cdot\nu)|\partial_\nu v|^2\le0$ with $\nu$ pointing out of
the material. Integration bounds the sum of the positive terms by
$CS\|v\|_{H^1(B_{4S}\setminus\overline D)}$. This proves (6).
It uses no lower bound on $x\cdot\nu$ and no perimeter estimate.

For any unit vector $n$ there is a real point $y$ satisfying

$$
  |y|\le C S,\qquad y\cdot n\ge 4S,\qquad |f(y)|\ge c>0 .
 \tag{7}
$$

Here and below constants may depend on $\delta$ in the two-wave
case. To prove this take $L=A S$ with a sufficiently large fixed
$A$. In the one-wave case use $p=c_1 e^{id_1\cdot x}$ with $|c_1|=1$.
For two directions take $p$ in the basis

$$
 e^{id_1\cdot x},\qquad
 \frac{e^{id_2\cdot x}-e^{id_1\cdot x}}
      {\min(1,L|d_2-d_1|)}
$$

with squared absolute coefficients summing to one. The basis change
is invertible over the complex numbers and the stated incident
bound on $B_{4S}$ follows by the mean value theorem, uniformly for
$A\ge4$.

On the sector $1<|z|<2,\ z\cdot n>|z|/2$, the $L^2(dz)$ norm of
$e_\theta^\perp\cdot\nabla\Re p(Lz)$, with the gradient taken
in physical coordinates and $e_\theta^\perp$ the unit angular
vector at $z$, is bounded below independently of large $A$.
For a proof by contradiction take $A\to\infty$ and pass to limits
of directions, coefficients and $n$, using a fixed smaller open
sector. If $L|d_2-d_1|\to\infty$, the four frequencies
$\pm Ld_j$ separate pairwise by distances tending to infinity,
using (4) for the sums. Cross terms in the squared norm vanish
by the Riemann–Lebesgue lemma. The diagonal terms cannot all vanish,
since the limiting change of coefficients is invertible and no
angular factor $e_\theta^\perp\cdot d_j$ vanishes on an open sector.
The same argument treats one wave.

Otherwise write $L(d_2-d_1)=t e$ with $e$ a unit vector and pass
to limits $t\to t_0\ge0,\ e\to e_0,\ d_1\to d_0$. After removing
the common oscillation $e^{iLd_1\cdot z}$ the complex angular
derivative tends uniformly on the smaller sector to

$$
 i(e_\theta^\perp\cdot d_0)
  \left(c_1+c_2\,\frac{e^{it_0 e_0\cdot z}-1}{\min(1,t_0)}\right),
$$

where the fraction means $i e_0\cdot z$ at zero and the $c_j$
are limiting coefficients. The extra differentiated direction
difference tends to zero. The displayed amplitude is nontrivial.
The real part after restoring the oscillation has limiting squared
norm half the squared norm of this amplitude by the same averaging.
This proves the lower bound also as the directions coalesce.

Returning to $x=Lz$, the incident angular derivative has norm at
least $cL$ there. The scattered contribution costs at most $CS$
by (6), so choosing $A$ large gives norm at least $cL/2$ for the
total. The interior energy estimate for $\Delta f+f=0$ bounds this
by a constant times the $L^2$ norm of $f$ on the sector enlarged
by distance one. The enlarged set has area $O(L^2)$ and lies in
$y\cdot n\ge4S$. This proves (7).

## 3. Counting regions near the convex hull

Choose $1\le t\le S$. Denote by $K_t$ the points of distance at
most $t$ from $K$. We show that the number of sign domains in the
spoke argument reaching $\partial K_t$ is at most $C S^3/t^2$.
This estimate is uniform in the chosen normalized real combination.

**A circle with few zeros.** At $x_*\in\partial K_t$ let $x_0$
be its nearest point in $K$ and $n=(x_*-x_0)/t$. Use coordinates
centered at $x_0$ with real axis $n$, so $K$ lies in the closed
left half-plane and $x_*=t$. We claim that some circle centered at
$x_*$ of radius between $t/16384$ and $t/4096$ has at most

$$
                         C S^2/t
 \tag{8}
$$

real zeros of $f$.

Write the two independent complex coordinates as $Z=X+iY$ and
$W=X-iY$. For any fixed $b>1$ the continuation $\widehat f(Z,W)$
from $W=\bar Z$ is holomorphic and bounded by $\exp(C_b S)$ on

$$
   \Re Z,\Re W>t/8,\qquad |Z|,|W|< 3bS .
 \tag{9}
$$

Here is a verification independent of the geometry of the wall.
The incident part has the bound directly. In the single-layer formula
for the scattered field use the normal derivative of the total field
as density, up to sign, which follows from Green's identity and the
zero total trace. In the kernel at a source point $s$ the continued
squared distance is $(Z-s)(W-\bar s)$. The logarithm is the sum
of the two right-half-plane logarithms. This agrees with the physical
value on the real slice. Multiply this kernel in the **source**
variable by a smooth cutoff equal to one near the wall and supported
in the region $\Re s<t/16$ and in the disk of radius $3S$ about
the original star center. Its first derivatives may be bounded by an
absolute constant since $t,S\ge1$. On the support the two factors
have real part at least $t/16$. The kernel and its first source
derivatives are bounded by $\exp(C_b S)$ by the order-zero Hankel
series, since the product has size at most $C_b S^2$ and its
logarithm is $O_b(1+\log S)$. Equivalently the entire power series
next to the logarithm have coefficients bounded by
$C^{j+1}(1+j)/(j!)^2$. Pair the cutoff kernel with $\partial_\nu U$
by integration by parts in the exterior of $D$. The resulting
volume terms use only $U,\nabla U$ and the test function and its
gradient, so (6) proves the bound. The conjugate field has the
same bound by interchanging and conjugating the variables. Taking
the half sum gives (9) for the real field.

In the new coordinates the point $y$ of (7) has $\Re y\ge3S$ and
$|y|\le C_0 S$ with a uniform $C_0$. Choose $b$ sufficiently
large in terms of $C_0$. The disk

$$
        \mathcal D=\{Z:|Z-bS|<bS-t/8\}
$$

then contains $y$ with distance at least $c S$ from its boundary,
by expanding $|y-bS|^2$. It also contains $z_0=t(1+1/8192)$.
Let $\phi$ map the unit disk conformally onto $\mathcal D$ with
$\phi(0)=z_0$ and $\phi(\alpha)=y$ for real $0<\alpha<1$, by
choosing the rotation. We have

$$
  1-\alpha\ge c t/S,\qquad
  |\phi(u)-z_0|\le 3t |u|\quad(|u|\le1/10).
 \tag{10}
$$

Indeed, normalize $\mathcal D$ to the unit disk by translation and
scaling, sending $z_0,y$ to $a_0,a_1$. Then
$1-|a_0|\asymp t/S$ and $1-|a_1|\ge c$. Use
$1-\alpha^2=(1-|a_0|^2)(1-|a_1|^2)/|1-\bar a_0 a_1|^2$.
For the second inequality the disk automorphism formula bounds
the difference by $(bS-t/8)(1-|a_0|^2)|u|/(1-|u|)$, which gives
the stated constant.

The holomorphic function

$$
       h(u)=\widehat f\big(\phi(u),\overline{\phi(\bar u)}\big)
$$

has modulus at most $M=\exp(C_b S)$ and $|h(\alpha)|\ge c$.
For real $u$ it is the physical $f(\phi(u))$. Let $\eta=10^{-5}$
and $m=\max_{[-\eta,\eta]}|h|$. We claim

$$
                           m\ge \exp(-C S^2/t).
 \tag{11}
$$

If $\alpha\le\eta$ this follows at once. Otherwise in the disk slit
along $[-\eta,\eta]$ compare $\log |h|$ with

$$
 \log m+(\log M-\log m)\,
 \frac{\log|u/\eta+\sqrt{(u/\eta)^2-1}|}
      {\operatorname{arcosh}(1/\eta)} ,
$$

with the branch for which the modulus inside the logarithm exceeds
one. The fraction is zero on the slit and at least one on the unit
circle, since $u/\eta=(w+w^{-1})/2$ for the expression $w$ inside
the modulus. The comparison follows by the maximum principle, or
by first using slightly smaller disks. At $\alpha$ the fraction is
$\operatorname{arcosh}(\alpha/\eta)/\operatorname{arcosh}(1/\eta)$,
whose difference from one is at least $c(1-\alpha)$ by integration
of the derivative. Equations (7) and (10) give (11).

By (10) the point attaining $m$ lies at a distance $\rho$ between
$t/16384$ and $t/4096$ from $x_*$. On the circle of this radius
the angular continuation is

$$
             \widehat f(t+\rho e^{i\theta},t+\rho e^{-i\theta}).
$$

It obeys (9) for $|\Im\theta|\le2\pi$ since $e^{2\pi}< 600$.
Center a complex angular disk at the angle attaining $m$. Jensen's
inequality between radii $\pi$ and $2\pi$ bounds the number of
zeros on a full real turn by $\log(M/m)/\log 2$, proving (8).

**Finishing the count.** The perimeter of $K_t$ is at most
$2\pi(S+t)$ by convexity and inclusion in $B_{S+t}$. Cover its
boundary by $O(S/t)$ disks of radius $t/16384$ with centers on
that boundary, by taking equally spaced arclength marks with spacing
strictly smaller than this radius. Replace each radius by the one
just constructed. All these larger disks miss $K$. Choose the
original sign marks sufficiently near $\partial D$ to miss them
also. A sign domain from the spoke argument which reaches
$\partial K_t$ has a path from a mark entering at least one disk.
It therefore meets a boundary circle in an open interval of strict
sign. Counting those intervals by (8) proves the asserted
$C S^3/t^2$ bound.

All other represented domains are bounded inside $K_t\setminus D$.
They have area at least $\pi j^2$ apiece in the scaled variables.
The area of $K_t\setminus K$ is at most $2\pi S t+\pi t^2$ by
the convex parallel body formula, or by integrating the perimeter
bound from zero to $t$. Consequently

$$
  1+\lceil B_h(P)/2\rceil
      \le \frac{|K|-|D|}{\pi j^2}
                + C\big(St+S^3/t^2\big).
$$

Taking $t=S^{2/3}$ and restoring the original scale proves (3)
and its two-wave version.

**Outcome.** The four real fields strengthen the cost at the largest
denominator in (2), where the measured traces handle every pair.
For a star-shaped reference the angular energy estimate controls a
remote part of the field independently of the competitor. The
continuation through a supporting half-plane lets us count on circles
close to the convex hull. At opposite incidence a nonzero real
combination of four fields can have zero incident part, so the
uniform lower estimate (7) for the four-dimensional space was used
only under (4). The result bounds the number and angles of exposed
transverse crossings. It does not rule out a remaining allowed
crossing or a nested pair without crossings.
