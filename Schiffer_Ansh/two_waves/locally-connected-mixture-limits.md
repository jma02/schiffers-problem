# Finiteness over mixtures for planar limits with countably many local pieces

Let $D$ be a planar sound-soft obstacle, $k>0$ and $P,Q$ two
distinct incident plane waves at $k$, possibly opposite. Use
bounded nonempty closed solids with $C^2$ boundary and connected
exterior. Consider all such $H$ with full complex far field

$$
 F_H(\alpha P+\beta Q)=F_D(\alpha P+\beta Q)
              \qquad\text{for some }[\alpha:\beta]\in\mathbb{CP}^1 .
                                                                  \tag{1}
$$

**Theorem.** Suppose distinct such $H_j$ satisfy

$$
 \sup_{x\in H_j}\operatorname{dist}(x,K)+
 \sup_{x\in\partial K}\operatorname{dist}(x,H_j)\to0               \tag{2}
$$

for a nonempty compact $K$ with connected complement $E$.
Then there are arbitrarily small closed disks $R$ in which
$K\cap R$ has **uncountably many distinct components meeting
both the concentric disk of half the radius and $\partial R$**.

Consequently (2) is impossible in each of the following cases.

* $\partial K$ has $\sigma$-finite one-dimensional Hausdorff
  measure, meaning it is a countable union of sets of finite
  length.
* $K$ has only countably many nonsingleton components and each
  of those is locally connected. Any number of point components
  is allowed.
* $\partial K$ is covered by countably many locally connected
  compact subsets of $K$.

Indeed only countably many disjoint components can have interior,
and each remaining component in the theorem lies in $\partial K$.
A connected set spanning the indicated distance has length at
least that distance by radial projection. This proves the first
exclusion. For either of the others a locally connected compact
subset of $K$ can meet only finitely many components of $K\cap R$
**inside the half disk**. Cover its part there by finitely many
relatively open connected neighborhoods in that compact set,
each contained in $R$.

**Corollary.** There are only finitely many matches (1) with a
given upper bound on the number of boundary curves and a given
upper bound on total perimeter. There is no bound on the curvature,
no lower bound on the distance between pieces and no restriction
on the fluid hidden in the limit. More generally each boundary
curve can instead have a parametrization on $[0,1]$ with a fixed
common modulus of continuity, still with bounded curve count.

Indeed all matches lie in a
[common ball](one-equal-amplitude-measurement.md). From an infinite
sequence take a Hausdorff limit of the solids and fill all bounded
complementary components to obtain $K$ satisfying (2). After a
subsequence the number of boundary curves is fixed. Constant
speed parametrizations in the perimeter case are uniformly
Lipschitz. In either case take uniform limits of the
parametrizations by compactness. Their images are in $K$ and
cover $\partial K$. In fact a point there belongs to the original
Hausdorff limit, and arbitrarily close exterior points eventually
miss the solids, forcing boundary approximation. Each limiting
image meets only finitely many components inside the half disk
in the argument above, by subdividing the parameter interval
into finitely many pieces of small image diameter. This gives
the contradiction.

As in the [cavity volume proof](mixtures-at-arbitrary-cavity-volume.md),
outside finitely many complex ratios the list within such a
class is exactly the list matching **both** waves. The issue
here is finiteness of the union as the ratio varies.

## 1. Setup at a nonzero field

We use the notation and proved facts of
[Sections 1, 3 and 4 of the cavity volume proof](mixtures-at-arbitrary-cavity-volume.md).
After extraction and possibly interchanging $P,Q$, the normalized
incidents are $P+(z_*+t_j)Q$ with distinct $0\ne t_j\to0$.
The total fields $u_j$ extended by zero and the unbounded
components $G_j$ of $E\setminus H_j$ satisfy

$$
 u_j=a+t_j b\quad\text{on }G_j,\qquad
 u_i(x)u_j(x)=0\quad(x\in\partial K\cap\overline{G_i\cap G_j},
                         \ i\ne j).                               \tag{3}
$$

Here $a,b$ are analytic in $E$, every compact subset of $E$ is
eventually contained in $G_j$, and the real differential of
$a/b$ has rank two somewhere. The determinant condition
continues in cleared form, so $a/u_i$ cannot have rank at
most one on any open set of $G_i$ where $u_i\ne0$.

There must be some $i$ and $x\in\partial K\cap\overline{G_i}$
with $u_i(x)\ne0$. Otherwise the compactness and boundary
arguments in the cited Sections 3 and 4 force eventual equality
$H_j=K$. Those sections need no chart condition once all the
indicated values vanish.

Choose a small ball around $x$ where a constant rotation makes
$\Re u_i$ strictly positive on the closure. This ball is in
the physical exterior of $H_i$. In it $G_i$ is a union of
components of $E$ restricted to the ball. Choose a point of
$G_i$ close to $x$ and stop the segment to $x$ at its first
hit on $K$. The component containing the segment has a boundary
point inside the ball, and such boundary points are not isolated.
Indeed an isolated one would have a punctured neighborhood
entirely in that component and would be a singleton component
of $K$, excluded there by the
[isolated cluster theorem](isolated-clusters-in-the-limit.md).

Write $u=u_i$ after rotation and let $\psi=\arg u$. This phase
is nonconstant, by the outgoing wave argument in Section 4 of
the isolated cluster proof. Its critical points are isolated
since $\operatorname{div}(|u|^2\nabla\psi)=0$ and the first
nonconstant Taylor term at a critical point is homogeneous
harmonic in two variables. The gradient of this term is nonzero
on the unit circle. Thus we may choose a boundary point as above
where $\nabla\psi\ne0$. Work in an arbitrarily small ball $V$
around that point, keeping $\Re u>0$ on $\overline V$.

For any Helmholtz solution $f$ in a disk use the stream function
$S_f$ defined up to a constant by

$$
 J(f)=\Im(\bar f\nabla f),\qquad
       \nabla S_f=(J(f)_2,-J(f)_1).
$$

It exists since $\operatorname{div}J(f)=0$. Shrink $V$ so that

$$
                      z\longmapsto(\psi(z),S_u(z))               \tag{4}
$$

is one-to-one with continuous inverse on its image on $\overline V$.
This follows from the inverse function theorem since the
gradients are perpendicular with nonzero lengths.

Choose a component $O$ of $G_i\cap V$ with a boundary point in
$V$, using the same segment argument. It is simply connected by
the isolated cluster theorem. Fix a conformal map $\phi$ of the
unit disk onto $O$. We will prove the following assertion.

**Claim.** No open interval of the parameter circle has all its
boundary cluster values in $K$. Here a cluster value at a
parameter point means any limit of $\phi$ along interior points
tending to that point.

## 2. Why the claim gives uncountably many components

Take a closed disk $R$ in $V$ centered at a point of
$\partial O\cap V$, and let $R'$ be the open concentric disk of
half the radius. For each $p\in\partial O\cap R'$ the component
of $K$ through $p$ reaches outside $V$ by the isolated cluster
theorem. Its part in $R$ has a component through $p$ reaching
$\partial R$. Indeed otherwise a relatively open and closed
subset of $K\cap R$ containing $p$ would miss $\partial R$ by
the short-chain argument in that theorem. This subset would
be both open and closed in $K$ as well, a contradiction.

If only countably many such components of $K\cap R$ occur,
then some one of them, $L$, contains a relatively open part of
$\partial O\cap R'$ by the Baire theorem on this locally compact
space. Take a small disk inside $R'$ where $\partial O$ is
nonempty and lies in $L$. There is a straight open segment in
$O$ with endpoint on this part, by first contact from within
the disk.

In the parameter disk the inverse image of the segment accumulates
at a circle point $\xi$. For radii decreasing to zero the open
circular arcs centered at $\xi$ inside the unit disk have images
of length tending to zero along a subsequence. Indeed if $\ell(r)$
is image length, Cauchy–Schwarz in polar coordinates gives

$$
           \int_0^1\ell(r)^2\,\frac{dr}{r}
                   \le 2\pi\int_{\mathbb D}|\phi'|^2
                   =2\pi |O| .
$$

These arcs meet the inverse segment for all small radii. The
meetings tend in physical space to its boundary endpoint, since
every initial compact subsegment has compact preimage. Choose
one arc of finite, sufficiently small image length. Its image
$\Gamma$ stays within the small disk, with both endpoint limits
in $L$ by finite length. They may coincide.

The arc divides $O$ into two parts by the disk parametrization.
One of the two is contained in $R$. To see this, if each had
a point outside $R$, connect those two points in $O$ by a
compact path crossing $\Gamma$ transversally once and otherwise
missing it. This is possible by using the two sides in the
parameter disk. Close $\Gamma$ between its endpoint limits
by a polygonal path arbitrarily near $L$ missing the compact
crossing path. Such a path exists by connectedness of $L$ and
its positive distance from the crossing path. Use a constant
path for coinciding endpoints. Keep the closing path in a
slightly enlarged disk still missing the two outside points.
The winding number of this closed curve is zero at both points,
yet changes by one in absolute value along the crossing path,
a contradiction.

The side contained in $R$ gives an open interval on the parameter
circle with every cluster value in $\partial O\cap R\subset K$.
This contradicts the claim and proves the theorem once the claim
is established.

## 3. Regularity in the parameter disk

Suppose such an interval exists. Use a conformal change of
parameter to work above a real interval, writing $z=s+it$ with
$t>0$ and keeping the notation $\phi$. We do **not** assume
boundary continuity of $\phi$. Set

$$
 A=a\circ\phi,\qquad U=u\circ\phi,\qquad W=k^2|\phi'|^2.
$$

Use the same initial rotation for $a,b$ as for $u_i$. We have
$\Delta A=-WA$ and $\Delta U=-WU$. The potential $W$ is
subharmonic and integrable locally up to the interval by
injectivity and the area formula. In particular
$t|\phi'(s+it)|\to0$ uniformly on compact subintervals by
the disk mean estimate.

We detail the use of the earlier estimates to avoid assuming
a boundary value of the map. The
[uniform doubling estimate](planar-doubling-along-fluid-paths.md)
passes to $a$ on disks with fourfold enlargement in $E$, by (3).
Along a vertical descent from a fixed height, Koebe distortion
and the quarter theorem transfer each halving of the height
to a bounded number of overlapping such disks, as in
[Section 2 of the cavity volume proof](mixtures-at-arbitrary-cavity-volume.md).
Thus $|A|\le C t^{-N}$ for some $C,N$ on a shorter strip.

For $j\ne i$ clip $u_j$ to $G_j$, setting it zero elsewhere.
Let $w_j$ be its modulus composed with $\phi$. On the part of
the strip mapped to $G_j$ its complex value before taking the
modulus is

$$
               (1-t_j/t_i)A+(t_j/t_i)U.                           \tag{5}
$$

In particular $w_j\le C' t^{-N}$. Each fixed $w_j$ tends
continuously to zero along the interval. Indeed any sequence
of nonzero values approaching it has a subsequence with physical
limit in $K$, and (3) and $\Re u>0$ give zero there. The same
clipping argument as in that Section 2 gives
$\Delta w_j\ge-W w_j$.

For precision, these bounds imply a uniform bound up to a
shorter interval. On a small upper half disk let $d$ denote
radius minus distance from its center. At a positive maximum
of $d^N w_j$ at $z$ with height $t$, the function $w_j$ is bounded
within distance $\eta d$ by $M=(1-\eta)^{-N} w_j(z)$. If $t<\eta d/8$, use the half disk centered on
the diameter directly below that point with radius $\eta d/2$.
The function $w_j+k^2 M|\phi-\phi(z)|^2/4$ is subharmonic
there. Comparison with harmonic
measure gives

$$
       w_j(z)\le M\left(Ct/(\eta d)+k^2\operatorname{diam}(V)^2/4\right).
$$

Only a bound on $\phi$ is used on the diameter. Choose $V$ small
and $\eta$ small with $(1-\eta)^{-N}<2$. This forces $t\ge c d$
at the maximum and the power bound gives the assertion.

Next [Section 1 of the current proof](current-on-a-rough-arc.md)
gives $w_j=O(t)$ uniformly. In detail its Green estimate (3)
applies on a sufficiently small upper half disk with potential
$W$. For $T$ the upper half-plane Green potential of $W$ times
the argument restricted to that half disk, one has $T h\le h/2$
for every positive harmonic $h$ of the upper half-plane. With
$h$ the Poisson integral of the indicator of the complement of
the middle half of the diameter, the boundary bounds give
$w_j\le C h+T w_j$. Iterate using also $T1\le1/2$ and the
uniform bound just obtained. Thus $w_j\le2C h=O(t)$ on a
shorter strip. Taking the pointwise limit and using the gradient
estimate there for the Green potential of $WA$ gives

$$
            A=O(t),\qquad A\in C^1\text{ up to the interval}.      \tag{6}
$$

Neither estimate uses a boundary correspondence.

For every $s$ on a shorter interval and every large $j$ there
is a height $h_j(s)>0$ with

$$
 A(s+i h_j(s))=\lambda_j U(s+i h_j(s)),\qquad
                   \lambda_j=-t_j/(t_i-t_j).                    \tag{7}
$$

Indeed descend from a fixed height whose horizontal interval
is eventually mapped into $G_j$. There must be a first exit
above the real axis. Otherwise (5), (6) and $\Re U>0$ bounded
away from zero contradict the zero trace of $w_j$. At the exit
the physical field vanishes and (5) gives (7). Exit heights
tend to zero uniformly on compact subintervals by compact
inclusion in $G_j$.

## 4. Nonzero derivative without boundary correspondence

We show that $A_t$ cannot vanish on the whole interval. The
physical continuation across a Jordan arc used in the earlier
proof is unavailable here. Instead work in a rectangle above
the interval, translating its center on the real line to zero.
Suppose $A_t=0$ there on the line. For either real component
$R_0$ of $A$ put $F=(R_0)_s-i(R_0)_t$. By (6) $F$ extends
continuously by zero below the line, with

$$
             \partial_{\bar z} F=-W R_0/2
$$

in distributions, extending the right hand side by zero as
well. This follows by integration from height $\delta$ and
then $\delta\downarrow0$. Choose a smooth product cutoff
$\eta$ supported in a small rectangle about zero, equal to one
near zero and nonincreasing on each upward vertical half-line.
For $\tau>0$ use the holomorphic factor
$g=\exp(\tau(i z-z^2))$. Its modulus is
$\exp(-\tau(t+s^2-t^2))$, decreasing vertically for $0<t<1/2$.
Consequently

$$
             |\eta g R_0(s,t)|\le t\,\|\eta g F\|_\infty
$$

by vertical integration. The Cauchy integral estimate applied
to $\eta g F$ gives, at points $z$ of its support in the upper
half-plane,

$$
 |\eta g F(z)|\le
 \frac{\|\eta g F\|_\infty}{2\pi}
       \int_{\operatorname{supp}\eta,\ \Im w>0}
         \frac{\Im w\, W(w)}{|w-z|}\,dw
                       + C e^{-c\tau}.                            \tag{8}
$$

The second term comes from derivatives of the cutoff where
$t+s^2-t^2$ has a positive lower bound on the upper side.
The integral formula follows directly by Cauchy–Green above
height $\delta$ and taking $\delta\downarrow0$ for fixed $z$.
Here $dw$ in the estimate is area measure.

If $t=\Im z$, outside $|w-z|<t/2$ the ratio in (8) is at most
three. Inside, bound $W(w)$ by $C t^{-2}$ times the integral
of $W$ on $|w-z|<3t/4$ by subharmonicity. The kernel integrates
there with the compensating factor $O(t^2)$. Thus the entire
coefficient of the supremum can be made less than $1/2$ by
shrinking the rectangle, using local integrability of $W$.
It follows that $\|\eta g F\|_\infty\le 2C e^{-c\tau}$.
Where $\eta=1$ and $t+s^2-t^2<c$, let $\tau$ tend to infinity
to get $F=0$. This holds for both components and forces $A=0$
on an open set by (6), impossible.

## 5. Recovering the boundary map from the fields

Restrict to a compact interval of positive length on which
$A_t(s,0)$ is bounded away from zero. After extracting and
rotating $A,\lambda_j$ together we may assume
$\lambda_j/|\lambda_j|\to1$. Since $U$ is bounded above and
away from zero, (6) and (7) give $h_j(s)$ comparable to
$|\lambda_j|$ and

$$
 \frac{U(s+i h_j(s))}{|U(s+i h_j(s))|}
      \longrightarrow\frac{A_t(s,0)}{|A_t(s,0)|}                 \tag{9}
$$

uniformly. In particular the first coordinate of (4) converges
uniformly along these graphs to a continuous function.

The heights in (7) do give single smooth graphs on this interval
for late $j$. At every such height the $t$ derivative of
$\Re(A-\lambda_j U)$ is strictly positive, bounded away from
zero, since $\Re A_t(s,0)>0$ by (9) and
$t|\nabla U|\to0$. The same bound holds throughout the fixed
band $c_1|\lambda_j|\le t\le c_2|\lambda_j|$ containing all
the selected heights in its interior, for suitable constants
$0<c_1<c_2$. Thus the real equation has a unique root in this
band at each $s$. The implicit function theorem and (7) give
the assertion for the complex equation.

For the second coordinate of (4) use streams in the parameter
strip, with $S_U=S_u\circ\phi$ by conformality. For a complex
constant $\lambda$, polarization of the current gives

$$
 S_{A-\lambda U}
   =S_A+|\lambda|^2 S_U+(\Re\lambda) L_1+(\Im\lambda) L_2 ,       \tag{10}
$$

choosing additive constants accordingly. The functions $L_1,L_2$
are fixed streams of the cross terms, which have zero divergence
since $A,U$ solve the same equation with real potential. Their
gradients are bounded by a constant times
$|A||\nabla U|+|U||\nabla A|=O(1)$, so both extend continuously
to the interval. Moreover their vertical derivatives are
$o(1)$ uniformly there, since only the **horizontal** derivatives
enter that component, $A_s=o(1)$ and $t|\nabla U|\to0$.
For $S_A$ the same argument gives vertical derivative $o(t)$
and a constant trace, which we set to zero.

The left side of (10) is constant on the corresponding graph
(7) by vanishing of the current there. Evaluating on the graph
and integrating the three controlled vertical derivatives gives

$$
 S_u(\phi(s+i h_j(s)))=
      C_j-\frac{\Re\lambda_j}{|\lambda_j|^2} L_1(s,0)
          -\frac{\Im\lambda_j}{|\lambda_j|^2} L_2(s,0)+o(1) .     \tag{11}
$$

The error is uniform. The left side is bounded since $S_u$ is
smooth on $\overline V$. Hence the combinations on the right
form a bounded set in the fixed finite-dimensional space
spanned by $1,L_1(\cdot,0),L_2(\cdot,0)$. They have a uniformly
convergent subsequence, regardless of linear dependencies.
Combining (4), (9) and (11), $\phi(s+i h_j(s))$ converges
uniformly along that subsequence to a continuous function $\gamma(s)$.

In fact $\phi$ extends continuously by $\gamma$ along the
interior of the interval. Fix $s_0$ and a small half disk
centered there. On the graph within it the deviation of $\phi$
from $\gamma(s_0)$ is at most the oscillation of $\gamma$
over the diameter plus an error tending to zero. On the
circular edge it is bounded. Apply the maximum principle above
the graph with the harmonic measure of the semicircle in the
original half disk as the barrier for the edge. Passing to the
limit at each interior point gives the same bound with zero
error and the barrier term. That term tends to zero at $s_0$.
Shrink the half disk to prove continuity. The cluster assumption
gives $\gamma(s)\in K$.

Finally we check injectivity on some interval before using the
Jordan arc theorem. With continuity now known, the calculation
of [Section 2 of the current proof](current-on-a-rough-arc.md)
applies directly in the strip. It uses only (6), (7),
$t|\phi'|\to0$ and the continuous boundary map. In particular
$A_t(s,0)/U(s,0)=c(s)>0$ by (9). For clarity, the derivative
in $s$ of the boundary cross term in (10) is

$$
 \Im\big(-\bar\lambda\,\overline{U(s,0)} A_t(s,0)\big)
                    =(\Im\lambda)|U(s,0)|^2 c(s).
$$

Thus $L_1$ has constant trace and $L_2$ has strictly increasing
trace. Comparing (11) at two fixed distinct points gives a
finite limit $\kappa$ of $\Im\lambda_j/|\lambda_j|^2$ along
the subsequence. Hence

$$
                 S_u(\gamma(s))+\kappa L_2(s,0)
                                 =\text{constant}.
$$

For $\kappa\ne0$ this makes $\gamma$ injective. For $\kappa=0$
the trace lies on a regular real analytic level curve of $S_u$
by (4). Straighten this curve by a local holomorphic coordinate
and apply Schwarz reflection. The nonconstant map then has
nonzero derivative somewhere on the interval and is locally
injective there.

On a smaller closed half disk the extended map is therefore
one-to-one, since interior images are in $E$ while diameter
images are in $K$. Its image is the closure of a Jordan domain
with the required arc. The function $a$ extends continuously
by zero from that domain by (6). Applying the
[constant level theorem](current-on-a-rough-arc.md) with (7)
forces rank at most one for $a/u$ on an open set. This
contradicts (3) and proves the claim.

[Checks](check_locally_connected.py) test the stream polarization,
the sign of the boundary term and the use of a finite-dimensional
space when individual coefficients diverge.

**What worked.** A short arc with endpoints on one connected
piece traps a whole parameter interval. The phase and the
stream of the earlier field recover physical positions on that
interval. This supplies the Jordan arc needed by the earlier
argument, even with no initial continuous boundary correspondence.

**Where this stops.** The theorem requires an accumulation over
distinct mixtures. It does not exclude a fixed pair of obstacles
matching both waves. Nor does it settle limits with uncountably
many connected pieces spanning arbitrarily small annuli.
