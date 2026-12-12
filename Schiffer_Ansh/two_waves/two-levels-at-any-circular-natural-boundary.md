# Two exterior levels at a circular natural boundary of arbitrary growth

Let $F$ be holomorphic, injective and regular on a neighborhood of
the closed unit exterior in the sphere, with a simple pole at infinity.
For $R\ge1$ let $D_R$ be the filled planar domain bounded by
$F(\{|s|=R\})$. Suppose $F$ extends holomorphically to $|s|>\rho$,
$0<\rho<1$, and admits no holomorphic continuation across **any**
point of $|s|=\rho$. There is no growth condition there, and no
injectivity assumption below the unit rim.

**Theorem.** For every $1\le R_1<R_2$, every $k>0$ and every
$d\in S^1$, the two sound-soft far fields are different,
$$
           u^\infty_{D_{R_1}}(\cdot,d)\ne
           u^\infty_{D_{R_2}}(\cdot,d).
 \tag{1}
$$
In particular either member of a pair of prescribed waves suffices
for this comparison. The obstacles are just the two indicated solids.
This does not cover two arbitrary nested walls.

The [earlier natural boundary results](../scratchpad2/sparse-natural-boundary.md)
allow an arbitrary competing obstacle under a size condition on the
large values of the continued map. Here we use the specific relation
between the two walls to remove restrictions on those large values.
The [finite singularity argument](two-levels-at-finite-singularities.md)
already gives (1) if growth exceeds all polynomial bounds along a
sequence. Its choice of an inverse on a large logarithmic rectangle
need not be available in the remaining case. We use four paths,
each with just one bend, and prove the compatibility of the four
resulting integrals.

## 1. What a bounded path to the circle would imply

Rescale $F(s)$ to $F(R_1s)$ and $\rho$ to $\rho/R_1$ so that the
radii to compare are $1$ and $R>1$. Suppose the patterns agree.
Write $X=x_1+i x_2$, $Y=x_1-i x_2$, $p=k^2/4$, and set
$$
 Y(v)=\overline{F(\bar v)},\qquad q_1(v)=F(1/v),\qquad
 q_2(v)=F(R^2/v).
$$
We recall [Section 1 of the finite singularity proof](two-levels-at-finite-singularities.md).
The common exterior total field, complexified in the two independent
coordinates and then evaluated at $Y=Y(v)$, satisfies
$$
 U_{Xv}=-pY'(v)U,\qquad U(q_1(v),v)=U(q_2(v),v)=0 .
 \tag{2}
$$
For $\rho<|v|<1$ use the cover $X=F(e^z)$, $\Re z>0$, with
the two lifts $-\log v,2\log R-\log v$. Starting with exterior
$v_0$, the Green formula, analytic Dirichlet trace at the unit
rim and continuation of the second zero from the outer wall give
(2). The continuation after crossing the rim is the linear equation
$$
 D=U_X,\quad J_v h(X)=\int_{q_1(v)}^X h(T)\,dT,\qquad
 D_v=-pY'J_vD,\qquad U=J_vD .
 \tag{3}
$$
On compact lifted paths we work with holomorphic functions in
the interior of a closed rectangle in $z$, continuous up to its
boundary, in the supremum norm. Enlarge the rectangle within
$\Re z>0$ to contain the tracks in its interior. Primitives are
bounded operators there. We also use the conclusion from that
section that $v_0$ can be chosen so $U_X(\cdot,v_0)$ changes by
a nonzero entire function on a positive circuit of $D_1$.

**Claim.** There is no rectifiable path approaching $|v|=\rho$
from the annulus along which $Y$ stays bounded.

Suppose such a path tends to $v_*$. Use one lift near the endpoint
and a fixed rectangle there. Following the
[bounded chart calculation](../scratchpad2/bounded-natural-boundary.md),
put $G=\exp(pYJ_v)D$. The derivative of $Y$ cancels, giving
$$
 G_v=\left.\left(\partial_v e^{pyJ_v}\right)e^{-pyJ_v}
                                      \right|_{y=Y(v)}G .
 \tag{4}
$$
The partial derivative holds $y$ fixed. Its operator coefficients
are holomorphic near $v_*$ and bounded for bounded $y$, since
the moving base stays interior. Consequently $G$ has a nonzero
limit $G_*$ on the path. This follows from the integral equation
and the exponential bound in the path length for the propagator
and its inverse. The initial derivative function cannot vanish
identically by the change on a circuit and invertibility of (3)
on the interior part of the path. In particular at an interior start just
after crossing the rim the derivative cannot vanish identically in
$X$. Otherwise the zero trace gives $U=0$ on that slice, (3) gives
zero locally, and continuation gives zero back in the physical field.

The second zero gives a scalar holomorphic equation
$$
 \Phi(v,G,Y(v))=0,\qquad
 \Phi(v,g,y)=\int_{q_1(v)}^{q_2(v)}
                       (e^{-pyJ_v}g)(X)\,dX .
 \tag{5}
$$
For every $g\ne0$ the slice in $y$ is not identically zero, also
at $v=v_*$. Indeed the Taylor coefficients at zero would give
vanishing of every integral of $g(X)(q_2-X)^j$ between the endpoints,
by repeated integration. Use the simple analytic arc
$X=F(t/v)$, $1\le t\le R^2$. Its Cauchy integral with density $g$
would vanish near infinity by the moments, hence off the arc by
connectedness. The jump across an interior point is $2\pi i g$
up to sign, by deforming a short piece to opposite sides. This
would give $g=0$.

Choose a circle $|y|=M$ enclosing the bounded path values and
free of zeros for $\Phi(v_*,G_*,y)$. It remains free of zeros
for $v,G$ sufficiently close to their limits. From a late path
point, every sufficiently short path in the annulus then keeps
$|Y|<M$. Indeed until a first exit, (4) keeps $G$ close by its
length bound and (5) forbids the exit. A small annular sector
about $v_*$ can be covered by such paths, using circular and
radial pieces. Thus $Y$ is bounded in this whole sector.

Equation (4) now gives a continuous extension of $G$ to the
circular edge, nonzero by shrinking the sector. At each edge
point the cluster set of $Y$ is connected by nested connected
neighborhoods. It is a subset of a finite root set by (5), so
$Y$ extends continuously there too. Let $m\ge1$ be the least
multiplicity of the selected root on the open edge. The holomorphic
function $\partial_y^{m-1}\Phi(v,G(v),Y(v))$ vanishes throughout
the sector by reflection across its zero edge. At an edge point
of multiplicity $m$ this equation has nonzero $y$ derivative.
It therefore gives $Y$ as a holomorphic function of $(v,G)$
near that point. One can use the contour formula for the single
simple root in a small circle. Substitution into (4) gives a
regular holomorphic differential equation for $G$. Local Picard
iteration from the limiting edge value continues $G$, hence $Y$,
across the edge. Uniqueness along an inward segment follows from
the integral equation up to its endpoint. This contradicts the
natural boundary and proves the claim.

## 2. Many starting points and short inverse paths

By the [finite singularity theorem](two-levels-at-finite-singularities.md)
we may assume $|Y(v)|\le C(|v|-\rho)^{-b}$ near the circle,
with $b>0$. Fix $\rho<r_0<r_1<1$. For arbitrarily large integers
$m$ there is a $c_m$, $|c_m|\le1$, with more than $m^5$ distinct
preimages satisfying
$$
  Y(v)=c_m,\qquad \rho+2^{-m}\le |v|\le r_0,\qquad |Y'(v)|\ge1 .
 \tag{6}
$$

Here are details. The holomorphic disk function $h(t)=tY(\rho/t)$
has $h(0)\ne0$. The circular means of $\log^+|h|$ are unbounded.
Otherwise this subharmonic function has a positive harmonic
majorant, by taking Poisson extensions from circles tending to
the rim and a weak limit of their bounded positive measures.
The majorant is bounded on almost every radius. For instance the
Poisson integral on a radius is bounded by a constant times the
supremum of the measure of centered arcs divided by their lengths,
by summing over dyadic arcs. That supremum is finite almost
everywhere by the interval covering inequality. A bounded radius
would contradict the claim of Section 1.

Average Jensen's formula for $h(t)-ct$ over $|c|\le1$ with
normalized planar area. For $1/2<|t|<1$ the average of
$\log|h(t)-ct|$ is at least $\log^+|h(t)|-C$, by scaling the
integrable logarithm when $|h|\le2$ and the triangle inequality
otherwise. The central value is independent of $c$. Hence the
average sum of $\log(1/|t|)$ over the zeros in the disk is
infinite, by monotone convergence. Compact subdisks have uniformly
bounded counts by Jensen on slightly larger circles. Near the rim
$\log(1/|t|)=\log(|v|/\rho)\le C(|v|-\rho)$. Preimages in the
terminal annulus with $|Y'|<1$ have bounded mean count, by change
of area using the Jacobian $|Y'|^2$ and counting multiplicity.
If (6) failed for all sufficiently large $m$, splitting the remaining
preimages into dyadic bands would bound their mean weighted count
by a constant plus $C\sum m^5 2^{-m}$. This proves (6).

Put $M=2^{Bm}$ for a fixed sufficiently large $B$. From a common
exterior starting point $v_0$ one can reach any point of (6) with
variation of $Y$ equal to $o(M)$ and bounded variation of the
parameter. Use a fixed crossing into the annulus, a bounded turn
and a radius. Indeed Cauchy's estimate bounds $|Y'|$ on the
terminal portion by $C2^{(b+1)m}$. Choose $B>b+3$. The initial
compact part is covered by (2) and (3) as above.

Partition the preimages by $m$ equal angular intervals, retaining
at least $m^4$ in one interval. Along a subsequence all the
retained points approach the same $v_*$, $|v_*|=\rho$, with the
same limiting lifted argument. Indeed compact subannuli contain
uniformly bounded numbers of these separated regular preimages
(by a uniform local inverse radius there). Write
$$
 a=q_1(v_*),\qquad D_0=q_2(v_*)-a\ne0,\qquad
 x=(X-a)/D_0,\qquad
 y=\frac{D_0}{|D_0|}\frac{Y(v)-Y(v_0)}M,\qquad
 N=\sqrt{p|D_0|M}.
 \tag{7}
$$
For each retained point the initial value $y_m$ there is the
same and $O(1/M)$.

Fix $s>0$, $T>0$, $0<\alpha<\pi/8$. For each of the four closed
quadrants in the $\zeta$ plane, let $\omega$ be the real sign
of that quadrant ($1$ on the right, $-1$ on the left) and let
$\xi$ be its unit direction at angle $\alpha$ from the imaginary
axis **inside** that quadrant. We will lift the following four
paths from one retained preimage, with a common rotation
$\tau_m\to0$,
$$
 y_m \ \longrightarrow\ y_m-e^{i\tau_m}s\omega\
       \longrightarrow\ y_m-e^{i\tau_m}(s\omega+T\xi).
 \tag{8}
$$
The two paths on a given side have identical first segments.
Each lift has length $o(1)$ in $v$ and stays near $v_*$. The
constants $s,T,\alpha$ can be prescribed **after** $v_*$ is fixed.

To prove this, start the inverse at every retained point and
rotate a path through all angles. In the original $Y$ coordinate
the first segment has length $sM$. It starts with a uniform
inverse on a disk of radius $b_m=2^{-C_0m}$, with inverse derivative
at most two, for some fixed $C_0$. In fact on a disk in $v$ of
radius $2b_m$ about the start, Cauchy's second derivative bound
is $C2^{(b+2)m}$. Take $C_0>b+4$ and use (6) and the linear
Taylor term. Up to radius $b_m$ the length cost is at most $2b_m$.

Apart from a null set of angles the rotated paths miss all critical
values in $\rho<|v|<r_1$. The set of critical values is countable
and distance from $c_m$ increases strictly along each path.
Continue each lift until completion, exit at $r_1$, or failure
of continuation. For a fixed one of the four paths, use $l$ for
arclength in $Y$ from the start and $\tau$ for rotation angle.
The absolute Jacobian in the target plane is
$$
 J(l)=\begin{cases}
 l,& l\le sM,\\
 sM\sin\alpha+(l-sM),& l\ge sM .
 \end{cases}
$$
It is positive away from the start. The polar sweep is injective
modulo one turn, by strict increase of the radius. Different
starting points give disjoint lifted images for this sweep,
by reversing the inverse continuation from a supposed common
point. Ordinary change of area on the open domains of the lifts
therefore gives
$$
 \sum_{\rm starts}\int_0^{2\pi}
      \int_{\rm lifted,\ l>b_m}|\partial_l v|^2 J(l)\,dl\,d\tau
             \le \pi r_1^2 .
 \tag{9}
$$
Here $|\partial_l v|=1/|Y'(v)|$. This argument also applies to
partial lifts by exhaustion, before deciding whether they finish.

The integral of $1/J$ from $b_m$ to $(s+T)M$ is $O(m)$ for
these fixed choices. Cauchy–Schwarz in (9) bounds the sum over
starts of the integrals in angle of the squared lengths past
$b_m$ by $O(m)$. Sum also over the four paths. Even on restricting
to $|\tau|<1/m$, some common start and rotation thus have all
four lengths $O(1/m)$, including the initial cost. They cannot
reach $r_1$ for large $m$. A finite-length premature stop has a
limit. An interior limit permits ordinary inversion, and a limit
on $|v|=\rho$ contradicts Section 1 since $Y$ is bounded on this
individual path. This proves the lifting assertion.

## 3. Four integral formulas and their agreement on the axes

Let $\gamma$ be the normalized analytic arc from 0 to 1 obtained
from $X=F(t/v_*)$, $1\le t\le R^2$, with the chosen lift. Put
$$
 V(x,v)=U(a+D_0x,v),\qquad f(x)=V_x(x,v_0),\qquad
 I(\lambda)=\int_\gamma e^{-\lambda x} f(x)\,dx .
$$
The function $f$ is fixed throughout. For each path, include the
same initial approach to its common starting point. Since
$V_{xv}=-N^2 y'(v)V$, integration of
$$
 \partial_v(e^{-N\zeta x+Ny/\zeta}V_x)
      =(Ny'/\zeta)\partial_x(e^{-N\zeta x+Ny/\zeta}V)
$$
gives on $\zeta\ne0$
$$
 \begin{aligned}
 I(N\zeta)&=A(\zeta)-e^{-N\zeta}B_1(\zeta)+E(\zeta),\\
 (A,B_1)&=\frac N\zeta\int_{\rm path}e^{Ny/\zeta}
                              (V(0,v),V(1,v))\,dy,\\
 E&=e^{Ny_{\rm end}/\zeta}\int_\gamma e^{-N\zeta x}V_x(x,v_{\rm end})\,dx .
 \end{aligned}
 \tag{10}
$$
Each path gives its own pair of holomorphic coefficients. We
write $B_1$ to distinguish the second coefficient from the fixed
exponent $B$ in $M$.

We detail the uniform field estimates on these paths. Use the
[weighted primitive estimate of Section 3](two-levels-at-finite-singularities.md)
on a fixed compact rectangle of the exterior cover containing
the arc, the moving endpoints and the approaches after the
initial compact part. Distances and lengths are measured in $x$.
With either moving zero $q$ in the normalized coordinate, the
norm of $V_x$ weighted by $e^{-h\operatorname{dist}(x,q)}$
increases by at most the factor
$$
               \exp\{h\,\operatorname{length}(q)
                               +N^2\operatorname{var}(y)/h\}.
$$
Indeed the primitive from $q$ has weighted norm at most $1/h$
along shortest paths and moving the base costs at most the first
exponential. This also follows by subdividing the path and using
(3) with the corresponding zero. On the approach the lengths
are bounded and $\operatorname{var}(y)=o(1)$. Take
$h=N\sqrt{\operatorname{var}(y)+1/N}$ to get $e^{o(N)}$ bounds
on the rectangle for $V,V_x$. On (8) both lengths and the distances
of the zeros from 0 and 1 are at most $\epsilon_m\to0$. Taking
$h=N/\sqrt{\epsilon_m}$ separately at the two zeros bounds
$V(0,v),V(1,v)$ by $e^{o(N)}$, since $s,T$ are fixed. Taking
$h=N\sqrt{1+s+T}$ instead bounds $V_x$ on $\gamma$ by
$\exp((C\sqrt{1+s+T}+o(1))N)$ with $C$ independent of $s,T$.

Fix any $H>1$ and any $0<\epsilon<1/2$. We will obtain on
$\epsilon\le|\zeta|\le1$ the following bounds for all sufficiently
large $m$ along the subsequence. Use each quadrant's own formula,
up to and including its bounding axes.
$$
 \begin{gathered}
 |A|+|B_1|\le e^{o(N)},\qquad |E|\le e^{-HN},\\
 |\Delta A|+|\Delta B_1|\le e^{-HN}
                   \quad\text{on each shared axis}.
 \end{gathered}
 \tag{11}
$$
Here $\Delta$ means the difference between the two adjacent
formulas. We explain the choices of the fixed parameters.

Take $s=4H$. Later choose $L>2$ large and $\alpha>0$ small,
then $T$ sufficiently large depending on all these choices
and on $\epsilon$. On a closed quadrant the real part of
$y/\zeta$ on (8) is at most $o(1)$ and at the end at most
$-T\sin(\alpha)/|\zeta|+o(1)$, uniformly for
$\epsilon/2\le|\zeta|\le L$. This gives the first line of
(11) by (10). In fact $E$ can be bounded by $e^{-3HN}$ there,
since the exponent divided by $N$ is at most
$$
   -T\sin(\alpha)/L+L\max_\gamma|x|+C\sqrt{1+s+T}+o(1).
$$
On the real axes the two paths have identical initial parts
through the bend. On the remaining parts
$\Re(y/\zeta)\le -s/|\zeta|+o(1)$, proving the second line there.

The imaginary axes require a different estimate. For the two
upper paths use both formulas in the common sector
$$
   \epsilon/2\le|\zeta|\le L,\qquad
                 2\alpha\le\arg\zeta\le\pi-2\alpha .
$$
Along each second segment the exponential decreases at rate
at least $(\sin\alpha+o(1))/|\zeta|$ in the normalized length,
even if the first segment points the wrong way. Thus both
coefficient pairs are bounded by $\exp((s/|\zeta|+o(1))N)$.
Both errors can be made smaller than $e^{-(3H+3L)N}$ by
increasing $T$ to absorb also $2s/\epsilon$. From the two
representations of the **same** $I$ in (10) it follows that
$$
 \frac1N\log|e^{N\zeta/2}\Delta A|
      \le \frac{2s}{\epsilon}-\frac12|\Re\zeta|+o(1).
 \tag{12}
$$
Indeed, for $\Re\zeta\le0$ use the direct bound on $\Delta A$,
and for $\Re\zeta>0$ use
$\Delta A=e^{-N\zeta}\Delta B_1-\Delta E$.

Here is an explicit harmonic comparison that makes (12) as
negative as desired on the middle ray. Set
$$
 \beta=\frac{\pi}{\pi-4\alpha},\qquad
 w=(e^{-2i\alpha}\zeta)^\beta,\qquad
 b_0=(\epsilon/2)^\beta,\qquad b_1=L^\beta .
$$
This maps the sector onto the upper half-annulus of radii
$b_0,b_1$. Choose $\alpha=\alpha(L)\downarrow0$ so
$\beta L^{\beta-1}\le2$. Then $|\Re w|\le2|\Re\zeta|$,
since the angle from the middle ray is multiplied by $\beta$
and the ratio of the sines is at most $\beta$.
The following function is harmonic on the half-annulus,
$$
 \begin{aligned}
 P(w)={}&\Re w\left(1-\frac{2\arg w}{\pi}\right)\\
 &+\frac2\pi\Im w\left(\log\frac{b_1}{|w|}
              -\frac{b_0^2}{|w|^2}\log\frac{b_1}{b_0}\right).
 \end{aligned}
$$
This follows by expanding $w\log w$ and $1/w$. On its boundary
$P(w)\le|\Re w|$. On the middle ray $w=i r^\beta$ for
$\epsilon\le r\le1$, $P(w)$ tends uniformly to positive infinity
as $L\to\infty$. Indeed the coefficient of $\log b_1$ in
the parentheses is at least $1-2^{-2\beta}$.
The maximum principle on (12) bounds the left side throughout by
$$
             2s/\epsilon-P(w)/4+o(1).
$$
Choose $L$ so this is below $-2H$ on the required middle segment,
then choose $T$ as above. This proves (11) for $\Delta A$ on the
positive imaginary axis. There $|e^{-N\zeta}|=1$, giving the same
conclusion for $\Delta B_1$ by (10). Reflecting the sector and
the harmonic comparison proves it for the two lower paths as well.
All choices precede taking $m$ large, so (11) follows.

In applying (11), fix $H$ and then take a diagonal sequence with
$\epsilon\downarrow0$. For example at stage $j$ use
$\epsilon=1/(j+3)$, make the first coefficient bound at most
$e^{N/j}$ and require $N>j^3$. On every fixed compact radial
subinterval of $(0,1]$ the bounds then hold along this sequence.

## 4. Return around the obstacle

We give the final step to explain why compatibility just on the
axes suffices. As in the
[Cauchy integral argument](two-levels-at-finite-singularities.md),
put
$$
             C(z)=\int_\gamma\frac{f(x)}{x-z}\,dx .
$$
Here $z$ is a point in the normalized $x$ plane, separate from the earlier cover parameter. From a base point
far to the left take any fixed finite family of paths avoiding
0 and 1. Use finitely many bounded disks along them, and choose
$H>10+2\sup |z|$ on these disks in (11). At the center of each
disk use the angles $\theta_j=\pi-\arg(z-j)$ for $j=0,1$,
continuing the arguments from $\pi$ at the base. Keep the
angles fixed on that disk and take disks small enough that
$\Re((z-j)e^{i\theta_j})<-\eta<0$. Define
$$
 \begin{aligned}
 C_N(z)={}&\int_0^N e^{\lambda z}I(\lambda)\,d\lambda\\
 &+N\int_1^{e^{i\theta_0}}e^{N\zeta z} A(\zeta)\,d\zeta
 -N\int_1^{e^{i\theta_1}}e^{N\zeta(z-1)}B_1(\zeta)\,d\zeta .
 \end{aligned}
 \tag{13}
$$
Follow the indicated angles on the unit circle, using the
corresponding formula in each quadrant. Every expression (13)
is holomorphic in $z$. At the initial disk one may take both
angles zero, and direct integration in $\lambda$ gives $C(z)$
up to $O(e^{-N})$ if $\Re(x-z)>1$ on $\gamma$.
The expressions on consecutive disks differ by exponentially
little on overlaps, by integrating over the short extra arcs
where strict decay holds, refining the covering if needed.

In addition $|C_N|\le e^{o(N)}$ on each such disk. Indeed, choose
a fixed $0<h<1$. The initial integral to $hN$ costs at most
$C N e^{C'hN}$ by the definition of $I$. From $hN$ to $N$
insert (10) on the positive real ray. For each term join that
radial interval to its unit arc in (13). Move it to the arc
at radius $h$ and then a radial interval at its terminal angle.
This uses Cauchy's theorem separately in each quadrant. The extra
integrals on the axes cost $O(N e^{-(H-\sup |z|-1)N})$ by (11),
also on repeated turns. The same bound applies to the error from
(10). The small arcs cost $e^{C''hN+o(N)}$ and the final radial
pieces decay exponentially. Let $h$ decrease after taking the
upper limit of $N^{-1}\log |C_N|$. This proves the asserted bound.

These estimates propagate exponential accuracy along each fixed
path on which the function being approximated continues. On a disk
the error is holomorphic of size $e^{o(N)}$ and exponentially
small on an open subdisk. The maximum principle for its log modulus
on the disk with a smaller closed subdisk removed gives exponential
smallness on compact subsets, with a possibly smaller exponent.
Only finitely many steps are needed.

Choose an interior point of $\gamma$ and approach it from the two
sides along paths avoiding $\gamma$, possible since a simple arc
does not disconnect the plane. The two restrictions of $C$ continue
across the arc locally, with difference $2\pi i f$ in one order
by the residue theorem. The difference of the two expressions
(13) thus approximates $2\pi i f$ exponentially well on a small
disk there. Now continue that difference along a loop based in
this disk, lying in the normalized physical exterior and winding
once about the obstacle but zero times around 0 and 1. One can
go to a close outer parallel of the obstacle avoiding both points,
follow it once and return on the same path. Include this loop
on both paths when fixing the disks and $H$. Propagate accuracy
for the **difference** using continuation of $f$ in the exterior.

At the end the two angle pairs are exactly as at departure, so
(13) gives back precisely the original approximations. It follows
as $N\to\infty$ that $f$ returns to the original germ. This
contradicts the nonzero entire change of $D_0 U_X(a+D_0x,v_0)$
from Section 1. This proves (1). $\square$

**What worked and what remains.** The two zeros prevent a bounded
path from ending at a natural boundary. The large number of regular
preimages then permits four short lifts with two common first
segments. The harmonic comparison makes their formulas agree to
the required accuracy even on the axes perpendicular to those
segments. The argument does not handle an arbitrary continuation
with singularities on just part of the circle. More importantly,
a pair of nested obstacles need not be two levels of the same
exterior map.
The [numerical checks](check_four_paths.py) test the area factor,
the signs on the four sectors, and the harmonic comparison formula.
