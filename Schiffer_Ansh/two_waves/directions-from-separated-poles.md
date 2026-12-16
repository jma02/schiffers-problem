# The direction test with separated poles and at the ends of a rational gap map

Compare the planar sound-soft obstacles $K\cup A$ and $W\cup A$
as in [the reflected pair theorem](one-exceptional-reflected-pair.md).
In particular $\overline K\subset W$, the common components $A$
are outside $\overline W$, and $F$ maps $a<|t|<1$ conformally
onto the gap, one-to-one and regular on a collar of its closure.
Say that a pole is reachable if it can be approached from the gap
in the parameter plane with the image remaining in the exterior
of $K\cup A$ up to the endpoint. Write $d=(d_1,d_2)$ for one
incident direction.

**Theorem 1.** Use the meromorphic continuation hypotheses of the
reflected pair theorem and a reachable finite exterior pole $P$ of
order $D$. Take the two sequences
$$
 B_j(w)=F(a^{2j}P e^w),\qquad
 C_l(w)=F^\#(a^{-2l} e^{-w}/P),\qquad
 F^\#(v)=\overline{F(\bar v)}.
$$
As there, the corresponding labels must avoid the excluded
compact set. For each $j\in\mathbb Z$ and $l=j,j-1$, suppose
the two pole orders at $w=0$ sum to less than $2D$ **or** both
equal $D$. A regular coordinate has order zero. Write $b_j,c_l$
for the coefficients of $w^{-D}$ at poles of order $D$.

If the far fields agree at $k>0$ for $d$, then some pair of orders
$D,D$ in this test must satisfy
$$
                  b_0^2(d_1-i d_2)^2=b_j c_l.
 \tag{1}
$$
This removes the consecutive block requirement of
[the earlier direction test](two-reflected-pairs-at-one-pole.md).
In particular it applies whenever $P$ has maximal order among
the poles in its two sequences. For a rational map, (1) gives
only finitely many candidates at each $P$. For a match with
two prescribed waves it must hold for both at **each** reachable
pole passing the hypotheses.

**Theorem 2.** Suppose $F$ is rational, infinity is reachable and
the orders of the poles at infinity and zero are both $D>0$. Write
$$
 F(t)=b t^D+O(t^{D-1}),\qquad
 F^\#(1/t)=c t^D+O(t^{D-1})\qquad(t\to\infty).
$$
There are no restrictions on the other poles. Agreement for $d$
requires
$$
                (d_1-i d_2)^2=\frac{c}{b}\,a^{2Dm}
                         \quad\text{for some }m\in\mathbb Z .
 \tag{2}
$$
The modulus condition fixes at most one $m$. Thus **any two
distinct nonopposite directions distinguish the obstacles**.
If $|b/c|$ is not an integral power of $a^{2D}$, any one
direction does. No single straight ray to infinity in the
parameter plane is required to stay over the physical exterior.

For a rational map at least one pole outside the closed unit
disk on the sphere is reachable, possibly infinity itself. This follows by
[properness over the exterior](pole-orbits-of-the-gap-map.md#3-comparing-with-the-physical-wave).
For example if zero and infinity have equal positive orders and
all poles in $\mathbb C^*$ are simple or absent, two
nonopposite directions always suffice for this comparison.
Indeed a reachable finite exterior pole is already excluded by
[the simple pole argument](pole-orbits-of-the-gap-map.md), and
otherwise use Theorem 2.

## 1. A Laplace transform under an integral with a slowly growing kernel

Use the continuation property of
[Section 1 of the earlier test](two-reflected-pairs-at-one-pole.md#1-the-local-continuation-statement).
In brief, $f$ is holomorphic of exponential type on a lifted exterior
chart. The transform $\int e^{-sX} f'(X)\,dX$ from a fixed point to
infinity, initially rotating the terminal ray opposite to $\arg s$
at large $|s|$, is holomorphic on the sectors between rays through
a finite set $S\subset\mathbb C^*$. It has holomorphic germs from
the larger-argument side of every ray at its nonzero points outside
$S$. All assertions are on the log cover. We may add extra rays.
Translation of the argument and compact changes of the starting
path preserve this property. We can transform $f$ instead of $f'$
since integration by parts changes the result by a factor and an
entire term.

**Lemma.** Suppose on the lifted exterior chart a trace $g$ is
given by
$$
       g(T)=g_0(T)+\int_o^T K(T,u) f'(u)\,du ,
 \tag{3}
$$
where $g_0$ is subexponential, and $K$ is holomorphic on the
product of two such charts with
$$
 |K(T,u)|\le C_\epsilon \exp(\epsilon(|T|+|u|))
 \quad(\epsilon>0)
 \tag{4}
$$
on every bounded interval of lifted arguments of both variables.
Then $g$ has the property for the same $S$ as $f$.

Here is a proof that will also handle a change of variable.
Exponential type follows by integrating on a compact path followed
by a ray. To study a target point rotate $T$ and the transform
coordinate in opposite directions to make the target $s_*>0$.
Move $o$ far out on the positive ray. The compact change contributes
only a subexponential term by (4). For large $\Re s$, integrate in
$T$ first along that ray and drop the factor $e^{-s o}$. The
transform to continue becomes
$$
 \int_0^\infty e^{-s v} f'(o+v) W(v,s)\,dv,\qquad
 W(v,s)=\int_0^\infty e^{-s t}K(o+v+t,o+v)\,dt.
 \tag{5}
$$
For $|\arg v|\le3\pi/4$ the quantities $|o+v+t|,|o+v|$
are bounded below by a positive constant times $o+|v|+t$
and $o+|v|$ respectively. So $W$ is holomorphic there (including
at zero) for $\Re s>0$, and bounded by $C_\epsilon e^{\epsilon|v|}$
locally uniformly in $s$. It is enough in what follows to have
these properties of $W$.

For a target interior to a sector take $\theta=0$. At a boundary
point outside $S$ take $\theta>0$ so small that $\theta<\pi/8$
and the open ray
$$
                  s_*+\ell e^{i\theta},\qquad \ell>0
 \tag{6}
$$
lies in the adjacent sector of larger argument. The transform
$P(\zeta)=\int_0^\infty e^{-\zeta v}f'(o+v)\,dv$ is thus
holomorphic along the entire closed ray (6) by hypothesis,
using the germ from that side at the endpoint.

Invert $P$ on a contour $\Gamma$ from infinity at angle
$-\pi/2-\delta$ to infinity at angle $\pi/2+\delta$,
$0<\delta<\pi/8$. Initially use the intervening arc at a large
radius $M$, and straight rays beyond it. Indeed $P=O(1/|\zeta|)$
uniformly at large modulus in this angular range, by rotating
$v$ to angle $-\arg\zeta$ with $o$ sufficiently large. This gives
the usual inversion for $v>0$ by deforming a vertical line to
that contour. More explicitly, Fourier inversion on the original
line holds for the damped piecewise smooth integrand and its
integrable derivative on the positive half-line. On the horizontal
connections to the outer rays the exponential is integrable in
the real part for fixed $v>0$, and the $O(1/|\zeta|)$ bound
makes their contribution tend to zero.

Deform the finite arc to avoid the **whole** closed ray (6).
It crosses that ray once. Replace a short portion about the crossing
by paths down the two sides of a thin neighborhood of the segment
to $s_*$ and around its tip. This is a legal contour change since
$P$ is holomorphic throughout that neighborhood, by compactness.
The result still gives the inverse integral for $f'(o+v)$.
Substitution in (5) gives
$$
 \frac{1}{2\pi i}\int_\Gamma P(\zeta)
       \left(\int_0^\infty e^{-(s-\zeta)v} W(v,s)\,dv\right)d\zeta .
 \tag{7}
$$
For large $\Re s$ the exchange is absolute. On the outer rays
the inner absolute integral costs $O(1/|\zeta|)$, so both
the exchange and the tails in (7) are locally uniform.

For each $\zeta$ in the compact part of $\Gamma$ choose
$|\phi|<3\pi/4$ with
$$
 \Re((s_*-\zeta)e^{i\phi})>0,\qquad
 \Re(e^{i\theta} e^{i\phi})>0.
 \tag{8}
$$
Such an angle exists since the two numbers to be rotated are
nonzero and not opposite, by avoidance of (6). One can take
the negative angular midpoint using the determination of the
first argument within $\pi$ of $\theta$. Both inequalities
persist on a neighborhood of $\zeta$. Use finitely many pieces
and integrate in $v$ on the corresponding rotated rays.
This works along the entire access (6), including its endpoint,
by the subexponential bound. On the two infinite tails the
unrotated integrals already work, taking $M$ large. For $s$ far
out on (6) the rotated integrals agree with the original integrals
by deformation, since the intervening angles have strict decay.
Thus (7) continues along (6). Interior radial continuations agree
for nearby targets by overlapping disks along compact accesses.
The tilted access therefore gives the required one-sided germ at
a boundary target. This proves the lemma, including points lying
inward of another exceptional point on the same ray.

One consequence is that replacing a coordinate $T$ by
$X=T+o(T)$ with a convergent series in $T^{-1/D}$ for $X/T$
preserves the property in both directions. In fact the transform
of the reparametrized trace with respect to $X$ uses
$e^{-s X(T)} f'(T)\,dT$ on a terminal path. At large positive
real $s$ the slightly bent terminal ray may be straightened by
exponential decay. In (5) use
$W(v,s)=\exp(-s(X(o+v)-(o+v)))$. It satisfies exactly the bounds
just used, and the inverse coordinate has the same form.
A nonzero leading factor simply rescales the exceptional set.

## 2. Application at a finite pole

Use $T=w^{-D}$ on the lifts at **every** vertex, even if its
physical coordinate stays bounded. For Theorem 1 let $\mathcal S$
consist of the two roots
$$
                   \xi^2=-p b_j c_l,\qquad p=k^2/4,
 \tag{9}
$$
for every tested edge with both orders $D$. At each vertex require
the continuation property in $T$ for some finite subset of
$\mathcal S$. This is a linear condition, using the union for sums.
It is invariant under shifts of lift and contains all subexponential
traces in $T$. Thus even for infinitely many tested poles no
continuation past an accumulation of exceptional points is required.

At an edge of orders $D,D$ this condition passes in both directions
by the [fractional moment lemma](two-reflected-pairs-at-one-pole.md#1-the-local-continuation-statement).
Indeed the physical coordinates divided by $b_j,c_l$ respectively
are each $T+o(T)$ as in Section 1. The rescaling in
[the direction calculation](two-reflected-pairs-at-one-pole.md#4-from-continuations-to-directions)
therefore introduces just the points (9).

We verify the other operations in detail. All orders are strictly
less than $2D$. For a change of the fixed coordinate along a compact
history the rectangle formula
[(6) here](rational-maps-of-the-gap.md#1-estimates-for-passing-from-one-trace-to-another)
is of the form (3). If the varying physical coordinate is $B(T)$
of order $j$ in $w$, the kernel is
$J((B(T)-B(u))\Delta Y)$ with
$J(z)=\sum_{m\ge0}(-p z)^m/(m!)^2$. Its growth costs
$\exp(O((1+|T|+|u|)^{j/(2D)}))$. The terms from the compact
history obey the corresponding bound in $T$ alone.

For an edge of orders $j,l$ with $j+l<2D$, use a base $o$ in
the common chart. By the preceding paragraph one may change
both fixed coordinates to the values there. Write $B,C$ for
the two physical functions in $T$. With $f,g$ the two traces
of a solution vanishing on the diagonal, its diagonal derivative
$Q$ satisfies
$$
 \begin{aligned}
 f'(T)&=Q(T)+\int_o^T
  \partial_T J((B(T)-B(v))(C(o)-C(v)))Q(v)\,dv,\\
 g(T)&=-\int_o^T J((B(o)-B(v))(C(T)-C(v)))Q(v)\,dv .
 \end{aligned}
 \tag{10}
$$
The first equation is solved by ordered iteration. Its integral
kernel is holomorphic in the two independent variables on the
product of lifted exteriors. The iterated kernels between $u$
and $T$ are holomorphic there too, by path independence on the
simply connected cover, and converge normally on compact sets
by the ordered factorial bound. Substitution in the second equation
therefore gives (3) with $g_0=0$ and a holomorphic $K$.

For the size of this kernel one needs the sharper diagonal
estimate, since an absolute bound on every iterated kernel
separately can be too large. Along a path from $o$ to $T$ via
$u$, write $L_B,L_C$ for the two image lengths. The variation
estimate [(4) in the rational gap proof](rational-maps-of-the-gap.md#1-estimates-for-passing-from-one-trace-to-another)
implies
$$
          |K(T,u)|\le C(1+L_B L_C)\exp(C\sqrt{L_B L_C}).
 \tag{11}
$$
Indeed that estimate bounds $|g(T)|$ by the right side times
$\int|df|$, also for continuous densities $df$ in the path
parameter. To see the latter directly, solve (10) in the path
parameter with the derivatives multiplied by the respective path
velocities. The integral from the second to the first endpoint
of $Q$ times the diagonal Bessel kernel then has zero diagonal
and mixed derivative equal to $-p$ times the two coordinate
velocities times itself. Its first trace has the prescribed
density. Integration on ordered subintervals gives exactly the
double ordered iteration in the cited variation estimate, which
uses only the integral of the absolute density. Approximate unit
mass at the chosen visit to $u$ by continuous densities of
$L^1$ norm one and use continuity of $K$ to obtain (11).
This argument also allows paths going back over earlier portions.

Use radial paths and arcs with bounded turns, returning to a fixed
radius between visits if necessary. Then $L_B=O((1+|T|+|u|)^{j/D})$
and similarly for $C,l$. In the regular case the length is
bounded since the coordinate is analytic in $w$ near zero.
Now (11) gives (4) by $j+l<2D$. Section 1 proves preservation of
the continuation property. Interchanging the traces gives the
reverse implication.

We can now use the [annulus induction for pole orbits](pole-orbits-of-the-gap-map.md#2-why-infinitely-many-reflected-points-cause-no-difficulty)
with the present property in place of its growth requirement.
Both operations preserve it in either direction, including on
differences of solutions. The extra compact histories on a loop
give entire terms of square-root growth in the physical coordinate,
hence subexponential in $T$. The initial collar and its loop
differences satisfy the property for this same reason. At each
switch the auxiliary differences add only finitely many exceptional
points. This supplies the property on the physical determination
reaching $P$ without a restriction on the order in which reflected
edges are used.

In the physical coordinate $X=B_0(w)$ the horizontal trace is
a nonzero multiple of $e^{\eta X}$ plus a subexponential error,
$\eta=ik(d_1-i d_2)/2$. By the coordinate change in Section 1
its physical transform can have a nonzero pole at $\eta$ only
if $b_0\eta\in\mathcal S$. This gives (1).

## 3. The two ends of equal order

For Theorem 2 only loop differences at the ends need a restriction.
For a horizontal trace in the physical coordinate $X$ tending
to infinity use the set of possible rates
$$
 \mathcal S_X=\{\zeta:\zeta^2=-p(c/b)a^{2Dm},\ m\in\mathbb Z\}.
 \tag{12}
$$
For a vertical trace in $Y$ tending to infinity use
$\mathcal S_Y$ with $b,c$ interchanged. In each case require
the property for some finite subset. Use these conditions when
the horizontal parameter tends to infinity and the vertical
parameter tends to zero. We impose no conditions at the reverse ends. Reflection
$t\mapsto r^2/t$ only exchanges the two tested ends with one
another in their respective variables.

Indeed with $v=1/t$ the two continued wall identities use
$$
 X_r=F(r^2 t),\qquad Y=F^\#(1/t),\qquad
 X_r/Y\longrightarrow h_r=(b/c)r^{2D},\qquad r=a,1.
 \tag{13}
$$
The fractional moment lemma in the rescaled coordinates of
[the direction calculation](two-reflected-pairs-at-one-pole.md#4-from-continuations-to-directions)
says that a finite horizontal exceptional set $S$ passes to
a vertical one contained in
$$
              h_r S\ \cup\ \{\zeta:\zeta^2=-p h_r\}.
 \tag{14}
$$
Here the notation means one may use the displayed set. In reverse,
replace $h_r$ by $1/h_r$. Since $r=1,a$, (14) takes finite
subsets of (12) into finite subsets of $\mathcal S_Y$ and the
reverse statement holds too. Compact changes preserve the property
in physical coordinates.

Apply the [loop induction at the ends](pole-orbits-of-the-gap-map.md#4-rational-maps-with-a-pole-at-infinity)
with these conditions. No bounds at any finite nonzero puncture
are needed. A loop difference is auxiliary with finitely many
possible parameter punctures and the just proved property on its
terminal charts. Indeed the initial Green kernel differences are
subexponential and the two operations preserve the property by
(14). A physical access to infinity gives the plane term plus
a subexponential error there. Any other horizontal determination
obtained by compact continuation near infinity differs from it
by such an auxiliary difference. Thus that horizontal trace has
a transform with the continuation property for
$$
                    \{\eta\}\cup S,\qquad S\subset\mathcal S_X
                    \text{ finite}.
 \tag{15}
$$
If $\eta\notin\mathcal S_X$, the transform still has a nonzero
pole term at $\eta$ on the larger-argument side. The auxiliary
part has a holomorphic germ there, and changing the fixed coordinate
multiplies the plane coefficient by a nonzero exponential.

Finally use [the common vertical access in the rational gap proof](rational-maps-of-the-gap.md).
Specifically, after moving to each wall on the physical slice,
retrace the vertical path to the original vertical base and follow
the same path to a small $v$ in both cases, taking $r^2/v$
simultaneously in the horizontal parameter. Thus after undoing
compact fixed changes, the vertical trace is identical for both
comparisons. Continue on an outgoing ray of $t=1/v$ avoiding the
deleted progressions. Each horizontal determination is available
on a full lifted tail by comparison with the physical one and
finitely many auxiliary punctures. The diagonal integral then
continues the common vertical determination through bounded turns
on that tail, with exponential type by the comparable orders.
The prescribed ray and the compact histories can be chosen as
in the cited proof since $F$ is rational.

Start with the horizontal trace for $r=a$, pass to this vertical
trace by (14), and pass back to the horizontal trace for $r=1$.
The resulting finite exceptional set for the latter lies in
$$
              \{(h_a/h_1)\eta\}\cup\mathcal S_X
                     =\{a^{2D}\eta\}\cup\mathcal S_X .
$$
If $\eta\notin\mathcal S_X$ this permits a holomorphic germ at
$\eta$ from the larger-argument side, contrary to (15). Hence
$\eta\in\mathcal S_X$, proving (2).

## 4. Scope

**What worked.** The deformation in (7) needs the kernel bound
only on lifted sectors. It allows a regular parameter value
between two poles, even when the continued trace at that value
is singular. The same transform property on loop differences
at the two ends gives the discrete factor in (2).

**Where this stops.** Products in (1) can give multiple directions
up to sign. In (2) one antipodal pair may remain. The proof at
the ends uses equal orders, and none of these tests handles
arbitrary obstacle boundaries. The
[checks](check_separated_pole_directions.py) illustrate the
contour rotation, separated edges, and rate conversions. The
polynomial kernel test gave absolute errors below $10^{-23}$
for eight rotated integrals. These checks do not establish the
analytic continuation in the proof.
