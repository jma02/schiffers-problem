# Rational maps of the gap between two planar walls

Let $K,W$ be bounded Jordan domains in the plane with
$\overline K\subset W$. Let $A$ be empty or any common collection
of obstacle components at positive distance outside $\overline W$.
Assume $A\cup K$ and $A\cup W$ are admissible sound-soft obstacles
with $C^2$ boundary and connected exteriors.

**Theorem.** Suppose a rational function $F$ maps the annulus
$a<|t|<1$ conformally onto $W\setminus\overline K$, takes the inner
circle to $\partial K$, and is regular and one-to-one on a neighborhood
of the closed annulus. If **all poles of $F$ are simple**, then
$$
 u^\infty_{A\cup K}(\cdot,d)\ne u^\infty_{A\cup W}(\cdot,d)
                \qquad(k>0,\ d\in\mathbb S^1).                   \tag{1}
$$
In particular either of two prescribed directions suffices for this
comparison. The continued map can be many-to-one outside the gap.
There are no conditions on distances or ratios between the poles.

More generally, require simple poles only in $\mathbb C^*$.
Let $p,q$ be the pole orders at infinity and zero respectively,
with zero for a regular value. We prove (1) in the cases
$$
               p=0,\qquad p>q,\qquad p=q=1.                     \tag{2}
$$

For example take $a=1/2$ and
$$
 F(t)=t+\epsilon\left(\frac1t+\frac1{t-3}
                 +\frac1{t-1/3}+\frac1{t-1/12}\right).
$$
For $0<|\epsilon|<10^{-3}$ the sum of the absolute divided differences
of the perturbation terms is less than one on $0.49\le |t|\le1.01$,
by bounding each by $|\epsilon|$ divided by the squared distance
to its pole. The two reflections of $3$ are both poles. This
example is outside the [holomorphic continuation on the punctured plane](annulus-without-growth-bounds.md)
and the map has a pole in the finite exterior.

The proof uses the two wall identities to continue characteristic
traces one annulus at a time. A continuation around a loop can change
a trace. We control this change, which is important when comparing
the two reflected paths. We use the
[diagonal integral](../scratchpad2/rational-no-centered-pole.md)
and the [Laplace calculation for two comparable poles](../scratchpad2/equal-track-laplace-test.md)
from the exterior-map arguments. The map here is only prescribed on
the gap.

## 1. Estimates for passing from one trace to another

Write $\lambda=k^2/4$. Consider a holomorphic germ in two parameters
satisfying
$$
        V_{st}=-\lambda B'(s)C'(t)V,\qquad V(s,s)=0 .           \tag{3}
$$
The letters $B,C$ in this section denote two scalar maps, initially
regular as holomorphic functions. Their derivatives may vanish.
At a common base point $s=t=o$, write
$f(s)=V(s,o)$ and $g(t)=V(o,t)$.

**Propagation on a path.** Given $f$, the diagonal condition determines
$g$. Along any compact piecewise smooth path from $o$ on which $B,C$
are holomorphic and $f$ continues, $g$ continues as well. If $L_B,L_C$
are the lengths of the two image paths counting repetitions, and
$\operatorname{var}$ denotes total variation along the path, then
$$
  \operatorname{var}(g)
  \le C_k(1+L_B L_C)\exp(C_k\sqrt{L_B L_C})\operatorname{var}(f).
                                                                 \tag{4}
$$
The same holds with the roles reversed. To verify continuation put
$Q(s)=V_s(s,s)$ and
$$
 J(z)=\sum_{l\ge0}\frac{(-\lambda z)^l}{(l!)^2}.
$$
The solution is
$$
 V(s,t)=\int_t^s Q(r)
           J\big((B(s)-B(r))(C(t)-C(r))\big)\,dr.              \tag{5}
$$
Indeed differentiation verifies the equation, the zero trace and
the derivative $Q$ there. These data determine the Taylor series
successively by (3). Differentiating (5) in $s$ at $t=o$ gives $Q(s)$
plus an integral of $Q$ with holomorphic kernel for $f'(s)$.
The integral equation continues $Q$ by ordered iteration along the
path, with the $j$th iterate bounded on a compact history by a
constant to the power $j$ divided by $j!$. Continuing on short final
disks gives holomorphic germs, also when the path crosses itself.

For the sharper bound use $D=V_s$ on ordered points $o\le t\le s$
of the path, with order always referring to the path parameter.
Then
$$
 D(s,t)=f'(s)-\lambda B'(s)\int_o^t C'(r)
                                    \int_r^s D(u,r)\,du\,dr .
$$
Iterate and integrate the absolute value at $t=s$ against $|ds|$.
In the term of degree $l$ in $\lambda$, the $l$ integrations
against $|dB|$ are ordered, as are the $l$ against $|dC|$.
The final $|df|$ integral costs at most $\operatorname{var}(f)$.
Dropping the other ordering constraints gives
$$
       \int |Q(s)|\,|ds|\le
                e^{2\sqrt{\lambda L_B L_C}}\operatorname{var}(f).
$$
Differentiating (5) in $t$ at $s=o$ for $g'$ gives the endpoint term
$-Q(t)$ and the integral term bounded in variation by
$\lambda L_B L_C e^{2\sqrt{\lambda L_B L_C}}\int|Q(s)|\,|ds|$.
This proves (4).

**Changing a fixed coordinate.** We also use the ordinary solution
from the two coordinate traces without a diagonal condition.
If $f(o)=g(o)=v_0$, it is
$$
\begin{aligned}
 V(s,t)={}&v_0 J((B(s)-B(o))(C(t)-C(o)))\\
 &+\int_o^s J((B(s)-B(r))(C(t)-C(o)))\,df(r)\\
 &+\int_o^t J((B(s)-B(o))(C(t)-C(r)))\,dg(r).
\end{aligned}                                                     \tag{6}
$$
The two base coordinates may also be different, with the corresponding
lower limits. Direct differentiation verifies (6). It continues the
solution along independent paths. The supremum and the variation
of a trace with one endpoint held fixed are bounded by the same
factor as in (4), after increasing $C_k$, times
$|v_0|+\operatorname{var}(f)+\operatorname{var}(g)$ on the two paths.
In particular a change of the fixed coordinate along a compact path
costs at most a polynomial times $\exp(C\sqrt{1+L})$ when the other
image path has length $L$.

## 2. Passing a simple pole in both coordinates

Call growth in a large variable $X$ **subexponential** if for each
$\epsilon>0$ the modulus is at most $C_\epsilon e^{\epsilon |X|}$
on each bounded interval of unwrapped arguments at sufficiently
large radius. Constants can depend on the interval and the access
path. The same bound holds for derivatives by Cauchy's estimate.

Suppose $B,C$ both have simple poles at the endpoint of a continuation
of (3). In physical coordinates $X=B(s),Y=C(t)$ the diagonal
then has the form
$$
             X=cY+\delta(1/Y),\qquad c\ne0,                    \tag{7}
$$
where $\delta$ is holomorphic at zero. The solution in these
coordinates satisfies $V_{XY}=-\lambda V$.
Assume $f$ has subexponential growth in $X$ on the chosen
continuation through bounded turns. We claim that $g$ then has
subexponential growth in $Y$.

First, (4) gives at most exponential growth for $g$. Indeed radial
paths with bounded turns have image lengths $O(|Y|)$ in both
coordinates. We can change the fixed coordinates in the traces
to any fixed points near the two ends by (6), preserving the
two respective bounds. Take a large positive $Y_0$ and
$X_0=cY_0+\delta(0)$ on the chosen lifts. Write
$$
      u(z)=V(X_0+z,Y_0),\qquad h(y)=V(X_0,Y_0+y).
$$
The solution and the traces here use the histories of (7).
The [Laplace calculation](../scratchpad2/equal-track-laplace-test.md)
gives the following two statements for
$H(\zeta)=\int_0^\infty e^{-\zeta y} h(y)\,dy$, initially far to
the right.

* If $u$ has subexponential growth, $H$ continues along every
  path avoiding zero.
* If $u(z)=a_0 e^{\eta z}+u_0(z)$, $a_0\eta\ne0$, with $u_0$
  of subexponential growth, $H$ continues along paths avoiding
  zero and $c\eta$. On approaching $c\eta$ along a final straight
  radial segment it satisfies
  $$
       H(\zeta)=-\frac{a_0}{\zeta-c\eta}
                    +O(1+|\log|\zeta-c\eta||).                 \tag{8}
  $$

We specify why the calculation there applies with our growth
hypothesis. Its power bound $\exp(C|z|^\gamma)$, $\gamma<1$, on
the remainder is used to continue
$$
       \int_0^\infty e^{-\zeta s} c u_0'(b+cs)\,ds
$$
by rotating the end of the ray, uniformly in small complex $b$.
On each compact portion of an access away from zero choose
directions with $\Re(\zeta s)>\epsilon |s|$ on the terminal
rays, and use the subexponential bound with exponent smaller
than $\epsilon/(2|c|)$. This proves the same continuation,
including the uniform bounds for the Taylor coefficients in $b$.
For the rest of the calculation finite exponential type suffices.
In brief, with $\alpha=-\lambda c$, $s=\zeta+\alpha/\zeta$,
$D=\zeta-\alpha/\zeta$, the transform of $V(X_0+cy+b,Y_0+y)$
in $y$ at $s$ is
$$
 \frac{1}{D}\left[
 e^{-\lambda b/\zeta}\zeta H(\zeta)
 +\int_0^b e^{-\lambda(b-t)/\zeta} u'(t)\,dt
 +\int_0^\infty e^{-\zeta t} c u'(b+ct)\,dt
 \right].
$$
The diagonal identity substitutes $b=\delta(1/(Y_0+y))-\delta(0)$.
As in equations (5) and (6) of the linked calculation, each
positive power $(Y_0+y)^{-l}$ integrates the corresponding transform
$l$ times with the exponential weight. The substitution
$ds/D=d\zeta/\zeta$ removes the possible critical points of $s$.
The resulting kernels are normally summable on compact paths
by the factors $1/(l-1)!$. Thus the integral equation continues
$\zeta H$, and only the term without any integration contributes
a pole. Higher terms cost at most the logarithm in (8).

For the first statement we need to pass **back** to subexponential
growth of $h$. Here is the argument. The continuation of $H$ is
single-valued on $\Re\zeta>0$. In every strip
$\epsilon\le\Re\zeta\le M$ it satisfies
$$
                       H'(\zeta)=O(|\Im\zeta|^{-2})
                  \quad (|\Im\zeta|\to\infty).
$$
Indeed rotate the ray of integration for the transform of $-yh(y)$
to angle $-\operatorname{sgn}(\Im\zeta)\pi/4$. The translated
sector is in the exterior chart for $Y_0$ sufficiently large.
At a sufficiently large real part the rotation follows by integrating
over circular arcs, using the exponential bound for $h$. The rotated
integral converges and gives the stated bound throughout the strip
at large imaginary part, by continuation. Increase $M$ first if
necessary. Fourier inversion for the integrable, exponentially
damped function $yh(y)$ on the positive half-line gives the inverse
transform on the right vertical line. Shift that line to
$\Re\zeta=\epsilon$ using the derivative bound. This gives
$|yh(y)|\le C_\epsilon e^{\epsilon y}$ for real $y\ge1$.

The same proof applies along any lifted ray by rotating the two
coordinates in opposite senses, preserving the mixed equation.


To make the bound uniform in a sector, first use a single fixed
horizontal coordinate $X_*$ for the vertical trace. Its transform
on any chosen ray has the same continuation away from zero as in
the first statement. In fact changing $X_0$ to $X_*$ on any fixed
path in the product changes the transform by
$$
 H_{X_*}(\zeta)=e^{-\lambda(X_*-X_0)/\zeta}H_{X_0}(\zeta)
    +\frac1\zeta\int_{X_0}^{X_*}
         e^{-\lambda(X_*-t)/\zeta}\,d_t V(t,Y_0).                \tag{9}
$$
This follows by transforming the mixed equation and also holds
on parametrized paths through critical points. The integral is
holomorphic for $\zeta\ne0$. Thus inversion gives the bound on
each ray for the same fixed trace. On sectors of opening less
than $\pi$, subexponential bounds on the two bounding rays and
an exponential bound inside imply subexponential growth throughout.
For example center the sector on the positive axis and multiply
by $\exp(-\epsilon Y-\rho Y^\gamma)$ with $1<\gamma<\pi/(\text{opening})$.
Use the maximum principle on truncated sectors, then let
$\rho\downarrow0$. Finitely many sectors cover a bounded interval
of arguments. This proves the claim. Formula (9) also shows that
a pole as in (8) cannot disappear on changing the fixed coordinate.

## 3. Continuing the two traces through successive annuli

Assume equality in (1). The physical total field $U$ for $A\cup K$
vanishes on both walls by Rellich's lemma. In the independent
coordinates $X=x_1+i x_2,\ Y=x_1-i x_2$, put
$$
      F^\#(v)=\overline{F(\bar v)},\qquad
      V(t,v)=U(F(t),F^\#(v)).
$$
The real slice is $v=\bar t$. The identities are
$$
 V_{tv}=-\lambda F'(t)(F^\#)'(v)V,\qquad
 V(t,r^2/t)=0\quad(r=a,1).                                     \tag{10}
$$
The zeros start on the respective real circles. Initially the
field has analytic germs in a neighborhood of each real point
of the closed gap. At the inner wall this follows also from
[the Fourier continuation in the annulus](finite-laurent-annulus-exclusion.md#2-continuation-on-the-punctured-parameter-plane).
Only a small positive angular strip is needed there. Since $F$
is holomorphic near the closed annulus, use the finite weighted
coefficient bound there with one sufficiently small positive
weight. The resulting exponential bounds for the field coefficients
and their radial derivatives allow propagation from the inner
rim a shorter distance than the weight, by the same Fourier
iteration. This gives the required real analytic extension
and hence the local complexification.

Choose a physical base point $(t_b,\bar t_b)$ in the gap.
The two initial characteristic traces are
$$
                  V(t,\bar t_b),\qquad V(t_b,v).
$$
They continue along all paths in the gap in each parameter, by
the physical Green formula on the product of the two exterior
covers. In fact a boundary source at $z$ gives a Hankel kernel
with squared distance $(X-z)(Y-\bar z)$. Its logarithms are
continued separately. With one coordinate fixed, a turn adds
an entire function of the other physical coordinate bounded by
$C\exp(C\sqrt{1+|X|})$ or its $Y$ counterpart. This follows from
the logarithmic term multiplying the regular Bessel series in
the [order-zero kernel](https://dlmf.nist.gov/10.8.E2).
The conormal single layer suffices because the total field has
zero Dirichlet data. The incident exponential has no such change.

The traces continue on a slightly larger annulus with the same
description of their changes. Indeed at each rim use the local
complexification above, and transport the fixed coordinate back
to the base by (6) along a path in the gap. On the overlap these
are the old traces by continuation from the physical slice. The
only loops of the annulus needed are turns inside the gap.
Equivalently the resulting collar germs glue on the logarithmic
strip, with other sheets supplied by the entire changes just
described. We choose accesses to each wall from the base along
the physical slice so (10) holds on the reached pair of lifts.

**The class used to bound changes of branch.** Delete from
$\mathbb C^*$ a locally finite set $S$ containing the nonzero
finite poles of $F,F^\#$ and invariant under $t\mapsto a^2/t$
and $t\mapsto1/t$. Take just the orbits of the poles under these
maps and conjugation. This works because the orbits consist of
finitely many geometric progressions with ratio $a^2$.
All base points and wall accesses can be taken off $S$.

For the present proof call a one-variable germ *small* if it
continues along every path in the sphere off $0,\infty$ and a
**finite** subset of $S$, with the following growth on every
determination and every bounded interval of unwrapped angles.

* At a deleted finite nonzero point $z_0$ its growth is
  subexponential in $1/(z-z_0)$.
* At the ends its modulus is bounded by
  $C_\epsilon\exp(\epsilon |z|^m)$ near infinity and
  $C_\epsilon\exp(\epsilon |z|^{-m})$ near zero for every
  $\epsilon>0$. Take $m=p$ if $p>q$, $m=1$ if $p=q=1$, and
  $m=1+q$ if $p=0$.

This is a vector space preserved by continuation and the two
reflections of the parameter. It includes the entire changes
from the initial annulus composed with the rational maps. We
need two operations preserving the bounds.

1. In (6) change the fixed coordinate on a compact path.
   If the trace in the varying coordinate is small, so is the
   resulting trace. The extra poles come only from the varying
   rational map. Indeed the image length to a pole of order $d$
   at parameter distance $\rho$ is $O(1+\rho^{-d})$ along a
   radial access with bounded turns. The cost in (6) is bounded
   by a polynomial times $\exp(C\rho^{-d/2})$. Variation of the
   input trace obeys the same subexponential bounds as its values
   by Cauchy's estimate on disks of radius proportional to $\rho$.
2. At a wall base point $t_r$, $v_r=r^2/t_r=\bar t_r$, apply
   (3) with $B(t)=F(t), C(t)=F^\#(r^2/t)$. Passing from either
   coordinate trace vanishing at the base to the other by the
   diagonal identity preserves smallness. Indeed it adds at most
   the finitely many poles of $B,C$, by (5). At nonzero finite
   points use (4) if at most one has a pole, and Section 2 if
   both do. At either end use (4) if $p+q<2m$ and Section 2 in
   the remaining case $p=q=1$.

Both operations also preserve the **local** subexponential bound
near a finite nonzero deleted point if the input continues only
on a region around that puncture, on the lifted sectors in
question. For Section 2 the independent continuation in the two
variables is supplied by (5) or (6).

**Why the operations also preserve control of loops.** For a
connected parameter region with $S$ removed, require that a trace
continue on every path in it, that every difference after a loop
be a small germ in the global sense above, and that each determination
have the local subexponential bound at the punctures in that region.
These requirements hold on the initial larger annulus by the
physical calculation. We check their preservation carefully.

For operation 1 use (6). After a loop of the varying coordinate,
the other initial trace changes by an entire function of its
physical coordinate with growth at most $C\exp(C\sqrt{1+|X|})$
or its counterpart. Indeed only an integral along a compact extra
history is added at the fixed base value of the varying coordinate.
The difference of solutions has that trace and the assumed small
difference in the varying coordinate. Apply operation 1 to the
difference. This proves the loop bound, and the local growth
bound was checked above.

For operation 2 continue both variables simultaneously around
the same loop in (3). The returned solution still has zero
diagonal. A trace of the returned solution differs from the trace
continued in its own variable alone by an entire function of the
physical coordinate with the same square-root exponential bound.
In (5) this is exactly the integral along the extra fixed compact
history at the other end of the integral. Thus the difference
between the returned and initial solutions has a small input
trace. It vanishes at the base by the diagonal condition. Its
output trace is small by operation 2, giving the required loop bound
after subtracting the extra entire term. This reasoning does
not require either trace to be single-valued.

**Enlargement.** Put $L=-\log a>0$. Start with the annulus
$-L-\delta<\log|t|<\delta$ for small $\delta>0$, deleting $S$.
Suppose both traces have the three stated properties on
$$
           -L-b<\log |t|<b,\qquad b\ge\delta .
$$
At wall $r$ change the fixed coordinate by operation 1 to the
physical wall base. Reflect the other parameter by $r^2/t$ and
apply operation 2 to the wall identity. Return the fixed coordinate
along the reverse path by operation 1, using the other trace on
that compact path. This extends either original trace to the
reflected annulus, with the three properties. The starting germs
are the prescribed ones: the fixed paths to the two wall base
coordinates were chosen together on the physical slice. In (6),
returning the fixed coordinate reverses just that coordinate's
path. The remaining base path lies in the old annulus.

The old and each reflected annulus have connected overlap even
after deleting $S$. On that overlap the germs agree along the
chosen accesses. Any other determinations there differ by small
germs, by closing up the comparison paths in the respective
annuli. Thus continuation across a switch of annuli is available
for every incoming branch. Continue the small difference separately
on the next piece. A compact path uses finitely many such pieces,
and on a loop the final difference is small by addition. This
also preserves the bound at each puncture by working in one
annulus containing a disk about it. The two reflections enlarge
the range to
$$
                    -2L-b<\log|t|<L+b .
$$
Here the left end from the inner reflection is $-2L-b$ and the
right end from the outer reflection is $L+b$. Iteration proves
the three properties on all of $\mathbb C^*\setminus S$.
In particular at every **finite nonzero** pole even the original
continued trace must have subexponential growth in the inverse
parameter distance. At infinity we have so far bounded only
**differences** after loops.

## 4. Following the physical exterior to infinity

Start in the gap and take a physical path to infinity in the
exterior of $A\cup K$, avoiding the finitely many critical values
of $F$ and the value $F(\infty)$ if finite. Choose the starting
point accordingly. Lift this path by the rational map starting
in the gap. After a compact initial part use an outgoing ray.
Such lifting follows from the local inverse away from critical
values and compactness of the sphere. The lift approaches a pole.
It cannot reach zero because it cannot cross the inner circle,
whose image is $\partial K$. The lifted path may be perturbed
off $S$ through the same physical fluid. On any compact part
only finitely many points need to be avoided. Near a pole we may
vary the terminal angle slightly, or choose an access ending in
a pole chart and use the native solution throughout that chart.

Put
$$
  \eta=ik(d_1-i d_2)/2,\qquad \sigma=ik(d_1+i d_2)/2 ,
$$
where $(d_1,d_2)$ are the two real components of the **one**
incident direction. For fixed $Y_b=F^\#(\bar t_b)$ the horizontal
trace on this access is
$$
        e^{\eta X+\sigma Y_b}+O(\exp(C\sqrt{|X|})),\qquad X=F(t).
                                                                 \tag{11}
$$
Indeed use the same compact physical boundary representation as
in Section 3 with $Y_b$ fixed. The regular and logarithmic series
for the Hankel kernel give the square-root exponential bound on
bounded turns, since its squared argument is $O(|X|)$ and the
logarithms cost at most $O(1+\log|X|)$ there. The fixed coordinate
is away from the boundary. At large $X$ this determination can
be followed on every fixed sector of the logarithmic exterior.
If the reached pole is finite and nonzero, (11) contradicts the
local growth bound of Section 3 by choosing a ray with
$\Re(\eta X)>c|X|$. This proves the case $p=0$.

Suppose then that the physical access reaches infinity, $p>0$.
A useful consequence of (11) is that on every access to a
sufficiently large regular parameter, the first trace is the
incident exponential plus a remainder bounded by
$C_\epsilon\exp(\epsilon |t|^p)$ for every $\epsilon>0$ on bounded
turns towards infinity. To see this, compare there with the
physical determination continued inside a far exterior in the
$t$ plane. The two paths from the base differ by a loop.
Their difference is small and has only finitely many possible
punctures away from the ends. Thus the compared determination
continues through a full logarithmic exterior after avoiding those
finitely many points. Although $S$ itself may be unbounded,
the difference germ has no such infinite exceptional set.
When following a specified path to infinity in the complement
of $S$, take its tail after its last visit to the finitely many
punctures of that difference. Formula (6) gives the analogous
conclusion for the same horizontal access after any fixed change
of the $Y$ coordinate: subtract the incident solution before using
(6), and the remainder keeps the bound. The plane coefficient
becomes $e^{\sigma Y}$.

## 5. The two incompatible rates

We now require the **same** vertical determination in the two
wall identities. Choose a common endpoint $v_*$ near zero off the
deleted set. Use a path from $\bar t_b$ to $v_*$ avoiding $S$.
For each $r=a,1$ start at the physical wall base of Section 3.
After reaching it from the base pair, follow the reverse of the
vertical access and then the chosen path to $v_*$. At the same
time follow $t=r^2/v$ in the horizontal parameter starting at
$t_r$. The invariance of $S$ permits both continuations. By (6)
we can continue independently in the two coordinates, and the
identity (10) persists along this simultaneous continuation.
The vertical path from $\bar t_b$ has merely acquired an initial
retracing, so its determination
$$
                           g(v)=V(t_b,v)
$$
is identical for both comparisons. The horizontal paths may be
different. With $T=1/v$ we have two tracks
$$
       X_r(T)=F(r^2 T),\qquad Y(T)=F^\#(1/T),\qquad
       V=0\ \text{on each reached pair}.                       \tag{12}
$$

Follow a ray towards large $T$ avoiding $S$ in both parameters.
We may choose its argument off the finitely many angular directions
of the deleted progressions. Write $F(T)=b_p T^p+O(T^{p-1})$,
$b_p\ne0$. By Section 4, on each horizontal determination at
the original fixed coordinate $Y_b$ the trace is
$$
        e^{\sigma Y_b}e^{\eta X_r(T)}
                          +O_\epsilon(e^{\epsilon |T|^p}).      \tag{13}
$$
These estimates hold on sectors about the ray, after the compact
access, and therefore for first derivatives with polynomial losses.
For (12), each trace at the wall base rather than the original
fixed coordinate is obtained by a fixed compact change as in (6).
At the initial part of (12) one may use the two wall bases directly
in (4). Its paths start at $v_r$, include the fixed reverse access
and continue to the end of the ray. Formula (6) changes the fixed
coordinate back to the original base, along the reverse horizontal
access for the vertical trace. These changes use only compact
histories in the coordinate held fixed.

**If $p>q$.** Choose the angle $\phi$ of the ray so that
$M=\Re(\eta b_p e^{ip\phi})>0$. On the track $r=a$ up to
$|T|=R$, the variation of the horizontal trace in (13), including
its fixed access, is bounded by
$$
                     \exp((a^{2p}M+o(1))R^p).
$$
Indeed the real part of the exponent at modulus $s$ is
$a^{2p}M s^p+O(s^{p-1})$ and one may use any positive exponent
smaller than $a^{2p}M$ for the remainder in (13). The image
lengths in (12) are $O(R^p)$ and $O(1+R^q)$, respectively,
the latter being bounded if $q=0$. Thus every factor from
(4) or a fixed-coordinate change in (6) is $\exp(o(R^p))$.
Pass first from the horizontal trace on the inner track to the
common $g$, and then in reverse from this $g$ to the horizontal
trace on the outer track. The necessary compact initial portions
of the vertical paths have bounded variation and their tails are
the same. The resulting upper bound for the final value at $r=1$
is $\exp((a^{2p}M+o(1))R^p)$. But (13) gives modulus
$\exp((M+o(1))R^p)$. Since $a<1$ this is impossible.

**If $p=q=1$.** Write $Y(T)=b_- T+O(1)$, $b_-\ne0$.
The two tracks, in the common $Y$ coordinate, are
$$
          X=c_rY+\delta_r(1/Y),\qquad
               c_r=r^2 b_1/b_-,\quad r=a,1 .                   \tag{14}
$$
Both corrections are holomorphic at zero. On the chosen
continuations the vertical trace has at most exponential growth
on lifted sectors at infinity in $Y$. To justify this even across
the deleted progressions, use the first track and (5), starting
with its horizontal determination (13). On the tail this input
is available through every bounded turn, since the comparison
in Section 4 involved only finitely many punctures. There are
no further coefficient poles there in the punctured parameter
neighborhood. Equations (4) and (6) continue the vertical trace
through this same range with at most exponential growth. The
second track gives the identical continuation by equality on
the initial germ. Thus we may in particular use the same large
positive $Y_0$ and positive terminal ray on the common lift.

For each $r$ apply (8) with $X_{0,r}=c_rY_0+\delta_r(0)$.
The horizontal trace at fixed $Y_0$ has the form required there,
with coefficient $a_{0,r}=\exp(\eta X_{0,r}+\sigma Y_0)\ne0$
in the translated coordinate. This follows by subtracting the
plane solution before changing the fixed coordinate in (13).
By (9) the transform of the **same** vertical trace at $t_b$
therefore continues along paths avoiding $0,c_r\eta$ and has
a nonzero pole term at $c_r\eta$. The change of fixed coordinate
in (9) can follow the lifted horizontal history back to $t_b$.
Its multiplier never vanishes and its integral has no singularity
at a nonzero point.

Now $c_a\eta$ and $c_1\eta$ are different and nonzero.
Approach the first point by a path from the common right half-plane
avoiding both points and zero until its endpoint, with a final
straight segment. The calculation with $r=1$ is holomorphic
through the endpoint. The calculation with $r=a$ has the
nonzero pole term there. This contradiction proves (1).
$\square$

**Checks.** The [example and integral checks](check_rational_gap.py)
bound the perturbing divided difference in the example by $0.052$.
For an antisymmetric pair of characteristic exponentials, (5),
(6), the shifted straight-diagonal transform and (9) give eight
numerical comparisons with errors below $10^{-32}$. These check
the signs and normalizations. The continuation and the estimates
above are analytic arguments.

**What worked and what remains.** The loop estimates permit the
two wall identities to use different horizontal paths and a
single vertical trace. Comparing the two rates then suffices even
when the exterior material has many components. The argument at
simultaneous simple poles uses the holomorphic correction in
(7). Higher-order poles can give fractional powers in that
correction. More fundamentally, an arbitrary conformal map of
a gap need not be rational or continue along the required paths.
The proof gives no uniqueness assertion for such a general pair.
