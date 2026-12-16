# Two reflected pairs at one pole and longer chains of equal orders

Use the planar sound-soft setting of
[one exceptional reflected pair](one-exceptional-reflected-pair.md).
Thus a conformal map $F$ of $a<|t|<1$ parametrizes the gap
between $K$ and $W$, with arbitrary common components $A$ outside.
Keep the continuation and reachability hypotheses there at the
finite exterior pole $P$ of order $D$. The same chain has
horizontal and vertical coordinates
$$
 B_j(w)=F(a^{2j}P e^w),\qquad
 C_j(w)=F^\#(a^{-2j} e^{-w}/P),\qquad
 F^\#(v)=\overline{F(\bar v)}.
$$
The edges at $B_j$ join it to $C_j$ and $C_{j-1}$.
The weight of a vertex is its pole order at $w=0$ and edge
weights are sums. Write $b_j,c_j$ for the coefficients of
$w^{-D}$ at vertices of order $D$.

**Theorem 1.** Suppose $C_{-1}$ and $C_0$ have order $D$, and
every edge except the two at $B_0$ has weight $<2D$. Then
**any two distinct nonopposite directions chosen in advance**
distinguish $K\cup A$ from $W\cup A$ at every $k>0$.

In fact if one incident direction $d=(d_1,d_2)$ gives identical
complex far fields, then
$$
             c_{-1}=c_0=b_0(d_1-i d_2)^2.
 \tag{1}
$$
Thus if the two reflected coefficients differ, even a single
arbitrary wave distinguishes these obstacles. When they agree,
(1) still requires their modulus to be $|b_0|$ and fixes the
direction up to reversal.

For example, let $F$ be rational and finite at infinity. Its only
poles in $\mathbb C^*$ can be $P$, $1/\bar P$ and $a^2/\bar P$,
of the same arbitrary order, with $|P|>1/a$ and $|P|$ not an integral
power of $a$. Then the labels do not repeat and the remaining
weight inequalities hold. The gap collar assumption is still
required. The exterior pole is reachable by properness as in
the preceding result.

**Theorem 2.** More generally take a finite consecutive block of
vertices of order $D$ containing $B_0$. Suppose every edge outside
the block, including the two leaving it, has weight $<2D$.
If one direction gives equal patterns, then for **some** internal
edge $(B_j,C_l)$,
$$
                  b_0^2(d_1-i d_2)^2=b_j c_l .
 \tag{2}
$$
Only products of modulus $|b_0|^2$ need be considered. For two
prescribed waves (2) must hold for each of them. Theorem 1 is
stronger for a block of three centered at $B_0$, where it requires
both products to agree.

The proof studies the Laplace transform along a characteristic
line. A fractional power correction to a linear zero curve can
be unbounded at infinity. We account for it by continuing a
sequence of integrals with negative fractional powers before
recovering positive powers by differentiation.

## 1. The local continuation statement

On lifted exteriors of disks let $f(X)$ be holomorphic and of
exponential type, meaning $|f(X)|\le C e^{C|X|}$ on every bounded
interval of unwrapped arguments. Put
$$
                  L_f(\zeta)=\int e^{-\zeta X}f'(X)\,dX .
 \tag{3}
$$
Start on a fixed lift at a finite point and use a compact access
then a terminal ray with $\arg X=-\arg\zeta$. For large modulus
on any bounded lifted angular interval these define compatible
germs by rotation and the exponential bound. A change of start
along a fixed path adds an entire function. For each full turn of the transform variable the terminal ray
uses the opposite turn of the physical variable. Whenever
the trace is subexponential, meaning a bound $C_\epsilon e^{\epsilon|X|}$ for every $\epsilon>0$, this already continues
(3) throughout the logarithmic cover of $\mathbb C^*$.

Here is the precise continuation property used for a finite
set $S\subset\mathbb C^*$. On the logarithmic cover take the
open sectors between consecutive lifts of rays through $S$.
Require (3) to continue from large radius throughout each sector,
and **from the side of larger argument** to a holomorphic germ
at each nonzero point of its lower boundary ray outside $S$.
For empty $S$ require continuation on the whole cover. We allow
subdivision by extra rays. Enlarging $S$ always preserves the
property. The one-sided convention does not prescribe continuation
through a point of $S$.

**Lemma.** Let $U_{xy}=U$ on a product of lifted exterior charts,
with a zero $x=b(y)$ on corresponding lifts, where
$$
             b(y)=y+y\mu(y^{-1/D}),\qquad
             \mu\text{ holomorphic near }0,\quad\mu(0)=0 .
 \tag{4}
$$
Suppose a vertical trace is of exponential type and has the
property for $S$. Then a horizontal trace is of exponential
type and has the property for $S\cup\{-1,1\}$. The reverse
statement holds as well.

Trace estimates and (3) are unaffected in the required sense by
a compact change of the fixed coordinate. For the mixed equation
$U_{XY}=-pU$ the transform of a horizontal trace changes by
multiplication by $e^{-p\Delta Y/\zeta}$ plus a function
holomorphic off zero. This follows by integrating the mixed
equation against $e^{-\zeta X}$ and integrating once by parts
in $X$, with a boundary term at the finite start. The same proof
works for the formal transport (4) of the
[preceding proof](one-exceptional-reflected-pair.md#1-what-is-preserved-when-a-path-crosses-the-cut-twice).
A translation in the varying coordinate gives an exponential
factor and a compact integral. Exponential type of the opposite
trace follows from the variation estimate
[(4) in the rational gap proof](rational-maps-of-the-gap.md#1-estimates-for-passing-from-one-trace-to-another)
since both path lengths are $O(|y|)$ on a radial approach with
bounded turns. That proof bounds the diagonal derivative in the
same way.

Fix a desired transform argument and rotate both variables by
a unit complex factor $\omega$ of opposite argument, writing
the old coordinates as constants plus $\omega$ times the new.
Translate to a point of the curve sufficiently far out on that
lift. Follow both coordinates together there. In (4) the lifted
argument of the ratio tends to zero by our choice of the relative
lifts, and changing it by an integral turn preserves the exceptional
set on the logarithmic cover. In the new variables $U_{xy}=\omega^2 U$, the curve has
$b(0)=0$, $b'(t)$ uniformly close to one for $t\ge0$, and
(4) still holds at infinity with a possibly different $\mu$.
Indeed translating the convergent series and expanding in the
reciprocal root preserves its form. Use $h(y)=U(0,y)$,
$f(x)=U(x,0)$, $n(t)=U_y(b(t),t)$. For large positive $r$,
$$
 \begin{aligned}
 G(r)&=r\int_0^\infty e^{-r y}h(y)\,dy
       =\int_0^\infty e^{-r t-\omega^2 b(t)/r}n(t)\,dt,\\
 H(r)&=r\int_0^\infty e^{-r x}f(x)\,dx
       =-\int_0^\infty e^{-r b(t)-\omega^2 t/r}n(t)\,dt .
 \end{aligned}
 \tag{5}
$$
These left sides are (3) since both traces start at zero.
Indeed the diagonal formula with $J(z)=\sum z^m/(m!)^2$ gives
$$
 U(x,y)=\int_{b^{-1}(x)}^y
          J(\omega^2(x-b(t))(y-t))n(t)\,dt .
$$
For the horizontal integral first follow the path $x=b(v)$,
which can be straightened at infinity for large $r$ by exponential
decay. After interchanging integrations use
$\int_0^\infty e^{-r u}J(-\omega^2 t u)\,du=e^{-\omega^2t/r}/r$
on the translated terminal path. This follows by the series
and contour deformation. Absolute convergence follows from
$|J(z)|\le e^{2\sqrt{|z|}}$, $b'\simeq1$ in the sense
$|b'-1|<1/4$, and exponential type of $n$. The vertical formula
follows directly by integrating in $y$ first.

Write $\delta(t)=b(t)-t$,
$$
 s=r+\omega^2/r,\qquad \phi(s)=\omega^2/r,\qquad
 N(s,h_*)=\int_T^\infty e^{-s t-h_*\delta(t)} n(t)\,dt .
 \tag{6}
$$
Initially $T$ is large and $\Re s$ is sufficiently large.
Up to integrals on $[0,T]$, holomorphic off $r=0$, (5) gives
$G(r)=N(s,\phi(s))$ and $-H(r)=N(s,r)$. We will recover the
second integral from continuation of the first.

## 2. Continuing the fractional moments

Let $r_1>0$ be the desired radius with $r_1\ne\pm\omega$.
Take $r_0$ sufficiently large and $0\le u\le1$. We can reach
$r_1$ by the path
$$
 r(u)=((1-u)r_0+ur_1)\exp(i\epsilon u(1-u)),\qquad
 q(u)=r(u)+\omega^2/r(u)
 \tag{7}
$$
for sufficiently small $\epsilon>0$. Use the side of larger
argument in the hypothesis on $G$, taking the sector narrow
enough to meet no other input ray. If the target is in a sector
we can also take $\epsilon=0$ whenever $\omega^2\ne1$.
The target must avoid the rotated input set.

The projected path $q$ is simple and regular. Distinct radii
could have the same projection only if the product of their
$r$ values were $\omega^2$. For $\omega^2\ne1$ choose $\epsilon$
small enough to exclude this by argument. For $\omega^2=1$
the two endpoints have product greater than one, while a pair
involving an interior point has strictly positive total argument
less than $2\pi$. This also avoids the critical points in the
interior and the endpoints are regular. With $s_0=q(0)$,
$$
                  \Re(s_0-q(u))\ge c u .
 \tag{8}
$$
For $\epsilon=0$ factor the difference as
$(r_0-r(u))(1-\omega^2/(r_0 r(u)))$ and take $r_0r_1>2$.
Small perturbations preserve the assertion by compactness after
division by $u$. Hence $\phi$ in (6) is analytic on a thin
neighborhood of the simple arc by inversion, and its divided
differences are bounded there after shrinking. The same holds
for the continued germ $G(r)$ pulled back to this arc.

For integers $m\ge0$ set
$$
 J_m(s)=\int_T^\infty t^{-m/D} e^{-s t-\phi(s)\delta(t)} n(t)\,dt .
$$
We know continuation of $J_0$ by hypothesis. We claim that all
$J_m$ continue, with $\sup_m R^m|J_m|$ locally bounded for
any sufficiently large prescribed $R$ if $T$ is then large enough.
For $m>0$ let $\alpha=m/D$, $\phi[w,s]=(\phi(w)-\phi(s))/(w-s)$,
with the derivative on the diagonal. The equations are
$$
 \begin{aligned}
 J_m(s)&=A_m(s)+\sum_{j\ge0}\int_s^{s_0}
       \frac{(w-s)^{\alpha-1}}{\Gamma(\alpha)}
                       K_{mj}(w,s)J_j(w)\,dw,\\
 K_{mj}(w,s)&=[z^j]\,(1+\phi'(w)\mu(z))
                    (1+\phi[w,s]\mu(z))^{\alpha-1}.
 \end{aligned}
 \tag{9}
$$
To verify them near $s_0$, use the gamma integral for
$t^{-\alpha}$ with integration variable $v$. In its first
part substitute
$$
 v=w-s+(\phi(w)-\phi(s))\mu(t^{-1/D}),\qquad s\to s_0
 \quad\text{in the variable }w.
$$
Write $v_0$ for the value at $w=s_0$. In the remaining part
use $v=v_0+u'$, $u'\ge0$. This gives
$$
 A_m(s)=\int_T^\infty e^{-s_0t-\phi(s_0)\delta(t)}n(t)
      \frac{1}{\Gamma(\alpha)}\int_0^\infty
             (v_0+u')^{\alpha-1}e^{-t u'}\,du'\,dt .
 \tag{10}
$$
Initially, for a sufficiently short initial arc, the substitution
uses paths leaving zero in the right half-plane and deformable
from the positive ray there. The Jacobian gives the first factor
of $K_{mj}$. The changed exponential combines with the original
one to give the integrand at $w$ exactly. Expansion in $t^{-1/D}$
gives (9).

Here are details of convergence and continuation. Slightly thicken
$0<u\le1$ to a small open sector about the positive segment in
the complex $u$-plane, extending a little beyond $1$. Use the paths
$q(\theta u)$, $0\le\theta\le1$. The nonzero divided differences of
$q$ on the initial real triangle are bounded above and away from
zero, including at coincidence. This persists on the thickening.
Their logarithms are fixed by continuation from the initial point
on the triangle. Thus $w-s$ in (9) has a consistent argument and
modulus comparable to $(1-\theta)|u|$. Also (8) holds with $|u|$
on the right after reducing $c$. Consequently
$\Re v_0\ge c|u|/2$ for large $T$, and (10) is holomorphic off
the initial point and bounded up to it.

Choose $R$ so large that on $|z|\le2/R$ the functions $\mu(z)$
times the indicated derivatives and divided differences of $\phi$
have modulus below $1/2$. Then
$|K_{mj}|\le C^{1+\alpha}(R/2)^j$ by Cauchy's inequality.
In the norm $\sup_j R^j|J_j|$ the integral kernel is bounded by
$C_R |w-s|^{1/D-1}$, using the gamma denominator and bounded path
length. The source (10) has bounded norm for large $T$.
For $0<\alpha<1$ use $|v_0+u'|^{\alpha-1}\le(u')^{\alpha-1}$.
For $\alpha\ge1$ bound the inner integral after division by gamma
by
$$
           C^\alpha\left(t^{-\alpha}+
                          \frac{1}{t\Gamma(\alpha)}\right)
$$
using bounded $v_0$. The first term absorbs $R^m$ if
$T>C R^D$, and the second does so by gamma growth.
These bounds also justify the initial expansion and integrations.

Treat the $j=0$ term as known. Iterating (9) on the radial segments
of the thickened parameter domain costs at most
$C_1^l |u|^{l/D}/\Gamma(1+l/D)$ at step $l$ by the beta integral.
The series converges locally uniformly, gives holomorphic functions
by the parametrization $w=q(\theta u)$, and is unique among bounded
solutions by the same estimate. It coincides near the start with
the actual moments, which are bounded in the chosen norm since
$T>R^D$. This proves the claim.

## 3. Recovering the other trace

For $a(s,z)$ holomorphic in a neighborhood of a small closed
$s$-disk along the arc and of $|z|\le2/R$, use brackets to mean
integration against $e^{-st-\phi(s)\delta(t)}n(t)\,dt$ from $T$
to infinity with $z=t^{-1/D}$. Thus
$$
                    \langle a\rangle
                  =\sum_{j\ge0}[z^j]a(s,z) J_j(s)
$$
continues with a bound by a fixed constant times the supremum
of $a$. For $L(s,z)=1+\phi'(s)\mu(z)$, differentiation gives
$$
 \langle t^n a\rangle=
  \langle t^{n-1}\partial_s(a/L)\rangle
       -\partial_s\langle t^{n-1}a/L\rangle,\qquad n\ge1.
 \tag{11}
$$
This first holds in the region of convergence and then continues
the left side successively. On a smaller disk the bound becomes
$C(Cn)^n\sup|a|$ for $n\ge1$. Indeed at each step use the
intermediate disk halfway between the current pair of nested
radii for the two Cauchy bounds, with $n$ equal radial losses
in all. The reciprocal of $L$ is bounded by two.

Put $\nu(z)=\mu(z)/z$, continued at zero. Then
$$
 \delta(t)^l=t^{n_l} z^{D n_l-(D-1)l}\nu(z)^l,
 \qquad n_l=\lceil (D-1)l/D\rceil .
$$
The exponent of $z$ is between zero and $D-1$. Therefore
$$
 N(s,h_*)=\sum_{l\ge0}\frac{(\phi(s)-h_*)^l}{l!}
                             \langle\delta(t)^l\rangle
 \tag{12}
$$
continues locally uniformly for every bounded set of $h_*$.
In fact the numerator apart from the factor $(\phi-h_*)^l$
is bounded by $C^{1+l}(1+n_l)^{n_l}$, and
$n_l\le (1-1/D)l+1$. In the initial region (12) is ordinary
Taylor expansion, justified by $\delta(t)=o(t)$. Taking $h_*=r$
recovers $H$ by (5) and (6).

For a target strictly inside a sector between rays of
$S\cup\{-1,1\}$, the rotation has $\omega^2\ne1$ and the
straight radial path works. These continuations fit together
holomorphically in the sector. Indeed a compact radial path is
covered by finitely many overlapping continuation disks, which
also work for nearby radial paths from the same large-radius
determination. For a boundary point outside the exceptional set
use the bent path (7). Its interior lies in the sector of larger
argument, so the terminal germ extends that sector's determination.
Returning to the original coordinates, the target radius excludes
precisely the points of $S$ and the additional two points $\pm1$.
Inverting (4) in the reciprocal root gives the same form in reverse.
This proves the lemma.

We will also use the converse growth assertion when (3) continues
on the entire log cover without nonzero singularities.
Then the trace is subexponential. To see this on any lifted ray,
rotate and translate to start sufficiently far out on it. Up to
an entire term and a nonvanishing exponential factor the transform
in (3) gives $s\int_0^\infty e^{-st}f(t)\,dt$ in those coordinates.
The ordinary transform is holomorphic on $\Re s>0$. In any strip
$\epsilon\le\Re s\le M$ its derivative is $O(|\Im s|^{-2})$
at large imaginary parts by rotating the integration ray for
$-tf(t)$ through $\mp\pi/4$, first at sufficiently large real
part and then continuing in the strip. This rotation is justified
by the exponential bound with $M$ chosen sufficiently large.
Fourier inversion for the damped function $tf(t)$ and a contour
shift give $|tf(t)|\le C_\epsilon e^{\epsilon t}$ on the ray.
Uniformity between rays follows by the sector maximum principle
as in [Section 2 of the rational gap proof](rational-maps-of-the-gap.md#2-passing-a-simple-pole-in-both-coordinates).
This argument applies on every bounded interval of lifted angles.

## 4. From continuations to directions

On any internal edge rescale the physical variables by
$x=\alpha X$, $y=-pY/\alpha$, $p=k^2/4$, where
$\alpha^2=-p c_l/b_j$. This gives $U_{xy}=U$ and (4) by
local inversion at the poles. For a transform rate $\zeta$ at
$B_j$ use the common coordinate $\xi=b_j\zeta$, and at $C_l$
use $\xi=c_l\zeta$. A rate in the rescaled variables is converted
to $\xi$ by the **same** multiplier
$\alpha b_j=-p c_l/\alpha$ at both ends. Thus the two extra
points in the lemma have
$$
                       \xi^2=-p b_j c_l.
 \tag{13}
$$

For Theorem 2 use the union of these pairs over all internal edges
as the finite set in the common coordinate. At every block vertex
require exponential type in its physical variable and the continuation
property for this set. This is a linear subspace of the trace classes
of [Section 1 of the preceding proof](one-exceptional-reflected-pair.md#1-what-is-preserved-when-a-path-crosses-the-cut-twice)
with $\beta=D-1/4$ throughout. Indeed representatives differ by
a subexponential term. The property is independent of normalization
by the fixed-coordinate formula after (4) above and is invariant
under shifting lifts. For any pair in the zero-diagonal relation
on an internal edge, the lemma says membership at one end implies
membership at the other, in either direction. On the two tails use
the images of the endpoint subspaces by the bijections for edges
of weight $<2D$.

The annulus induction in [Section 2 of the preceding proof](one-exceptional-reflected-pair.md#2-the-physical-trace-at-the-cut)
now applies. It only uses linearity, inclusion of the zero class,
invariance under lifts and compact fixed changes, and the equivalence
of membership at the ends of every edge. Consequently the horizontal
class at $B_0$ contains the physical plane representative
$e^{\eta X}$, $\eta=ik(d_1-i d_2)/2$, and satisfies the property.
Its transform from $X_*$ is
$$
                  \frac{\eta e^{-(\zeta-\eta)X_*}}{\zeta-\eta}.
$$
The pole must be among (13), since even a one-sided extension to
a holomorphic germ there is impossible. This gives (2).

For Theorem 1 suppose $c_{-1}\ne c_0$. Denote the two relations
incident at $B_0$ by $\mathcal L_i$ for $i=-1,0$. Put
$$
 M_i=\{f:(f,0)\in\mathcal L_i\},\qquad M=M_{-1}+M_0 .
$$
Use $M$ at $B_0$. At $C_i$ use all $g$ with $(f,g)\in\mathcal L_i$
for some $f\in M$, then propagate along the remaining tails by the
bijections. This gives exactly the needed equivalence. If $(f,g)$
and $(f',g)$ are in $\mathcal L_i$ with $f'\in M$, then
$f-f'\in M_i\subset M$. The other implication follows by definition.
Thus the same induction gives, on the horizontal lifted chart,
$$
               e^{\eta X}= f_{-1}(X)+f_0(X)+e_0(X)
 \tag{14}
$$
with $[f_i]\in M_i$ and $e_0$ of the zero class.

By the lemma the transform of each $f_i$ has the property for
its own pair (13), since the opposite trace is subexponential.
Those pairs are disjoint. If equality holds, Theorem 2 places the
plane pole in exactly one pair. We show that the transform
belonging to the **other** pair extends to the entire log cover.

Here is the gluing detail. Subdivide by all the rays of the two
pairs. On any sector the two transforms sum to the transform of
the plane minus that of $e_0$ by continuation. The latter
difference is meromorphic on the log cover with just the plane
pole on each turn. At every point of any dividing ray at least
one transform extends from the larger-argument side, by
disjointness. Hence both have meromorphic extensions there by
subtraction, with a possible pole only at the plane rate and
only for the transform whose pair contains it. The extensions
fit along the ray since they agree on the larger-argument side.
They also agree with the other sector. This holds first near
infinity by the original rotation in (3), and then down the ray
by overlapping disks and the identity theorem, including across
any isolated pole using meromorphic germs. This proves the claim
even if the two pairs lie on the same line.

By the converse growth assertion, the other trace is subexponential.
Thus on the edge whose pair contains the plane pole, (14) gives
a solution with one trace equal to a nonzero plane term plus a
subexponential error and the opposite trace subexponential.
Compact changes preserve these estimates and transport the plane
by the exact plane solution. This is impossible by
[the equal-order argument in Section 3](one-exceptional-reflected-pair.md#3-the-two-orders-are-equal),
which uses just subexponential errors in this case. Consequently
$c_{-1}=c_0$, and (2) gives (1). Two distinct nonopposite real
unit directions cannot have the same complex square. This proves
Theorem 1.

## 5. Example and limitations

For $a=1/2$, $P=10$ and integer $D\ge2$ take
$$
 F(t)=\frac{10t}{10-t}+
     10^{-2D-3}\left(\frac{1}{(t-10)^D}
        +\frac{1}{(t-1/10)^D}+\frac{1}{(t-1/40)^D}\right).
$$
The first divided difference on $0.49\le|t|,|u|\le1.01$ has
modulus at least $100/(11.01)^2$ and the other terms cost at most
$3D\,10^{-2D-3}/0.39^{D+1}<0.001$. This bound decreases for
$D\ge2$. The homotopy adding the terms preserves nesting.
The two reflected coefficients satisfy $c_{-1}=4^D c_0$, so
every incident direction distinguishes the two walls, even with
the common components.

**What worked.** The Jacobian in (9) absorbs the curved part of
the exponential into a convergent sequence of integral equations.
After (11), the factorial in (12) dominates the cost of the
derivatives. Keeping both reflection relations then separates
the two contributions in (14). The
[checks](check_two_reflected_pairs.py) cover the change of
variables, the differentiation identity, the projected paths
and the example. In the four tests at 42 decimal digits the
largest absolute error in the fractional integral was below
$10^{-35}$. Those tests check identities only.

**Where this stops.** For the centered triple the remaining
possibility in (1) concerns a single direction and its opposite.
For longer blocks the necessary products in (2) may include more
than one direction up to sign. Neither condition constructs an
agreement. The argument requires the continued gap map and gives
no conclusion for arbitrary pairs of sound-soft obstacles.
