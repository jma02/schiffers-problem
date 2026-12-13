# A circle of singularities outside the gap

Let $K,W$ be planar Jordan domains, $\overline K\subset W$, and
let $A$ denote any common obstacles separated from $\overline W$
in its exterior, possibly none. Assume $A\cup K$ and $A\cup W$
have $C^2$ walls and connected exteriors. A conformal map $F$ of
$a<|t|<1$ onto $W\setminus\overline K$ takes the inner rim to
$\partial K$. Assume it is regular and one-to-one on a neighborhood
of the closed annulus.

**Theorem.** Suppose $F$ extends holomorphically to
$$
                \rho<|t|<R,\qquad
       0<\rho<a<1<R<\infty,\qquad \rho R<1.                 \tag{1}
$$
If the two obstacles give the same full complex sound-soft far
field for **one** plane wave at any $k>0$, then $F$ continues
holomorphically across an open arc of $|t|=R$. In particular a
natural boundary there, meaning no continuation through any point
of the circle, excludes a match even for one prescribed direction.
There is no growth bound on $F$, no requirement of injectivity
outside the original neighborhood, and no condition on the number
or placement of common components beyond the hypotheses above.

The strict inequality in (1) says that the reflected parameter
$1/\bar t$ is still inside the continuation region when $|t|=R$.
It can be well inside the inner circle $|t|=a$. For instance,
take $a=1/2$, $R=4$ and
$$
 F(t)=t+\epsilon\left(e^{1/t}
           +\sum_{l=1}^{\infty}2^{-l}(t/4)^{2^l}\right).
$$
For example $0<|\epsilon|\le 1/100$ works even on
$0.49\le |t|\le1.01$. There the divided difference of $e^{1/t}$
is bounded by $e^{1/0.49}/0.49^2<33$ by first taking the
reciprocals. For the series it is at most
$\frac14\sum_{l\ge1}(1.01/4)^{2^l-1}<1$, by factoring the
difference of powers. These bounds hold on the diagonal too. The series is bounded up to $|t|=4$ but its
derivative is unbounded along every radius to $4$ times a root
of unity of order a power of two. Indeed, after multiplication
by $t$ the terms on each such radius eventually have the same
positive sign and tend separately to one. These points are dense,
so (1) with any $\rho<1/4$ gives examples. Omitting the factors
$2^{-l}$ also gives unbounded examples. The divided difference
of that new series is at most
$\frac14\sum_{m\ge1}m(1.01/4)^{m-1}<1$ on the same closed gap.

## 1. Continuing just the reflected coordinate

Assume a match. The total field of $A\cup K$ vanishes on both
walls, by exterior agreement and the boundary conditions.
Complexify both that field and its physical complex conjugate in
independent variables $X=x_1+i x_2$, $Y=x_1-i x_2$. Use $U$
for either continuation, so $U_{XY}=-k^2 U/4$. Write
$$
         L=-\log a,\qquad B=\log R,\qquad
         H(x)=F(e^x),\qquad H^\#(y)=\overline{H(\bar y)} .
$$
The pulled-back field $V(x,y)=U(H(x),H^\#(y))$ satisfies
$$
 V_{xy}=-(k^2/4)H'(x)(H^\#)'(y)V,\qquad
 V(x,-x)=0,\qquad V(-2L-y,y)=0.                           \tag{2}
$$
The identities start on the real outer and inner rims respectively.
Base the characteristic traces at $x=y=0$, corresponding to
$F(1)\in\partial W$ in the physical fluid of $A\cup K$.

We claim that $g(y)=V(0,y)$ continues to a vertical strip containing
$-B\le\Re y\le0$, and there
$$
                  |g(y)|+|g'(y)|\le C e^{C|\Im y|}.         \tag{3}
$$
Here and below constants need not be uniform over obstacle shapes.
The same estimate holds with a slightly larger closed strip.

We give the propagation in detail. On a slightly enlarged
$-L\le\Re x,\Re y\le0$ both separate traces are available by the
initial continuation in
[Section 3 of the rational-gap proof](rational-maps-of-the-gap.md#3-continuing-the-two-traces-through-successive-annuli).
That part uses only the analytic gap and the real exterior.
In logarithmic parameters the strips are simply connected.
The initial bounds in (3) follow even with linear growth in
the number of turns, since one turn in a single coordinate
adds a fixed entire function of that coordinate, bounded on
the compact range of a fundamental rectangle. The same is true
after continuing across the short rim collars.

Use the integral formulas (4)–(6) of the
[trace estimates](rational-maps-of-the-gap.md#1-estimates-for-passing-from-one-trace-to-another).
A zero identity in (2) determines one trace from the other on
the reflected strip wherever both coefficient maps are holomorphic.
Changing the fixed coordinate to the wall base and back uses
only fixed compact paths in the original strip. In particular:

* For $0<\Re x<B$, the horizontal trace can be extended from
  the vertical one at $y=-x$.
* For $\Re y<-L$, the vertical trace can be extended from the
  horizontal one at $x=-2L-y$.

Starting with the two initial strips, the first operation reaches
$\Re x<L$ if available, then the second reaches $\Re y>-3L$
if available, and the next first operation reaches $\Re x<3L$.
Stop each extension at the desired bound if it comes earlier.
More precisely choose $\delta>0$ sufficiently small that
$-B-\delta>\log\rho$ and $\delta<L$. To reach $\Re y=-B-\delta$
in the second operation, horizontal coordinates only up to
$B+\delta-2L<B$ are requested. To reach those positive horizontal
coordinates the first operation only uses vertical coordinates
already obtained. Thus finitely many steps suffice, also when the
initial strip already contains the target. At every step a path
in the strip consisting of a bounded horizontal segment and a
vertical segment has both image lengths $O(1+|\Im y|)$ or
$O(1+|\Im x|)$, since all coefficient derivatives are bounded
on the closed substrips used. Formula (4) there bounds the
variation of the new trace by the old variation times an
exponential of that same order. Formula (6) controls fixed
coordinate changes. Shrinking the margins slightly permits
Cauchy's estimate for derivatives. This proves (3).

## 2. The part of the parameter annulus mapped to the outer fluid

Set $E=E_{A\cup K}$ and $E'=E_{A\cup W}$. Let $\Omega$ be the
component next to the unit circle of
$$
             \{1<|t|<R:\ F(t)\in E'\}.
$$
It includes a whole short outer collar of the circle by the
orientation of the gap map and separation from $A$. Take a
holomorphic universal covering $t:\mathbb D\to\Omega$, which
exists by [uniformization for plane domains](https://pi.math.cornell.edu/~hubbard/FisherHubbardWittner.pdf).
Choose a starting lift in this collar. On the disk write
$$
          z=\log t,\qquad X=F(t),\qquad T=1+|z|.
$$
The logarithm starts from the outer wall, so $0<\Re z<B$.
For each material component of $A\cup K$ choose a point $a_j$
and a small disk of radius $r_j>0$ in its interior centered
there. Choose holomorphic determinations
$$
             u_j=\log((X-a_j)/r_j),\qquad
             P=1+\sum_j\log|1+u_j| .
$$
Here $\Re u_j>0$. Initial lifts and paths are fixed once and
for all.

The solution written in the variables $X,y$ exists on the product
of the cover of $E$ with the strip in (3). Use the physical
horizontal trace $U(X,H^\#(0))$, the continued vertical trace
$g(y)$ and formula (6) of the trace estimates with coefficient
maps $X$ and $H^\#(y)$. Denote this solution by $\mathcal U(X,y)$.
It is nonzero as a germ since its real physical field is
nontrivial. The outer zero identity in (2) gives
$$
                     \mathcal U(X,-z)=0                      \tag{4}
$$
throughout the disk, by continuation from the collar. This
applies separately to the total field and its physical conjugate.

Let $\eta=ik(d_1-i d_2)/2,\ \sigma=ik(d_1+i d_2)/2$ for the two
real components of the single incident direction. We claim that
(4) for the two continuations implies
$$
                |\Re(\eta X)|\le
                 C\big(T+P+\sqrt{(1+|X|)T}\big).              \tag{5}
$$
Indeed remove their respective incident exponentials
$\exp(\pm(\eta X+\sigma H^\#(y)))$. The two remaining vertical
traces still obey (3). For large $|X|$ first use a direct horizontal
path in $E$, going from $F(1)$ out along a fixed corridor and
then around and radially out in the far exterior with bounded
argument change. Its length is $O(1+|X|)$ and it stays a positive
distance from the walls. Along it the horizontal scattered traces
and their first derivatives are bounded by
$C\exp(C\sqrt{1+|X|})$. This is the compact layer estimate
used for (11) in [the rational-gap proof](rational-maps-of-the-gap.md).
It follows from the logarithmic and regular series for the
Hankel kernels with one fixed coordinate. The path from $0$ to
$-z$ in the strip has image length $O(T)$ under $H^\#$. Using
(6) there, the two remainders on the direct sheet are bounded by
$$
                  C\exp(C T+C\sqrt{(1+|X|)T}).
$$

It matters that the direct horizontal path need not give the
specified lift. A horizontal loop changes a scattered field by
a sum over the material components of the winding number times
an entire function of **both** physical coordinates. In the
single layer formula each logarithm changes by the same multiple
of $2\pi i$ throughout one connected boundary component, and its
coefficient is the regular Bessel series. This identity continues
in $y$ by (3) and uniqueness, even when $H^\#(y)$ no longer lies
in the conjugate physical exterior. The entire changes are bounded
by $C\exp(C\sqrt{1+|X|})$ since $H^\#(-z)$ stays bounded by (1).
The winding differences from the direct path are bounded by
$C(1+\sum_j |u_j|)$, whose logarithm is at most $C+P$.
Thus at the zeros in (4) both signs of the incident exponential
are bounded by the remainder estimate enlarged by this factor.
Taking logarithms proves (5) for large $|X|$. For bounded $|X|$
it holds directly.

## 3. A finite point on the outer circle

Use normalized circular $L^2$ means on the covering disk,
denoted by $\|\cdot\|_s$ on $|\zeta|=s<1$. The functions $T,P$
have uniformly bounded such means. Indeed $\Re z$ is bounded,
and each $\log(1+u_j)$ has bounded imaginary part. For a
holomorphic function the nonconstant real and imaginary parts
after subtraction of its central value have equal circular
mean squares, as follows by averaging the square of the function.
This also gives
$$
 \|X\|_s\le C(1+\|\Re(\eta X)\|_s)
     \le C'\big(1+\sqrt{1+\|X\|_s}\big),                     \tag{6}
$$
by (5) and Cauchy-Schwarz applied to the mean of $(1+|X|)T$.
Hence $\sup_s\|X\|_s<\infty$. Controlling just one real projection
of $X$ in (5) is enough.

Let $G$ be the exterior Green function of $E'$ with pole at
infinity. It is positive there, vanishes continuously on the
walls and is $\log|X|+O(1)$ at infinity. See the
[Green function argument](../scratchpad2/green-heights-and-arbitrary-planar-walls.md)
for these choices of logarithms and Green function. The positive
harmonic function $G(X)$ on the covering disk has bounded circular
$L^2$ means by (6). The same is true of the holomorphic functions
$X,z$. Such functions have finite radial limits almost everywhere,
and their radial means converge to the means of the limits.
Indeed the harmonic Fourier coefficients at radius $s$ have
the form $s^{|m|}c_m$ with square summable $c_m$ by Parseval.
The function is the Poisson extension of the resulting $L^2$
boundary function and has its radial limits at Lebesgue points.

The central value of $G(X)$ is strictly positive. Thus there
exists a radius on which $X,z$ have finite limits $X_*,z_*$
and $G(X)$ has positive limit. In particular $X_*\in E'$.
Put $t_*=e^{z_*}$. This point cannot be interior to $\Omega$.
Otherwise the end of the radius projects into an evenly covered
disk about $t_*$ and stays in a single sheet over that disk,
so it would have an interior limit in $\mathbb D$. If
$1<|t_*|<R$, continuity gives $F(t_*)=X_*\in E'$, putting $t_*$
in $\Omega$. If $|t_*|=1$, the image belongs to $\partial W$.
The only possibility is
$$
                            |t_*|=R.                           \tag{7}
$$

Since $X_*$ is in the physical exterior, the final part of the
horizontal lift lies on one sheet over a small disk about $X_*$.
By (3) the other coordinate $-z_*$ is interior to the strip.
Choose the logarithm near $t_*$ giving $z_*$. Equation (4)
now gives a nonzero holomorphic germ
$$
                 M(\xi,t)=\mathcal U(\xi,-\log t)
                              \quad\text{at }(X_*,t_*)
$$
such that $M(F(t),t)=0$ on open sets approaching $t_*$ along the
chosen path. Nonzero here means not identically zero as a function
of the pair. Divide out a power of $t-t_*$ if necessary so that
$M(\xi,t_*)$ is not identically zero. The divided equation still
holds on those open sets and vanishes at the limiting pair.

For clarity, take a small circle about $X_*$ isolating that root
on the terminal slice. The zeros inside it are roots of a monic
polynomial in $\xi$ with holomorphic coefficients in $t$ near
$t_*$. Their power sums are contour integrals of
$\xi^j M_\xi/M$ divided by $2\pi i$. Remove repeated factors over
the field of meromorphic germs in $t$ by dividing by the greatest
common divisor with the derivative. After shrinking the parameter
disk the resulting polynomial has simple roots throughout the
punctured disk, since its nonzero meromorphic discriminant has
no other zeros or poles there. On the lens inside $|t|<R$ the
polynomial relation for $F$ holds by the identity theorem, starting
on one of the open sets above. The disk can be taken small enough
to stay away from $|t|=\rho$. Every boundary point of the lens
on $|t|=R$ sufficiently close to $t_*$ but different from it
has local simple holomorphic root branches. On the interior side
$F$ equals one of them. This gives the claimed continuation across
an open arc. $\square$

**What worked and what remains.** The inner wall continues the
second coordinate past the inner rim even when the reflected
point is no longer in the physical fluid. The growth of this
continuation in the number of turns enters (5). The disk estimate
then finds a point where the physical field itself supplies an
analytic equation for the map. The proof requires the strict
margin $\rho R<1$. If the reflected coordinate simultaneously
reaches a singularity, the analytic equation at the limiting
pair need not be available. A map with isolated obstructions on
the outer circle may also have the open continuation arc guaranteed
by this theorem.
