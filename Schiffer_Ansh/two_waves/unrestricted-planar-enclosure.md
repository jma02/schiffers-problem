# Uniform planar bounds without a shape assumption

Let $D\subset B_R(o)$ be a nonempty bounded planar sound-soft
obstacle with $C^2$ boundary and connected exterior. Allow any
finite number of components. Put $S=\max(1,kR)$. We use no
curvature, separation, nontrapping or star-shapedness assumption.

**Theorem 1.** If an arbitrary admissible competitor $D'$ gives
the same full complex patterns at $k$ for two directions satisfying
$|d_1-d_2|\ge\delta>0$, then for every $\epsilon>0$,

$$
       k\sup_{x\in D'} |x-o|\ \le\ C_{\epsilon,\delta} S^{4+\epsilon}.
 \tag{1}
$$

The constant is uniform over the true obstacles, the competitors
and the indicated pairs, including antipodes. For just **one**
prescribed direction the right side $C S^8$ suffices.
These bounds are qualitative and concern the size of possible
competitors. They do not imply uniqueness within the enclosure.

The following estimate, used to prove (1), concerns the forward
problem alone. Translate and scale to $o=0$, $k=1$, removing the
constant incident phase. Denote the total field by
$U=e^{id\cdot x}+w$ with $w$ outgoing. Write in polar coordinates

$$
 w(r,\theta)=\sum_{m\in\mathbb Z} a_m H_{|m|}^{(1)}(r)e^{im\theta},
 \qquad r>S .
 \tag{2}
$$

**Theorem 2.** There are absolute constants $C,B$ such that

$$
 \begin{aligned}
  1+\max_{|x|=3S}|w(x)|&\le \exp(C S^4\log(2S)),\\
  \left(\sum_m |a_m|^2\right)^{1/2}&\le C S^2,\qquad
            \sum_m |a_m|\le C S^4,\\
  |w(r,\theta)|&\le C S^4/\sqrt r\qquad(r\ge B S^4).
 \end{aligned}
 \tag{3}
$$

In particular the far-field pattern in the scaled variables has
$L^2$ norm at most $C S^2$ and supremum norm at most $C S^4$
by the outgoing expansion. All estimates hold as the number of
components varies, even when the geometry depends on the frequency.
They concern fields outside the enclosing disk and do not bound
the field in narrow gaps or chambers inside it.

## 1. A bound on decrease across an annulus

The main step uses the real and imaginary parts of a single total
field. We prove that for $S\ge1$,

$$
       \max_{|x|=3S}|U(x)|
              \le e^{C S^4}\max_{6S\le |x|\le8S}|U(x)|.
 \tag{4}
$$

In fact only the Helmholtz equation in the exterior and the zero
boundary data are needed for (4). We give details to account for
arbitrary geometry inside the disk and possible reconnections of
the regions of constant sign.

**The weighted maximum.** Fix a sufficiently large absolute
constant $K$ and put $P=K S^4$. Maximize
$(|x|-2S)^P |U(x)|$ on $2S\le |x|\le8S$.
The result is trivial for the identically zero field. If a
maximizer has radius at least $6S$, comparison with the circle
of radius $3S$ proves (4) with $6^P$ as the factor.

Suppose therefore that a maximizer $x_*$ has radius
$r_*=2S+\rho$ with $0<\rho<4S$. Use axes along the outward
unit radius $e=x_*/r_*$ and its perpendicular $e^\perp$. Set

$$
       \mu=P/\rho,\qquad H=\sqrt P/10,\qquad
       v(X,Y)=\Re\frac{U(x_*+(Xe+Ye^\perp)/\mu)}{U(x_*)}.
$$

The disk $X^2+Y^2\le H^2$ lies in the original annulus in
physical coordinates since $H/\mu=\rho/(10\sqrt P)$.
There $\Delta v=-\mu^{-2}v$ and

$$
            |v(X,Y)|\le (1+X/P)^{-P},\qquad
            e^X|v(X,Y)|\le 2 .
 \tag{5}
$$

Indeed the physical radius is at least $r_*+X/\mu$. The last
bound follows by expanding the logarithm for $|X|\le H$.
At zero we have $v=1$, $v_X=-1$, $v_Y=0$ by contact in (5).

**The local oscillations.** For $Z=X+iY$ set

$$
       G(Z)=e^Z(v_X-i v_Y),\qquad
       \partial_{\bar Z}G=-\tfrac12\mu^{-2}e^Z v .
$$

On $|Z|\le H/2$, $|G|\le C$ by the interior gradient estimate
on unit disks using (5). For instance the Poisson formula bounds
the harmonic part from the circle and the differentiated Green
kernel at the center is integrable for the source $-\mu^{-2}v$.
In particular $G(0)=-1$. On $|Z|\le H/4$,

$$
           |G(Z)+1|\le C(|Z|/H+\mu^{-2}H).
 \tag{6}
$$

To see this, write the Cauchy–Pompeiu formula on $|Z|<H/2$.
The area term has supremum at most $C\mu^{-2}H$ by integration
of the inverse distance. The holomorphic boundary term varies by
at most $C|Z|/H$ by the boundary bound.

Let $m=\lceil 1000 S^2\rceil$ and $Y_j=j\pi$, $1\le j\le2m$.
Choose $K$ large enough that on all the segments
$-3\le X\le10$, $Y=Y_j$, the right side of (6) is below $1/100$.
This is uniform since $H=\sqrt K S^2/10$,
$\mu\ge K S^3/4$, and the segments lie in $|Z|\le H/4$ for
large $K$. Taking the real part of $e^{-Z}G$ gives

$$
     |v_X(X,Y_j)+(-1)^j e^{-X}|\le e^{-X}/100.
$$

Integrate from $X$ to 10 and use $|v(10,Y_j)|\le 2e^{-10}$.
For $-3\le X\le0$ this yields

$$
              |v(X,Y_j)-(-1)^j e^{-X}|< e^{-X}/50 .
 \tag{7}
$$

Thus $(-1)^j v$ decreases strictly on that segment, starts above
10 at $-3$, and is below 2 at 0.

**Counting separate regions.** In physical coordinates put
$u=\Re(U/U(x_*))$. For $r_*\le |x|\le8S$ we have $|u|\le1$
by maximality. The points corresponding to $(-3,Y_j)$ are inside
$B_{r_*}$ by (7), whereas $(0,Y_j)$ corresponds to a point outside
that disk. Stop each segment at its unique crossing of the circle
of radius $r_*$. The segments are disjoint and their crossing points
occur in the indicated cyclic order since they are parallel and
lie on the positive radial side.

Let $A_j$ be the component of $\{(-1)^j u>2\}$ in the physical
fluid containing the starting point of segment $j$. Each is confined
to $B_{r_*}$ and its closure misses the obstacle by the zero trace.
By monotonicity along the segment, the segment from that starting
point to the circle meets no other component of $\{|u|>2\}$.
In fact it stays first in $A_j$ and then in $\{|u|\le2\}$.

The partition of the $2m$ points by equality of the $A_j$ is
noncrossing. If two different classes interlaced, use paths in
their respective open connected components and the attached
segments to join each pair. These would be disjoint paths in a
disk joining alternating boundary points, impossible by planar
separation. Each class has only one parity. There are at least
$m+1$ classes. For a quick proof, connect consecutive members
in the linear order of each class by straight chords of the
circle. The resulting forest has $2m-\#\mathrm{classes}$ chords
with disjoint interiors and no boundary edges. Every face has at
least one circle edge since the chords form a forest. Traversing
the face, only circle edges change parity, so it has at least
two such edges. Thus at most $m$ faces are possible, proving
the bound since each chord adds one face.

Every distinct component in the count has area at least
$3\pi/8$. Indeed let $M$ be the maximum of the corresponding
signed field there, so $M>10$. Extend its excess over 2 on that
component by zero elsewhere, giving $h$. We have $\Delta h\ge-M$
in the distribution sense. One verification is to use smooth
convex approximations to the positive part of the excess that
vanish for arguments at most a small positive number, with slopes
between zero and one. Use them only on this component and zero
outside. Their supports stay away from its boundary, and the chain
rule and the equation give the inequality before passing to the
limit. At a maximum point $p$, the subharmonic mean inequality
for $h+M|x-p|^2/4$ on the unit disk gives

$$
        M-2\le M|A_j|/\pi+M/8.
$$

Even $M\ge4$ gives the asserted area. Disjointness inside
$B_{6S}$ would imply $(m+1)3\pi/8\le36\pi S^2$, contradicting
the choice of $m$. This proves (4).

## 2. From the annular bound to the outgoing coefficients

Write $h_n(r)=|H_n^{(1)}(r)|$ for nonnegative integer $n$.
We give the estimates needed below to keep uniformity in the
orders and radii explicit.
[Nicholson's integral](https://dlmf.nist.gov/10.9.E30) gives

$$
   h_n(r)^2=\frac{8}{\pi^2}
      \int_0^\infty \cosh(2nt)K_0(2r\sinh t)\,dt .
$$

By the [positive integral for $K_0$](https://dlmf.nist.gov/10.32.E9),
$h_n$ increases with $n$ and decreases with $r$. Also

$$
 h_n(r)\le C r^{-1/2}\quad (r\ge 2n,\ r>0),\qquad
 h_0(r)\ge c r^{-1/2}\quad (r\ge1).
 \tag{8}
$$

For the upper bound use $\sinh t\ge t$, $\cosh(2nt)\le e^{rt}$
and substitute the integral for $K_0$. Integration in $t$ leaves
$r^{-1}\int_0^\infty(2\cosh u-1)^{-1}du$ times a constant.
For the lower bound use $0<t<1/r$ in Nicholson's integral.

The [three-term recurrence](https://dlmf.nist.gov/10.6.E1) and
monotonicity in the order imply, for $n\ge1$,

$$
    \max(1,2n/r-1)\le \frac{h_{n+1}(r)}{h_n(r)}
                               \le 2n/r+1.
 \tag{9}
$$

Here and below $c,C$ denote positive absolute constants, allowed
to change. Three consequences for $S\ge1$ are

$$
 \begin{aligned}
   h_n(r)&\le \exp(C N\log(2N))
                            &&(0\le n\le N,\ N\ge1,\ r\ge3S),\\
   h_n(3S)&\ge (n/(C S))^n &&(n\ge C S),\\
   h_n(r)/h_n(3S)&\le C\exp(-c n)
                            &&(r\ge6S,\ n\ge C S).
 \end{aligned}
 \tag{10}
$$

For the first start at $h_1$ using (8) and multiply upper bounds
in (9). For the second use $\max(1,2n/r-1)\ge n/r$, start with
$h_1\ge h_0$ and use $(n-1)!\ge(n/C)^n$, absorbing the fixed
prefactors. For the third take $r=6S$ by monotonicity. The ratio
is at most one at order $\lceil12S\rceil$, and each subsequent
step multiplies it by at most $(n/(3S)+1)/(2n/(3S)-1)\le5/7$.

Let
$$
 M=1+\max_{|x|=3S}|w(x)|,\qquad
 A=\left(\sum_m |a_m|^2\right)^{1/2}.
$$

Fourier extraction gives $|a_m|\le M/h_{|m|}(3S)$. Thus (10)
ensures absolute summability for each fixed experiment. We have

$$
                       A^2\le \sum_m |a_m|.
 \tag{11}
$$

To verify it, the incident plane has coefficients
$b_m J_{|m|}(r)$ with $|b_m|=1$ by the plane wave expansion.
The imaginary part of $\int_{|x|=r}\bar U\partial_r U$ is zero
by Green's identity and the Dirichlet condition. In each Fourier
mode the outgoing and incoming coefficients of $U$ are
$a_m+b_m/2$ and $b_m/2$ because $J=(H^{(1)}+H^{(2)})/2$.
Their flux difference, including the angular integral, is
$4(|a_m|^2+\Re(a_m\bar b_m))$ by the [Hankel Wronskian](https://dlmf.nist.gov/10.5.E5).
Sum these differences to get (11). This calculation uses the
convergent trace and derivative expansions on a fixed large circle
and never separates the two infinite sums of squared incident
coefficients.

For an integer $N\ge CS$, the first and third estimates in
(10) give

$$
     \sup_{r\ge6S,\theta}|w(r,\theta)|
        \le \exp(C N\log(2N))A+C e^{-cN}M .
$$

Use this in (4) and take $N=\lceil B_0 S^4\rceil$ with a
sufficiently large absolute $B_0$. The coefficient of $M$ on
the right after multiplication by the factor in (4) is at most
$1/2$. Accounting for the unit incident field gives

$$
                  M\le \exp(C_1 S^4\log(2S))(1+A).
 \tag{12}
$$

We can therefore fix an absolute $B_1$ so large that, for
$T=\lceil B_1 S^4\rceil$ and $n=|m|>T$,

$$
                  |a_m|\le (1+A)(C_2 S/n)^{n/2}
                                 \le (1+A)e^{-n}.
 \tag{13}
$$

Indeed choose $C_2$ at least the constant in the second bound of
(10). Then $(n/2)\log(n/(C_2 S))\ge C_1 S^4\log(2S)$ and
$n/(C_2 S)\ge e^2$ for $B_1$ large. Increasing $B_1$ as needed,
(11) and Cauchy–Schwarz now give
$A^2\le \sqrt{2T+1}\,A+1+A$, so $A\le C S^2$.
Splitting the absolute sum in the same way gives
$\sum_m|a_m|\le C S^4$. This and (12) prove the first three
bounds in (3).

To prove the last bound let $r\ge 2T$. For $n\le r/2$ use
(8) and the absolute sum just proved. For $n>r/2$,
(8) at order one and (9) give
$h_n(r)\le C r^{-1/2}(1+2n/r)^n$.
Thus by (10),

$$
             |a_m|h_n(r)\le C r^{-1/2}M(C_3 S/r)^n.
$$

The sum of this tail is at most $C r^{-1/2}$ after one final
increase of $B_1$. Indeed $(r/2)\log(r/(C_3 S))$ dominates
$\log M$ from (12) uniformly for $r\ge2B_1 S^4$.
This proves Theorem 2.

## 3. Confinement

At a farthest point of any competitor beyond the true enclosing
disk the true total field vanishes. The outward radial ray and
a small exterior boundary patch meet the unbounded common exterior,
so this follows by Rellich's lemma and the competitor's boundary
condition. There $|w|=1$. The last bound of (3) therefore proves
the one-wave enclosure with radius $C S^8$.

For the two-wave bound take an enlarged enclosing radius
$S_1=B S^4$ with $B\ge1$ as in (3). For each incidence we have
$\|w\|_{L^2(2S_1<|x|<3S_1)}\le C S^4\sqrt{S_1}\le C S_1^{3/2}$.
Apply the data version of
[the distant supporting point theorem](distant-supporting-points.md)
at this radius, with exponent $\epsilon/4$ there. It gives
$C_{\epsilon,\delta} S_1^{1+\epsilon/4}$, which is (1) after
absorbing constants and undoing the scaling. $\square$

**Corollary (a bound on the number of prescribed directions).**
Assume only the true obstacle fits in the stated disk. At most
$C S^{16}$ distinct directions can agree with any one different
competitor. If the directions include two separated by at least
$\delta>0$, this improves to $C_{\epsilon,\delta} S^{8+\epsilon}$
for each $\epsilon>0$. Thus a set of more directions than the
corresponding bound, fixed in advance, identifies the true obstacle
against **every** competitor, without an a priori bound on the
competitor. The constants do not depend on the two shapes.

Indeed, still at unit frequency, suppose there are $m$ matching
directions. Enclose both obstacles in a disk of radius $L\ge1$
from the one-wave estimate, or from (1) with exponent
$\epsilon/2$ when a separated pair occurs. Let $G$ be the unbounded
common exterior. For one of the two exteriors $E$, there is a
nonempty connected component $\Omega$ of $E\setminus\overline G$
by an open difference of the solids. It lies in the disk.
As in [the finite-direction argument](../two_wave.tex), the $m$
complex total fields on $E$ restrict to independent members of
$H^1_0(\Omega)$ solving the Dirichlet eigenvalue equation at one.
For completeness, on the boundary within $E$ they vanish by
continuity from $G$ and the other obstacle's condition. Elsewhere
they have the native zero boundary values. Truncating the positive
and negative real and imaginary parts above positive thresholds
gives the zero Sobolev trace even on an irregular $\Omega$.
A linear relation would continue throughout $E$, making a finite
sum of distinct plane waves tend to zero at infinity. Average its
squared modulus on a ray separating all their frequencies to see
that every coefficient vanishes.

Extending by zero to a square of side $2L$, this subspace has
Rayleigh quotient one. By the min–max principle $m$ is bounded
by the number of pairs of positive integers $p,q$ with
$\pi^2(p^2+q^2)\le4L^2$, at most $C L^2$. Inserting the two
choices of $L$ proves the bounds.

**What worked and what remains.** The weighted maximum converts a
hypothetical large decrease into alternating regions that all
approach the same circle along disjoint segments. Counting sign
changes on a circle without proving this accessibility would be
insufficient. Conservation of flux controls the outgoing
coefficients after (4) has limited their high-order tail. Formula
(1) uses both directions only in the last step, to rule out escape
along a single forward ray. The estimate permits smaller protrusions
and arbitrarily nested obstacles. The proof of (4) uses planar
separation and does not immediately give a higher-dimensional
version.

The [arithmetic checks](check_unrestricted_enclosure.py) independently
minimize the number of classes by a recurrence for 2 through 200
alternating points. They also test the incoming and outgoing signs
and flux factor on individual disk modes, including a pure outgoing
mode to check the sign without cancellation. The proofs above are
independent of the computations.
