# Distance to the forward ray for one wave and explicit angle dependence for two

Let $D,D'$ be bounded planar sound-soft obstacles with $C^2$ boundary
and connected exteriors. Both may have several components. Assume
$D$ is enclosed by a disk of radius $R$ centered at $o$. Write

$$
 S=\max(1,kR),\qquad
 Q=\begin{cases}
      S&\text{if }D\text{ is star-shaped about the interior point }o,\\
      S^4&\text{in general}.
    \end{cases}
$$

**Theorem.** For every $\epsilon>0$ there is a constant $C_\epsilon$
independent of both obstacles, the incidence and $k$ with the
following property. If the complete complex far fields agree for
a single incident direction $d$, then

$$
          \sup_{x\in D'}\operatorname{dist}
                  (k(x-o),\{s d:s\ge0\})\le C_\epsilon Q^{1+\epsilon}.
 \tag{1}
$$

In particular two prescribed directions $d_1\ne d_2$ give

$$
 k\sup_{x\in D'}|x-o|
       \le C_\epsilon\min\left\{Q^2,\frac{Q^{1+\epsilon}}{|d_1-d_2|}\right\}
 \tag{2}
$$

for every competitor matching both. The constant in this formula
stays fixed as the directions merge. The displayed dependence on
$|d_1-d_2|$ controls the transition to the one-wave bound. For
opposite directions the two forward rays have only their endpoint
in common.

The earlier [supporting point argument](distant-supporting-points.md)
confined a long protrusion within a distance from the ray that is negligible
compared with the length of the protrusion. Formula (1) instead bounds the distance
in terms of the true obstacle alone. The proof below also improves
the count of matching directions without a separation assumption.

## 1. Three facts about the measured field

Translate to $o=0$ and scale to $k=1$ as in the earlier proof.
We list precisely what is needed. The incident field is
$e^{id\cdot x}$ up to a constant phase, which we remove. Write
$U=e^{id\cdot x}+w$.

* All competitors of this wave are contained in $|x|\le C Q^2$.
* For $|x|\ge C Q$ the outgoing field is given by convolution of
  $H_0^{(1)}(|x|)$ with a source supported in $|p|\le C Q$ of
  $L^1$ norm at most $C Q^{3/2}$, including the normalization
  constant in the source.
* If $x_j=r_j\theta_j$ is a point of a competitor supporting it in
  a unit direction $n_j$, meaning it maximizes $n_j\cdot x$ on
  the closure, and $r_j/Q_j^{1+\epsilon}\to\infty$, then for
  limits $n_j\to n,\theta_j\to\theta,d_j\to d$ with
  $n\cdot\theta>0$ we have
  $$
            d=\theta \quad\text{or}\quad d-\theta
                                     \text{ is parallel to }n.
   \tag{3}
  $$

For the general case the first two facts follow from
[the uniform planar estimates (3)](unrestricted-planar-enclosure.md).
Specifically $|w|\le C Q/\sqrt r$ beyond $B Q$, and a farthest
point of the competitor there must satisfy $|w|=1$. On
$2B Q<r<3B Q$ the $L^2$ bound is $C Q^{3/2}$. The cutoff
construction in [Section 1 of the supporting point proof](distant-supporting-points.md)
then supplies the source. In the star-shaped case use the same
construction at $S$, where the $L^2$ and source bounds are $C S$.
It gives $|w|\le C S/\sqrt r$ for $r\ge 6S$ by the real
large-argument Hankel bound, yielding the first fact as well.
Assertion (3) is precisely the conclusion of Section 3 of that
proof, at the respective enclosing scales $B Q$ and $S$.

The issue left by (3) is a supporting point going almost directly
forward, with $n_j\cdot\theta_j\to0$. We will use only the germ of
the wall at this point. The next lemma records the local argument.

## 2. Tangents of shrinking zero arcs

For a holomorphic function of two complex variables let
$F^\#(z)=\overline{F(\bar z)}$.

**Lemma.** Suppose holomorphic functions $F_j$ on a common complex
neighborhood of $0\in\mathbb C^2$ converge locally uniformly to
$F\not\equiv0$. On the real plane each $F_j$ vanishes along a
regular $C^1$ arc through zero. The arcs can be arbitrarily short.
Then $F,F^\#$ have a common complex curve germ through zero.

If the only common curve germ is a real line complexified and its
common multiplicity is one, the tangents of the real arcs must
converge to that line. Here multiplicity one means the line divides
both germs but its square does not divide both.

**Proof.** Pass to a subsequence of tangents with a limit.
Choose real linear coordinates $(s,t)$ so that the limiting tangent
is a graph over $s$, neither limiting function vanishes identically
on $s=0$, and the proposed common line when present is also a graph.
Only finitely many directions need be avoided by the leading Taylor
polynomials. Take a small circle $|t|=r$ on that slice on which
both limiting functions have no zeros and with only the central
zero inside. For $|s|$ sufficiently small the circle stays free
of zeros for both functions and all sufficiently large indices.

Encode the zeros inside by monic polynomials in $t$ with holomorphic
coefficients in $s$. Indeed contour integration of
$t^l(\partial_t F_j)/F_j$ gives the root power sums after division
by $2\pi i$, and Newton's identities give the coefficients. The
degrees are constant and the coefficients converge locally uniformly
to the corresponding limiting ones. Do the same for $F_j^\#$.
The resultant of the two polynomials vanishes identically in $s$,
since along the real arc they share a root on a real interval.
It remains zero in the limit. Thus the limiting functions have a
common curve through zero, by the local polynomial factorization,
or equivalently by Weierstrass preparation.

In the simple-line case, at some arbitrarily small fixed $s_0$
the two limiting polynomials have exactly one common root counted
with the minimum multiplicity. Indeed after removal of the common
line the remaining factors have nonidentically zero resultant.
At $s_0$ the corresponding degree of the greatest common divisor
for large $j$ is therefore at most one by the rank of the Sylvester
matrix. It follows that over the field of meromorphic functions of
$s$ the monic common divisor for each large $j$ has degree exactly
one. Write it as $t-b_j(s)$. The functions $b_j$ are bounded by
$r$ away from isolated exceptions, since there they are roots
inside the circle. They extend holomorphically across the exceptions.
The real zero arc is a graph near zero and must agree with this
function there, first away from the discrete exceptional set and
then by continuity. In particular $b_j(0)=0$.

Every subsequential holomorphic limit of these bounded functions
gives a common root of the limiting polynomials and is the line
graph. Thus $b'_j(0)$ tends to the slope of that line by normal
compactness and Cauchy's formula. This proves the lemma. $\square$

## 3. Two different length scales at a sideways extremum

First prove
$$
             \sup_{x\in D'}|x\cdot d^\perp|
                           \le C_\epsilon Q^{1+\epsilon}.
 \tag{4}
$$

Otherwise take a sequence violating this bound by a factor tending
to infinity. Choose a transverse sign $n_j=\pm d_j^\perp$ and a
supporting point $x_j=r_j\theta_j$ with
$W_j=n_j\cdot x_j$ satisfying $W_j/Q_j^{1+\epsilon}\to\infty$.
Pass to limits of the unit vectors. In the notation

$$
   \theta_j=c_j d_j+\beta_j n_j,\qquad
   \beta_j=W_j/r_j>0,\qquad c_j^2+\beta_j^2=1,
$$

we have $\beta_j\to0$. Otherwise (3) applies with $n\cdot\theta>0$
and $n\cdot d=0$, impossible for either alternative in (3).
Hence $c_j$ tends to $1$ or $-1$.

The latter limit is impossible. If $c_j\to-1$, maximize in the
tilted direction $(n_j-d_j)/\sqrt2$. The new supporting radius is
at least a fixed positive multiple of $r_j$ by comparison with
$x_j$. The absolute transverse coordinate is bounded by
$W_j=o(r_j)$ everywhere on the competitor. Thus the new limiting
radial direction is $-d$ and (3) fails for that tilted normal.
This proves $c_j\to1$.

Near $x_j$ the true obstacle is absent. The supporting half-plane
is free of both obstacles since $W_j\gg Q_j$. Thus the true
total field vanishes along a real wall arc through $x_j$ by
Rellich's lemma and the boundary conditions. Drop subscripts
temporarily and use the transverse unit vector $e=-\beta d+c n$
perpendicular to $\theta$. Set

$$
        h=\frac{Y}{\beta}e+\frac{Z}{\beta^2}\theta,\qquad
        V_j(Y,Z)=e^{-i d\cdot x_j-i Z/\beta^2} U(x_j+h).
 \tag{5}
$$

The incident part is exactly $\exp(-iY-iZ/(1+c))$. The tangent
line of the real zero arc in these coordinates is $cY+Z=0$ since
$n\cdot h=(cY+Z)/\beta$. Its limiting line is $Y+Z=0$.

We claim that after dividing by positive constants $M_j\ge1$
and taking a subsequence the functions in (5) converge locally
uniformly on complex compact sets to

$$
 F(Y,Z)=A e^{-iY-iZ/2}+P(Y,Z),\qquad
               P_{YY}+2iP_Z=0,
 \tag{6}
$$

where $A\ge0$, $P$ is polynomial and they are not both zero.

Indeed $r\le C Q^2$ by Section 1. Hence $Q\to\infty$ along the
sequence and

$$
              \ell=\min\{W/Q,\beta\sqrt r\}\ge c_0 W/Q
                               \gg Q^\epsilon .
$$

For $|Y|,|Z|\le\ell$ and $|p|\le C Q$ define the complex distance

$$
      T=\left((r+Z/\beta^2-p\cdot\theta)^2+
                         (Y/\beta-p\cdot e)^2\right)^{1/2}.
$$

The square root is chosen with positive real part. Since
$\ell/(r\beta^2)\le1/(\beta\sqrt r)\to0$ and
$\ell/\beta\le\sqrt r$, the first coordinate inside the square
is $r+o(r)$ and the second is $o(r)$. Uniformly on the polydisk,

$$
 \left|T-|x_j-p|-Z/\beta^2\right|
 \le C\left(\frac{|Y|Q}{\beta r}+\frac{|Y|^2}{\beta^2 r}
                      +\frac{|Z| Q^2}{\beta^2 r^2}\right)\le C'.
 \tag{7}
$$

To check the first inequality move first in $Z$ at $Y=0$.
The derivative of the distance with respect to the longitudinal
displacement differs from one by $O(Q^2/r^2)$ there. Next move
in $Y$ at the terminal $Z$ and use the transverse derivative
bound $C(Q+|Y|/\beta)/r$. The last inequality follows from
$\ell\le W/Q$, $\ell\le\beta\sqrt r$ and $W=r\beta$.

By (7) and the [Hankel estimate](https://dlmf.nist.gov/10.17.E5)
the outgoing part in (5) is holomorphic on this polydisk and
bounded by $C Q^{3/2}r^{-1/2}$. Cauchy's estimates allow its
replacement up to $o(1)$ on fixed complex compact sets by its
Taylor polynomial of any fixed degree larger than $2/\epsilon$.
Take $M_j$ to be the maximum of one and the moduli of the retained
coefficients, and extract limits of the normalized coefficients
and of $1/M_j$. A limiting coefficient or $A$ is nonzero. Each
outgoing part after removal of the phase satisfies the **exact**
equation

$$
         \partial_{YY} V+2i\partial_Z V+\beta^2\partial_{ZZ}V=0 .
$$

This follows by substitution in the original Helmholtz equation.
Taking the limit proves (6). We have not assumed a paraxial
approximation to the measured field.

## 4. The limiting tangent is impossible

By the lemma, $F$ and $F^\#$ share a complex zero curve through
the origin. We classify this curve explicitly.

For $A>0$ and nonconstant $P$, a common curve would satisfy
$P P^\#=A^2$ and $P=-A e^{-is}$ with $s=Y+Z/2$.
The first polynomial equation is nontrivial. If $s$ varies on
the curve, eliminate the other coordinate using the resultant
of $P P^\#-A^2$ and $P+A T$ in that coordinate. As in
[the polynomial argument in Section 2](distant-supporting-points.md),
the result is a nonzero polynomial in $s,T$ by the product over
the roots of the first polynomial. If the first equation depends
only on $s$, it directly forces $s$ constant. Otherwise substitution
gives an impossible identity between $s$ and $e^{-is}$ on an open
set and hence everywhere, by growth along the imaginary axis.
Thus $s$ is constant on the curve and $P$ is constant along
its line. But (6) forces the highest ordinary homogeneous term
of $P$ to be a nonzero multiple of a power of $Y$ by comparing
terms one degree below the top. This excludes constancy on
that line. It follows that $P$ is constant and $P=-A$ by the
value at zero. The common line $Y+Z/2=0$ is simple.

For $A=0$, (6) determines $P$ from $P(Y,0)$ by the terminating
series $\exp((iZ/2)\partial_{YY})P(Y,0)$. The polynomial is
nonzero and vanishes at the origin. After normalizing the leading
coefficient of $P(Y,0)$ to one and writing its degree as $m$,
the part of weight $m$ with weights $1,2$ on $Y,Z$ is exactly

$$
 \sum_{l=0}^{\lfloor m/2\rfloor}
     \frac{m!}{l!(m-2l)!}(iZ/2)^l Y^{m-2l}.
$$

The [rotated Hermite polynomial argument](distant-supporting-points.md)
therefore applies directly. Briefly, as real $Z\to+\infty$,
the roots in $Y/\sqrt Z$ tend to the simple roots of the monic
Hermite polynomial rotated onto $e^{-i\pi/4}\mathbb R$. For
$P^\#$ they tend to the other diagonal. At most one root can be
shared, and its unscaled $Y$ stays bounded because the simple root
at zero in the odd case moves by $O(Z^{-1/2})$ after scaling.
Since both polynomials are monic in $Y$, their common divisor
must be constant or a single $Y-b(Z)$ with $b$ polynomial, hence
constant by boundedness. The common curve through zero forces
$b=0$. Once again the common multiplicity is one.

In both cases the lemma would give convergence of the tangents
to a line different from $Y+Z=0$. This contradiction proves (4).

## 5. Backward distance, two directions and a count

If the negative longitudinal coordinate $-d\cdot x$ could exceed
$Q^{1+\epsilon}$ by factors tending to infinity, (4) shows that
the transverse coordinate is negligible compared with the largest
such backward distance. Maximizing in direction
$(d^\perp-d)/\sqrt2$ then gives supporting radii at least a fixed
positive multiple of that distance, with radial directions tending
to $-d$ after passage to limits of the incident directions.
This again contradicts (3). Combining the backward and transverse
bounds proves (1).

For a unit vector $u$ the distance from $u$ to the ray of a unit
vector $d$ is at least $|u-d|/2$. This follows by considering the
angle between them on either side of $\pi/2$. Hence for a point
$x\ne0$ lying within distance $a$ of both rays,

$$
               |d_1-d_2|\le 4a/|x|.
$$

Use (1) and the first fact of Section 1 to get (2).

**Corollary.** For any fixed $\eta>0$ the number of directions
giving identical full patterns for one distinct pair $D,D'$ is at
most $C_\eta Q^{3+\eta}$, without any separation requirement.
If two of those directions have distance at least $\delta>0$,
the bound improves to

$$
       C_\eta \min\{Q^{3+\eta},\, Q^{2+\eta}/\delta\}.
$$

Indeed at unit frequency (1) encloses both obstacles and every
bounded discrepancy in a rectangle of width $C_\eta Q^{1+\eta/2}$
and length $C Q^2$ oriented along the first direction. A convex
rectangle containing both closures contains the discrepancies
since its exterior is connected and unbounded. With a separated
pair the length may be shortened by (2) to at most
$C_\eta Q^{1+\eta/2}/\delta$. As in
[the uniform count using an enclosing square](unrestricted-planar-enclosure.md),
the number of directions is bounded by the number of Dirichlet
eigenvalues at most one on this rectangle, counted with multiplicity.
Indeed the independent complex fields from distinct directions
are zero on the boundary of the same nonempty region of disagreement
and extend by zero into the rectangle with Rayleigh quotient one.
For side lengths $a,b$ each contributing pair of positive integers
satisfies $m\le a/\pi$ and $n\le b/\pi$, giving the stated bounds.
In particular the unrestricted planar count improves from a constant
times $S^{16}$ to $C_\epsilon S^{12+\epsilon}$, even if all angles
are clustered.

**Outcome.** The tangents are preserved because the limiting common
line has multiplicity one. Mere convergence of zero sets would
not suffice if an entire component shrank after (5). This gives
a uniform transverse estimate and an explicit loss as the angle
decreases. A long forward region is still possible under these
estimates for very close directions. The estimates also leave
open the question of distinct obstacles inside the enclosure.
