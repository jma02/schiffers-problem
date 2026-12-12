# Confinement by two prescribed waves for planar star-shaped obstacles

Let $D$ be a planar sound-soft obstacle, star-shaped about an interior
point $o$, with $\overline D\subset\overline B_R(o)$. Set
$S=\max(1,kR)$. Use bounded $C^2$ obstacles with connected exteriors.
The competitor $D'$ can be disconnected. There is no convexity,
star-shapedness or curvature condition on $D'$ beyond these assumptions.

**Theorem 1.** Given $\epsilon>0$ and $\delta>0$ there is a constant
$C_{\epsilon,\delta}$ such that for any $k>0$ and any two prescribed
directions with $|d_1-d_2|\ge\delta$, equality of the two full
complex far fields implies

$$
           k\,\sup_{x\in D'}|x-o|
                       \le C_{\epsilon,\delta} S^{1+\epsilon}.
 \tag{1}
$$

This is uniform in the true shape as well as the competitor. It
includes opposite incidences. In particular at $kR\ge1$ the ratio
of the necessary enclosure radius to $R$ grows more slowly than
any fixed positive power of $kR$, for a fixed pair of distinct
directions. The constant is qualitative.

**Theorem 2.** For **one** prescribed direction $d$, consider any
sequence of matches as above, allowing $k,D,D',d$ to vary. If
$L=k\sup_{x\in D'}|x-o|$ satisfies $L/S^{1+\epsilon}\to\infty$
for some fixed $\epsilon>0$, then

$$
        \sup_{x\in D'}\operatorname{dist}
              \left(\frac{k(x-o)}{L},[0,d]\right)\longrightarrow0.
 \tag{2}
$$

Here $[0,d]$ is the segment joining 0 to the unit vector $d$.
Thus any very long protrusion must be forward. This is a statement
about the competitor, with no claim that such sequences exist.

**Version using data.** In both theorems one may drop star-shapedness
and allow arbitrary admissible $D\subset B_R(o)$ if, after translating
and rescaling to $o=0,k=1$ and normalizing each incident phase to one
at the origin, the outgoing correction $w$ of $D$ satisfies

$$
      \|w\|_{L^2(2S<|x|<3S)}\le C_0 S^b
 \tag{3}
$$

for each wave in question, with fixed $C_0,b\ge1$. In (1) the constant
then also depends on $C_0,b$. This quantity can be recovered from the
pattern by the outgoing expansion outside the enclosing disk.
The proof also gives a bound directly in terms of this norm at the end.

## 1. A polynomial limit far from the true obstacle

Work throughout in the rescaled coordinates. Under star-shapedness,
(3) with $b=1$ follows from
[the exterior multiplier estimate (6)](crossings-from-exterior-fields.md)
for the total field, since the plane wave has norm $O(S)$ there.
That proof needs only the sign of $x\cdot\nu$ on the wall.
Alternatively assume (3).

Consider points $x_j=r_j\theta_j$, $|\theta_j|=1$, with
$r_j\to\infty$ and $r_j\ge S_j^{1+\epsilon}$.
Pass to limits $\theta_j\to\theta$ and $d_j\to d$ for the incident
directions. Suppose $d\ne\theta$. For the total fields $U_j$,
after division by positive constants $M_j\ge1$ and passage to a
subsequence,

$$
 \frac{e^{-i d_j\cdot x_j-i\theta_j\cdot h}}{M_j}\,
 U_j(x_j+h)\longrightarrow A e^{i(d-\theta)\cdot h}+P(h)
 \tag{4}
$$

in $C^1$ on compact sets, where $A\ge0$, $P$ is a complex polynomial,
they are not both zero, and

$$
                      \Delta P+2i\theta\cdot\nabla P=0.
 \tag{5}
$$

To see this take a smooth radial cutoff changing from 0 to 1
between $9S_j/4$ and $11S_j/4$ by scaling a fixed function.
Applying $\Delta+1$ to the cutoff times $w_j$ gives a source in
this transition region with $L^1$ norm at most $C S_j^b$.
Indeed the gradient of $w_j$ there has $L^2$ norm at most
$C\|w_j\|_{L^2(2S_j<|x|<3S_j)}$ by testing the equation against
a larger cutoff squared times $\bar w_j$. The cutoff gradient
costs $O(1/S_j)$ and the square root of the area costs $O(S_j)$.
Represent $w_j$ outside by convolution of this source with the
outgoing fundamental solution with the appropriate sign.

For complex $h$ with
$|h|\le\ell_j=\min(r_j/S_j,\sqrt{r_j})$, the square root
$Z=\sqrt{(x_j+h-y)\cdot(x_j+h-y)}$ with positive real part
satisfies, uniformly on this source,

$$
       Z=|x_j-y|+\theta_j\cdot h+
             O((S_j|h|+|h|^2)/r_j).
$$

This follows by Taylor expansion since $S_j+\ell_j=o(r_j)$.
In particular $|Z|\asymp r_j$ and $\arg Z=o(1)$. The
[large-argument Hankel expansion, formula 10.17.5](https://dlmf.nist.gov/10.17.E5)
gives $|e^{-iZ}H_0^{(1)}(Z)|\le C r_j^{-1/2}$.
So the outgoing part of the numerator of (4) is holomorphic in
that ball and bounded by $C S_j^b r_j^{-1/2}$.

Since $\ell_j\ge r_j^{\min(\epsilon/(1+\epsilon),1/2)}$,
Cauchy's estimate allows that part to be replaced on each fixed
ball, in $C^1$ up to $o(1)$, by its Taylor polynomial of a fixed
sufficiently large degree. Take $M_j$ to be the maximum of 1 and
the moduli of its coefficients. Extract a limit of the normalized
coefficients and of $1/M_j$. One limiting coefficient or $A$
has modulus one. The equation for the outgoing part gives (5)
by passage to the limit. The entire limit in (4) is nonzero
since $d\ne\theta$.

## 2. Which limiting fields can have a zero arc?

Use the real coordinates $(y,z)$ transverse and parallel to $\theta$,
respectively. Consider a limit in (4) vanishing at zero. We need only
that its real zero set contain a connected compact set through zero
of positive diameter.

**Case $A>0$.** Then $P$ must be constant and the zeros near zero
lie on $(d-\theta)\cdot h=0$. To prove this, assume $P$ is
nonconstant and use linear coordinates $s=(d-\theta)\cdot h$
and $t$ transverse to that linear functional, so $t$ varies along
a level of $s$. Write $P^\#$ for coefficient conjugation in real
coordinates. At a zero,

$$
          P P^\#-A^2=0,\qquad P=-A e^{is}.
 \tag{6}
$$

The polynomial in the first equation is nonzero. If $s$ ranges over
an interval, then $e^{is}$ satisfies a nonzero polynomial equation
over $\mathbb C[s]$. Indeed if the first polynomial depends only on
$s$, it already excludes such an interval. Otherwise take its
resultant in $t$ with $P+A T$ for an independent variable $T$.
This is nonzero over $\mathbb C(s)$ by the product over the
finitely many roots of the first polynomial, each factor having
nonzero $T$ coefficient. Specialization away from the finitely
many exceptional $s$ values gives the claim. But an identity
$\sum p_l(s)e^{ils}=0$ continues to complex $s$, and taking
$s$ down the negative imaginary axis contradicts dominance of
the largest index with nonzero polynomial. Thus $s$ is constant
on the connected set. It follows that $P$ is constant along that
whole line by polynomial identity.

If $m=\deg P\ge1$, the top homogeneous part is a nonzero multiple
of $y^m$, by taking degree $m-1$ in (5). A line of constancy must
therefore be parallel to $\theta$. This is impossible since
$(d-\theta)\cdot\theta\ne0$. This proves the claim. With $P$ constant
the gradient of the limit at zero is $iA(d-\theta)$.

**Case $A=0$.** Here $P$ is nonzero and nonconstant. We show that
its only possible real zero curve through zero is the line $y=0$.
The transverse derivative there is nonzero except at finitely many
points. Moreover a sufficiently small disk about zero has no real
zeros off the line.

Normalize the top homogeneous term to $y^m$. Give $y,z$ weights
1 and 2. All terms have weight at most $m$, and the terms of weight
$m$ are exactly

$$
        H_m(y,z)=\sum_{l=0}^{\lfloor m/2\rfloor}
        \frac{m!}{l!(m-2l)!}(iz/2)^l y^{m-2l}.
 \tag{7}
$$

Indeed if $P_r$ denotes the ordinary homogeneous part of degree $r$,
then $\partial_z P_{r-1}=(i/2)\Delta P_r$. Integrating in $z$
after two $y$ derivatives preserves weight, and after two $z$
derivatives lowers it by two. The constants of integration at
each lower degree have weight below $m$. This gives (7) by induction.

Let $z\to+\infty$ through real values and put $y=\sqrt z\,s$.
The monic polynomial $z^{-m/2}P(\sqrt z\,s,z)$ tends coefficientwise
to $H_m(s,1)$ with error $O(z^{-1/2})$. Its limit has simple roots,
all on $e^{-i\pi/4}\mathbb R$. Indeed substituting $s=e^{-i\pi/4}t$
and removing the leading phase gives the monic Hermite polynomial

$$
        (-1)^m e^{t^2/2}\frac{d^m}{dt^m} e^{-t^2/2}.
$$

This identity follows by expanding $e^{tu-u^2/2}$ in $u$. Integration
by parts against the Gaussian proves orthogonality to lower powers.
If it had fewer than $m$ real sign changes, multiplying by the
product of the corresponding linear factors would contradict
orthogonality. Its roots are therefore simple and real. The
conjugate polynomial has limiting roots on the other diagonal.
Only the root 0 for odd $m$ can be shared. Its perturbed scaled
root is $O(z^{-1/2})$ by simplicity.

Consequently the monic greatest common divisor of $P$ and $P^\#$
in $\mathbb C[z][y]$ has degree at most one in $y$. Indeed
both are monic and for all sufficiently large real $z$ at most
one root, counted with multiplicity, can be shared. If nonconstant
the divisor is $y-b(z)$ with $b$ polynomial. Its root is bounded
as $z\to+\infty$ by the scaled estimate just proved, so $b$ is
constant. The remaining coprime factors have only finitely many
common zeros by their nonzero resultant and monicity. Since real
zeros belong to the common zero set, a continuum through zero
forces the line $y=0$ with multiplicity one in the divisor.
Thus $\partial_y P(0,z)$ cannot vanish identically, completing
the proof of this case.

## 3. The two sides of a distant supporting point

Consider a sequence of matches for one incidence, with unit vectors
$n_j$ and supporting points $x_j$ of $\overline{D'_j}$ maximizing
$n_j\cdot x$. Suppose

$$
  r_j=|x_j|\to\infty,\quad r_j\ge S_j^{1+\epsilon},\qquad
  n_j\to n,\quad x_j/r_j\to\theta,\quad n\cdot\theta>0,
  \quad d_j\to d .
$$

We claim

$$
              d=\theta\qquad\text{or}\qquad
              d-\theta\ \text{is parallel to }n .
 \tag{8}
$$

Assume $d\ne\theta$ and apply (4). The outer half-plane at $x_j$
is free of both obstacles for large $j$. Thus the true total
field is zero at that point and along the connected portion of
the competing wall through it in the open unit ball centered there.
Indeed the true obstacle misses this ball. On the competing wall
within it, contact with the unbounded common exterior on the fluid
side is locally constant by the one-sided boundary charts. The
contact holds at the supporting point. Rellich's lemma and continuity
give the asserted zero trace.

Both directions along that wall from $x_j$ reach the unit circle
centered there. Otherwise the whole Jordan component stays in the
closed ball, and the true total field vanishes on its boundary.
The enclosed Jordan domain is in the ball, where the true field is
regular. Its first Dirichlet eigenvalue exceeds one by comparison
with the unit disk. Vanishing throughout the domain contradicts
unique continuation. In particular for each fixed smaller radius
the two arcs can be followed to their first exits, with no common
point except the starting point.

Translate by $-x_j$. Hausdorff compactness applied to either closed
arc stopped at radius $1/2$ yields a compact connected limit through
zero reaching that radius. It is in the zero set of (4) by uniform
convergence. If $A>0$, the first case in Section 2 applies. The
tangential derivative of the left side of (4) at zero is zero in
direction $n_j^\perp$. Passing to the limit gives
$(d-\theta)\cdot n^\perp=0$ as required.

If $A=0$, choose a small fixed disk where the zeros of $P$ are
on $y=0$. On its boundary only the negative $z$ endpoint of this
line satisfies the limiting support inequality $n\cdot h\le0$.
Hence **both** first exits from this disk converge to that endpoint.
Choose a fixed negative $z_*$ strictly between it and zero with
$\partial_y P(0,z_*)\ne0$. The two disjoint arcs must each cross
$z=z_*$ within the disk, giving two distinct zeros of the left side
of (4) there. Both must converge to $(0,z_*)$. Yet some real
projection of (4) is strictly monotone in $y$ on a neighborhood
of this point for all large $j$, by $C^1$ convergence. This is
impossible and proves (8).

## 4. One direction and then two

To prove (2), pass to any subsequence on which $d_j\to d$ and
$L_j^{-1}\overline{D'_j}$ converges in Hausdorff distance to a
compact set $C$ in the closed unit disk. It meets the unit circle.
For any unit $n$ with $\max_C n\cdot x>0$ choose maximizing points
before passage to the limit and pass further to get a limiting
maximizer $x\ne0$. Their unscaled radii are bounded below by a fixed
positive multiple of $L_j$, so (8) applies with $\theta=x/|x|$.
In its second alternative, if $d\ne\theta$ then the unit lengths
give $n\cdot d=-n\cdot\theta<0$.

For $n\perp d$ neither alternative is possible. Therefore
$\max_C n\cdot x\le0$ for both such normals, so $C$ lies on
$\mathbb R d$. If $C$ contains a negative multiple of $d$, take
$n\cdot d<0$ with $n$ not parallel to $d$. The maximizing direction
must be $-d$, violating (8). Thus $C\subset[0,d]$, proving (2) by
compactness.

If (1) fails, take a sequence with $L_j/S_j^{1+\epsilon}\to\infty$
and pass to limits of both incident directions. They remain distinct
because of $\delta$. The same compact set $C$ must lie on both
forward segments by (2). These meet only at zero even for opposite
directions, whereas $C$ meets the unit circle. This proves (1).

Finally write $E$ for the larger of the two norms in (3) without
assuming a bound. For every $\epsilon,\eta,\delta>0$ we have

$$
             L\le C_{\epsilon,\eta,\delta}
                     \max\{S^{1+\epsilon},E^\eta\}.
 \tag{9}
$$

Indeed choose $b\ge1$ with $(1+\epsilon)/b\le\eta$ and replace
the size parameter in the polynomial bound by
$S_*=\max(S,E^{1/b})$. Keep the cutoff at the original $S$.
Its source now has norm at most $C S_*^b$ and support in $B_{3S_*}$,
which suffices for the proof starting in Section 1. This yields
$L\le C S_*^{1+\epsilon}$ and hence (9). $\square$

**What worked and what remains.** The radial derivatives alone would
allow a large outgoing field to hide the incident term. The polynomial
classification and the two disjoint arcs at a supporting point handle
precisely that possibility. For one direction (8) still allows a
forward end, and (2) alone does not exclude it. The two-direction proof still allows distinct
competitors within the enclosure. It supplies
no explicit constant, no bound uniform as the directions merge, and
no radius-only estimate here for an arbitrary trapping true obstacle.

The [exact polynomial check](check_distant_support.py) constructs
solutions of (5) in degrees 1 through 18 with zero lower integration
constants. It verifies the rotation to Hermite polynomials and the
common factors in those examples. The argument for arbitrary degree
and arbitrary integration constants is in Section 2.
