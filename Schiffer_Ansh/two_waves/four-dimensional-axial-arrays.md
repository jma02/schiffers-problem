# Four-dimensional arrays of balls and circular tubes, against arbitrary rivals

Write a point of $\mathbb R^4$ as $(x,y)$ with $x\in\mathbb R$ and
$y\in\mathbb R^3$. Consider a nonempty finite union $D$ of separated
solid components, each of either form
$$
 (x-a)^2+|y|^2\le b^2,\qquad
 (x-a)^2+(|y|-h)^2\le b^2\quad(h>b>0).
$$
The first is a ball, the second a tube about the two-sphere
$x=a,\ |y|=h$. The parameters can vary independently among the
components. All boundaries are sound-soft.

**Theorem.** At every $k>0$, one incident plane wave in **any**
prescribed direction determines $D$ among all bounded sound-soft
solids with $C^2$ boundary and connected exterior. In particular two
opposite axial waves cannot give a counterexample with this reference
obstacle. The rival need not be rotationally invariant, nor have
circular meridians.

The case requiring work is incidence along the axis. The result for
[nonaxial incidence](../scratchpad/soft-rotational-obstacles-all-rivals.md)
already applies by rotating a transverse two-plane containing the
nonzero transverse projection. For a single ball one may also use
[the ball theorem](../scratchpad/soft-sphere-all-k.md).
Here the axial meridian equation becomes an exact planar Helmholtz
equation. Its incident term has a linear factor. We give the
modifications needed in the planar disk arguments, including the
exceptional zero line contributed by that factor.

## 1. The two-dimensional problem

Reverse the axis if necessary so that the incident wave is
$e^{ikx}$. Suppose the far fields of $D$ and a competitor $H$ agree.
The pattern is invariant under all rotations of $y$. Each rotation
of $H$ realizes the same pattern by covariance, so $H$ is invariant
as well. Indeed the orbit is continuous in Hausdorff distance,
the rotation group is connected, and the [one-pattern finite list
theorem](../../finite_list_short.tex#L166) makes the orbit finite.

Intersect with a plane through the axis, writing $t$ for the signed
transverse coordinate. These sections are planar solids with $C^2$
boundaries and connected exteriors. Off the axis the normal belongs
to the meridian plane by invariance, and at an axial boundary point
the normal is axial. Thus all intersections are transverse. To see
connectedness, project a fluid path to infinity to $(x,|y|)$ and
use either sign of the second coordinate. The two far half-planes
communicate outside a large disk. The section of $D$ is a union of
disjoint disks with the union symmetric under $t\mapsto-t$. A tube gives two disks.

For either total field $U$ define, for a fixed transverse unit $e$,
$$
                         V(x,t)=2i t U(x,t e).
$$
For $t>0$ the reduced equation for $U$ has the term $2U_t/t$,
so $(\partial_x^2+\partial_t^2+k^2)V=0$. The odd reflection is
smooth across the fluid axis and satisfies the equation there.
The field is zero on the planar walls. Its incident part is
$2it e^{ikx}$ and the correction is outgoing in the plane. In fact
on a large circle of radius $r$, multiplication by $t$ converts
$O(r^{-3/2})$ decay to $O(r^{-1/2})$, and the radial derivative
of the factor contributes only $O(r^{-3/2})$ in the radiation
condition. The differentiated outgoing expansion follows from
the exterior Green formula. The two planar fields agree near
infinity by Rellich's lemma in four dimensions.

Use the independent coordinates
$$
             z=x+it,\qquad w=x-it,\qquad A=ik/2,\qquad p=k^2/4 .
$$
Use $V$ and the negative of its physical conjugate, complexified
separately. Their incident terms and equation are
$$
            (z-w)e^{\alpha(z+w)},\qquad
            \alpha=A,-A,\qquad V_{zw}=-pV.                       \tag{1}
$$
The zero line $z=w$ is present even in the absence of a scatterer.

We prove that every continued real zero arc needed in the planar
comparison lies on an original circle or on $t=0$. We assume at
least two disks below. In the present application one disk alone
is the single four-dimensional ball.

## 2. Changes in the reflection calculation

We use [the doubled exterior construction, Sections 1–2](every-finite-disk-array.md),
[the single-direction ray bounds, Sections 2–3](one-wave-pairing-of-all-ends.md),
and the two proofs for [at least three disks](one-wave-three-or-more-disks.md)
and [two disks](one-wave-two-disks.md). We recall their notation
and specify the changes to their estimates. The two last proofs
will be called the branching and chain arguments, respectively.

The exterior and its conjugate are joined along the disk circles.
The compact double $Y$ has two marked infinities. Continue the
two independent variables on the disk covers of the twice punctured
double. Circle reflection is given by the fractional linear maps
$z\mapsto\bar c+b^2/(z-c)$ and their conjugates, with $c,b$ the
disk center and radius. In an end chart with unfolded coordinate
$T$, the actual variable is $T$ for an empty reflection list. For
a reduced nonempty list of length $l$ its successive values satisfy
$$
 X_j(T)=u_j+v_j/T+O(T^{-2}),\qquad
 v_1=b_1^2,\quad 0<|v_{j+1}|<|v_j|\quad (1\le j<l).
$$
Here the first map is the one applied directly to $T$ and $u_1$
is its target center. The derivatives on the reduced tail are
bounded by $C\rho^{j-1}|T|^{-2}$ with $\rho<1$ by separation.
All these facts concern just the disks. Denote the corresponding
quantities on the second side, in coordinate $S$, by primes.

Start with any real analytic zero arc off the axis and circles,
including an arc reached through a first circle on physical paths.
The continuation by the characteristic integral in equation (3)
of the doubled exterior construction applies verbatim to (1).
In particular the kernel is the series in the product of
coordinate differences with coefficients $(-p)^j/(j!)^2$.
At an original end, with the other argument fixed, the scattered
part has the same bound as in that proof by the planar outgoing
Green representation. Both projections of the normalized common
curve are nonconstant by the initial real arc. We may take its
parameter disk as in those arguments. Indeed on the universal
cover the projections are bounded holomorphic disk coordinates,
ruling out the plane and sphere by Liouville's theorem.

Put $Z_1=AT$, $Z_2=AS$ near the ends, smoothly cut off to zero
on the compact part, and $r=\max(1,|Z_1|,|Z_2|)$. Use $M$ for
the bound on two plus the lengths of the compact prefixes and
the seam counts of the two access paths before the terminal rays,
as in the single-direction ray bounds. The geometric estimates
for these paths are unchanged.

Here is the new comparison at a zero, when at least one **actual**
variable is bounded. For $0<\delta<1/10$, assume
$$
      r>C(M/\delta)^B,\qquad
                        \max_i|\Re Z_i|\ge\delta r.               \tag{2}
$$
Then both ends occur. The real parts have the same sign and
absolute values at least $\delta r/2$. With an absolute change
of the constants depending on the fixed array and $k$,
$$
       |\Re(Z_1-Z_2)|\le C+\left|\log(|T|/|S|)\right| .             \tag{3}
$$

To verify this and the expansions below, the incident solution
in (1) can be generated by differentiating
$$
          e^{a z+b w},\qquad a=\alpha+\tau,\quad b=-p/a
$$
at $\tau=0$, where $a'=1,\ b'=-1$. This differentiation concerns
the incident part of the trace transfer only. The scattered
trace and compact history errors are estimated separately, so
we do not assume any common zero for a varying incidence.

In more detail, the terminal operators $L_{xy}$ in Section 2 of
the doubled exterior construction are independent of $\tau$.
They are the identity plus a Volterra integral with kernel
$J_u(x(t)-x(s),y(t)-b_0)x'(s)$, with anchor $b_0$ and the
characteristic kernel $J$. The homogeneous transfers
$-L_{yx}^{-1}L_{xy}$ cancel on retracings exactly. On the first
large ray the constant convolution against $e^{aT}$ gives multiplier
$e^{b(y(T)-b_0)}$, since $-p/a=b$. The missing part is bounded by
$\exp(P+\gamma |T|)$, where $P$ is polynomial in $M/\delta$ and
$\gamma$ a sufficiently small fixed multiple of $\delta$.
On the growing ray with rate at least $2\gamma$ the relative
error after removal of the leading exponential is $O(1/(\gamma|T|))$.
This is the calculation following (6) in the
[single-direction ray bounds](one-wave-pairing-of-all-ends.md).
It holds uniformly on $|\tau|\le c\gamma$ after reducing $c$,
since the real growth rate there still exceeds $\gamma$.
One may take the rate in the weighted norms equal to the actual
real rate for each $\tau$. Their integral bounds only require a
lower bound by $\gamma$ and a fixed upper bound. The reduced
tail uses the summable factors $\rho^{j-1}$. Interchanging $a,b$
gives the other starting plane.

Cauchy's estimate on this $\tau$ disk costs at most a factor
$C/\gamma$ on the normalized errors. Differentiating the leading
exponential supplies $T-u_1$ if the unfolded first argument
is of type $z$, and its negative if of type $w$. Every transfer
also supplies a minus sign. Thus for the first actual coordinate
$z$ the leading term for a nonempty list is
$$
                      T e^{\alpha(T+u_1)}
$$
regardless of parity, and for the second actual coordinate $w$
it is $-S e^{\alpha(S+u'_1)}$. The relative errors on rays of
growth at least $\delta r/2$ are $O(\delta^{-C}/r)$, apart from
exponentially smaller histories. Indeed the last integral at a
bounded actual endpoint costs at most
$C r/(\gamma |T|^2)\exp(Cr/(\gamma |T|^2))$ on the last half,
as in the cited calculation, and $|T|\ge c\delta r$ there.
The absolute estimates on nongrowing rays acquire at most a
polynomial factor in the ray length and $\delta^{-1}$ by using
the same small $\tau$ disk and allowing an extra $\gamma$ in the
exponent. Polynomial factors on compact prefixes are absorbed in
$P$. For an empty list use the full incident term at the bounded
opposite argument, with leading modulus comparable to
$|T|e^{\Re(\alpha T)}$ on a growing ray.

Consequently the larger positive rate for the sign chosen in
(2) cannot be balanced by a rate below $\delta r/2$. Here the
polynomial threshold in (2) may be increased to absorb all the
stated errors. Comparing moduli of the two terms proves (3).
With neither list empty, on comparable growing ends we have
in particular
$$
       T e^{\alpha(T+u_1)}(1+O(\delta^{-C}/r))
       =S e^{\alpha(S+u'_1)}(1+O(\delta^{-C}/r)).                 \tag{4}
$$

For fixed histories, fixed growing sectors and $S=T+C_*+o(1)$
we will need one further coefficient. When both lists are
nonempty the two sides of (4), retaining the signs as displayed,
are
$$
 \begin{aligned}
  &T e^{\alpha(T+u_1)}
     \left(1+\frac{2\alpha v_1-u_1}{T}+O(T^{-2})\right),\\
  &S e^{\alpha(S+u'_1)}
     \left(1+\frac{2\alpha v'_1-u'_1}{S}+O(S^{-2})\right).          \tag{5}
 \end{aligned}
$$
Indeed the undifferentiated trace multiplier after the leading
exponential is $1+2b v_1/T+O(T^{-2})$ for a start of type $z$,
by [Section 6, equations (7)–(8)](every-finite-disk-array.md).
The error there is uniform for $|\tau|$ small since the growth
stays strictly positive and the kernel is fixed. Differentiating
this multiplier itself costs $O(1/T)$ before division by $T$.
The bounded opposite endpoint adds only a relative $O(T^{-2})$.
This proves (5), including starts of type $w$ by interchange.

## 3. Why the projected arc lies on a compact analytic curve

We give details of the reduction to the two disk arguments. The
logarithm in (3) cannot simply be dropped. We also have to keep
the factor $S/T$ in (4) until the difference of the two coordinates
has been estimated.

Let $\Phi$ be the difference of primitives of the normalized
differential with principal parts $d(AT)$ at the two infinities of
$Y$ and purely imaginary periods. With $V_0=Z_1-Z_2$ we have
$$
              |\Re(\Phi-V_0)|\le C,\qquad |\Phi-V_0|\le CM .      \tag{6}
$$
Use the deterministic successive Dirichlet means of
[Sections 2–3 of the branching argument](one-wave-three-or-more-disks.md)
or [Sections 1–3 of the chain argument](one-wave-two-disks.md)
according to the number of disks. These are evaluations of
harmonic extensions on domains of the parameter disk. The
geometric estimates on height, path length, short lists, return
cuts and harmonic indices in those sections use just the two
nonconstant projections, properness of the normalized curve
locally in the product of the covers, and the disk geometry.
These hypotheses hold here by the continuation above. In
particular the path estimate is
$\int M^b\le C_b(1+H)^{3b}$ for every fixed $b\ge1$ when the
upper log height is $H$.

Here is the full change to the phase estimates in those mean
arguments. On regular main cuts at $R=e^H$ one has $r\asymp R$,
$M\le R^\tau$ and $\max|\Re Z_i|\ge R^{1-\tau}$ up to fixed
factors. Take $\tau$ sufficiently small for (2). Except for the
initial step, whose costs are fixed, one actual variable stays
bounded by the return restriction. By (2) both real parts have
the same sign and magnitude at least $cR^{1-\tau}$.
If $1/2\le|T|/|S|\le2$, (3) gives a bounded real difference.
Otherwise $|V_0|\ge r/2$ and $|\Phi|\ge r/3$ by (6) for large
$r$. The extra logarithm in (3) is at most $C+\log r$.
Consequently, for every fixed small $\epsilon>0$,
$$
                     |\Re\Phi|\le C_\epsilon+\epsilon|\Phi|.      \tag{7}
$$
This also applies on the regular part $r\le2P_s$ of a smaller
cut of the chain argument, since there $r\asymp P_s$ and one
uses the same thresholds with $P_s$ in place of $R$.

On return cuts and on the part $r>2P_s$ of a smaller cut,
$|V_0|\ge r/2$ for large $r$. With $\delta_0$ a fixed small
constant, the proof of (9) of the branching argument or (12)
of the chain argument now gives
$$
          |\Re\Phi|\le C\delta_0|\Phi|
                        +C_{\delta_0}(1+M^B+M).                  \tag{8}
$$
If (2) applies with $\delta_0$, the two moduli are comparable
with ratio bounded by $C/\delta_0$. If it fails, use the size
threshold or $|\Re V_0|\le2\delta_0 r$ as in those arguments.
In the chain case on $r>2P_s$, $M\le P_s^\tau$, the same
reasoning gives $C\delta_0|\Phi|+C_{\delta_0}$ since the size
threshold holds and $r\le3|\Phi|$. All exceptional pieces have
the same estimates as before. Thus (7) in place of a uniform
bound on the regular cuts causes just an extra
$2\epsilon^2\int|\Phi|^2$ in the real-part second moment, since
the pieces together have mass at most one. It is absorbed using
$\int|\Phi|^2=2\int(\Re\Phi)^2-\Re(\Phi(0)^2)$ along with (8).

It follows that the means $\mu_s$ of those sections have
$\sup_s\int|\Phi|^2\,d\mu_s<\infty$. Their good parts as selected
in Section 4 of each argument have, writing $H=H_s$ and $R=e^H$,
$$
  |T|,|S|\asymp R,\qquad |T-S|\le C H^5,\qquad M\le H^5,\qquad
                |\Re Z_i|\ge cR/H^2 .
$$
Both lists are nonempty there. In the branching case the good mass is
at least $1/2-\varepsilon$ for any fixed small $\varepsilon$
with the angular cutoff chosen accordingly. In the chain case
it is $(1-o(1))\alpha_s$ with $H\alpha_s\to\infty$ and integrated
logarithmic height on the rest $o(H\alpha_s)$, by (13)–(15)
there. The latter statements use (7)–(8) only through the
restored second moment and comparability of log heights.
In particular the first-projection index and the smaller cuts
are unchanged.

Now $S/T=1+O(H^5/R)$ there. By (4), $e^{A(T-S)}$ is within
$O(H^C/R)$ of a fixed finite set of nonzero constants, determined
by the first centers and the choice of growing sign. This is
the input to the first polynomial construction in Section 4
of both arguments. For clarity, use
$\sum_{j=0}^m Q_j e^{j\Phi}$ with inverse character coefficients
of pole order at most $L$ at both punctures in each variable.
The local forms of $e^\Phi$ are $e^{A(T-S)}$ times holomorphic
units. Clear the poles and impose vanishing to order $6L$ in
$(1/T,1/S,e^{A(T-S)}-B_*)$ for every limiting constant $B_*$
at all four puncture pairs. There are finitely many conditions
independent of $m$, whereas the space has dimension at least
$(m+1)(2L+1-g)^2$ for large $L$ and genus $g$. The log bound
on the good part is $-4LH+O(\log H)$, and elsewhere at most
$L(\log^+|Z_1|+\log^+|Z_2|)+m|\Re\Phi|+O(1)$. The mean inequality
therefore forces identical vanishing for a nonzero coefficient
vector, just as in the cited first construction.

At each good point choose the period so that
$$
                 S=T+C_*+O(H^C/R),\qquad
                   e^{\alpha(C_*+u'_1-u_1)}=1 .                 \tag{9}
$$
In particular $|C_*|=O(H^5+1)$ with a possible increase in the
fixed power of $H$. Continue to infinity in a small fixed tube
about $S=T+C_*$, increasing $\Re(\alpha T)$ in a narrow sector
starting just behind the point. In (4) the additional factor
$S/T$ differs from one by $O(H^C/(R+v))$ at forward distance
$v$, while the growth is at least $c(R/H^2+v)$. Thus after
division by the first term Rouché's theorem against
$1-e^{\alpha(S-T-C_*)}$ gives a unique simple graph through the
given point. For the fixed histories it has
$S=T+C_*+O(1/T)$ at infinity. The other zero equation and the
polynomial identity persist.

In that polynomial put $a=1/T$, $1/S=a/(1+a t)$ and
$e^{A(T-S)}=e^{-At}$. The cleared analytic germ at $(0,C_*)$
is nonzero. Otherwise the corresponding polynomial with
meromorphic coefficients in the two reciprocal variables would
vanish on an open set at $e^{A(T-S)}$, impossible by fixing
ordinary $S$ and comparing exponential orders at $T=\infty$.
As in Section 5 of the branching argument, preparation and
normalization now put $S-T$ on a holomorphic branch in a
finite root of $1/T$. This permits comparison on **the same
branch** for the two growing signs.

Write $S=T+C_*+D_*/T+o(1/T)$, where the coefficient exists by
this branch expansion and the $O(1/T)$ estimate. After cancellation
of the leading constants in (5), its first correction gives
$$
 \alpha D_*+C_*=2\alpha(v_1-v'_1)+u'_1-u_1
                             \qquad(\alpha=A,-A).
$$
Hence
$$
                C_*=u'_1-u_1,\qquad D_*=2(v_1-v'_1).             \tag{10}
$$
This is the simplification from the factor $z-w$. In particular
the set of possible shifts is finite. There is no need to bound
an unknown integer period using later coefficients.

To spell out the final compactness step, put $b=1/S$ and
$y_0=b-a$. On the good part $|y_0|\le C/R^2$ by (9)–(10), and
$|y_0+C_*a^2|\le C H^C/R^3$. For the finite set $\mathcal C$
of shifts, $N=|\mathcal C|$, use
$\prod_{c\in\mathcal C}(y_0+c a^2)$ in the second polynomial
construction of [Section 6](one-wave-three-or-more-disks.md).
With order $h=\lfloor(2+\eta)L\rfloor$, choose $\eta>0$ so
$N(2+\eta)^2<2(2N+1)$. Its four local conditions cost at most
$2Nh^2/(2N+1)+O_N(h+1)<(2L+1-g)^2$ for large $L$.
The bound on the good part of the resulting logarithm is
$(2L-h)H+O(\log H)$ and only the pole heights enter elsewhere.
In the branching case take $\varepsilon$ small enough that the
omitted part of the retained mass has cost smaller than this
saving. Earlier permanently stopped parts contribute $o(H)$
by summability of their masses and fixed individual heights.
In the chain case the complementary height is $o(H\alpha_s)$.
The same mean inequality gives a nonzero meromorphic equation
on $Y\times Y$ containing the projected arc. As in both cited
proofs one may first divide out a finite-order zero at the
parameter origin since the averaging boundaries avoid a fixed
neighborhood of it. This proves the asserted compact reduction.

## 4. The compact case and the zero axis

Normalize the compact irreducible curve containing the projected
germ. Both projections are finite surjective maps to $Y$. As
in [Section 1 of the compact comparison](one-wave-pairing-of-all-ends.md),
lift a path to a point $q$ over $T=\infty$ with **first list
empty**, avoiding other deleted points and critical values until
the end. This is possible by first choosing a path to the original
infinity in the first reflected domain, perturbing to avoid the
locally discrete forbidden values and then lifting under the finite
map. We keep these original histories for later use. The field
identities continue along every path on the normalization avoiding
the inverse images of the punctures, using the lifted determinations.

We record explicitly the freedom to change the paths without
changing $q$. Stop just before $q$ at an ordinary point mapped
by both projections to interior points of tiles, with no further
seam on the short terminal path. If the second projection ends on
a seam at a regular finite value, we may approach from one side.
For either projection a loop at its image, avoiding the finitely
many exceptional values of the finite map, has a positive power
lifting to a closed loop through the stopping point. The exceptional
values include the images of all deleted points. Hence a closed
loop can force an arbitrarily long reduced list for that projection,
by using powers of a loop going out through one circle and returning
through a different circle. The other projection either has
trivial reduced loop or its repeated loop has unbounded reduced
length. Indeed even reduced words act on the tree of copies by
concatenation with adjacent equal letters cancelled. Removing
inverse first and last letters yields a cyclically reduced word
whose powers grow linearly unless it is empty.

The second projection must reach a puncture. Otherwise make
the first list nonempty by this procedure. Its leading reflected
term then grows like $|T|e^{\Re(\alpha T)}$ on a growing ray,
with no other term to balance it. When both projections reach
punctures, first arrange the second list nonempty, then use
sufficiently high powers of a loop for the first projection
as above. The last circle crossed can be any specified circle,
by choosing the returning circle and a different departing one.
The last letter is unaffected by cancellation with the fixed
earlier path for large powers. Thus both lists can be made
nonempty with the first map **from the large argument** specified
on either side. The same reasoning works for the two-circle
chain. These changes concern only the lifted histories, leaving
the meromorphic germs $T,S$ at $q$ unchanged.

With both lists nonempty, the pole orders and leading coefficients
of $T,S$ must agree. Otherwise a ray in a local parameter and one
of the signs in (1) give a strictly higher positive growth rate on
one side. The polynomial factors cannot cancel the exponential
advantage. Once the leading terms agree, (3) on growing sectors
excludes a pole in $S-T$. Therefore $S=T+C_*+o(1)$, and (5)
first gives $S=T+C_*+O(1/T)$ on such sectors, then (10) by using
both signs. These coefficients belong to the same meromorphic
germs for every change of histories.

The possible first target centers in either end form the same
finite set, since the array is symmetric in the real axis.
Every center on the first side is attainable with a nonempty
second list. By (10) translation by $C_*$ sends this finite
nonempty set into itself. Thus $C_*=0$. The matching centers
now have the same radius as well, since reflection in the real
axis preserves the array and no two disks have the same center.
In particular $D_*=0$.

We will also use that $S-T$ is holomorphic in $1/T$ itself.
For this choose the histories with both lists nonempty and
use a local parameter $t_0$ with $1/T=t_0^m$. Compare the
branches obtained by $t_0$ and $e^{2\pi i/m}t_0$ on a fixed
growing ray. The projected continuations to these branches
differ by one turn at the ends. Both lists are unchanged
because the turn crosses no seam. By the homogeneous transfer
comparison in Section 2, at **the same arguments** the two
field determinations differ by $O_\epsilon(e^{\epsilon |T|})$
for every $\epsilon>0$ on $|S-T|\le c$ for a small fixed $c$.
Indeed the incident transfers agree exactly after cancellation
of retracings. The scattered and compact histories have that
bound, and both actual coordinates are bounded. After normalization
by $T e^{\alpha(T+u_1)}$ the difference is exponentially small.
The normalized equation is $1-e^{\alpha(S-T)}+O(1/T)$ on this
disk by (5) or the leading comparison, since $u_1=u'_1$.
Cauchy's estimate gives a difference quotient bounded away from
zero between the two roots tending to $S=T$. Thus their difference
is exponentially small along the ray. As a holomorphic germ in
$t_0$ the difference must vanish identically. Invariance under
$t_0\mapsto e^{2\pi i/m}t_0$ proves the claim.

Return now to the original histories with first list empty.

**Second list nonempty.** Write $z=T,\ w=X_l(S)$ for that list,
dropping the primes on its $u_j,v_j$. We have $S=T+o(1/T)$.
In the two terms of the zero equation, divided respectively
by $T e^{\alpha(T+u_l)}$ and $-S e^{\alpha(S+u_1)}$, the
corrections to one are
$$
        \frac{\alpha v_l-u_l}{T}+O(T^{-2}),\qquad
        \frac{\alpha(2v_1-v_l)-u_1}{T}+O(T^{-2}).
$$
The first follows from the exact incident term. The other uses
the last integral with **large** opposite coordinate in equation
(8) of [the doubled exterior proof](every-finite-disk-array.md),
which adds $-\alpha v_l/T$ to the trace correction in (5).
Differentiating that integral multiplier itself contributes only
at relative order two, as before. The sign is already included
for either parity. Equating the leading constants and then
these coefficients for both signs gives $v_l=v_1$.
Since the moduli strictly decrease, $l=1$.

At $S=T$ the first circle identity gives an exact zero on
paired determinations. Changing the fixed histories costs
$O_\epsilon(e^{\epsilon |T|})$ for each $\epsilon>0$ by the
same transfer comparison, here with one large actual coordinate.
For the integral on the bounded side the additional kernel
cost is $e^{O(\sqrt{|T|})}$ at worst. As above the normalized
equation has a difference quotient bounded away from zero
near $S=T$. Hence $S=T$ identically. Continuing the resulting
identity $(z-c)(w-\bar c)=b^2$ back to the real arc puts it on
an original circle.

**Both lists empty.** Now $z=T,\ w=S=T+o(1)$ in the original
exteriors. Take the growing ray $T=-i t$, $t\to+\infty$, for
$\alpha=A$. Divide the zero identity by $e^{A(T+S)}$. The
incident contribution is $T-S$, holomorphic in $1/T$.
The scattered contribution has an asymptotic expansion to every
finite order in powers
$$
                      t^{-1/2},\ t^{-3/2},\ t^{-5/2},\ \ldots .   \tag{11}
$$
Use formula (3) of the doubled exterior proof for the scattered
field, on the two continued paths, subtracting the entire incident
solution. The two traces on their terminal original rays are
$O_\epsilon(e^{\epsilon |s|})$ for every $\epsilon>0$ by the
transfer comparison with the original traces. The compact
prefixes are fixed. On the ray in question the terminal paths
can be taken along the negative imaginary axis and a segment of
length $o(1)$ at the second endpoint. For the kernel
$J(u,v)=J_0(k\sqrt{uv})$ and its first derivatives at a fixed
integration point the Bessel argument is
$-ikt+O(1)$ on one square root. The
[large-argument expansions](https://dlmf.nist.gov/10.17)
of the two Hankel functions, or equivalently the expansion of
$I_0$ near the positive real axis, give (11) after division by
$e^{A(T+S)}$. Indeed the argument, after its linear term in $t$,
has an integer expansion in $1/t$, and a first partial derivative
of the square root only introduces ratios of arguments of order
one with integer expansions.

For the integrated terms the expansion may be used first up to
ray length $t^{1/4}$. After removing the leading exponential the
coefficients are bounded by polynomials in the integration length
$s$ times $C e^{-ks/2}$, with fixed starting offsets absorbed in
$C$. Taylor remainders through any fixed order admit the same
bound with a larger polynomial and $e^{-ks/4}$ in place of
$e^{-ks/2}$. For example the square root of the product is
$-it+is/2+O(1+(1+s)^2/t)$ there. The binomial series in $1/t$
converges up to a radius at least $c/(1+s)$, and the exponential
of the remainder after the constant term is uniformly bounded
on $|1/t|\le c'/(1+s)^2$. Cauchy's inequality thus gives the
stated polynomial losses for each Taylor order, while the Hankel
remainder is uniform on a closed sector. Multiply by the trace
bound with $\epsilon<k/8$. The rest from $t^{1/4}$ to $t/2$ is
smaller than every power by
$\sqrt{(t-s+O(1))(t+O(1))}\le t-s/2+O(1)$ and the absolute
Bessel series bound. From $t/2$ onwards the exponent before
division is at most $(k/\sqrt2+\epsilon)t+O(1)$, allowing a
polynomial factor also for derivatives near zero argument.
The separate trace values are negligible. This proves (11)
on the actual determinations.

No nonzero integer leading power of $T-S$ can cancel a series
with only the half-integer powers (11). Thus $T=S$ identically,
giving the axis by continuation. This deals with the extra zero
line and finishes the zero arc assertion.

## 5. Recovering the solid

Use the closed meridian sections. A regular boundary of the
competitor cannot contain an open axis segment. At a boundary
point on the axis its normal is axial, so the planar tangent
is perpendicular to that line. The extra possibility in Section 4
therefore never supplies a wall arc.

Suppose the competitor protrudes outside the reference disks.
From an interior point of this protrusion take a path to infinity
in the exterior of the disks. Its last exit from the competitor
gives a wall patch in that exterior with the two planar fields
agreeing on the local exterior side. The reference field vanishes
on this patch. Away from the axis it contains a regular analytic
zero arc. Indeed one nontrivial real component of the reference
field has nonzero gradient somewhere on the patch by uniqueness
of the zero Cauchy problem, and we can use the analytic implicit
function theorem there. This contradicts Section 4. Hence the
competitor is contained in the disk array.

At a contact with a circle, continue the reference field across
that circle by analytic boundary regularity. In a small
neighborhood it agrees on the exterior side of the competitor
by continuation from outside the disks. Any portion of the
competitor wall leaving the circle there would supply another
forbidden arc. Thus contact is open as well as closed on the
circle. The competitor then contains the whole disk by connectedness
of its exterior.

If a circle is missed, the competitor exterior contains its
collar. Continue into the open first reflected tile, the image
of the exterior under inversion in that circle with the image
of infinity removed. The component of the competitor exterior
there meeting the collar has no relative boundary inside that
tile. At any such boundary one could continue the reference field
on a physical path with both coordinates conjugate through the
tile, ending on a small wall patch. The competitor agrees along
that path and on the local exterior side. This again gives an
excluded arc. The tile is connected, so the competitor exterior
contains a punctured neighborhood of the disk center, and also
the center since the competitor is the closure of its interior.

For completeness, follow the image under the first inversion
of a growing ray and its conjugate toward that center. Both
actual coordinate paths have finite length. The field and its
two first derivatives on the paired paths stay bounded by
agreement with the regular competitor there. Differentiating
the characteristic formula in the two independent variables
now bounds each trace derivative by a constant times one plus
the two trace moduli and their integrals along the paths. The
kernels and their derivatives are bounded since both paths are
bounded. Gronwall's inequality in the sum of the two arclengths
bounds both traces. The first reflected trace instead grows
like $T e^{\alpha(T+u_1)}$ up to a sign on a growing ray by
Section 2. This contradiction rules out a missed circle.

The two meridian sections agree. Invariance under transverse
rotations gives $H=D$ in four dimensions. $\square$

**What worked.** The meridian substitution recovers a constant
coefficient equation. The extra linear factor fixes the shift
in (10) already at first order. Accounting for the logarithm in
(3) and the automatic axis zero is essential to this use of the
planar proofs. The [algebra checks](check_axial_array_shifts.py)
cover the parity signs, the shift comparison and the radial
substitution. They do not verify the analytic continuation and
Dirichlet mean arguments by computation.

**Where this stops.** The reference meridian has circular walls.
For general cross-sections the reflection lists used here are
unavailable. In dimension $n$ the factor $t^{(n-2)/2}$ leaves
a potential term proportional to $(n-2)(n-4)/t^2$, so this
particular proof does not cover three-dimensional tubes.
