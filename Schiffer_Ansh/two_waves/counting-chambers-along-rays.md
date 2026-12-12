# A bound independent of the angle between planar incident waves

Let $D\subset B_R(o)$ be a planar sound-soft obstacle with $C^2$
boundary and connected exterior $E_D=\mathbb R^2\setminus\overline D$.
The material can have several components. Fix $k>0$ and $p\ge1$
distinct incident directions in advance. A match gives the same
full complex far-field pattern as $D$ for each of these waves. All
matches satisfy the same regularity and connected exterior conditions.
Put
$$
 S=\max(1,kR),\qquad
 A=\begin{cases}
 S & \text{if $D$ is star-shaped about $o\in D$,}\\
 S^2 & \text{in general.}
 \end{cases}
$$

**Theorem.** With an absolute constant $C$, the following three counts
obey
$$
   L_c-1\ \le C A^2 p^{-1/3},\qquad
   \log_2 L_e\ \le C A^2 p^{-1/3},\qquad
   \log_2 L_o\ \le C A^2 p^{-1/3}.                         \tag{1}
$$

* $L_c$ counts matches with connected **material**. There is no
  condition on how a match intersects $D$.
* $L_e$ counts matches $H$ for which $E_D\cap E_H$ is connected.
  Both solids may be disconnected. In particular this includes
  all matches containing $D$ and all matches contained in $D$.
* $L_o$ counts the distinct **unbounded components** of
  $E_D\cap E_H$ as $H$ ranges over **all** matches. Several matches
  may give the same such open set.

Count $D$ whenever it qualifies. There is no size bound on the
matches. At $p=2$ the bounds hold for opposite directions and stay
uniform all the way down to zero separation. They hold even for one
wave. For example, a star-shaped reference admits at most
$1+C\max(1,kR)^2$ connected matches. The reference itself need not
be connected in the general case.

For comparison, the
[volume estimate for two or more directions](two-phases-confine-the-whole-list.md)
controls the logarithm of the **entire** list by
$C A^2\min(A,1/\delta)/p$ for direction diameter $\delta$.
It can be stronger for many separated waves. Here we bound the
number of disjoint regions directly. A long region counts only once,
even if its area is large.

## 1. Two counts on the measured field

Translate and rescale by $x\mapsto k(x-o)$, with the incident
phase at $o$ removed. For the first direction $d$ write
$$
 U=e^{id\cdot x}+w,\qquad r=|x|,\quad \theta=x/r,\quad B=e^{-ir}w.
$$
Letters $c,C$ denote positive absolute constants that may change.
For $r\ge C_0 A$ we have
$$
 |w|\le C A/\sqrt r,\qquad
 \int_{\mathbb S^1}|w(r\theta)|^2\,d\theta\le C A/r,\qquad
 \int_{\mathbb S^1}|\nabla B(r\theta)|^2\,d\theta\le C A^3/r^3 .
                                                               \tag{2}
$$
Here $\nabla$ is the spatial gradient. These are the pointwise
and angular estimates in
[Section 1 of the current argument](current-and-two-wave-lists.md),
using [Jonathan Ma's angular order bound](../../finite-list/one_wave_native.tex#L895)
in the general case. Also $w$ outside $B_{C_0 A}$ is a convolution
of $H_0^{(1)}(|x|)$ with a source supported in $B_{C_0 A}$ of
$L^1$ norm at most $C A$. Indeed cut $w$ off from zero to one
between two sufficiently large fixed multiples of $A$. Apply
$\Delta+1$ to this product. By (2) the $L^2$ norms of $w,\nabla w$
on the annulus are $O(A)$ and each resulting term contains a cutoff
derivative of size $O(1/A)$ or smaller. Cauchy-Schwarz gives the
claim, absorbing the fundamental solution constant in the source.

We count points with $|w|=1$. This includes every zero of $U$.
Take $T\ge C_1 A$ for a sufficiently large absolute $C_1$.

**Circle.** On $r=T$ there are at most $C A$ such points.
By (2) there is a real angle with $|w|\le1/2$. In a complex angular
disk of radius $2\pi$ about it, put $\theta=(\cos z,\sin z)$.
The complex distance to each source point $y$ is
$$
       (T^2-2T\theta\cdot y+|y|^2)^{1/2}=T+O(A)
$$
on the branch near $T$, since the complex trigonometric functions
are bounded there by absolute constants. The
[Hankel expansion](https://dlmf.nist.gov/10.17.E5)
and the source bound give a holomorphic function
$g(z)=w(T\theta)$ of modulus at most $\exp(C A)$.
Write $g^\#(z)=\overline{g(\bar z)}$. Jensen's formula for
$1-gg^\#$ between radii $\pi$ and $2\pi$ proves the count, since
its central value is at least $3/4$.

**Ray.** For each fixed real $\theta$ the number of radii with
$$
                  T\le r\le 2T,\qquad |w(r\theta)|=1
$$
is at most $C A^2/T$. In particular the count decreases with
distance. We give the details because the incident exponential
itself could oscillate order $T$ times on this same interval.

Put $z=A^2/r$ and $b(z)=B(r\theta)$. For $0<|z|<c A$ and
$|\arg z|\le3\pi/4$, use the complex distance
$$
 \rho_y=r(1-2\theta\cdot y/r+|y|^2/r^2)^{1/2}
       =r-\theta\cdot y+O(A^2/|r|)
$$
with the square root near one. The arguments of $\rho_y$ stay
in a closed subsector of $(-\pi,\pi)$ by taking $c$ small.
Crucially $\theta\cdot y$ is real. Removing $e^{ir}$ in the same
Hankel estimate gives a holomorphic continuation with
$$
      |b(z)|\le C |z|^{1/2} e^{C|z|},\qquad
      \log|1-b(z)b^\#(z)|\le C |z| .                          \tag{3}
$$
The second inequality uses $\log(1+C s e^{Cs})\le C' s$ for $s\ge0$.
At $z=0$ the product tends to zero in this sector. We do not
need holomorphy across the vertex.

Here is the zero count following from (3). Put $M=A^2/T$.
There are no zeros on $[M/2,M]$ if $M$ is below a fixed small
$m_0>0$, by the first bound in (3). Otherwise use
$\zeta=z^{2/3}$ and $P=4 M^{2/3}$. On the right half-disk
$|\zeta|<P$ set
$$
       f(\zeta)=(1-bb^\#)(\zeta^{3/2}).
$$
This is within (3) since $P^{3/2}=8M$ and $C_1$ is large.
Fix $u>0$ with $u\le (m_0/2)^{2/3}/4$ so small that $|f(u)|\ge1/2$.
There is a harmonic majorant of $\log |f|$ of the form
$$
         H(\zeta)=C_2\sqrt P\,\Re\zeta-C_3\Re(\zeta^{3/2}).
$$
Indeed take $C_3$ large enough to dominate the bound
$C|\zeta|^{3/2}$ where $5\pi/12\le|\arg\zeta|\le\pi/2$,
then take $C_2$ large enough on the remaining angles using
$\Re\zeta\ge|\zeta|\cos(5\pi/12)$.

For each distinct real zero $a\in[(M/2)^{2/3},M^{2/3}]$ of $f$
add to $\log |f|$ the function
$$
 G_a(\zeta)=\log\left|\frac{\zeta+a}{\zeta-a}\right|
            -\log\left|\frac{\zeta+P^2/a}{\zeta-P^2/a}\right|.
$$
It is zero on both the diameter and the semicircle, by taking
absolute values there. Its pole in the logarithm cancels one unit
of the zero at $a$. The resulting sum is subharmonic after filling
in the singularities and still bounded above by $H$ on the boundary,
including at zero. At $u$,
$$
 G_a(u)=2\big(\operatorname{arctanh}(u/a)
                -\operatorname{arctanh}(ua/P^2)\big)
      \ge 2(u/a)(1-a^2/P^2)\ge c u M^{-2/3}.
$$
The maximum principle now bounds the number of these zeros by
$$
          \frac{H(u)+\log 2}{c u M^{-2/3}}
                        \le C(M+M^{2/3})\le C' M
$$
since $M\ge m_0$. This proves the ray estimate.

## 2. Counting disjoint regions

Consider any finite collection of disjoint, bounded, connected
open sets $V$ with the following properties in the scaled plane.

1. Each $V$ has at least $p$ linearly independent Dirichlet
   eigenfunctions at eigenvalue one, in $H^1_0(V)$.
2. At every point of $\partial V$ with $r>C_1 A$ the reference
   field $U$ vanishes.

We claim that their number is at most
$$
                 C\big(A\log(2A)+A^2 p^{-1/3}\big).            \tag{4}
$$
By (2) no such set reaches beyond $C A^2$, since a point of
greatest radius is on its boundary. Each has area at least $c p$.
In fact extend an orthonormal family of $p$ eigenfunctions by
zero. By Bessel's inequality the sum of squared absolute values of
their unitary Fourier transforms is bounded by $|V|/(2\pi)^2$.
Its integral and its integral weighted by $|\xi|^2$ both equal
$p$, so at least half the mass lies in the disk $|\xi|\le\sqrt2$.

Those contained in $r\le 2C_1 A$ therefore number at most $C A^2/p$.
Use the circles of radii $2^j(2C_1 A)$ for integers $j\ge0$ up to
the outer bound. Each circle meets the interiors of at most $C A$
sets. Indeed a set meeting it contains a point of it where $|w|\ne1$
by the circle count. The full complementary arc containing the point
stays in that set since it cannot cross its boundary. If there are
no points of modulus one, at most one set meets the circle. This
accounts for the first term of (4).

Each remaining set lies in a single shell $T<r<2T$ between
successive radii. Let $0<\beta\le1$. Separate those whose angular
projection comes within angle $\beta$ of $d$ or $-d$.

**Near the two axes.** Each angular projection is connected and
has length at least $c/T$. Indeed, if it is an arc of length
$\ell<1$, the set lies in a straight strip of width at most
$2T\ell$. The one-dimensional Dirichlet inequality across the strip
applied to a zero-extended eigenfunction gives $1\ge\pi^2/(2T\ell)^2$.
Thus each selected projection covers length at least $c/T$ in
the enlarged angular set of distance at most $\beta+1/T$ from
the two directions. For any angle, at most $C A^2/T$ projections
can cover it. To see this, take the left endpoint in radius of
an interval cut out by each such set on that ray. These endpoints
are distinct by disjointness, lie in $[T,2T]$, and have $|w|=1$.
The ray count applies. Integrating in angle gives at most
$$
                     C A^2(\beta+1/T)                         \tag{5}
$$
selected sets.

**Away from the two axes.** Assume $\beta\ge1/T$. On every
remaining set $V$ we have $U\in H^1_0(V)$ by continuity and
the boundary condition. One can truncate the positive and negative
parts of the real and imaginary components away from zero. Put
$$
     \Phi=r+d\cdot x,\qquad h=1+d\cdot\theta,\qquad
     J=\Im(\bar U\nabla U).
$$
We have $|\nabla\Phi|^2=2h$. Just as in the
[weighted current estimate](current-and-two-wave-lists.md),
testing the Helmholtz equation with $\Phi\bar U$ and taking
imaginary parts gives
$$
  0=\int_V J\cdot\nabla\Phi
    =\int_V h|U|^2+
         \int_V\Im(\bar U e^{ir}\nabla B\cdot\nabla\Phi).
$$
Hence $\int_V h|U|^2\le 2\int_V|\nabla B|^2$.
The real part of the equation tested with $h\bar U$ gives
$$
   \int_V h|\nabla U|^2
       =\int_V (h+\tfrac12\Delta h)|U|^2
       \le C\int_V |\nabla B|^2,
$$
since $|\Delta h|\le1/T^2$ and $h\ge c\beta^2$.
Finally
$$
   \nabla U-i\theta U=i(d-\theta)e^{id\cdot x}+e^{ir}\nabla B,
   \qquad h|d-\theta|^2=2(1-(d\cdot\theta)^2)\ge c\beta^2 .
$$
It follows that $\beta^2 |V|\le C\int_V |\nabla B|^2$.
Summing over these sets and using (2) bounds their number by
$$
                       C A^3/(p T\beta^2).                      \tag{6}
$$
Take $\beta=\max(1/T,(A/(p T))^{1/3})$. Adding (5) and (6)
and summing the geometric series over the shells proves (4).
The argument used only boundary zeros of $U$ away from the
reference obstacle, even if other eigenfunctions were used to
verify the area bound.

## 3. Applications to matches

If some match differs from $D$, we have
$p\le C S^2\log(2S)\le C A^2\log(2A)$ by the earlier
[count of incident directions](counting-directions-at-one-point.md).
Thus $A\log(2A)\le C A^2 p^{-1/3}$, using
$(\log(2A))^4\le C A$. In this case denote the resulting upper
bound in (4) by $N=C A^2 p^{-1/3}$, with $C$ sufficiently large.
Otherwise (1) is immediate.

**Unbounded common exteriors.** Let $U_j$ be the $p$ reference
total fields. Consider the connected components of
$$
        \{x\in E_D:\ \textstyle\sum_{j=1}^p |U_j(x)|^2>0\}.
$$
On the boundary of each bounded component all these fields vanish.
By truncation they are Dirichlet eigenfunctions there. They are
independent on every nonempty open subset of $E_D$. Indeed a
vanishing linear combination would continue to infinity and
force a sum of incident waves to decay. On a ray with all projected
frequencies distinct the mean squared modulus of this sum tends
to the sum of the squared coefficients. Thus (4) bounds the number
of bounded components by $N$, by considering finite collections.

For any match $H$, the unbounded component $O$ of $E_D\cap E_H$
has all $U_j=0$ on its frontier in $E_D$ by Rellich's lemma and
continuity. Each of the above components is either contained in
$O$ or misses it, and every unbounded one is contained in $O$.
Their union inside $O$ is dense in $O$ by unique continuation.
Moreover $O=\operatorname{int}\overline O$. This follows since
$E_D,E_H$ are regular open, as are their intersection and each
of its components. Consequently the choices of bounded components
determine $O$, proving $L_o\le 2^N$.

**Connected material.** We use the
[exposed patch and shared wall lemmas](../../finite_list_short.tex#L354).
In any finite family containing $D$ and some matches protruding
outside $\overline D$, the unbounded common exterior has a frontier
patch in $E_D$. Indeed otherwise this common exterior is relatively
closed in the connected $E_D$ and so equals $E_D$. At a point of
the frontier in $E_D$, shrink to a patch where each member either
has this patch as wall or is fluid there. Such a patch exists by
the finite closed cover argument in the cited proof. The members
with the patch as wall share the entire material component carrying it.

Start with $D$ and any finite collection of connected matches
protruding outside $\overline D$. Exactly one of these matches
has the chosen patch as wall, since it has just one material
component. Discard it, retaining $D$, and repeat. At each step
the common exterior increases strictly from $O_0$ to $O_1$.
A component of $O_1\setminus\overline{O_0}$ next to the patch is
a bounded open region in $E_D$ with all $U_j$ zero on its boundary.
Indeed both frontiers have that property and $D$ remains present.
The regions are disjoint, so there were at most $N$ discarded matches.

For the connected matches contained in $\overline D$, repeat the
usual splitting argument on that subfamily alone. Each chosen
wall again singles out one member, and discarding it strictly
enlarges the common exterior. Use the $p$ fields of the last
member on the disjoint growth regions. They have zero boundary
values and are independent by the same argument. All these regions
lie in $\overline D$, so the area bound gives at most $C S^2/p$
steps. Including the final member gives the first inequality in (1).

**Connected common fluid.** For a finite subfamily of $l$ matches
counted by $L_e$, use the full
[comparison tree](two-phases-confine-the-whole-list.md#3-counting-matches-by-integrating-the-current).
Split repeatedly into those sharing the selected patch and those
with fluid there. Follow a path of at least $\log_2 l$ edges
to a leaf $H_*$. The following details explain the extra
connectivity assumption.

* When the unbounded common exterior grows, take one component
  of its increase $O_1\setminus\overline{O_0}$. Use the fields
  of $H_*$, which vanish on the frontiers by agreement in the
  corresponding exteriors and continuity. All these regions are
  disjoint and in $E_{H_*}$.
* When it stays fixed the retained members share the entire
  material component with the patch. A connected outside collar
  of that component is free of all retained members and meets
  their unbounded common exterior. It thus belongs to the unchanged
  exterior. Take a discarded member $H$ with fluid at the patch.
  Use a component of its fluid just inside this material component,
  with the fields of $H$. They vanish on the boundary, either on
  their own wall or by agreement in the collar. These regions are
  in distinct material components of $H_*$, since a shared component
  cannot be chosen again.

Each region has the $p$ independent eigenfunctions required for (4).
In either case the member whose fields we used agrees with $D$
everywhere in their common fluid, by its connectedness. Thus at
every boundary point of the region outside $B_{C_1 A}$ the
reference field $U$ vanishes, by taking limits from inside the
region. Now (4) gives $\log_2 l\le N$, proving the last remaining
bound. $\square$

**What worked and what remains.** On a ray, removing the outgoing
phase and replacing radius by reciprocal radius made the complex
growth small enough to count crossings. The current estimate saves
a summable factor away from the incident axis. Either estimate
alone loses in some shells. For general disconnected matches, a
region behind two overlapping obstacles may be in a bounded
component of their common fluid. Equality with the reference
field in that component does not follow from Rellich's lemma.
The count of unbounded common exteriors still holds, but it does
not count all possible fillings behind the same exterior. None
of these bounds forces the list at two prescribed directions to
be a singleton.
