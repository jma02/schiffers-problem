# How far can an obstacle matching two fixed waves extend?

Let $D\subset B_R(o)$ be a bounded sound-soft obstacle in $\mathbb R^n$,
$n\ge2$, with $C^2$ boundary and connected exterior. The material may
have several components. At $k>0$ prescribe $p\ge2$ distinct unit
directions $d_1,\ldots,d_p$. Let $L$ count all admissible obstacles
giving exactly the same full complex far fields as $D$ in these
experiments, including $D$. Set

$$
 S=\max(1,kR),\qquad \delta=\max_{i,j}|d_i-d_j|,\qquad
 Q=\begin{cases}
 S&\text{if }D\text{ is star-shaped about }o\in D,\quad n\ge2,\\
 S^2&\text{for arbitrary }D,\quad n=2.
 \end{cases}
$$

**Theorem.** In either case every match $D'$ satisfies
$$
       k\sup_{x\in D'}|x-o|
             \le C_n Q\min(Q,1/\delta).
 \tag{1}
$$
Let $K$ be the complement of the unbounded component of the common
exterior of the entire list. Thus $K$ includes all the solids and
any bounded gaps they enclose together. Then
$$
      p\log_2 L\ \le\ C_n k^n |K|
                  \ \le\ C'_n Q^n\min(Q,1/\delta).
 \tag{2}
$$
The constants are independent of the directions, the geometry of
the competitors and the number of components. For example, for
opposite incidences and a star-shaped reference, all matches lie
within $C_n\max(R,1/k)$ of $o$. For a general planar reference the
last bound in (2) is $C S^4$ for those incidences.

The planar bounds remove the arbitrarily small loss in the power of
$Q$ in the [previous angle bounds](current-and-two-wave-lists.md).
There is also a version for arbitrary $D$ in every dimension if we
allow the scale to depend on the measured fields. We give the exact
condition below. Neither estimate implies $L=1$.

## 1. One annulus suffices for the field estimates

Translate and rescale by $x\mapsto k(x-o)$ and divide each total
field by its incident phase at $o$. We work in these coordinates
until the end. Write $U_j=e^{id_j\cdot x}+w_j$ with $w_j$ outgoing,
and $r=|x|$. For the two directions attaining $\delta$, now labeled
$1,2$, we need only a scale $A\ge S$ satisfying
$$
     \max_{j=1,2}\int_{2A<r<4A} (|\nabla w_j|^2+|w_j|^2)\,dx
                                      \le C_n A^n .
 \tag{3}
$$
We prove (1) and (2) with $A$ in place of $Q$. In particular one
can use any $A\ge S$ for which the left side is at most $A^n$.
Such an $A$ always exists by outgoing decay. The far fields determine
the two fields outside the enclosing ball by Rellich's lemma.

For $n=2$ with no shape assumption, take $2A=a_0 S^2$ in
[estimate (3) for the planar fields](current-and-two-wave-lists.md)
and subtract the plane wave. This uses Jonathan Ma's
[angular order estimate](../../finite-list/one_wave_native.tex#L895).
For a star-shaped obstacle take $A=S$ by the following argument.

Suppress $j$. For an outgoing function $v$ put $f=(\Delta+1)v$ and
$$
 M_t v=x\cdot\nabla v+\left((n-1)/2-i\max(r,t)\right)v .
$$
Direct differentiation gives
$$
\begin{aligned}
 \operatorname{div}\{2\Re(\overline{M_t v}\,\nabla v)
                      +x(|v|^2-|\nabla v|^2)\}
 &=2\Re(\overline{M_t v}\,f)\\
 &\quad+\begin{cases}
 |\nabla v|^2+|v|^2,&r<t,\\
 |\nabla v-i(x/r)v|^2,&r>t.
 \end{cases}
\end{aligned}
 \tag{4}
$$
The vector field is continuous at $r=t$. Outside the support of
$f$, assumed compact, its flux at infinity vanishes. Indeed the
outgoing expansion gives $v=O(r^{-(n-1)/2})$ and
$\nabla v-i(x/r)v=O(r^{-(n+1)/2})$. The radial flux density is
$$
 r(|\partial_r v-iv|^2-|\nabla_{\rm tan}v|^2)
          +(n-1)\Re(\bar v\partial_r v)=O(r^{-n}).
$$

For the star-shaped case choose a smooth radial cutoff $\eta$ equal
to one up to $S$ and zero beyond $2S$, scaled from a fixed function.
Apply (4) in the exterior to $v=w+\eta e^{id\cdot x}$ with $t=4S$.
At the obstacle $v=0$, so the flux out of the fluid is
$-(x\cdot\nu)|\partial_\nu v|^2\le0$ for the outward material normal
$\nu$. The forcing $f$ is supported in $S\le r\le2S$ and
$\|f\|_2\le C_n S^{n/2-1}$. If $E$ is the squared $H^1$ norm
of $v$ in the fluid up to $4S$, integration gives
$E\le C_n S\sqrt E\|f\|_2$. Since $v=w$ past $2S$ this proves (3).

For any reference satisfying (3), cut off the outgoing wave by
setting $v=\chi w$, now on all of $\mathbb R^n$, with $\chi=0$
up to $2A$ and $\chi=1$ beyond $3A$, again by scaling. Thus
$$
 f=2\nabla\chi\cdot\nabla w+w\Delta\chi,\qquad
 \|f\|_2\le C_n A^{n/2-1},\qquad \|f\|_1\le C_n A^{n-1}.
 \tag{5}
$$
For $t\ge4A$, on the support of this $f$ we have
$\|M_t v\|_2\le C_n t A^{n/2}$ by (3). Integrating (4) on all
of space now gives the useful linear growth bound
$$
 \int_{3A<r<t}(|w|^2+|\nabla w|^2)\,dx\le C_n t A^{n-1}.
 \tag{6}
$$

## 2. Two independent phase constraints at a farthest point

Let $x_0=r\theta$ maximize distance to the origin over
$\overline{D'}$. We can assume $r\ge 32A$, since otherwise (1)
already holds after increasing the constant. The outward normal
there is $\theta$. Near $x_0$ the local fluid side is connected
and meets $\{|x|>r\}$, which lies in the unbounded common exterior.
Both $U_1,U_2$ therefore vanish on the wall patch by Rellich's
lemma and continuity.

Fix a real unit vector $e\perp\theta$ to be chosen below. On the
complex two-plane
$$
 x=(r+a)\theta+b e,\qquad
 |a|\le r/20,\quad |b|\le\delta r/20,
 \tag{7}
$$
put $T=(x\cdot x)^{1/2}$ with the bilinear dot product and the
root near $r$. Put $B_j=e^{-iT}w_j$. On a neighborhood of this
box both $B_j$ are holomorphic and on the box
$$
    |B_j|\le C_n (A^2/r)^{(n-1)/2}
                  \exp\big(C_n(A\delta+A^2/r)\big).
 \tag{8}
$$
To see this, represent $v$ from (5) by the outgoing fundamental
solution applied to $f$. Up to a dimensional constant the kernel
at a source point $y$ is
$T_y^{-(n-2)/2}H^{(1)}_{(n-2)/2}(T_y)$, where
$T_y=((x-y)\cdot(x-y))^{1/2}$. For $|y|\le3A$ the roots stay
in a fixed sector about the positive real axis with modulus
comparable to $r$. Taylor expansion in $y$ with bounded second
derivatives of order $1/r$ gives
$$
 T_y=T-(x/T)\cdot y+O(|y|^2/r),\qquad |\Im(x/T)|\le C\delta.
$$
Indeed $x/T=(\theta+z e)/\sqrt{1+z^2}$ with $z=b/(r+a)$.
The [fixed-order Hankel asymptotic](https://dlmf.nist.gov/10.17.E5)
bounds the kernel after removing $e^{iT_y}$ by $C_n r^{-(n-1)/2}$.
Now (5) proves (8), including convergence of the holomorphic
integral. At the real center the exponential is unnecessary since
both distances are real. As $|w_j(x_0)|=1$, this already gives
$r\le C_n A^2$.

For $g^\#(a,b)=\overline{g(\bar a,\bar b)}$ the bound (8) holds
also for $B_j^\#$. Define the phases
$$
 \phi_j=T-d_j\cdot x,\qquad F_j=\phi_j-\phi_j(0,0).
$$
Let $Z$ be the common zero set in (7) of the four holomorphic
functions
$$
       e^{-i\phi_j}+B_j,\qquad e^{i\phi_j}+B_j^\#,\qquad j=1,2.
 \tag{9}
$$
The real wall cuts the real two-plane in a regular arc through
zero, since the plane contains the normal. This arc lies in $Z$.
On all of $Z$ the two equations per direction and (8) imply
$$
       |\Im F_j|\le C_n(A\delta+A^2/r).
 \tag{10}
$$
Here we used $\log(C_n s^{(n-1)/2})\le C'_n s$ for $s>0$.
Both signs in (9) matter. In what follows suppose $r\ge A/\delta$,
so the right side of (10) is at most $C'_n A\delta$.

**A box on which the phases cannot both stay small.** For some
choice of $e$ and a smaller closed polydisk centered at zero inside
(7), every point of its boundary satisfies
$$
                 \max_j|F_j|\ge c\delta^2 r
 \tag{11}
$$
with an absolute $c>0$. To prove this, write
$$
 h_j=1-\theta\cdot d_j=\tfrac12|\theta-d_j|^2,\qquad
 t_j=e\cdot d_j,\qquad
 F_j=h_j a-t_j b+E,\qquad E=\frac{b^2}{T+r+a}.
$$
On (7), $|b|^2/(3r)\le |E|\le |b|^2/r$.
Relabel so $u=|\theta-d_1|\le m=|\theta-d_2|$.
Then $\delta\le 2m$. Fix $\kappa=10^{-5}$.

* If $u\ge\kappa m$, take $e$ along
  $h_1(d_2-\theta)-h_2(d_1-\theta)$. This vector is perpendicular
  to $\theta$ and its squared norm is $h_1h_2\delta^2$, by expanding
  the dot product. Thus $|h_1 t_2-h_2 t_1|\ge\kappa m^2\delta/2$.
  Since $|t_j|\le m$ and $h_j\le m^2/2$, inverting the two linear
  forms gives
  $$
       \max_j|h_j a-t_j b|
       \ge (\kappa/4)\max(\delta m|a|,\delta|b|).
  $$
  Use radii $\lambda\delta r/m$ and $\lambda\delta r$ for $a,b$,
  where $\lambda=\kappa/32$. On the boundary the lower bound is
  $\kappa\lambda\delta^2r/4$, whereas $|E|\le\lambda^2\delta^2 r$.
* If $u<\kappa m$, then $(1-\kappa)m\le\delta\le(1+\kappa)m$.
  Any $e$ works. Use radii $\alpha r$ and $\beta m r$, where
  $\alpha=10^{-2}$ and $\beta=10^{-3}$. On $|a|=\alpha r$ we have
  $|F_2|\ge(\alpha/2-\beta-\beta^2)m^2 r$. On $|b|=\beta m r$
  the quadratic term gives
  $|F_1|\ge(\beta^2/3-\kappa\beta-\kappa^2\alpha/2)m^2r$.
  Both constants are positive, even when $d_1=\theta$.

This proves (11). Neither case requires a lower bound on the
distance of $d_2$ from $-d_1$.

**Why the real arc leads to a contradiction.** If $r>C_n A/\delta$
for a sufficiently large constant, (10) and (11) imply on $Z$ at
the boundary of the smaller polydisk that
$$
      \Re(F_1^2+F_2^2)
          =\sum_{j=1}^2\big(|F_j|^2-2|\Im F_j|^2\big)>0 .
 \tag{12}
$$
At zero this real part is zero. Minimize
$$
       \Re(F_1^2+F_2^2)-\epsilon(|a|^2+|b|^2)
$$
on the nonisolated points of $Z$ in the closed smaller polydisk.
Nonisolation is taken in an open neighborhood of that polydisk.
The set is compact and contains zero. Choose $\epsilon>0$ small
enough that the boundary values remain positive. A minimum is
therefore attained in the interior.

At any nonisolated common zero of finitely many holomorphic
functions of two variables there is a nonconstant holomorphic disk
in the common zeros through that point. For completeness, if all
the germs vanish identically, take a line. Otherwise move the
point to the origin and choose coordinates $(s,t)$ so one germ
is nonzero as a function on $s=0$. By Weierstrass preparation
its local zeros are roots of a monic polynomial in $t$, all
tending to zero as $s\to0$. Remove repeated factors over the
field of meromorphic germs in $s$. On a sufficiently small
punctured disk the coefficients have no poles and the resulting
discriminant is nonzero. The finitely many distinct roots continue
holomorphically there up to permutation. After $s=z^N$ for a
multiple $N$ of the permutation order, they are single-valued and
extend across zero by boundedness. One of these finitely many
branches contains a subsequence of the other common zeros tending
to the center. The identity theorem on this branch gives the disk.

Every point of the disk is nonisolated. On a small parameter
circle about the minimum the harmonic first term has average its
central value. The sum of the squared moduli has strictly larger
average than at the center, since at least one coordinate is
nonconstant. This contradicts minimality. It proves $r\le C_n A/\delta$
and completes (1).

## 3. Counting matches by integrating the current

Work first with a finite subfamily of $l$ members including $D$.
Use $O$ for its unbounded common exterior and $K_l=\mathbb R^n\setminus O$.
By (1) and connectedness outside a ball, $K_l\subset B_t$ for
$t=C_n A\min(A,1/\delta)$ with $C_n$ increased so $t\ge 5A$.
The important estimate is linear in $t$,
$$
                     |K_l|\le C_n A^{n-1}t .
 \tag{13}
$$

Use just the first wave. Let $\Omega$ be the fluid of $D$ outside
$\overline O$. The total field $U=U_1$ is zero on $\partial\Omega$.
Indeed any boundary point in the native fluid lies on the frontier
of $O$ on some candidate wall, and all fields for this incidence
agree in $O$. Thus $U|_\Omega\in H^1_0(\Omega)$ by truncating
the real and imaginary parts away from zero. The frontier is
contained in a finite union of walls of volume zero. Consequently
outside $B_{2A}$ we may integrate over $\Omega$ in place of $K_l$.

Put $d=d_1$, $w=w_1$ and $J=\Im(\bar U\nabla U)$. Testing the
equation with $\chi(x)\,(d\cdot x)\bar U$ using the radial cutoff
$\chi$ from (5),
gives
$$
 \int_\Omega \chi J\cdot d
       =-\int_\Omega(d\cdot x) J\cdot\nabla\chi = O_n(A^n).
$$
The last estimate follows from (3). The incident wave alone has
current $d$. Expanding the other terms and using Young's inequality,
$$
    |J\cdot d-1|
     \le |w|+|\nabla w|+|w||\nabla w|
     \le \tfrac12+C(|w|^2+|\nabla w|^2).
$$
Integrate with $\chi$, taking $0\le\chi\le1$. Equations (3) and
(6) give $\int_\Omega\chi\le C_n(A^n+t A^{n-1})$.
Adding the inner ball proves (13).

We recall why $p\log_2 l\le C_n |K_l|$ in every dimension. Use
the [finite-list splitting argument](../../finite_list_short.tex#L384)
on the first pattern. At each split, some candidates have an
exposed patch as wall and the rest have fluid at the chosen point
of that patch. Follow a path of at least $\log_2 l$ splits to
a leaf $D_*$. The common exterior can only grow. As in the
[planar count](current-and-two-wave-lists.md), each step gives a
nonempty open region inside $K_l$ with zero traces for all $p$
waves of one candidate.

* When the common exterior grows from $O_0$ to $O_1$, take a
  component of $O_1\setminus\overline{O_0}$, nonempty by regular
  openness. Use the fields of $D_*$. They vanish on both frontiers
  by agreement with the candidates present at the respective steps.
  All such regions are disjoint and in the fluid of $D_*$.
* If the common exterior stays fixed, the retained candidates have
  a whole material component in common by the
  [shared wall lemma](../../finite_list_short.tex#L398).
  Its outer collar is connected, free for this finite retained
  family and meets the exposed side, so it lies in the unchanged
  common exterior. Choose a discarded candidate with fluid at the
  split point. Use a component of its fluid inside that material
  component next to the patch. Its fields vanish on the boundary
  by the native condition or equality in the collar. Such regions
  are in distinct material components of $D_*$, since a shared
  component cannot be selected again.

In each region we have $p$ independent Dirichlet eigenfunctions
at eigenvalue one. Independence follows by continuation to the
connected exterior of the candidate being used. A vanishing sum
would force the corresponding sum of incident exponentials to
decay along a ray where their projected frequencies are distinct,
which is impossible by averaging the squared modulus. The same
zero-trace truncation as above applies.

Zero extension over all regions gives a space of dimension
$N\ge p\log_2 l$ supported in $K_l$, with every nonzero element of
Rayleigh quotient one. For an orthonormal basis $v_j$, Bessel's
inequality gives $\sum_j|\widehat v_j(\xi)|^2\le |K_l|/(2\pi)^n$
in the unitary Fourier convention. The integral of the sum and
its integral weighted by $|\xi|^2$ both equal $N$ by Plancherel.
At least $N/2$ of the mass lies in $|\xi|\le\sqrt2$. Hence
$N\le C_n |K_l|$. Combining with (13) bounds all finite subfamilies,
so the list is finite and we can take the entire list. Restoring
length and volume units gives (2). $\square$

**What worked and what remains.** At a farthest point, the two
phase constraints together bound a holomorphic function on the
complex zeros of the measured fields. The quadratic term controls
the case where one linear term disappears. Integrating current
in the incident direction then saves a factor of $(t/A)^{n-1}$
over the volume of the enclosing ball. These arguments leave
room for a second wall inside that ball. Moreover, the two-phase
argument loses its boundary lower bound for identical directions.
The [algebra checks](check_two_phases.py) cover the determinant,
both choices of radii, and an explicit numerical choice of the
absolute constant in (11).
