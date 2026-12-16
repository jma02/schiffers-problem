# A radius bound from one prescribed incident wave

Let $D$ be a bounded sound-soft obstacle in $B_R(o)\subset\mathbb R^n$,
$n\ge2$, and fix $k>0$. Obstacles have $C^2$ boundary and connected
exterior. Their material may have any finite number of components.
Set $S=\max(1,kR)$ and use either of the following scales.
$$
 A=\begin{cases}
     S &\text{if $D$ is star-shaped about $o\in D$, in any dimension,}\\
     S^2 &\text{for arbitrary $D$ in the plane.}
    \end{cases}
$$

**Theorem 1.** If $H$ gives the same full complex far-field pattern
as $D$ at **one** prescribed direction $d$, then
$$
                   k\sup_{x\in H}|x-o|\le C_n A.                  \tag{1}
$$
There is no assumption on the size or shape of $H$ beyond
admissibility. In particular the constant for two prescribed waves
is uniform as the directions merge. The bound controls the forward
distance as well as the width perpendicular to $d$.

**Corollary 2.** Prescribe any $p\ge1$ distinct incident directions
at the same $k$. Let $L$ count all obstacles, including $D$, giving
these same $p$ patterns. Then
$$
                         p\log_2 L\le C_n' A^n.                   \tag{2}
$$
In particular the estimate $C S^4$ on the right in the plane works
even if common exteriors are disconnected, the competitors have
many components and the incident directions are arbitrarily close.
The result does not assert $L=1$ for $p=2$.

The main estimate is a statement about zeros of the field of $D$.
It improves the [logarithmic distance bound](quantitative-forward-tip.md)
and the single-direction case of the
[forward-ray argument](forward-ray-enclosure.md). It also removes
the separation factor from the [two-phase estimate](two-phases-confine-the-whole-list.md).
The proof below uses one phase. In parabolic coordinates a common
zero of the field and its complex conjugate can be followed to a
larger longitudinal coordinate, with a summable bound on how far
the **square** of the other coordinate moves. Decay then rules out
the initial zero arc. This is an exact change of variables.

## 1. A source estimate and the initial arc

Translate and scale by $x\mapsto k(x-o)$ and remove the constant
incident phase at $o$. Write $U=e^{id\cdot x}+w$ for the total
field of the reference obstacle. We use the following single input.
Outside $B_{C_0 A}$ the outgoing part $w$ is a convolution of the
outgoing fundamental solution at wavenumber one with a source $f$
satisfying
$$
          \operatorname{supp}f\subset B_{C_0 A},\qquad
                         \|f\|_1\le C_0 A^{n-1}.                  \tag{3}
$$
Here $C_0$ depends only on $n$. For the scales stated in the theorem
see [Section 1, equations (3)–(5) of the two-phase estimate](two-phases-confine-the-whole-list.md).
The planar estimate for general obstacles uses
[Jonathan Ma's angular order bound](../../finite-list/one_wave_native.tex#L895).
More generally, (1) holds in every dimension for any $A\ge S$
satisfying (3), with the constant allowed to depend on $C_0$.
For example it suffices that
$$
             \int_{2A<|x|<4A} (|w|^2+|\nabla w|^2)\,dx\le A^n.
$$
Indeed cut $w$ off from zero to one between $2A$ and $3A$ and
apply $-(\Delta+1)$. The source contains one or two derivatives
of the cutoff, yielding (3) by Cauchy–Schwarz. The outgoing
representation follows by uniqueness. For (2) a source estimate
for just the first incident direction suffices.

Let $T=\max_{\overline H}|x|$ in the scaled coordinates, attained
at $x_*$. Suppose $T>C_* A$ for a sufficiently large constant $C_*$
depending only on $n,C_0$. Near $x_*$ the local fluid side of $H$
meets $|x|>T$, is connected and misses $D$ after shrinking the
neighborhood. By Rellich's lemma and continuity, $U$ vanishes on
a wall patch through $x_*$.

Take the real two-plane through zero spanned by $d$ and $x_*$,
using any plane containing $d$ if these are parallel. Complete $d$
to an orthonormal basis $d,e$ of that plane with $e\cdot x_*\ge0$.
Since the normal $x_*/T$ belongs to the plane, the patch cuts it
in a regular real arc. We now work only in this plane.

## 2. Bounds for two holomorphic functions

Use the complex coordinates $\xi,\eta$ and the bilinear dot product.
Put
$$
 x=\frac{\xi^2-\eta^2}{2}d+\xi\eta e,\qquad
 r=\frac{\xi^2+\eta^2}{2},\qquad x\cdot x=r^2,\qquad
                             r-d\cdot x=\eta^2.                  \tag{4}
$$
At the initial point take
$$
 \xi_0=\sqrt{T+d\cdot x_*},\qquad \eta_0=\sqrt{T-d\cdot x_*},
 \qquad B_0=\eta_0^2,\qquad P_*=\sqrt T .
$$
Both square roots here are nonnegative. The Jacobian determinant
in the plane is $\xi^2+\eta^2=2T$ at the point, including either
axis. Thus the real zero arc persists in these coordinates.

For any real $a\ge\xi_0$, put $P=\max(P_*,a)$ and use the closed set
$$
     |\xi-a|\le P/8,\qquad |\eta^2-B_0|\le T/4.                   \tag{5}
$$
The second condition can give two components. We use the entire
set. Uniformly on (5),
$$
 \Re r\ge c P^2,\qquad |r|+|x|\le C P^2,\qquad
                     |x/r-d|\le C P_*/P.                         \tag{6}
$$
Here and below the norm of a complex vector is Hermitian.
Indeed $a^2+B_0\ge P^2$ since $a\ge\xi_0$ and
$\xi_0^2+B_0=2T$. The change in $\xi^2$ from $a^2$ is at most
$17P^2/64$, and the allowance for $\eta^2$ is at most $P^2/4$.
Use $|\eta|\le3P_*/2$ and $x-rd=-\eta^2 d+\xi\eta e$ for the
other estimates.

The function $W=e^{-ir} w(x)$ is holomorphic on neighborhoods
of these sets, with a consistent choice on overlaps. In fact for
each point $y$ of the source use the complex distance
$$
  r_y=r\left(1-\frac{2x\cdot y}{r^2}+\frac{|y|^2}{r^2}\right)^{1/2}
      =r-\frac{x}{r}\cdot y+O(A^2/P^2).                          \tag{7}
$$
The root is near one, since $A/P^2\le A/T$ is small. This is one
formula on every set. The distances stay in a fixed sector about
the positive real axis with modulus comparable to $P^2$.
In particular $d\cdot y$ is real, so by (6)
$$
           |\Im(r_y-r)|\le C\left(A P_*/P+A^2/P^2\right)
                          \le C' A P_*/P .
$$
The kernel is a dimensional constant times
$r_y^{-(n-2)/2} H^{(1)}_{(n-2)/2}(r_y)$. The
[Hankel expansion](https://dlmf.nist.gov/10.17.E5) on this sector,
(3) and (7) yield
$$
                 |W|\le C (A/P)^{n-1} e^{C A P_*/P}.             \tag{8}
$$
The same bound holds for
$W^\#(\xi,\eta)=\overline{W(\bar\xi,\bar\eta)}$ by conjugation
invariance of (5).

Consider the common zeros of
$$
                   e^{-i\eta^2}+W,\qquad e^{i\eta^2}+W^\#.         \tag{9}
$$
The initial point is a nonisolated common zero by the real arc.
At every common zero in (5),
$$
                        |\Im\eta^2|\le E(P),\qquad
                    E(P)=C_1\, A P_*/P .                         \tag{10}
$$
Indeed the larger incident modulus is $\exp(|\Im\eta^2|)$.
The positive part of $\log(C(A/P)^{n-1})$ is at most $C' A/P$,
and $P_*\ge1$. Choose $C_1$ once for all the sets.

## 3. A step on the common zeros

Suppose $(\xi_*,\eta_*)$ is a nonisolated common zero with
$$
 a=\Re\xi_*\ge\xi_0,\qquad |\Im\xi_*|\le P/32,\qquad
      |\eta_*^2-B_0|\le T/8,\qquad P=\max(P_*,a).
$$
There is another nonisolated common zero $(\xi',\eta')$ in (5)
such that
$$
 \Re\xi'\ge a+3P/32,\qquad |\Im\xi'|\le P/32,\qquad
             |(\eta')^2-\eta_*^2|\le 100 E(P).                   \tag{11}
$$
In this assertion $C_*$ need only be sufficiently large that
$100 E(P)<T/8$, in addition to the preceding kernel requirements.

To see this, put $z=8(\xi-a)/P$, $\rho=999/1000$ and
$$
        h(z)=\Re\frac{1+\rho z}{1-\rho z}-\frac14 .
$$
On the closed unit disk $h<2000$. It is at least $3/5-1/4$
on $|z|\le1/4$. On $|z|=1$ it is nonpositive except possibly
where $|z-1|<1/4$, since the real part before subtracting $1/4$
is $(1-\rho^2)/|1-\rho z|^2$.

Write $b=\Re\eta_*^2$ and $E=E(P)$. Minimize on the nonisolated
common zeros in (5) the real part of a holomorphic function
$$
             Q=\Re\big((\eta^2-b)^2\big)+E^2-4 E^2 h(z).
$$
It is strictly negative at the starting point. On the common
zeros, (10) gives
$$
                 Q\ge(\Re\eta^2-b)^2-4 E^2 h(z).                \tag{12}
$$
In particular $Q<0$ requires $h(z)>0$ and
$|\Re\eta^2-b|<90 E$. It follows from (10) that
$|\eta^2-\eta_*^2|<92 E$. Thus $Q$ cannot be negative where
$|\eta^2-B_0|=T/4$.

Some boundary point of (5) in the nonisolated common zeros must
have $Q<0$. Indeed that set of zeros is compact when restricted
to (5), with nonisolation taken in an open neighborhood. If the
boundary values are nonnegative, subtract
$\epsilon(|\xi|^2+|\eta|^2)$ for sufficiently small $\epsilon>0$
to force an interior minimum. Through the minimum passes a
nonconstant holomorphic disk in the common zeros. On a small
parameter circle the average of $Q$ equals its central value,
while the average of the squared norm is strictly larger,
contradicting minimality.

For detail on the disk, if one germ is nonzero, choose local
linear coordinates so its zeros are given by a Weierstrass
polynomial in the second variable. Remove repeated factors over
the meromorphic germs of the first variable. On a sufficiently
small punctured disk of that variable the discriminant is nonzero
and the roots continue up to permutation. After a finite power
substitution they are single valued, and extend by boundedness.
A sequence of other common zeros approaches the center on one
of these finitely many parametrizations, so the other equation
vanishes on it by the identity theorem. If both germs vanish
identically any small line disk works. Every point of the
nonconstant disk is nonisolated. This argument also covers
branch points and crossings.

Consequently a negative boundary point has $|z|=1$ and
$|z-1|<1/4$. This proves (11). The use of $\eta^2$ in both
(5) and (12) avoids dividing by $\eta$ near the forward axis.

## 4. Iteration, decay and the list bound

Start at $(\xi_0,\eta_0)$ and perform (11) repeatedly, writing
$a_j=\Re\xi_j$, $P_j=\max(P_*,a_j)$. While $a_j<P_*$ each
increment is at least $3P_*/32$, so there are at most eleven
such steps. After that $a_j$ grows by a factor of at least
$35/32$ per step. Hence every partial sum satisfies
$$
                  \sum_j P_*/P_j\le 11+35/3<23 .
$$
The sum of all the bounds on the last displacement in (11)
is at most $2300 C_1 A$. Choose $C_*$ large enough that this is
less than $T/8$. Inductively every starting point satisfies the
three hypotheses of the step, since $P_j$ is nondecreasing.
The boxes can therefore be used at arbitrarily large $P$.
But (8) tends to zero as $P\to\infty$ at fixed $A,T$, whereas
at each common zero at least one of $|W|,|W^\#|$ is at least one.
This contradiction proves (1). $\square$

For (2) take any finite subfamily of $l$ matches including $D$.
In the scaled variables all lie inside the same ball $B_{C_n A}$
by (1) for just the first wave. The complement $K_l$ of their
unbounded common exterior also lies in the closed ball.
The [comparison tree and Fourier count in Section 3](two-phases-confine-the-whole-list.md#3-counting-matches-by-integrating-the-current)
give $p\log_2 l\le C_n |K_l|$. In brief, the splitting argument
provides at least $\log_2 l$ disjoint nonempty open regions in
$K_l$, each carrying $p$ independent Dirichlet eigenfunctions
at eigenvalue one. Their zero extensions and Bessel's inequality
give volume at least $c_n p$ per region. This part of that
argument works also for $p=1$, since it uses only the first
pattern for splitting and the $p$ fields for the eigenfunctions.
Now $|K_l|\le C_n' A^n$. Taking arbitrary finite subfamilies
proves (2). $\square$

**What worked.** A wall arc gives a nonisolated simultaneous zero.
A harmonic function on a disk singles out a prescribed exit arc.
The changes of $\eta^2$ allowed by the field estimate on successive
disks form a summable series, even for an initial point exactly
on the incident axis. The [finite checks](check_enclosure_steps.py)
verify the constants in the steps and the coordinate identities.

**Where this stops.** These bounds restrict the location and count
of possible competitors. They still allow two strictly nested
obstacles inside the same ball and do not prove the two-wave
implication there.
