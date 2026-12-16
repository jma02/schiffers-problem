# A logarithmic improvement in the forward distance bound

Consider a planar sound-soft obstacle $D$ contained in $B_R(o)$, with
$C^2$ boundary and connected exterior. Let $H$ be any other obstacle
of the same class giving the same complete complex far-field pattern
for one prescribed plane wave at $k>0$. Allow disconnected material.
Put
$$
 S=\max(1,kR),\qquad
 A=\begin{cases}
 S &\text{if $D$ is star-shaped about $o\in D$,}\\
 S^2 &\text{in general.}
 \end{cases}
$$

**Theorem.** With an absolute constant $C$,
$$
        k\sup_{x\in H}|x-o|\le C\,\frac{A^2}{\log(2+A)}.             \tag{1}
$$
In particular, for two distinct prescribed directions of separation
$\delta=|d_1-d_2|$ the right side can be replaced by
$$
              C A\min\{A/\log(2+A),1/\delta\}.
$$
The second entry comes from the [two-phase estimate](two-phases-confine-the-whole-list.md).
The first is uniform even when the two directions approach each other.

The [qualitative argument](below-the-forward-length-scale.md)
excludes a fixed fraction of the forward length scale by taking a
limit of analytic functions. We give a finite-scale proof. An exact
wall through a farthest point would force two common roots on a
transverse slice. We find a slice with at most one by estimating the
full Helmholtz equation. The slice may be exponentially close to the
tip. We need no lower bound on the length of the visible wall.

## 1. Scaling at a farthest point

Translate, scale and remove a constant phase so that $o=0$, $k=1$
and the reference field is $U=e^{id\cdot x}+w$, with $w$ outgoing.
Denote the farthest radius of $H$ by $T$ and take a farthest point
$T\theta$. By [Section 1 of the count along rays](counting-chambers-along-rays.md)
the field $w$ outside $B_{C_0 A}$ has an outgoing volume source
representation with support in $B_{C_0 A}$ and source $L^1$ norm at
most $C_0 A$. We use only this estimate on the reference scatterer.

We may assume $A$ sufficiently large and $T\ge A^{3/2}$. In fact
$T\le C A^2$ follows at once from $|w(T\theta)|=1$ and the
$O(A/\sqrt T)$ estimate when $T>2 C_0 A$. At any supporting point
$x$ of $H$ with outer normal $n$ and $n\cdot x>C_0 A$, the field
$U$ vanishes on a wall arc through $x$. The supporting half-plane
on the fluid side is in the unbounded common exterior, and the
local fluid side is connected. Rellich's lemma and continuity give
the assertion. In particular the tangential derivative is zero.

For $r=|x|\ge 2C_0 A$, $\theta_x=x/r$, the source representation gives
$$
             |\nabla w-i\theta_x w|\le C A^2/r^{3/2}.               \tag{2}
$$
Indeed the radial derivative of the Hankel kernel minus $i$ times
the kernel is $O(r^{-3/2})$, and the unit vector from any source
point differs from $\theta_x$ by $O(A/r)$. This uses the
[fixed-order Hankel expansions](https://dlmf.nist.gov/10.17.E5)
at orders zero and one. At a supporting point as above with unit
tangent $v$ this gives
$$
                 |(d-\theta_x)\cdot v|\le C A^2/r^{3/2}.
$$

For clarity, along every sequence $A\to\infty$, $T\ge A^{3/2}$,
the maximum absolute transverse coordinate of $H$ relative to $d$
is $o(T)$. Otherwise support in one of the two transverse directions
gives $r\ge cT$, $v=d$ and $d\cdot\theta_x\to1$, a contradiction.
Thus at the farthest point $\theta$ approaches either $d$ or $-d$.
The second possibility is excluded by supporting in direction
$(-d+d^\perp)/\sqrt2$, where $d^\perp$ is a unit perpendicular.
The support is at least $T/2$, the radial direction there approaches
$-d$ by the transverse bound, and the tangential estimate fails.
We conclude that $c=d\cdot\theta>0$ for all sufficiently large $A$.

Choose a unit vector $e\perp\theta$ and set
$$
 M=\max(1,A^2/T),\qquad B=\sqrt T\,d\cdot e,\qquad L=T(1-c).
$$
Then $|B|\le CM$ by (2) and $L=B^2/(1+c)\le C M^2$. In coordinates
$x=T(1+z)\theta+\sqrt T\,y e$ set
$$
 F(y,z)=e^{-icT-iTz}U(x)=e^{iBy-iLz}+W(y,z).
$$
The function $W$ is holomorphic in a fixed bidisk
$|y|,|z|<r_0$ and
$$
 |W|\le e^{CM},\qquad
 F_{yy}+2i F_z+T^{-1}F_{zz}=0,\qquad F(0,0)=F_y(0,0)=0.            \tag{3}
$$
Indeed the complex distance to a source $p$ is
$T(1+z)-p\cdot\theta+O(1+A^2/T)$ there, by expanding the square
root in the transverse displacement. The Hankel expansion in a fixed
sector and the source norm give the bound. The equation follows by
substitution. The real zero arc has tangent parallel to the $y$ axis.

## 2. A lower bound on a Taylor coefficient

We prove that for some integer $b\le C M$,
$$
                 |[z^b]F(0,z)|\ge e^{-CM}.                       \tag{4}
$$
All constants in this proof are absolute and may increase. If
$L>C_1 M$, choose $b=\lceil M\rceil$. The incident coefficient
has modulus $L^b/b!\ge (L/b)^b$, whereas the scattered coefficient
is bounded by $e^{CM}(2/r_0)^b$. A sufficiently large $C_1$ suffices.

Suppose $L\le C_1 M$. Write $g^\#(\xi)=\overline{g(\bar\xi)}$
and similarly in two variables. On the ray define
$$
 a=A^2/T,\qquad
 b_0(\xi)=e^{-ir}w(r\theta),\qquad r=A^2/\xi .
$$
As in [the ray estimate](counting-chambers-along-rays.md),
$|b_0(\xi)|\le C|\xi|^{1/2}e^{C|\xi|}$ for
$0<|\xi|<c_* A$, $|\arg\xi|\le3\pi/4$. This follows by writing
the distance to $p$ as $r-p\cdot\theta+O(A^2/|r|)$ with real
$p\cdot\theta$. In particular $a\ge c_2>0$ since $|b_0(a)|=1$.

Here is a quantitative lower bound on a whole disk's supremum.
Put $R_1=a^{2/3}$ and
$$
 f(\zeta)=(1-b_0 b_0^\#)(\zeta^{3/2})
 \quad (\Re\zeta>0,\ |\zeta|<4R_1).
$$
The sector bound applies because $8a\le 8\sqrt A$.
It gives $\log |f|\le C|\zeta|^{3/2}$ and $|f(u)|\ge1/2$ at
one fixed small $u>0$ with $u\le R_1/4$. A nonnegative harmonic
majorant of the upper bound is
$$
 H_0=C_3\sqrt{R_1}\Re\zeta-C_4\Re(\zeta^{3/2}).
$$
First take $C_4$ large near the imaginary axis, say
$5\pi/12\le|\arg\zeta|\le\pi/2$, then $C_3$ large on the rest.
Remove the disk $|\zeta-R_1|\le\eta R_1$ for a small fixed $\eta>0$.
The function
$$
 P=\log\left|\frac{\zeta+R_1}{\zeta-R_1}\right|
   -\log\left|\frac{\zeta+16R_1}{\zeta-16R_1}\right|
$$
is harmonic on the remaining domain, zero on the original boundary,
bounded above by $C_\eta$ on the new circle and at least $c u/R_1$
at $u$ by the logarithm series. If $\log|f|\le-h$ on the removed
disk with $h>0$, compare $\log|f|$ with $H_0-hP/C_\eta$.
Evaluation at $u$ gives $h\le C_\eta(R_1^{3/2}+R_1)\le C'_\eta M$.

Choose $\eta$ so that $z=a/\zeta^{3/2}-1$ lies in $|z|<r_0/8$
on the removed disk. There $f=1-W(0,z)W^\#(0,z)$.
Since the incident term times its reflection is one and both are
bounded by $e^{CM}$ there, $\sup_{|z|\le r_0/8}|F(0,z)|\ge e^{-CM}$
after increasing $C$. On $|z|\le r_0/2$ the upper bound is $e^{CM}$.
Truncating by Cauchy's estimate at degree $\lceil C_5 M\rceil$
with sufficiently large $C_5$ proves (4), taking $r_0<1$.

## 3. Keeping the longitudinal second derivative

Choose $N=\lceil C_6 M\rceil\ge 4$ so the index in (4) has
$2b\le N/2$. We show that $T\le e^{C N}$. Suppose instead that
$\log T>K N$, where the absolute constant $K$ can be chosen
sufficiently large in the estimates below. The other constants
are independent of $K$.

Write $v_{a,b}=\partial_y^a\partial_z^b F(0,0)$, $c_j=v_{j,0}/j!$
and give the derivative $v_{a,b}$ weight $j=a+2b$. Here $a,b$ are
integer indices. By (3) and the incident exponential,
$$
 \begin{aligned}
 |v_{a,b}|&\le e^{CN\log N} &&(j\le 2N+2),\\
 |[y^a z^b]F|&\le e^{CN}(CN)^j &&(j\ge0),\\
 v_{a,b}&=\tfrac i2(v_{a+2,b-1}+T^{-1}v_{a,b+1}) &&(b>0).
 \end{aligned}                                                    \tag{5}
$$
Iterate the last identity, stopping when the second index is zero
or the weight exceeds a chosen cutoff. A step increasing the second
index raises the weight by two and costs a factor $T^{-1}$.
A path with $q$ increases ending at second index zero has $b+q$
decreases and ends at $v_{j+2q,0}$. For cutoff at most $2N$
the number of paths is at most $e^{CN}$ since each has length
at most $4N+4$. With cutoff $N$ and the derivative of (4), the
paths stopped above cutoff contribute at most
$e^{CN\log N}T^{-N/4}$ since they require more than $N/4$ increases.
Thus (4), (5) and $c_0=c_1=0$ give
$$
        \max_{2\le j\le N}|c_j|\ge e^{-CN\log N}.                  \tag{6}
$$

Define
$$
 H_j(u,s)=\sum_{a+2b=j}\frac{j!}{a!\,b!}(is/2)^b u^a,\qquad
 P_j=H_j/\sqrt{j!},\qquad
 D_j(t)=|c_j|\sqrt{j!}\,t^j,\quad D(t)=\max_{2\le j\le2N}D_j(t).
$$
For $0<t\le N^{-C_7}$ and $Tt^2\ge4N$ we claim that for
$|u|\le4\sqrt{2N}$, $|s|\le1$,
$$
 \left|F(tu,t^2s)-\sum_{j=2}^{2N} c_j t^j H_j(u,s)\right|
 \le e^{CN}\frac{D(t)}{T t^2}+e^{CN\log N} t^{2N}.               \tag{7}
$$
Here $C_7$ may be increased without changing the constants on the
right. Indeed the Taylor tail of weight $>2N$ obeys the second
bound by the second line of (5) and a geometric sum. For the
other terms iterate (5) with cutoff $2N$. A path stopped above
the cutoff has $j+2q>2N$ and $t^j T^{-q}\le t^{2N}$.
The first line of (5) bounds all such terms by the second
bound in (7), also paying for powers of $u$ and the path count.

Among paths ending at second index zero, those with $q=0$ give
exactly the displayed sum in (7). For $q\ge1$ the contribution
for a given $a,b$ per path is at most
$$
 D(t)(Tt^2)^{-q}
      \frac{\sqrt{(j+2q)!}\, |u|^a}{a!\,b!\,2^b}
 \le D(t)\left(\frac{2N}{Tt^2}\right)^q
      \frac{\sqrt{j!}\, |u|^a}{a!\,b!\,2^b}.
$$
The last factor is at most $e^{CN}$ since $\sqrt{j!}\le(2N)^{j/2}$
and the resulting terms sum to $\exp(\sqrt{2N}|u|+N)$ over
$a,b\ge0$. This gives (7), absorbing path and index counts.
The normalization by $\sqrt{j!}$ avoids a loss $e^{CN\log N}$
in the **first** error of (7).

## 4. Separating roots on one slice

We record uniform bounds on the polynomials needed to use (7).
For $m\ge2$ consider the following tests.

* On $|u|=4\sqrt m$ take all complex $|s|\le1$.
* At $s=1$ take the circles of radius $\eta_0/\sqrt m$
  around each zero of $H_m(u,1)$, with a sufficiently small
  absolute $\eta_0>0$.

There is an absolute $C_8>1$ such that on these tests
$$
      |P_m|\ge e^{-C_8m},\qquad
      |P_j|\le C_8^{|j-m|}|P_m|\quad(j\ge0).                      \tag{8}
$$
The small disks are disjoint, and the only disk that can meet
a conjugate disk is the one centered at zero for odd $m$.

Here are details. At $s=1$ the roots are those of the monic
probabilists' Hermite polynomial $\mathrm{He}_m$ rotated by
$e^{-i\pi/4}$, by comparing the generating functions
$\exp(uz+is z^2/2)$ and $\exp(uz-z^2/2)$.
The real roots of $\mathrm{He}_m$ are simple and have modulus
at most $2\sqrt m$. Indeed its three term recurrence identifies
it as the characteristic polynomial of the real symmetric
tridiagonal matrix of size $m$ with zero diagonal and off-diagonal
entries $\sqrt1,\ldots,\sqrt{m-1}$. An eigenvector is determined
by its first entry and the row sums give the bound. The function
$e^{-x^2/4}\mathrm{He}_m(x)$ solves
$$
            h''+(m+1/2-x^2/4)h=0.
$$
Integration between consecutive zeros and the Dirichlet inequality
give spacing at least $\pi/\sqrt{m+1/2}$. Symmetry gives the disk
claims since the conjugate root line is perpendicular to the first.
For other $s$ the roots are multiplied by a square root of $s$,
including the collapsed case $s=0$.

On the outer circle all distances to the roots are at least
$2\sqrt m$. On a small circle, after arranging distances in
increasing order, the $l$-th distance is at least $c l/\sqrt m$
by spacing, including $l=1$ by the chosen radius. Multiplying
distances and using $m!\ge(m/e)^m$ proves the lower bound in (8).

For the ratios first bound $|H_m'/H_m|\le C\sqrt m$ where the
prime differentiates in $u$. The outer circle follows by summing
reciprocals of distances. At a simple root $\alpha$ for $s=1$,
$$
          \sum_{\beta\ne\alpha}\frac1{\alpha-\beta}
            =\frac{H_m''(\alpha,1)}{2H_m'(\alpha,1)},\qquad
                iH_m''+uH_m'-mH_m=0 .
$$
Thus this sum has modulus $\le\sqrt m$. Moving to the small
circle changes the sum by at most
$C m^{-1/2}\sum_{\beta\ne\alpha}|\alpha-\beta|^{-2}\le C'\sqrt m$.
The omitted term also costs $O(\sqrt m)$. This proves the asserted
bound, so $|P_{m-1}/P_m|\le C$ by $H_m'=mH_{m-1}$.
The recurrence $H_{j+1}=uH_j+isjH_{j-1}$ now gives the upward
bound in (8), dividing by $\sqrt{(j+1)!}$ at each step.
For the downward bound on the outer circle use
$H_{m-l}=H_m^{(l)}(m-l)!/m!$. The ratio to $H_m$ is an average
of products of $l$ reciprocals and so has modulus at most
$(2\sqrt m)^{-l}$. On the small circles use $|s|=1$ to run
the recurrence backwards. Each step from $P_{j+1},P_j$ to
$P_{j-1}$ costs at most $C\sqrt{m/j}$ times the larger modulus.
The product of the last $l$ such factors is at most $(C')^l$,
since the geometric mean of the $l$ largest integers in
$1,\ldots,m$ is at least $m/e$. This also holds up to a fixed
factor per step if starting at $m-1$, by the same argument
with $m-1$. This proves (8).

We can now select $t$ so that for one $m$,
$$
 N^{-C_7} e^{-C_9 N}\le t\le N^{-C_7},\qquad
 D_j(t)\le (10 C_8)^{-|j-m|}D_m(t) \quad(2\le j\le2N).            \tag{9}
$$
In the variable $\log t$ the upper envelope of the logarithms
of the nonzero terms consists of at most $2N$ linear pieces
with slopes in increasing order. Choose $C_9$ large enough
to leave a point at distance at least $\log(10C_8)$ from
every breakpoint and the two interval ends. Comparing the
other lines at the left or right end of that neighborhood
proves (9). The envelope is nonempty by (6).

Choose $C_7$ sufficiently large, then $K$ sufficiently large.
For $t$ as in (9), $Tt^2\ge4N$ and the two errors in (7) together
are less than $D(t)e^{-2C_8 N}/4$. Indeed $D(t)\ge e^{-CN\log N}t^N$
by (6), so the ratio from the second term is at most
$e^{CN\log N}t^N$. For the first ratio use
$\log(Tt^2)\ge K N-2C_9 N-2C_7\log N$.
By (8) and (9) the sum of the nondominant polynomial terms is
at most $2\sum_{l\ge1}10^{-l}=2/9$ times the dominant modulus
on every test. Thus Rouché's theorem gives the following facts.

1. For every $|s|\le1$, $F(tu,t^2s)$ has exactly $m$ roots
   counted with multiplicity in $|u|<4\sqrt m$ and none on
   its boundary. The same holds for $F^\#$.
2. At $s=1$ each small disk contains just one of these roots
   for $F$, and the conjugate disks have the same property for
   $F^\#$. There is at most one common root, counted with
   multiplicity.

## 5. The wall forces two roots

For completeness, on a neighborhood of $|s|\le1$ encode the
roots in the outer circle for each function by a monic polynomial
in $u$ of degree $m$. Its coefficients are holomorphic in $s$,
by contour integration of the logarithmic derivative times powers
of $u$ and Newton's identities. For the second function use
$F^\#(tu,t^2s)$, so on real slices the roots are conjugates.

The common degree over the field of meromorphic functions of
$s$ is at most one. Indeed it is the nullity of the Sylvester
matrix of the two polynomials, and a nonzero minor at $s=1$
stays nonzero over this field. Outside a discrete exceptional
set the specialized nullity equals the generic one. A real
zero arc through the origin tangent to the $u$ axis cannot
be contained locally in $s=0$ since that slice has only finitely
many roots. Thus there are common roots on a continuum of real
slices. The common degree must be one, and the unique common
root outside a discrete set is a meromorphic function $u=g(s)$
by the monic greatest common divisor. It is bounded by $4\sqrt m$,
so it extends holomorphically across zero. Along arc points
tending to the origin with nonexceptional $s$, one has
$g(0)=0$ and $u=O(|s|)$. The horizontal tangent gives
$s=o(|u|)$, a contradiction. Fixed nonzero scalings preserve
that tangent, however small the arc.

This proves $\log T\le K N\le C M$. In the range
$T\ge A^{3/2}$, $\log T\ge(3/2)\log A$, so for large $A$
we have $M=A^2/T$ and (1) follows. The omitted bounded range
and smaller $T$ are covered by increasing the constant. $\square$

**What worked.** Removing the axial phase makes the correction to
the parabolic equation explicit. Tracking how many times each
derivative uses that correction, and comparing consecutive
normalized Hermite polynomials, permits a slice at scale
$e^{-O(M)}$. The absolute Taylor error alone would lose that scale.
The [finite checks](check_forward_tip.py) test the recurrence,
the scale selection and the common-root argument.

**Where this stops.** This excludes a distant part of the region
where competitors were previously possible. The proof gives no
universal linear bound in $A$ and does not exclude distinct nearby
nested walls. The estimate uses only the original prescribed illumination.
