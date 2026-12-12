# How many incident directions can two planar obstacles match?

Fix a true sound-soft obstacle $D\subset B_R(o)$ in the plane,
$k>0$, and **any** different competitor $D'$. Both have $C^2$
walls and connected exteriors. Their material may be disconnected.
Set $S=\max(1,kR)$.

**Theorem.** With an absolute constant $C$,

$$
 \#\{d\in S^1:u_D^\infty(\cdot,d)=u_{D'}^\infty(\cdot,d)\}
                         \le C S^2\log(2S).
 \tag{1}
$$

No bound on $D'$ is imposed. Any larger number of distinct
directions, all chosen before seeing the data, determines $D$
against every admissible competitor. Their minimum separation
does not enter the estimate. The constant is qualitative.

If $D$ is star-shaped about the interior point $o$, the bound
improves to $C S^2$. In that case the stronger $C S$ suffices
for competitors reaching beyond $C_0 S/k$ for a fixed sufficiently
large absolute $C_0$.

The new ingredient is to count zeros in **incidence** at a single
point of the competing wall. For a distant point we count the
zeros of the condition that the scattered field have modulus one.
This avoids counting the oscillations of the incident plane, whose
frequency as a function of incidence grows with the distance.
Closer in, we count zeros of the total field on a complex annulus
and use the growth of the incident plane there.

We use Jonathan Ma's
[quadratic bound on the angular orders, Appendix A](../../finite-list/one_wave_native.tex#L895)
from this repository. We specify below which real-incidence
estimates we use and how we adapt the argument to complex incidence.
The resulting bound uses only the size of the true obstacle.

## 1. The estimates at a point

Translate and rescale to $o=0$, $k=1$, removing the constant incident
phase. Use the parameter $\zeta\in\mathbb C^*$ and write

$$
 d(\zeta)=\left((\zeta+\zeta^{-1})/2,
                      (\zeta-\zeta^{-1})/(2i)\right),\qquad
 I_\zeta(x)=\exp(i d(\zeta)\cdot x).
$$

For $|\zeta|=1$ these are exactly the prescribed plane waves.
Write $w(x,\zeta)$ for the outgoing correction of $D$. For fixed
exterior $x$ it is holomorphic on $\mathbb C^*$ by the continuous
linear solution operator on the Dirichlet data and local interior
evaluation. Complex directions are used in the proof only.

Use the following choices of the two size parameters:

| True obstacle | $Q$ | $H$ |
|---|---|---|
| Arbitrary | $S^2$ | $S^2\log(2S)$ |
| Star-shaped about $0$ | $S$ | $S$ |

We will prove the following two estimates. The constants in
them are absolute, with $B$ taken sufficiently large.

* For $r=|x|\ge B S$ and $a\ge1$,
  $$
   \sup_{1/a\le|\zeta|\le a}|w(x,\zeta)|
                         \le \exp(C(H+Sa)).
   \tag{2}
  $$
* For $r\ge B Q$,
  $$
  \left(\int_0^{2\pi}|w(x,e^{it})|^2\,\frac{dt}{2\pi}\right)^{1/2}
               \le C\sqrt{Q/r}+1/8.
   \tag{3}
  $$

Here the average is over **incident** directions for one fixed
spatial point. We use (3) to prove a deterministic zero count.
There is no probabilistic qualification on the chosen directions.

### Real directions and the flux estimate

Write $w$ for real incidence in the expansion
$$
       w(r,\theta,e^{it})=\sum_{n\in\mathbb Z}
          b_n(t)H^{(1)}_{|n|}(r)e^{in\theta}.
$$

The angular estimate we use for arbitrary $D$, in a slightly
weaker form allowing one bound for all orders, is

$$
          |b_n(t)|\le \exp(C H)\frac{(C S)^{|n|}}{|n|!}.
 \tag{4}
$$

Indeed Appendix A of the cited proof takes $c=64S$,
$N=16\lceil c^2\rceil$. Before the last simplification it gives,
for $|n|>N$, the bound $D_0 c^{|n|}(1+s_0)/|n|!$, where
$s_0^2=\sum_n|b_n(t)|^2$ and $\log D_0=O(S^2\log(2S))$.
Its final flux estimate gives $1+s_0\le C S$. This also gives
(4) through order $N$ by increasing the constant in the exponential.

For the star-shaped case (2) follows directly by the
[exterior multiplier estimate](crossings-from-exterior-fields.md).
Indeed $|I_\zeta|+|\nabla I_\zeta|\le (1+2a)e^{C S a}$ in
$B_{4S}$. The proof with the radial cutoff and multiplier applies
to this entire incident field by dividing it by that bound.
The resulting local $H^1$ bound and the cutoff representation
outside $3S$ give a source of $L^1$ norm at most $e^{C S a}$
supported in $B_{3S}$. The real outgoing kernel for $r\ge 6S$
is bounded, proving (2). At real incidence the same source has
norm at most $C S$. Its far field is a fixed constant times
the integral against $e^{-i\hat x\cdot y}$. The angular Fourier
coefficients of this plane factor have modulus $|J_{|n|}(|y|)|$.
The power series gives
$|J_l(s)|\le (s/2)^l e^{s^2/(4(l+1))}/l!$ for $s\ge0$.
Use this for $l>S$ and $|J_l|\le1$ otherwise. The far-field
coefficients are fixed constant multiples of $b_n$ up to unit
phases, proving (4) also with $H=S$.

To obtain (3) choose $M=\lceil C_1 Q\rceil$. For all $r\ge2M$,

$$
       \sum_{|n|>M}|b_n(t) H_{|n|}^{(1)}(r)|\le1/8
 \tag{5}
$$

once $C_1$ is large enough. In fact the
[Hankel bounds (8)–(9)](unrestricted-planar-enclosure.md) give
$|H_l^{(1)}(r)|\le C r^{-1/2}(1+2l/r)^l$ for $r\ge2$,
and $C r^{-1/2}$ for $0\le l\le r/2$. Using $l!\ge(l/e)^l$,
each tail term is bounded by
$C r^{-1/2}\exp(C H)[C_2(S/l+S/r)]^l$.

For $l>M$ the bracket is at most $2 C_2 S/(C_1 Q)$.
In the general case the logarithm of its reciprocal is at least
$\log(2S)$ for large $C_1$, and in the star-shaped case it is
at least one. This absorbs the prefactor and sums to (5).

For the remaining modes, superpose the incident planes against
any density $g(t)$ of norm one in $L^2(dt/(2\pi))$. The resulting
regular coefficients multiplying $J_{|n|}(r)e^{in\theta}$ form
a vector $a$ of norm one by the plane expansion and Parseval.
The corresponding outgoing coefficients $b$ of the scattered
field satisfy
$$
               \|a/2+b\|_{\ell^2}=\|a/2\|_{\ell^2},
                    \qquad \|b\|_{\ell^2}\le1.
$$

This is Green's identity on a circle and the zero obstacle trace,
using the incoming and outgoing Hankel coefficients as in
[the mode flux calculation](unrestricted-planar-enclosure.md).
By Cauchy–Schwarz the value of the scattered sum through order $M$
is bounded by $C\sqrt{M/r}$. This bound for every density is the
$L^2$ bound of that sum in the incident angle by duality. Adding
(5) gives (3).

### Complex incidence for an arbitrary obstacle

It remains to prove (2) when $Q=S^2$. Denote the continued
coefficients by $b_n(\zeta)$, now with the complex parameter as
argument. First, uniformly in $n$,
$$
                |b_n(\zeta)|\le \exp(C(H+S a))
                 \qquad (1/a\le|\zeta|\le a).
 \tag{6}
$$

Indeed the real far field $F(\hat x,d)$ obeys
$F(\hat x,d)=F(-d,-\hat x)$ by sound-soft reciprocity. One direct
proof uses the bilinear Green bracket of the two total fields for
$d$ and $-\hat x$ on a large circle. The bracket is zero by the
boundary conditions. The plane-plane terms vanish by the interior
equation and the outgoing-outgoing terms by radiation. The two
cross terms are the far fields above with opposite signs and the
same normalization by the exterior Green formula. For observation
direction $-d(\zeta)$ and real incidence $-\hat x$, (4) makes the
far-field Fourier series absolutely convergent with sum bounded
by $\exp(C(H+Sa))$. The identity theorem gives this same bound
in the original incidence parameter for real observation directions.
Fourier extraction in observation proves (6).

Estimate (6) alone cannot be summed against large Hankel orders
at a finite radius. Here is the further step that restores the
factorial. We use the
[zero-trace construction and sign count of Appendix A](../../finite-list/one_wave_native.tex#L895)
with the **same real circle** of radius $c=64S$ and the same
$N=16\lceil c^2\rceil$. Take the entire incident wave $I_\zeta$
in place of the real plane and retain the scattered orders through
$N$. In the field $Z$ of that construction replace each higher
outgoing radial factor $H_l^{(1)}(r)$ by
$H_l^{(1)}(c)J_l(r)/J_l(c)$, $l=|n|$. Subtract $\chi Z$ from
the true total inside that circle, where $\chi$ changes from zero
to one on $2S\le r\le3S$. The difference vanishes on both the
obstacle and the circle. Put
$$
        E=\|(\Delta\chi)Z+2\nabla\chi\cdot\nabla Z\|_2
$$
and denote the derivative of the difference in the increasing
radial direction at $c$ by $q$.

The Wronskian, sign-domain and high-order absorption estimates in
that appendix give
$$
 \begin{aligned}
      q_n&=0 \quad (|n|\le N),\\
      b_n(\zeta)&=\frac{\pi c}{2i} J_{|n|}(c) q_n
                                              \quad (|n|>N),\\
      |q_n|&\le 2^{2\lceil c^2\rceil+|n|+4} E \quad (|n|>N),\\
      E&\le 2\|(\Delta\chi)Z_{\rm low}
                       +2\nabla\chi\cdot\nabla Z_{\rm low}\|_2 ,
 \end{aligned}
 \tag{7}
$$
where $Z_{\rm low}$ contains **all** of $I_\zeta$ and just the
retained scattered terms. To check applicability, the incident
term cancels identically on subtraction near the reporting circle,
so the low normal moments still vanish. The sign count applies
separately to the real and imaginary parts of the forced function
with zero trace, with arbitrary square-integrable forcing.
The bound on the high part of the forcing by $E/2$ uses only
the replaced radial factors, the derivative moments and the ratio
$3S/c$. No flux estimate for a growing plane is being made.

On the cutoff annulus the incident term and its first derivatives
cost at most $(1+2a)e^{C S a}$. The retained Hankel factors and
their derivatives cost at most $\exp(C H)$ by the order recurrence
through $N=O(S^2)$ at $r\ge2S$. Now (6) bounds the right side of
the last line of (7) by $\exp(C(H+Sa))$. Using the Bessel series
for orders above $N$, and increasing the constant for the retained
orders using (6), gives
$$
            |b_n(\zeta)|\le \exp(C(H+S a))
                                      \frac{(C S)^{|n|}}{|n|!}.
 \tag{8}
$$

Multiply (8) by the Hankel bound used in (5). Sum using
$(1+2l/r)^l\le 2^l+(4l/r)^l$ for $l\ge1$. The first series
costs at most $e^{C S}$, and the second is geometric for
$r\ge B S$ with sufficiently large $B$. This proves (2).

## 2. Counting zeros on the incidence circle

We use the following elementary bound. If a holomorphic function
$f$ near $1/T\le|\zeta|\le T$ has modulus at most $e^J$ there
and has $m$ distinct zeros on the unit circle, then for
$1\le t=|\zeta|\le T$ and $f(\zeta)\ne0$,
$$
 m\left(\log(1-1/T)+\frac{\log T+\log t}{2}
                      -\log(t+1)\right)\le J-\log|f(\zeta)|.
 \tag{9}
$$

In fact divide by the product of the $m$ linear factors.
On the two bounding circles each factor has modulus at least
$1-1/T$ and $T-1$, respectively. Apply the three-circles
inequality to the quotient, then multiply back using $t+1$.
For $T=4t$, $t\ge1$, the parenthesis equals
$\log((2t-1/2)/(t+1))$, which is positive for $t\ge2$.
At $t=1$ use $T=16$ to get a fixed positive lower bound.

Take a farthest point $x$ of $\overline{D'}$ with $r=|x|$.
First suppose $r\ge B_1 S$ for a sufficiently large absolute $B_1$.
For every matching direction the total field of $D$ vanishes at
$x$. Indeed the outward ray is in the unbounded common exterior
and the fields coincide there by Rellich's lemma.

**Far range $r\ge B_2 Q$.** Choose the absolute $B_2\ge B_1$
so large that (3) gives an $L^2$ norm at most $1/2$. Use
$$
 f(\zeta)=w(x,\zeta)\overline{w(x,1/\bar\zeta)}-1 .
$$
It is holomorphic on $\mathbb C^*$ and vanishes at every matching
real direction. At some unit parameter $|f|\ge3/4$ by (3). Its
upper bound on the annulus with $T=16$ has logarithm at most
$C H$ by (2). Formula (9) gives $m\le C H$ independently of
how large $r$ is.

**Intermediate range $B_1 S\le r<B_2 Q$.** Rotate so $x=(r,0)$.
Now use $f(\zeta)=I_\zeta(x)+w(x,\zeta)$. Take
$t=\max(2,A H/r)$ where $A$ is a sufficiently large absolute
constant. At $\zeta=-it$ the incident modulus is
$\exp(r(t-1/t)/2)\ge\exp(3rt/8)$. By (2) the logarithm of
the scattered modulus is at most
$$
                    C(H+St)\le C(1/A+1/B_1)rt .
$$
Choose $A,B_1$ large enough, before fixing $B_2$, that this
coefficient is below $1/8$. Thus $|f(-it)|\ge1$.
On $1/(4t)\le|\zeta|\le4t$ the logarithm of the upper bound
is $O(H+rt)=O(H)$ since $r\le B_2 Q$ and $Q\le C H$.
Apply (9) with $T=4t$. Again $m\le C H$. This proves in
particular the stronger exterior claim in the star-shaped case.

**Near range $r<B_1 S$.** Both obstacles are enclosed by a disk
of radius $B_1 S$. The
[Dirichlet counting argument](unrestricted-planar-enclosure.md)
now gives $m\le C S^2$. In detail, choose a nonempty connected
region of disagreement in the exterior of one obstacle outside
the closure of the unbounded common exterior. Such a region
exists by an open material difference. The $m$ total fields on
this side restrict to Dirichlet eigenfunctions there at one.
They have zero trace by continuity and truncation, and are
complex linearly independent since a relation would continue
to infinity, forcing a sum of distinct planes to decay there.
Extension by zero to the enclosing square gives an $m$-dimensional
space of Rayleigh quotient one. The square has at most
$C S^2$ eigenvalues at or below one by separation of variables.

All three arguments apply to arbitrary finite subsets of the
matching directions. This proves (1) and its star-shaped version.
$\square$

**What worked and what remains.** The choice of function to count
is important. At very large radii the incident plane would give
a complex growth estimate proportional to the distance. The
modulus test removes it, and the flux estimate rules out identical
vanishing of the test. At intermediate radii the incident growth
provides the necessary lower bound instead. This gives a uniform
number of nonadaptive waves from a one-sided size constraint,
but the count does not exclude two exceptional directions.
