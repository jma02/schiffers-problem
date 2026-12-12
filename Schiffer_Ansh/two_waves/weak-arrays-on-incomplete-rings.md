# A two-wave obstruction for weak arrays on incomplete rings

This tests a construction in which one prepares two circular waves,
then adds common exterior scatterers and varies both central walls.
The [earlier first variation](plane-wave-terms-at-the-crossing.md)
can detect incident plane terms if the exterior sources and a
dilated copy leave a common path to infinity. That condition can
fail even for two incomplete rings. We remove it for arbitrary
measures on finitely many incomplete concentric rings and apply
the result to actual arrays with small total capacity. The number,
shapes and relative distances of their components may vary.

## 1. Setup and assertions

Use the [circular crossing](two-prescribed-annulus.md) at $k=1$
with angular orders $1,n$, $n=20$, and radii $a<b$. Put
$\lambda=a/b$ and choose $L>b^2/a$. For $j=1,n$ let
$$
 Z_j=c_jJ_j+s_jY_j,\quad c_j^2+s_j^2=1,\quad Z_j(a)=Z_j(b)=0,
 \qquad p_j^0=(c_j+i s_j)J_j(r)e^{ij\theta}.
$$
Here $c_j,s_j$ are real. The total field on the exterior of
either reference disk for input $p_j^0$ is $Z_j(r)e^{ij\theta}$.
Write $q_{j,d}=Z'_j(d)$ for $d=a,b$. We use that
$q_{1,a}/q_{1,b}>0$ and $q_{n,a}/q_{n,b}<0$.

Let $S$ be a compact subset of a finite union of circles centered
at zero with radii greater than $L$. Require that on each circle
$S$ misses a nonempty relatively open arc. No common gap is needed.
For example take two complementary closed semicircles at radii
$R$ and $R/\lambda^2$. Then $S\cup\lambda^{-2}S$ contains a
complete circle even though each ring has a gap.

**Theorem 1 (source measures).** Let the two central walls be
radial graphs tending in $C^2$ to the reference circles. Suppose
their outgoing corrections agree outside both walls for each of
two local regular inputs with expansions on $\overline B_L$
$$
 p_j=p_j^0+t\left(P_{\mu_j}+
          \int_S H_0^{(1)}(|x-y|)\,d\nu_j(y)\right)+o(t),
 \qquad
 P_\mu(x)=\int_{S^1} e^{i\alpha\cdot x}\,d\mu(\alpha)
 \tag{1}
$$
along a sequence $t\downarrow0$. The error is uniform and all
measures are finite complex measures. Then **both $\nu_j$ vanish**
and **neither $\mu_j$ has any atoms**. There is no assumption
that the two wall perturbations are differentiable in $t$.

**Theorem 2 (sound-soft arrays).** Assume in addition that
$|Z_1(R)|+|Z_n(R)|>0$ on each selected radius. Use a common array
$A$ outside $\overline B_L$ of admissible sound-soft components,
all in a fixed compact region, with
$$
 \sup_{x\in A}\operatorname{dist}(x,S)\to0,\qquad
 c(A):=\min\{\|h\|_{H^1(\mathbb R^2)}^2:
                     h=1\text{ a.e. in } A\}\longrightarrow0 .
 \tag{2}
$$
Use the squared norm $\int(|\nabla h|^2+|h|^2)$.
The empty array is allowed with zero capacity. Let $K,W$ be the
solids bounded by the moving central walls. Consider the inputs
on a fixed disk containing all these objects with a positive margin,
$$
     I_j=p_j^0+\delta_j(e^{i d_j\cdot x}-p_j^0),\qquad
               d_j\in S^1,\quad \delta_j\in\mathbb R,\quad
               \delta_j\to0.
 \tag{3}
$$
The directions can vary and can be opposite. If the two outgoing
corrections of $K\cup A$ and $W\cup A$ agree outside both
configurations at both inputs, then eventually $A$ is empty and
$\delta_1=\delta_n=0$. More generally one can add uniform
$o(c(A)+|\delta_1|+|\delta_n|)$ regular errors to (3) along
a sequence where this sum is positive. Such a sequence cannot
give exact agreement.

These are local incident fields. If another, more distant array
is present, its common radiation is to be included in the inputs
(3). The theorem concerns that particular approach to the circular
pair. It does not assume that physical plane illumination alone
is close to (3), nor does it exclude all ways to prepare the two
fields.

## 2. What the linearized equations say at the first nonempty ring

Suppose one of the $\nu_j$ is nonzero. Take the smallest radius
$R$ with nonzero restriction and write $\nu_j^R$ for the measure
on angles there. Use the four labels $m=1,-1,n,-n$ and the rows
from [equations (5)–(8) of the first variation](plane-wave-terms-at-the-crossing.md).
We recall the needed formulas. For $l>n$ write $N=l+m$ and
$$
 M_m(l)=(q_{|m|,b}y_N(a),\ -q_{|m|,a}\lambda^m y_N(b)),
$$

$$
 y_N(r)=-\pi\frac{(r/2)^N}{(N-1)!}Y_N(r),\quad
 g_N(r)=N!(2/r)^N J_N(r),\quad
 h_N^\pm(r)=\frac{(r/2)^N}{(N-1)!}H_N^{(1,2)}(r).
$$
Use the first Hankel function for $+$ and the second for $-$.
For each triple $I$ of rows let $B_m^I(l)$ be the cofactor
of row $m$ in the last column after adjoining a third column
to the triple, using the order of labels above. Write
$\sigma_j=\nu_j^R$ and $\sigma_{-j}=\overline{\nu_j^R}$ for
$j=1,n$. Then for some $\gamma>0$
$$
 \sum_{m\in I} \int e^{-il\beta} B_m^I(l)\frac{l}{N}
 h_N^{\operatorname{sgn}m}(R)y_N(a)g_N(b)
 (b/R)^m e^{-im\beta}\,d\sigma_m(\beta)=O(e^{-\gamma l}).
 \tag{4}
$$

Indeed multiply (6) of the earlier proof by $l(R/b)^l$.
The plane terms and the regular Bessel parts of the outgoing
corrections are superexponentially small after this normalization.
The addition formula gives the regular coefficient
$H_N^{(1,2)}(R)e^{-iN\beta}$ from a unit source at angle $\beta$.
Other radii $R'>R$ contribute $O((R/R')^l)$. The omitted part
of the radial factor at $R$ has an extra $\lambda^{2N}$.
These estimates hold after integration since the normalized
Bessel factors are bounded and there are only finitely many rings.

Write (4) for all four triples in the form
$$
 \int e^{-il\beta} A_l(\beta)\,d\mathbf v(\beta)=O(e^{-\gamma l}),
 \qquad
 \mathbf v=(\Re\nu_1^R,\Im\nu_1^R,\Re\nu_n^R,\Im\nu_n^R)^T .
 \tag{5}
$$
Here $A_l$ is a complex matrix acting on **real** vectors.
In $A_\infty$ replace $y_N,g_N,l/N$ by one and $h_N^\pm$
by $\mp i/\pi$. There is a constant $\epsilon>0$ such that
$$
        |A_\infty(\beta)v|\ge\epsilon |v|\qquad(v\in\mathbb R^4).
 \tag{6}
$$
In fact, identify $v$ with two complex numbers $v_j$. If
$A_\infty v=0$, the four source entries are in the column
space of the limiting rows $M_m(\infty)$, since all augmented
three-row determinants vanish and the first two columns have
rank two. With $w_j=(-i/\pi)e^{-ij\beta}v_j$ we obtain common
$X,Y\in\mathbb C$ satisfying
$$
 q_{j,b}X-q_{j,a}\lambda^jY=(b/R)^j w_j,\qquad
 q_{j,b}X-q_{j,a}\lambda^{-j}Y=(R/b)^j\overline{w_j}.
$$
Taking real and imaginary parts gives
$$
\begin{aligned}
 \Re X&=\frac{q_{j,a}}{q_{j,b}}
 \frac{\sinh(j\log(aR/b^2))}{\sinh(j\log(R/b))}\Re Y,\\
 \Im X&=\frac{q_{j,a}}{q_{j,b}}
 \frac{\cosh(j\log(aR/b^2))}{\cosh(j\log(R/b))}\Im Y .
\end{aligned}
$$
Both fractions of hyperbolic functions are positive. The ratios
of the derivatives have opposite signs for $1,n$, so $X=Y=0$.
Thus $v=0$, and compactness gives (6).

## 3. Using a gap for a measure with no isolated points

The issue is that the error in replacing $A_l$ by $A_\infty$
can be much larger than the Fourier coefficient being tested.
We keep the full dependence on $l$ up to exponential accuracy.
For some $\eta,\chi>0$ there is a matrix $D$ such that
$$
 A_l(\beta)=A_\infty(\beta)+
        \int_0^\eta e^{-lt}D(t,\beta)\,dt+O(e^{-\chi l}).
 \tag{7}
$$
The function $D$ is analytic in $t$ on a complex neighborhood
of $[0,\eta]$, continuous in $\beta$, with uniform bounds there.

Here are details of (7). For $B=r^2/4$ the series for
[$J_N$](https://dlmf.nist.gov/10.2.E2) and
[$Y_N$](https://dlmf.nist.gov/10.8.E1) give
$$
\begin{aligned}
 g_N(r)&=\sum_{p\ge0}\frac{(-B)^p}{p!}\frac{N!}{(N+p)!},\\
 y_N(r)&=\sum_{p=0}^{N-1}\frac{B^p}{p!}
                      \frac{(N-p-1)!}{(N-1)!}+E_N,\\
 h_N^\pm(r)&=\mp i y_N(r)/\pi+\widetilde E_N .
\end{aligned}
$$
Both errors are superexponentially small for fixed $r$. Indeed
the omitted series are bounded by a constant times
$(1+\log(1+N))B^N/(N!(N-1)!)$ using the harmonic sum bound
on the digamma factors. For $p\ge1$ the factorial ratios are
respectively
$$
 \int_0^\infty e^{-Nt}\frac{e^{-t}(1-e^{-t})^{p-1}}{(p-1)!}\,dt,
 \qquad
 \int_0^\infty e^{-Nt}\frac{e^t(e^t-1)^{p-1}}{(p-1)!}\,dt
$$
by substituting $e^{-t}$ in the beta integral. In the second
series first discard $p>N/2$ at superexponentially small cost,
since the factorial ratio is at most one. For $t>\eta$ the
remaining integrands are bounded by $e^{-Nt/2}/(p-1)!$.
The first series has the same bound without truncation.
On $[0,\eta]$ we can now extend both sums to infinity, with
superexponentially small error, and the kernels converge normally
on compact complex sets by the factorials.

Shifting $N=l+m$ introduces $e^{-mt}$ into the kernels. Also
$l/N=1-m/(l+m)$ admits the same representation. For products
of two integral terms, use $t=t_1+t_2$ and discard $t>\eta$
at exponential cost. The kernel on the remaining triangle is
the convolution $\int_0^t D_1(s)D_2(t-s)\,ds$, analytic by
putting $s=ut$, $0\le u\le1$. This proves (7) for every entry.

Take an angular coordinate with zero at the first point of the
support of $|\mathbf v|$ after a gap. Thus there is no mass
on a short interval to the left of zero. Retain the corresponding
constant shift in $A_l$ if the origin of angles has changed.
By (5) the function
$$
 F(z)=\sum_{l>n}e^{ilz}\int e^{-il\beta}A_l(\beta)\,d\mathbf v(\beta)
$$
extends holomorphically across the real axis. On $\Im z>0$
insert (7) and sum the series. The error gives a function
holomorphic on a strip. Writing $u=z-\beta$, the remaining
kernel is
$$
 A_\infty(\beta)K(u)+\int_0^\eta D(t,\beta)K(u+it)\,dt,\qquad
 K(u)=\frac{e^{i(n+1)u}}{1-e^{iu}}.
$$
The terms from angles away from zero are holomorphic near zero.
For small $u$ the kernel equals
$$
 \frac{i A_\infty(\beta)}u-D(iu,\beta)\log(-iu)+H(u,\beta)
 \tag{8}
$$
with $H$ holomorphic in $u$ and uniformly bounded on a smaller
disk. Indeed $K(u)-i/u$ is regular there and along the short
imaginary segment. In the integral with denominator $t-iu$,
subtract $D(iu,\beta)$ from the numerator, then integrate the
constant term explicitly.

Choose $\log(-iu)=\log(-u)+i\pi/2$ with the principal logarithm
on the right. This agrees on the upper half disk with (8) and
places the cut along $u\ge0$. Integrating (8) yields a holomorphic
function in a small disk about zero slit to the right. The gap
allows passage to its lower half. By the identity theorem it
equals the original $F$ throughout that slit disk, so its upper
and lower boundary values must agree.

The upper minus lower jump of $i/u$ on the real line is
$2\pi\delta_0$ in distributions by the Poisson kernel. The
logarithm in (8) has jump $-2\pi i\,1_{(0,\infty)}$. These
formulas can be integrated against a finite measure. For a
smooth test function the Poisson integrals converge uniformly
under translation, and the logarithms converge locally in
$L^1$ with uniform bounds under small translations. Consequently
as measures near zero,
$$
 0=2\pi A_\infty(x)d\mathbf v(x)+
 2\pi i\left(\int_{0\le\beta\le x}
             D(i(x-\beta),\beta)\,d\mathbf v(\beta)\right)dx .
 \tag{9}
$$
The integral is zero for $x<0$. By (6) applied to the real
density of $\mathbf v$ with respect to its total variation,
taking variations on $[0,h]$ gives
$$
   \epsilon |\mathbf v|([0,h])\le C h|\mathbf v|([0,h]).
$$
This contradicts zero being in the support for small $h>0$.
The argument includes atoms and singular continuous measures.

There can therefore be no first nonempty ring. With all exterior
terms absent, (6) of the [earlier proof](plane-wave-terms-at-the-crossing.md)
gives the absence of plane-wave atoms directly. In the triple
$-1,1,n$ divide by the radial coefficient times cofactor of
row $-1$. The other coefficients are $O(l^{-2})$ by the
factorial ratios. Hence the positive Fourier coefficients
of the reflected conjugate of $\mu_1$ tend to zero. Use
$-n,1,n$ likewise for $\mu_n$. Averaging these coefficients
times $e^{iN\alpha}$ over $N=1,\ldots,M$ and letting $M$
increase gives the mass at any angle $\alpha$ by dominated
convergence. This finishes Theorem 1.

## 4. Arrays with no uniform separation between components

We prove the small-array expansion used for Theorem 2. Pass
first to a sequence with $c=c(A)>0$. All little-oh estimates
below are along that sequence, after subsequence extraction
where indicated.

**Minimum-energy extensions.** In $H^1(\mathbb R^2)$ let $P_A$
be orthogonal projection onto the orthogonal complement of
functions zero a.e. in $A$. It gives the least-norm extension
of the values in $A$. Work first over the reals, then extend
by complex linearity, using the bilinear pairing
$(f,g)_1=\int(\nabla f\cdot\nabla g+fg)$ when testing sources.
Let $\xi$ be smooth and compactly supported, one near the
arrays, and $h=P_A\xi$. Then $\|h\|_{H^1}^2=c$. For smooth
compactly supported $f$,
$$
 P_A f=P_A(fh),\qquad \|P_A f\|_{H^1}\le C_f\sqrt c .
$$
Thus $P_A\to0$ strongly by density. Also $h/\sqrt c$ tends
weakly to zero since $(h,f)_1=(h,P_A f)_1=O_f(c)$.
Local compactness gives $\|h\|_{L^2_{\rm loc}}=o(\sqrt c)$
on every fixed compact set.

For any smooth compact cutoff $\psi=1$ near $S$ we may test
$h$ against $(1-\psi)^2h$ for all sufficiently late arrays.
This gives exactly
$$
 \|(1-\psi)h\|_{H^1}^2=\int|\nabla\psi|^2 h^2=o(c).
$$
Hence after a subsequence the probability measures
$(|\nabla h|^2+h^2)\,dx/c$ converge weakly to a probability
$\sigma$ supported on $S$. This estimate also rules out
loss of mass at infinity.

For $v$ zero in $A$, integration by parts gives
$$
 (fh,v)_1=(h,fv)_1+
        \int h(2\nabla f\cdot\nabla v+v\Delta f).
$$
The first term vanishes. The rest is $o(\sqrt c)\|v\|_{H^1}$
by local compactness. Projecting onto this space of $v$ shows
$\|P_A f-fh\|_{H^1}=o(\sqrt c)$. Expanding $(fh,gh)_1$ gives
$$
      (P_A f,P_A g)_1=c\int_S fg\,d\sigma+o(c).
 \tag{10}
$$
All these estimates hold uniformly on compact families of $C^2$
tests with fixed compact support, by the bounds above and uniform
weak convergence on compact families of continuous functions.

**Including the central obstacle.** Let $U^0_j$ be the solution
for $K$ alone with incident field $I_j$. In a fixed neighborhood
of $S$ this tends in $C^2$ to $U_j^*(r,\beta)=Z_j(r)e^{ij\beta}$.
This follows from continuity of the outgoing Dirichlet solution
under the given graph perturbations, as in the
[boundary integral argument](two-prescribed-finite-receivers.md),
and interior estimates. Below we multiply local functions by
fixed smooth cutoffs equal to one near $S$ when applying $P_A$.

Let $G_K$ solve $(-\Delta-1)u=\rho$ with zero Dirichlet data on
$K$ and outgoing behavior, for sources near $S$. Write $R^+$
for convolution with $(i/4)H_0^{(1)}$ and $R^0=(-\Delta+1)^{-1}$
on the plane. For $p=P_Ap$ the source $\rho=(-\Delta+1)p$
is supported on $\overline A$, since $p$ pairs to zero against
functions vanishing in $A$. Near $S$,
$$
 G_K\rho=p+T_Kp,\qquad
 T_Kp=\xi_1(G_K-R^0)\big(\xi_2(-\Delta+1)p\big),
$$
where $\xi_1,\xi_2$ are smooth compact cutoffs one near $S$,
supported away from $\overline B_L$.

The $T_K$ take the unit ball of $H^1$ into a common relatively
compact set in $H^1$. Here is one verification. For a bounded
family of $H^{-1}$ sources $\tau$ on the fixed support of
$\xi_2$, $R^+\tau$ is bounded in $H^1$ on fixed bounded regions.
Indeed truncate the fundamental solution with a smooth cutoff
equal to one on all relevant differences $x-y$. Applying
$-\Delta-1$ to the truncated kernel gives a delta plus a smooth
compactly supported function. Its Fourier transform thus bounds
the kernel multiplier by $C/(1+|\zeta|^2)$ at high frequency,
and the truncated kernel is integrable. Now
$$
 (-\Delta+1)(R^+-R^0)\tau=2R^+\tau,
$$
so interior regularity bounds the difference locally in $H^3$.
Finally $G_K\tau-R^+\tau$ is the outgoing correction from $K$
for incident field $R^+\tau$, uniformly smooth near $S$ by
separation and the same boundary integral bound. Compact
embedding after the outer cutoff proves the assertion.

Strong convergence of the projections now gives
$\|P_A T_K\|_{H^1\to H^1}=o(1)$. Solve on the range of $P_A$
$$
 p+P_A T_Kp=-P_A U^0_j .
$$
The inverse exists by a geometric series for all late arrays,
and $\|p+P_A U^0_j\|_{H^1}=o(\sqrt c)$. With
$\rho_j=(-\Delta+1)p$, the field $U^0_j+G_K\rho_j$ is zero
a.e. on $A$ and has zero trace there. It has the required trace
on $K$ and the prescribed incident field. Exterior uniqueness
identifies it with the actual solution. By (10),
$$
 \langle\rho_j,g\rangle=(p,P_Ag)_1
     =-c\int_S U_j^*g\,d\sigma+o(c).
 \tag{11}
$$
In particular we may take the family of free outgoing kernels
with observation points $x\in\overline B_L$ and a cutoff in the
source variable. This gives the uniform expansion
$$
 R^+\rho_j(x)=-\frac{ic}{4}\int_S H_0^{(1)}(|x-y|)
                        U_j^*(y)\,d\sigma(y)+o(c).
 \tag{12}
$$

**Reduction to the central walls.** Repeat the representation
for $W$. By the assumed equality, the two total fields agree
near the array outside it, and they are both extended by zero
in $A$. Applying $-\Delta-1$ there in distributions proves
that their sources $\rho_j$ are identical. Consequently the
central outgoing corrections for $K$ and $W$ agree for the
same regular input $p_j=I_j+R^+\rho_j$ on $\overline B_L$.
Indeed the other term in $G_K\rho_j$ after subtracting
$R^+\rho_j$ is exactly the outgoing correction of $K$ for
that added input, and likewise for $W$.

Suppose now that $t=c+|\delta_1|+|\delta_n|>0$ along a sequence
of matching configurations. Take a subsequence on which
$c/t\to u$, $\delta_j/t\to e_j$ and $d_j\to d_j^*$. Then
$u+|e_1|+|e_n|=1$. For empty arrays along a subsequence simply
use $u=0$ and zero source throughout. Otherwise (3) and (12)
give (1) with
$$
 P_{\mu_j}=e_j(e^{id_j^*\cdot x}-p_j^0),\qquad
 d\nu_j=-\tfrac i4 u U_j^*\,d\sigma .
$$
Here $p_j^0$ has smooth angular density by the plane-wave
expansion. Theorem 1 forces $e_1=e_n=0$. It also forces $u=0$
because $\sigma$ has mass one and the two $U_j^*$ have no
common zero on $S$. This contradicts the normalization and
proves Theorem 2.

## 5. What the test settles

The [numerical checks](check_weak_rings.py) test both eliminations
in (6) at the circular crossing and the integral kernels in (7).
With 70 decimal digits the two eliminations agree with the
original equations to within $10^{-36}$. At $r=8$, $N=320$,
and $\eta=0.15$, both integral errors are below $3\cdot10^{-22}$.
These checks play no role in the proof.

The jump in (9) detects a measure at the edge of its support
even when individual Fourier coefficients decay quickly.
Equation (12) retains the aggregate response of very close
components without expanding their pairwise interactions.
Thus arbitrarily many small components cannot rescue the
interpolation (3) in the stated geometry.

A complete ring has no endpoint at which to start (9). An
array going to infinity need not have a limiting measure on
any fixed ring. More importantly, (3) concerns small changes
of two circular inputs. It does not treat the original pair
of prescribed plane waves at full amplitude. The result rules
out a route to a counterexample and leaves that question
undecided.
