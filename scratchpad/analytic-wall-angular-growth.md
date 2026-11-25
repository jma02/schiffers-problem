# A single traveling-wave column has maximal angular order on an explicit analytic oval

For small fixed \(\varepsilon>0\) let \(D_\varepsilon\subset\mathbb C\)
be the image of the open unit disk under
\[
                     f(t)=t+\varepsilon(e^t-1).
\]
These are bounded real-analytic strictly positively curved sound-soft
obstacles, arbitrarily close to the disk in every fixed \(C^m\) norm.
Fix any \(k>0\) and any incident traveling wave of unit amplitude.
Let \(a_j(c)\), \(j\in\mathbb Z\), be the angular Fourier coefficients of
the full complex far field, referred to **any** polar center \(c\).
Changing the center multiplies the angular far field by its usual
translation phase. Then for every \(s>0\) and \(L<\infty\)
\[
         \sup_{j\in\mathbb Z}
         |a_j(c)|\,\frac{(|j|!)^{1+s}}{L^{|j|}}=\infty
                  \qquad (L>0).
\]
The universal upper estimate is \(C L_0^{|j|}/|j|!\) with constants
depending on the measured configuration and center. Thus the two-sided
Laurent series in \(b=e^{i\theta}\) has order exactly one at zero or at
infinity, for each choice of center. In particular the one prescribed
wave distinguishes this oval from any obstacle whose column satisfies
the displayed surplus factorial decay at even one polar center.

## Small real circles and complex source distances

Use complex characteristic coordinates \(z=x_1+ix_2,\ w=x_1-ix_2\).
Suppose the measured scattered wave \(v\) has single-valued real
Helmholtz continuation to \(\mathbb R^2\setminus\{c\}\), agreeing
with the physical scattered field at infinity. We first prove that
\(c=0\), and that for some \(a>0\) and all sufficiently small \(r>0\),
\[
  \log\Big(2+\sup_{r/2<|x|<2r}|v(x)|\Big)\ \ge\ \exp(a/r).
  \tag{1}
\]
A compact physical source used below is an *artificial* circle
\(|\xi-c|=r\); its density is estimated by the real continued wave on
a slightly larger annulus. Thus (1) is a conclusion about physical
real-space singular growth.

For small \(\varepsilon\), \(f\) is injective on a disk of radius greater
than one. Indeed \(t\mapsto\varepsilon(e^t-1)\) has Lipschitz constant
less than one on that disk. The boundary map has nonzero derivative
and positive curvature by \(C^2\) closeness to the circle. On its
complexification the two characteristic coordinates are the holomorphic
functions
\[
                     z=f(t),\qquad w=f(1/t),\quad t\in\mathbb C^*.
\]
They are conjugates on \(|t|=1\). Choose a small real wall arc missing
\(c\), and connect it through the physical exterior minus \(c\) to
infinity. The continued total field and its incoming conjugate equal
the physical pair on the exterior side by uniqueness of continuation,
and both vanish on this wall arc.

Let \(d_c=d_1+i d_2\). Fix \(v_0\in\mathbb R\) so that
\(|\operatorname{Im}(\bar d_c e^{iv_0})|=1\).
Along the half-line \(t=T+i v_0\), \(T\to+\infty\),
\[
     z=\varepsilon e^{T+i v_0}(1+O(T e^{-T})),\qquad
     w=(1+\varepsilon)T^{-1}(1+O(T^{-1})).
\]
For either fixed sign of growth the larger of the two incident
exponentials \(e^{\pm ik(\bar d_c z+d_c w)/2}\) therefore has
modulus at least \(\exp(a_1 e^T)\), with \(a_1>0\).
In the parameter plane connect the wall seed to a fixed large starting
point \(T_0+i v_0\) on this half-line avoiding \(0\) and the discrete
sets \(f(t)=c,\ f(1/t)=\bar c\). The path can be fixed compact and
piecewise smooth. Choose \(T_0\) sufficiently large that the tail
also avoids these points. This choice works when \(c=0\), since \(w\)
is nonzero for all sufficiently large \(T\).

On the real exterior of the small artificial circle use Green's
formula for \(v\) in terms of \(v,\partial_\nu v\) on the circle,
and its conjugate formula with the incoming kernel. Their holomorphic
germs on the wall curve continue along any path on which the squared
distances
\[
                      Q_\xi=(z-\xi)(w-\bar\xi)
\]
stay nonzero for every circle point. Along each compact segment this
holds uniformly in \(\xi\), so continuation commutes with integration.
The two propagated total fields still vanish identically on the
chosen curve, by the identity theorem. At the seed the Green formulas
give the unique real exterior continuation of the original physical
waves, since the seed is outside the artificial circle.

If \(c\ne0\), fix \(r>0\) small compared with \(|c|\) and the positive
distance of both coordinate images of the compact path from their
respective marks. Shortening \(r\) once more keeps \(|w-\bar\xi|\)
bounded above and below on the whole tail. There \(|Q_\xi|\asymp e^T\).
The continued sheet indices of the Hankel kernels are bounded uniformly
in the circle point and in \(T\). On the compact path this follows by
integrating \(dQ_\xi/Q_\xi\) from the positive physical determination.
On the tail \(z-\xi\) stays in one fixed sector of width less than
\(\pi\), and \(w-\bar\xi\) stays in a small disk near \(-\bar c\)
missing zero. Thus neither adds unbounded winding. The standard Hankel
continuation and large-argument formulas bound the two scattered
layers by \(\exp(C e^{T/2})\) times a polynomial in \(e^T\), also
after one source derivative. This is smaller than the growing incident
term, contradicting the two propagated zero identities.
[Hankel continuation](https://dlmf.nist.gov/10.11)
[Hankel asymptotics](https://dlmf.nist.gov/10.17)

It remains to estimate \(v\) at \(c=0\). For each sufficiently small
\(r\) carry the circle of radius \(r\) along the same compact path and
along the tail through
\[
                  T_r=\frac{1+\varepsilon}{8r}.
\]
On the compact part both factors in \(Q_\xi\) are separated from zero
uniformly for all small \(r\). On the tail \(|z|\gg r\), and, after
increasing \(T_0\), \(\Re w\ge(1+\varepsilon)/(2T)\ge4r\) through
\(T_r\). Hence continuation works throughout and the two factors stay
in fixed sectors of width less than \(\pi\) on this tail, giving a
uniform winding bound as before. At the endpoint
\[
       |\xi|=r,\quad |z-\xi|\asymp e^{T_r},\quad
       |w-\bar\xi|\asymp r,\quad |Q_\xi|\asymp r e^{T_r}.
\]
In particular all source distances there are large in modulus. On
each of the boundedly many sheets the order-zero Hankel kernel and
its first radial derivative are bounded by a polynomial in
\(|Q_\xi|^{1/2}\) times \(\exp(k|Q_\xi|^{1/2})\). One real source
normal derivative costs at most another factor
\(C(e^{T_r}+1)/|Q_\xi|^{1/2}\), by differentiating \(Q_\xi\).
These estimates follow by expressing the continued kernel as a
bounded combination of incoming and outgoing kernels on a right
half-plane square-root sheet, where their ordinary asymptotics are
uniform. Thus the logarithm of the maximum kernel or derivative on the
circle is \(O(T_r+\sqrt{r e^{T_r}})=o(e^{T_r})\).

The interior gradient estimate on balls of radius \(r/4\) centered
on the physical circle gives
\[
  \sup_{|x|=r}(|v|+r|\nabla v|)
       \le C\sup_{r/2<|x|<2r}|v(x)|.
\]
The constant stays bounded as \(r\downarrow0\) by scaling the
Helmholtz equation to bounded frequency \(kr/4\). The same estimate
holds for the conjugate field. Substitution in Green's formula,
including the circle length and the one possible factor \(1/r\),
now forces \(\log(2+\sup |v|)\ge(a_1/2)e^{T_r}\). This gives (1).

## The measured Fourier coefficients

Relative to a fixed polar center \(c\), the outgoing expansion outside
a large circle is
\[
  v(c+r(\cos\theta,\sin\theta))
       =\sum_{j\in\mathbb Z} b_j H^{(1)}_{|j|}(kr)e^{ij\theta},
       \qquad |b_j|=C_k|a_j(c)|.
\]
Suppose the proposed bound with any \(s>0\) held. The series would
extend the field as a real Helmholtz solution throughout every
\(0<r<\infty\). Indeed on each compact radial interval the Hankel
recurrence from degrees zero and one bounds the \(l\)-th kernel by
\(C C_1^l l!\), and the once differentiated recurrence and the ODE
supply the required derivatives. The surplus factorial gives local
uniform convergence. This would be a point carrier at \(c\), already
excluded unless \(c=0\).

At \(0<kr\le1\) the same recurrence and the small-argument formulas
in degrees zero and one give
\[
  |H^{(1)}_l(kr)|\le C(1+|\log(kr)|)\,C_2^l l!(kr)^{-l}.
\]
For example induct on \(l\) using
\(H_{l+1}=2l H_l/(kr)-H_{l-1}\).
Summing the series bounds the annulus maximum by
\(\exp(C_3 r^{-1/s})\) for all small \(r\). Here
\(\sum_{l\ge0}X^l/(l!)^s\le C_s\exp(C_s X^{1/s})\) for \(X\ge1\),
by splitting at a constant times \(X^{1/s}\) and using Stirling's
bound. This contradicts (1). The universal upper Fourier bound follows
from the physical single layer on the bounded obstacle and the
degree-\(l\) Bessel coefficient of a plane wave, bounded by
\(C L_0^l/l!\) for bounded source coordinates. The usual coefficient
formula for the order of an entire power series now gives order one
for at least one of the two half-series; if both orders were strictly
smaller a surplus \(s>0\) would exist. Equivalently this order
statement follows directly by Cauchy's coefficient estimate and
optimizing the circle radius for each degree.
[Cylinder-function recurrences](https://dlmf.nist.gov/10.6)
[Small-argument series](https://dlmf.nist.gov/10.8)

## Polynomial ovals with a prescribed lower singular order

For an integer \(p\ge2\), the regular oval near the unit circle in
\[
   (x_1^2+x_2^2)^p-2\varepsilon\Re(x_1+i x_2)^{p-1}=1
\]
is a strictly positively curved analytic wall for all sufficiently
small real \(\varepsilon>0\), by the implicit function theorem and
\(C^2\) closeness. In characteristic coordinates the polynomial is
\[
      z^p w^p-\varepsilon(z^{p-1}+w^{p-1})-1=0 .
\]
Near \(z=\infty\) its \(p\) roots in \(w\) have the common Puiseux
description \(w^p\sim\varepsilon/z\). Set \(z=s^{-p}, w=su\);
the rescaled equation at \(s=0\) is \(u^p=\varepsilon\), with
simple roots. One turn about \(z=\infty\) cycles all \(p\) branches,
so the primitive polynomial is irreducible over \(\mathbb C[z,w]\).
The compact normalization minus the poles, the finitely many singular
or ramification marks and the preimages of \(c,\bar c\) is connected,
so the same compact access path is available from the wall.

Choose a ray in the \(z\) plane with incident growth
\(\exp(a_1 |z|)\). On its inverse sheet \(|w|\asymp |z|^{-1/p}\)
and both coordinates have limiting arguments. For \(c\ne0\) the fixed
small circle again excludes the point carrier. At \(c=0\), stop at
\(|z|=a_2 r^{-p}\) with \(a_2>0\) small enough to have \(|w|\ge4r\)
through the endpoint. On this sector \(w-\bar\xi\) remains in a
fixed angular wedge avoiding zero. The endpoint source distances have
size \(\asymp (r|z|)^{1/2}\), making the logarithmic kernel bound
\(O(|\log r|+\sqrt{r|z|})=o(|z|)\). The same Green estimate proves
\[
    \log\Big(2+\sup_{r/2<|x|<2r}|v(x)|\Big)\ge c_p r^{-p}
\]
for any putative point continuation. This rules out Fourier bounds
with surplus \(s>1/p\), uniformly in the polar center in the sense
that no center can satisfy such a bound. The constants in the growth
estimates may depend on the actual frequency and incidence. The
point-carrier statements are conditional; they do not assert existence
of such a continuation for these ovals.

## Uniform carrier content at unequal algebraic pole orders

The compact search region in the [unequal-order content estimate](algebraic-wall-content.md)
can be removed. If a wall has an algebraic end with both characteristic
coordinates divergent, every actual equal-data rival at every positive
frequency satisfies \(\mathcal H^1_\infty(\bar K)\ge\delta_D>0\),
regardless of its position. For an end with one finite characteristic
coordinate \(b\), the same holds for rivals a prescribed positive
distance \(h\) from its real mark, with \(\delta=\delta_{D,h}>0\).
The constant can be chosen uniformly over incidence direction.

At unequal pole orders let \(z\) denote the faster divergent coordinate.
In a narrow inverse sector the slower pole has
\(w=c z^\alpha(1+O(z^{-1/m}))\) with \(0<\alpha<1\), while in the
finite case \(w=b+O(z^{-\gamma})\) with \(\gamma>0\).
Join a physical wall subarc to a family of rays in the inverse sector
using a real access ribbon and a compact complex ribbon as in the
cited proof. Parametrize the **infinite tail** by the label
\(\tau=\arg z\) in a fixed interval of positive width. On the tail
this label is Lipschitz as a function of \(z\). At a slower pole it
is also Lipschitz as a function of \(w\). Indeed the inverse
Puiseux germ gives an analytic branch of \(\log z(w)\) on a
slightly enlarged angular wedge with
\[
                (\log z(w))'=\alpha^{-1}/w+o(1/|w|).
\]
Choose a narrower wedge and start the family sufficiently far out
that segments connecting any two image points stay in the enlarged
wedge and beyond its inner radius. The derivative bound then gives
the Lipschitz estimate there. For a finite coordinate with a
prescribed gap, begin the tail where \(|w-b|<h/2\); its \(w\)-test
is automatically satisfied for this entire tail. Only the \(z\)
label estimate remains. Thus every label blocked by any real or
characteristic encounter with the rival has total outer length at
most \(C_D\mathcal H^1_\infty(\bar K)\), or
\(C_{D,h}\mathcal H^1_\infty(\bar K)\) in the finite case, by the
same finite-chart covering argument. No bounded region for \(\bar K\)
enters these constants.

Use two narrow wedges with central \(z\) arguments separated by
\(\pi/2\). At least one gives \(|\Im(\bar d_c z+d_c w)|\ge c |z|\)
on every ray in it for all sufficiently large \(|z|\).
For a sufficiently small-content rival one ray in that wedge and
its access path avoid every characteristic of its compact physical
boundary. Along that ray its continued layers grow at most
polynomially times \(\exp(C_{K,k}|z|^{(1+\alpha)/2})\) in the
two-pole case or \(\exp(C_{K,k}|z|^{1/2})\) in the finite case.
Both violate the incident growth on the jointly vanishing branch.
Here bounded winding follows exactly as in the cited proof; for a
finite end \(w-\bar\xi\) tends to a nonzero limit separated from zero
uniformly in the source by the specified gap. This argument also
applies to an artificially continued scattered field carried by a
compact set of sufficiently small content, using an arbitrarily
thin regular neighborhood avoiding the selected path and the
compact initial access.
