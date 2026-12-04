# An exponential cost for matching the measured pressure while missing a source contour

At one fixed \(k>0\) and one fixed incident plane, let \(D\) have a real-analytic planar Jordan wall \(\Gamma\) with a fixed analytic \(2\pi\)-periodic regular parametrization. Write \(U\) for the true physical total. Suppose a determination of \(U\) continues through an outer patch and along an open tube to a full collar of a smooth Jordan contour \(\Lambda\Subset D^\circ\). Suppose moreover that for an entire Helmholtz test function \(\psi\) this determination has **nonzero** flux
\[
       b=\left|\int_\Lambda(\psi\,\partial_n U-U\,\partial_n\psi)\,ds\right|>0 .
\]
The normal points out of the bounded interior of \(\Lambda\). All continuations and the prescribed contour are fixed. Compare any Dirichlet shell mode \(F\) of \(D^\circ\setminus K\) at the same \(k^2\), where the inner material misses the closed Jordan interior and a fixed positive-width tube from an exterior seed to and around \(\Lambda\). Assume also a fixed free inner collar of the **whole** outer wall, to control its analytic conormal strip. No topology, curvature, or norm constraint is imposed on the inner wall.

Put \(M=1+\|F\|_{L^2(D^\circ\setminus K)}\) and \(\varepsilon=\|\partial_\nu F-\partial_\nu U\|_{\infty,\Gamma}\). There are constants \(C,c,\sigma>0\) and \(0<\vartheta\le1\), independent of the trial, with
\[
       b\le C M^{1-\vartheta}\varepsilon^\vartheta .
                                                               \tag{1}
\]
If \(F\) fits the actual pressure and its first \(r-1\) parameter derivatives at \(N\) equispaced outer points, it follows that
\[
                M\ \ge\ c\,\sinh(N\sigma/2)^{r\vartheta}.       \tag{2}
\]
If instead arbitrary marks carry a total of \(P\) fitted derivatives counting the values, one has
\[
      M\ \ge\ c\left[\tanh\!\left(\frac{\pi^2}{4\sigma}\right)
                      \right]^{-P\vartheta}.                    \tag{3}
\]
Thus even matching a growing Hermite jet at one fixed mark costs exponentially in its order in this geometry. Each inequality applies to each fitted trial individually, including sparse sequences of sample sizes. In particular an exact match of the *entire* outer pressure would violate (1) on its own.

## 1. A regular trial has zero contour flux

Form the continuous piecewise field \(F\) inside \(\Gamma\) and physical \(U\) outside. Its free Helmholtz residual is the normal-derivative jump on \(\Gamma\). Add the outgoing single layer of that jump with the cancelling sign, obtaining a homogeneous Helmholtz field \(w\) everywhere in the exterior of \(K\), including across the outer wall. The single layer has \(L^\infty\) norm on every fixed bounded reporting region at most \(C_\Gamma\varepsilon\); its logarithmic singularity is integrable uniformly along a compact smooth curve. In the exterior seed, \(\|w-U\|_2\le C\varepsilon\). On a positive-width chain of balls along the specified tube and the collar of the contour, \(\|w-U\|_2\le C M\), because the physical continuation is fixed there and ordinary fixed-collar elliptic estimates give \(\varepsilon\le CM\).

The difference solves the *homogeneous* Helmholtz equation on that chain. Lift it to the harmonic function \((w-U)(x)\cosh(kz)\). Concentric three-dimensional harmonic ball root mean squares are log convex in radius by the expansion in homogeneous harmonic polynomials. On a length-\(r_0\) center step, a mean on the next radius-\(r_0\) ball is at most \(\sqrt8\) times the preceding radius-\(2r_0\) mean, which is bounded by the geometric mean of the radius-\(r_0\) and radius-\(4r_0\) means. Choose \(r_0\) small enough that all these balls are within the fixed open chain. After at most \(J\) steps one may take \(\vartheta=2^{-J}\). The harmonic mean-value and derivative estimates on the last ball bound both the trace and its first derivative at its center. A finite cover of the fixed collar therefore gives
\[
                \|w-U\|_{C^1(\Lambda)}
                       \le C M^{1-\vartheta}\varepsilon^\vartheta .
\]
Since \(w\) solves the free equation in the whole bounded interior of \(\Lambda\), Green's identity makes its flux against \(\psi\) exactly zero. Subtracting this from the fixed nonzero flux gives (1). This last step detects a singular source without continuing either trial or difference to its location.

The fixed analytic outer-wall collar gives \(|\partial_\nu F-\partial_\nu U|\le CM\) in a uniform complex strip \(|\Im z|\le\sigma\) of the wall parameter, by the analytic zero-boundary estimate. Divide by \(\sin(N(z-z_0)/2)^r\) for an equispaced bank, or successively factor disk Blaschke zeros after mapping the strip conformally to the unit disk. These yield respectively
\[
 \varepsilon\le CM\,\sinh(N\sigma/2)^{-r},\qquad
 \varepsilon\le CM\,\tanh(\pi^2/(4\sigma))^P.
\]
Combining with (1) proves (2) and (3). [Outer sample inequalities, including repeated marks](growing-pressure-banks.md)

## 2. Every noncircular ellipse supplies a measured source contour

For any chosen ellipse the true total continues on the full physical plane off its closed focal segment, using the positive elliptic coordinate determination. Choose a smooth Jordan contour strictly inside the true ellipse enclosing that segment in its interior. Its flux against some entire plane \(\psi=e^{-ik\omega\cdot x}\) is nonzero. Indeed Green's identity transports the integral to a far circle, giving the usual nonzero fixed scalar multiple of the outgoing far amplitude in direction \(\omega\); the incident wave makes zero contribution as it is entire. Some \(\omega\) has nonzero amplitude since a completely vanishing far field would, by Rellich, leave the nowhere-zero incident plane as the total on the sound-soft true wall. Thus (1)–(3) apply to **any** collection of buried competitors avoiding the closed focal contour interior and sharing a fixed access tube and outer clearance. The contour and tube do not depend on the bank size. [Measured elliptic continuation](../scratchpad/soft-ellipse-angular-audit.md)

## 3. A shape-independent sample exponent with an explicit disk geometry

Take the unit disk and arbitrary inner material
\[
                 K\subset \{x_1\ge1/4,\ |x|\le3/4\}.
\]
At every fixed \(k>0\) and for a unit incident plane in any direction the following explicit choices work:
\[
             \sigma=1/20,\qquad \vartheta=2^{-192},\qquad
             \Lambda=\{|x|=1/8\}.
\]
For simple equally spaced values one obtains \(1+\|F\|_2\ge c(k)\exp(2^{-192}N/40)\) for **every \(N\ge1\)**. The prefactor is positive and has not been evaluated numerically. The large exponent denominator comes from deliberately short propagation steps, independently of the number of rival components or their regularity.

For the complex strip bound, use inward radii \(13/16\le b'\le7/8\) in the fixed empty annulus around \(K\). Their radial average gives one \(b'\) with \(\|F(b',\cdot)\|_2\le C\|F\|_2\). Each sufficiently high angular order \(n=|l|\) has outer conormal coefficient \(T_n(b')\widehat F(b',l)\); the inner-value to outer-normal multiplier obeys \(|T_n(b')|\le C(k)n(b')^n\) uniformly for \(b'\) in this compact interval. Indeed its reciprocal magnitude is the value at \(-\log b'\) of the radial solution \(u(0)=0,u'(0)=1,\ u''=(n^2-k^2 e^{-2x})u\); bound it below by the constant-potential solution with coefficient \(n^2-k^2\). Finitely many other Fourier coefficients are bounded by the ordinary smooth collar estimate, independent of the trial. Since \((7/8)e^{1/20}<1\), the Fourier series is bounded by \(C(k)M\) on the stated strip. The disk's native angular series is entire, with the same uniformity over incidence by rotation. [Radial transfer calculation](annular-pressure-jet-controls.md) · [Disk angular series](../scratchpad/soft-disk-angular-fibers.md)

For the explicit nonzero flux choose any integer \(n>k\) and \(\psi(r,\theta)=J_n(kr)e^{-in\theta}\), entire in physical space. The order-\(n\) outgoing Hankel coefficient of the physical disk is \(c_n=-i^n e^{-in\arg d}J_n(k)/H_n^{(1)}(k)\). Here \(J_n(k)\ne0\) by strict positivity of the radial angular energy above \(k^2\) in that mode on the unit disk. The Wronskian on \(\Lambda\) is \(4i c_n\); use the regular and outgoing radial Bessel Wronskian and Fourier orthogonality. Its magnitude is independent of incidence.

At \(k=6,\ n=7\), the [180-bit Arb check](pressure_bank_flux_check.py) evaluates the radial derivatives directly at \(|x|=1/8\), giving flux modulus \(0.7745111722035818\) with error below \(6\cdot10^{-18}\). The direct integral enclosure overlaps the one from the outgoing coefficient. The same verifier checks the strip width and step count.

Take a seed at \((-9/8,0)\) of radius \(r_0=1/128\). Travel along the axis to \((-1/8,0)\), then on the shorter circular arc to any requested point of \(\Lambda\). The straight part uses 128 steps and the arc at most 51. The radius-\(4r_0\) neighborhoods avoid both \(K\) and the origin, since their centers have radius at least \(1/8\) and first coordinate at most \(1/8\). The physical continuation is bounded on these fixed compact neighborhoods. The seed is exterior. This verifies \(\vartheta=2^{-192}\) with spare steps. The filled contour is disjoint from \(K\), so the trial flux vanishes as required. For \(N\ge1\), \(\sinh(N/40)\ge [(1-e^{-1/20})/2]e^{N/40}\), giving the stated simple-value bound after absorbing that positive constant.

**What worked.** The full flux remains a fixed nonzero number for the physical plane while every regular trial has exactly zero flux. The contradiction cannot disappear into increasingly fine angular oscillations unless the amplitude needed to fit the samples grows at least exponentially.

**Scope.** An inner wall containing the focal set, or a sequence closing every fixed route to the source contour, does not satisfy this geometric hypothesis. The [compact-limit alternative](growing-pressure-banks.md) describes a separate way in which fitting can degenerate. Neither result turns a fitted local shell jet into a second scattering obstacle.
