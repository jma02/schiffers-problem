# A finite rotation group with an unknown center

Fix a planar traveling plane wave \(e^{ikd\cdot x}\) and its full complex measured column \(F(\omega)\). Set \(\gamma=e^{i\pi/4}/\sqrt{8\pi k}\), using \(U^s\sim e^{ikr}F(\omega)/\sqrt r\). The two candidate obstacles may have different cyclic symmetry centers. Write \(g\) for a linear rotation, \(e=gd\), and \(\eta=(1-g)a\) for a proposed center \(a\). All formulas below use the one original column.

## Experiment 1. Test an unknown symmetry center directly

Rotational covariance predicts the column for incident \(e\), if the actual sound-soft obstacle has this symmetry,
\[
         G_a(\omega)= e^{ik(e-\omega)\cdot\eta}F(g^{-1}\omega).
\]
Reciprocity in coordinates centered at \(a\) gives a separate comparison of *measured* receivers,
\[
 F(-gd)=e^{ik(gd-g^{-1}d)\cdot a}F(-g^{-1}d).                 \tag{1}
\]
When \(g\) has angle \(\theta\), its displacement vector in (1) is \(2\sin\theta\,Jd\), where \(J\) rotates through \(\pi/2\). A nonzero sample with \(\sin\theta\ne0\) fixes \(a\cdot Jd\) on an explicit lattice of step \(\pi/(k|\sin\theta|)\). Two such angles with incommensurate sines fix this coordinate exactly.

Polarized Green flux of the two total fields on the same sound-soft wall is zero. Evaluating on a reporting circle gives
\[
    2ik\int_{\mathbb S^1}\bar F(\omega)G_a(\omega)\,d\omega
     =G_a(d)/\gamma-\overline{F(e)/\gamma}.                    \tag{2}
\]
Indeed the plane/plane bracket vanishes, the outgoing/outgoing bracket is \(2ik\langle F,G_a\rangle\), and the mixed brackets are the two indicated far-field evaluations with opposite signs. This calculation uses lossless physical solutions for its necessity. The synthesized column of a trial center can be tested without an additional illumination.

Along one transverse lattice line \(a=c+td\), the residual of (2) is an entire function of \(t\). If \(g\ne1\) and either \(F(g^{-1}d)\) or \(F(gd)\) is nonzero, this function is nonidentically zero. The left side tends to zero at both real infinities by oscillatory integration on the circle, since \((1-g)d\ne0\); a possible unimodular prefactor does not change this decay. The right side is a constant plus a single exponential of nonzero frequency, since \((e-d)\cdot(1-g)d=-|e-d|^2\). With at least one nonzero coefficient it cannot decay at both infinities. It follows that (1) and (2) give a finite explicit set of candidate centers in any prescribed compact rectangle whenever both sample conditions hold, with possibly different rotations in the two tests. For even order \(q\ge4\) it suffices that \(F(gd)\ne0\) for one nonaxial orbit point: for (1) take the rotation \(-g\), and for (2) take \(g\).

For even order another useful version of (2) uses only the half turn. Write \(C=F(-d)/\gamma\). The candidate coordinate \(t\) then obeys
\[
    k\int \bar F(\omega)F(-\omega)e^{-2ik\omega\cdot(c+td)}\,d\omega
             =\Im(Ce^{-2ikt}).                                  \tag{3}
\]
The integral is real by \(\omega\mapsto-\omega\). For a prescribed longitudinal interval \(L\), a sufficient condition for at most one root is
\[
  k\int |\omega\cdot d|\ |F(\omega)F(-\omega)|\,d\omega
         < \inf_{t\in L}|\Re(Ce^{-2ikt})| .
\]
Indeed the right side of (3) is strictly monotone, with derivative magnitude greater than the absolute derivative bound on the left side. A direct strict derivative test on (3), or isolation of its zeros together with those of other rotations, also suffices.

**Single-wave conclusion.** Suppose each candidate has an order-\(q\) rotation about some point of a given compact center region; the centers need not have been identified in advance. If the measured tests leave one center \(a\), the shared-center theorem applies. In particular, if the two candidates lie in \(\bar B_R(a)\), one actual measured wave distinguishes them for \(kR\le\max_{p\bmod q}\kappa_2(p)\), where \(\kappa_2(p)\) is the second disk zero, with multiplicity, among \(j_{|m|,h}\) with \(m\equiv p\bmod q\). Nesting is allowed and is unnecessary for this last step. Relative to a known true candidate, a strictly buried rival with a cyclic symmetry has its center in the true convex hull, by averaging the orbit of any material point. [Shared-center spectral proof](common-symmetry-two-phase.md)

**What worked.** Reciprocity fixes lines for the center, and the cross optical theorem cuts each line into isolated points. The single candidate test works for nonspherical cyclic shapes and does not infer that an arbitrary rival inherits the symmetry. A finite non-singleton center list alone does not give uniqueness.

## Experiment 2. A measured rotational consistency test has at most one continuous center

Call \(a\) continuously consistent if it passes (1) and (2) for every plane rotation \(g\). This condition is imposed on the data, without assuming any obstacle actually has continuous symmetry. A nonzero far column of a compact sound-soft obstacle has **at most one** continuously consistent center.

Put \(f_a(\theta)=e^{ik(\omega-d)\cdot a}F(\omega)/\gamma\), with \(d\) at angle zero. The continuous form of (1) says \(f_a(-\theta)=f_a(\theta)\). If \(a,b\) both pass, their difference is parallel to \(d\): apply (1) at all angles in a small interval of nonzero samples; a nonzero transverse difference could not have all its varying phases in \(2\pi\mathbb Z\).

Write \(f_a=\sum_{n\in\mathbb Z}c_n e^{in\theta}\). Then \(c_{-n}=c_n\). Translating the origin in (2) and using evenness gives
\[
 f_a(-\theta)-\overline{f_a(\theta)}
   =2ik|\gamma|^2\int \overline{f_a(\phi)}f_a(\phi-\theta)\,d\phi,
 \qquad \Im c_n=2\pi k|\gamma|^2|c_n|^2=\tfrac14|c_n|^2 .     \tag{4}
\]
For compact sources \(|c_n|\le A L^{|n|}/|n|!\), by the native far-field representation and the bounded-argument Bessel power series. The centered even function therefore extends to an entire function \(G_a(x)=c_0+2\sum_{n\ge1}c_n T_n(x)\) of \(x=\cos\theta\). Its imaginary quadrature \(H_a=(G_a-\overline{G_a(\bar x)})/(2i)\) satisfies
\[
              |H_a(x)|\le A'\exp(L'\sqrt{1+|x|}).
\]
Indeed the Chebyshev coefficients of \(H_a\) are \(\Im c_n\), bounded by \(A^2 L^{2n}/(4(n!)^2)\) by (4); also \(|T_n(x)|\le(2+2|x|)^n\).

If \(b=a+td,\ t\ne0\), analytic continuation gives \(G_b(x)=e^{ikt(x-1)}G_a(x)\). At every real \(x_m=1+\pi m/(kt)\) it follows that \(H_b(x_m)=(-1)^mH_a(x_m)\). Each of \(H_a+H_b\) and \(H_a-H_b\) has linearly many zeros in disks of increasing radius. An entire function bounded by \(A'\exp(L'\sqrt{1+|x|})\) with that many zeros is identically zero, by Jensen's formula at a nonzero point. Hence both quadratures vanish, and (4) forces every \(c_n=0\), contrary to the measured \(F\ne0\).

**Finite order corollary.** Fix the nonzero measured column and a compact center rectangle. There is a finite, data-dependent \(Q\) such that any candidate center in the rectangle passing (1)–(2) for a cyclic group of order \(q>Q\) is the unique continuously consistent center. To prove this, form the sum of squared real and imaginary residuals in (1)–(2). It is jointly real analytic in the trial center and rotation angle on a neighborhood of the compact parameter domain. The angular integral is analytic by uniform holomorphic extension there. Hence its zero set on that domain is globally subanalytic. By uniform finiteness for definable families, the number of connected components of an angular fiber is uniformly bounded. Every angular fiber is finite or the whole circle by analyticity. Thus any fiber containing the \(q\)-grid with more than this bound is the whole circle. Experiment 1 then applies at the unique center. This bound concerns an individual measured column and center rectangle. It is not a universal numerical rotation order for all obstacles.

**Scope.** The finite-group hypothesis in Experiment 1 produces actual additional directions only after identifying the center. Continuous consistency alone gives effective unitary partial waves; establishing agreement of an arbitrary unknown rival at any further incident direction requires an additional argument.
