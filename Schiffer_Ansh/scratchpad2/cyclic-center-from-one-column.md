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

An enclosing search rectangle can also be supplied by the measured exterior field. Choose \(R_0\) so that its convergent outgoing multipole series has modulus strictly less than one throughout \(|x|\ge R_0\); such a radius exists by compactness of an actual source and uniform radiation decay. Every equal-data candidate lies in \(\bar B_{R_0}\): a boundary point at maximum radius beyond \(R_0\) is reached by its outward ray, on which the native scattered field agrees with the series, contradicting the unit magnitude of the incident trace there. The center of any finite rotation group preserving a candidate belongs to its convex hull by orbit averaging. For a strictly contained rival of a known host the host convex hull gives the sharper enclosure.

**A noncircular example with open center uncertainty.** Set \(k=10\) and take a small \(C^2\) perturbation of the unit disk about zero preserving rotation of order 32. For instance use \(r=1+\epsilon\cos(32\theta)\) for nonzero sufficiently small \(\epsilon\); any prescribed direction works with a common smallness by rotation and compactness. For the reference disk and \(d=(1,0)\), put \(f=F/\gamma\). The Fourier coefficients are \(c_{-n}=c_n=4i J_n(10)/H_n^{(1)}(10)\). The reciprocal sample satisfies \(|f(9\pi/8)|>11.14\). The derivative at zero of the left minus right sides of (3), divided by \(2k\), equals
\[
  \Re f(\pi)+\tfrac12\sum_{n\ge0}(-1)^n\Im(c_n\overline{c_{n+1}})
     \in(-0.0002900,-0.0002899).
\]
These are outward-rounded in the [disk certificate](cyclic_center_disk_check.py). It checks the Hankel recurrence from order 64 and uses \(|J_n(10)|\le1\) to bound both tails. The strict inequalities persist for nearby columns. Consequently there exists a ball of positive radius about zero in which (1) fixes the transverse center without wraparound and (3) fixes its longitudinal coordinate by strict monotonicity. The reference center is at the origin, so the unique passing center there is zero for every such perturbed host centered there. This yields actual single-wave uniqueness for these noncircular hosts amongst all order-32 rivals with center in that open ball and circumradius at most \(1.5\), with arbitrary topology. Indeed angular orders in character 16 have absolute value at least 16, giving a Rayleigh lower bound \(16^2/1.5^2>10^2\) even without computing a Bessel zero. This example supplies a qualitative open tolerance on locations; the two data tests themselves can verify a tolerance for a given column.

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

**A constraint on every generator, including asymmetric ones.** Suppose the measured column has a continuously consistent center \(a\). Then \(a\) belongs to the convex hull of every compact sound-soft obstacle generating the column. More precisely, \(a\) cannot lie in the unbounded component of the complement of \(K\cup(2a-K)\). In particular every convex generator contains \(a\).

To see this, move \(a\) to zero and use the centered outgoing scattered field \(w\) with the correctly rephased incident wave. Put \(s_n=i c_n/4\), so \(\Re s_n=-|s_n|^2\). With the above far-field normalization its outgoing harmonic coefficients are \(i^{|n|}s_nH_{|n|}^{(1)}(kr)\). On the common exterior the physical difference \(w(x)-\overline{w(-x)}\) therefore has harmonic coefficients
\[
  2i\, i^{|n|}\big(\Im s_n J_{|n|}(kr)+\Re s_n Y_{|n|}(kr)\big).
\]
The squared factorial decay of \(\Re s_n\) makes this a free Helmholtz field on the entire punctured plane, by the bounded-radius Bessel estimates on compact positive annuli. It has a nonremovable singularity at zero: some \(\Re s_n=-|s_n|^2<0\), so its individual angular coefficient has a \(Y_{|n|}\) singularity there. If zero were in the unbounded open complementary component of \(K\cup(-K)\), continuation would identify this field near zero with the physical difference of two regular fields. This is impossible. If zero lies outside \(\operatorname{conv}K\), a strictly separating line through zero misses both \(K\) and \(-K\), giving the forbidden access. The proof uses no symmetry assumption on this particular generator.

## Experiment 3. A folded noncircular host, unrestricted rival center and component count

**Theorem.** In some Hausdorff neighborhood of the filled unit disk and some open interval about \(k=10\), a filled smooth Jordan host of order-16 rotational symmetry is identified by a single plane wave among all order-16 symmetric soft rivals. The incident direction is arbitrary. The two symmetry centers are unrestricted, as are rival size, slope and number of components. More generally, on every compact positive \(kR\)-band there is \(q_0\) and a relative Hausdorff neighborhood of the filled radius-\(R\) disk such that the same conclusion holds throughout the band whenever the candidates each have rotation symmetry of the same order \(q\ge q_0\).

**Order 16 at frequency 10.** Translate coordinates to the actual true center, which tends to zero along any sequence of order-16 hosts converging to the reference disk. Indeed centers stay in the convex hull and a limiting symmetry center preserves that disk. Rotate coordinates to fix \(d=(1,0)\). If the theorem fails along such a sequence with \(k\to10\), every distinct rival is eventually strictly buried in the true host, and the physical columns converge uniformly on the receiver circle to the disk column, by the [arbitrary-fold exterior-containment theorem](../scratchpad/planar-hausdorff-nonzero.md). The rival center thus has distance at most \(1.1\) from the true center for large indices. Apply (1) at rotations through \(\pi/4,\pi/2\). The two associated reciprocal sample magnitudes for the normalized unit disk column exceed \(10.84,9.72\), respectively, so the corresponding actual samples are nonzero. The two sines have irrational ratio, forcing the rival center to be \(td\) for a real \(t\).

For both centers the dephased real residual from (2) vanishes at every group rotation. In centered coordinates \(f=F/\gamma\) it is
\[
 S_\alpha(t)=
 \Re\left[\frac1{8\pi}\int\overline{f(\phi)}f(\phi-\alpha)
       e^{-ikt\omega\cdot(d-e)}\,d\phi
 -\frac{e^{-ikt(1-\cos\alpha)}f(-\alpha)
        -e^{ikt(1-\cos\alpha)}\overline{f(\alpha)}}{2i}\right].
\]
For the unit disk \(f\) is even. The [global interval checker](cyclic_center_global_check.py) proves, throughout \(0<|t|\le1.1\),
\[
        \max(|S_{\pi/8}(t)|,|S_{\pi/4}(t)|)>7|t|.
\]
Its check on \(|t|\le0.1\) uses the strictly negative derivative of \(S_{\pi/8}\) there. On the remainder a finite collection of closed intervals certifies a nonzero margin. The finite Fourier truncation uses \(|J_n(10)|\le1\) and the monotone \(Y_n\) tail from order 64. The trapezoidal bound \(2M/(e^{N\sigma}-1)\) for the analytic truncated integrand at \(N=256,\sigma=1/2\) follows directly by summing its aliased Fourier coefficients. The same estimate with the differentiated exponential controls the derivative. Rounding and both errors are included in the interval comparisons.

The residual and its \(t\)-derivative converge uniformly on the displayed interval for the varying true data. The actual true center supplies the exact zero at \(t=0\); a nonzero zero is excluded by the strict derivative near zero and the uniform positive margin elsewhere. Thus the rival has the true center. Both solids now fit in a disk of radius \(1+o(1)\) about that center. In character eight all angular orders have magnitude at least eight, and \(j_{8,1}\ge(16\cdot9^2\cdot10)^{1/4}>10.66\). Here \(\sum_{h\ge1}j_{m,h}^{-4}=[16(m+1)^2(m+2)]^{-1}\), obtained by matching the constant through quartic terms of the Bessel series and its product. The common cyclic character theorem excludes the discrepancy. This is a genuine noncircular family, for example \(r=1+\epsilon\cos(16\theta)\) with sufficiently small nonzero \(\epsilon\), and also allows smooth perturbations without uniformly bounded slopes.

**Every compact positive band.** Normalize \(R=1\). Suppose there are failures with true hosts tending to the disk, \(q_j\to\infty\), and \(k_j\) in a compact positive band. Pass to \(k_j\to k>0\). The true centers again approach zero: take a power of each generator of angle tending to \(\pi\); the bounded center limit is then a half-turn center of the reference disk. Translate and rotate as above. Eventual burial again puts rival centers in a common compact ball. Any limit \(b\) passes (1)–(2) for the disk column at **every** rotation: each angle is a limit of elements of the \(q_j\)-grids, the measured columns converge uniformly, and all the identities are continuous. Experiment 2 gives \(b=0\).

It remains to exclude two centers coalescing at zero. Choose an angle with \(\sin\alpha\ne0\) and nonzero reciprocal disk sample, and approximate it on the grids. By (1), the transverse differences belong to lattices with step bounded below. The differences tend to zero, so they vanish exactly for large indices. In the longitudinal direction there is at least one rotation angle at which the derivative in \(t\) of the complex residual of (2) is nonzero at the origin. To prove this last fact, suppose all such derivatives vanish. The centered disk profile along a trial center \(td\) is \(f_t(\phi)=e^{ikt(\cos\phi-1)}f_0(\phi)\), and remains even. Its Fourier coefficients \(c_n(t)\) at \(t=0\) satisfy (4). Writing \(a_n(t)=1+i c_n(t)/2\), all the differentiated optical equations would give \(\partial_t|a_n|^2=0\) for every \(n\) there. Meanwhile
\[
 \partial_t a_n=ik[(a_{n+1}+a_{n-1})/2-a_n],\qquad |a_n(0)|=1 .
\]
Consequently \(\Im(\bar a_n a_{n+1})=\Im(\bar a_{n-1}a_n)\) at every index. The common value is zero since \(a_n\to1\). All neighbor ratios are \(\pm1\), whence all \(a_n=\pm1\) and eventually \(a_n=1\). This forces the disk far field to have finitely many Fourier modes, contrary to \(c_n=4iJ_n(k)/H_n^{(1)}(k)\) and \(J_n(k)\sim(k/2)^n/n!\) at fixed positive \(k\).

Choose a real projection of the residual with nonzero derivative at that rotation and approximate the rotation on the grids. Uniform derivative convergence gives strict monotonicity near zero. Since the true center is an exact root there, so is the rival center only if it coincides. Finally character \(p=\lfloor q_j/2\rfloor\) has all angular orders at least \(p\) in magnitude. Its Dirichlet energy/mass quotient in a radius-\(1+o(1)\) disk is at least \(p^2/(1+o(1))^2\), tending to infinity. This rules out the proposed discrepancy and proves the asserted uniform band and shape neighborhood by contradiction.

**What worked.** A candidate can have unboundedly many symmetric satellites, so the earlier near-disk moving-center argument with bounded component count does not apply. The full angular optical tests identify its center before the common-domain eigenvalue comparison. **Where it stops.** A rival with no prescribed finite rotation symmetry supplies no rotated columns. The explicit order 16 concerns \(kR\) near 10; the arbitrary-band order and neighborhood are qualitative.
