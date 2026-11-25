# Exact recovery of finite equivalent point sources at one frequency

Let \(k>0\) and suppose the measured projected angular pattern admits a finite representation
\[
                    Q(\omega)=\sum_{j=1}^M a_j e^{-ikx_j\cdot\omega},
                    \qquad \omega\in S^{n-1},\quad n\ge2 .
\]
The points are distinct and the nonzero weights may be real with both signs. The count is unknown. The output here is the finite atomic representative of the angular data. Other non-atomic distributions can give the same pattern. The procedures below use exact noiseless traces of analytic functions, or equivalently their values on a set with an accumulation point in an observed one-dimensional parameter interval. Integrals, matrix ranks, algebraic roots and equality tests on exact real constants are mathematical oracles. No finite-precision stopping or stability claim is made. [Use of the atomic representative in the soft obstacle problem](soft-room-real-phase-reconstruction.md)

## Experiment 1. Recover a plane projection, including ties in exposed positions

On any one great circle select an orthonormal basis \(p,q\) of its plane and write \(w=e^{i\theta}\), \(\omega=p\cos\theta+q\sin\theta\). Combine atoms with equal projected point, discarding cancellations. With \(z=x\cdot p+i x\cdot q\) and \(\lambda=-ik\bar z/2\), the holomorphic continuation to \(\mathbb C^*\) is
\[
                f(w)=\sum_\lambda a_\lambda
                     \exp(\lambda w-\bar\lambda/w).
\]
If the circle norm \(\int|f(e^{i\theta})|^2d\theta\) vanishes there are no surviving projected atoms. Otherwise recover \(h=\max_\lambda\Re\lambda\) exactly as
\[
                h=\lim_{T\to\infty}\frac1{2T}
                           \log\int_T^{T+1}|f(t)|^2\,dt .
\]
Indeed \(e^{-ht}f(t)\) on this interval is, up to a uniform \(O(T^{-1})\) and smaller exponentials, \(\sum_{\Re\lambda=h}a_\lambda e^{it\Im\lambda}\). Its squared interval norm is bounded above and below: the distinct-frequency Gram matrix on \([0,1]\) is positive definite and changing \(T\) only multiplies the coefficients by unit complex phases. The bounded factor \(e^{2h(t-T)}\) does not affect the limit.

Put \(g(t)=e^{-ht}f(t)\). For each \(\ell=0,1,\ldots\), the exact real moments
\[
 s_\ell=\lim_{T\to\infty}\frac1T\int_1^T
              \overline{g(t)}(i^{-1}\partial_t)^\ell g(t)\,dt
       =\sum_{\Re\lambda=h}|a_\lambda|^2(\Im\lambda)^\ell
\]
follow by differentiating the finite sum and averaging its oscillatory cross terms. Differentiation of \(\exp(-\bar\lambda/t)\) changes the asymptotic by \(O(1/t)\) for each fixed order. The positive Hankel matrices \((s_{\ell+r})_{0\le\ell,r\le j}\) are positive definite until \(j\) reaches the unknown number of distinct frequencies on that line. Their first singular member supplies the monic annihilating polynomial with those frequencies as roots, by the real Vandermonde factorization. At each root \(\beta\) the signed or complex weight is the ordinary Bohr coefficient \(\lim_{T\to\infty}T^{-1}\int_1^T g(t)e^{-i\beta t}dt\). Subtract the resulting entire terms \(a_\lambda\exp(\lambda w-\bar\lambda/w)\) and repeat. At least one atom disappears each time, and an exact circle-norm test ends the procedure. In two spatial dimensions this gives the original source. In higher dimensions it gives precisely the signed projected measure.

**What worked.** The squared weights in the moment sequence defeat oscillatory cancellations even if every atom on a supporting line has the same exponential growth rate. The subsequent linear Bohr coefficients retain the signs. An undifferentiated logarithmic derivative on a tied ray need not converge.

## Experiment 2. Finite great-circle queries cannot recover arbitrary signed sources in dimension three or higher

Let \(P_1,\ldots,P_s\) be any finite collection of the observed two-dimensional planes. Choose \(v_j\in P_j^\perp\setminus\{0\}\). They can be taken so small, and in sufficiently rapidly decreasing lengths, that all their subset sums are different and lie in an arbitrary small ball. For example choose them recursively to avoid the finitely many existing differences of subset sums. Then
\[
                  \nu=(\delta_0-\delta_{v_1})*\cdots*
                         (\delta_0-\delta_{v_s})
\]
is a nonzero finite signed source and \(\widehat\nu=0\) on every \(P_j\), at every radial frequency. Translation places the ambiguity inside any prescribed nonempty open source enclosure. For a deterministic adaptive great-circle strategy that terminates on some baseline signed source, perform the construction using the finite list of planes on that very transcript and add a translated \(\nu\) to the baseline. The new signed source produces the identical transcript. This also precludes finite ordinary angular point samples, even in dimension two, by using vectors perpendicular to the sampled directions themselves. For any fixed collection of planes the positive and negative parts of \(\nu\) separately give two positive measures with exactly the same data.

There are two informative changes of assumptions. If the weights of the unknown source are all positive, use \(\lceil n/2\rceil\) coordinate planes covering the coordinate axes. The recovered projected coordinate lists give a finite Cartesian grid containing every true point, because no projection can cancel a positive atom. Choose one more plane that is injective on that grid: its first direction can be chosen proportional to \((1,t,\ldots,t^{n-1})\) with an integer \(t\) avoiding the finitely many roots from grid-point differences. Its circle determines every original point and weight. The additional choice depends on the first observations. This also works for complex weights in a common open halfplane. With a known upper count \(M_0\), a fixed set of \((n-1)(2M_0-1)+1\) planes can instead guarantee injectivity for signed measures of at most \(M_0\) atoms. Take planes containing the moment-curve directions above for distinct real \(t\). At any fixed point of a nonzero difference with support of size at most \(2M_0\), all projections cannot hide its weight: coincidence with any other point in the first projected coordinate eliminates at most \(n-1\) chosen directions.

**What worked.** A projection can erase the entire signed measure, even if consecutive measurement planes are chosen from previous answers. Positivity gives a finite grid that can be verified with a final adaptive projection; a priori bounded count also gives a finite angular workaround.

## Experiment 3. One specified rational sampling curve gives full-dimensional signed recovery

Use stereographic coordinates and real parameter \(t\) in any nondegenerate compact interval. In \(\mathbb R^{n-1}\) put \(s(t)=(t,t^2,\ldots,t^{n-1})\) and set
\[
     \omega(t)=\frac{(2s(t),\,1-|s(t)|^2)}{1+|s(t)|^2}.
\]
In complex continuation \(|s(t)|^2\) denotes the polynomial \(\sum_{j=1}^{n-1}t^{2j}\) obtained from its real values. This curve is real and on the unit sphere for real \(t\). No nonzero \(b\) has \(b\cdot\omega(t)\) constant: after clearing the denominator, the constant coefficient gives \(b_n=C\), the highest coefficient gives \(-b_n=C\), and the remaining monomials give all other coefficients zero. In dimension two this is an ordinary circle arc; in higher dimensions it is not a great circle.

Write \(r_x(t)=-ik x\cdot\omega(t)\). For distinct real \(x\), the rational functions \(r_x\) differ by nonconstant rational functions. Their exponentials are linearly independent **over \(\mathbb C(t)\)**. If a rational relation of minimum length existed, divide it by one term to make the last term 1. Differentiate. Minimality forces every other rational multiplier \(p\) to satisfy \(p'+(r_x-r_y)'p=0\). Hence \(p\exp(r_x-r_y)\) is a nonzero constant germ, impossible: the exponential of a nonconstant rational function has an essential singularity at a pole or at infinity and cannot be rational. This proof includes a possible atom at the origin.

Let \(f(t)=Q(\omega(t))\). Each derivative \(f^{(\ell)}\) lies in the \(M\)-dimensional rational linear span of the exponentials. Consequently some nonzero polynomial-coefficient operator \(L=\sum_{\ell=0}^m P_\ell(t)\partial_t^\ell\) annihilates \(f\). It can be obtained without knowing \(M\). Enumerate orders and coefficient-degree pairs \((m,d)\) by increasing \(m+d\); compute the Hermitian Gram matrix in \(L^2\) of the finite collection \(t^h f^{(\ell)}(t),\ 0\le h\le d,\ 0\le\ell\le m\). A null vector gives the coefficients of \(L\). Vanishing in the Gram norm implies vanishing on the full interval by analyticity. The search terminates for any promised finite source; the zero function is recognized separately by its interval norm.

To extract the atom locations from **any** nonzero annihilator thus found, put \(R_0(t,x)=1\) and \(R_{\ell+1}=\partial_tR_\ell+(\partial_t r_x)R_\ell\). Then
\[
              e^{-r_x(t)}L(e^{r_x(t)})=\sum_\ell P_\ell(t)R_\ell(t,x).
\]
Its coefficients are rational in \(t\) and polynomial in the real vector \(x\). The rational linear independence proves that this expression vanishes identically at **each true atom separately**. Clear a common denominator depending only on the prescribed curve, and set every coefficient of the resulting polynomial in \(t\) equal to zero, real and imaginary parts. This finite polynomial system in \(x\) has a finite real zero set: all the corresponding linearly independent functions \(e^{r_x}\) solve the order-\(m\) scalar ordinary differential equation on a subinterval avoiding the zeros of its leading coefficient, whose complex solution dimension is \(m\). The real zero set can therefore be extracted by exact real polynomial elimination. The candidate list has at most \(m\) elements. Recover the weights by solving its ordinary positive-definite exponential Gram system against \(f\), discard any zero coefficients, and retain the original real signed weights. This proves full-dimensional deterministic reconstruction from a single selected nonplanar sampling curve.

For verification when no finite-source promise is made, the recovered exponential sum can be compared with the original full sphere by its exact squared residual norm. Agreement on this single curve proves uniqueness **within the finite-source class**. An arbitrary real analytic pattern in dimension \(n\ge3\) can vanish on a curve without vanishing everywhere; a finite termination guarantee for rejecting an arbitrary pattern is absent.

**What worked.** A differential annihilator with rational coefficients forces all individual point-source exponentials into its finite-dimensional solution space. Rational spherical parametrization turns the atom search itself into a finite real algebraic problem. The required continuum angular information and exact rank tests are stronger than finite evaluations with finite precision.

The one-variable rational-exponential independence used here is also Theorem 2.1 of Konrad Engel's paper; its proof of Theorem 2.2 uses rational curves through affinely independent points to establish independence for Fourier restrictions. The differential-operator extraction above gives the unknown-count reconstruction for constant atomic amplitudes. [Engel, *An identity theorem for the Fourier transform of polytopes on rationally parameterisable hypersurfaces*, §2](https://arxiv.org/pdf/2008.00935#page=4)

## Experiment 4. The real projection angle can itself be unknown

If \(A,B\) are the two measured real-source projections on the sampling curve, write \(f_\alpha=A\cos\alpha+B\sin\alpha\), with real \(\alpha\) modulo \(\pi\). For any tested \(m,d\), the Gram determinant from Experiment 3 is a finite trigonometric polynomial in \(\alpha\). If it is not identically zero, it has finitely many projective-angle roots. For each root obtain the actual differential annihilator and finite candidate atom list, solve the weight system, and check exact residuals. A zero curve restriction is handled by the zero atom list and a full-sphere residual test.

If the determinant is identically zero, both \(A\) and \(B\) individually satisfy polynomial-coefficient linear ordinary differential equations, by specializing at \(0,\pi/2\). There is one common nonzero annihilator: all derivative pairs \((A^{(\ell)},B^{(\ell)})\) lie in a finite-dimensional \(\mathbb C(t)\)-space by reducing each entry with its respective equation. It is found by enumerating the nullspaces of the sums of the Grams for the two entries. The finite atom set extracted from this common annihilator includes all possible atoms for **every** angle admitting the representation. Project \(A,B\) off the span of those exponentials, then find the kernel of the real two-by-two residual Gram. If full-sphere data are used, use the same actual exponentials on the sphere and project there instead; this verifies the assertion globally and includes the requirement of real weights by taking a real linear span. The kernel specifies all qualifying real phase lines.

Under the promise that at least one real phase has a globally atomic pattern, the overall search finds such a phase after finitely many pairs \(m,d\). Any second independent qualifying phase makes both \(A,B\) globally finite sums and hence yields a common annihilator and the all-phase situation. Finding a first qualifying phase alone, without such a common finite certificate, does not establish that there is no second one.

**What worked.** The projection angle enters the finite Gram tests algebraically. An identically singular Gram pencil is resolved by a common scalar operator instead of requiring a search over a continuum of possible angles.

## Experiment 5. Two signed atoms and three invisible coordinate projections

The [standard-library check](atomic_curve_check.py) samples the three-dimensional curve and the first two derivatives of a signed test signal \(f(t)=a+b\exp(-i x\cdot\omega(t))\) with an atom at the origin and another at an unknown point. Here the differential annihilator has a particularly simple reduction: wherever \(f'\ne0\),
\[
                        -\Im(f''/f')=x\cdot\omega'(t).
\]
Three independent curve tangents identify \(x\), after which \(f'\) and \(f\) at one address identify the weights. At \(t=0,1,1/2\) the test returned \(x=(1,2,3)\) and weights \(-2,3\) to errors below \(10^{-12}\). The same script constructs the signed eight vertices formed from the three perpendicular vectors of the coordinate planes. All three projected atomic measures cancel exactly by rational arithmetic. On the prescribed nonplanar curve the same source already has angular magnitude \(0.782244\) at \(t=1/2\).

**What worked.** Known analytic derivatives isolated all three coordinates in this two-atom example, whereas whole coordinate circles missed the separate signed-cube example completely. The short test assumes one atom at the origin and checks the closed-form reduction. The general unknown-count proof uses the polynomial-operator Gram stage above; it is not a finite-noisy-sample implementation.
