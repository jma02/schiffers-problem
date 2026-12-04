# Certifying conormal sign changes from 36 noisy receivers of one far-field column

At \(k=129/20\), take the asymmetric planar sound-soft obstacle
\[
 \rho(\theta)^3=1+10^{-10}(3+\cos2\theta+\cos3\theta+\sin3\theta).
\]
For every prescribed single incident plane wave, **36 equally spaced complex far-field values suffice to certify at least 12 cyclic conormal sign reversals for every real pressure projection, and at least 14 for some projection**. The readout tolerates independent absolute errors of \(3\cdot10^{-6}\) in the normalized receiver samples specified below. The same conclusion holds for the whole \(C^2\) radial class \(1\le\rho\le1+2\epsilon,\ |\rho'|\le3\epsilon,\ \epsilon=10^{-10}\). The [interval verifier](finite_native_flux_check.py) gives an error below \(0.011081\) for the reconstructed sign test. This finite measurement conclusion concerns the reference conormal. Excluding actual matching rivals subsequently uses equality of the full far-field columns, as in [the boundary sign proof](winding-test.md).

## 1. A finite Fourier-moment test on any regular planar Jordan wall

Let \(p(\theta)=q(x(\theta))|x'(\theta)|\), where \(q=\partial_\nu U\) is the complex native conormal, \(x\) is any regular orientation-preserving \(2\pi\)-periodic wall parametrization, and \(\hat p_n=(2\pi)^{-1}\int p(\theta)e^{-in\theta}d\theta\). Multiplication by a fixed nonzero complex constant only changes the calibration of real projections. For an integer \(N\ge1\) set
\[
 V_Np(\theta)=\sum_{|n|\le N} b_n\hat p_n e^{in\theta},
 \qquad b_n=\frac{(N!)^2}{(N+|n|)!(N-|n|)!}.
\]
For any real projection of \(p\), the number of strict cyclic sign reversals of its de la Vallée Poussin mean \(V_Np\) is at most the number for the original projection. This is the cyclic variation-diminishing theorem of Pólya and Schoenberg. The convolution kernel is the positive normalized multiple of \(\cos^{2N}(\theta/2)\). In particular a cyclically alternating list of signed values of the *computed polynomial* certifies the same count for the true wall without estimating the pointwise difference from its mean. Only its finitely many moments are used. [Pólya and Schoenberg, *Remarks on de la Vallée Poussin Means and Convex Conformal Maps of the Circle*, Theorem 1 and §3](https://msp.org/pjm/1958/8-2/pjm-v8-n2-p11-p.pdf)

This test eventually detects every strict sign pattern. As \(N\to\infty\), these normalized positive kernels form an approximate identity, so \(V_Np\to p\) uniformly for continuous \(p\). Given finitely many strict alternating samples, take \(N\) large enough to preserve their signs. If every projected phase has at least \(2m\) strict reversals, continuity of each finite witness in the phase and compactness of the target phase circle give one \(N\) and finitely many angular tests for all phases. For finitely many test angles, the signs change only when a tested complex value projects to zero; alternatively use closed phase intervals and strict margins as in the verifier. This completeness is for arbitrary regular Jordan walls, including noncircular ones.

A short all-phase sufficient condition requires only \(2m+1\) complex native pairings. Identify a complex value with its two-component real vector and write its \(m\)-th mean as \(V_mp=c_0+\sum_{n=1}^m M_n(\cos n\theta,\sin n\theta)^T\), where the real \(2\times2\) matrices include the known weights \(b_n\). If
\[
            s_{\min}(M_m)>|c_0|+\sum_{n=1}^{m-1}s_{\max}(M_n),
\]
then **every** real projection of the native field has at least \(2m\) cyclic sign reversals. For a unit target vector \(v\) the last harmonic has amplitude \(|M_m^T v|\), while the whole remaining part is bounded by the right-hand side. Its \(2m\) alternating extrema therefore keep their signs, and variation diminution transfers the count. This is the two-real-phase version of the classical dominance criterion for one scalar Fourier series. It can be checked directly with interval singular-value bounds. The near-disk experiment uses the more flexible full-polynomial test.

**Access to the moments.** A general boundary Fourier moment is an exact native conormal pairing. For a known host it can also be calculated by an independent outgoing exterior Dirichlet solve with boundary trace \(e^{-in\theta}\): Green's identity cancels the outgoing–outgoing part and pairs the imposed boundary signal with the single physical incident wave. The resulting adjoint solve is additional information about the proposed host. An arbitrary Fourier wall moment need not itself be a single receiving direction of the original far-field column. The next experiment gives a direct calibration using only that column for the explicit class above. [Completeness and resonance obstruction for general finite receiver tests](finite-receiver-sign-completeness.md)

**What worked.** The finite mean prevents false sign reversals from Fourier ringing. Plain Fourier truncation does not have this property. **Limit.** The theorem concerns cyclic counts; it need not assign the recovered reversals to prescribed boundary points or a chosen small arc.

**A certified dual quadrature, including at interior resonances.** On a known star-shaped wall of length \(\mathcal L\) with \(x\cdot\nu\ge\beta>0,\ |x|\le R\), the exterior multiplier for the outgoing correction with trace \(-e^{ikd\cdot x}\) gives the native a priori bound
\[
 C_q=\sqrt{\mathcal L}\,[k+(2R/\beta+\sqrt{R/\beta})k
                              +2(1/2+kR)/\beta]\ \ge\|q\|_{L^2(ds)}.
\]
For any real or complex target trace \(\psi\), choose an outgoing trial \(W\) with all its point sources inside the proposed solid; its far amplitude \(W^\infty\) is explicit. Then
\[
 \left|\int_\Gamma q\,\psi\,ds-\frac{W^\infty(-d)}{c_k}\right|
      \le C_q\,\|\psi-W|_\Gamma\|_{L^2(ds)},\qquad
 c_k=e^{i\pi/4}/\sqrt{8\pi k}.
\]
Indeed the single layer of \(q\) equals the incident plane inside the solid, by the distributional representation of the zero-extended total field. For \(W=\Phi_k(\cdot-y)\) one has \(W^\infty(-d)=c_k e^{ikd\cdot y}\), and summing the sources proves the exact trial pairing. Equivalently use the exterior Green identity, which also permits any smooth outgoing trial. Thus a finite list of V-mean values can be verified using only a boundary *value* residual for each trial, its explicit far value in one direction, and the same real-frequency shape constant \(C_q\). There is no flux evaluation on the true wall. The adjoint trials are numerical calibrations for a known proposed shape, not additional physical illuminations. Conversely, to use actual native raw receiver values directly, approximate the target trace by a finite sum of receiving plane waves and multiply its \(L^2\) residual by the same \(C_q\). The exterior-source and native-receiver trial spaces have different behavior at an interior Dirichlet eigenvalue. [Multiplier proof](../scratchpad/winding-error.md)

## 2. Calibrate the moments against the actual far field

Let \(c_*=-2i/\pi\), and now use the scaled density \(p=q(x(\theta))|x'(\theta)|/c_*\). With the outgoing convention \(U^s(x)\sim e^{ik|x|}F(\arg x)/\sqrt{|x|}\), define the normalized native response
\[
 A(\beta)=\frac{-\sqrt{8\pi k}\,e^{-i\pi/4}}{2\pi c_*}\,F(\beta)
      =\frac1{2\pi}\int_0^{2\pi}p(\theta)
                  e^{-ik\rho(\theta)\cos(\beta-\theta)}\,d\theta .
\]
This follows from the outgoing single-layer representation of a zero-Dirichlet obstacle with exterior normal derivative \(q\). Let \(A_j=A(2\pi j/M)\) and allow \(\max_j|\widetilde A_j-A_j|\le e\). For \(|n|\le L<M/2\) form
\[
  h_n=\frac{\sum_{j=0}^{M-1}\widetilde A_j e^{-2\pi i nj/M}}
                  {M(-i)^n J_n(k)},\qquad
  P(\theta)=\sum_{|n|\le L} b_n h_n e^{in\theta} .
\]
All denominators used below are nonzero. On a noncircular polar wall the \(n\)-th exact angular receiver coefficient has the radial factor \(J_n(k\rho(\theta))\), and discrete sampling additionally aliases indices \(n+\ell M\). If \(R=1+2\epsilon,\ Q=(2\pi)^{-1}\int|p|\), then Jacobi–Anger and \(|J_j(kr)|\le(kR/2)^{|j|}/|j|!\) give
\[
 |h_n-\hat p_n|\le Q\sup_{1\le r\le R}\left|\frac{J_n(kr)}{J_n(k)}-1\right|
              +\frac{e+Q T}{|J_n(k)|},\qquad
 T=\frac{2(kR/2)^{M-L}}{(M-L)!\,[1-(kR/2)/(M-L+1)]}.
\]
Each term outside the retained receiver order is dominated by the two-sided factorial tail starting at \(M-L\). The coefficients of negative index obey \(J_{-n}=(-1)^nJ_n\). This estimate controls finitely many native flux functionals by actual plane-wave receivers with no pointwise estimate for the true \(q\).

For this shape class the earlier [disk comparison](winding-example.md) gives two useful physical \(L^1\) estimates. The unit-disk scaled density oriented along incidence is
\(S(\theta)=\sum_{n\ge0}(2-\mathbf1_{n=0})i^n\cos(n\theta)/H_n^{(1)}(k)\); rotate its argument for other incidences. Uniformly in incidence,
\[
        Q<1500,\qquad t=\frac1{2\pi}\int|p-S|\,d\theta<0.00004 .        \tag{1}
\]
Indeed the outgoing correction \(w=U_D-U_0\) has \(\|\partial_\nu w\|_{L^2(ds)}<500000\epsilon\) and the wall has length below 7. The explicitly known disk solution has \(|\partial_{\nu_D}U_0|<810\), mismatch to its disk derivative at the same angle at most \(13000\epsilon\), and \(|\partial_r U_0(1)|<800\). The speed changes by at most \(3\epsilon\). Therefore \(Q\le (7\cdot810+\sqrt7\,500000\epsilon)/4\) and
\[
      t\le [\sqrt7\,500000\epsilon+7\cdot13000\epsilon
                              +2\pi\cdot800\cdot3\epsilon]/4
                              <3.573\cdot10^{-5}.
\]
There is no assumed maximum norm for the unknown conormal error.

**An elementary two-receiver sufficient test on an arbitrary wall.** In a receiver direction \(\omega\), suppose the projection of the whole host lies in \([c-W/2,c+W/2]\) with \(kW<\pi\). Recover the two complex native moments \(C=\int q\cos(k(\omega\cdot x-c))\,ds\) and \(S=\int q\sin(k(\omega\cdot x-c))\,ds\) from the raw antipodal receiver pair. For any unit \(a\), the single inequality
\[
      |\Re(aS)|>\tan(kW/2)\,|\Re(aC)|
\]
certifies both signs of \(\Re(aq)\), regardless of the norm of any candidate density. A one-sign density would obey the reverse weak inequality since the cosine is positive throughout the wall. As an immediate existence test, unequal intensities \(|F(\omega)|\ne|F(-\omega)|\) imply \(\Im(\bar C S)\ne0\), so choosing \(a\) to annihilate \(\Re(aC)\) gives a nonzero left side. With several antipodal pairs and their known strips, checking that these strict inequalities cover all \(a\) certifies both signs in *every* projection. This strip test detects two signs; greater cyclic counts use the variation-diminishing test.

## 3. Two receiver counts and their error budgets

Fix \(N=128\). Then \(\sum_{|n|\le N}b_n<21\). Throughout \(|n|\le48\) the verifier bounds \(k\sup_{k\le z\le kR}|J_n'(z)|<100|J_n(k)|\). Thus the first error term for each retained coefficient is at most \(200Q\epsilon\).

**A coarse \(M=128,\ L=48\) readout.** Bound each omitted \(|\hat p_n|\) by \(Q\). The entire discarded contribution to \(V_Np\) is less than \(0.000026\). The alias bound, radial correction and omitted orders together give \(\|P-V_Np\|_\infty<0.000628\) for exact samples. This estimate uses only the first prior in (1). Its noise multiplier \(\sum_{|n|\le48} b_n/|J_n(k)|\) is \(1.4722\cdot10^{29}\) rounded up, illustrating the poor conditioning at high orders.

**A noise-tolerant \(M=36,\ L=12\) readout.** Use (1) to bound the unresolved moments by \(|\hat p_n|\le |H_{|n|}^{(1)}(k)|^{-1}+t\). With \(e\le3\cdot10^{-6}\) the rigorous bound is
\[
\begin{split}
 E=\|P-V_Np\|_\infty
 &\le 200Q\epsilon\sum_{|n|\le N}b_n
       +(e+QT)\sum_{|n|\le12}b_n/|J_n(k)|\\
 &\quad +2\sum_{n=13}^{N} b_n\left(|H_n^{(1)}(k)|^{-1}+t\right)
       <0.011081 .
\end{split}
\]
The noise multiplier is less than \(1011\). The Hankel tail above order 35 is bounded by the negative-sign order recurrence for \(Y_n(k)\), as in the earlier disk certificate. The stated normalized noise corresponds, for example, to independent absolute errors \(\le9\cdot10^{-7}\) in the unscaled complex far-field amplitude \(F\) at the 36 prescribed receiver angles.

**Checking the signs.** At angles \(j\pi/120,\ 1\le j<120\), and in 96 closed phase intervals covering \([0,\pi]\), the exact disk \(V_NS\) has at least six strict sign reversals on the open upper half-circle for every projection, and seven for some. The checked signs have absolute projected margin greater than \(0.03\). Reflecting the disk witnesses and shifting them by the incident angle gives at least 12, respectively 14, strict *cyclic* reversals, with the same margins. The reference oval itself is not reflected. Its mean is within \(21t\) of that disk mean, and \(0.03-21t>2E\) in both readouts. Hence at every one of the signed witness sites the actually reconstructed \(P\) has the correct sign by a margin exceeding \(E\), even in the 36-receiver error model. The observed margin certifies the corresponding finite-mean sign, and variation diminution gives the true conormal count. In a common chamber this yields at least seven real nodal domains for every scalar phase and eight for at least one by the planar alternating-star argument.

**What worked.** Keeping twelve receiver Fourier orders and bounding the *sum* of discarded mean coefficients is much better conditioned than trying to recover 48 wall moments separately. This is a finite deterministic test on actual data from one illumination. **What remains.** The 36-sample calibration uses the quantitative \(L^1\) prior for the specified near-disk class. It gives no general 36-receiver uniqueness claim for two unknown scatterers.

Run the verifier with python-flint installed. The optional arguments **--samples normalized.csv --direction-degrees 0** read a column with the indicated incidence angle. The CSV has **real,imag** columns for the 36 normalized values at consecutive angles \(0,2\pi/36,\ldots,70\pi/36\); the quoted tolerance applies to complex modulus. The **--demo** option exercises the readout on synthetic disk values with deliberate signed \(10^{-6}\) perturbations in both components. These are also certified admissible noisy data for the nonsymmetric oval at amplitude \(10^{-14}\): its native response differs from the exact disk response by at most \(t/10^4+1500k(2\cdot10^{-14})\) via the plane-wave integral and the scaled \(L^1\) bound. The program bounds the decimal rounding and disk series tail as well. The run returns 12 changes in all target phases and 14 in some phase. This demonstration is a simulated measurement; the enclosure above also covers every actual dataset with the stipulated tolerance.

## 4. A positive-weight moment alternative

For a fixed nontrivial real scalar density \(v\) on a regular wall circle, a second complete finite criterion for at least \(2m\) strict sign reversals is the existence of a strictly positive real trigonometric polynomial \(g\) satisfying
\[
       \int g\,v=0,\qquad
       \int g\,v\cos(j\theta)=\int g\,v\sin(j\theta)=0
                                    \quad(1\le j<m).                    \tag{2}
\]
For the continuous physical conormal the zeros of any nontrivial projection are isolated, hence finite, by boundary unique continuation and the leading planar harmonic expansion. With fewer than \(2m\) sign switches, the product of \(\sin((\theta-t_i)/2)\) over the cyclic switch positions is a real trigonometric polynomial of degree \(<m\); there are an even number of factors. Choose its overall sign to agree with \(v\). This contradicts (2) by positivity. If there are no switches use a constant instead.

Conversely suppose there are at least \(2m\) strict switches and let \(Y(\theta)=v(\theta)(1,\cos\theta,\sin\theta,\ldots,\cos((m-1)\theta),\sin((m-1)\theta))\). The origin is interior to the finite-dimensional convex hull of its image. Otherwise some nonzero trigonometric polynomial of degree \(<m\) would satisfy \(vp\ge0\) everywhere. By continuity, \(p\) would vanish at all \(2m\) distinct sign switches, impossible by the polynomial root count. Finitely many vectors \(Y(\theta_i)\) still surround a ball about zero. Their integrals against translated positive approximate identity kernels, e.g. normalized \(\cos^{2N}((\theta-\theta_i)/2)\), converge to these vectors. For large \(N\) their convex hull still surrounds zero. Its nonnegative cone is therefore the whole moment space. Express \(-\int Y\) as a nonnegative combination of the smoothed vectors, and add those nonnegative kernels with their coefficients to the constant \(1\). The resulting strictly positive \(g\) satisfies (2). At any finite degree this tests finitely many native moments by linear equations and positivity of a trigonometric polynomial. The mean test in §§1–3 was simpler to implement with noisy samples.
