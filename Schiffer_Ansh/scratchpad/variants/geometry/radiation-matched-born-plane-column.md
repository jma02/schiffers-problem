# A real reciprocal radiation-matched sheet and a finite-binomial endpoint formula for an actual plane wave

Fix arbitrary smooth nested sound-soft obstacles \(K\Subset D\) in three dimensions, \(k>0\), and a single incident plane direction \(d\). Let \(Z\) map a prescribed Dirichlet trace on \(\Gamma=\partial D\) to its exterior outgoing far field. The positive surface interaction profile
\[
 Q=kZ^*Z=\Im\Lambda_{\rm ext}
\]
is fixed by \(D\). This is a real symmetric nonlocal smoothing operator. Indeed the outgoing Dirichlet-to-Neumann map is symmetric under bilinear transpose by reciprocity, and its Hermitian imaginary part is the displayed positive far-field Gram operator by radiation flux. The actual incident plane remains fixed throughout. The positive-order Taylor columns for the strength of this sheet are additional response data, or computations on a specified inner model.

There is a universal explicit binomial combination of its first \(N\) positive-order Born columns that converges to \(F_D-F_K\) with error \(O_{D,K,k}(\log N/(N\log\log N))\). The coefficient weights require neither the inner background nor a bound for its Green trace. The rate for this particular combination is sharp on a subsequence even for one fixed pair of concentric spheres. The angular plane source is distributional, a crucial difference from the unit-vector [finite-dimensional minimax calculation](../../one-born-confocal-cusp-and-matrix-obstruction.md).

## Angular identities and the summation

Let \(M=M_K\) be the inner-background single-layer trace on \(\Gamma\), \(B=ZM\) its far field, \(g=U_K|_\Gamma\) and \(\eta=\partial_\nu U_D\). The standard layer gluing gives \(M\eta=g\) and \(\Delta=F_D-F_K=-Zg\). With the product linear in the first entry, the exterior rotation of the Ewald identity reads
\[
 Z^*(4\pi\delta_d+2ik F_D)=\eta.
\]
Indeed the outgoing solution with trace \(f\) gives \(-{\cal P}_D(Zf)=\langle f,\eta\rangle\) where \({\cal P}_D(w)=-4\pi w(d)+2ik\int w\overline{F_D}\). The point evaluation acts on the smooth angular output of \(Z\). Define
\[
 X=k ZMZ^*,\quad U=I+2iX,\quad v=-(4\pi/k)\delta_d-2iF_D .
\]
Thus \(Xv=\Delta\). The identity \(\Im M=kM^*Z^*ZM\) gives \(\Im X=X^*X\), so \(U\) is an isometry. It is onto since it is a compact perturbation of the identity, hence unitary. For real positive sheet strength \(t\), the finite change is \(t X(I+tX)^{-1}\Delta\). This follows from the finite layer equation and \(ZMQ=XZ\); invertibility also follows from the real reciprocal transmission problem or the circle spectrum of \(X\). The Taylor coefficients \(b_j\) of this measured change satisfy
\[
 b_j=(-1)^{j-1}X^j\Delta=(-1)^{j-1}X^{j+1}v\quad(j\ge1).
\]
All these vectors are in ordinary angular \(L^2\), despite \(v\notin L^2\). For \(n=N+1\) put
\[
 \widehat\Delta_N=-\frac{1}{2in}\sum_{j=2}^{n}\binom{n}{j}(2i)^j(-1)^{j-2}b_{j-1}.
\]
Binomial expansion on distributions gives the **smooth** remainder \(\Delta-\widehat\Delta_N=(U^n-I)v/(2in)\): each nonconstant term contains a smoothing \(X\). The missing constant is essential. Treating the plane as a unit \(L^2\) vector would give an invalid error estimate.

Let \(P_L\) project onto round spherical harmonics of degrees \(\le L\). Unitarity on square-integrable inputs and telescoping the high part after its first application of \(U-I\) give
\[
 \|\Delta-\widehat\Delta_N\|_2\le \frac{\|P_Lv\|_2}{n}+\|X(I-P_L)v\|_2,
 \quad
 \|P_Lv\|_2\le \frac{2\sqrt\pi}{k}(L+1)+2\|F_D\|_2 . \tag{1}
\]
This uses \(\|P_L\delta_d\|_2^2=(L+1)^2/(4\pi)\) with ordinary angular area measure.

There is also a physical normalization check. Write \(S_J=I+ik\mathcal F_J/(2\pi)\) for the scattering matrix, with integral operator \(\mathcal F_J\) having kernel \(F_J(\omega,d)\). The known source distribution is exactly \(v=-(4\pi/k)S_D\delta_d\). Applying the preceding identities to the integral kernel, or integrating the plane-wave identity against arbitrary smooth incident densities, gives \(US_D=S_K\), hence \(U=S_K S_D^*\). The observations in the binomial estimator still consist of the jets at the one direction \(d\).

## Factorial suppression of the unresolved physical plane tail

The far representation of the exterior Dirichlet problem gives the kernel of \(Z\): \(Zf(\omega)=(4\pi)^{-1}\int_\Gamma f(y)\partial_\nu U_D(y,-\omega)dS_y\). The relevant adjoint kernel is its conjugate. The map from \(\omega\) to the wall conormal is
\[
 \partial_\nu e^{-ik\omega\cdot y}-\Lambda_{\rm ext}(e^{-ik\omega\cdot y}|_\Gamma).
\]
The fixed outer DtN map is bounded \(H^1(\Gamma)\to L^2(\Gamma)\). On the compact wall choose a ball of radius \(R\) about the fixed phase origin. Truncating the incident exponential's power series through degree \(l-2\) and including its one linear angular factor for each first physical derivative gives a polynomial in \(\omega\) of degree \(<l\). Its error in the conormal's \(L^2(\Gamma)\) norm is bounded by \(D_0^l/(l-2)!\), after increasing \(D_0=D_0(D,k)\). This follows by the elementary exponential remainder, with the same estimate for a tangential derivative of the trace. The measure of \(\Gamma\), metric and DtN norm are fixed. Conjugation preserves spherical polynomial degree.

Thus the degree-\(l\) projection of this kernel in \(L^2(S^2;L^2(\Gamma))\) is bounded by \(C D_0^l/(l-2)!\). The addition theorem upgrades to point evaluation at each fixed degree at cost \(\sqrt{(2l+1)/(4\pi)}\), by applying Cauchy–Schwarz to the boundary-valued harmonic coefficients. Summing the tail and using the same Hilbert–Schmidt estimate for the \(F_D\) portion gives, uniformly in \(d\), for \(L\ge2\),
\[
 \|Z^*(I-P_L)v\|_{L^2(\Gamma)}\le C_{D,k}(1+\|F_D\|_2)\exp[-L\log L+C_{D,k}L].
\]
The last term of (1) is bounded by \(k\|Z\|\|M_K\|\) times this explicit-type tail. Take \(L=\lceil2\log(n+e^e)/\log\log(n+e^e)\rceil\). This proves the asserted rate and, for any class with a proven common \(L^2\)-bound on its background trace \(M_K\), a uniform bound at fixed \(D,k\). The prefix of harmonics in (1) can also be optimized directly with any certified physical tail estimate. The binomial coefficients can amplify input errors; this is an exact-jet convergence statement.

For example the common trace norm has been proved for buried star-shaped soft obstacles, with the star center allowed to vary, and for arbitrary buried soft obstacles in the band \(k^2<\lambda_1(D)\). At larger frequencies and without a geometric prior the estimate retains its individual-model constants. [Uniform variational trace estimates, §§5–6](../../born-summability-output-factor-audit.md)

## Fixed genuine spheres show the rate of this estimator is sharp

Choose any concentric strictly nested spheres with radii \(a<R\), \(q\) now the specified nonlocal operator \(Q\), and the same single plane. For \(T_l(s)=j_l(ks)/h_l^{(1)}(ks)\), the round degree-\(l\) eigenvalue \(\zeta_l\) of \(U\) obeys
\[
 \zeta_l=\frac{h_l(kR)}{\overline{h_l(kR)}}\frac{\overline{h_l(ka)}}{h_l(ka)},\qquad
 |1-\zeta_l|=2|T_l(R)-T_l(a)|.
\]
Indeed the physical layer eigenvalue is \(ikR^2 h_l(kR)^2[T_l(R)-T_l(a)]\). The trace-to-far multiplier has modulus \([k|h_l(kR)|]^{-1}\), with a further factor \(R^{-2}\) in its squared operator norm from the boundary area. Consequently \(X_l=i h_l(kR)^2[T_l(R)-T_l(a)]/|h_l(kR)|^2\), as required. Fixed-argument high-order asymptotics give
\[
 |1-\zeta_l|\sim\frac{2(kR)^{2l+1}}{(2l-1)!!(2l+1)!!},
\]
because the high-degree inner term is smaller by \(O((a/R)^{2l+1})\). In particular for every large \(L\) and all \(l_0\le l\le L\) one has \(|1-\zeta_l|\ge\exp[-C L\log L]\), with fixed \(C,l_0\). [Fixed-order-in-argument large-degree Bessel estimates](https://dlmf.nist.gov/10.19)

Choose the integer \(M_L=\lceil 8e^{C L\log L}\rceil\). The geometric sum across integers \(M_L\le n<2M_L\) gives the average of \(|\zeta_l^n-1|^2\) at least \(2-4/(M_L|1-\zeta_l|)\ge1\) for each of these degrees. The degree-\(l\) part of \(v\) has squared norm bounded below by \(c_0 l\) for all large \(l\), by the plane delta's addition formula and the smoothness of \(F_D\). Orthogonality and averaging over the same \(n\) thus show that some \(n\in[M_L,2M_L)\) has \(\|(U^n-I)v\|_2\ge c_1 L\). Along this sequence the estimator error is at least \(c_2\log n/[n\log\log n]\). It follows that a universal \(O(1/N)\) rate for this exact binomial estimator is false even with the physical pair fixed. This lower bound does not exclude faster methods using other coefficients or taper designs.

In fact, since \(S_D\) is unitary and diagonal in round degree for a sphere, the identity for \(v\) gives the exact squared norm \((4\pi/k)^2(2l+1)/(4\pi)\) on every degree.

## An exact, computable residual from any finite number of observations

Keep the linear-first angular pairing and let \(m(a)=\langle a,v\rangle=-(4\pi/k)a(d)+2i\langle a,F_D\rangle\) for a smooth outgoing column. The first positive Taylor column alone gives the exact native squared discrepancy
\[
 E=\|\Delta\|_2^2=\Re m(b_1)+2\|b_1\|_2^2. \tag{2}
\]
Indeed a spectral value \(z\) of \(X\) has \(\Im z=|z|^2\), whence \(|z|^2=\Re z^2+2|z|^4\). Apply the normal functional calculus, first to the ordinary vector \(P_L v\). In the limit all the terms contain smoothing on at least one side. More explicitly, \(P_Lv\to v\) in \(H^{-2}(S^2)\), and \(X\) maps \(H^{-2}\) to \(H^2\) boundedly since each exterior far-map kernel is smooth and \(M_K\) acts boundedly on the wall. The \(H^{-2},H^2\) pairings and the square norms therefore pass to the limit. This argument applies to every identity below. The rational functions used here factor through \(X\) on both sides of any bounded \(L^2\) resolvent whenever their zero at the origin has order at least two.

For \(j\ge2\), the available vector \(a_j=X^jv=(-1)^{j-2}b_{j-1}\) gives its own exact correlation with the unknown \(\Delta\). Initialize \(h_1=E\) and use
\[
 h_j=\langle a_j,\Delta\rangle=(m(a_j)-h_{j-1})/(2i).
\]
This follows from \(2i z^j\bar z=z^j-z^{j-1}\bar z\). Orthogonal projection onto the span of the supplied \(a_j\)'s now uses only their known Gram matrix and these known pairings. The squared residual is exactly \(E\) minus the computed squared norm of that projection. This is valid for dependent readings too by choosing any basis of their span. As more exact Taylor columns are supplied, the nonnegative residual norms decrease to zero because the binomial formula already approximates \(\Delta\) in the same nested spans. This gives an a posteriori stopping test without estimating \(\|M_K\|\).

There is a version involving solely finite, lossless sheet strengths. Fix any real \(t\ne0\) and observe \(w_t=F_t-F_K\). Its multiplier on \(v\) is \(y=t z^2/(1+t z)\). Direct scalar identities on the spectral circle give
\[
 \begin{aligned}
 E&=\Re[(1/t-i/2)m(w_t)]+(1/2+2/t^2)\|w_t\|_2^2,\\
 (2i-t)\langle w_t,\Delta\rangle&=m(w_t)-t E. \tag{3}
 \end{aligned}
\]
For the first, clear \(|1+t z|^2\) in \(|z|^2=\Re[(1/t-i/2)y]+(1/2+2/t^2)|y|^2\) and use \(z^2/|z|^2=1-2|z|^2+2i\Re z\) for \(z\ne0\). For the second, multiply \((2i-t)y\bar z=y-t|z|^2\) by the denominator. In particular the apparent \(t^{-2}\) coefficient in (3) causes no divergence in the exact expression as \(t\to0\), because \(w_t=tb_1+O(t^2)\). With uncoated reference \(F_K\) supplied, even the squared norm in (3) can be obtained from one real-linear functional. The optical theorems for the lossless finite coating and the original background imply
\[
 \|w_t\|_2^2=(4\pi/k)\Im w_t(d)-2\Re\langle w_t,F_K\rangle.
\]
Consequently the first line of (3) is one explicitly calibrated real-linear receiver of \(w_t\) once the native \(F_K\) and specified outer \(F_D\) have been supplied. This identity is a redundancy and a consistency test when both full native patterns are already known.

Equations (3) provide the projection and its exact residual for any finite family of nonzero real strengths, with neither derivatives nor an a priori operator bound. If distinct strengths accumulate at any finite real value, the residual decreases to zero for each fixed model. In fact any \(q\) orthogonal to all the resulting vectors satisfies \(\langle w_t,q\rangle=0\) on a real sequence. The analytic resolvent provides a neighborhood of each real strength including zero, since no nonzero real number is a spectral value of \(X\). The identity theorem and continuation along the real interval give orthogonality to all Taylor vectors at zero. Their span contains \(\Delta\) in its closure. Specific noise tolerance for very close strength samples would need additional conditioning estimates.

## Rapid convergence of the computed orthogonal projection

In three dimensions the projection just described from the first \(N\) positive Taylor columns has residual bounded by
\[
 C_{D,k,K}\exp[-L\log L+C_{D,k}L],\qquad L=\lfloor\sqrt{\lfloor N/2\rfloor}\rfloor-1. \tag{4a}
\]
The leading exponential order is \(\exp[-(1/(2\sqrt2)+o(1))\sqrt N\log N]\). The estimator uses solely the actual supplied jets and known \(v\), and its error is measured exactly as above. A common bound on \(\|M_K\|\) suffices for uniformity. This improves on the explicit model-independent binomial combination, whose sphere lower bound applied to that combination alone.

To prove this, let \(m=\lfloor N/2\rfloor\) and let \(s_1\ge s_2\ge\cdots\) be the singular values of the compact normal \(X\). A finite-rank operator with at most \(m\) nonzero singular values gives exact recovery by the same argument with fewer factors. Otherwise form the ordinary polynomial
\[
 R(z)=z\prod_{j=1}^m(1+2iz-z^2/s_j^2).
\]
It has linear coefficient one and degree at most \(N+1\). On the spectral circle \(z^2=(1+2iz)|z|^2\) and \(|1+2iz|=1\). Therefore this single polynomial vanishes at every eigenvalue of modulus among the largest \(m\) singular values, including ties, and \(|R(z)|\le|z|\) at all remaining spectral values. Hence \((X-R(X))v\) is a trial element of the known jet span and its error is bounded by \(\|P_{|X|\le s_{m+1}}\Delta\|_2\). The symbols \(s_j\) enter only this comparison proof. The algorithm needs none of them.

The degree-\(L\) cutoff \(P_L\) has rank \((L+1)^2\le m\). The Hilbert–Schmidt kernel bound in the factorial-tail proof gives \(s_{m+1}\le\|X(I-P_L)\|\le C_{D,k}\|M_K\|\exp[-L\log L+C_{D,k}L]\). Spectral projections commute with \(X\), whence
\[
 \|P_{|X|\le s_{m+1}}\Delta\|\le s_{m+1}\|P_Lv\|+\|X(I-P_L)v\|.
\]
Absorb the linear prefactor in the exponential to obtain (4a). The potentially large monomial coefficients in \(R\) do not enter the exact-data error bound.

The same comparison works with any \(N\) distinct finite nonzero real strengths in a fixed bounded interval, or any distinct passive strengths \(t_j=-iT_j\), \(T_j>0\). Put \(D_N(z)=\prod(1+t_jz)\). The rational residual \(R(z)/D_N(z)\) is admissible because \(z-R(z)/D_N(z)\) has numerator divisible by \(z^2\) and total numerator degree at most \(N+1\). Partial fractions express it in the basis \(t_jz^2/(1+t_jz)\). At passive strengths \(|D_N(z)|\ge1\) on the entire spectral circle. For bounded real strengths, \(\sup_{|z|\le s_{m+1}}|D_N(z)|^{-1}\le\exp(2N\max_j|t_j|s_{m+1})\le2\) for all sufficiently large \(N\) by the singular value bound. The exceptional large eigenvalues are roots of \(R\). Thus these finite-strength spans also give the rapid rate (4a), with their exact orthogonal residual obtained from (3) or its passive analogue below. Clustering strengths can make the supplied Gram matrix extremely ill-conditioned with noisy data.

## One passive-sheet power, uniform relative bounds and scalar extrapolation

Take \(t=-iT\) with \(T>0\), let \(F_t\) be the actual transmitted far column and define its absorption cross-section \(A_T=(4\pi/k)\Im F_t(d)-\|F_t\|_2^2\). Then
\[
 \boxed{A_T=T\|F_D-F_t\|_2^2=T\|(I-iTX)^{-1}\Delta\|_2^2.} \tag{4}
\]
For a direct proof, write \(g_t\) for the finite-coated total trace on \(\Gamma\). The radiated change to the soft reporting obstacle has far field \(F_D-F_t=-Zg_t\). Standard surface flux balance amounts in this normalization to \(A_T=-(\Im t/k)\langle Qg_t,g_t\rangle\), giving (4). Independently the angular scattering matrix is \(\big(I+(t+2i)X\big)(I+tX)^{-1}S_D\). The normalized multiplier loses squared modulus \(4T|z|^2/|1-iTz|^2\), and the smooth difference of the incident and outgoing squared-norm forms on \(v=-(4\pi/k)S_D\delta_d\) is \(4A_T\). This checks the constants and signs.

Now \(|1-iTz|^2=1+T(T+2)|z|^2\) on the spectral circle and \(|z|\le1\). For every buried \(K\), every \(k\), and every \(T>0\), one finite scalar power obeys
\[
 \sqrt{A_T/T}\ \le\ \|F_D-F_K\|_2\ \le\ (1+T)\sqrt{A_T/T}.
\]
Zero absorption is therefore equivalent to equality of the original single columns. The relative interval can be made arbitrarily tight by using a weak sheet, with no upper bound on the unknown background response. Its required measurement accuracy changes with the strength. In particular \(A'_0=E\). If the full difference \(w_t\) is available, the finite passive counterpart of (3) is \(E=-\Im m(w_t)/T+(1+1/T)(1+2/T)\|w_t\|^2\). This follows on clearing \(|1-iTz|^2\) as before.

The second line of (3) is unchanged for complex \(t=-iT\), since its verification involves no conjugate of \(t\). Together these formulas give all passive-sample correlations required in the rational projection argument.

Even if each allowed loss is bounded below, several scalar powers give a pointwise, explicit relative error. Let \(u=T(T+2)\), let \(\mu\) be the scalar spectral measure of \(X^*X\) for the ordinary vector \(\Delta\), and set \(S(u)=A_T/T\). Then
\[
 S(u)=\int_0^1\frac{d\mu(s)}{1+us},\qquad E=\mu([0,1]).
\]
For distinct \(u_1,\ldots,u_N>0\), let \(L_N\) be the degree-\((N-1)\) Lagrange extrapolate evaluated at zero from the measured \(S(u_j)\). Interpolating the elementary rational kernel, or clearing its denominator, gives
\[
 E-L_N=\int_0^1\prod_{j=1}^N\frac{u_js}{1+u_js}\,d\mu(s).
\]
Thus \(L_N\le E\le L_N/(1-\prod_j u_j/(1+u_j))\). If all finite strengths lie in any positive bounded interval, the certified relative gap decreases geometrically, uniformly over the physical geometries. There is a confluent version from derivatives at one finite positive \(u\): take \(L_N=\sum_{j=0}^{N-1}(-u)^j S^{(j)}(u)/j!\). These summands are all nonnegative and \(0\le E-L_N\le[u/(1+u)]^N E\). The entire loss curve determines the spectral measure of \(X^*X\) on the one incident difference by these Hausdorff moments. Its mass determines the norm, while angular reconstruction uses the vector observations above.

For a specified additive measurement tolerance \(\varepsilon\) in each scalar \(S(u_j)\), take \(N\ge2\) Chebyshev extrema in a fixed allowed interval \([a,b]\subset(0,\infty)\). The sum of absolute Lagrange weights at zero is \(|T_{N-1}((a+b)/(b-a))|\le\Lambda^{N-1}\), \(\Lambda=(\sqrt b+\sqrt a)/(\sqrt b-\sqrt a)\): their alternating signs agree up to a common sign with the extremal values of the degree-\((N-1)\) Chebyshev polynomial. The noise contribution to \(L_N\) is therefore at most \(\Lambda^{N-1}\varepsilon\), in addition to truncation at most \([b/(1+b)]^N E\). These are absolute noise bounds even when the true measured power vanishes. Relative bounds in noise would require a lower bound on \(E\).

## Strong passive strength and a sharp fixed-sphere asymptotic

For \(T\to\infty\), the error in the single passive finite-strength angular column again admits the bound (1), with \(n\) replaced by \(T\), since \(|z/(1-iTz)|\le 1/T\) and \(|1/(1-iTz)|\le1\). It is \(O_{D,K,k}(\log T/(T\log\log T))\). For every strictly nested fixed concentric spherical pair the full asymptotic is
\[
 \|F_D-F_{-iT}\|_2\ \sim\ \frac{\sqrt\pi}{k}\,\frac{\log T}{T\log\log T}.
\]
Indeed on round degree \(l\) the squared error is \((4\pi/k^2)(2l+1)|z_l|^2/[1+T(T+2)|z_l|^2]\), with \(2|z_l|=|1-\zeta_l|\). Put \(L=\log T/(2\log\log T)\). From the fixed-argument asymptotic, \(\log|z_l|=-2l\log l+O(l)\), and consecutive ratios \(|z_{l+1}/z_l|=O(l^{-2})\). For any fixed \(0<\epsilon<1\), the rescaled factor \(T^2|z_l|^2/[1+T(T+2)|z_l|^2]\) tends to one uniformly from a fixed sufficiently large degree through \((1-\epsilon)L\); the finitely many low modes affect the sum by \(O(1)\). Degrees from there through \((1+\epsilon)L\) each have rescaled factor at most one. Beyond that last degree the squared tail is \(o(L^2/T^2)\) by the ratio bound and \(T|z_{\lceil(1+\epsilon)L\rceil}|\to0\). Squeeze the rescaled squared norm between \((4\pi/k^2)(1\pm\epsilon)^2L^2(1+o(1))\) and send \(\epsilon\) to zero.

**What worked.** The outer radiation Gram operator normalizes the layer to a unitary angular evolution. The spectral circle fixes the missing norm and correlations, giving a computable orthogonal estimator with a rapid, exact-data error bound. Absorption measures a Stieltjes transform whose finite extrapolates have certified signs and uniform relative errors. A deterministic signed-phase matrix check tests the Taylor identities, both finite-strength laws, loss extrapolation and the paired spectral factors. [Standalone numerical check](../../radiation_matched_gram_check.py)

**What failed.** The unfiltered plane delta carries a growing angular norm. A fixed pair of actual spheres attains the binomial rule's logarithmic loss on a subsequence, and the strong passive single-reading error has that loss at every sufficiently large strength. The faster projection uses inner products of full measured columns and can be ill-conditioned. The sheet is nonlocal and all its responses require a modified configuration.
