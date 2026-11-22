# Exact Herglotz beam tests on a proposed inner wall

Fix one physical incident plane wave, its frequency \(k>0\), and its measured complex far field in dimension \(n\ge2\). Let \(K\) be a proposed sound-soft solid with bounded \(C^2\) boundary and connected exterior. It can have several components. The test waves are auxiliary entire Helmholtz solutions. Computing a linear pairing of the original column with their densities uses the original measurement alone.

## 1. The global weighted pairing has an exact range criterion

Use the far-field normalization in which a single-layer density \(q\) on a wall produces \(F(\omega)=\langle q,e^{ik\omega\cdot y}\rangle\), with the second entry conjugated. Thus \(F\) below is the measured scattered far field divided by the known fundamental-solution constant. Set

\[
 H_g(x)=\int_{\mathbb S^{n-1}} e^{ik\omega\cdot x}g(\omega)\,d\omega,\qquad
 T_Kg=H_g|_{\partial K},\qquad
 L(g)=\int_{\mathbb S^{n-1}}g\,\overline F .
\]

The dual of \(X=H^{1/2}(\partial K)\) is identified with \(H^{-1/2}(\partial K)\). Write \(T_K^*q\) for the angular Fourier transform above. If the true outer wall \(D\) is soft, the same \(L(g)\) is the integral of \(H_g\) against its conjugated physical layer density, which differs from its total conormal by an overall sign. This is the full physically weighted outer integral.

Exact waves \(H_{g_j}\) with \(L(g_j)=1\) and \(\|T_Kg_j\|_X\to0\) exist precisely when

\[
                             F\notin\operatorname {ran} T_K^*.                 \tag{1}
\]

Indeed absence of such waves means \(|L(g)|\le C\|T_Kg\|_X\). Extend the induced linear functional from the trace range by Hahn–Banach. Its representing distribution gives \(F=T_K^*q\). The converse is the duality bound. Each separating density can be taken smooth by approximation and renormalization. A bounded sequence of \(L^2\) densities suffices precisely when \(L\) is nonzero on \(\ker T_K\). A weakly convergent subsequence of a bounded separating sequence gives such a kernel element. In that case one exact witness already works with identically zero trace. In every other case fulfilling (1), the norm of every normalized separating sequence tends to infinity.

For the compact map \(T_K:L^2(\mathbb S^{n-1})\to X\), take positive singular values \(s_j\) and right singular vectors \(v_j\), orthonormal in the angular space. The range condition is exactly \(F\perp\ker T_K\) and \(\sum_j |(F,v_j)|^2/s_j^2<\infty\). If the sum diverges, the density with coefficients \((F,v_j)/s_j^2\) up to index \(N\), divided by the corresponding partial sum, has normalized pairing and squared trace norm equal to the reciprocal partial sum (inner products linear in their first entry). For noisy \(F\) with \(L^2\) error at most \(\epsilon\), the sharp worst-case error in a given pairing is \(\epsilon\|g\|_2\). Nonresonance and outgoing continuation as a one-column range test are classical. [Potthast, Sylvester and Kusiak](https://sites.math.washington.edu/~sylvest/papers/rangetest.pdf)

**What worked.** Unbounded angular densities give exactly (1) as an obstruction, detectable from one column and a proposed wall. **Limit.** The normalization measures the full outer pairing. A large field on one small outer patch does not establish this normalization.

## 2. Physical continuation and the resonance correction

Write \(E_K=\mathbb R^n\setminus\bar K\). Membership \(F\in\operatorname{ran} T_K^*\) is equivalent to both of the following properties.

1. The outgoing scattered field determined outside a large ball by \(F\) continues as an outgoing Helmholtz solution \(W\) on \(E_K\), with \(H^1\) regularity on each bounded exterior truncation up to the wall.
2. Its trace \(f=W|_{\partial K}\) is the trace of a regular \(H^1(K)\) solution to the homogeneous Helmholtz equation.

A single layer supplies the two solutions with matching traces. Conversely glue the two solutions across the boundary. Their conormal jump is an \(H^{-1/2}\) source, and whole-space outgoing uniqueness identifies the glued solution with its outgoing single layer. Rellich uniqueness identifies the exterior germ. At a Dirichlet eigenfrequency property 2 is equivalent to

\[
               \int_{\partial K}f\,\overline{\partial_\nu e}\,ds=0
          \quad\text{for every }e\in\ker(-\Delta^D_K-k^2).
\]

The inhomogeneous Dirichlet Fredholm alternative gives sufficiency, after subtracting an \(H^1\) extension of \(f\). Off the interior spectrum property 2 holds for every trace. At a resonant frequency the representing density, if it exists, is unique up to the conormals of interior eigenfunctions. An exact null-trace test wave requires an interior eigenfunction which extends to an entire wave with an \(L^2\) Herglotz density and has nonzero pairing. A local interior eigenfunction alone does not provide such an exact witness. For the true soft \(K\) one can always use \(-I_d\) inside for property 2, as \(W=-I_d\) on the wall.

On disjoint compact pieces one can prescribe a very different local behavior. For example take a small closed ball outside \(K\) with positive separation and connected complement of the union with \(\bar K\). Pick separate neighborhoods with connected joint exterior, and approximate the exact piecewise Helmholtz solution zero near \(K\) and a fixed plane wave near the ball. For completeness, any compactly supported volume distribution annihilating the restrictions of all Herglotz waves has outgoing potential with zero far field, hence zero in the connected complement of its support's containing compact union. Its action on any solution in a neighborhood of that union vanishes by a cutoff and integration by parts. Hahn–Banach in the local smooth topology gives the asserted approximation, including trace control. This local construction has no control over the remaining closed outer wall. [Colton and Kress on Sobolev Herglotz approximation](https://doi.org/10.1002/mma.277)

**What worked.** The jump characterization handles a resonant inner wall, including several resonant components. **Limit.** A ranged column supplies a layer reproducing the data. The physical soft-wall equation additionally requires \(W|_{\partial K}=-I_d\).

## 3. A genuine soft sphere exhibits both outcomes

In three dimensions take the true soft sphere of radius \(R\) at the origin, with \(kR=3\pi/2\). Its radiating scattered solution for any prescribed \(d\) is regular throughout \(\mathbb R^3\setminus\{0\}\). Indeed its Legendre partial waves have radial factors \(j_l(kR)h_l^{(1)}(kr)/h_l^{(1)}(kR)\), which converge with all spatial derivatives on compact annuli by the fixed-argument large-order spherical Bessel estimates. The center is a genuine nonremovable singularity. A regular extension there would give an entire outgoing scattered solution, hence zero, inconsistent with the nonzero incident wave on the sphere. [NIST spherical Bessel functions](https://dlmf.nist.gov/10.47)

* For any smooth \(K\) leaving the center in its exterior, continuation fails there. Unique continuation in the connected punctured exterior identifies any purported extension with the physical series. Thus the *original column* gives separating probes for every such \(K\).
* If the center is in the interior of \(K\) and \(k^2\) is off its Dirichlet spectrum, the exact continuation and a regular interior Dirichlet lift exist. In particular, every nonresonant positive-radius concentric ball, however small, passes the range test.
* The concentric ball of radius \(a=\pi/k<R\) instead fails. The constant angular density generates \(4\pi j_0(kr)\), whose trace on this inner sphere vanishes. Its outer pairing is proportional to the nonzero \(l=0\) scattered coefficient \(j_0(kR)/h_0^{(1)}(kR)\). This is an exact finite-density separating wave. For general concentric balls a resonant degree \(l\) disqualifies the inner ball in this way precisely when \(j_l(ka)=0\) and \(j_l(kR)\ne0\). Distinct orders are not needed for this criterion.

**What worked.** A single physical measurement supplies explicit separating probes at an inner resonance and detects any exposed genuine center singularity. **What failed.** Generic nonresonant concentric inner balls give a counterexample to universal inner-wall suppression with a surviving fixed weighted outer pairing, even with unlimited angular norm.

## 4. Shrinking the illumination cone gives an exact cost barrier

Restrict densities to a measurable angular aperture \(A\) of positive surface measure. Every \(T_K^*q\) and the physical \(F\) are real analytic on the sphere. Equality on \(A\) therefore implies equality globally. The restricted range condition for \(F|_A\) is equivalent to the unrestricted one. When (1) holds one may choose a witness sequence in *any* prescribed sequence of open caps of radii \(\delta_j\downarrow0\), choosing the desired trace tolerance separately on each cap. Smooth densities supported in the caps suffice.

Fix its center direction \(\eta\) and write \(P_m\) for the finite vector space of angular distributions consisting of derivatives of \(\delta_\eta\) through order \(m\) in a real-analytic local chart. Both \(T_K\) and \(L\) extend to these distributions by differentiating their smooth kernels, with conjugation of coefficients according to the convention above. Suppose

\[
                   \ker(T_K|_{P_m})\ \subseteq\ \ker(L|_{P_m}).                \tag{2}
\]

Then, for all sufficiently small \(\delta\) and all densities supported in that cap,

\[
 |L(g)|\le C_m\|T_Kg\|_{H^{1/2}(\partial K)}
                      +C'_m\delta^{m+1}\|g\|_{L^1}.                            \tag{3}
\]

Indeed replace \(g\) by its signed or complex angular moment distribution \(p\in P_m\), defined by integrating the order-\(m\) Taylor polynomial against \(g\,d\omega\). Taylor's integral bound applies in \(H^{1/2}(\partial K)\) to the plane-wave trace kernel and in the scalars to \(\bar F\), bounding both errors by the stated remainder. Finite-dimensional factorization under (2) gives \(|L(p)|\le C_m\|T_Kp\|\). For a normalized witness sequence, (3) gives \(\|g_j\|_1\gtrsim_m\delta_j^{-(m+1)}\) and \(\|g_j\|_2\gtrsim_m\delta_j^{-(m+1)-(n-1)/2}\) at all sufficiently large indices.

At every nonresonant \(K\), condition (2) holds for all \(m,\eta\). A finite jet wave with zero trace then vanishes in \(K\) by interior uniqueness, everywhere by analyticity, and its angular source distribution is zero by Fourier injectivity. At resonance let \(h=\dim_{\mathbb C}\ker(-\Delta^D_K-k^2)\). Outside a set of at most \(h\) distinct directions, (2) still holds for all \(m\). For each exceptional direction choose any nonzero finite jet producing an interior eigenfunction with zero Dirichlet trace. The eigenfunctions at distinct directions are independent: a vanishing combination on an open component of \(K\) continues globally, and angular distributions at distinct support points are independent. Their number is at most \(h\). Conjugating the wave interchanges opposite angular directions, so the set of directions with a nonzero null-trace jet is antipodally paired. If \(h=1\) there are no such exceptions. Thus every normalized separating sequence on shrinking caps about any other direction costs angular norm faster than every power of \(1/\delta\).

Conversely if (2) fails, take a finite jet \(p\) of order at most \(m\) with \(T_Kp=0\ne L(p)\). Angular mollifiers of scale \(\delta\) differentiated finitely many times realize \(p\) in the distributional limit, supported in caps of radius \(\delta\), with \(L^1\) norm \(O(\delta^{-m})\) and \(L^2\) norm \(O(\delta^{-m-(n-1)/2})\). Renormalization gives the required bounded response and vanishing trace. If \(m_0\ge1\) is the first order at which (2) fails, the matching lower bound (3) with \(m=m_0-1\) makes this exponent sharp. Order zero cannot fail since a single real plane wave never vanishes on a real wall. This proves the dichotomy, including the possible finite-order exceptions, without assuming a pointwise bound on a beam.

**What worked.** An arbitrarily narrow fixed cap retains the exact obstruction. The finite-jet test determines when concentrating a normalized separating density into successively narrower caps requires superalgebraic norm growth. **Limit.** These are complex linear combinations of incident plane waves. A single specified Gaussian angular profile is a smaller test class. Exactness is a noiseless distinction, and a bounded noise level is multiplied by the actual angular \(L^2\) norm.

## 5. A single angular Gaussian with bounded steering point

Let \(b_j\ge0\) be probability densities on the angular sphere with \(\int |\omega-\eta_j| b_j(\omega)\,d\omega\to0\). This includes spherical Gaussians proportional to \(\exp[-\tau_j(1-\eta_j\cdot\omega)]\) as \(\tau_j\to\infty\). Consider the individually steered waves with angular density
\[
                 g_j(\omega)=a_j e^{-ik\omega\cdot p_j}b_j(\omega),
\]
where \(p_j\) stays in a fixed compact set near the walls and \(a_j\) is any complex scalar, of any size. Uniformly on both fixed walls,
\[
 \left|H_{g_j}(x)-a_j e^{ik\eta_j\cdot(x-p_j)}\right|
   \le |a_j| k|x-p_j|\int |\omega-\eta_j|b_j(\omega)\,d\omega .
\]
In particular \(\|T_Kg_j\|_{L^2(\partial K)}\ge (1-o(1))|\partial K|^{1/2}|a_j|\), whereas \(|L(g_j)|\le |a_j|\|F\|_\infty\). Thus even an arbitrarily large scalar normalization of a single such narrowing Gaussian cannot keep a nonzero weighted outer response while its inner trace goes to zero. The estimate also permits unbounded steering points if their distance times the mean angular width tends to zero. Sector coefficients of changing complex phase or an effectively remote steering point go beyond this test.

For nonresonant \(K\) and steering in a fixed compact set, even allowing **all** \(\tau\in[0,\infty)\) in that Gaussian family gives a common bound \(|L(g)|\le C\|T_Kg\|_{L^2(\partial K)}\). The probability-normalized family is compact after adjoining the plane waves at \(\tau=\infty\), continuously in wall trace. Its finite-\(\tau\) members are nonzero Herglotz waves, hence have nonzero trace by nonresonance and unique continuation. Compactness makes the trace norm uniformly positive. The same proof holds at resonance exactly when this compact normalized family contains no null-trace member, as a sufficient condition for the uniform bound.

**What worked.** The far-field functional and trace estimates persist at fixed \(k\) under arbitrary scalar beam power. Width parameter alone cannot emulate the unrestricted superpositions in §4. **Limit.** This calculation treats positive angular Gaussian amplitudes with a linear steering phase. It does not bound beams carrying arbitrarily varying aperture phases.

## 6. Every finite angular jet is visible on a planar closed wall

In \(n=2\) the set of exceptional directions in §4 is empty at **every** positive frequency, including high-multiplicity Dirichlet resonances. More generally in any dimension a nonzero jet along a *single immersed smooth angular curve* cannot generate a wave with zero Dirichlet trace on any bounded solid enclosing an open set.

Let \(\omega(t)\) be the angular curve, \(\eta=\omega(0)\), \(b=|\omega'(0)|>0\), \(e=\omega'(0)/b\). A jet through actual top order \(m\) generates a linear combination of the derivatives through order \(m\) of \(\exp(ik\omega(t)\cdot X)\) at zero, with top coefficient \(c_m\ne0\). Restrict physical space to a two-plane \(X=s\eta+ye+X_0\) that meets the interior of \(K\), fixing \(X_0\perp\eta,e\). Divide out \(e^{iks}\) to obtain a complex polynomial \(P(s,y)\) of degree \(m\) in \(y\), with nonzero constant leading coefficient \(c_m(ikb)^m\). Write \(\bar P\) for its coefficientwise conjugate.

For \(s\to+\infty\) and \(y=\sqrt{s}\,v\), coefficientwise in \(v\) one has
\[
 s^{-m/2}P(s,\sqrt{s}\,v)
      \longrightarrow c_m(b\sqrt{ik})^m {\rm He}_m(\sqrt{ik}\,v).
\]
Indeed put \(t=u/\sqrt{s}\) in the generating exponential after removal of \(e^{iks}\). Its Taylor coefficients in \(u\) through order \(m\) converge to those of \(\exp(ikbvu-ikb^2u^2/2)\), since \(\eta\cdot\omega''(0)=-b^2\). Lower-order jets vanish after scaling. The Hermite generating function \(\exp(zt-t^2/2)\) gives the stated formula. The probabilists' Hermite polynomial has \(m\) distinct real roots, by orthogonality for the strictly positive Gaussian weight; parity gives a single zero exactly for odd \(m\). The limiting roots for \(P\) thus lie on the line of argument \(-\pi/4\), and those for \(\bar P\) on \(+\pi/4\). Only a possible simple root at zero is common. Continuity of the roots in disjoint small disks, with constant degree and simple limiting roots, shows that for every sufficiently large real \(s\) the polynomials \(P(s,\cdot),\bar P(s,\cdot)\) have at most one common complex root counted with the common multiplicity.

Consequently their polynomial greatest common divisor in \(\mathbb C(s)[y]\) has degree at most one. Outside finitely many scalar specializations its degree equals the degree of the specialized gcd: remove denominators in the factorization and in a Bézout identity for its two coprime quotients, retaining the nonzero leading coefficients. However for every \(s\) in some open interval the line in this same physical plane meets the interior of \(K\), and a bounded open interval of its intersection has two distinct endpoints on the wall. They supply two distinct real common roots. This contradiction proves the claim. The degree-zero case is immediate.

Even **unrestricted multivariate angular jets through order five in every dimension** are visible at every frequency. In coordinates \(X=s\eta+Y\), any such wave is \(e^{iks}P(s,Y)\) with axial polynomial degree at most \(\lfloor m/2\rfloor\): each \(s\) factor in an angular Taylor coefficient arises from \(\eta\cdot\omega-1\), vanishing to order two. If \(m\le5\), almost every line hitting \(K\) supplies two distinct real zeros, so its polynomial of degree at most two is identically zero or a complex scalar times a real polynomial. Its axial current \(J_s=\operatorname{Im}(\bar U\partial_s U)\) therefore equals \(k|P|^2\) throughout \(K\). On the other hand \(\operatorname{div}J=0\) and \(J=0\) on the putative Dirichlet wall, so \(\int_K J_s=\int_{\partial K}s J\cdot\nu=0\). This forces the entire wave to vanish. Thus even at a possible exceptional high-dimensional resonance and direction, (3) with \(m=5\) forces at least order \(\delta^{-6}\) in angular \(L^1\) for normalized shrinking-cap witnesses.

**What worked.** Every shrinking angular cap in the plane incurs the superalgebraic cost, irrespective of inner resonance. This includes the concentric resonant sphere's planar analogue, where a full-aperture kernel witness is inexpensive. The proof also handles any one-dimensional angular steering law with nonzero tangent in higher dimensions. **Limit.** High-order mixed angular derivatives in three and higher dimensions can produce multivariate leading Hermite polynomials. The univariate rotated-root argument does not decide those finitely many possible exceptional directions.

## 7. A geometric exclusion of exceptional directions in every dimension

A nonzero angular jet at \(\eta\) of actual order \(m\) gives \(e^{ik\eta\cdot X}P(X)\). Its highest *ordinary* homogeneous polynomial \(P_m\) is the nonzero order-\(m\) principal symbol of the jet applied to the first derivatives of \(\omega\cdot X\). These derivatives form a basis of the coordinate linear forms on \(\eta^\perp\). Thus \(P_m\) is independent of the longitudinal coordinate \(s=X\cdot\eta\). In particular a null-trace jet requires the entire wall to be contained in the zero set of the nonzero real polynomial \(|P|^2=P\bar P\). Any wall not contained in a real algebraic hypersurface has no exceptional direction at any frequency.

Suppose instead that one wall piece is a relatively open regular real patch of the complex-irreducible real polynomial hypersurface \(Q(X)=0\). Vanishing of \(P\) there forces \(Q\mid P\): the holomorphic identity extends from the patch to the irreducible complex hypersurface by graph coordinates, then polynomial divisibility follows from irreducibility. Write \(Q_\ell\) for the top homogeneous part. Since \(Q_\ell\mid P_m\), the degree in \(s\) of this nonzero polynomial factor must be zero. Consequently every possible exceptional direction lies in the explicitly computable linear space
\[
                          \{\eta:\partial_\eta Q_\ell\equiv0\}.
\]
Intersect these spaces over all known patches. In particular if \(Q_\ell\) never vanishes on the real unit sphere, that space is zero: constancy along a nonzero \(\eta\) would give \(Q_\ell(\eta)=Q_\ell(0)=0\). Every sphere, ellipsoid and such generally nonsymmetric elliptic algebraic wall therefore incurs the superalgebraic shrinking-cap cost in all directions, including all resonant frequencies.

**What worked.** The highest symbol of an angular jet makes many exceptional directions impossible by a direct check on the inner wall. **Limit.** A parabolic leading form may have genuine translation-invariant directions. This necessary algebraic test alone leaves those directions undecided when the frequency is multiply resonant.
