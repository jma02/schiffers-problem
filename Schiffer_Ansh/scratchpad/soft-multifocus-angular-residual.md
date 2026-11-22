# Auditing the acoustic pole and testing angular data at several chosen foci

Use \(L=\Delta+k^2\), one traveling incident plane, and the notation [of the endpoint proof](soft-acoustic-amplitude-combs.md). For any two sound-soft generators with the same column, let \(b_i=1_{\Omega_i}|U_i|\), \(\mu_i=Lb_i\ge0\), \(P_*\) the unscaled column after removing the common source on \(C=\partial K_1\cap\partial K_2\cap\overline G\), and \(\sigma=\sum_i q_i 1_{\partial K_i\setminus C}dS\). Then \(\widehat\sigma(k\omega)=2P_*(\omega)\) and \(\sum\mu_i\) dominates \(|\sigma|+\sum_i1_{\Omega_i\cap\{U_i\ne0\}}b_i|\nabla\arg U_i|^2dx\). This formulation counts any hidden pocket once for each physical field present there.

## Experiment 1. Singular point-source normalization

I checked the [arbitrary-dimensional acoustic pole](soft-hankel-pole-all-dimensions.md). For the stated outgoing normalization, \(J_\nu Y'_\nu-J'_\nu Y_\nu=2/(\pi t)\) implies \(c=2k/(\pi t|H_\nu^{(1)}|^2)\) at \(t=kr\). In dimension two put \(\ell=\log(t/2)+\gamma\). The logarithmic power series gives \(J_0=1+O(t^2),\ Y_0=(2/\pi)\ell+O(t^2|\ell|)\), with the corresponding differentiated remainders. Hence
\[
       -2\pi r M'(r)=1+O(|\ell|^{-2}),\quad
       M c^2\sim \frac{\pi}{8r^2|\ell|^3}.
\]
The first term in the boundary integration against a smooth test tends to minus its value at the pole; the term with the gradient of the test is \(O(r|\log r|)\). The displayed radial density is locally integrable. This proves exactly \(LM=-\delta_0+c^2 M\), including the sign and full strength in two dimensions. For \(n\ge3\) the leading singularity is \(r^{2-n}/((n-2)|S^{n-1}|)\) with the same unit flux; \(Mc^2=O(r^{n-4})\). [Wronskian](https://dlmf.nist.gov/10.5.E2) · [Planar series](https://dlmf.nist.gov/10.8.E2)

The positive Nicholson integral is strictly increasing in real order \(\nu\ge0\) at each \(t>0\), and strictly decreasing in \(t\) at each such order. The latter follows also by differentiation under the integrable kernel on compact positive \(t\) intervals, since \(K'_0=-K_1<0\). The order \(1/2\) identity shows \(c>k\) for \(n=2\) and \(c<k\) for \(n\ge4\). For \(n=4\), \((t^2|H_1|^2)'=-t^2(|H_0|^2)'>0\), using \((tH_1)'=tH_0\) and \(H'_0=-H_1\). Since \(t|H_1|\to2/\pi\), \(k^{-4}\sup Mc^2=1/16\). The stated five-dimensional maximum \(1/(12\sqrt3\pi^2)\) follows at \(t=1/\sqrt2\). [Nicholson integral](https://dlmf.nist.gov/10.9.E30) · [Recurrences](https://dlmf.nist.gov/10.6.E2)

The pointwise extension from almost every center may use \(\mu(B_r)\le C r^{n-1}\) on every compact set by the cutoff argument and local Lipschitz amplitude. This implies uniformly small near-pole contributions from \(M*\mu\), including the logarithmic case. The positive-part left side is controlled there by the locally integrable \(Mc^2 \sup|U_i|\). In an interlocking pair with shared accessible conormal \(q_C\) the common correction is essential: every lower bound \(2\) in the filled hull becomes \(2|I-\Phi*(q_CdS)|\) for general intersections. On \(\partial G\), both zero extensions of the totals vanish by continuity; this includes the points where only one candidate has a physical wall. On a shared hidden wall both conormals continue to count. [Filled-hull calculation](soft-pole-outersolid-capacity.md)

**Experiment outcome.** The planar pole, the four-dimensional monotonicity and the interlocking regularization check. An uncorrected two-unit right side applies when the shared accessible layer is absent.

## Experiment 2. A smooth angular-norm probe with a local phase-speed threshold

For the normalized area measure \(d\omega\) on \(S^{n-1}\), let
\[
  f(t)=\int e^{-it\omega_1}d\omega,\quad g=f',\quad
  p(y)=\int e^{ik\omega\cdot y}P_*(\omega)d\omega .
\]
Use the real entire vector wave \(V_y(x)=(f(k|x-y|),k^{-1}\nabla_x f(k|x-y|))\), whose norm \(A(t)=(f^2+g^2)^{1/2}\) is smooth and positive. Its entries are plane-wave superpositions and their ordinary derivatives. The norm of its measured source pairing is \(2D(y)=2(|p(y)|^2+k^{-2}|\nabla p(y)|^2)^{1/2}\). Since \(g'=-f-(n-1)g/t\),
\[
 A'=-\frac{(n-1)g^2}{tA},\qquad
 \frac{L_xA(k|x-y|)}{k^2A}=
  G_n(t)=\left(1+\frac{(n-1)fg}{tA^2}\right)^2+
                          \frac{(n-1)g^2}{t^2A^2}.
\]
To check the second identity, differentiate the normalized two-dimensional radial component \((f,g)/A\). Its angular direction in physical space adds \((n-1)g^2/(t^2 A^2)\). Thus \(A\) decreases strictly with radius, \(G_n(0)=1/n\), and the all-dimensional necessary condition is
\[
 2D(y)\ \le\ \sum_i\int_{\Omega_i} A(k|x-y|)
               [\,k^2 G_n(k|x-y|)-|\nabla\arg U_i(x)|^2\,]_+
                                      |U_i(x)|dx.                         \tag{1}
\]
In fact \(\int A d|\sigma|\ge|\int V_y d\sigma|\); transfer \(L\) from \(b_i\) to the smooth weight \(A\) and subtract the interior phase term. At complex zeros set the displayed integrand to zero. The same proof holds for any Hilbert-space-valued Helmholtz test \(V\) with smooth nonvanishing norm \(A=\|V\|\). In that case
\[
 LA=A^{-1}\sum_{j=1}^n\bigl(\|\partial_j V\|^2-
              (\operatorname{Re}\langle V,\partial_jV\rangle)^2/A^2\bigr)\ge0 .
                                                                    \tag{2}
\]

For a uniform small-radius estimate, write \(h=-g/(tf)\) for \(0<t\le1/2\). The normalized second and fourth spherical coordinate moments are \(1/n\) and \(3/(n(n+2))\). By \(\cos u\ge1-u^2/2,\ 1\ge\sin u/u\ge1-u^2/6\), we have
\[
 \frac{1-1/(8(n+2))}{n}\le h\le\frac1{n-1/8}.
\]
The first unsquared bracket in \(G_n\) lies between zero and \(1-(n-1)h+t^2h^2\le31/(24n)\): use \(1/[4(n-1/8)^2]\le1/(6n)\) for \(n\ge2\). The second term is at most \((256/225)(n-1)/n^2\). These give \(G_n\le3/(2n)\) throughout this ball. At zeros of \(f\) its value is \(1+(n-1)/t^2\); extending the focal subsonic estimate globally would fail.

**Experiment outcome.** All terms in (1) are regular even when the scalar Bessel wave or the scalar far average vanishes. For the hypothesis of a strictly containing rival, \(U\) on the shell is the smaller true shape's known physical field. Replacing that shell by any known enclosing mask and finding one center violating (1) rejects every such rival in the mask. This is a criterion on the specified physical continuation.

## Experiment 3. Removing arbitrarily many focal jets from the measured column

Choose any finite distinct points \(y_1,\dots,y_s\), any integer \(m\ge2\), and set \({\cal H}=L^2(S^{n-1},d\omega)\). Write \(\phi_x(\omega)=e^{-ik\omega\cdot x}\). Let \(J\subset{\cal H}\) be the finite-dimensional span of the vectors \(\partial_x^\alpha\phi_{y_j}\) with \(|\alpha|<m\), and let \(\Pi\) be orthogonal projection onto \(J^\perp\). Define an everywhere regular Hilbert-valued wave \(H(x)=\Pi\phi_x\). This wave and all its derivatives of order below \(m\) vanish at the chosen points. Away from them \(H(x)\ne0\): if \(\phi_x\in J\), the outgoing field of a single monopole at \(x\) agrees at infinity with finitely many multipoles at the \(y_j\). Rellich and continuation in the punctured connected space contradict its isolated singularity at \(x\). The same proof shows the scalar monopole traces at all \(y_j\) are linearly independent.

The real Gram matrix \(B_{ij}=f(k|y_i-y_j|)\) is thus strictly positive definite. Choose \(c=B^{-1}{\bf1}\), then \(u(x)=\sum_j c_j f(k|x-y_j|)\) is a real entire Helmholtz wave with \(u(y_j)=1\). The test
\[
       V(x)=(u(x),H(x)),\qquad a(x)=\|V(x)\|
\]
has positive smooth norm at every real point. At each selected center, \(u>0\) locally, \(\|H\|=O(r^m)\) and \(\|\nabla H\|=O(r^{m-1})\). Subtract \((\partial_j u/u)V\) from \(\partial_jV\) before applying the real tangent-space projection in (2); the subtracted term is parallel to \(V\). This gives
\[
                 La/a=O(r^{2m-2})\qquad(r=|x-y_j|\to0).                \tag{3}
\]
The formula and arbitrarily high-order decay apply simultaneously at all chosen centers.

All weights require only finite linear algebra. Use an independent subset of the Gram vectors or its Moore–Penrose inverse \(G^\dagger\); for \(z_\ell(x)=\langle J_\ell,\phi_x\rangle\) with inner product conjugate-linear in the first argument, one has \(a(x)^2=u(x)^2+1-z(x)^*G^\dagger z(x)\). The entries and their derivatives are elementary derivatives of the real radial Bessel integral \(f\). The measured side is
\[
 {\cal D}=\Big(\big|\sum_j c_jp(y_j)\big|^2+\|\Pi P_*\|_{\cal H}^2\Big)^{1/2},
 \qquad 2{\cal D}\le\sum_i\int_{\Omega_i}
                 [La-a|\nabla\arg U_i|^2]_+|U_i|dx .                    \tag{4}
\]
For each strictly nested hypothesis the scalar term and entire projected angular norm are computed from the *single* far column. The coefficient in (3) makes every physical point with nonzero limiting phase speed near a selected focus eventually contribute zero to (4). Even if the phase speed vanishes there, the smooth integrand is bounded by \(O(r^{2m-2})|U_i|\).

If all \(y_j\) lie in the connected physical exterior of the smaller sound-soft true shape, the norm \(\|\Pi P\|\) is **strictly positive**, for every \(m\), all positions of these finitely many distinct free foci, and every \(k,d\). Otherwise \(P\) is the far column of finitely many multipoles concentrated at those free points. Continuing into the punctured true fluid makes their combined outgoing field equal the actual scattered field; the actual field is regular through every \(y_j\). Each point singularity is therefore removable, and a globally regular outgoing field is zero. This contradicts the soft condition for the incident plane alone. Redundancies among formal source derivatives, such as \((\Delta+k^2)\delta_{y_j}\), are harmless since the argument is on the span of their actual far traces.

For a proposed strict outer shell let \(A_0\) be any bounded true-fluid mask covering every alternative being tested. Upper-bound the right side of (4) from the measured true continuation on \(A_0\). A strict violation excludes all these rivals. The construction can suppress any finite collection of centers to any finite order while keeping a provably nonzero measured right-hand requirement. Unlike an absolute point-source potential, it stays smooth even when a focus is on an interior nodal set. The strict positivity of the residual is not a uniform lower bound as \(m\) or the number of foci grows. In fact the regular spherical harmonics at even one center form a dense union of the finite spans after multiplication by its phase, so the norm can tend to zero as \(m\to\infty\). The general interlocking inequality uses \(P_*\) and both continued fields as stated in (4).

**Experiment outcome.** The multipole projection creates prescribed zeros in the phase-speed threshold while keeping the full orthogonal residual of the angular data. No geometry-independent size of this residual, or bound for an unrestricted hidden continuation, follows from positive definiteness alone.

## Experiment 4. A nearly blind scalar receiver on a physical soft ball

Take the three-dimensional sound-soft ball centered at the origin with \(x=ka=1/8\). Its standard far field \(kF\) has monopole of absolute value \(\sin x\), and the sum of all higher forward coefficient moduli is bounded by \(T=x^3/((1-x^2)(1-x^2/2))\), by the partial-wave estimates used in [the ball control](soft-acoustic-amplitude-combs.md). Take any center \(y\) with \(k|y|=\pi\). The monopole contributes zero to the focused scalar mean and absolute value \(\sin x/\pi\) to its normalized radial derivative, since \(\operatorname{sinc}'(\pi)=-1/\pi\). Both the scalar error and radial derivative error from the higher orders are bounded by \(T\), using \(|\omega\cdot\widehat y|\le1\). Therefore
\[
 k|F/P|\,|p(y)|\le T,\qquad
 k|F/P|\,D(y)\ge\sin x/\pi-T>18T .
\]
Here \(|F/P|\) denotes the magnitude of the fixed nonzero normalization factor, and there is no shared-source correction. These two inequalities use only \(\pi<22/7,\ \sin x\ge x-x^3/6\) for their rational margin. As \(ka\downarrow0\), this factor grows at least on the order of \((ka)^{-2}\). This is a physical traveling-wave example and does not presume a second generator. The two tests use different integral weights, so the observation gain alone does not order all the resulting exclusion decisions.

In 3D with just one focus, the calibrated test in Experiment 3 reduces to
\[
 a(t)^2=j_0(t)^2+\sum_{\ell\ge m}(2\ell+1)j_\ell(t)^2
       =1-\sum_{\ell=1}^{m-1}(2\ell+1)j_\ell(t)^2 .
\]
The spherical-Bessel addition identity follows by orthogonal expansion of the unit-length vector \(\phi_x\). Since \(j_m(t)\sim t^m/(2m+1)!!\), near the focus
\[
      \frac{La}{k^2 a}
          =\frac{m}{((2m-1)!!)^2}\,t^{2m-2}+O(t^{2m}).
\]
Indeed \(a-j_0\) has leading coefficient \((2m+1)/(2((2m+1)!!)^2)\) at order \(2m\); applying the radial Laplacian multiplies it by \(2m(2m+1)\). The control independently computes rational Taylor coefficients from the finite sum for \(2\le m\le7\). [Exact checks](soft-multifocus-angular-check.py)

**Experiment outcome.** For a genuine soft-ball column at every focus on the indicated physical sphere, the vector receiver has a nonzero measured value exceeding eighteen times the upper bound on the scalar receiver there. The Taylor calculation verifies that the higher-order suppression survives the norm and Laplacian operations.
