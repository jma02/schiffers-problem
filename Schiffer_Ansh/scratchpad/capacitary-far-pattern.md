# A small soft obstacle's one-wave far pattern from its capacitary measure

Fix \(B_L\Subset B_T\) and a compact positive frequency band. Use the far normalization \(F_D(\omega)=\int_{\partial D} e^{-ik\omega\cdot x}\partial_{\nu_D}U\,dS\). Let \(c=\operatorname{cap}_{B_T}(\bar D)\), with capacitary measure \(\mu_D\) of total mass \(c\) in the larger ball. For *arbitrary* admissible sound-soft \(D\subset B_L\) and all \(k,d,\omega\) in the fixed ranges, as \(c\downarrow0\),
\[
 F_D(\omega)=\int_{\bar D}e^{ik(d-\omega)\cdot x}\,d\mu_D(x)+O(\varepsilon_n(c)),
\quad
 \varepsilon_n(c)=
 \begin{cases}
 c^2,& n=2,3,\\
 c^2(1+|\log c|),&n=4,\\
 c^{n/(n-2)},&n\ge5 .
 \end{cases}
\]
The same error bound applies after any fixed number of observation-angle derivatives; constants may then depend on their order. In particular \(F_D(d)=c+O(\varepsilon_n(c))\) and
\[
             c_1c\le\|F_D\|_{L^2(S^{n-1})}\le c_2c
\]
uniformly at small capacity. No small physical diameter or separation of components is required.

## 1. Control of the harmonic lifting error

Write \(\psi\) for the relative equilibrium potential, one on the solid, zero on the fixed outer sphere. Thus \(0\le\psi\le1,\ \|\nabla\psi\|_2^2=c,\ -\Delta\psi=\mu_D\) in \(B_T\), and \(\mu_D\) is supported on the smooth obstacle wall. In particular its flux density acts as zero on \(V_D=\{\phi\in H^1(B_T):\phi=0\text{ in }D\}\). On \(\partial B_T\), \(\|\partial_\nu\psi\|_\infty\le C_{L,T}c\): use the bounded, separated outer normal derivative of the fixed ball's Dirichlet Green kernel against the positive measure of mass \(c\).

Testing the equilibrium equation by \(\min(\psi,t)\), \(0<t<1\), gives \(\int_{\psi<t}|\nabla\psi|^2=tc\). Apply the ordinary Sobolev embedding in the fixed ball to \(\min(1,\psi/t)\). For \(n\ge3\) this gives \(|\{\psi>t\}|\le C(c/t)^{n/(n-2)}\). For \(n=2\) use the \(L^6\) embedding for exponent three on the right. Integrating \(2t|\{\psi>t\}|\) over \(0<t<1\), with the trivial volume bound for \(0<t<c\), yields \(\|\psi\|_2^2\le C\varepsilon_n(c)\).

Let \(A\) be the truncated outgoing sesquilinear Helmholtz form, linear in its first argument. For every fixed entire Helmholtz wave \(h\) with bounded derivatives on \(B_T\),
\[
 |A(h\psi,\phi)|\ \le\
 C(c+\|\psi\|_2)\|\phi\|_{H^1(B_T)},\qquad\phi\in V_D .
\]
In fact the outgoing boundary term vanishes by the trace of \(\psi\). Integrate the equilibrium and Helmholtz equations: the equilibrium source \(h\mu_D\) gives zero against \(\phi\); the remaining volume source is \(-2\nabla h\cdot\nabla\psi\) and the remote boundary term uses \(h\partial_\nu\psi\). Integrate the derivative of \(\psi\) off the volume source to bound it by \(C\|\psi\|_2\|\phi\|_{H^1}\), with no boundary term since \(\psi\) has zero outer trace. This also works for every fixed angular derivative of a plane wave, which still solves the Helmholtz equation.

For \(I_d=e^{ikd\cdot x}\), let \(w\) denote the outgoing scattered field extended by \(-I_d\) in \(D\). Then \(A(w,\phi)=0\) for \(\phi\in V_D\), and \(r_d=w+I_d\psi\in V_D\). The uniform small-capacity inf-sup estimate on \(V_D\) in the cited proof gives
\[
             \|r_d\|_{H^1(B_T)}\le C(c+\|\psi\|_2).
\]
That uniform inverse bound holds over the compact band by taking \(k_j\to k>0\) in its existing contradiction argument. [Small-capacity inverse estimate](capacity.md)

**What worked.** A capacity-\(c\) obstacle has a harmonic lifting whose \(L^2\) mass is smaller than its energy norm \(\sqrt c\). Moving derivatives onto the smooth incident wave and weak test makes the lifting's residual comparably small.

## 2. Reciprocity gains the second factor

The weak equation on the entire ball gives \(A(w,\phi)=-\int_{\partial D}q\bar\phi\), \(q=\partial_{\nu_D}U\). Thus with \(I_\omega=e^{ik\omega\cdot x}\) one has \(F_D(\omega)=-A(w,I_\omega\psi)\). The complex bilinear form \(A(u,\bar v)\) is symmetric by outgoing reciprocity, or directly by the scalar spherical harmonic DtN multipliers in a real basis. Hence
\[
 A(r_d,I_\omega\psi)=A(\overline I_\omega\psi,\bar r_d)
   =O\big((c+\|\psi\|_2)^2\big).
\]
This uses the preceding residual bound in the *second* wave direction, avoiding an energy-norm loss from a single Cauchy–Schwarz estimate.

Set \(\varphi=e^{ik(d-\omega)\cdot x}\). Direct expansion and the equilibrium test \(\varphi\psi\) give exactly
\[
 A(I_d\psi,I_\omega\psi)
 =\int_{\bar D}\varphi\,d\mu_D
       +k^2(d\cdot\omega-1)\int_{B_T}\varphi\psi^2.
\]
The two cross derivatives of the incident phases combine into \(\psi\nabla\varphi\cdot\nabla\psi\); this converts \(\varphi|\nabla\psi|^2+\psi\nabla\varphi\cdot\nabla\psi\) into the equilibrium measure pairing. The remaining integral and the reciprocal residual are \(O(\varepsilon_n(c))\). Differentiating in the observation angle carries the same estimates. This proves the asserted pattern and its real forward normalization, including widely spaced or slender solids.

For the lower \(L^2\) bound choose a spherical cap around \(d\) so small that \(k_+L|\omega-d|<1/4\). Its measure is fixed and the leading Fourier integral differs from \(c\) by at most \(c/4\) there. The error is \(o(c)\) uniformly, giving \(|F_D|\ge c/2\) throughout that cap. The upper bound follows from \(\mu_D(\bar D)=c\).

**What worked.** The observation in the incident direction has no destructive interference between distant positive capacitary charges, and this persists on a whole angular cap. **Limitation.** Small capacity alone gives the forward expansion; to infer it from small measured norm use an inverse criterion such as the [star-shaped identity](soft-star-small-column.md) or the [compactness conditions](soft-capacity-compactness-audit.md). The full far-field pattern remains the inverse datum even when its forward value is used for certification.

## 3. Independent spherical-wave check

At \(k=1,\ T=3\), the concentric ball of radius \(a\) has \(c=4\pi a/(1-a/3)\) and its capacitary pattern is \(c\,j_0(2a\sin(\theta/2))\). The exact scattering coefficients in the shared convention are \(-4\pi i(2l+1)j_l(a)/h_l^{(1)}(a)\) and the same formula with radial derivatives for a hard ball. The [standard-library check](capacitary_sphere_check.py) evaluates twelve modes and 181 angles.

| \(a\) | \(\Re F_{\mathrm{soft}}(d)/c\) | Maximum angular error divided by \(c^2\) | \(\Re F_{\mathrm{hard}}(d)/a^3\) |
|---:|---:|---:|---:|
| 0.1 | 0.96985490 | 0.08106678 | −2.10972745 |
| 0.025 | 0.99187313 | 0.08318405 | −2.09536856 |
| 0.00625 | 0.99792966 | 0.08370736 | −2.09445600 |

**What worked.** The soft ratio approaches one and the remainder has the predicted quadratic scale. The real hard forward coefficient has the opposite sign and approaches \(-2\pi/3\). **Limitation.** The angular test is numerical and uses concentric balls. The previous two experiments supply the estimates for arbitrary geometry.

## 4. Quantities measured near the forward angle

Let \(f=F/F(d)\), \(b=c^{-1}\int x\,d\mu_D(x)\), and take real tangent vectors \(\tau,\sigma\perp d\) of norm at most one. The angular derivative bounds imply
\[
 \nabla_\tau f(d)=-ik\,b\cdot\tau+O(\varepsilon_n(c)/c),\qquad
 \nabla_S^2 f(d)[\tau,\sigma]
 =-\frac{k^2}{c}\int(\tau\cdot x)(\sigma\cdot x)\,d\mu_D(x)
       +ik(\tau\cdot\sigma)b\cdot d+O(\varepsilon_n(c)/c).
\]
The last term comes from the sphere's second derivative of position in normal coordinates. Thus first and second angular derivatives recover the capacitary barycenter in all directions and the covariance in the transverse plane, with errors \(O(c)\) in dimensions two and three. The origins used for the given incident wave and measured far field agree.

If a sequence of normalized equilibrium measures weakly converges to a probability measure on an affine hyperplane, the limiting normalized complex column determines that measure uniquely even among probabilities on *other* affine hyperplanes. Indeed the difference of the two candidate compact measures, multiplied by the known incident phase, would have a zero far field. Its outgoing Helmholtz potential is zero outside their union by Rellich and connectedness of the complement of two bounded plane portions. The potential of a compact finite measure is locally \(L^1\), since the free fundamental singularity is locally integrable. A locally integrable function supported on this zero-volume union vanishes as a distribution, and applying Helmholtz recovers a zero difference measure. This also permits limiting atoms that fail to belong to \(H^{-1}\).

**What worked.** A scalar real forward value sets the charge scale; angular derivatives supply both tangential and longitudinal position information. **Limitation.** Several supporting hyperplanes can describe the same measure when it is carried by their intersection. No claim of unique general volume charge from a single Fourier shell is needed.
