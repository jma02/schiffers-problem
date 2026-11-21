# Analytic nonsymmetric perturbations and the angular coefficient certificates

## Experiment 1. A symmetry-free shear destroys every trial confocal certificate

Take a solid ellipsoid \(E\subset\mathbb R^3\) with three distinct semiaxes \(a_1,a_2,a_3\), fix any unit \(d\), and take a positive \(k\) for which the [three measured tests](hard-ellipsoid-three-dimensions.md) hold for \(E\). For example any sufficiently small positive \(k\) works by the explicit dipole/quadrupole calculation in that proof (for a principal incidence the nonscalar Hessian plus its two actual mirror symmetries excludes translated zonality). Let
\[
 P(x,y)=x+y+x^2+xy(x+2y),\qquad
 D_t=\{(x,y,z+tP(x,y)):(x,y,z)\in E\}.
\]
This is a polynomial diffeomorphism with polynomial inverse for every real \(t\). The images are bounded real-analytic obstacles with connected exterior. Their boundaries converge to the reference in analytic charts on every fixed compact complex neighborhood. Strict positive curvature persists for sufficiently small \(|t|\).

For every \(t\ne0\) the resulting solid has **no nonidentity Euclidean symmetry**. Its boundary polynomial is
\[
 H_t(x,y,z)=x^2/a_1^2+y^2/a_2^2+(z-tP(x,y))^2/a_3^2-1 .
\]
Any polynomial vanishing on the real wall is divisible by \(H_t\): divide in \(z\); the remaining linear polynomial vanishes at the two distinct real heights over the open projected ellipse and hence has both coefficients identically zero. An isometry preserving the wall therefore preserves \(H_t\) up to a nonzero constant factor, by the equal degrees. The highest homogeneous part is a nonzero multiple of \([xy(x+2y)]^2\). Its three real planes intersect in exactly the vertical line, so the linear part of the isometry preserves the vertical direction. Its horizontal isometry preserves the projected centered ellipse. Since \(a_1\ne a_2\), the horizontal action is \((x,y)\mapsto(\sigma_1x,\sigma_2y)\), \(\sigma_i=\pm1\). The median height over \((x,y)\) imposes \(tP(\sigma_1x,\sigma_2y)=\sigma_3 tP(x,y)+b\) with \(\sigma_3=\pm1\). The constant, linear and quadratic coefficients successively give \(b=0\), \(\sigma_1=\sigma_2=\sigma_3\), and \(\sigma_3=1\). Thus the identity is the only symmetry. In particular no \(D_t\), \(t\ne0\), is an ellipsoid about any center.

The outgoing hard far fields, with any fixed finite set of observation-angle derivatives, converge to those of \(E\) as \(t\to0\). For example pull back the exterior Neumann problem by the shear times a smooth cutoff which is one on a neighborhood of the wall and vanishes near an enclosing sphere. The truncated variational operator, with its fixed outgoing spherical Dirichlet-to-Neumann boundary operator, depends analytically in norm on \(t\) around zero and stays invertible. The Cauchy data on the enclosing sphere then vary analytically, as does the Green far integral. The three tests are open: backscatter is nonzero, the traceless part of the centered Hessian is nonzero, and the nonzonal condition has a nonzero cleared finite-direction angular-symbol witness. The optical denominator at forward is nonzero. These tests persist at every sufficiently small \(|t|\).

It follows from the exact physical-data recognition theorem that **for every sufficiently small \(t\ne0\), the far field fails the two-factorial bound in every trial nonspherical confocal angular basis**, even when all trial parameters are refitted. The measured tests are unchanged as properties under any real translation of coordinates. In particular a real transverse translation is undone in the centered Hessian since the optical center compensates it; a longitudinal translation adds a scalar Hessian term. The nonzonal form permits arbitrary complex transverse shifts. Each \(F_t\) approaches the passing datum in any fixed finite number of angular derivatives. This disproves stability of the exact high-degree confocal certificate under general analytic perturbation. It does not decide uniqueness of the perturbed solid by a different method.

**What worked.** The shape deformation, the loss of all Euclidean symmetries, and the loss of the measured infinite-degree certificate are exact for *every* nonzero sufficiently small parameter. The fixed-frequency measured jet conditions themselves remain valid.

## Experiment 2. A Neumann shape derivative with no extra azimuthal factorial in any frame

For a separate test start with the centered unit ball, fix any \(k>0\), and take \(d=e_1\). Its total wall trace has the form \(G(\omega_1)\). It is entire in its argument by the spherical partial waves and the fixed-radius Wronskian \(j_n-j_n'h_n/h_n'=i/(k^2h_n')\), with degree coefficients bounded by \(C^{n+1}/n!\). It is nonconstant: a constant trace together with zero normal derivative gives a rotationally invariant solution by uniqueness of analytic Cauchy data on the sphere, incompatible with the prescribed traveling wave and outgoing correction.

Choose \(c_1>1\) with \(G'(c_1)\ne0\), and \(c_2>1\). Perturb by the analytic radial family \(r=1+t V(\omega)\),
\[
 V(\omega)=\frac1{c_1-\omega_1}+\frac1{c_2-\omega_2}
 +B\omega_2^2+\sum_{j=1}^3 s_j(\omega_j^3-\tfrac35\omega_j).
\tag{1}
\]
It stays a regular strictly convex solid at sufficiently small real \(|t|\). The polynomial coefficients can be chosen so that every sufficiently small \(t\ne0\) has trivial Euclidean symmetry. For clarity, use the centered second-moment matrix of the volume. Its derivative at zero is diagonal, since the two rational terms are separately zonal about coordinate axes, the quadratic is diagonal and the cubic summands are odd. The first pole makes the 11 entry strictly larger than the 33 entry: after averaging signs, \(c_1/(c_1^2-\omega_1^2)\) is strictly increasing in \(\omega_1^2\), while the conditional spherical mean of \(\omega_3^2\) at \(\omega_1\) is \((1-\omega_1^2)/2\). The second pole and quadratic give equal contributions to this difference. Taking \(B\) sufficiently large separates the 22 entry from both others. Thus the three centered principal axes are simple at small \(t\ne0\) and approach the coordinate axes. For \(H_j=\omega_j^3-3\omega_j/5\), the derivative of the third centered volume moment along \(e_j\) is \(\int_{S^2}H_j V\,d\omega\); the correction follows from the unit-ball second moment \(|B_1|/5\). The \(H_j\) are mutually orthogonal and nonzero, so choose \(s_j\) making all three integrals nonzero. The underlying unperturbed third-moment tensor is zero, so the third moments along the actual varying principal axes are still nonzero for all sufficiently small \(t\ne0\). Every symmetry must fix the centroid, preserve the three simple inertia axes and preserve the signs of their nonzero third moments. Hence it is the identity.

The Eulerian first variation \(w\) of the total field is outgoing with Neumann datum
\[
  g=\operatorname{div}_{S^2}(V\nabla_{S^2}G)+k^2VG .
\tag{2}
\]
Indeed differentiating the normal trace on the radial graph gives \(\partial_r w=\nabla_{S^2}V\cdot\nabla_{S^2}G-V\partial_{rr}U\); the Helmholtz equation and \(\partial_r U=0\) give (2). This also follows by differentiating the fixed-enclosure variational problem. For an azimuth axis \(a\) not parallel to \(e_1\), the complex pole \(\omega_1=c_1\) on the quadric gives a genuine double pole of \(g\), with leading coefficient \((1-c_1^2)G'(c_1)\ne0\). One can realize it on a fixed real latitude \(a\cdot\omega=b,\ |b|<1\). In coordinates around \(a\), \(\omega_1=(a\cdot e_1)b+\sqrt{1-(a\cdot e_1)^2}\sqrt{1-b^2}\cos\phi\), so an interior real \(b\) gives complex solutions with nonzero angular derivative (the real angular range is in \([-1,1]\)). Choose \(b\) avoiding coincidences with \(\omega_2=c_2\): the simultaneous two linear conditions cut the quadric in finitely many points, while \(b\) varies continuously. Thus the restriction of \(g\) to that azimuth variable has a genuine finite complex singularity. If \(a\parallel e_1\), instead use a real latitude \(\omega_1=b\) with \(bG'(b)\ne0\). The pole at \(\omega_2=c_2\) has nonzero coefficient \(-b c_2G'(b)\) because \(\nabla_{S^2}\omega_1\cdot\nabla_{S^2}\omega_2=-\omega_1\omega_2\). These arguments cover every centered axis.

Let \(\dot F_{nm}^{(a)}\) be the far coefficients of \(w\) in a spherical basis about \(a\). There are **no** \(C<\infty\), \(\alpha>0\) for which
\[
 |\dot F_{nm}^{(a)}|\le C^{n+1}/[\,n!(|m|!)^\alpha\,]\quad\hbox{for all \(n,m\)} .
\tag{3}
\]
Separation on the reference ball gives \(g_{nm}=\mathrm{const}\,e^{i\varphi_n} k h_n^{(1)\prime}(k)\dot F_{nm}^{(a)}\) in the standard normalization, up to a \(k\)-only factor. Since \(|h_n^{(1)\prime}(k)|\le C_1^{n+1}n!\) by the recurrence, (3) implies \(|g_{nm}|\le C_2^{n+1}/(|m|!)^\alpha\). Independently \(g\) is analytic on the compact real sphere, so \(\|\Pi_n g\|\le C_3 e^{-\delta n}\) in every real orientation. Here this requires no general analytic regularity theorem: (1)–(2) are rational functions with poles separated from the real sphere times entire functions of \(\omega_1\) and fixed polynomials. The geometric Taylor expansions of \((c_i-\omega_i)^{-1},(c_i-\omega_i)^{-2}\) and the entire Taylor expansions approximate them uniformly by polynomials of total degree \(n-1\) with error \(O(e^{-\delta n})\), which bounds their spherical harmonic tail. Taking a small positive power of the first bound times the complementary power of the second yields \(|g_{nm}|\le C_4e^{-\delta' n}/(|m|!)^{\alpha'}\) for some \(\delta',\alpha'>0\). At each fixed interior real latitude the real spherical modes have magnitude at most \(C\sqrt{n+1}\) by the addition theorem, and continuation of azimuth to \(\phi+i v\) multiplies that bound by \(e^{|m v|}\). The resulting series converges normally at every finite complex azimuth, contradicting the genuine double pole. This proves the derivative obstruction for each \(a\), with **any** positive factorial exponent.

**What worked.** The extra rotational factorial relies on diagonal azimuthal coupling. An analytic radial deformation with a complex-chart pole transfers ordinary exponential angular tails into the Neumann datum at first order. Smoothness and analyticity of the physical wall persist.

There is also an exact **positive** rate in this genuinely nonsymmetric example. Choose \(c_2>c_1\) in (1) and use the laboratory azimuth axis \(e_3\). Then
\[
 \limsup_{|m|\to\infty}
 \left(\sum_{n\ge |m|}|h_n^{(1)\prime}(k)\,\dot F_{nm}^{(e_3)}|^2
 \right)^{1/(2|m|)}
   =\exp[-\operatorname{arcosh}(c_1)]. \tag{4}
\]
Indeed each azimuthal Parseval sum inside the parentheses is, up to one fixed positive normalization, the squared latitudinal \(L^2\) norm of the \(m\)-th Fourier coefficient of \(g\). For every strip width \(\sigma<\operatorname{arcosh}c_1\), the full \(g(\theta,\phi)\) is uniformly holomorphic and bounded in complex \(\phi\) on that strip at all real latitudes \(\theta\), since \(|\omega_j|\le\cosh\sigma<c_1<c_2\); contour shifting gives the upper bound. If the limsup were smaller, for some \(s>\operatorname{arcosh}c_1\) the squared norms would be summable with weights \(e^{2s|m|}\). Fubini and Cauchy–Schwarz then make the azimuthal Fourier series holomorphic on \(|\Im\phi|<s\) at almost every real latitude. But for a whole open band around the equator, the first genuine double pole is at \(\phi=i\,\operatorname{arcosh}(c_1/\sin\theta)\) in this wider strip. Its \(\omega_2\) is purely imaginary and cannot hit the second real pole \(c_2\). The positive measure of such latitudes gives a contradiction. Thus the complex-chart distance predicts the precise exponential rate of the linearized data after division by the known spherical radial response.

## Experiment 3. An actual deformed pattern violating mixed factorials, without a probabilistic argument

Fix any centered test axis \(a\); the following assertion can be imposed simultaneously for any prescribed countable collection of test axes. In every sufficiently small nonzero parameter interval for (1) there exists a symmetry-free real-analytic hard obstacle whose measured far coefficients about each of those axes fail (3) for **every** positive \(\alpha\). This uses deterministic holomorphic continuation in the shape parameter. It is not an assertion that every parameter fails the mixed test.

There is a complex \(t\)-disk about zero on which the enclosing-sphere Cauchy data are bounded and holomorphic on a slightly smaller disk, as in Experiment 1. Hence there is a uniform ordinary bound \(|F_{nm}^{(a)}(t)|\le C_0^{n+1}/n!\) there, by the enclosing-sphere Green far formula and the factorial harmonic projection of an observation plane wave. For positive integers \(C,j\), let \(E_{a,C,j}\) be the closed set of real parameters obeying the mixed bound with constant \(C\) and exponent \(1/j\). It contains no interval. Otherwise take a closed nondegenerate subinterval separated from \(0\) inside it. On a bounded complex parameter disk containing that subinterval and a neighborhood of zero, apply the two-constants maximum principle to \(n!F_{nm}^{(a)}(t)/C_*^{n+1}\), \(C_*\ge\max(C,C_0)\), slit along the chosen subinterval. Its absolute value is at most one on the disk and at most \((|m|!)^{-1/j}\) on the slit. The slit has strictly positive harmonic measure at zero and uniformly on a sufficiently small circle around zero; for example its harmonic-measure function is positive by the maximum principle and regularity on the interior of a straight slit. Thus Cauchy's formula bounds the derivative at zero by \(C_5^{n+1}/[n!(|m|!)^{\theta/j}]\) for some \(\theta>0\) independent of \(n,m\). This contradicts Experiment 2.

For a direct deterministic selection, enumerate the countably many triples \((a,C,j)\) of interest. Start with any closed positive-length parameter interval avoiding \(0\) in the admissible analytic neighborhood. At step \(n\) take a closed dyadic subinterval of its interior of length at most \(2^{-n}\), disjoint from the \(n\)-th closed set \(E_{a,C,j}\); such a choice exists by empty interior. Ties can be settled in the usual level-and-left-endpoint order. The nested intervals select a single parameter. Its obstacle has no isometries and fails all prescribed mixed tests. This gives individual obstacles in every starting interval and uses no distribution on shapes or parameters. The same argument also shows that the passing parameters for any fixed test form a nowhere-dense set at fixed \(C,j\).

**What worked.** Uniform analyticity in the deformation parameter transfers any interval of hypothetical extra-factorial bounds to a forbidden bound on one explicit scattering derivative. **Remaining distinction.** The all-trial-family failure in Experiment 1 holds for every sufficiently small nonzero shear. Experiment 3 treats prescribed azimuthal axes and centers; it does not exclude the existence of a shape-dependent untested axis for the selected member, nor prove far-field nonuniqueness of that member.

## Experiment 4. A direct axis-dependent angular estimate for every physical obstacle

For any real trial axis \(a\) through the chosen origin, write \(\rho_a(y)=|y-(a\cdot y)a|\), and take a real \(R>\max_{y\in\overline D}|y|\). Define the shape-dependent number
\[
 \sigma_a(R;D)=\inf_{y\in\partial D}
  \operatorname{arsinh}\frac{R^2-|y|^2}{2R\rho_a(y)},
\]
with value infinity for source points on the axis. At each \(0<s<\sigma_a(R;D)\), **every** physical hard or soft \(C^2\) obstacle satisfies
\[
 \left(\sum_{n\ge |m|}|h_n^{(1)}(kR)\,F^{(a)}_{nm}|^2\right)^{1/2}
 \le C_{R,s}e^{-s|m|}.
\tag{5}
\]
This requires no symmetry or analytic boundary parameterization. The large-order radial factor is explicit and is not absorbed into a general \(n\)-dependent exponential constant.

For the proof use the physical compact Green layer on \(\partial D\). Rotate a real observation \(R\omega\) about \(a\) by complex azimuth \(\phi+i t,\ |t|\le s\); absorb \(\phi\) into the choice of real \(\omega\). The real part of the source-distance square is
\[
 R^2+|y|^2-2R\{(a\cdot\omega)(a\cdot y)
                   +\cosh t\,\omega_\perp\cdot y_\perp\}.
\]
Its minimum over real unit \(\omega\) equals \(R^2+|y|^2-2R\sqrt{(a\cdot y)^2+\cosh^2t\,\rho_a(y)^2}\), strictly positive uniformly over all sources precisely on the stated closed substrip. This follows upon squaring the positive inequality and simplifying to \((R^2-|y|^2)^2>4R^2\sinh^2t\,\rho_a(y)^2\). Thus the outgoing Green function with its positive real square-root determination and its first source normal derivative are uniformly holomorphic there. The outgoing observation trace at radius \(R\) is uniformly bounded on the whole strip, even when the physical layer densities are available only in standard boundary trace spaces. Contour shifting controls the \(m\)-th azimuthal coefficient in the latitudinal \(L^2\) norm by \(C_{R,s}e^{-s|m|}\). The outgoing spherical expansion has coefficients on this radius equal to \(h_n^{(1)}(kR)F^{(a)}_{nm}\) times a fixed \(k\)-normalization and a unit-modulus degree phase. Parseval gives (5).

For instance if exact measured data give a finite abscissa
\[
 \sigma_{\rm obs}=-\limsup_{|m|\to\infty}\frac1{|m|}
 \log\left(\sum_{n\ge|m|}|h_n^{(1)}(kR)F_{nm}^{(a)}|^2\right)^{1/2},
\]
then \(\sigma_{\rm obs}\ge\sigma_a(R;D)\). Under the known enclosure \(\overline D\subset B_{R_0},\ R_0<R\), the candidate boundary must therefore reach a transverse distance at least \((R^2-R_0^2)/(2R\sinh\sigma_{\rm obs})\) from the trial axis, by compactness. Infinite abscissa gives no positive lower bound by this formula.

**What worked.** A single measured column gives an exponential azimuthal decay scale with a geometric constant depending on the actual projected support. It loses the extra factorial specific to exact rotation symmetry while keeping the measured radial normalization explicit.

A complementary single-coefficient bound dispenses with a known overall enclosure. If \(M_a=\max_{y\in\partial D}\rho_a(y)>0\), then
\[
 \limsup_{n\to\infty}
 \left((2n+1)!!\max_{\pm}|F^{(a)}_{n,\pm n}|\right)^{1/n}
   \le k M_a .
\tag{6}
\]
Indeed the degree-\(n\), weight-\(\pm n\) coefficient of the observation kernel \(e^{-ik\omega\cdot y}\) is, up to a unit-modulus degree phase and a fixed constant, \(j_n(k|y|)\overline{Y_{n,\pm n}(\widehat y)}\), by the plane-wave addition formula. The solid harmonic \(|y|^n Y_{n,\pm n}(\widehat y)\) is a polynomially normalized multiple of \((y_1\pm i y_2)^n\) in an \(a\)-axis transverse frame. Uniformly for \(y\) in the source ball, \(j_n(k|y|)/|y|^n\) is \(k^n/(2n+1)!!\) times an analytic factor bounded independently of \(n\), with bounded first \(y\) derivatives, by its power series. The same source derivative acting on the solid harmonic costs at most \(C n M_a^{n-1}\) on the wall. The two terms of the physical far Green integral therefore bound the weighted coefficient by \(\operatorname{poly}(n) k^n(M_a^n+M_a^{n-1})\), implying (6). This provides a direct lower bound on the radius of any enclosing cylinder about the chosen line.
