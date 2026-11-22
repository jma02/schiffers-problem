# One-wave identification of a three-dimensional hard ellipsoid

**Theorem.** Fix a solid ellipsoid \(D\subset\mathbb R^3\) and any single incident direction \(d\). Its full complex far pattern identifies \(D\) against every bounded admissible \(C^2\) sound-hard competitor with connected exterior for all sufficiently small \(k>0\), and for all \(k>0\) outside a discrete set depending on \(D,d\). This includes genuinely triaxial ellipsoids and principal-axis incidence. The sphere and spheroids of revolution illuminated axially already have unrestricted frequency results. For the other cases the sufficient fixed-frequency conditions are three tests on the measured far field in scaled, centered wavenumber-one coordinates:

* \(F(-d)\ne0\).
* With \(\xi\in d^\perp\), write \(f(\xi)=F(d\sqrt{1-\xi\cdot\xi}+\xi)\), \(a=f(0)\), \(v=\nabla f(0)/i\), \(q_0=-\Im v/\Im a\). The \(2\times2\) real symmetric matrix \(\Re D_\xi^2(e^{iq_0\cdot\xi}f(\xi))|_{\xi=0}\) is nonscalar.
* There are no \(z\in\mathbb C^2\) and zonal \(g\) with \(F(\omega)=e^{z\cdot\omega_\perp}g(\omega\cdot d)\). Nonvanishing of the cleared symbol in [the Frobenius calculation, Experiment 1](hard-oblique-spheroid-frobenius.md), at one measured direction suffices.

## Experiment 1. The confocal hard-surface proof does not require a double semiaxis

Use the centered principal coordinates of [the confocal separation proof](soft-confocal-ellipsoid-all-k.md). Let the squared semiaxes be \(r_0^2+\beta_i\), with \(\beta_i\ge0,\ \min\beta_i=0\), and let
\[
 x=Q(r)\omega,\qquad
 Q_i(r)=r\ \ (\beta_i=0),\qquad
 Q_i(r)=\sqrt{r^2+\beta_i}\ \ (\beta_i>0).
\]
The complex radial base is the universal cover specified in that proof; in particular zero belongs to it when the shortest axis is simple, with real signed \(r\) on the same physical continuation. The parameter \(\ell=\log r\) below is only needed in the far strip or as the derivative \(r\partial_r\). The angular operator \(-\Delta_{S^2}+\sum_i\beta_i\omega_i^2\) has its joint eigenbasis with the individual confocal separation operators. In that common basis the physical hard problem separates: prescribe a single \(\partial_r\) mode, project the outgoing equation onto all angular modes, and use exterior Neumann uniqueness to eliminate the others. The smooth bounded wall conversion between \(\partial_r\) and \(\partial_\nu\) yields polynomial bounds on the two physical Cauchy traces from the Neumann-to-Dirichlet map. The incident coordinate Neumann datum is a degree-one angular polynomial times an exponential of a linear form, so the same compression estimate supplies the factorial angular projections. The entire signed-radial ODE on the regular cover and the normalized far-sector one-mode bound at real angles now give the compact angular exponential type and uniform far-sector estimates of the spheroid proof. This works for arbitrary \(d\).

The backward and forward finite-angle arguments in [the oblique proof, Experiments 1–4](hard-oblique-spheroid-frobenius.md) take place wholly in physical Cartesian/polar coordinates. The physical Green layer supplies all the convergent inverse-radius expansions; every bounded-angle path in large physical radius lifts to the exterior confocal chart. For the last assertion use the implicit equation \(\sum_i x_i^2/(r^2+\beta_i)=1\): with \(x=R\widehat\omega,\ |\widehat\omega|\le C,\ \widehat\omega\cdot\widehat\omega=1\), it has a unique exterior branch \(r/R=1+O(R^{-2})\) analytic in \(1/R\) and the bounded direction. It is available for every large complex radial argument in dimension three.

In the extreme angular transport of Experiment 5 the exact metric identities are unchanged:
\[
 QQ_\ell=\gamma I,\quad\gamma=r^2,\qquad
 W=\omega\cdot Q^{-2}\omega,\quad
 D=X_\ell\cdot X_\ell=\gamma^2W .
\]
Consequently formula (5) of that experiment for \(D\nabla_x U,\ D\nabla r\cdot\nabla U\) is exact. All the only remaining geometric estimates there follow from
\[
 Q=rI+O(1/r),\quad Q_\ell=rI+O(1/r),\quad
 r^2Q^{-2}=I+O(1/r^2),\quad
 |D|\le C(|r|^2+(1+|\omega|)^2)
\]
on the exterior branch. In particular \(s_\ell-s=O((1+|\omega|)/|r|)\) for \(s=d\cdot x\); the quadratic for \(s\) at fixed \(q=x-sd\) is still \((sd+q)\cdot Q^{-2}(sd+q)=1\), with both large-impact roots separated. Both transport stages therefore give the same bound \(|\Im(s-r)|\le C(1+|\omega|)\) on nonplanar invariant-surface roots coming from a fixed real parameter meridian about \(d\). The growth control holds even when the continued path leaves that parameter meridian. The angular-divisor normalization in Experiment 6 can clear coordinate poles with fixed powers of \(D\) and the \(Q_i\); choose radial factors holomorphic across the signed \(r=0\) level and behaving like the same power of \(r\) at infinity. For example multiply by \((\prod_i Q_i)^M D^M\), then normalize by a nonvanishing radial factor behaving as \(r^{-5M}\) at positive infinity: any \(Q_i\) for \(\beta_i>0\) is nonvanishing on this cover and \(Q_i^{-5M}\) does this. This removes all denominators of the finite-order derivatives, increasing \(M\) as needed. The exterior complex tangent identities persist across removable coordinate factors. Any fixed radial norm-power factors used for the anchor at infinity may similarly use such a \(Q_i\). For a triaxial solid, holes coming from inverse factors \(1/r\) are absorbed by \(\prod_i Q_i\), which includes \(r\), so the resulting holomorphic section passes through the regular signed center chart. The whole radial plane need not have a globally chosen logarithm.

The same meridian anchor and angular Jensen traces make each nonexceptional meridian part of a nonplanar wall component have constant signed \(r\). Varying these levels on a real wall patch forces the whole parameter line \(\omega=d\) in that component; \(x=Q(r)d=rd+O(1/r)\) there has bounded forward impact, already excluded. Thus the wall patch has one radial level. At that level \(\partial_r U=0\) on an open angular patch and hence on the full sphere. The high-mode elliptic shell argument from [the grouped confocal proof, Experiment 4](soft-confocal-ellipsoid-all-k.md) applies to Neumann ends because its integration-by-parts endpoint flux vanishes. When the shortest semiaxis is simple, its signed real interval may cross zero; the positive coefficients of the rotations \(L_{1j}\), \(j\ne1\), control a quantity tending to infinity in every high round band. When the shortest axis is repeated only a positive interval is needed. Consequently a level different from the true one would force the total field into a fixed finite-dimensional angular span, contrary to the weakly null plane-wave traces with nonzero norm at infinity and the decaying scattered correction. The focal rim/disk and rival lifting are as in the grouped proof. Every curved physical open wall piece accordingly has a true wall subpiece; continuity of the second fundamental form and strict convexity give equality of the entire compact rival with the solid, as in [the oblique proof, Experiment 6](hard-oblique-spheroid-frobenius.md).

**What worked.** Orthogonality of confocal radial/angle coordinates is the full geometric content of the extreme-angle transport. The essential identity \(Q Q_\ell=\gamma I\) holds for all semiaxes.

## Experiment 2. Nonprincipal incidences at small frequency

Rescale \(D\) by \(\epsilon=k\) at wavenumber one and denote its volume before scaling by \(V\). Let \(L=\mathrm{diag}(L_1,L_2,L_3)\) be the usual positive depolarization matrix, with \(\sum L_j=1\); distinct semiaxes have different depolarization factors. The static and Green integral derivation in [Experiment 7 of the spheroid proof](hard-oblique-spheroid-frobenius.md) already applies without any repeated axes:
\[
 F_\epsilon(\omega)=\epsilon^3 V[\,\omega\cdot(I-L)^{-1}d-1\,]/(4\pi)
 +O(\epsilon^4).
\]
If \(d\) is not an eigenvector of \(L\), the limiting affine pattern has nonzero backward value, strictly positive real forward value, and nonzero real transverse forward angular gradient. As before the strict optical imaginary part has order \(\epsilon^6\). The centered real forward Hessian has a dominant nonzero rank-one term of order \(\epsilon^{-3}\), so is nonscalar. The degree-one azimuthal dependence of the affine limit precludes the complex-translated zonal form and gives nonzero cleared Frobenius symbol at some fixed direction. All three tests hold for sufficiently small \(\epsilon\).

**What worked.** The leading static polarization acts diagonally in the three physical principal axes. A mixture of distinct eigendirections already supplies the needed anisotropy before the quadrupole terms.

## Experiment 3. Principal incidence for all triaxial aspect ratios

Suppose \(d=e_1\) is a principal axis with unequal transverse squared semiaxes \(B\ne C\), and write \(A,B,C>0\) for all three squared semiaxes. Reflection in both transverse coordinate planes gives zero forward gradient and hence zero optical shift for every \(k\). A complex-translated zonal pattern having zero forward gradient is genuinely zonal since \(F(d)\ne0\). It suffices to check backscatter, already nonzero at low frequency by Experiment 2's dipole formula, and a nonzero real transverse Hessian split.

Write \(a_1=\sqrt A,a_2=\sqrt B,a_3=\sqrt C\), \(\mathscr D_{ji}=a_i\partial_{a_i}L_j\), \(M=I+\mathscr D,\ \alpha=M^{-1}e_1\), \(w=L_1/(1-L_1)\). Differentiation of the Newtonian volume potential with respect to each semiaxis and its single-layer normal jump, as in [the quadratic wall calculation](hard-oblique-spheroid-frobenius.md), give the dipole and quadrupole wall traces \(g_d=x_1/(1-L_1)\) and \(u_2=\mathrm{constant}-\tfrac12\sum_j\alpha_j x_j^2\). Indeed \(a_i\partial_{a_i}\mathcal P\) is the single layer of \(h_i=x_i\nu_i\), with interior Hessian entries \(-\mathscr D_{ji}\) and exterior normal derivative \(-h_i-\sum_j\mathscr D_{ji}h_j\). In particular \(M\) is invertible: a null vector would give a decaying harmonic exterior layer with zero Neumann boundary trace, hence zero exterior and interior fields, and the jump forces its density \(\sum v_i h_i=0\). At the three axial vertices one obtains \(v_i=0\) individually. Since \(M\) is continuous throughout the connected positive semiaxis space, its determinant is positive, its value at the round sphere being \((3/5)^2>0\).

The same far integral differentiation and divergence identities give for the real forward Hessian split the leading coefficient
\[
 -\frac{\epsilon^5 V}{20\pi}
 \big[(w-2\alpha_2)B-(w-2\alpha_3)C\big]+O(\epsilon^6).
\tag{1}
\]
The following computation has no aspect-ratio exceptions. Introduce the positive measure
\[
 d\mu(x)=\frac{\sqrt{ABC}\,dx}{2\sqrt{(A+x)(B+x)(C+x)}} ,\qquad
 L_i=\int_0^\infty \frac{d\mu(x)}{a_i^2+x}.
\]
For \(i\ne j\), differentiation gives \(\mathscr D_{ij}=\int x\,d\mu/[(a_i^2+x)(a_j^2+x)]\). Its row sums vanish by scale invariance. Put \(p=\mathscr D_{12},q=\mathscr D_{13},h=\mathscr D_{23}\), define \(I_*=\int x\,d\mu/[(A+x)(B+x)(C+x)]\) and \(J_*=\int x^2\,d\mu/[(A+x)(B+x)(C+x)]\). Cofactors in the symmetric matrix \(M\) yield
\[
 \alpha_2=(-p+pq+qh+hp)/\det M,\qquad
 \alpha_3=(-q+pq+qh+hp)/\det M .
\]
Since \(p=C I_*+J_*,\ q=B I_*+J_*\), the square bracket in (1) factors as
\[
 (B-C)\left[w+\frac{2(J_*-pq-qh-hp)}{\det M}\right]. \tag{2}
\]
To prove the expression in braces strictly positive, fix \(i\) and let \(j,k\) be the other axes. In the normalized weight \(d\mu/[L_i(a_i^2+x)]\), the two functions \(x/(a_j^2+x),\ x/(a_k^2+x)\) are strictly increasing. The integral of the product of their increments over the square of that weight is strictly positive. Hence their mean product exceeds the product of their means, or \(L_i J_*>\mathscr D_{ij}\mathscr D_{ik}\). Sum this over the three choices of \(i\) and use \(\sum L_i=1\) to get \(J_*>pq+qh+hp\). This proves the measured Hessian split has nonzero leading coefficient whenever \(B\ne C\). It also gives a shorter proof of the transverse spheroid calculation without splitting the possible aspect ratios. The ellipsoidal potential and the factors used in these computations are derived in [Di Fratta's potential calculation](https://pmc.ncbi.nlm.nih.gov/articles/PMC4950212/).

If \(d\) is a principal eigenvector and the two complementary axes are equal, the ellipsoid is a spheroid illuminated axially and its [all-frequency argument](hard-axial-spheroid-all-k.md) applies. With repeated principal eigenvalues the coordinates inside the corresponding eigenspace can always be rotated to place \(d=e_1\). Consequently every possible incident direction is covered.

For each fixed \(D,d\), the scaled far pattern, backward intensity, and centered real Hessian test are real analytic at each \(k>0\); the optical denominator cannot vanish. In the nonprincipal case the squared modulus of the cleared symbol at the fixed small-frequency witness direction is another real-analytic test. In the principal case the two known reflection symmetries make this third test automatic when the Hessian split is nonzero. Since all tests are nonzero for sufficiently small positive \(k\), their failures form a discrete subset of the positive axis. This proves the stated theorem.

**What worked.** Cofactors of the static Neumann response isolate a symmetric integral \(J_*\), and a strict monotonicity inequality gives its sign for all three independent axis lengths. **Remaining frequencies.** The argument provides the fixed-frequency data tests above; it does not show that they hold at every positive \(k\) for a triaxial ellipsoid.

## Experiment 4. Recognize the complete confocal family from data without assuming an ellipsoid

Fix a trial center, axes, and distinct or repeated confocal offsets \(\beta_i\) as in Experiment 1, excluding the all-equal spherical family in this formulation. Normalize the physical far pattern to that center and wavenumber one. Suppose it arises from some nonempty admissible hard obstacle and satisfies the three measured tests at the top. In the joint orthonormal confocal angular basis \(\Phi_j\) from Experiment 1, label \(n\) by the round spectral cluster and let \(F_j\) be the measured far coefficient. Then
\[
   |F_j|\le C^{n+1}/(n!)^2\quad\text{for some fixed \(C\) and all \(j\)}
\tag{3}
\]
holds **if and only if** the physical obstacle is a solid ellipsoid of that trial confocal family.

For necessity, at the true positive level \(r_0\), in the notation \(H=\det Q,\ W=\omega\cdot Q^{-2}\omega\), the surface element is \(H\sqrt W\,d\omega\), while \(\partial_\nu=(r_0\sqrt W)^{-1}\partial_r\). The nonhomogeneous scattered coordinate Neumann trace of a plane wave is an angular degree-one polynomial times a plane exponential and has coefficient \(O(C^{n+1}/n!)\). For outgoing solution \(v_j\) with unit coordinate Neumann trace \(\Phi_j\), separation gives wall Dirichlet trace \(t_j\Phi_j\) with polynomially bounded scalar \(t_j\) and far pattern \(c_j\Phi_j\). In the Green far integral both terms are one Mathieu-type spherical projection of an observation plane exponential, or of that exponential times \(-i\hat x\cdot X_r\), uniformly in the real observation direction \(\hat x\): the factor \(\partial_\nu dS\) is the angularly constant multiple \(H/r_0\) of \(\partial_r d\omega\) on the wall. Thus \(|c_j|\le C^{n+1}/n!\) by the same degree-two spectral compression applied to the observation traces, and the two factorials multiply to prove (3).

For sufficiency we detail the normalization at infinity, which does not use a trial wall. Prescribe one outgoing far pattern \(\Phi_j\). Expand it into round harmonics and replace the degree-\(m\) harmonic block by its outgoing spherical Hankel wave with the fixed degree-dependent phase giving unit far normalization. The compressed high-degree estimate is \(\|\Pi_m\Phi_j\|\le C^{h+1}/(h!)^2\) for \(m=n+2h,n+2h+1\) above \(n\); all other block norms are at most one. On \(|R|\ge L\) the normalized spherical function \(H_m=i^{m+1} R e^{-iR} h_m^{(1)}(R)\) satisfies \(H_{m+1}=H_{m-1}+i(2m+1)H_m/R\). Thus \(|H_m|\le C_L(6/L)^m m!\) for every sufficiently large fixed \(L\): multiply the successive maximum bounds \(1+(2j+1)/L\) and absorb their fixed-in-\(L\) polynomial overhead into \(2^m\) after factoring \((2/L)^m m!\). At confocal points \(X=Q(r)\omega\) for **real** \(\omega\) and complex large \(r\) in the far sector, the physical polar radius is \(R=r+O(r^{-1})\) and its physical angular coordinate stays in a fixed bounded complex set. The homogeneous round harmonic at that coordinate costs at most \(\operatorname{poly}(m)C_1^m\) times its real angular norm. Since \((n+2h)!/(h!)^2\le3^{n+2h}n!\), choosing \(L\) sufficiently large makes the upper tail in \(h\) summable geometrically, with the extra \(n+2h+1\) absorbed likewise. The whole normalized field has real-angular supremum at these confocal points bounded by \(C_2^{n+1}n!\), and its real far pattern is \(\Phi_j\) by dominated convergence.

The resulting field outside this large confocal shell is \(h_j^\infty(r)\Phi_j(\omega)\). Indeed each projection onto another basis vector solves the separated ODE and its far-normalized trace is \(o(1)\). The longitudinal integrating factor for the radial equation \(R''+(2/r+O(r^{-3}))R'+(1+O_j(r^{-2}))R=0\) first removes the first derivative, differing from multiplication by \(r\) by \(1+O(r^{-2})\). An inverse-square integrable potential then gives the two sine/cosine asymptotics from variation of constants. If the rescaled coefficient tends to zero both constants vanish, and the zero-terminal-data Volterra estimate has norm \(O_j(1/L')\) on \(r>L'\), forcing the projection to vanish. The radial equation's stated expansion follows directly from the confocal separated equation and (2)–(4) in [the grouped proof](soft-confocal-ellipsoid-all-k.md), since \(\sum_\alpha A_\alpha=I\) at normalized wavenumber one. This argument includes any unused vector in a repeated joint eigenspace. Taking the real spherical norm and holomorphic radial Cauchy estimates at a fixed large positive radius bounds \((h_j^\infty,(h_j^\infty)')\) there by \(C_3^{n+1}n!\); on compact sets of the signed regular radial cover the ODE increases this only by \(C_K^{n+1}\).

Consequently (3) gives a normally convergent outgoing reconstruction
\[
 U=e^{id\cdot X}+\sum_j F_j h_j^\infty(r)\Phi_j(\omega)
\]
with exactly the compact angular type, uniform far radial/angular estimates and radial continuation required in Experiment 1. In the true exterior of a large enclosing sphere it equals the physical field by far-pattern matching, spherical outgoing expansion and Rellich. Bounded-angle physical layer arguments near infinity use the compact boundary of the **actual** obstacle. Every curved open physical wall patch produces a nonplanar closed complex invariant component as in the proof, hence one constant signed radial level. Two distinct signed angular Neumann levels are impossible by the same high-mode shell energy and weak plane-wave trace argument. There must be a nonflat patch on a compact regular component, and a nonflat patch cannot lie in the real \(r=0\) focal disk. The resulting nondegenerate confocal level is the entire physical wall by curvature continuity and compactness. Its positive radial level is accessible from infinity now that the solid is identified, so is the unique signed Neumann level. Explicitly it is the unique positive zero of
\[
 r\longmapsto\sum_j\left|
 \partial_r\langle e^{id\cdot Q(r)\omega},\Phi_j\rangle
     +F_j (h_j^\infty)'(r)\right|^2.
\]
This is a Parseval norm of the constructed radial derivative. The recovered semiaxes are \(\sqrt{r^2+\beta_i}\) in the trial orientation. Euclidean center and principal-axis eigenspaces are unique for a solid ellipsoid; repeated-axis rotations and ordering describe the same family.

**What worked.** The Cartesian Frobenius and optical-curvature tests are measured conditions. Once the separated continuation is obtained from the two factorials, an unknown compact physical wall supplies the otherwise missing confocal Neumann level. **Scope.** This is an exact infinite-coefficient theorem and gives no sampling or noise tolerance.
