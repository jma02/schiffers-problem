# The angular moment of a real shell doublet must contain a negative antipodal atom

Let \(K\Subset D\) be smooth strictly nested sound-soft solids with a connected shell, at one positive wavenumber \(k\) in dimension \(n\ge2\). The far normalization is \(u^s=r^{-(n-1)/2}e^{ikr}F(\omega)+O(r^{-(n+1)/2})\). Let \(E\) be the real shell eigenspace with Dirichlet conditions at both walls. No numerical far-field differentiation or proposed incident direction is required for the doublet tests below. The pre-existing [incident-layer and derivative-subspace algorithm](shell-response.md) gives a different, exact characterization for a proposed pair.

## 1. A sesquilinear flux computable in a bounded shell

Choose a closed separating surface \(\Sigma\) in the interior of the shell, enclosing \(K\), with outward-pointing normal. For local solutions set
\[
 J(a,b)=(2ik)^{-1}\int_\Sigma(\bar b\,\partial_\nu a-a\,\partial_\nu\bar b),\qquad D_j=(ik)^{-1}\partial_j.
\]
The form is Hermitian and independent of the separating surface by Green's identity. For sufficiently small common translations the surface remains homologous in the shell and the local solutions remain defined. Differentiating its unchanged flux gives \(J(D_j a,b)=J(a,D_j b)\). Thus polynomial derivative products obey
\[
 J(p(D)a,q(D)b)=J((p\bar q)(D)a,b).
\]
The symbols are ordinary polynomials on the unit sphere, since \(\sum D_j^2=1\) on Helmholtz solutions. Every derivative here can be taken strictly inside the shell, even when its physical walls are only \(C^2\). Shell eigenfunctions, or their outer Cauchy data continued inward through their free collar, give the inputs.

For the physical total \(U=I_d+w\) of a collision, define \(m=\int|F|^2d\omega>0\). For every polynomial \(p\),
\[
 J(p(D)U,U)=\int p(\omega)|F(\omega)|^2d\omega-mp(d).
\]
Indeed \(J(U,U)=0\) on either soft wall. The solution \(W=(p(D)-p(d))U\) is outgoing with leading coefficient \((p(\omega)-p(d))F(\omega)\). Its far pairing against \(I_d\) vanishes, by the plane-wave Green representation evaluated at \(d\), while its pairing against \(w\) is the indicated angular integral. This proves the formula without applying stationary phase to squared singular incident amplitudes. All measures in this section use ordinary surface measure.

For *even real* symbols \(p(-\omega)=p(\omega)\), the functional is alternating in the two real phases. Explicitly, for \(u,v\in E\), let \(\ell_{u\wedge v}(p)=J(p(D)(u+iv),u+iv)\). The operator \(p(D)\) is real on real fields, and is symmetric for the Hermitian flux. For two real fields its flux pairing is purely imaginary; thus the two diagonal terms vanish and the surviving term is \(2\Im J(p(D)u,v)\). This extends linearly to bivectors in \(\bigwedge^2 E\), with the natural alternating convention.

If \(\dim E=2\), a real basis supplies a single \(\ell\), defined up to multiplication by a real nonzero scalar. Under collision it has an orientation and scale for which it is integration against
\[
  \rho(\omega)d\omega-\tfrac12m(\delta_d+\delta_{-d}),\qquad
  \rho(\omega)=\tfrac12(|F(\omega)|^2+|F(-\omega)|^2).
\]
Here \(\rho\) is even, real analytic, positive almost everywhere, and has integral \(m\). Thus a collision imposes a very specific measurable singularity even in the absence of an exterior continuation of trial eigenmodes. For smooth angular Herglotz illumination the same flux has a smooth angular density, obtained by subtracting the incoming angular intensity (directions reversed) from the outgoing one. In particular if the real eigenspace is spanned by modes that arise from smooth Herglotz incidences on the inner obstacle, no pure traveling plane wave can collide. The tests below use bounded-shell integrals in place of this external representation assumption.

**What worked.** Restricting to even angular polynomials makes the entire angular functional depend on the real two-plane alone, with only a scalar orientation to determine. Smooth scattering densities cannot cancel its compulsory singular mass. **Limit.** The even moments cannot certify that an arbitrary complex vector in a physical two-plane is *itself* a pure incoming wave: replacing \(U\) by \(aU+b\bar U\) rescales the same functional by \(|a|^2-|b|^2\).

## 2. Strict moment inertia, angular power and reconstruction of the possible axis

On the space of even polynomial restrictions of degree at most \(2s\), \(s\ge1\), form the real Gram matrix \(\ell(p_i p_j)\) in any genuine basis modulo the sphere relation. In the physical orientation it is **nonsingular with exactly one negative eigenvalue at every degree**. Its integral-density part is positive definite. The negative point evaluation is rank one and vanishes on \(p(d)=0\). There is a strict negative test: \(p=1-\epsilon(1-(\omega\cdot d)^2)\) with \(0<\epsilon<1\) has \(p(d)=1\) and \(\int |p|^2\rho<m\). A definite matrix minus rank one with one strictly negative direction has no zero eigenvalue. In particular one singular matrix, two eigenvalues of each sign, or incompatible orientations across degrees exclude every physical incidence of the doublet. This is a finite test whenever a failure occurs.

There is also a direction-free spectral power test. Use real degree-\(l\) spherical harmonics \(Y_{lj}\) orthonormal for *probability* surface measure, with \(h_l\) their dimension, and define for even \(l\)
\[
 E_l(p)=h_l^{-1}\sum_{j=1}^{h_l}|\ell(pY_{lj})|^2.
\]
For any fixed even real polynomial \(p\), a collision forces one constant \(c>0\), independent of \(p\), with
\[
 E_l(p)=c\,p(d)^2+O_p(C_p^l/l!).
\]
The addition theorem gives \(\sum_jY_{lj}(d)^2=h_l\). The smooth coefficient vector of \(p\rho\) decays factorially in \(l\). Indeed \(F\) is the angular Fourier transform of the finite wall conormal, up to a fixed factor. Its squared modulus is the transform of a compactly supported finite correlation measure. Expand the plane exponential in its Taylor polynomial before integrating over that measure, and use harmonic orthogonality to all degrees less than \(l\). The uniform remainder after compensating for the fixed degree of \(p\) is bounded by \(C_p^l/l!\), after adjusting the constant. The triangle inequality on the Euclidean coefficient vectors proves the displayed estimate. This calculation is unaffected by the normalization of the surface measure in the definition of \(\ell\).

Hence failure of a finite strictly positive limit for \(E_l(1)\) rules out every direction. If this limit exists, the formulas
\[
   H_{ij}=\sqrt{\lim_{l\to\infty,\ l\,\mathrm{even}}E_l(1+\omega_i\omega_j)/E_l(1)}-1
\]
must all exist and produce the *same rank-one orthogonal projection* \(H=dd^t\). This determines the possible antipodal pair without a trial axis. The positive square root is valid since \(1+\omega_i\omega_j\ge0\). Every polynomial vanishing on the recovered axis must have factorially vanishing weighted power. These are necessary, exact-data checks; a finite number of apparent asymptotic matches is not a proof of a limit.

For arbitrary multiplicity, compute the finite symmetric matrices \(Q_l\) on \(\bigwedge^2 E\) whose quadratic form is \(h_l^{-1}\sum_j|\ell_A(Y_{lj})|^2\). A collision requires a nonzero *decomposable* bivector \(A\) with this sequence tending factorially fast to a strictly positive constant and passing the weighted projection and strict-inertia tests above. In particular \(\|Q_{l_i}\|\to0\) on any even subsequence, or \(\lambda_{\min}(Q_{l_i})\to\infty\), excludes all single waves at the resonance. If all the basis bivector moment functionals have smooth angular densities the first test holds automatically. Finite-degree failures can be tested jointly over the normalized real Grassmannian by the standard quadratic decomposability equations and matrix inertia.

**What worked.** The negative angular mass gives both strict finite-dimensional tests and a factorially sharp large-degree signature distinguishing it from genuinely smooth angular radiation. **Limit.** Unbounded-shell analytic continuation was eliminated; arbitrary interior eigenfunctions need not by themselves give a finite signed angular measure of any kind. The conclusions above need only the implication from a physical collision.

## 3. The second moment and symmetry obstruction

For a physical wall, with \(q=\partial_\nu U\) and \(j=\Im(\bar q\nabla_\Gamma q)\), define \(\Theta=\int[\nu\otimes j+j\otimes\nu]\). In the physical orientation its value is
\[
 \Theta=2k^3\int(\omega\omega^t-dd^t)|F(\omega)|^2d\omega.
\]
To check the formula directly take the outgoing field \((\partial_i\partial_j+k^2d_i d_j)U\), which has zero forward far value and far amplitude \(k^2(d_i d_j-\omega_i\omega_j)F\). Green's identity on the soft wall identifies its pairing against \(\bar q\) with the outgoing–outgoing term \(-2ik\int k^2(d_i d_j-\omega_i\omega_j)|F|^2\). The imaginary part of \(\bar q\partial_i\partial_jU\) on that wall is \(\nu_i j_j+\nu_j j_i\): the normal-normal and purely tangential Hessian components are real curvature coefficients times \(q\) by Dirichlet data and the equation, and the mixed components differentiate \(q\) tangentially. The outer wall has an analytic physical field across it in a strict collision, even at \(C^2\) regularity. For trial modes the interior-surface flux with the quadratic symbols computes the corresponding bivector tensor without differentiating a rough boundary trace.

The matrix is traceless and positive definite on \(d^\perp\). Its inertia therefore has \(n-1\) positive eigenvalues and one negative. The eigenplane determines it up to one common factor at multiplicity two. For example any shell isometry acting with determinant \(-1\) on the real doublet sends \(\Theta\) to its negative up to orthogonal conjugacy. Paired opposite eigenvalues are incompatible with the required inertia for \(n\ge3\). The entire even functional gives the stronger version in *every* dimension: rotation/reflection by the spatial linear part would send the signed even measure to its negative; a measure with positive almost-everywhere diffuse density and finitely many atoms cannot have this property. Translations of the isometry do not affect the derivative symbols or flux. In the prior eccentric-shell pressure countermodel the measured moment fails already at second order: the conormal phase current is purely azimuthal, and averaging its symmetric normal product about the axis gives zero. Thus that explicit resonant model, despite matching both translation pressures and torques, is excluded by the measured tensor. [Eccentric shell and its physical pressure match](nested-contact-and-pressure.md)

## 4. Separating a pure plane from arbitrary distributional Herglotz illumination

This experiment assumes a candidate shell mode extends physically for an incident Herglotz angular distribution \(g\). Its outgoing scattered coefficient is denoted \(F\), and \(C=(2\pi/k)^{(n-1)/2}e^{-i\pi(n-1)/4}\) is the outgoing stationary-phase constant for the convention \(I_g(x)=\langle g(\eta),e^{ik\eta\cdot x}\rangle\). Let \(T_{R,a}f(x)=f(Rx+a)\). Local Hermitian motion fluxes \(J(T_{R,a}U,U)\), together with the outgoing coefficient, determine \(g\) up to a single addition \(itF/C\), \(t\in\mathbb R\).

For smooth \(g\) the angular identity is the integral of the following expression against \(d\omega\):
\[
 e^{ik(R\omega)\cdot a}\big[F(R\omega)\overline{F(\omega)}+Cg(R\omega)\overline{F(\omega)}+F(R\omega)\overline{Cg(\omega)}\big].
\]
Indeed the outgoing intensities use amplitude \(Cg+F\) with angular argument in momentum coordinates; the incoming amplitude is \(\bar Cg\) in the same coordinates. The regular–regular term cancels. The formula for distributions follows by smoothing \(g\): incident Herglotz sums converge in all derivatives on bounded sets, the physical outgoing problem depends continuously on its smooth wall data in these local norms, and the surviving right side pairs at most one distribution with a smooth angular factor. The dependence on \(R,a\) on the right is real analytic on the whole motion group since \(F\) is real analytic; in terms containing the rotated distribution one first changes variables so it acts on an analytic rotated test. Thus local knowledge determines the right side for all real motions, even if some moved physical Cauchy surfaces no longer lie in the shell.

To prove the claimed ambiguity take a difference with fixed \(F\) and write \(h=C(g_1-g_2)\). Fourier uniqueness in \(a\), restricted to the compact angular sphere, gives the zero distribution \(h(R\omega)\overline{F(\omega)}+F(R\omega)\overline{h(\omega)}\) for every \(R\). Equivalently the distribution \(K(\theta,\eta)=h(\theta)\bar F(\eta)+F(\theta)\bar h(\eta)\) pulls back to zero along the smooth surjective submersion \((R,\omega)\mapsto(R\omega,\omega)\). This forces \(K=0\) by local product coordinates and integration against a unit-mass test in the submersion fibers. Contracting the second variable with a test that pairs nontrivially with \(F\) shows \(h\) is a scalar multiple of \(F\), and substitution makes this multiple purely imaginary. Conversely such an addition cancels in the displayed observable for fixed \(F\).

There is **no residual ambiguity** if \(F\) also equals the measured column from the plane \(I_d\) for that very outer soft obstacle, and the local fluxes match those for \((\delta_d,F)\). Let \(A_D\) denote its far operator mapping angular Herglotz input to its scattered coefficient. The pure input and proposed input give the same \(F\), hence \(A_D(g-\delta_d)=0\). But \(F=A_D\delta_d\) lies in \(\overline{\operatorname{Ran} A_D}\) by smooth approximate identities and continuity of the angular kernel. The lossless scattering matrix is unitary and differs from identity by a scalar multiple of \(A_D\), so \(A_D\) is normal and \(\ker A_D\perp\overline{\operatorname{Ran}A_D}\). Since \(F\ne0\), \(A_DF\ne0\). This forces the putative \(itF/C\) to vanish. This conclusion does not require knowing \(A_D\) at any other actual incidence. The role of normality here is an exact uniqueness argument, not an extra measurement. The same argument removes the last one-dimensional Herglotz residual in the [separating-sphere bilinear flux test](soft-shell-rigid-motion-flux.md) when its outgoing coefficient already matches the prescribed column.

**What worked.** The full local rotations and translations determine an angular two-variable interference distribution in this representable class, and the measured-column range condition removes its remaining scalar ambiguity. **Limit.** A general shell eigenfunction can have merely a local analytic incident germ with no distributional Herglotz extension. Analytic continuation of the measured motion formula for such a mode is not asserted here.
