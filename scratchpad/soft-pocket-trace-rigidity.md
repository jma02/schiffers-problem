# A boundary-only test and the exact limit of its normality shortcut

Let \(W\) be a proposed bounded smooth Dirichlet pocket, parametrised
on its whole wall by a diffeomorphism \(X:S^{N-1}\to\partial W\),
\(N\ge2\). The single-component spherical topology is an assumption
of this version. Use coordinates relative to a chosen origin and the
probability round measure \(d\mu\); \(J_X d\mu=dS_{\partial W}\).
The functions below are computed from the *proposed pocket*, not
from additional physical illuminations. Fix \(k>0\). Define
\[
 H_f(x)=\int e^{ikx\cdot\omega}f(\omega)d\mu(\omega),\qquad
 (Tf)(\eta)=H_f(X(\eta)).
\]

## At least two conormal directions must survive

Let \(v_1,\ldots,v_m\) be a basis of the Dirichlet eigenspace at
\(k^2\), complexified, and put
\(\rho_j(\eta)=J_X(\eta)\partial_\nu v_j(X(\eta))\). Form the
\(m\times m\) Hermitian Gram matrix
\[
                 G_{ij}=\langle T\rho_i,T\rho_j\rangle_{L^2(d\mu)} .
\]
If a physical plane-wave total field of *any* admissible sound-soft
obstacle restricts to an eigenfunction on this pocket, then
**\(\operatorname{rank}G\ge2\)**, for *every* choice of parametrisation
and centre. Thus at multiplicity two even one certified null vector
rules out the pocket, at any incidence. There are no unobserved
obstacle parameters in the test. It uses only two surface integrations
per response (a trace transform and its Gram pairing) and no
continuation from sampled interior points to infinity.

Indeed the \(\rho_j\) are independent by boundary Cauchy uniqueness.
Green's identity against the incident planes gives \(T^*\rho_j=0\).
Write \(r=\operatorname{rank}G\). There are \(m-r\) independent
densities in their span whose Herglotz fields vanish on the wall.
Those fields give \(m-r\) independent elements of the eigenspace by
entire continuation and Fourier injectivity. Each tends uniformly to
zero at real infinity: stationary phase for smooth densities followed
by uniform approximation of the integrals using \(L^1\) convergence
of smooth approximants suffices. Their span cannot meet the complex
two-plane spanned by \(U,\bar U\) on the pocket except at zero.
An intersection would continue on the connected physical exterior;
the leading terms \(\alpha e^{ikd\cdot x}+\beta e^{-ikd\cdot x}\)
cannot tend to zero unless both coefficients vanish. Hence
\(m\ge m-r+2\). The same proof applies to a smooth attached discrepancy
if its physical restriction is a Dirichlet mode. The rank test makes
no assertion that the actual obstacle is parametrised by \(X\).

On the span of the charges \(G\) is the form of \(T^*T-TT^*\) since
\(T^*\rho_j=0\). Normality would give rank zero, as happens for
[ellipsoids](soft-confocal-pocket-operator.md). It is tempting to seek
a parametrisation making \(T\) normal for a general wall. The following
rigidity shows exactly where that shortcut stops.

## A normal Fourier trace at just one frequency forces an ellipsoid

For any \(C^2\) map \(X:S^{N-1}\to\mathbb R^N\), even without the
pocket assumptions, \(T\) is normal **if and only if**
\[
                  X(\eta)=B\eta,\qquad B^\top B=BB^\top
\]
for a real matrix \(B\). In particular a smooth embedded wall admits
such a centre and parametrisation exactly when it is an ellipsoid.
This statement concerns the *unweighted* trace with the round
angular measure, not arbitrary two-sided operator weights.

Let \(C(\eta,\zeta)\) be the continuous kernel of \(TT^*-T^*T\). Its
first term is the spherical average of
\(e^{ik(X(\eta)-X(\zeta))\cdot\omega}\), real by antipodal symmetry.
The second is the average of \(e^{ik X(\omega)\cdot(\zeta-\eta)}\).
If \(C=0\), differentiating its imaginary part at \(\zeta=\eta\)
in a tangent direction \(v\) gives \(v\cdot\int X\,d\mu=0\). Tangent
vectors from all points exhaust \(\mathbb R^N\), so the mean is zero.
Put \(M=\int XX^\top d\mu\). Differentiating the real part twice
along a unit-speed geodesic in \(\zeta\) gives
\[
 \left.\frac{d^2}{dh^2}\Re C(\eta,\exp_\eta(hv))\right|_{h=0}
      =-\frac{k^2}{N}|D_vX|^2+k^2 v^\top M v .
\]
The acceleration terms disappear because the real exponential has
zero first derivative at zero phase. The factor \(1/N\) is the
second moment of the uniform unit sphere. Trace over an orthonormal
tangent frame and integrate in \(\eta\). For **any centred** \(X\)
this gives the exact defect identity
\[
 -\frac{N}{k^2}\int
     \left.\Delta_{S,\zeta}\Re C(\eta,\zeta)\right|_{\zeta=\eta}d\mu(\eta)
 =\int |\nabla_S X|^2\,d\mu-(N-1)\int |X|^2\,d\mu
 \ \ge\ (N+1)\|X-\Pi_1 X\|_2^2 .                                    \tag{1}
\]
Here \(\Pi_1\) is round degree-one projection componentwise. The
inequality is the spherical spectral gap \(2N-(N-1)=N+1\). If \(T\)
is normal, equality forces every coordinate to have degree one, so
\(X=B\eta\). The pointwise second derivative then gives \(B^\top
B=BB^\top\) since \(M=BB^\top/N\). Conversely for such a \(B\) the
two kernels are equal by \(|B(\eta-\zeta)|=|B^\top(\eta-\zeta)|\)
and rotation invariance. For an embedding, \(B\) is nonsingular;
every centred ellipsoid has a symmetric positive parametrisation.
In contrast a *radial* parametrisation \(X(\eta)=r(\eta)\eta\) can be
normal only for a sphere, since every direction would be an eigenvector.

**Worked:** the finite charge Gram test remains valid when the full
operator is nonnormal. Normality itself, at even one prescribed
frequency, is rigid; (1) measures high-degree shape content. **What
failed / remains:** nonnormality of the full trace does not imply
rank two on its finite conormal space, and rank two does not make a
pocket physical. Small operator norm of the commutator does not
control its second derivatives. On the circle the positive radial
graphs \(r(\theta)=1+\cos(n\theta)/n\), \(n\ge3\), have trace operators
within \(O(k/n)\) of that of the unit disk in Hilbert-Schmidt norm
by \(|e^{ia}-e^{ib}|\le|a-b|\); their right-hand defect in (1), before
the inequality, equals \(\int |r'|^2d\mu=1/2\). They are not proposed
physical counterexamples.
