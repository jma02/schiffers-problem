# Recognizing the prescribed incident plane from sparse real observations of a shell mode

Suppose a field \(V\) continued from a bounded Dirichlet shell satisfies the native zero-wall conditions of both candidates and reaches their common physical exterior. Fix \(k>0\) and the prescribed plane \(p_d(x)=e^{ikd\cdot x}\) in dimension \(n\ge2\). Consider common fields whose incident angular measure is a finite sum of point masses plus a real-analytic density on the sphere. The coefficients can be complex. Both physical quadratures of a hypothetical match belong to this class, since reversal adds the opposite atom and the analytic far-field density of a compact scatterer.

There is an exact test of whether this *particular* \(V\) has incident wave \(p_d\). It uses only its complex values at clusters of real points in any prescribed open observation cone. They may be arbitrarily sparsely spaced in radius. If the only possible atoms are the prescribed opposite pair, two points per radius suffice. The test retains the smooth correction that the rank-two atom count alone leaves undetermined. [Reversal and the correction space](22-relative-angular-cost.md) · [Earlier recognition using entire regular parts and imaginary rays](39-two-walls.md)

## The observation directions and two tests

Let \(p=(n-1)/2,\ h=\pi/(2k)\). Take a direction \(e\) inside the cone, an orthonormal frame \(e_1,\dots,e_{n-1}\) of its tangent plane, and positive rationally independent numbers \(\alpha_1,\dots,\alpha_{n-1}\). For \(r>2\) define

\[
 t_j(r)=(\log r)^{-\alpha_j},\qquad
 \omega_r=\frac{e+\sum_j t_j(r)e_j}{|e+\sum_j t_j(r)e_j|}.
\]

For any sequence \(r\to\infty\), eventually all observations lie in the cone. Write \(W=V-p_d\) and, for integers \(s\ge0\), measure

\[
 w_s(r)=W((r+sh)\omega_r),\qquad
 z_s(r)=(r+sh)^p e^{ik(r+sh)}w_s(r).
\]

Then \(V\) has exactly the prescribed incident plane if and only if both estimates hold on the chosen sequence:

\[
 \max_{0\le s\le\lceil\log r\rceil}|w_s(r)|=O(r^{-p}),\qquad
                   |z_0(r)+z_1(r)|=O(r^{-1/2}).                 \tag{1}
\]

The second estimate may use any fixed exponent in \((0,1]\). If the support of the residual atoms has cardinality at most \(m\), the first maximum needs only \(0\le s<m\). In particular, for atoms at \(d,-d\) use just the same two observations as in the second estimate. The test concerns one fixed linear combination of the shell modes throughout the sequence.

For the proof, every nonzero real-analytic function \(b\) near \(e\) has

\[
 b(\omega_r)=C(\log r)^{-\mu}+o((\log r)^{-\mu}),\quad C\ne0,\quad\mu\ge0.       \tag{2}
\]

In the indicated analytic chart take the least weighted degree \(\mu=\alpha\cdot\beta\) of a nonzero Taylor monomial. Rational independence gives uniqueness, and only finitely many monomials have weight below any bound. Taylor expansion through an ordinary degree \(N\) with \((N+1)\min_j\alpha_j>\mu\) controls the remainder. This works for complex-valued \(b\) and in particular for \((\nu-\nu')\cdot\omega\) whenever \(\nu,\nu'\) are distinct directions.

Let the residual plane atoms of \(W\) be \(a_\nu p_\nu\) at \(m\) distinct directions. The remaining smooth Herglotz field and the outgoing field are uniformly \(O(r^{-p})\), by stationary phase and the outgoing expansion. Use the first \(m\) observations in (1). They give a Vandermonde system for the unknowns \(a_\nu e^{ikr\nu\cdot\omega_r}\), with nodes \(\exp(ikh\nu\cdot\omega_r)\) and right side \(O(r^{-p})\). The nodes are eventually distinct, with each mutual distance bounded below by an inverse power of \(\log r\) by (2). There is no phase alias since \(kh=\pi/2\) and \(-1\le\nu\cdot\omega_r\le1\). The Vandermonde inverse therefore grows at most as a fixed power of \(\log r\), by its determinant and bounded cofactors. Every \(a_\nu\) vanishes.

After removal of the atoms the same asymptotics give uniformly
\[
 W(R\omega)= R^{-p}\{e^{ikR}A_+(\omega)+e^{-ikR}A_-(\omega)+O(R^{-1})\}.
\]
Here \(A_-\) is a fixed nonzero dimensional multiple of the residual incident density at \(-\omega\). Indeed the two stationary points of the spherical Herglotz integral are \(\pm\omega\) and have nonsingular Hessians. The outgoing correction contributes only to \(A_+\). The two observations at distance \(h\) use the **same** direction \(\omega_r\). Since \(e^{2ikh}=-1\), they yield
\[
                \tfrac12(z_0(r)+z_1(r))=A_-(\omega_r)+O(r^{-1}).
\]
If \(A_-\not\equiv0\), analyticity and connectedness make its germ at \(e\) nonzero, and (2) contradicts the second estimate. Conversely a genuinely outgoing residual satisfies both estimates, with \(O(r^{-1})\) in the second. Outgoing Dirichlet uniqueness on each native exterior now identifies \(V\) with the physical total for the given plane on both candidates. For a shell restriction alone, the continuation and both native trace conditions still have to be verified. [Outgoing expansion from a compact source](12-wall-constraint.md)

For a normalization check, take \(n=3,\ k=1\). The outgoing monopole \(W=e^{ir}/r\) gives \(z_0+z_1=0\) exactly at every radius. The regular monopole \(W=\sin r/r\), the incident Herglotz wave with uniform probability density, gives \(z_0+z_1=i\) at every radius. Both pass the first estimate in (1); the two point values distinguish their incoming components.

## What a straight ray or a merely smooth density can hide

For a physical example of exact invisibility on one *straight* observation ray, take two concentric soft circles. Choose an inner radius \(a\) with \(J_1(ka)\ne0\). The radial dipole factor
\[
 Q(r)=J_1(kr)-\frac{J_1(ka)}{H_1^{(1)}(ka)}H_1^{(1)}(kr)
\]
is a nonzero constant times a real oscillatory Bessel combination. Any later zero \(b>a\) gives a second genuine wall. For any straight observation ray at polar angle \(\phi\), the returning total \(Q(r)\sin(\theta-\phi)\) vanishes identically on the ray despite its nonzero incident dipole and nonzero scattered wave. Reflection-odd angular densities are invisible to restriction of an entire Herglotz field to the reflection axis. This mechanism concerns the chosen field and samples; it does not force a geometric reflection of an arbitrary candidate pair. [Physical circular doublets](16-infinite-rank.md)

There is a stronger failure for a smooth, nonanalytic density, even on a whole observation cone. Work in the plane with normalized angular measure, so the density \(1\) gives \(J_0(kr)\). Let \(C,-C\) be two sufficiently narrow opposite angular intervals. Choose \(0<\epsilon\ll1\) and a smooth density \(g\) with \(g(-\nu)=\overline{g(\nu)}\), equal to \(-i\epsilon/4\) on \(C\), \(+i\epsilon/4\) on \(-C\), and \(1\) off slightly enlarged intervals, with bounded interpolations. Put \(\Phi^+=(i/4)H_0^{(1)}(k|x|)\). For an optional prescribed balanced pair use \(B(x)=a p_d(x)+\bar a p_{-d}(x)\) with \(a\) sufficiently small. The real field
\[
      V=B+H_g+\epsilon\Re\Phi^+
       =\big[B+H_{g-i\epsilon/4}\big]+\epsilon\Phi^+
\]
has the indicated incoming field in brackets and a nonzero scattered monopole. The identity uses \(\Im\Phi^+=J_0/4\).

The \(L^1\) norm of \(g-1\) is small by the widths of the intervals, which bounds \(H_g-J_0\) in any fixed real \(C^2\) norm. On a compact annulus containing the first two positive zero circles of \(J_0\), the other two perturbations are also \(C^2\)-small. Hence the perturbed real total has two strictly nested convex analytic zero curves, each a radial graph, and one strict sign between them. This follows from the nonzero radial derivative on the two zero circles, uniform signs outside their thin collars and the implicit function theorem. Both filled curves are genuine sound-soft obstacles for this incidence. The shell eigenvalue is its simple ground state by the constant sign. The complete common mode space is thus one dimensional. In particular keeping the two nonzero antipodal atoms by themselves does not give a traveling-plane match. [Ground-state construction with nested analytic walls](14-exact-finite-moments.md)

On every smaller closed interval inside \(C\), \(V-B\) decays faster than every power of radius. To see this, the incident density \(g-i\epsilon/4\) is identically zero around \(-C\), so every incoming stationary-phase coefficient vanishes there in the observation cone \(C\). The remaining field \(V-B\) is real. At fixed observation direction its outgoing coefficients must be conjugates of the incoming coefficients, by uniqueness of the two oscillatory asymptotic series. Equivalently, near \(C\) the incident density is exactly \(-i\epsilon/2\), whose outgoing stationary-phase series cancels the monopole term by the identity for \(J_0\). Nonstationary contributions are rapidly decaying uniformly on smaller intervals. Thus even a true nonzero radiated field and actual nested walls do not make a merely smooth incident remainder detectable on one cone.

The test (1) determines which combination, if any, of suitably continued shell modes carries the calibrated traveling plane. The two opposite singular directions still require only two real mode directions in a true match. The rank count gives neither outgoingness of the residual for a chosen combination nor a third independent shell mode; an abstract reciprocal scattering model even realizes the exact two-dimensional alternative. Ruling it out for an arbitrary pair of ordinary homogeneous obstacles remains open. [Reciprocal rank-two countermodel](19-tail-range.md)
