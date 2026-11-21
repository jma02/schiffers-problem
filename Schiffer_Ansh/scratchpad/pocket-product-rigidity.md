# A physical rank dichotomy for the two fields in a trapped planar pocket

Let \(P\) be a bounded component of the joint exterior of two sound-soft planar obstacles with equal complex far fields for the same incident traveling wave and frequency \(k>0\). Let \(u=(\Re U_1,\Im U_1)^T\) and \(v=(\Re U_2,\Im U_2)^T\) on that pocket. Each pair is real-linearly independent on every patch by physical continuation. Each product \(u_a v_b\) belongs to \(H^1_0(P)\): at least one field vanishes on each boundary point, the physical gradients are bounded up to each wall, and signed truncation away from zero gives the zero-trace assertion without any smoothness requirement on pocket junctions. Write \(t(P)\) for the dimension of intersection of the two real phase spaces.

## Experiment 1. Multiplying both phases of a physical planar solution

Suppose on an open patch a real-valued analytic \(h\) multiplies *both* independent real quadratures of a total field (or any invertible real recombination of them) into solutions of the same Helmholtz equation. Then \(h\) is constant.

For the proof let the recombined complex field be \(V=\rho e^{i\theta}\). Its phase gradient is nonzero on some open set: constancy on any nonzero patch would contradict real phase independence. If \(h\) is nonconstant, choose a smaller patch where \(\rho>0,\nabla\theta\ne0,\nabla h\ne0\). The two Helmholtz equations give
\[
 \operatorname{div}(\rho^2\nabla\theta)=0,\qquad
 \nabla h\cdot\nabla\theta=0,\qquad
 \operatorname{div}(\rho^2\nabla h)=0.
\]
Define the local stream \(\nabla\psi=\rho^2J\nabla\theta\), with \(J\) counterclockwise rotation by \(\pi/2\). The orthogonal pair \((\theta,\psi)\) is a coordinate chart, and \(h=H(\psi)\), \(H'\ne0\). Because \(\operatorname{div}(\rho^{-2}\nabla\psi)=0\), the final displayed equation yields
\[
 H''+4H'\partial_\psi\log\rho=0.
\]
Consequently \(\rho=R(\theta)S(\psi)\) with positive factors. Now \(t=\int R^2 d\theta\), \(s=\int S^{-2}d\psi\) have \(\nabla s=J\nabla t\), so \(t+is\) is a local conformal coordinate. In it \(V=X(t)Y(s)\), where \(X=R(\theta(t))e^{i\theta(t)}\) and \(Y=S(\psi(s))\) is real. Both real quadratures of \(V\) are products with the same \(Y\).

Let \(z=Z(t+is)\) be the local physical coordinate, \(W=Z'\). Restrict to a patch on which one real part \(X_1\) is nonzero. The transformed equation gives \(k^2|W|^2=-X_1''/X_1-Y''/Y\). In particular \(\partial_t\partial_s|W|^2=-2\Im(W''\bar W)=0\), so the holomorphic real-valued function \(W''/W\) is a real constant \(c\). This gives the entire local web classification directly. For \(c=0\), \(Z\) is linear or quadratic, giving Cartesian or parabolic coordinates after translations, rotation and scaling. For \(c>0\), \(Z=Ae^{\sqrt c(t+is)}+Be^{-\sqrt c(t+is)}+C\). One nonzero exponential gives polar coordinates. Two give elliptic coordinates after a complex translation of the parameter and a physical direct similarity. For \(c<0\), exchange the two axes by multiplying the parameter by \(i\), reducing to \(-c>0\).

The separated forms give one common real separation eigenvalue for the two real quadratures. Indeed \(|Z'|^2=A_0(t)+B_0(s)\) and \(-Y''/Y-k^2 B_0\) is constant. Both real parts of \(X\) solve the corresponding same real scalar ODE. Undoing the invertible real recombination, the physical field \(U_1\) satisfies \(LU_1=\lambda U_1\) on this patch, for a standard real separation operator of that web and real \(\lambda\). The global Cartesian formulas for those commuting operators and the far-field calculations are given in [the separable-chamber note](free-chambers-separable-walls.md). This use needs only the eigenrelation on an open patch. The formula in Cartesian coordinates extends it over the whole connected physical exterior regardless of focal or chart singularities.

For clarity, the contradiction is short. In a Cartesian web take \(L=\partial_x^2\); its action on the incident wave determines \(\lambda=-k^2d_x^2\), and on the outgoing far field gives \((\omega_x^2-d_x^2)F(\omega)=0\). This forces \(F=0\). In the polar and elliptic cases the operator is \(-R_0^2\) plus constant translation derivatives and a constant, with \(R_0\) rotation about the chosen center. Its incident term grows quadratically on a generic ray while its scattered term is \(O(r^{-1/2})\). In the parabolic case \(L=-(R_0\partial_y+\partial_yR_0)\) has a linearly growing incident term on a generic ray if \(d_y\ne0\). In the axial case \(d_y=0\) the incident eigenvalue is \(ikd_x\), inconsistent with real \(\lambda\); its scattered term is still \(O(r^{-1/2})\). Translations and angular derivatives preserve the usual scattered far asymptotics. Finally a nonempty bounded soft generator cannot have zero far field, since the incident plane never vanishes. This excludes a nonconstant multiplier.

**What worked.** The same multiplier for both measured phases forces an additive conformal metric and one real separation eigenvalue, which the actual incident and outgoing behavior excludes. A single real solution alone gives just one scalar multiplier equation and lacks the orthogonal stream reduction.

## Experiment 2. Exact rank of the four zero-trace products

A dependence among the four products is \(u^T A v=0\) with a nonzero constant real \(2\times2\) matrix \(A\). It cannot have rank one: the product of two nontrivial real analytic phase combinations cannot vanish identically on an open set. Hence \(A\) is invertible. On a patch with \(u,v\ne0\), orthogonality gives \(v=hJA^Tu\) for real analytic \(h\). Experiment 1 forces \(h\) constant. Continuation across all of connected \(P\) gives a constant invertible relationship, so \(t(P)=2\). Conversely if \(t(P)=2\), an invertible change of basis makes the products the three quadratic monomials in the independent phases of \(u\). These are independent because the ratio of the phases is a nonconstant analytic function on a smaller patch. We therefore have
\[
 \dim_{\mathbb R}\operatorname{span}\{u_a v_b:1\le a,b\le2\}
 = \begin{cases}3,&t(P)=2,\\4,&t(P)=0\ \text{or}\ 1.\end{cases}
\]
Thus the four-product mass matrix is positive definite in every phase-space mismatch. Its full four-dimensional Ritz matrix bounds the fourth Dirichlet eigenvalue of the pocket, upgrading the previous three-dimensional general guarantee. [Earlier product and phase tests, section 3](pocket-heat-trace-and-currents.md)

**What worked.** A single algebraic relation suffices; no assumption on the size, shape, or corner regularity of the pocket enters. This establishes independence and a four-mode test, with no upper bound at \(k^2\) unless the actual product energies yield one.

## Experiment 3. The full product form and opposite current

For any real constant matrix \(A\), set \(p_A=u^TAv\), and define \(j_{u,l}=\det[u,\partial_lu]\), \(j_{v,l}=\det[v,\partial_lv]\). These are the two independent physical currents in the overlapping pocket. An exact identity is
\[
 \int_P (|\nabla p_A|^2-k^2p_A^2)
 =\int_P\sum_l(u^TA\partial_lv)^2-\det(A)\int_P j_u\cdot j_v.
\]
The same formula holds replacing \(u^TA\partial_l v\) by \((\partial_lu)^TAv\). To prove it, test the Helmholtz equation componentwise for \(u\) against \((Av)p_A\), which has zero trace. For a fixed direction write \(b=u^TA\partial_lv\), \(a=(\partial_lu)^TAv\), \(c=(\partial_lu)^TA\partial_lv\). Subtract the tested identity from the product gradient square; the remaining terms are \(b^2+ab-p_A c\), and the two-by-two determinant gives \(p_A c-ab=\det(A)j_{u,l}j_{v,l}\). Testing the equation for \(v\) instead proves the second version.

In particular use both matrices of one orthogonal real pair with determinant \(+1\) (identity and quarter turn), or multiply both by a reflection for determinant \(-1\). Their two pointwise product squares sum to \(|U_1|^2|U_2|^2\), and the derivative squares sum to \(|U_1|^2|\nabla U_2|^2\). Testing the first Dirichlet eigenvalue with each and choosing the sign accordingly gives
\[
 (\lambda_1(P)-k^2)\int_P |U_1|^2|U_2|^2 +2\Big|\int_P j_u\cdot j_v\Big|
 \le \int_P |U_1|^2|\nabla U_2|^2 =\int_P |U_2|^2|\nabla U_1|^2.
\]
Polarization of the full identity supplies all sixteen Ritz matrix entries using one scalar integrated current correlation and the ordinary measured-field integrals. These identities allow either sign of current correlation.

**What worked.** The determinant isolates all the current correlation of a general linear combination, and the sign can be tested in both directions. The two physical continuations on the pocket, or their bounds, still enter the test.

## Experiment 4. A nonphysical separated countermodel

In a free annulus between a positive zero of \(J_m(kr)\) and a different positive zero of \(Y_m(kr)\), use \(U_1=J_m(kr)e^{im\theta}\), \(U_2=Y_m(kr)e^{im\theta}\), \(m\ge1\). Their respective walls have zero trace, their two-dimensional real phase spaces have zero intersection by radial independence, but \(v=(Y_m/J_m)u\) on any smaller patch free of a Bessel zero of the denominator. Their real products span exactly three dimensions. This local model is annulular, and its two fields have different continuations to infinity with no prescribed plane incident on either. It explains why a local generic algebraic count or the pocket boundary zero conditions alone cannot supply the physical fourth mode.
