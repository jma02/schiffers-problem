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

In a free annulus between a positive zero of \(J_m(kr)\) and a different positive zero of \(Y_m(kr)\), use \(U_1=J_m(kr)e^{im\theta}\), \(U_2=Y_m(kr)e^{im\theta}\), \(m\ge1\). Their respective walls have zero trace, their two-dimensional real phase spaces have zero intersection by radial independence, but \(v=(Y_m/J_m)u\) on any smaller patch free of a Bessel zero of the denominator. Their real products span exactly three dimensions. This local model is annular, and its two fields have different continuations to infinity with no prescribed plane incident on either. It explains why a local generic algebraic count or the pocket boundary zero conditions alone cannot supply the physical fourth mode.

## Experiment 5. Equal local modulus fixes the complex field up to two constants of phase

Let \(A=\rho e^{i\alpha}, B=\rho e^{i\beta}\) be two complex solutions of the same positive-frequency Helmholtz equation on a patch where the common modulus is positive. Set \(p=(\alpha+\beta)/2\), \(q=(\alpha-\beta)/2\). The real part of each equation gives \(|\nabla\alpha|^2=|\nabla\beta|^2\), so \(\nabla p\perp\nabla q\). The imaginary parts give \(\operatorname{div}(\rho^2\nabla p)=\operatorname{div}(\rho^2\nabla q)=0\). If either phase is constant here in the sense that \(p\) or \(q\) is constant, \(B\) is a constant unit complex multiple of \(\bar A\) or \(A\), respectively. Otherwise take a smaller patch where both gradients are nonzero. Defining \(\nabla\psi=\rho^2J\nabla p\) gives \(q=H(\psi)\). The third equation of Experiment 1 with \(q\) in place of \(h\) again yields \(\rho=R(p)S(\psi)\) and conformal coordinates \(t=\int R^2dp, s=\int S^{-2}d\psi\). Now
\[
    A=X(t)Y(s),\qquad B=X(t)\overline{Y(s)},\qquad
    X=R e^{ip},\quad Y=S e^{iH(\psi)}.
\]
Subtracting the separated equations \(X''/X+Y''/Y=X''/X+\overline{Y''/Y}=-k^2|Z'|^2\) shows that both second derivative ratios are real. The metric is additive in \(t,s\), the same planar web classification applies, and *all four real quadratures* of \(A,B\) satisfy one common real eigenvalue equation for the global separation operator. If these four functions span a space containing the two phases of a physical one-plane total, Experiment 1 excludes this alternative. In particular any Helmholtz solution with the same local modulus as that physical total is a constant unit multiple of it or its conjugate on the connected patch. Constant real invertible changes of either phase basis are allowed before comparing moduli. If two actual fields with the same prescribed traveling incidence have matching modulus on an open part of the unbounded joint exterior, continuation and the two distinct incident directions at infinity leave only equality of the fields there.

**What worked.** Comparing both Helmholtz equations converts a modulus identity to orthogonality of the sum and difference of the phases. Equal amplitude for arbitrary separated free fields need not select one conjugation or phase rotation; the physical scattering condition rules out that possibility here.

## Experiment 6. All ten homogeneous quadratic monomials are independent in a full mismatch

Let \(E\) be a real space of dimension \(r\le4\) of local same-frequency planar Helmholtz solutions containing the two real phases of a physical one-wave scattering field. For every basis of \(E\), all \(r(r+1)/2\) pairwise products, including squares and counting unordered pairs, are independent. Diagonalize a putative nonzero quadratic relation over the reals. A semidefinite relation makes a nonzero coordinate vanish identically. If its nonzero signature is \((1,m)\) or \((m,1)\), write \(f_0^2=\sum_{j=1}^m f_j^2\). On a patch with \(f_0\ne0\), every ratio \(h_j=f_j/f_0\) satisfies \(\operatorname{div}(f_0^2\nabla h_j)=0\). Applying the same divergence operator to \(\sum h_j^2=1\) gives \(2f_0^2\sum|\nabla h_j|^2=0\), contrary to independence of the chosen coordinates.

The remaining possible signature is \((2,2)\), with \(r=4\) and no nullspace. Its four independent coordinates give complex pairs \(A,B\) with \(|A|=|B|\). They cannot differ by a constant phase or conjugation since those alternatives give real span at most two. Experiment 5 therefore puts all four in a single separable eigenspace, excluded because their span contains the physical field. This proves injectivity of multiplication on \(\mathrm{Sym}^2(E)\).

In fact one nonzero real phase of a physical field suffices as the hypothesis. If the real global operator \(L-\lambda\) annihilates \(\Re(cU)\) on a patch, the same holds throughout its exterior. On a generic ray, \((L-\lambda)e^{ikd\cdot x}\) is a polynomial times that plane, while \((L-\lambda)w=O(r^{-1/2})\). Along rays with \(d\cdot\omega\ne0\), no nonzero complex polynomial times the traveling exponential can have real part decaying to zero. Hence the incident polynomial vanishes on every such ray and identically. The remaining radiating Helmholtz solution \((L-\lambda)w\) has zero real phase projection everywhere. Its outgoing flux must vanish (a field of fixed real phase has zero imaginary flux), so it vanishes by Rellich. This recovers the forbidden full eigenrelation. Alternatively, in the \((2,2)\) case after using both local equations the separation eigenvalue is already real, and the elementary web-by-web incidence tests suffice.

For the pocket take \(E=\operatorname{span}\{u_1,u_2,v_1,v_2\}\), whose dimension is \(4-t(P)\). Thus the span of *all* pairwise quadratic products has dimension ten, six, or three as \(t(P)=0,1,2\). Every quadratic relation amongst the original four phases follows from their real linear dependencies. Only the four mixed products necessarily satisfy the zero Dirichlet condition everywhere on the pocket. Additional pure products cannot automatically be used in its Dirichlet Ritz space.

**What worked.** The positive sphere identity disposes of all ranks below four, while the only remaining split signature reduces to the measured-wave separation obstruction. A quadratic test using the pointwise phase vector can certify a common real quadrature without identifying the proportional phases in advance. No conclusion here excludes a pocket whose ten quadratic measurements are fully independent.

## Experiment 7. Higher product ranks and mode counts

Any three independent same-frequency real solutions \(f_0,f_1,f_2\) have projective ratios \(a=f_1/f_0, b=f_2/f_0\) whose differential has rank two on an open set. Otherwise on a small patch with \(\nabla a\ne0\) we would have \(b=H(a)\). Both ratios solve \(\operatorname{div}(f_0^2\nabla\cdot)=0\). Applying this equation to the composition gives \(H''=0\) on an interval, hence a linear relation among the original solutions by continuation. In particular \(a,b\) are algebraically independent.

When \(t(P)=1\), take a common phase \(f\) and the other phases \(g,h\) from the two sides. Every degree-\(m\) homogeneous monomial in \(f,g,h\) is independent by the ratio result. All except the two pure powers \(g^m,h^m\) vanish on the entire pocket boundary. Thus there are \(\binom{m+2}{2}-2\) independent zero-trace products for \(m\ge1\).

When \(t(P)=0\), choose any basis \(f_0,\dots,f_3\), form \(a,b\) as above and put \(c=f_3/f_0\). All homogeneous polynomial relations either vanish trivially or are multiples of a single homogeneous polynomial of degree \(d\ge3\). To check this using affine polynomials, dehomogenize by \(f_0\). Since \(a,b\) are algebraically independent, any relation makes \(c\) algebraic over \(\mathbb R(a,b)\). Its irreducible minimal polynomial over that field can be cleared of denominators and made primitive in \(\mathbb R[a,b][c]\). Polynomial division over the fraction field and Gauss's lemma show that this primitive polynomial divides all relations in \(\mathbb R[a,b,c]\). Conversely it vanishes on the patch and hence everywhere in the homogeneous sense. Homogenizing preserves divisibility: total degrees of a nonzero product add, and any extra powers of \(f_0\) needed for a specified degree merely multiply the homogenized relation. Its degree is at least three by Experiment 6. Therefore in degree \(m\) the dimension of the relation space is at most \(\binom m3\), with the binomial zero for \(m<3\).

Return to the chosen two native pairs. Of the \(\binom{m+3}{3}\) formal degree-\(m\) monomials, all except the \(2(m+1)\) pure one-side monomials contain at least one factor of each color, hence lie in \(H^1_0(P)\). Their realized dimension is at least
\[
    \binom{m+3}{3}-\binom m3-2(m+1)=(3m^2-m-2)/2,\qquad m\ge2.
\]
This gives four, eleven, and twenty-one independent Dirichlet probes at degrees two, three, and four. Taking the largest generalized Ritz eigenvalue on the realized polynomial space bounds the corresponding Dirichlet eigenvalue of \(P\) from above. As before, the maximum requires the actual two fields or separate bounds on their moments.

**What worked.** Scalar conductivity ratios control the projective dimension; the physical quadratic rigidity removes the lowest possible projective surface degree. Higher polynomial relations are not excluded by this count, and no ranks from different homogeneous degrees have been added together.
