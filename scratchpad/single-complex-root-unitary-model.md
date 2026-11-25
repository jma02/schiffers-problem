# A single real root on the whole complex incidence quadric

At a real collision, lossless scattering conjugates the incident atom to an opposite atom **plus a smooth angular density**. Can reciprocity, analytic continuation to complex directions, or the growth bound at complex infinity split off the opposite atom? The following operator construction tests this step. It imposes the entire angular exponential-type upper bounds, unitarity, a monotone unitary path and an isolated simple frequency crossing simultaneously. It supplies no obstacle pair.

Normalize surface measure on \(S^{n-1}\) to mass one, \(n\ge2\). Write \(H=L^2(S^{n-1})\), \(e=1\), and \(Jf(\omega)=\overline{f(-\omega)}\). In incoming angular coordinates \(S=1+K\) is reciprocal if \(JSJ=S^*\), equivalently \(K(\omega,d)=K(-d,-\omega)\). An overall nonzero factor in the far-field convention plays no role. Fix a real unit direction \(d\) and \(0<\alpha<\pi/8\). There are two such operators \(S_1,S_2\) with the following properties.

* They are unitary. Their smooth parts have infinite rank and are injective on \(H\). Their kernels extend holomorphically to \(Q\times Q\), \(Q=\{z\cdot z=1\}\), with a bound \(C\exp(C(|w|+|z|))\).
* At \(d\) their common column after subtracting the identity is nonzero. The full relative column has precisely one zero on **all of \(Q\)**, at \(d\), and its complex angular derivative there is injective.
* The kernel of \(S_2-S_1\) on angular distributions has complex dimension exactly two. It contains \(\delta_d\). The second vector has an atom at \(-d\) with a nonzero smooth correction.
* A reciprocal lossless path between the endpoints has strictly positive \(-iS(t)^*S'(t)\) on every nonzero distribution, in the sense of its smooth kernel form. Reversing the path gives the opposite sign. There is also a frequency adjustment for which the derivative of the relative column at the zero is outside the closed span in \(C(S^{n-1})\) of the fixed-frequency columns and all their incidence derivatives.

## Polynomial channels

Let \(\mathcal P\) consist of the sphere restrictions of ordinary complex polynomials. These polynomials are dense in \(C^\infty(S^{n-1})\) in its Fréchet topology by convergence of the spherical harmonic expansion of smooth data. Orthogonality of distributions to test functions uses the complex conjugate of the test. Set \(a=e^{i\alpha}-1\) and

\[
 u=\delta_d+a e,\qquad v=Ju=\delta_{-d}+\bar a e,\qquad
 \mathcal V=\{p\in\mathcal P:\langle u,p\rangle=\langle v,p\rangle=0\}.
\]

The two linear constraints are independent by density and the distinct atoms. Any distribution killing \(\mathcal V\) equals \(c u+c'v\): this holds first on polynomials by the two linear constraints, then on smooth functions by density. In particular \(\mathcal V\) is dense in \(H\), since an \(L^2\) function has no atoms. It is invariant under \(J\). Choose a \(J\)-real orthonormal polynomial basis \(f_j\) spanning it algebraically, by orthonormalizing successive finite-degree subspaces in their fixed real forms.

For a sufficiently small sequence \(\lambda_j>0\) let \(A=\sum_j\lambda_j P_{f_j}\), where \(P_f\) is the orthogonal projection onto a unit \(f\). We can arrange that \(A\) and \(E(t)-1\), where \(E(t)=\exp(itA)\), have the stated joint angular exponential-type bound, locally uniformly for bounded \(t\). Choose a polynomial representative of degree \(m_j\) and coefficient sum \(C_j\) for \(f_j\), and take

\[
      0<\lambda_j\le 2^{-j-4}\big/[(1+C_j)^2(m_j!)^2].
\]

Indeed the two continued factors in its projection kernel are \(f_j(w)\overline{f_j(\bar z)}\). For \(X=1+|w|,\ Y=1+|z|\), each weighted term is bounded by \(2^{-j-4}(XY)^{m_j}/(m_j!)^2\le 2^{-j-4}e^{X+Y}\). The same bound up to a constant holds for \(e^{it\lambda_j}-1\). Normal convergence on \(Q\times Q\) gives smooth kernels on the real sphere. All \(\lambda_j\) are positive and below \(2\pi\), so \(E(1)-1\) is injective on \(H\). On distributions its kernel, as well as the nullspace of the positive form of \(A\), is exactly \(\operatorname{span}(u,v)\). The form is \(\sum_j\lambda_j|\langle g,f_j\rangle|^2\), justified for distributions by normal convergence with derivatives.

We use a second reciprocal unitary \(L\) with \(Le=e^{i\alpha}e\) and
\[
 L\delta_{\pm d}=\delta_{\pm d}+a e,\qquad
 L^*\delta_{\pm d}=\delta_{\pm d}+\bar a e .
\]
To define it on \(e^\perp\), use the \(J\)-real orthonormalized polynomials of zero mean vanishing at both \(d,-d\). These span a dense subspace of \(e^\perp\): their distributional annihilator is spanned by \(e,\delta_d,\delta_{-d}\) by the preceding argument. Give their normalized basis vectors phases \(e^{i\epsilon_j}\) with \(0<\epsilon_j<\pi/8\), decreasing sufficiently fast by the same coefficient estimate. Then \(L-1,L^*-1\) have the required smoothing and angular continuation. All displayed distribution formulas follow by evaluation of this spectral expansion.

## Which complex columns can coincide

Set \(S_1=L^2\), \(S_2=L E(1)L\). Both are exactly unitary. Each factor has \(JTJ=T^*\), so their respective palindromic products satisfy reciprocity. Composition preserves the angular growth estimate by integrating intermediate coordinates on the real unit sphere. No \(L^2\) channel is fixed by \(S_1\). If \(S_2 f=f\), then \(E(1)Lf=L^{-2}Lf\). For \(f\ne0\) the imaginary parts of the inner products with \(Lf\) have opposite strict signs, since the spectral phases of \(E(1)\) and of \(L^2\) are strictly between zero and \(\pi\). Thus \(S_2-1\) is injective on \(H\) as well.

On distributions,
\[
 \ker(S_2-S_1)=L^*\operatorname{span}(u,v)
   =\operatorname{span}\{\delta_d,\ \delta_{-d}+(e^{-2i\alpha}-1)e\}.
\]
The two outgoing columns at \(d\) after subtracting the identity coincide with \((e^{2i\alpha}-1)e\).

For a nonreal \(z\), complex point evaluation is defined on polynomial tests by \(\langle\delta_z,p\rangle=\overline{p(\bar z)}\). The expression \(L\delta_z=\delta_z+g_z\) has a smooth remainder, given by the continued kernel of \(L-1\). If the column \((S_2-S_1)(\cdot,z)\) vanished, testing its normally convergent channel expansion against the independent output vectors \(Lf_j\) would give \(\langle L\delta_z,f_j\rangle=0\) for all \(j\). Thus \(\delta_z+g_z\) agrees on all polynomial tests with a combination of \(u,v\), by the algebraic codimension of \(\mathcal V\). This would make complex evaluation a distribution on the real sphere. Write \(z=b+ic\), where \(b\cdot c=0\), \(|b|^2=1+|c|^2>1\). On \(p_m(x)=(x\cdot b/|b|)^m\), evaluation has modulus \(|b|^m\); every fixed derivative seminorm of \(p_m\) on the real unit sphere is bounded polynomially in \(m\). This contradiction excludes every nonreal root, including arbitrarily large complex directions. The two-dimensional kernel already excludes every other real root. A complex incidence derivative in a nonzero tangent direction at \(d\) has a nonzero first derivative of the atom there, which cannot lie in the indicated space of order-zero measures. Thus the zero is reduced. This also follows by testing the angular derivative against polynomial germs and using the same algebraic annihilator.

## Positive motion and frequency variation

Let \(P\) project onto the span of \(1\) and \(p(\omega)=d\cdot\omega\), a \(J\)-invariant two-dimensional subspace. The projection \(P\) is injective on \(\operatorname{span}(u,v)\). Indeed a combination \(x u+y v\) tests to \(x-y\) against \(p\) and to \(xe^{i\alpha}+ye^{-i\alpha}\) against \(1\), whose simultaneous vanishing forces zero. Put

\[
 R_t=e^{2\pi i tP},\qquad S(t)=L R_t E(t)R_t L,\qquad 0\le t\le1 .
\]

Here \(R_0=R_1=1\). The positive generator of a product is the sum of its factors' positive generators conjugated by the subsequent unitary factors. For \(V(t)=R_t E(t)R_t\), two of these summands test as \(2\pi\|Pg\|^2\) and \(\langle A R_tg,R_tg\rangle\); the third summand is nonnegative. These formulas extend to distributions because the differentiated kernels are smooth. Vanishing would give \(Pg=0\), then \(R_tg=g\), then \(g\in\operatorname{span}(u,v)\) and \(g=0\). Multiplication by the two fixed \(L\)'s preserves strict positivity. Thus even a strict sign along the path permits the endpoint root.

At a frequency \(k_0\) identify the constructed endpoints with \(S_1,S_2\). For a frequency variable set \(H_\sigma=\exp(i\sigma P_e/2)\), \(\sigma=k-k_0\), hold \(S_1\) fixed and replace \(S_2\) by \(H_\sigma S_2 H_\sigma\). These remain reciprocal unitaries for real \(k\). The continuous output functional \(y\mapsto\langle y,S_1\delta_d\rangle\) kills the range of \(S_2-S_1\) on real smooth inputs because \((S_2-S_1)^*S_1\delta_d=0\). By its analytic kernel it also kills every fixed-frequency real or complex column and every incidence derivative. On the frequency derivative at \(d\) its value is

\[
        \tfrac i2\big(\|P_eS_1\delta_d\|^2+
                                \|P_e\delta_d\|^2\big)=i.
\]

The second term uses \(S_2\delta_d=S_1\delta_d\) and unitarity. Pairings against the Dirac part are well defined because the differentiated column is smooth. Thus the frequency derivative has positive distance from the closure of the fixed-frequency correction space in the uniform output norm.

The earlier [angular-slope model, §6](../Schiffer_Ansh/scratchpad/soft-angular-slopes-reciprocity.md) has two opposite real roots and a finite-rank relative kernel. The present model attains the one-root case allowed by the [complex collision count](complex-incidence-collision-ideal.md). The construction uses analytic upper bounds at complex infinity. Directional lower asymptotics imposed by a specific obstacle, local boundary conditions and the exterior continuation of the shell modes would be additional physical information.

## Taking one endpoint to be an actual Dirichlet ball

In three dimensions choose a sphere of dimensionless radius \(0<s=kR<1/8\). Its scattering operator \(S_B\), in the same free-identity channels, has in spherical degree \(j\) the eigenvalue \(-\overline{h_j^{(1)}(s)}/h_j^{(1)}(s)\). Its phase \(\phi_j(s)\), continued from zero, has derivative \(-2/(s^2|h_j^{(1)}(s)|^2)\) by the Bessel Wronskian. Nicholson's integral for \(J_\nu^2+Y_\nu^2\) increases with real \(\nu\ge1/2\), so \(s^2|h_j^{(1)}(s)|^2\ge s^2|h_0^{(1)}(s)|^2=1\). Hence \(-2s\le\phi_j(s)<0\) for all \(j\). [Ball phase calculation](../Schiffer_Ansh/scratchpad/nested-one-wave-finite-jet-and-phase.md) · [Nicholson's integral](https://dlmf.nist.gov/10.9.E30)

Set \(L=S_B^{1/2}\) with phase \(\phi_j/2\) in each spherical degree. It is a reciprocal unitary, preserves finite polynomial degree and differs from the identity by an analytic smoothing kernel. For example the fixed-argument large-order Bessel expansion in the ball formula gives \(|e^{i\phi_j/2}-1|\le C(C_s/j)^{2j}\) for \(j\ge1\). The degree-\(j\) projector has the zonal Legendre polynomial kernel of size at most \((2j+1)C^j[(1+|w|)(1+|z|)]^j\) on \(Q\times Q\), by the three-term recurrence. Summation gives the claimed joint exponential-type upper bound for \(L-1\). [Large-order asymptotics](https://dlmf.nist.gov/10.19)

Now take \(u=L\delta_d,\ v=Ju=L^*\delta_{-d}\) in the polynomial construction. They are still opposite atoms plus smooth densities, so the algebraic argument for \(\mathcal V\), the generalized nullspace of \(A\), and exclusion of all nonreal roots applies word for word. Use \(E(t)=\exp(-itA)\), with decreasing phases to match the ball. The fixed endpoint is \(S_1=S_B\), and

\[
 \ker(S_2-S_B)=\operatorname{span}\{\delta_d,\ S_B^*\delta_{-d}\}.
\]

The smooth part of the second vector is nonzero, since the ball's monopole phase is nontrivial. Thus again the sole complex root is the reduced \(d\), and its common column is now the exact ball column. Both smooth parts are injective in \(L^2\) by the same strict imaginary-part argument with the signs reversed. The path argument applies with \(R_t=\exp(-2\pi i tP)\). Indeed \(P\) onto \(1,d\cdot\omega\) separates \(u,v\): their two evaluation columns are \((l_0,l_1)\) and \((\bar l_0,-\bar l_1)\) for \(l_j=e^{i\phi_j/2}\), whose determinant is nonzero since \(\Re(l_0\bar l_1)>0\). Multiplicative normalization of the second test does not affect this rank.

The relative kernel can now even have **order zero** in the complex angular variables. Each continued term of \(S_2-S_B=L(E(1)-1)L\) uses \(Lf_j(w)\) and \(\overline{L^*f_j(\bar z)}\), both polynomial factors of degree at most \(m_j\). Include the three coefficient sums of \(f_j,Lf_j,L^*f_j\) in the bound \(C_j\) and also impose \(\lambda_j\le 2^{-j-4}(1+C_j)^{-2}e^{-m_j^2}\). With \(T=(1+|z|)(1+|w|)\), the relative kernel is bounded by \(C\exp[(\log T)^2/4]\), by maximizing \(-m^2+m\log T\) over \(m\ge0\). In particular wherever the ball amplitude along a complex ray grows faster than this bound, the relative perturbation is asymptotically negligible there. Only the first endpoint is a physical obstacle in this construction. An entire-kernel growth upper bound and one exact physical column alone do not implement the Dirichlet condition for the second endpoint.

## A bound supplied by the physical boundary condition

Let \(K\) be a fixed physical sound-soft obstacle. Denote by \(P_k(x,y)\) its outgoing exterior Dirichlet Poisson kernel, with the sign normalized so the solution for boundary data \(f\) takes the value \(\int_{\partial K}P_k(x,y)f(y)\,dS_y\). For \(x\in E_K\) put
\[
 M_K(x)=\int_{\partial K}|P_k(x,y)|\,dS_y .
\]
This is finite and continuous off the wall. Indeed the kernel is a conormal derivative in \(y\) of the outgoing Dirichlet Green function for a pole at \(x\). Individual boundary regularity and smooth parameter dependence give the assertion locally, and Green's representation gives the solution formula. Also \(M_K(x)=O(|x|^{-(n-1)/2})\) at infinity. For example the fixed invertible combined-field operator on continuous boundary data gives a density bounded in the same norm, and its outgoing layer kernels for far \(x\) have the indicated uniform bound. The supremum of the resulting output over continuous complex boundary data of modulus at most one is \(M_K(x)\), by the total variation formula. Consequently \(M_K\) is bounded uniformly on each region \(\mathrm{dist}(x,K)\ge\delta>0\).

Consider any admissible rival \(D\), unit \(e\), and supporting point \(x\in\partial D\) with \(e\cdot x=h_D(e)>h_K(e)\), where \(h\) is the support function. The point lies in the free exterior of \(K\), and its outward ray immediately enters the unbounded common exterior. If the full columns agree for incidence \(z=b-i\tau e\in Q\), \(\tau\ge0\), then \(U_K(x,z)=0\). Since the scattered field has Dirichlet data \(-e^{ikz\cdot y}\) on \(K\), this gives the estimate

\[
 e^{k\tau (h_D(e)-h_K(e))}
 \ \le\ \int_{\partial K}|P_k(x,y)|\,e^{-k\tau(h_K(e)-e\cdot y)}\,dS_y
 \ \le\ M_K(x). \tag{2}
\]

For \(\tau>0\) the last inequality is strict. The wall has an open patch with \(e\cdot y<h_K(e)\). The conormal of the Dirichlet Green function cannot vanish throughout this patch: zero Cauchy data would force its vanishing by continuation in the connected punctured physical exterior, contrary to its point-source singularity. At \(\tau=0\), (2) holds for *every* real incidence direction \(b\), irrespective of \(e\). Thus a single exposed support point with \(M_K(x)<1\) distinguishes the obstacles at every real incidence, including the one prescribed. Interchanging sides is allowed.

With a fixed clearance \(\bar K+\overline B_\delta\subset\bar D\), all support differences are at least \(\delta\). Set \(M_\delta=\sup_{\mathrm{dist}(x,K)\ge\delta} M_K(x)\). Then every nonreal complex collision for every such outer rival satisfies \(k\delta|\operatorname{Im}z|<\log M_\delta\); if \(M_\delta<1\) there is also no real collision. There is no assumed upper diameter, curvature bound or eigenvalue cutoff on the larger obstacle. More locally (2) applies only in directions with a positive support gap. Large complex exponential growth controls this geometric gap for nonreal incidence; at a single real root it supplies only the finite support-point norm test. The upper-growth countermodel does not provide the physical Dirichlet kernel appearing in (2).
