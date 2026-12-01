# A nested one-plane collision in a fixed positive scalar acoustic medium

Fix \(k>0\), \(d\in S^2\), and any integer \(N\ge2\). There are two concentric sound-soft balls \(K\Subset D\) and a **single fixed real isotropic acoustic medium** in which both balls have exactly the same nonzero complex far field for the incident plane \(e^{ikd\cdot x}\). The equation in that medium is

\[
 -\nabla\cdot(a(x)\nabla U)=k^2 m(x)U .
\]

Both coefficients are positive, bounded above and bounded away from zero. They are smooth up to each side of the outer spherical interface and equal one outside \(D\). The Dirichlet shell between the two walls has finite multiplicity at least \(N\) at \(k^2\). Both phases of the actual physical field occur in that eigenspace. The medium and both solid shapes stay fixed during the comparison. Its coefficients are selected for the prescribed \(k,d\) and then held fixed when taking resolvents at other parameters.

In particular locality, strict positivity of negative-energy Green functions, domain ordering for all those resolvents, a finite returning eigenspace and unitary reciprocal scattering coexist with an exact one-plane collision. The original free homogeneous problem requires \(a=m=1\) in the entire shell. The example identifies where that hypothesis enters a proposed ordering argument. The last section gives a complementary rank-two construction preserving the ordinary Laplacian in a free collar inside the outer wall. [Earlier relaxed form-domain completion](../../Schiffer_Ansh/scratchpad/buried-soft-dtn-completion.md) · [Earlier frequency-slope example](../../Schiffer_Ansh/scratchpad/buried-energy-and-angular-delay.md)

## 1. The actual outer conormal supplies two angular modes

Take \(D=B_b(0)\) with \(z=kb\) small and write \(t=d\cdot\omega\). Let \(q(t)\) be the outward radial derivative of the ordinary physical exterior Dirichlet total at \(b\omega\). Then

\[
 bq(t)=e^{-iz}+3izt+O_{C^1[-1,1]}(z^2).
\]

Indeed the coefficient of \(P_l(t)\) in \(bq\) is \(-(2l+1)i^{l+1}/[z h_l^{(1)}(z)]\) by the spherical Wronskian. The explicit orders zero and one give the displayed terms. The remaining coefficients are bounded by \((2l+1)z^l/(2l-1)!!\), using the positive polynomial for the squared spherical Hankel modulus and its highest inverse power. The derivatives of \(P_l\) on this interval have supremum at most \(l^2\) by Markov's polynomial inequality. Thus \(Q(t)=\Re q(t)>0\), and \(p(t)=\Im q(t)/Q(t)\) satisfies \(p'(t)=3z+O(z^2)>0\) on the closed interval. The angular functions are analytic by the same series. [Spherical Hankel formulas](https://dlmf.nist.gov/10.49) · [Spherical Wronskians](https://dlmf.nist.gov/10.50)

Define

\[
 \lambda=\frac{2[p'(1)+p'(-1)]}{p(1)-p(-1)},\qquad
 c=p(1)-2p'(1)/\lambda,\qquad T(t)=p(t)-c .
\]

There is a positive smooth density \(h(t)\) on the whole sphere for which the weighted angular Laplacian \(L_h=-h^{-1}\operatorname{div}_S(h\nabla_S)\) has \(L_h1=0\) and \(L_hT=\lambda T\). Integrate

\[
 (\log h)'=\frac{-\lambda T-[(1-t^2)T']'}{(1-t^2)T'} .
\]

Both endpoint singularities are removable. The definition of \(c,\lambda\) gives \(\lambda T(1)=2T'(1)\) and \(\lambda T(-1)=-2T'(-1)\), and \(T'>0\). The resulting positive function of \(t\) is smooth at both spherical poles. The constant mode and \(T\) now represent the exact complex boundary profile through \(q=Q[1+i(c+T)]\).

## 2. Put the chosen angular modes at one shell eigenvalue

Choose any inner radius \(0<b_0<b\), set \(K=\overline B_{b_0}(0)\), and use \(s=\log(r/b_0)\) in the interval \(0<s<L=\log(b/b_0)\). Choose \(N\) distinct eigenvalues \(\lambda_j\) of \(L_h\), including \(0,\lambda\), with real eigenfunctions \(Y_j\) including \(1,T\). A smooth real potential \(V(s)\) can be chosen so that the ordinary one-dimensional Dirichlet operator

\[
 -\partial_s^2+V(s),\qquad 0<s<L ,
\]

has every \(-\lambda_j\) as an eigenvalue. Here are details permitting arbitrary finite \(N\) in a fixed interval. Pick disjoint interior intervals \(I_j\) sufficiently short that the isolated Dirichlet ground level can be shifted to \(-\lambda_j\) while its second level stays above 1. Take a smooth nonnegative barrier function vanishing exactly on the union of the closed intervals, and smooth cutoffs equal to one on their respective closed intervals and zero on all the other ones. Add \(M\) times the barrier and independent adjustable constants times those cutoffs. At \(M=\infty\) the finite-energy space is the direct sum of \(H^1_0(I_j)\). Center the adjustable constants at \(-\lambda_j-\pi^2/|I_j|^2\). In a small closed parameter cube the isolated ground levels stay separated and each varies by its own parameter displacement.

The lowest \(N\) levels at finite \(M\) converge uniformly on this cube to the ordered ground levels. Monotone form comparison gives the upper bounds. For the lower limit, compactness on the whole interval and the barrier penalty put the limiting orthonormal trial states in the direct sum. Min–max gives the opposite bound. Parameter perturbations are bounded multiplication operators with a common Lipschitz bound, giving uniformity by compactness of the cube. On opposite faces the corresponding level residual therefore has strict opposite signs for large finite \(M\). The multidimensional intermediate value theorem, equivalently degree of the identity under a small uniform perturbation, gives a simultaneous zero. This constructs \(V\).

Let \(R_j\) denote the associated radial eigenfunctions, scaled so \(R_j'(L)=1\), which is possible by ordinary differential equation uniqueness. The functions \(R_jY_j\) vanish on both ends and lie in the nullspace of \(-\partial_s^2+L_h+V\). In particular a complex solution \(v\) has outer derivative \(1+i(c+T)\), by taking

\[
 v=(1+ic)R_{0}+iR_{\lambda}T ,
\]

where the radial subscripts identify the angular eigenvalues. Its two real phases are independent.

For just the two required modes there is an elementary choice with no wells to tune. Take \(L=\pi\sqrt{3/\lambda}\), \(b_0=b e^{-L}\) and \(V=-4\pi^2/L^2\). Then \(R_0=(L/2\pi)\sin(2\pi s/L)\) and \(R_{\lambda}=-(L/\pi)\sin(\pi s/L)\) have exactly the required radial equations and outer derivatives.

## 3. Positive isotropic coefficients and the exact physical match

Set \(A(t)=b^2 Q(t)/h(t)>0\) and \(\rho(s,t)=e^{M_0(s-L)}A(t)\). Choose \(M_0\) so large that

\[
 M_0^2-(L_hA)/A-V(s)>0
\]

throughout the closed cylinder. For the isotropic physical coefficients take

\[
 a(r,t)=\frac{h(t)\rho^2}{r},\qquad
 m(r,t)=\frac{h(t)\rho^2}{k^2r^3}
          [M_0^2-(L_hA)/A-V(s)] .
\]

Indeed the change to the logarithmic radius sends the Euclidean energy with coefficient \(h/r\) to \(\int h(|v_s|^2+|\nabla_Sv|^2)\,ds\,d\omega\). Writing \(u=v/\rho\) and expanding the divergence gives exactly the equation with \(a,m\) displayed above. This maps every selected null mode to a \(k^2\) shell Dirichlet eigenfunction. The shell is bounded and the coefficients are uniformly positive, so its eigenspaces are finite-dimensional. Its actual multiplicity is at least \(N\).

At \(r=b\) the shell solution vanishes and its outward radial conormal equals

\[
 a\,\partial_r u = b^{-2}h(t)\rho(L,t)v_s(L,t)
   = Q(t)[1+i(c+T(t))]=q(t).
\]

Glue this solution to the genuine outer ball total in the free exterior, with \(a=m=1\) there. Both the trace and flux now agree on the interface; at \(r=b_0\) the inner Dirichlet condition holds. The glued field has the original plane for its incident part and is therefore the physical total for \(K\). For uniqueness, the imaginary Green identity and Rellich's lemma kill any outgoing homogeneous solution outside \(D\). Zero Cauchy data on the outer shell wall propagate into the shell. One can also multiply by \(\rho\), expand in the eigenbasis of \(L_h\) and apply the ordinary radial Cauchy equation to each coefficient. The common exterior far field is the nonzero one of the ordinary soft ball. All coefficients are fixed, real and positive, so scattering conserves flux and has the usual reciprocal symmetry. If desired, both shell coefficients can be multiplied by the same positive constant, with inverse rescaling of the shell solution, to place both coefficients above one or both below one there.

For every \(\tau>0\) the zero-extended resolvents at \(-\tau^2\) in the common weighted space \(L^2(m\,dx)\) obey \(0\preceq R_D\preceq R_K\). This follows by restricting the positive form \(\int a|\nabla u|^2+\tau^2 m|u|^2\) to functions vanishing on \(D\). The Green kernels satisfy the stricter pointwise inequality \(0<G_D(x,y)<G_K(x,y)\) at distinct points of the common exterior. The \(K\)-kernel is positive by the maximum principle; its trace on \(\partial D\) is positive. The kernel difference on the exterior of \(D\) has that positive boundary value, zero forcing and decay, so the strong maximum principle gives strict positivity. The comparison uses only the same fixed medium for the two obstacles. A coefficient jump across \(\partial D\) is permitted in this example.

## 4. A positive rank-two perturbation supported strictly inside the outer wall

There is a second way to separate the ordering argument from the free obstacle problem. It uses a nonlocal potential, preserves the Euclidean principal part and leaves a genuinely free collar on **both** sides of the outer wall. Work again in three dimensions, and now take concentric \(K=\overline B_a\), \(D=\overline B_b\) with \(b\) large. The ordinary free shell \(C=B_b\setminus\overline B_a\) itself can already have arbitrarily large multiplicity at \(k^2\). Indeed fix any angular degree \(l\) and choose \(b\) to be any sufficiently distant radial zero of the real free spherical solution vanishing at \(a\). These zeros tend to infinity by the fixed-order spherical Bessel asymptotics. Degree \(l\) contributes \(2l+1\) independent shell modes.

Write \(L=-\Delta-k^2\). The physical outer ball's two real quadratures extend as free fields across \(\partial D\) into a collar, by the convergent spherical expansion. Extend them smoothly to real functions \(u_1,u_2\) on \(E_K\), equal to those quadratures throughout the exterior and the collar and zero near \(K\). Their restrictions to \(C\) lie in \(H^1_0(C)\). Set \(f_j=-Lu_j\), smooth and compactly supported in \(C\). The matrix

\[
 G_{ij}=\langle u_i,f_j\rangle=-\int_C(\nabla u_i\cdot\nabla u_j-k^2 u_i u_j)
\]

is real symmetric. By making \(b\) sufficiently large, two disjoint compactly supported smooth functions in \(C\), away from both walls, have strictly negative shifted Dirichlet energy. Add a large multiple of one such function to each respective \(u_j\) and recompute \(f_j\). The leading quadratic term makes \(G\) positive definite. Define on \(L^2(E_K)\)

\[
 Pu=\sum_{i,j=1}^2 f_i(G^{-1})_{ij}\langle f_j,u\rangle .
\]

Use the complex Hilbert inner product linear in its second entry. This bounded real symmetric positive operator has rank two, a smooth compactly supported integral kernel in \(C\times C\), and \(Pu_i=f_i\). Hence \(u_1+iu_2\) solves \((-\Delta+P-k^2)u=0\) outside \(K\), vanishes on \(K\) and has exactly the soft \(D\) column for the original plane.

To verify outgoing uniqueness at this \(k\), the free exterior \(K\) resolvent applied to \(f_1,f_2\) has linearly independent far fields. Otherwise some \(w=c_1u_1+c_2u_2\), with complex constants not both zero, would admit the correction \(R_K^+(c_1f_1+c_2f_2)\) with zero far field. Adding it to \(w\) extends the same combination of outer quadratures as a free solution all the way to the soft wall of \(K\), since the correction vanishes outside \(D\) by Rellich. At every sufficiently high degree the radial equation precludes a nonzero solution vanishing at both \(a,b\): its angular potential \(l(l+1)/r^2\) already exceeds \(k^2\) throughout \(C\). Thus the same linear combination of the real and imaginary parts of every sufficiently high outer conormal coefficient must vanish. Their phases modulo \(\pi\) approach the real axis at even degrees and the imaginary axis at odd degrees, by the explicit conormal coefficient above and \(j_l(kb)/y_l(kb)\to0\). Their magnitudes are nonzero. Dividing by the magnitudes and using the two subsequences forces \(c_1=c_2=0\). For the perturbed homogeneous outgoing equation the reality of \(\langle u,Pu\rangle\) first gives zero far field. The radiated field of its source \(-Pu\) can vanish only if \(Pu=0\) by this independence, and free exterior uniqueness then gives \(u=0\). This also shows sharpness of rank two among real finite-rank perturbations with interior support realizing these same outer quadratures: any rank-one realization would have proportional real- and imaginary-part sources, leaving a nonzero combination freely extendible to \(K\), which the same parity argument precludes. [Large-order Bessel behavior](https://dlmf.nist.gov/10.19)

For every \(\tau>0\), the three zero-extended resolvents satisfy

\[
 R_D(-\tau^2)\preceq R_{K,P}(-\tau^2)\preceq R_K(-\tau^2).
\]

The right inequality uses \(P\ge0\). The left one follows by restricting the middle form to functions zero on \(D\), which kills \(P\) identically. Thus a compactly supported positive perturbation, real and independent of the spectral parameter, returns the entire physical column exactly while retaining the two-sided resolvent order. In this version the term missing from the original free equation is the rank-two operator in the core. The scalar-medium example above additionally has locality, a maximum principle and strictly ordered Green kernels.
