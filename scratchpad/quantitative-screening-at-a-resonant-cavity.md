# A finite wall test and a rate for shrinking openings in a nested pair

Fix a smooth bounded connected sound-soft outer body \(\bar D\) with connected exterior, a compact positive frequency band \(I\), and a bounded connected Lipschitz region \(H\subset D\). The two domains agree in a neighborhood of one nonempty smooth relatively open wall patch \(\Gamma\). There is no global symmetry condition. A proposed nested inner solid \(K\subset\bar D\) with connected exterior leaves the open shell \(W=D\setminus K\). In particular \(K\) can be strictly buried, with a thin fluid layer along the whole outside wall. We use the usual variational Dirichlet conditions and the zero-extended shell eigenfunction at a collision; smooth obstacles suffice.

Choose a fixed \(\Lambda_*>\max_{k\in I} k^2\) off the Dirichlet spectrum of \(H\). Let \(e_i\) be an orthonormal basis of the finitely many real Dirichlet modes through \(\Lambda_*\), with eigenvalues \(\lambda_i\). Suppose each extends to a Helmholtz solution \(E_i\) at its own frequency throughout real space. Balls, boxes and planar ellipses satisfy this at every cutoff. Write \(e_i^0\) for its **zero** extension and take all \(H^1\) inner products on a fixed ball containing \(\bar D\). Define
\[
 \mu=|W\setminus H|,\qquad
 \eta=\sqrt\mu+\max_i\operatorname{dist}_{H^1}
             (e_i^0,H^1_0(W)).
 \tag{1}
\]
The maximum is zero for an empty list. Each distance is the cost of imposing the inner Dirichlet condition on a known function, obtained by one orthogonal projection with energy \(\int(|\nabla u|^2+|u|^2)\). These distances allow perforations and arbitrary material positions in the model cavity.

There exist finitely many \(x_s\in\Gamma\), a common chart radius \(\rho>0\), and \(C,\eta_0>0\) depending only on \(D,H,I\) and the chosen patch, with the following property. If \(\eta<\eta_0\) and \(K,\bar D\) give the same far field for any one traveling wave at \(k\in I\), then for some reference eigenvalue \(\Lambda\) and some site \(s\),
\[
 |k^2-\Lambda|\le C\eta^2,\qquad
 \sup_{\substack{0\le f\in H^1_0(B_\rho(x_s)\setminus K)\\
                            \|f\|_{H^1}\le1}}\int_{\Gamma} f\,dS\le C\eta .
 \tag{2}
\]
In particular \(\min_s\operatorname{dist}(x_s,K)^n\le C\eta^2\) for sufficiently small \(\eta\). The supremum in (2) is a second static calculation: it is the dual norm of surface integration on the indicated Dirichlet space. Taking the absolute value of a real test preserves its energy and can only increase its integral. The Riesz representative is the solution for \(1-\Delta\) with the local surface measure as source. This is a pair test at the original frequency.

**Spectral estimate.** Set \(a(f,g)=\int\nabla f\cdot\nabla\bar g\). Approximate \(e_i^0\) by its \(H^1\)-orthogonal projection \(f_i\) to \(H^1_0(W)\). For any \(\psi\) in that space the entire extension identity gives
\[
 a(e_i^0,\psi)-\lambda_i(e_i^0,\psi)
   =-\int_{W\setminus H}(\nabla E_i\cdot\nabla\bar\psi-\lambda_i E_i\bar\psi).
\]
Smoothness on the fixed support bounds this by \(C\sqrt\mu\,\|\psi\|_{H^1}\). Thus each \(f_i\) has shifted form residual at most \(C\eta\) in the dual of \(H^1_0(W)\).

For small \(\eta\) each reference level near the band has a separated group of exactly its original multiplicity in the spectrum of \(W\), and there are no other levels on \(I^2=\{k^2:k\in I\}\). Here and below use fixed disjoint energy intervals around distinct levels, with endpoints away from the spectrum and the highest interval below \(\Lambda_*\). To verify this, take a sequence with \(\eta\to0\). Min–max on the projected trials gives \(\limsup\lambda_i(W)\le\lambda_i\) for all indices under consideration. For the reverse inequality use strong \(L^2\) compactness of zero-extended orthonormal eigenfunctions of bounded energy. Every weak limit is supported on \(\bar H\) because \(\mu\to0\); Lipschitz trace puts it in \(H^1_0(H)\). On any finite span lower semicontinuity of the energy gives the reverse min–max bound, including exclusion of an extra bounded index just beyond the cutoff. No full domain convergence is needed.

In one such group at \(\Lambda\), let \(P\) be its \(L^2(W)\) projection and \(Q=1-P\). Expansion in the \(W\) eigenbasis with energies \(\nu_j\) gives, for every \(f=\sum_{\lambda_i=\Lambda} b_i f_i\),
\[
  \sum_j\frac{|\nu_j-\Lambda|^2}{1+\nu_j}
             |(f,v_j)|^2\le C\eta^2 |b|^2,\qquad
  \|Qf\|_{H^1}\le C\eta |b| .
\]
The second estimate uses the fixed gap off the group. The \(Pf_i\) consequently give a basis of the group, close in \(H^1\) to the zero-extended reference basis. Every unit \(W\)-eigenfunction \(w\) there can be written \(Pf\) with uniformly bounded coefficients. Put \(e^0=\sum b_i e_i^0\); then \(\|w-e^0\|_{H^1}\le C\eta\). The shifted energy of \(f\) at \(\Lambda\) is \(O(\eta^2)\). Indeed write \(f=e^0+r\), \(\|r\|_{H^1}=O(\eta)\); its cross term equals an integral over \(W\setminus H\) as above, since \(r\) vanishes outside \(W\cup H\). Hence it is \(O(\sqrt\mu\,\eta)\). The shifted energy of \(Qf\) is also \(O(\eta^2)\), and \(Pf,Qf\) are form orthogonal. This proves the frequency estimate.

**The measured wave.** At a collision \(u=U_K|_W\) is a nonzero complex shell eigenfunction. Take \(t=1/\max(1,\|u\|_2)\). The spectral estimate gives an entire reference eigenfunction \(E=\sum b_i E_i\) with \(\|tu^0-e^0\|_{H^1}\le C\eta\), where \(e=E|_H\), and \(\max(t,\|e\|_{L^2(H)})\ge1/2\). On the complete patch the smooth conormal difference
\[
       J(x)=\partial_\nu E(x)-t\,\partial_\nu U_D(x;\sqrt\Lambda,d)
\]
cannot vanish identically on any open subpatch. The two Dirichlet values are zero. Equality of conormals would continue \(E=tU_D\) into the exterior. If \(t>0\), \(E-t e^{i\sqrt\Lambda d\cdot x}\) would be entire and outgoing, hence zero, contradicting the soft wall. If \(t=0\), both Cauchy data of a nonzero entire eigenfunction would vanish. On a compact subpatch with interior, compactness of the normalized coefficient sets, the direction sphere, and the finitely many groups therefore gives sites \(x_s\) at which \(\max_s |J(x_s)|\ge c>0\). After multiplying by a constant phase, \(\Re J\ge c/2\) on a fixed small chart about at least one of these sites.

The full normalized native field is \(tu^0+tU_D(k,d)^0\), where the second zero extension is into \(D\). On a chart test it against \(f\in H^1_0(B_\rho(x_s)\setminus K)\). Replacing \(tu^0\) by \(e^0\) costs at most \(C\eta\|f\|_{H^1}\). Replacing \(k\) by \(\sqrt\Lambda\) costs \(O(\eta^2)\|f\|_{H^1}\), since the fixed exterior scattering solution depends smoothly on positive frequency on the band. Integration by parts on the two sides of the common patch now gives \(|\int_\Gamma J\bar f|\le C\eta\|f\|_{H^1}\). The fixed-sign phase on that chart proves (2). In a free ball of radius \(r\le\rho\) about the site, a nonnegative smooth scaled bump has surface integral \(\gtrsim r^{n-1}\) and \(H^1\) norm \(\lesssim r^{n/2-1}\). This gives the distance estimate, truncating by \(\rho\) first.

For a ball of radius \(R\), a particularly simple bound uses only volume and an inner clearance. If \(B_{R-h}\subset W\), use the same modes rescaled to that ball and extended by zero. The \(H^1\) error is \(O(\sqrt h)\): the lost boundary layer has volume \(O(h)\) and the smooth modes change by \(O(h)\) on the retained core. Consequently every matching pair must satisfy
\[
  |k^2-\Lambda|+\min_s\operatorname{dist}(x_s,K)^n
        \le C\big(h+|W\setminus B_R|\big).
 \tag{3}
\]
The shell outside the large ball can be very long and highly nonuniform. For a fixed \(D\) sharing only a patch of that sphere, (3) applies directly to strictly buried rivals leaving a thin film along the rest of \(D\). If each of the finitely many sites has an opening of radius \(r\) and \(h+|W\setminus B_R|=o(r^n)\), every single wave separates the pair in the band even as the openings shrink to points.

**A moving opening.** On an analytic common wall patch there are also an integer \(m\ge0\) and \(C>0\) such that for any preassigned compact subpatch \(\Gamma_0\),
\[
       \sup_{x\in\Gamma_0}\operatorname{dist}(x,K)^{n+2m}\le C\eta^2 .
\]
The constants and \(m\) may depend on the subpatch. The \(J\)'s above are analytic in local tangential coordinates by analytic boundary regularity. At every point at least one tangential derivative is nonzero. Compactness of the normalized parameters and centers gives a uniform lower bound for the maximum of the jets through some finite order \(m\). In a free ball about any center take scaled smooth trace tests dual to the finitely many tangential monomials through order \(m\); they exist by inverting the positive weighted polynomial Gram matrix on a disk. Extend each with a fixed rescaled normal cutoff, absorbing the smooth surface Jacobian into its trace. Taylor expansion then gives a test with integral against \(J\) of magnitude at least \(c r^{n-1+m}\), since the coefficient it extracts is a nonzero derivative times its corresponding power of \(r\), and the uniform remainder is \(O(r^{n+m})\). Each test has norm at most \(C r^{n/2-1}\). The same flux bound proves the assertion. Thus even an opening at an unknown position is constrained. The exponent \(m\) and constants from compactness are existential. [Morrey and Nirenberg, analytic boundary regularity](https://doi.org/10.1002/cpa.3160100204) · [Qualitative screening and its limiting trace condition](an-exposed-limit-of-a-nested-discrepancy.md)
