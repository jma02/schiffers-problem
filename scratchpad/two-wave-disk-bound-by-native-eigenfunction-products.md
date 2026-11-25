# Two prescribed waves and the first order-three disk eigenvalue

Let \(m\ge2\) real incident plane waves at one wavenumber \(k>0\) have distinct unoriented axes in the plane. For \(m=2\), allow **any two distinct incident directions**, including opposites. Let \(D_1,D_2\) be distinct nonempty bounded sound-soft solids with \(C^2\) walls and connected exteriors. Suppose they have the same full complex far fields for these waves. In every nonempty connected discrepancy chamber \(C\) one has
\[
                  N_{\le}(C,k^2)\ \ge\ 3m+1.                         \tag{1}
\]
Here \(C\) is a connected component of \(E_i\setminus\overline G\), where \(E_i\) is the exterior of one obstacle and \(G\) the unbounded common exterior. At least one such chamber exists. No regularity or connectivity assumption is imposed on the complement of the chamber. The obstacles may have any number of components.

If both obstacles belong to the closed radius-\(R\) disk, any discrepancy misses an open ball of its owning obstacle in the open enclosure. Extension by zero of the chamber nonpositive subspace therefore projects injectively to the **strictly lower** disk eigenspace at \(k^2\). Indeed a nonzero vector in the projection kernel would be a disk eigenfunction vanishing on an open ball. Thus \(N_<(B_R,k^2)\ge3m+1\) is necessary. For two directions this gives uniqueness throughout
\[
                         kR\le j_{3,1}=6.3801618959\ldots.
\]
The first six disk modes comprise the radial ground state, the first angular dipole and quadrupole pairs and the second radial state. The following two modes are the first degree-three pair. Equality is included. The earlier two-wave criterion ended at the second radial zero \(j_{0,2}=5.520078\ldots\). The last section gives a data-dependent count for an arbitrary list with opposite pairs. [Earlier two-wave count](planar-prescribed-wave-index.md) · [Bessel zeros](https://dlmf.nist.gov/10.21)

## The products of the measured fields are independent

The shared wall argument applies to any linearly independent real subspace of native totals. A product relation on a chamber extends by analyticity to the owning exterior. At one fixed smooth Dirichlet wall point, conformal straightening and odd reflection give an echelon basis with distinct vanishing orders \(s_i\) and leading terms proportional to \(r^{s_i}\sin(s_i\theta)\). Among terms of a putative quadratic relation choose its lowest total order \(s_i+s_j\). At that fixed sum the differences \(|s_i-s_j|\) are distinct for distinct unordered pairs. The identity \(2\sin(s_i\theta)\sin(s_j\theta)=\cos((s_i-s_j)\theta)-\cos((s_i+s_j)\theta)\) forces their coefficients to vanish. This also applies on the interior side to entire real fields zero on a physical wall. The local result only requires one \(C^2\) physical wall arc. [Boundary expansion, including finite order and the echelon argument](planar-multiplicity-from-one-dirichlet-arc.md)

For the configurations in (1) there is also a direct far-field proof. For one obstacle put \(u_j=e^{ikd_j\cdot x}+w_j\), with physical outgoing \(w_j\). The \(2m\) real components of these totals have all their \(m(2m+1)\) unordered pair products linearly independent over the reals on every open exterior subset. A relation there would hold on the whole connected exterior by real analyticity. In fixed directions \(\omega\), at \(x=r\omega\) use
\[
 w_j(r\omega)=r^{-1/2}e^{ikr}A_j(\omega)+O(r^{-3/2}).
\]
Each \(A_j\) is real analytic in the receiving angle and nonzero as a function, since a single plane wave cannot vanish on the entire wall.

First suppose the incident axes are distinct. Write a real quadratic form on the real and imaginary parts of the \(u_j\) in the complex variables \(u_j,\bar u_j\). After replacing these by their incident plane waves the resulting spatial exponential polynomial tends to zero at real infinity. Averaging its squared modulus on a generic ray gives zero coefficients at every distinct spatial frequency. The sum of two planar unit vectors uniquely specifies their unordered pair whenever the sum is nonzero. In fact the two endpoints lie on the unit circle and on the line perpendicular to their sum through its midpoint. Thus all quadratic monomials of nonzero spatial frequency have zero coefficients. The only remaining potential identity has the form
\[
                \sum_j c_j |u_j|^2=0,\qquad \sum_j c_j=0,\quad c_j\in\mathbb R .
\]
Subtract the constant term, multiply by \(\sqrt r\), and expand on a ray. The leading term is twice the real part of \(\sum_j c_j A_j(\omega)e^{ikr(1-d_j\cdot\omega)}\). Away from finitely many \(\omega\), its frequencies are distinct and strictly positive. Its mean squared modulus forces \(c_jA_j(\omega)=0\) for each \(j\). Receiver analyticity and nonzero scattering give \(c_j=0\) for every \(j\).

For an opposite pair write \(u=u_d\), \(w=u_{-d}-\overline{u_d}\). This is an invertible real change of the four coordinates. A quadratic relation is the sum of a pure \(u\) form, \(\Re(\alpha uw+\beta\bar u w)\), and a pure \(w\) form. The first one vanishes identically by taking all incident phases along any ray with \(d\cdot\omega\ne0\) and using \(w=O(r^{-1/2})\). Write \(a=A_{-d}(\omega), b=A_d(\omega)\). Then \(\sqrt r\,w=a e^{ikr}-\bar b e^{-ikr}+O(r^{-1})\). Multiplying the remaining relation by \(\sqrt r\) and separating the two distinct positive frequencies \(k(1\pm d\cdot\omega)\) on generic rays gives
\[
                 \alpha a-\bar\beta b=0,\qquad
                 \beta a-\bar\alpha b=0 .
\]
The two columns are complex-linearly independent. A dependence would give a transparent incident superposition of the two opposite plane waves. If nonzero its real zero set is empty or is a union of parallel lines, incompatible with the Dirichlet wall. Consequently \(\alpha=\beta=0\). A nonzero real homogeneous quadratic in \((\Re w,\Im w)\) has real zero set contained in at most two lines. Analyticity on the connected exterior would force one real linear form \(\Re(cw)\), \(c\ne0\), to vanish identically. The outgoing and incoming leading coefficients would give \(ca-\bar c b=0\), again impossible. This completes the product independence proof, including the opposite pair.

## Smoothing a chamber while retaining a multiple eigenvalue

The following argument transfers a multiple eigenvalue of a rough Dirichlet domain to a smooth Schrödinger problem on one fixed disk. Let \(C\) be any bounded connected planar open set, and let \(\lambda\) be the eigenvalue of first index \(p\) and exact multiplicity \(h\). Assume the products \(v_i v_j,\ 1\le i\le j\le h\), of one real basis for the **entire** eigenspace are independent on \(C\). Then for \(p\ge3\),
\[
                              h\le 2p-3 .                            \tag{2}
\]
For the smooth domain used below, this is the theorem of Bérard and Helffer for the Dirichlet problem with any smooth real potential on a simply connected bounded planar domain. Its hypotheses concern the final disk and potential. [Bérard–Helffer, Theorem 5.1](https://arxiv.org/html/2202.06587v5#S5.Thmtheorem1)

To apply the smooth theorem at an exact degeneracy, exhaust \(C\) from within by smooth domains, then approximate each of their Dirichlet operators by a large nonnegative smooth barrier on one fixed disk. The zero-extended shifted resolvents converge in norm, even for slit domains. In an orthonormal basis for the original eigenspace, independent products allow \(h(h+1)/2\) compactly supported smooth real potentials whose compressed matrices span all symmetric matrices. Add these potentials as parameters to the approximants. The isolated cluster matrices converge with their first parameter derivatives, and the limiting derivative is the isomorphism just constructed. The inverse function argument restores the exact scalar matrix without changing the count below it. Bérard–Helffer then applies on the fixed disk. The full construction proves (2), including the transfer across rough walls and changes of topology. [Dirichlet approximation and restoration of the complete eigenspace](planar-multiplicity-from-one-dirichlet-arc.md)

## The extra chamber mode

Put \(h=N_=(C,k^2)\), \(q=N_<(C,k^2)\). At a match all \(2m\) measured real quadratures on a chamber have continuous zero boundary values, belong to \(H^1_0(C)\) and solve the Dirichlet equation. Their independence follows also from the product independence proved above. The planar nodal-order and Courant argument applied to these \(2m\) measured fields gives \(q\ge m\) on these rough chambers. [Discrepancy trace and planar nodal-order proof](planar-prescribed-wave-index.md)

If \(q+h\le3m\), the inequalities \(h\ge2m\), \(q\ge m\) force \(h=2m\), \(q=m\). The measured quadratures therefore span the entire eigenspace with independent products. Apply (2) at \(p=m+1\ge3\). It gives \(2m\le2m-1\), a contradiction. This proves (1). The bound raises the per-chamber count at all sizes. For a fixed number of waves it leaves sufficiently large enclosures unconstrained.

## Arbitrary prescribed lists and the transparent directions in coefficient space

Allow \(m\) distinct directions in any configuration. For the measured columns \(A_j\), let \(s\) be the real dimension of coefficients \(c\in\mathbb C^m\) with
\[
        \Re\sum_j c_j e^{ikd_j\cdot x}\equiv0,\qquad \sum_j c_j A_j=0,
\]
and put \(b=2m-s\). On each chamber \(b\) is the exact rank of the native real quadratures. There are also \(s\) independent real entire standing waves vanishing on both obstacles' walls, given by the purely imaginary incident sums divided by \(i\). Indeed a relation between native quadratures first annihilates the real incident part at real infinity and then makes the outgoing scattered combination purely imaginary, hence zero. The converse follows from Rellich. [Rank splitting and material component charge](planar-prescribed-wave-index.md)

Put \(L(t)=t+\lfloor t/2\rfloor+\mathbf1_{\{t\ge4\}}\) for \(t\ge0\). Then a chamber contributes at least \(L(b)\) eigenvalues at most \(k^2\), and a connected material component of its owning obstacle contributes at least \(L(s)\). For each region the interior nodal argument gives the first two terms. At \(t\ge4\), equality in those two terms would require the whole eigenspace to have dimension exactly \(t\) with first index \(\lfloor t/2\rfloor+1\ge3\). Its products would be independent by the physical wall argument above. Inequality (2) at that index contradicts this dimension, giving the extra mode.

The two regions have disjoint interiors. For obstacles in the closed disk their combined charge therefore gives the necessary condition
\[
                  N_<(B_R,k^2)\ \ge\ L(2m-s)+L(s).
\]
For \(s=0\) the chamber misses an open material ball. If \(s>0\), there is a spare open ball in \(G\cap B_R\). Otherwise the entire open disk is in the filled union, and each point of its boundary belongs to at least one of the physical walls. A nonzero transparent standing plane sum would vanish on the entire circle. For every sufficiently large integer \(n\), its \(n\)-th circular Fourier coefficient is a nonzero constant times \(J_n(kR)\sum_j c'_j e^{-in\theta_j}\), where \(c'_j\) incorporate the phase from the circle center. The fixed-argument Bessel series gives \(J_n(kR)\ne0\) for all sufficiently large \(n\). Taking as many consecutive moments as there are distinct atoms, the Vandermonde matrix forces all coefficients to vanish. This gives the spare ball for the strict projection argument.
