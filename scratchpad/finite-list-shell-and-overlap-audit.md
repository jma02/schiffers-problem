# Three deterministic tests on a finite list from one soft far field

Fix \(n\ge2\), \(k>0\), and a traveling incidence \(e^{ikd\cdot x}\). In the first two parts obstacles are compact \(C^2\) solids with connected exterior. In the third part the shell has separated smooth walls. A test can reject a shape which has merely passed necessary spectral conditions. If both shapes have already reproduced the exact column, further processing of that column cannot label which one generated it.

## 4. Exactly two incidence distributions can be forced by the angular identities

Let \(S\) be the actual normalized scattering operator of any such obstacle, put \(Jg(\omega)=\overline{g(-\omega)}\), and set \(A=JS\). The operator \(S\) is unitary, \(A\) is an antiunitary involution and \(S-I\) has a jointly real analytic kernel on the compact angular spheres. The maps act on distributions by their smoothing corrections and antipodal conjugation. The two distributions
\[
             a=\delta_d,\qquad Aa=\delta_{-d}+J(S-I)\delta_d
\]
are independent because their atoms differ. Equality of the column for another reciprocal unitary forces equality on \(Aa\) as well, since \(SAa=Ja\).

There exists a different unitary \(S'\) with the same reciprocity and jointly real analytic smoothing correction, such that on the *whole distribution space*
\[
            \ker(S'-S)=\operatorname{span}_{\mathbb C}\{a,Aa\}=M.
\]
In particular its column at \(d\) equals the measured nonzero column of the specified physical obstacle. The same countertest works for lists of arbitrary finite length by using distinct factors \(T_j=\exp(i t_j L)\) with \(0<t_j<1\). Any two entries, including the physical reference, agree on precisely this same two-plane. Thus these identities alone cannot force a third independent incidence even by cycling through a finite list. The construction does not give a second obstacle.

To prove it, let \(V\subset C^\infty(S^{n-1})\) be the test functions that annihilate \(M\) in the sesquilinear distribution pairing. It has complex codimension two and is invariant under \(A\), by the antiunitary identities and duality. Analytic test functions are dense in \(V\). Indeed spherical polynomials are dense in the full test space and two fixed polynomials with independent evaluations on the two distributions correct any polynomial approximant back into \(V\). Choose a countable dense sequence of these corrected polynomials. Adjoin the two \(A\)-real parts \((f+Af)/2\), \((f-Af)/(2i)\) of each. The resulting \(g_j\) are \(A\)-fixed, their complex span is dense in \(V\), and all are holomorphic on a common complex neighborhood of the sphere. For the last claim use compact real analyticity of the kernel of \(S-I\) and the entire spherical polynomial continuations.

Choose positive coefficients \(\epsilon_j\) so small that
\[
       L=\sum_j\epsilon_j\, g_j\otimes g_j^*
\]
converges normally as a kernel on a slightly smaller complex product neighborhood and \(\|L\|_{L^2\to L^2}<1\). It is positive and \(ALA=L\). For a distribution \(u\), normal convergence gives \(\langle u,Lu\rangle=\sum_j\epsilon_j|\langle u,g_j\rangle|^2\) in the appropriate pairing convention. Thus its distributional kernel is exactly the annihilator of \(V\), namely \(M\). Put \(T=\exp(iL)\) and \(S'=ST\). Then \(ATA=T^{-1}\), so \(JS'=AT\) is an involution. Both \(T-I\) and \(S'-I\) have jointly analytic kernels. For example, the exponential is \(I+iL+LBL\) with a bounded \(L^2\) operator \(B\), and analytic kernels at both ends give joint holomorphy. Finally \(Lg\) is smooth even for distributional \(g\), and \((T-I)g=\phi(L)Lg\), with \(\phi(t)=(e^{it}-1)/t\) nonvanishing on \([0,1]\), interpreted continuously at zero. This gives precisely the asserted kernel. It also shows that no nonzero ordinary Herglotz density is forced to match in this angular model.

For an actual matching pair the two distributions give the complexification of the two real shell quadratures, since time reversal conjugates the physical total. A third mode might arise from shape-dependent continuation or geometry. The angular conclusion by itself supplies none. Compare the [physical shells with large second-eigenvalue multiplicity](nested-shell-second-multiplicity.md).

## 5. A loop criterion and the variational intersection

Let \(D_i\) be the finite candidate list, \(E_i=\mathbb R^n\setminus D_i\), \(u_i\) its native total and \(P=\bigcap_iD_i\). On \(\bigcup_i E_i\) the native germs glue precisely when they agree on each connected component of each \(E_i\cap E_j\). A mismatch has a concrete loop witness. Start from a common far point, approach an ordinary point of the discrepant overlap through \(E_i\), then reverse an access through \(E_j\). The outgoing germ has two distinct continuations to the joining point. Reversing the second access need not continue the first determination all the way back. This is an obstruction represented by two paths to the same endpoint, without assuming a global unbranched covering. Any matching compact obstacle contained in every \(D_i\) would extend the native field throughout their exterior union and precludes this discrepancy.

Under all-overlap agreement the intersection itself supports the weak sound-soft solution even when \(P\) has corners or screens. The union of the connected exterior domains is connected. Locally cut off and zero extend each native total to obtain \(v_i\in H^1\), zero quasi-everywhere on \(D_i\). Almost everywhere the vector \((v_i)\) lies in the finite union of complex lines \(\{(\mathbf1_{i\in I}z)_i:z\in\mathbb C\}\), with the same nonzero value in every active slot. Map each nonzero vector on this union to \(z\), and zero to zero. This map is Lipschitz, since the distinct lines have positive angles. A Lipschitz extension to the full finite-dimensional vector space composed with \((v_i)\) gives a local \(H^1\) glued field, zero quasi-everywhere on \(P\). In the complement it is the locally native Helmholtz solution with the original incident and outgoing parts. This proves the variational claim, including on a nonregular intersection. For the original smooth class the necessary and sufficient condition for a least element of the entire list of matching shapes is all-overlap agreement **and** admissibility of \(P\). An oppositely faced screen cannot simply be discarded without checking its capacity or the normal-flux matching. [Prior extremal-obstacle and overlap results](../Schiffer_Ansh/scratchpad/fiber-extrema.md)

## 6. A complete conormal test at the last nested doublet

Let the known outer candidate \(O\) reproduce the measured column. Take a proposed \(K\Subset O\) with connected shell \(C=O^\circ\setminus K\). Write \(\Gamma=\partial O\), \(q=\partial_\nu u_O\) on \(\Gamma\) with normal pointing out of \(O\), and \(\phi_1,\ldots,\phi_m\) for a real basis of \(\ker(-\Delta_C^D-k^2)\). Set \(b_j=\partial_\nu\phi_j|_\Gamma\), taking the very same normal. The known full complex column determines \(q\) by exterior uniqueness and the exterior limit. Then
\[
       K\hbox{ reproduces the column}
       \quad\Longleftrightarrow\quad
       q\in\operatorname{span}_{\mathbb C}\{b_1,\ldots,b_m\}.
\]
Necessity restricts the actual inner total to the shell. For sufficiency, glue the corresponding eigenfunction to \(u_O\) across all of \(\Gamma\). Equal Dirichlet and normal traces eliminate the interface distribution, giving the outgoing physical solution for \(K\). No interior spectrum of the *filled* \(O\) enters this equivalence. One can evaluate the squared residual as \(\|q\|^2-c^*G^{-1}c\), where \(G_{ij}=\int_\Gamma b_i b_j\), \(c_i=\int_\Gamma b_iq\). The real traces \(b_j\) are independent even on an arbitrary nonempty open wall patch, by boundary Cauchy uniqueness.

At a doublet, choose any two interpolation points \(x_1,x_2\) on an arbitrarily small open patch making the two real rows \(b(x_j)=(b_1(x_j),b_2(x_j))\) independent. The complex linear coefficients are fixed by \(q(x_1),q(x_2)\). If the rival fails, a third point \(x_3\in\Gamma\) witnesses it through
\[
        \det [\,b_1(x_i),\, b_2(x_i),\, q(x_i)\,]_{i=1}^3\ne0 .
\]
With connected real-analytic \(\Gamma\) the third point can also be chosen in the original open patch by analytic continuation of the traces. A countable dense set on the wall detects every strict failure. Equivalently, the antisymmetric kernel \(\Im[\overline{q(x)}q(y)]\) is, for a matching doublet, a *single nonzero real multiple* of \(b_1(x)b_2(y)-b_2(x)b_1(y)\). Indeed a constant-phase conormal on a full open patch would make a real quadrature of the traveling total vanish there along with its normal derivative, contradicting unique continuation and the far-field asymptotics. Conversely a nonzero proportionality identifies the same real two-dimensional trace space by evaluating at the two interpolation points. A positive Gram residual or a nonzero three-point determinant is a same-datum pruning certificate. A vanishing residual gives an actual inner solution and therefore preserves both labels.
