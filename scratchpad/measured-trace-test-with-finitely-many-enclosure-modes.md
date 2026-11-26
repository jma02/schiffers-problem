# A finite enclosure-mode test for the one-wave list

Fix the attainable full complex far field of one prescribed traveling plane wave at \(t=k^2>0\) in dimension \(n\ge2\). Candidates are bounded nonempty \(C^2\) sound-soft solids with connected exterior. Take a bounded connected reporting domain \(\Omega\) enclosing the hidden region, with an open ball in the common unbounded nonzero exterior inside \(\Omega\). List its real orthonormal Dirichlet eigenpairs as \((\lambda_i,\phi_i)\), counting multiplicities. A list of \(L\ge1\) matching candidates forces at least \(3\lceil\log_2 L\rceil\) strictly negative eigenvalues in each matrix below. Thus \(L\le 2^{\lfloor n_-/3\rfloor}\) for either matrix's negative index \(n_-\). An index of at most two proves uniqueness if the patch certificates cover all matching candidates. The reporting domain may be resonant at \(t\).

## What a marked patch must certify

Take disjoint open patches \(T_\ell\subset\Omega\). On each specify a known finite-dimensional real space \(S_\ell\subset L^2(T_\ell)\). The required certificate is that on each patch the **zero-extended trials of every possible charged chamber** belong to \(S_\ell\). For example, a connected inward ball can have a certified owner/entering alternative. The owner fills the ball, while every entering candidate has the same measured continuation \(U_\ell\ne0\) throughout it. Such a ball is wholly material or wholly in a single physical nonzero chamber. Thus one can take
\[
 S_\ell=\operatorname{span}_{\mathbb R}\{\Re U_\ell,\Im U_\ell,|\Re U_\ell|\}.
\]
A nonzero inward continuation along segments reached from a known free outer collar certifies the entering alternative by the soft zero value at any proposed first contact past the wall. On certified common material or in the common unbounded nonzero chamber take \(S_\ell=\{0\}\). [Inward wall-strip certificate](inner-collar-mode-test-for-a-hidden-filling.md)

There is a second way to certify a patch. Suppose a known finite list of analytic determinations on a ball exhausts all possible native germs there, and none of the listed fields vanishes anywhere on the ball. A candidate wall meeting the ball would have fluid points approaching it with values tending to zero. Passing to a subsequence with one determination contradicts its nonvanishing at the wall point. Hence the ball is wholly material or wholly fluid. In the fluid case uniqueness of analytic continuation gives one listed field on the whole ball. Spanning the triples for all the listed fields therefore works even when the physical determination is unknown. Separate balls allow separate coefficients. Coefficients may be tied across balls when the same chamber restrictions are certified jointly. [Exhaustive local determinations](separating-continuation-sheets-by-material-volume.md)

Let \(R\) subtract the \(L^2(T_\ell)\)-orthogonal template projection on each patch and extend these residuals by zero to \(\Omega\), summing over the patches. Then \(R=R^*=R^2\) on \(L^2(\Omega)\). Set \(K=\ker R\), \(X=H^1_0(\Omega)\cap K\), and \(G_{ij}=\langle R\phi_i,R\phi_j\rangle\).

A longest binary comparison path supplies \(h\ge\lceil\log_2 L\rceil\) disjoint bounded nonzero chambers in the hidden region. Each may be taken from one of the original list members. When the joint exterior grows the terminal candidate supplies the chamber, and when it stays fixed a discarded nonowner supplies it inside the newly retained component. The path-carrier construction also realizes these same fields on a single matching obstacle. [Selection of the path chambers](one-candidate-carries-a-finite-list-path.md)

On each chamber the native phases \(a,b\) are independent Dirichlet eigenfunctions at \(t\). Signed truncations give the zero boundary values in \(H^1_0\) even for an irregular chamber. Each quadrature changes sign by orthogonality to the positive ground state, whose eigenvalue is simple and below \(t\). Thus \(|a|\) is independent of \(a,b\). Indeed an identity \(|a|=\alpha a+\beta b\) on the chamber gives \(\alpha=1,\beta=0\) by analytic continuation from a positive ball, contradicting a negative ball. Testing the two eigenfunction equations and using \(|\nabla|a||^2=|\nabla a|^2\) almost everywhere shows the whole shifted-energy Gram matrix of \(a,b,|a|\) is zero. Their zero extensions over all chambers give a \(3h\)-dimensional space \(V\subset X\) with \(Q_t(v)=\|\nabla v\|_2^2-t\|v\|_2^2=0\). Every \(v\in V\) vanishes on the exterior ball. [Absolute-value energy identity](../Schiffer_Ansh/scratchpad/soft-phase-trial-index.md)

## Two finite matrices

Choose any \(M\ge1\) with \(c=\lambda_{M+1}>t\) and \(0<\eta\le c-t\). With \(G\) restricted to the first \(M\) modes, put
\[
 A_M=\operatorname{diag}(\lambda_i-t)+\eta G .
\]
Write \(v=p+w\), where \(p\) is its projection onto these modes. Since \(Rv=0\), \(\|Rp\|=\|Rw\|\le\|w\|\). For every nonzero \(v\in V\),
\[
 Q_t(v)>Q_t(p)+(c-t)\|w\|^2\ge Q_t(p)+\eta\|Rp\|^2.
\]
Equality in the first comparison would put all of \(w\) in the finite eigenspace at \(c\), including the possibility \(w=0\). Then \(v\) would be a finite sum of interior analytic eigenfunctions vanishing on a ball in connected \(\Omega\). Hence projection is injective on \(V\), and \(n_-(A_M)\ge3h\). This argument also works for any contraction \(R\) annihilating the chamber trials.

For the orthogonal residual above there is a sharper count with the same measured entries. Put \(D=\operatorname{diag}(c-\lambda_i)_{1\le i\le M}\) and
\[
 B_M=\operatorname{diag}(\lambda_i-t)+D^{1/2}GD^{1/2},\qquad
 3\lceil\log_2 L\rceil\le n_-(B_M)\le n_-(A_M).
\]
In fact \(n_-(B_M)\) is the exact negative index on \(K\) of the bounded form obtained by replacing each ordinary Dirichlet eigenvalue \(\lambda\) by \(\min(\lambda,c)\) before subtracting \(t\). On \(K\) this form is \((c-t)\|v\|^2-\|Fv\|^2\), where \((Fv)_i=\sqrt{c-\lambda_i}\langle v,(I-R)\phi_i\rangle\). The nonzero eigenvalues of \(F^*F\) and \(FF^*\) agree with multiplicity, and \((c-t)I-FF^*=B_M\). The bounded form is strictly negative on \(V\) by the same analytic argument. Its value on any \(v\in K\) is \(Q_t(p)+(c-t)\|w\|^2\), which bounds the \(A_M\) form on \(p\) from below. Projecting a strictly negative subspace proves the second inequality. The bounded forms increase with \(M\), so \(n_-(B_M)\) decreases weakly as more modes are used.

## Finite moments and a three-mode certificate

For each patch choose an orthonormal basis \(s_{\ell q}\) of the measured template span, omitting dependencies. Its contribution to \(G_{ij}\) is
\[
 \int_{T_\ell}\phi_i\phi_j
 -\sum_q\left(\int_{T_\ell}\phi_i s_{\ell q}\right)
         \left(\int_{T_\ell}\phi_j s_{\ell q}\right).
\]
One can retain just a few orthonormal residual moments \(g_r\in K^\perp\). Bessel's inequality gives \(G\succeq[\sum_r\langle\phi_i,g_r\rangle\langle\phi_j,g_r\rangle]_{ij}\), so substituting this smaller Gram matrix still gives an upper bound on the possible list size.

For example, assume \(\lambda_3<t<\lambda_4=c\). For a single certified unit \(g\in K^\perp\), **the list is a singleton** if
\[
 \sum_{i=1}^3\frac{(c-\lambda_i)|\langle\phi_i,g\rangle|^2}{t-\lambda_i}\ \ge\ 1.
\]
Indeed the reduced \(B_3\) is a negative definite diagonal matrix plus one positive rank-one term. Congruence by \(\operatorname{diag}((t-\lambda_i)^{-1/2})\) makes it \(-I+zz^t\), where the sum is \(\|z\|^2\). Even equality leaves at most two strictly negative eigenvalues. Alternatively a single integrated residual \(r^2=\|R\phi_3\|^2\) suffices if \((c-\lambda_3)r^2\ge t-\lambda_3\), by testing \(B_3\) on the third coordinate. Both tests apply above the ordinary third eigenvalue, where the bare enclosure count permits a pair.

## Every strict constrained gap has a finite witness

Write \(\nu_j(X)\) for the \(j\)-th Dirichlet min–max value on \(X\) with ordinary \(L^2\) mass, using \(+\infty\) if \(\dim X<j\). If \(\nu_j(X)>t\), then for **every** choice \(\eta_M\to\infty\) with \(\eta_M\le\lambda_{M+1}-t\), all sufficiently large \(A_M\) have fewer than \(j\) negative eigenvalues, as do \(B_M\). In fact the \(j\)-th eigenvalue of \(A_M+tI\) converges to \(\nu_j(X)\).

For the lower limit, along any subsequence with \(j\)-th penalized eigenvalue at most \(s\), take its first \(j\) orthonormal eigenvectors. Their Dirichlet energies are bounded by \(s\), so a further subsequence converges strongly in \(L^2\) and weakly in \(H^1_0\) for all \(j\) vectors. Their residual norms tend to zero since \(\eta_M\to\infty\). Weak lower semicontinuity on every combination gives a \(j\)-plane in \(X\) of Rayleigh quotient at most \(s\). For the upper limit, project any fixed \(j\)-plane of \(X\) into the first \(M\) modes. Uniformly on its unit sphere the omitted Dirichlet energy tends to zero. It dominates \(\eta_M\|Rp\|^2\) by the tail mass inequality, so the penalized Rayleigh quotients recover the original ones.

An increasing collection of certified patches works as well. Let \(K_m\) be the closed \(L^2\) subspace satisfying the first \(m\) restrictions, assume \(K_{m+1}\subset K_m\), and set \(X_\infty=H^1_0\cap\bigcap_m K_m\). The constrained min–max values increase to \(\nu_j(X_\infty)\). In the same compactness proof, limits of bounded-energy orthonormal vectors belong to every fixed \(K_m\) by strong \(L^2\) convergence. Thus any strict gap for \(X_\infty\) is already certified by finitely many patches and finitely many ordinary enclosure modes. This conclusion requires a strict gap. It leaves open whether the measured restrictions certify one for arbitrary one-wave data.

## Using a material-volume bound without locating the material

Let \(j=3s\) for \(s\ge1\) and suppose \(\lambda_j<t<c=\lambda_{j+1}\). Take a measurable region \(Y\subset\Omega\) in which every matching solid occupies volume at least \(h>0\). A [cut between inconsistent continuations or the finite chamber search](separating-continuation-sheets-by-material-volume.md) can provide this information. No particular occupied point needs to be shared. Put
\[
 p_i(x)=\sqrt{\frac{c-\lambda_i}{t-\lambda_i}}\,\phi_i(x),
 \qquad p(x)=(p_1(x),\ldots,p_j(x))^t .
\]
One may also include a known residual projection on certified patches disjoint from \(Y\). Write \(M_0=W G_{\rm known} W\), where \(W\) is diagonal with the same square roots as in the definition of \(p\). Set \(M_0=0\) if no such patches are used. For a positive semidefinite real symmetric matrix \(Z\) of trace one, let \(I_h(Z)\) be the integral of the smallest \(h\) units of volume of \(p(x)^t Zp(x)\) in \(Y\). Then
\[
 \max_{Z\succeq0,\ {\rm tr}Z=1}
       \big\{ {\rm tr}(Z M_0)+I_h(Z)\big\}\ \ge\ 1
 \quad\Longrightarrow\quad L\le 2^{s-1}.                              \tag{1}
\]
For \(s=1\) this excludes the last pair. Every ingredient is an enclosure eigenfunction, a measured reserve, or a known patch moment. A single trial \(Z\) with value at least one suffices. Taking \(Z=I/j\) uses the sum of all \(j\) squared modes and needs no matrix optimization.

Indeed any path of length \(s\) supplies \(j\) independent trials of a single carrier. On an occupied measurable subset \(S\subset Y\) of that carrier, of volume \(h\), all these trials vanish. Add multiplication by \(1_S\) to the certified residual projection; disjoint support makes the sum an orthogonal projection. The finite-matrix proof now applies to this one path with \(M=j\). Congruence of \(B_j\) by \(\operatorname{diag}((t-\lambda_i)^{-1/2})\) gives
\[
                   -I+M_0+\int_S pp^t .
\]
The path requires all \(j\) eigenvalues of this matrix to be strictly negative. For any trace-one \(Z\succeq0\) the largest eigenvalue of \(M_0+\int_S pp^t\) is at least \({\rm tr}(Z M_0)+I_h(Z)\). This proves (1), including equality.

The optimization in (1) gives exactly the infimum of the largest eigenvalue of \(M_0+\int_S pp^t\) over all measurable positions of volume \(h\) in \(Y\). To see this, first allow densities \(0\le w\le1\) with \(\int_Y w=h\). Their moment matrices form a compact convex set by weak-star compactness and integrability of the entries of \(pp^t\). Indicators give a dense subset of these matrices: approximate the finitely many entries by step functions on one finite partition, then choose in each cell a subset of volume equal to the integral of \(w\) there. Lebesgue measure is nonatomic. The integrals of the step functions agree exactly, and the true errors tend to zero with the approximations.

Write \(q_*\) for the minimum largest eigenvalue over this compact convex set translated by \(M_0\). Separate it from the open convex set of symmetric matrices strictly below \(q_*I\). The separating functional has matrix \(Z\succeq0\), since the open set is unbounded in every negative semidefinite direction. Normalize its trace to one. Its supremum on the open set is \(q_*\), so its infimum on the moment set is at least \(q_*\). The reverse bound follows by evaluating it on a minimizing moment matrix. For fixed \(Z\), the minimizing density for this linear functional fills the lowest values of \(p^t Zp\) first, giving exactly \(I_h(Z)\). This proves the equality claimed. The optimization is sharp for this finite matrix with only the stipulated volume information. Additional restrictions on physical material can strengthen the result. Taking a rank-one \(Z\) in the eigenspace at \(\lambda_j\) recovers the [eigenspace mass bound](material-volume-forces-a-gap-at-the-last-pair.md) in the displayed spectral interval, since every such unit mode has mass at least \(\beta_E(h)\) on the unknown material.
