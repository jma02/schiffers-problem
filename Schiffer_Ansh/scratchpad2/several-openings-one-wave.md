# Many small openings in a fixed pocket

Suppose a buried sound-soft rival in the plane leaves a circular pocket and opens passages from this pocket to the outer wall. The number of passages may tend to infinity. If their locations concentrate near the ends of a common diameter when each passage is weighted by the **square of its width**, one incident plane wave distinguishes the rival from the outer obstacle. This holds on every prescribed compact positive frequency band as the widths and the area of added fluid tend to zero. The outer obstacle can be asymmetric. The orientation of the diameter, the relative widths and the shapes of the passages can change.

The proof gives two-sided estimates on the changes in the eigenvalues for an arbitrary fixed smooth pocket. These estimates also specify which small changes of the pocket preserve the scattering conclusion. The constants below can depend on the pocket and the frequency band.

## Estimates for a general pocket

Let \(O\) be a fixed connected bounded smooth planar domain. For each index let \(O\subset\Omega\) be an open set in a fixed box with \(|\Omega\setminus O|\to0\). On the old wall choose finitely many centers \(p_l\) and positive widths \(h_l\), with \(H=\max_l h_l\to0\). There may be a different finite number at each index. Use arclength intervals on the boundary component containing each center. For constants \(A,b>0\) independent of the index assume

* the old wall is outside \(\Omega\) except in \(|s-p_l|<Ah_l\),
* the intervals \(|s-p_l|<(A+2)h_l\) are pairwise disjoint, and
* \(B_{b h_l}(p_l)\subset\Omega\) for each \(l\).

Fix a Dirichlet eigenvalue \(\lambda\) of \(O\) with first index \(m\), multiplicity \(M\), and real eigenspace \(E\) with its \(L^2(O)\) norm. Write \(q_u=\partial_\nu u\). There is a finite \(L\), independent of the mouths, such that the map
\[
 (T u)_{l,a}= h_l^{a+1} q_u^{(a)}(p_l)/a!,\qquad 0\le a\le L ,
\]
has singular values \(\sigma_1\ge\cdots\ge\sigma_M>0\) satisfying
\[
 c\,\sigma_i^2\le\lambda-\lambda_{m+i-1}(\Omega)\le C\,\sigma_i^2,
 \qquad 1\le i\le M.                                                   \tag{1}
\]
Here derivatives are in arclength. All constants are independent of the number, widths and locations of the mouths.

At every boundary point an eigenfunction with all conormal derivatives zero is zero by reflection and strong unique continuation. In the finite-dimensional \(E\), finitely many derivatives therefore give an injective map at each point. The smallest singular value of that finite list stays positive in a neighborhood. A finite cover of the compact wall gives one \(L\) and one positive lower bound. In particular \(|T_l u|\ge c h_l^{L+1}\|u\|_2\) for each block. The compactness of the shell spectrum follows by zero extension to the box. Bounded energy bounds the \(L^4\) norm and gives vanishing mass on the added area. Every limit is in \(H_0^1(O)\) by the smoothness of \(O\), and each test on \(O\) extends to the enlarged set. Min–max yields convergence with multiplicities. The isolation of any fixed cluster is uniform once the added area is sufficiently small. [Details for one opening](single-gate-doublet-splitting.md)

Write \(Q(v,w)=\int_\Omega(\nabla v\cdot\nabla w-\lambda vw)\). The trace \(g\) of a test \(v\in H_0^1(\Omega)\) on \(\partial O\) vanishes outside the specified openings. Pairing each point of an opening with an adjacent zero interval of length \(h_l\) inside its expanded interval in the \(H^{1/2}\) seminorm gives
\[
 \sum_l h_l^{-1}\|g\|_{L^2(I_l)}^2\le C\|v\|_{H^1(\Omega)}^2 .
\]
Here \(I_l\) is the original interval of radius \(Ah_l\). The enlarged intervals are disjoint, so the sum of these portions of the seminorm is bounded by the full seminorm on the fixed boundary. Integration by parts for the zero extension of \(u\in E\) gives \(Q(u,v)=\sum_l\int_{I_l}q_u g\). On rescaling \(s=p_l+h_l t\), the polynomial coefficients of \(h_lq_u(p_l+h_l t)\) are precisely \(T_lu\) through degree \(L\). Its uniform remainder for \(|t|\le A\) is at most \(C h_l^{L+2}\|u\|_2\le C h_l|T_lu|\). Cauchy–Schwarz therefore bounds \(|Q(u,v)|\) by \(C|Tu|\|v\|_{H^1(\Omega)}\).

Project \(u\) onto the isolated shell cluster. Off that cluster the squared dual residual bounds \(\sum_{\mu}(1+|\mu-\lambda|)|u_\mu|^2\) up to a fixed factor, by expansion in a normalized shell eigenbasis. Since \(Q(u,u)=0\), the projected field has form at least \(-C|Tu|^2\) and squared norm at least \(\|u\|_2^2-C|Tu|^2\). We have \(\sum_l h_l^2=O(H)\) by disjointness and finite boundary length, so \(\|T\|\to0\). On the last \(M-i+1\) right singular directions, the projection stays injective and its Rayleigh quotient is at least \(\lambda-C'\sigma_i^2\). Max–min in the cluster proves the upper bound on the shift.

For the opposite bound choose \(L+1\) smooth bumps at each mouth, supported in its crossing ball and in its normal coordinate strip over \(I_l\). Give them traces \(\chi(t)t^a\), \(0\le a\le L\), using one smooth nonnegative cutoff positive on a fixed interval inside \((0,\min(A,b)/4)\). Their gradient norms are uniformly bounded and their \(L^2\) norms are \(O(h_l)\). Supports for distinct mouths are disjoint by the tubular coordinates. Let \(Bu\) be the list of \(Q(u,\psi_{l,a})\). Each block is the fixed positive definite moment matrix \((\int\chi t^{a+a'}dt)\) applied to \(T_lu\) plus an error bounded by \(C h_l|T_lu|\). Summing squares yields \(c|Tu|\le |Bu|\le C|Tu|\).

For \(u\) in the first \(i\) right singular directions, correct it by \(w=u-\tau\sum_{l,a}(Bu)_{l,a}\psi_{l,a}\) for small fixed \(\tau>0\). Disjointness and the fixed number of bumps per mouth bound the quadratic cost by \(C\tau^2|Bu|^2\), giving \(Q(w,w)\le-\tau|Bu|^2\). Add any zero-extended \(z\) from the lower spectral subspace on \(O\). There \(Q(z,z)\le-\gamma\|z\|^2\) and \(Q(z,u)=0\). Integration by parts and the bump norms give \(|Q(z,\psi_{l,a})|\le C h_l\|z\|\), including the volume term from the lower eigenvalue. Thus the mixed term is bounded by \(C\tau(\sum_l h_l^2)^{1/2}\|z\|\,|Bu|\), and completing the square absorbs it. The trial map is injective by strict negativity and has norm bounded by \(C(\|z\|+\|u\|)\). Min–max in its \(m+i-1\) dimensions proves the lower bound in (1). For related sharp coefficients with one scaled tube, see [Abatangelo and Ognibene](https://arxiv.org/abs/2301.11729).

## Circular pockets and approximate alignment of the openings

For a fixed disk let \(\theta_l\) be the polar angles of its mouths. Define
\[
 S=\sum_l h_l^2,\qquad
 D_*=\min_\alpha S^{-1}\sum_l h_l^2\sin^2(\theta_l-\alpha).
\]
If \(D_*\to0\), every eigenvalue relevant to a prescribed bounded band is simple for all sufficiently advanced shells. Each pair from a disk double eigenvalue has a gap at least \(cS\). Equivalently there are positive thresholds on \(D_*,H,|\Omega\setminus O|\) sufficient for this conclusion, depending on the band, disk and fixed opening constants.

Indeed the nonradial disk eigenspaces are doublets with conormals proportional to \(\cos(n\theta),\sin(n\theta)\) in an orthonormal basis, for positive integer \(n\). Different angular orders have no coincident positive Bessel zeros by Bourget's theorem. In such a pair the two squared singular values of \(T\) sum to at least \(c_n S\) just from the value rows. Thus \(\sigma_1^2\ge c_n S/2\). For a minimizing \(\alpha\), test the unit direction with conormal proportional to \(\sin(n(\theta-\alpha))\). The value terms contribute at most \(C_n D_* S\) since \(|\sin(nx)|\le n|\sin x|\). Higher derivative terms contribute at most \(C_n H^2S\). Consequently \(\sigma_2^2\le C_n(D_*+H^2)S\). Applying (1) separates the two eigenvalues by at least \(c'_n S\). The radial eigenvalues are already simple. Cluster convergence and the finite number of disk eigenvalues up to the first cluster above the band prove the claim, including both endpoints.

For strictly buried rivals the restriction of the physical field to the shell would give two independent real Dirichlet eigenfunctions if the far fields agreed. Indeed both traces vanish by the sound-soft condition and exterior uniqueness. Dependence would force a real phase of the traveling incident plane plus its decaying scattered field to vanish on the entire connected exterior of the rival. This is impossible along its incidence ray. Spectral simplicity therefore separates the one-wave data for every incident direction and all frequencies in the band.

The criterion permits any two approximately antipodal entrances, however unequal their widths. It also permits a single dominant entrance anywhere if the sum of the squared widths of all others is little-o of its squared width. With no dominant entrance it suffices that the fraction of \(S\) outside every fixed angular neighborhood of the ends of some diameter tends to zero. The diameter can move. One can alter each shell by a common ambient change of variables whose Lipschitz constant and inverse Lipschitz constant are at most \(1+o(S)\). A change of variables in the Dirichlet Rayleigh quotient changes all eigenvalues in the band by \(o(S)\), so their simplicity persists. This allows the pocket itself to change on a controlled scale. It suffices that the resulting geometry is again the shell of a strictly buried admissible rival.

**What worked.** The integral over each mouth measures the normal derivatives with a factor of its width. The squared factors add even when the number of openings grows. Modes with normal derivative large along the selected diameter lose more energy than modes whose normal derivative vanishes there.

**Where the argument stops.** Widely spread mouths of comparable total weight can move both members of a doublet on the same scale. An independent deformation of the pocket can restore equality of the eigenvalues. The estimates alone do not decide whether the whole measured wave can then match. [Example of a retuned pocket](one-gate-exact-doublet.md) · [Separate finite-opening calculation](multi-opening-spectral-audit.md)
