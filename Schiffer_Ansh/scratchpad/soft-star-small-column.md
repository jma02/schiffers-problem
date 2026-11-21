# A small single far-field column characterizes small capacity for star-shaped soft solids

Fix enclosing balls \(B_L\Subset B_T\) in \(\mathbb R^n\), \(n\ge2\), and a compact positive frequency band \(I\). Let \(D_j\subset B_L\) be arbitrary \(C^2\) sound-soft obstacles star-shaped about possibly varying points \(b_j\in\overline{B_L}\). Let \(k_j\in I,\ d_j\in S^{n-1}\). For the full complex column of the one unit plane wave \(I_j=e^{ik_jd_j\cdot x}\),
\[
 \|F_j\|_{L^2(S^{n-1})}\to0
 \quad\Longleftrightarrow\quad
 \operatorname{cap}_{B_T}(\overline D_j)\to0.
\]
Consequently, at each prescribed \(k>0\), sufficiently small measured far-field norm identifies any star-shaped true obstacle in \(B_L\) among **all** admissible sound-soft rivals. The rival may be unbounded in initial diameter, nonconvex, or disconnected. The wave band and enclosing ball may be prescribed independently of the wavelength. There is no hypothesis on the Hausdorff limit, inradius, curvature, or dimensions of any true obstacle. Here and below each actual obstacle is bounded.

## 1. A nonnegative identity with a measured right side

Write \(U=I+w\) for the physical total field, \(\widetilde U=0\) in the solid for its \(H^1\) zero extension, \(q=\partial_{\nu_D}U\), and \(X=x-b\). Define
\[
 P_b=2\Re[(X\cdot\nabla\bar U+(n-2)\bar U/2)\nabla U]
           +X(k^2|U|^2-|\nabla U|^2),\qquad
 J=\Im(\bar U\nabla U).
\]
Direct differentiation using the Helmholtz equation gives \(\operatorname{div}P_b=2k^2|U|^2\) and \(\operatorname{div}J=0\). The outward flux of \(P_b\) for the obstacle solid is \((X\cdot\nu_D)|q|^2\), by the homogeneous Dirichlet condition. The normal current there is zero. Thus on \(\Omega=B_T\setminus\overline D\) the Pohozaev, real energy, and weighted-current identities respectively give
\[
\begin{split}
 2k^2\|\widetilde U\|_{L^2(B_T)}^2
   &=\int_{\partial B_T}P_b\cdot\nu-\int_{\partial D}(X\cdot\nu_D)|q|^2,\\
 \int_{B_T}(|\nabla\widetilde U|^2-k^2|\widetilde U|^2)
   &=\int_{\partial B_T}\Re(\bar U\partial_\nu U),\\
 \int_\Omega d\cdot J
   &=\int_{\partial B_T}(d\cdot x)\Im(\bar U\partial_\nu U).
\end{split}
\]
In the last line use \(\operatorname{div}((d\cdot x)J)=d\cdot J\). Combining all three gives the exact identity
\[
\begin{split}
 \int_{B_T}\big|\nabla(e^{-ikd\cdot x}\widetilde U)\big|^2
  +\int_{\partial D}((x-b)\cdot\nu_D)|q|^2
  &= Q_b(T),\\
 Q_b(T)
  &=\int_{\partial B_T}\left(P_b\cdot\nu
       +\Re(\bar U\partial_\nu U)
       -2k(d\cdot x)\Im(\bar U\partial_\nu U)\right).
\end{split}
\]
Every term in \(Q_b(T)\) is determined on the enclosing sphere by the measured complex far field and known incidence via outgoing uniqueness. For star-shaped \(D\), take its star center \(b\), so the obstacle wall term is nonnegative. For the unobstructed plane wave \(Q_b(T)=0\) for every \(b\). The argument in fact applies whenever the single weighted scalar wall term is nonnegative for some \(b\) in a fixed bounded set.

There is an explicit bound in terms of the sphere data. Put \(p=1-e^{-ikd\cdot x}\widetilde U\) and choose a cutoff \(\eta\) equal to one near \(\overline B_L\) and zero near \(\partial B_T\). The real part of \(\eta p\) is one quasi-everywhere on \(\overline D\) by the zero trace and the smooth individual wall, hence is an admissible relative capacitary test. By integrating \(\operatorname{div}(x|p|^2)\) in the whole ball and using Young's inequality,
\[
 \|p\|_2^2\le(2T/n)\|w\|_{L^2(\partial B_T)}^2+
                   (4T^2/n^2)\|\nabla p\|_2^2.
\]
If \(A=\|\nabla\eta\|_\infty\), this proves
\[
 \operatorname{cap}_{B_T}(\overline D)\le
 \left(2+\frac{8T^2A^2}{n^2}\right)\max_{b\in\overline B_L}Q_b(T)
       +\frac{4TA^2}{n}\|w\|_{L^2(\partial B_T)}^2.
\]
The maximum is explicit since \(Q_b(T)\) is affine in \(b\). Reconstruction from exact far data can amplify angular measurement error; this formula does not assert a bounded far-to-near continuation operator.

**What worked.** Mass, energy and directional current combine as the square of the gradient of the demodulated field. Star-shapedness supplies the favorable sign at the obstacle without a strictly positive lower bound on \(X\cdot\nu_D\).

## 2. Why small far-field norm suffices despite far-to-near instability

Pass to a subsequence where \(k_j,d_j,b_j\) converge. First the \(H^1(B_T)\) norms of the zero extensions \(\widetilde U_j\) are bounded when \(\|F_j\|_2\to0\). Otherwise divide by those divergent norms. The normalized outgoing scattered field has a bounded Dirichlet trace on \(\partial B_T\) and its incident part tends to zero. Exterior outgoing continuation from that sphere gives uniform \(H^1\) bounds through a fixed larger near-sphere collar, uniformly for \(k_j\in I\); interior regularity in the resulting free annulus gives precompact Cauchy traces of all finite orders. The normalized far fields tend to zero. Any limit in the annulus is zero by the outgoing continuation and Rellich, or by taking every fixed spherical harmonic coefficient of its Helmholtz expansion. The enclosing-sphere \(C^1\) traces therefore tend to zero. In the first virial identity drop the nonnegative inner term. Since \(k_j\ge k_->0\), the mass of the normalized field tends to zero. The real energy identity then makes its full \(H^1\) norm tend to zero, contrary to normalization. No shape convergence inside the enclosing sphere was used.

For the actual bounded fields repeat the same surrounding-collar argument. The incident waves converge on that collar and \(F_j\to0\), so there \((U_j,\nabla U_j)-(I_j,\nabla I_j)\to0\) uniformly. It follows that \(Q_{b_j}(T)\to0\), uniformly even over \(b_j\in\overline B_L\), and \(\|w_j\|_{L^2(\partial B_T)}\to0\). The explicit bound from experiment 1 gives \(\operatorname{cap}_{B_T}(\overline D_j)\to0\). The small-capacity forward estimate in the cited work gives the converse. Uniformity in a compact positive band follows in that estimate by the same sequence and free-field uniqueness argument. Its second step gives unrestricted-rival uniqueness below a fixed capacity threshold, uniformly over such a compact band if desired. [Forward estimate and unrestricted-rival theorem](capacity.md)

**What worked.** Normalizing by a hypothetical divergent energy restores compactness of the data at the outer sphere. The sign of the inner virial term then rules out a hidden normalized mode at any frequency. **Limitation.** For a general non-star-shaped true obstacle the virial wall term can have either sign. Further geometry-free results using a low Dirichlet index of the enclosure are recorded in the [separate audit](soft-capacity-compactness-audit.md).
