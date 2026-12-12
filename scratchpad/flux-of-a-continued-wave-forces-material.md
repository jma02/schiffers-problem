# Flux of one continued wave can force material of every realization

Fix the full complex far field of a single traveling plane wave at \(k>0\) in dimension \(n\ge2\). Use the compact one-sided Lipschitz sound-soft solids \(D\) of [the finite-list paper](../finite-list/finite_list.tex), with connected exterior \(E_D\). Write \(U_D\) for the physical total field. The current in what follows is the **total** current \(J(U)=\operatorname{Im}(\overline U\nabla U)\), including the incident and interference contributions.

## One closed surface can reject an inward crossing

Start from an open seed in a proposed inward continuation of the measured field. If some candidate opens the crossing, require the seed to be in its exterior with that germ. For example the seed can lie just beyond a regular measured zero wall that this candidate leaves in fluid. Continue from the seed through a connected open set \(X\) carrying a specified nonvanishing single-valued Helmholtz field \(V\). It suffices to know \(X\) locally around the finitely many paths and surface charts used below. If a bounded smooth open set \(B\) has \(\Sigma=\partial B\subset X\) such that
\[
                  Q=\int_\Sigma J(V)\cdot\nu\,dS\ne0,
\]
**no candidate opens that crossing**. No continuation of \(V\) through \(B\), no carrier of the field, and no catalogue of the other branches are needed. The boundary may have more than one component. A connected \(X\) must reach all its components with the specified determination.

To prove this, extend \(U_D\) by zero through \(D\). Its current \(J_D^0\) belongs to \(L^1_{\rm loc}(\mathbb R^n)\) and is distributionally divergence free. Take the imaginary part of the weak exterior Dirichlet equation tested against \(\varphi U_D\) for real smooth compactly supported \(\varphi\). On a candidate that opens the seed, continue along any path in \(X\) starting there. Up to the first possible contact with its wall, unique continuation gives \(U_D=V\). At first contact the native field tends continuously to zero whereas \(V\ne0\). Thus \(X\subset E_D\) and \(J_D^0=J(V)\) on a neighborhood of \(\Sigma\). Testing distributional divergence against smooth approximants to the indicator of \(B\) gives zero flux, a contradiction. In particular, if a crossing is needed by every rival but the closed surface gives nonzero flux, the original obstacle is the unique candidate among those comparisons.

The test works with exact power series. Start with the outgoing spherical expansion of the far-field coefficients in the far exterior. Continue its total-field Taylor germs along overlapping balls to the seed and around \(\Sigma\). On a compact nonzero tube one can subdivide so that the Taylor variation on each ball is less than the modulus at its center. Compactness gives a finite cover. Uniform convergence of the differentiated series on smaller balls then certifies a strict flux inequality by surface quadrature with tail bounds. Such bounds require control of the series tails, even when a numerical partial sum is nonzero. Physical data may fail this particular rejection test even for an impossible crossing.

## Material volume from flux through spheres

Take a measured determination \(V\) on a neighborhood of a closed annulus \(a\le|x-c|\le b\), \(a>0\). For the following volume statement the precise hypothesis is that **on each contemplated candidate's fluid in this annulus**, its native current agrees with \(J=J(V)\) almost everywhere. Local certificates for all those fluid components suffice. A known single-valued continuation of the *current* on real space outside a closed set of zero \((n-1)\)-dimensional Hausdorff measure, missing the annulus and agreeing with the far germ, also suffices. Indeed the removed set does not disconnect any connected open set. In each ball two points off the set can be joined by two segments after choosing an intermediate point off both cones of bad directions, whose volume is zero by radial projection on countably many annuli. Chain balls along an exterior path. Real-analytic uniqueness of the continued current in that exterior then gives the hypothesis. The total field itself can have more than one determination if they preserve its current.

Let \(S_r=\partial B_r(c)\), \(j_r=J\cdot\nu\). The number \(Q=\int_{S_r}j_r\,dS\) is constant in \(r\), since \(\operatorname{div}J=0\) throughout the annulus. The zero-extended physical current has zero flux through almost every concentric sphere by the distributional identity on all space (test against compactly supported radial functions constant near \(c\)). Subtraction gives
\[
                \int_{S_r\cap D}j_r\,dS=Q\qquad\text{for almost every }r.
\]
In particular, \(Q\ne0\) gives a material-volume lower bound computable solely from the measured \(J\). Let \(h_r=(\operatorname{sgn}(Q)j_r)_+\), let \(h_r^*\) be its decreasing rearrangement with respect to area on \(S_r\), and set
\[
 m(r)=\inf\left\{s\in[0,|S_r|]:\int_0^s h_r^*(u)\,du\ge |Q|\right\}.
\]
Then
\[
 |D\cap\{a<|x-c|<b\}|\ \ge\ \int_a^b m(r)\,dr
 \ \ge\ \int_a^b\frac{|Q|}{\max_{S_r} h_r}\,dr.
\]
Indeed a set of area \(s\) contributes at most the integral of the top \(s\) values of \(h_r\). Conversely a superlevel set of \(h_r\), supplemented when necessary by part of a level set, attains the minimum for that single signed scalar flux constraint. Surface measure is atomless. Thus the first estimate is optimal for the separate, unconstrained choices of measurable material at each radius. It does not assert that those choices form a sound-soft solid. The distribution functions of \(h_r\) depend measurably on the radius, so \(m\) is measurable. Bounds from annuli with disjoint interiors add. When the allowed material is already localized, rearrange over the allowed part of \(S_r\) only. If its entire positive flux is too small the branch is excluded.

For example, write \(H_F\) for the compact complement of the common unbounded nonzero chamber and \(W_{n,k}=k^{-n}\Lambda_{3,n}^{n/2}\) for the chamber-volume bound in the paper. If the disjoint annuli imply \(|D|\ge h\) for every candidate, a candidate carrying \(b\) bounded chambers satisfies \(bW_{n,k}\le |H_F|-h\). Thus \(|H_F|-h<W_{n,k}\) proves uniqueness, including for the Lipschitz class by the zero-chamber criterion. For the finite-list classes one also has \(L\le 2^{\lfloor (|H_F|-h)/W_{n,k}\rfloor}\). A nonzero flux found on one conditionally accessible sheet gives the crossing test above. It supplies this area subtraction only when the required current agreement holds on the fluid parts of the spheres, since fluid reached on another sheet could carry a different current.

The same spherical material fraction gives a spectral test. Let \(u\in H^1_0(\Omega)\) be any zero-extended chamber trial in an enclosure \(\Omega\), and extend it by zero to all of space. On almost every \(S_r\) in a tested annulus it belongs to \(H^1(S_r)\) and is zero on a set of area at least \(m(r)\). In dimension two, cut its nonzero arcs at their zero endpoints. Each has length at most \(2\pi r-m(r)\), so
\[
 \int_{S_r}|\nabla_{\rm tan}u|^2\ge V(r)\int_{S_r}|u|^2,\qquad
 V(r)=\frac{\pi^2}{(2\pi r-m(r))^2}.
\]
This uses \(Q\ne0\), hence \(m(r)>0\). When \(m(r)=2\pi r\), the whole slice vanishes. In every dimension a simple valid choice is \(V(r)=(n-1)m(r)/(r^2|S_r|)\). Indeed Cauchy–Schwarz on the allowed support bounds the squared constant part of \(u\) by \((1-m(r)/|S_r|)\|u\|_2^2\), and the first nonconstant spherical eigenvalue is \((n-1)/r^2\). In the enclosure Dirichlet form replace a fraction \(0<\eta<1\) of the tangential energy in each of the disjoint test annuli by \(\eta V(r)|u|^2\), using any bounded truncation of \(V\) if needed. The resulting uniformly elliptic form on \(\Omega\) lies below the ordinary energy on every chamber trial and on their joint spans. Its third eigenvalue above \(k^2\) excludes any bounded chamber. More generally its count of eigenvalues at or below \(k^2\) bounds \(3b\) by the disjoint chamber triples. This is the [circle cut estimate](forced-line-hits-bound-the-one-wave-list.md) with the sharper available arc length provided by the observed flux.

### Overlapping reports share one material set

Suppose several annuli overlap, and let \(Y\) be their union or its intersection with a known material enclosure. Multiply each spherical flux identity by an arbitrary bounded real radial weight and integrate in the corresponding radius. Any finite collection of those moments takes the form
\[
              \int_{Y\cap D} f_i(x)\,dx=t_i,\qquad 1\le i\le m,
\]
where on that report \(f_i=w_i(|x-c_i|)J_i(x)\cdot(x-c_i)/|x-c_i|\), extended by zero off its annulus, and \(t_i=Q_i\int w_i(r)\,dr\). Each report requires agreement of its own current with the native current on its fluid. Define \(f=(f_1,\ldots,f_m)\), \(t=(t_1,\ldots,t_m)\). The sharp common material-volume lower bound using precisely those moments and the known set \(Y\) is
\[
      |D\cap Y|\ \ge\
      \sup_{\lambda\in\mathbb R^m}
         \left\{\lambda\cdot t-\int_Y(\lambda\cdot f-1)_+\,dx\right\}.
\]
This uses the same material mask in each report. A single finite vector \(\lambda\) certifies its displayed lower bound even without finding the supremum.

For the equality with the best measurable-mask bound, minimize \(\int_Y\chi\) under \(0\le\chi\le1\) and \(\int_Y\chi f=t\). As a function of \(t\) the value, extended by \(+\infty\) for infeasibility, is convex and lower semicontinuous by weak-* compactness of this bounded set in \(L^\infty(Y)\). Its convex conjugate is the integral in the displayed formula, since the pointwise maximizing choice is \(\chi=\mathbf1_{\lambda\cdot f>1}\). Biconjugation proves the dual formula. For feasible moments the optimum is also realized by an indicator. Take an extreme point of the weak-* compact convex set of minimizing densities. If it is strictly between zero and one on a positive-measure set, on a smaller such set it stays at a positive distance from both endpoints. Split this set into \(m+2\) pieces of positive measure. A nonzero linear combination of their indicators has all \(m\) moments and its mass zero, by linear dependence in \(\mathbb R^{m+1}\). Small perturbations of the extreme point in both directions contradict extremality. The optimal mask from this argument need satisfy none of the remaining geometric conditions on an actual obstacle.

## Point carriers, component balance, and computation from the far field

One explicit exact-data certificate starts with distinct points \(c_j\) and a decomposition of the angular pattern into translated outgoing patterns \(F_j\) about these centers (use the translation factor \(e^{-ik\omega\cdot c_j}\)). Require their outgoing spherical expansions to converge with one spatial derivative locally uniformly for every radius \(r>0\) about the respective centers. For instance, with \((F_{j,\ell m})_m\) in an orthonormal degree-\(\ell\) spherical harmonic basis, the condition
\[
       \limsup_{\ell\to\infty}
       \big(\ell!\,\|(F_{j,\ell m})_m\|_2\big)^{1/\ell}=0
\]
suffices by the fixed-argument, large-order Hankel bounds, the polynomial harmonic multiplicities and the corresponding derivative bounds on each compact annulus. Summing these series and adding the prescribed plane wave supplies \(V\) on all of \(\mathbb R^n\setminus\{c_j\}\), and Rellich's lemma identifies its far germ. This is a sufficient certificate for a supplied decomposition, with no restriction to finite-order multipoles and no claim that all attainable data have it.

Let \(Q_j\) be the outward flux of \(J(V)\) on a small sphere enclosing only \(c_j\). The global optical balance gives \(\sum_jQ_j=0\), since a sufficiently large sphere is wholly native fluid and has zero total flux. Any point \(c_j\) at which \(V\) is genuinely nonremovable belongs to every candidate, by exterior path avoidance and uniqueness. Each connected component of a candidate contains a subset with **separate sum zero**. To see this choose a smooth isolating surface in its fluid collar enclosing just that material component and the points it contains. Equivalently choose a regular small level of a smooth approximation to its distance, since a compact Lipschitz solid has finitely many mutually separated components. Take every boundary component of the resulting neighborhood, oriented outwards, and integrate divergence over it with small balls around the enclosed points removed. The physical flux on its whole fluid boundary is zero. Removable points have \(Q_j=0\). Thus each nonzero \(Q_j\) must share material with other sites balancing its charge. If a connected nonzero cell of \(V\) contains a smooth closed boundary enclosing nonzero total charge, it is wholly in every candidate's material. Indeed, if any point of the cell were native fluid, unique continuation off the finite sites and the first-contact argument would make the entire cell native fluid.

One can test a whole nonzero cell \(C\) even when the reporting sphere crosses its boundary. For a global continuation off finitely many sites, **if \(\int_{S_r\cap C}J(V)\cdot\nu\,dS\ne0\) on one test sphere avoiding the sites, then \(C\) is material for every candidate**. If \(C\) met fluid, it would lie entirely there as above. The whole physical nonzero chamber \(A\) containing it then satisfies \(A\setminus\{c_j\}=C\). Indeed removing finitely many points leaves \(A\) path connected, and on it the physical field coincides with \(V\). The current restricted to \(A\) and zero elsewhere is distributionally divergence free. For a bounded chamber its two zero-extended phases lie in \(H^1_0(A)\) as in the finite-list paper, and one tests their weak equations by a compactly supported multiplier times the other phase. The same local test is valid on an unbounded chamber by first localizing outside the support of the multiplier and using truncation near the zero boundary. Its flux on almost every centered sphere consequently vanishes. On an annulus missing the sites the cell-restricted current is continuous after zero extension, since \(V=0\) on its cell frontier and the analytic gradient is locally bounded. The flux is continuous in radius there, so it vanishes on every sphere there. This test can use individual cell fluxes that cancel in the full-sphere sum.

The flux computation needs only one sphere at positive radius. In a puncture-free annulus expand \(V=r^{-\nu}\sum_{\ell m}(A_{\ell m}J_{\ell+\nu}(kr)+B_{\ell m}Y_{\ell+\nu}(kr))Y_{\ell m}(\omega)\), with \(\nu=(n-2)/2\) and orthonormal spherical harmonics on the unit sphere. Angular orthogonality and the Bessel Wronskian give
\[
                     Q=\frac2\pi\sum_{\ell,m}\operatorname{Im}(\overline{A_{\ell m}}B_{\ell m}).
\]
The flux series converges absolutely by Cauchy–Schwarz applied to the coefficient sequences of \(V|_{S_r}\) and \(\partial_rV|_{S_r}\). This argument estimates the flux without summing separately the potentially divergent powers in the incoming and outgoing modal amplitudes.

One exact control shows that a zero total flux at infinity does not imply the separate balances. In three dimensions put \(k=1\), \(c_1=0\), \(c_2=\pi d\), and \(\Phi(x)=e^{i|x|}/(4\pi|x|)\). Take the synthetic field
\[
 V=e^{id\cdot x}+iA\Phi(x-c_1)+iB\Phi(x-c_2),\qquad
 A=2\pi,\quad B=2\pi(\sqrt2-1).
\]
Near a site write \(V=a/(4\pi r)+b+O(r)\), where the regular remainder has bounded radial derivative. Its limiting flux is \(\operatorname{Im}(\bar a b)\). The incident phases at the sites are \(1,-1\) and the intersite kernel \(-1/(4\pi^2)\) is real. Hence \(Q_1=-A+A^2/(4\pi)=-\pi\) and \(Q_2=B+B^2/(4\pi)=\pi\). The outer optical balance holds. Both small centered spheres have nonvanishing field, and each fails the local fluid test. This is an analytic check of the signs and independence of the tests. The [finite point-source obstruction](finite-point-source-exclusion.md) excludes such a synthetic pattern from the attainable data of a three-dimensional sound-soft solid.

Earlier [directional current cuts](../Schiffer_Ansh/scratchpad/current-cuts-and-phase-lifts.md) and [stream functions in zero-free chambers](zero-free-chamber-stream-and-flux.md) use the same conservation law. Here a nonzero period of the proposed continued field can reject an opening before the chamber or its interior material is known. The volume subtraction compares this period against every realization's zero physical flux on the same surfaces. No example of an attainable multi-site point-carried datum with an unbalanced individual site is established here, and the global singleton question remains open.
