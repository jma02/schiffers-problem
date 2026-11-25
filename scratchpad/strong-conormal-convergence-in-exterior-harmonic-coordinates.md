# Total variation convergence of planar sound-soft flux in harmonic coordinates

Let the closed Jordan hulls \(T_j\subset\overline B\) converge in Hausdorff distance to the closed unit disk \(\overline B\). Take piecewise \(C^2\) Lipschitz walls, and assume their Dirichlet total fields \(U_j\) have integrable exterior conormals \(q_j\) giving the boundary term in Green's identity. Orient the normal from the hull into the exterior. Suppose \(k_j\to k\) and the zero extensions of \(U_j\) converge strongly in \(L^2\) on a fixed larger disk to the zero extension of the disk field \(U\). Denote the normalized exterior conformal maps onto the physical exteriors by \(f_j\), and their inverses by \(g_j\). Then the complex measures on the angular circle satisfy
\[
 \big\|(g_j)_*(q_j\,ds)-q_B(e^{it})\,dt\big\|_{\rm TV}\longrightarrow0 .
\]
This strengthens the fixed-test [harmonic-measure convergence argument](../Schiffer_Ansh/scratchpad/hausdorff-harmonic-signs.md).

For smooth angular data \(h\) of sup norm at most one let \(b_j^h=P[h]\circ g_j\), where \(P\) is bounded Poisson extension to the exterior disk, and write \(b^h=P[h]\). The maximum principle gives \(|b_j^h|,|b^h|\le1\). On every fixed compact subset of \(\mathbb R^2\setminus\overline B\), kernel convergence gives \(g_j\to {\rm id}\) in \(C^1\). The exterior Poisson kernel \((|z|^2-1)/(2\pi |z-e^{it}|^2)\) and its first spatial derivatives are smooth there uniformly in \(t\). Consequently \(b_j^h-b^h\to0\) in \(C^1\) on that compact, uniformly over all these data \(h\).

Choose an intermediate observation circle \(S\) enclosing \(\overline B\). Interior Helmholtz estimates give \(U_j\to U\) in \(C^1(S)\) from the assumed local \(L^2\) convergence and \(k_j\to k\). Green's identity gives
\[
 \int_{\partial T_j}h(g_j)q_j\,ds
 =\int_S(b_j^h\partial_rU_j-U_j\partial_rb_j^h)\,ds
 +k_j^2\int_{\mathrm{int}(S)\setminus T_j} b_j^h U_j\,dx.
\]
The circle terms converge uniformly over \(h\). In the volume term extend each test by zero into its solid. Replacing \(U_j\) by the extended \(U\) costs at most \(|\mathrm{int}(S)|^{1/2}\|U_j-U\|_2\). For the term involving \(U\), the integral of \(|(b_j^h-b^h)U|\) over \(B_{1+\delta}\) is bounded by \(2\int_{1<|x|<1+\delta}|U|\). On the remaining compact annulus it tends to zero uniformly in \(h\). Sending \(\delta\downarrow0\) proves uniform convergence of the entire boundary pairing. Smooth complex tests are uniformly dense in continuous tests, so this proves the stated complex measure norm convergence.

For rectifiable Jordan walls the conformal angular parametrization is absolutely continuous and the pushed measure has density \(a_j(t)=q_j(f_j(e^{it}))|\partial_t f_j(e^{it})|\) almost everywhere. The speed is positive almost everywhere, in particular on each open smooth regular arc. Thus \(a_j\to q_B\) in \(L^1(dt)\). On a single subsequence the projective directions \([a_j(t)]\in\mathbb{RP}^1\) converge to \([q_B(e^{it})]\) for almost every \(t\) where the latter is defined. Every finite cyclic partition through nonzero points of the continuous disk conormal can be approximated in cyclic order by such good points. If the projective variation of each hull flux is bounded by \(M\), passing to the limit in the sum of circle distances gives the same bound on every such disk partition. This argument permits both zeros of the individual hull fluxes and arbitrarily nonuniform conformal speeds.
