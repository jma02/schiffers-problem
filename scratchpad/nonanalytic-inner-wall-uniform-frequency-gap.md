# One nonanalytic inner wall point can force a geometric gap at every frequency

Fix a bounded planar \(C^2\) Jordan solid \(D\). Take any compact \(C^2\) sound-soft solid \(K\Subset D^\circ\) with connected exterior. Suppose \(K,D\) have identical complex far fields for one traveling plane wave at \(k>0\). The field \(U_K\) then vanishes on \(\partial D\). Every \(C^2\) Jordan arc in the zeros of a nonzero real Helmholtz solution is analytic, so \(\partial D\) must be real analytic. This applies to any strict inner rival, including one with several material components. [Planar nodal-branch proof](zero-curves-and-the-two-candidate-case.md)

For a real-analytic \(D\) there is a geometric length \(\delta=\delta(D)>0\), common to all \(k>0\) and all incidences, with the following consequences. Write \(h_A(v)=\max_{x\in A}v\cdot x\) for the support function in unit direction \(v\).

* If \(p\in\partial K\) is a point where its wall germ is nonanalytic and \(p\cdot v=h_K(v)\), then \(h_D(v)-h_K(v)\ge\delta\). This applies to each nonanalytic point of a convex inner obstacle, even if it is its only such point. The outer obstacle can be nonconvex.
* If every open arc of \(\partial K\) contains a nonanalytic wall point, then \(\operatorname{dist}(K,\partial D)\ge\delta\). This does not require any supporting-plane condition or convexity.
* If \(K\) has any nonanalytic wall point, the closed core \(\{x\in D:\operatorname{dist}(x,\partial D)\ge\delta\}\) cannot lie wholly in \(K\).

These assertions concern unchanged obstacles and a single measurement. The scale is chosen from the outer geometry before specifying the wave or the inner obstacle. With even one supported nonanalytic mark they exclude a strict buried match throughout any frequency range where its shell has too few eigenvalues for a fixed cap of \(D\).

## A fixed continuation collar

Let \(U_D\) be the total field outside \(D\). In a fixed real cylinder about \(\partial D\times\{0\}\), \(V(x,y)=e^{ky}U_D(x)\) solves the Laplace equation on the exterior side of \(\partial D\times\mathbb R\) with zero Dirichlet trace there. Use finitely many analytic boundary charts and nested smaller patches. The local analytic Dirichlet estimate for this fixed operator, followed by Sobolev embedding with a fixed number of extra derivatives, gives
\[
        |\partial^\alpha V(P)|
          \le C^{|\alpha|+1}|\alpha|!\,\|V\|_{H^1(\text{larger exterior patch})}
\]
up to the boundary of the smaller patches. The constants in the derivative radius depend on the charts and the Laplace problem alone. The norm may depend arbitrarily on \(k\). This yields analytic extensions to fixed real balls at all points of \(\partial D\times\{0\}\). The exterior germs and their extensions agree on overlapping collar charts by uniqueness of analytic continuation. Equivalently smaller normal-coordinate boxes can be glued on their product overlaps with the exterior part. Restriction to \(y=0\) gives a single-valued analytic Helmholtz field throughout a uniform two-sided \(\delta\)-collar of \(\partial D\). Shrink \(\delta\) to be less than the tubular reach and the inradius of \(D\). This argument also works for arbitrary nonzero entire Helmholtz illuminations with nonzero total in the exterior. [Costabel, Dauge and Nicaise, Theorem 2.7.1(i) and estimate (2.68)](https://costabel.perso.math.cnrs.fr/publis/CoDaNi_Analytic_Part_I.pdf#page=104)

Throughout \(E_K\) in the exterior of \(D\), \(U_K=U_D\). This identity continues along every path in the intersection of \(E_K\) with the union of that exterior and the collar, starting outside \(D\). If such a path reaches the fluid side of a point \(p\in\partial K\) in the collar, the analytic continuation vanishes on the wall germ there by the Dirichlet trace. To see this precisely, the continuation agrees with \(U_K\) on the connected exterior half of a small wall chart at \(p\) once it agrees on an open subset of that half. A nontrivial real phase of the continuation forces the actual \(C^2\) wall germ to be analytic by the planar branch argument.

For the first assertion suppose \(h_D(v)-h_K(v)<\delta\). From a supported point \(p\) the whole half-line \(p+tv\), \(t>0\), is in \(E_K\). Each of its points inside \(D\) has distance to \(\partial D\) at most \(h_D(v)-v\cdot(p+tv)<\delta\), by following the same ray to its next exit. Thus the ray from infinity to \(p\) stays in the required common continuation region, even if a nonconvex outer wall is crossed several times. The wall germ at \(p\) would be analytic.

For the second assertion, let \(p\in\partial K,\ q\in\partial D\) minimize the separation. If their distance were less than \(\delta\), their open segment would be in \(E_K\) and in the collar, and it approaches \(q\) from inside \(D\). A small ball about \(q\) misses \(K\), providing the connection to the exterior. The resulting analytic arc through \(p\) contradicts the hypothesis. For the last assertion, if the core is a subset of \(K\), then the whole connected \(E_K\) lies in the outer exterior together with the open collar. A marked \(p\) might itself be on the inner edge of the collar. Choose \(\delta\) initially less than half the available continuation width, so every point of \(\partial K\) at distance \(\le\delta\) has an analytic neighborhood. Interior core points already belong to \(K^\circ\). The field continues to every wall point and forces analyticity.

## A quadratic spectral lower bound with one supported mark

At each appropriate supported point, the shell \(C=D^\circ\setminus K\) contains the whole cap
\[
       A(v,\delta)=\{x\in D^\circ:v\cdot x>h_D(v)-\delta\}.
\]
Dirichlet min–max gives \(N^<_C(t)\ge N^<_{A(v,\delta)}(t)\) for all \(t\), where \(N^<(t)\) counts strictly lower eigenvalues with multiplicity. Uniformly in \(v\), the caps contain a disk of radius \(r=r(D)>0\). Indeed, at a support point \(z\) of \(D\) take its uniform interior tangent disk and shrink concentrically along the radius ending at \(z\) to a tangent disk with diameter less than \(\delta\). The inward normal there is \(-v\). Thus \(N^<_C(k^2)\ge N^<_{B_r}(k^2)\) is an all-frequency spectral test for the original pair.

More precisely, if \(k_j\to\infty\) and the competing \(K_j\) and supported mark directions \(v_j\) vary, then
\[
        \liminf_{j\to\infty}\frac{N^<_{D^\circ\setminus K_j}(k_j^2)}{k_j^2}
            \ \ge\ \frac{1}{4\pi}\min_{v\in S^1}|A(v,\delta)|>0 .
\]
Take a subsequence realizing the limit inferior with \(v_j\to v_*\). For every \(0<\eta<\delta\), the fixed cap \(A(v_*,\delta-\eta)\) belongs to \(A(v_j,\delta)\) eventually by uniform continuity of the support function and boundedness of \(D\). Finite disjoint squares compactly contained in the smaller cap and the explicit Dirichlet square spectrum yield a lower Weyl coefficient equal to their total area divided by \(4\pi\). Exhaust the cap in measure and then let \(\eta\downarrow0\). Cap area varies continuously with \(v\) since a supporting offset line has area zero. If \(\partial K_j\) has no analytic arc, the shell instead contains the entire fixed inner collar of width \(\delta\); its area yields the corresponding lower coefficient.

## A real-analytic convex inner wall can also force the cap

The same conclusion applies to some fully real-analytic inner walls. Shrink the real collar width \(\delta\) once more. The Taylor estimates above give a fixed \(\rho(D)>0\) such that the continued total at every real point of this smaller collar is holomorphic on the complex bidisk of polyradius \(\rho\) in any orthonormal real coordinate frame about that point. Finitely many charts, a strictly smaller real collar and a fixed dimensional reduction of the radius ensure this also for frames varying with the point.

Let \(p\) be globally supported with normal \(v\), and use tangent and normal graph coordinates \((z,w)\) at \(p\). Suppose the inner wall graph \(w=f(z)\) has a complex continuation along a path from \(z=0\) to a finite endpoint \(z_*\) with the following properties. The whole graph along the path and its endpoint \((z_*,w_*)\) lie in the open bidisk of radius \(\rho\); \(f(z)\to w_*\) on approach; and the reached branch has no convergent Puiseux expansion at \(z_*\). The path may for instance be a segment with a one-sided slit-disk branch at its endpoint. Then \(h_D(v)-h_K(v)\ge\delta\) at any matching frequency, with the identical cap and eigenvalue bounds above.

Indeed under the opposite strict inequality the outward ray reaches \(p\) as before. The nonzero holomorphic outer total \(F(z,w)\) on this fixed bidisk satisfies \(F(z,f(z))=0\) near the real germ, and the identity persists along the path. At the endpoint divide its germ by its largest common power of \(z-z_*\). This leaves a germ whose restriction to \(z=z_*\) is not identically zero in \(w\) and vanishes at \(w_*\). Weierstrass preparation gives a monic local polynomial in \(w-w_*\) with coefficients holomorphic in \(z-z_*\). Every branch of its zero curve is given by a convergent Puiseux expansion after finite ramification; shrinking the neighborhood makes the distinct reduced branches disjoint over the punctured disk. This contradicts the reached branch. [Local analytic-curve test for continued sound-soft walls](../Schiffer_Ansh/scratchpad/analytic-outer-natural-boundary.md)

For an explicit class, apply the real-analytic vertical shear \((x,y)\mapsto(x,y+\eta g_\sigma(x))\) to a disk of radius \(R\) centered at \((0,0)\), where
\[
          g_\sigma(x)=(x^2+\sigma^2)\log(x^2+\sigma^2).
\]
Use any \(0<\sigma<\min(R/4,\rho/4)\) and nonzero \(\eta\) sufficiently small at fixed \(R,\sigma,\rho\). The resulting oval has positive curvature by \(C^2\) stability. Its upper point above \(x=0\) is globally supported with vertical normal since \(g_\sigma'(0)=0\). In the coordinates there its upper graph equals
\[
        f(z)=\sqrt{R^2-z^2}-R+\eta\{g_\sigma(z)-g_\sigma(0)\}.
\]
Along \(z=is\), \(0\le s<\sigma\), the square-root increment is at most \(\sigma^2/(2R)\); the other increment is bounded on the closed segment by continuity of \(t\log t\) at zero. Reducing \(|\eta|\) keeps the whole graph and its endpoint in the bidisk. At \(z=i\sigma\) the logarithm times its simple zero has infinite monodromy and admits no Puiseux expansion, while the square root is regular. Rigid motions preserve the test. One may add any sufficiently small real polynomial shear with zero derivative at the origin, including odd terms; the logarithmic obstruction persists. Thus a shallow support gap excludes genuinely real-analytic inner ovals at all frequencies, even for fixed outer shapes with nonconvex analytic walls. For fixed \(R,\sigma\) the inner ovals can be arbitrarily close in any prescribed finite \(C^j\) norm to the original disk.

The argument does not give a uniform width as the analytic outer geometry varies. Deeply buried competitors can still have enough shell modes. [Fixed-frequency clearance for arbitrary inner walls](../Schiffer_Ansh/scratchpad/nested-uniform-free-collar.md) · [High-frequency lower bound without an inner mark for positively curved outer walls](high-frequency-index-of-one-ambiguity-chamber.md)

## Higher dimensions under a geometric mark

For a fixed **real-analytic** outer \(D\subset\mathbb R^n\), the harmonic lift and the support-ray argument give a uniform cap exclusion in every \(n\ge2\) at any supported inner point where the wall cannot belong to the zero set of a nonzero real-analytic Helmholtz germ. An inner wall with no open analytic patch again stays outside the entire inner collar: a real quadrature vanishing on a wall patch has a regular point on the patch, since otherwise its full Cauchy data would vanish there. Local boundary uniqueness follows by zero extension across that patch, and at a regular point the analytic implicit function theorem makes the wall analytic. For one isolated mark one may for instance use a tangent graph whose restriction to an analytic base curve has no convergent one-sided Puiseux expansion. The marked-point lemma proves this test even if the restriction of the ambient equation to the chosen slice is identically zero. The single-point nonanalyticity criterion stated above without further conditions uses dimension two. The disk lower bound in the marked-point conclusion becomes a fixed \(n\)-ball lower bound, of order \(k^n\). [Marked-point and exceptional slice proofs](one-isolated-finite-regularity-mark.md)

There are also analytic inner examples in every dimension. Shear an \(n\)-ball vertically as above by \(\eta g_\sigma(x_1)\). At the top of the ball the remaining tangent coordinates \(x'=(x_2,\ldots,x_{n-1})\) can be fixed to small real values. If an outer continuation \(F(z_1,z',w)\) on the fixed polydisk were to contain the analytic wall, some such choice \(z'=x'\) gives a nonzero analytic germ in \((z_1,w)\), since otherwise holomorphic uniqueness would make \(F\) identically zero. In that slice the upper graph is \(\sqrt{R^2-|x'|^2-z_1^2}-R+\eta(g_\sigma(z_1)-g_\sigma(0))\). Both its small real seed and its continuation to \(i\sigma\) remain in the polydisk. The same logarithm contradicts the plane analytic curve test. Thus the all-frequency geometric cap gap and the fixed-ball spectral bound also hold for these strictly convex real-analytic inner bodies.
