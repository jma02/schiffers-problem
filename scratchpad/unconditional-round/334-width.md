# A thin true obstacle forces width or nonconvexity in every rival

Let \(D,K\) be distinct compact regular-closed planar sound-soft solids with connected exteriors, using the variational Dirichlet condition. Write \(w(M)\) for the minimum **full** width of a closed strip containing \(M\). Suppose one prescribed traveling plane at \(k>0\) gives the same full complex far field for both solids. No bound on length, position, number of components or wall smoothness is imposed.

* **Width of every rival.** Necessarily \(k[w(D)+w(K)]>\pi\). In particular one plane distinguishes every two solids of full width at most \(\pi/(2k)\), even if their containing strips have different orientations and unrelated centers.
* **Unrestricted rival for a thin native.** Suppose \(D\) fits in a specified strip \(S\) of width \(w\), \(0<kw<\pi\). Every rival which fails to contain \(D\) must satisfy
  \[
  k^2|(\operatorname{conv}K\setminus K)\setminus S|
     \ \ge\ \frac{12\pi}{e}
       \sup_{1<s<\pi/(kw)}(1-s^{-2})\cos^2(skw/2)>0.                \tag{1}
  \]
  In particular every **convex** matching rival must contain \(D\), even at \(kw=\pi\). This applies to a nonconvex or disconnected true obstacle. The lower bound concerns the rival's missing material on the far side of either supporting line collectively. Measuring the area of the whole convex hull can overestimate that missing material.
* **Relative orientation.** Let two covering strips have widths \(w_1,w_2\) and let \(\theta\in(0,\pi/2]\) be the acute or right angle between their unoriented normals. The pair is distinguished whenever \(\gamma_i=kw_i/\pi\le1\) and
  \[
                     (1-\gamma_1^2)(1-\gamma_2^2)\ \ge\ \cos^2\theta .
                                                                    \tag{2}
  \]
  Thus perpendicular strips can each have full width \(\pi/k\) at arbitrary length. For equal widths use the better of the first test and \(kw\le\pi\sqrt{1-\cos\theta}\).

The width sum is necessary for a single measured column without prescribing the rival's geometry. Equation (1) leaves open an arbitrarily large convex rival **containing** the true solid. The earlier thin-screen theorem identifies connected natives in a sufficiently thin tube of fixed finite length against all rivals; its width depends on that length. A separate result treats perforated screens under a local capacity condition. Here the constants are explicit and independent of both lengths. [Thin planar screens](../../Schiffer_Ansh/scratchpad/soft-thin-planar-screens.md) · [Perforated screens](../../Schiffer_Ansh/scratchpad/capacitary-perforated-plates.md) · [Earlier exterior-pocket estimate](234-alternate-pockets.md)

## Which side carries the discrepancy

Let \(G\) be the unbounded component of \(E_D\cap E_K\), where \(E_M=\mathbb R^2\setminus M\). If \(D\not\subset K\), regular closedness gives an open ball in \(D^\circ\setminus K\). It lies in a nonempty bounded connected component \(C\) of \(E_K\setminus\overline G\). The total field native to \(K\) on this component supplies two independent real Dirichlet eigenfunctions at \(k^2\). Its real ground state is a third mode, strictly below \(k^2\), by simplicity on a connected open set. Restriction and zero extension at arbitrary walls follow from the variational discrepancy argument. Interchanging the obstacles if necessary always produces one such bounded component. [Variational projection and independence](312-rough-recovery.md) · [Discrepancies for arbitrary compact solids](../finite-waves-for-arbitrary-regular-closed-solids.md)

If \(D\subset S\), then \(C\setminus S\subset\operatorname{conv}K\setminus K\) for this choice of owner. Indeed from any point outside both \(S\) and \(\operatorname{conv}K\), the line parallel to \(S\) misses \(D\). Its intersection with the convex hull is an interval, so one ray from the point on that line also misses \(K\) and goes to infinity. The point is in \(G\). This proves the inclusion; no connectivity assumption on \(D\cup K\) is needed. In particular for convex \(K\) this chamber would be contained in \(S\), which is impossible if \(kw\le\pi\) by the transverse Dirichlet inequality and the strictly lower ground state. Thus a convex rival can only enclose the true obstacle in this range.

## The amount of a pocket outside a strip

In coordinates normal to \(S\) take its interval to be \([-w/2,w/2]\). For \(k<q<\pi/w\) set \(b=q\tan(qw/2)\) and \(T=q^2+b^2=q^2\sec^2(qw/2)\). The one-dimensional potential \(T1_{\{|y|>w/2\}}\) has a positive ground state at \(q^2\). Its profile is \(\cos(qy)\) inside the interval and \(\cos(qw/2)e^{-b(|y|-w/2)}\) outside. The value and first derivative match. Substituting \(v=\phi(v/\phi)\) against this positive solution and integrating by parts gives
\[
     \int |v'|^2 + T\int_{|y|>w/2}|v|^2\ \ge\ q^2\int |v|^2
\]
first for compact smooth \(v\) and then by density. Slice the zero extension of a unit \(L^2\) chamber mode of energy at most \(k^2\) along this axis. Its mass outside \(S\) is therefore at least \((q^2-k^2)/T\).

Sum this estimate for an orthonormal ground state and two orthonormal threshold modes on \(C\). Their total pointwise squared amplitude is bounded by the diagonal of the entire low Dirichlet spectral projector, hence by \(e^{tk^2}(4\pi t)^{-1}\) for every \(t>0\), by domination of the killed heat kernel by the free heat kernel. Take \(t=k^{-2}\) and use \(C\setminus S\subset(\operatorname{conv}K\setminus K)\setminus S\). This yields (1) with \(s=q/k\). For example, \(kw\le\pi/2\) and \(s=4/3\) give \(k^2|(\operatorname{conv}K\setminus K)\setminus S|\ge21\pi/(16e)\). The optimized right side tends to \(12\pi/e\) as \(kw\downarrow0\), by first fixing \(s>1\) and then letting \(s\to\infty\). The estimate makes no assumption on the absolute amplitude of the physical field inside the pocket. [Spectral projector estimate used on observed caps](310-opposite-caps.md)

## Two independently positioned strips

Take covering strips \(S_1,S_2\) with widths \(w_1,w_2\) and unit normals \(n_1,n_2\), with \(n_1\cdot n_2\ge0\). Every component of the complement of their union is unbounded: for nonparallel normals it is an open intersection of two exterior half-planes, and in the parallel case it is a half-plane or an infinite strip. Therefore the discrepancy \(C\) is contained in \(S_1\cup S_2\).

For nonparallel normals let \(e_+,e_-\) be the normalized sum and difference of the normals. They are orthogonal. Each line parallel to \(e_+\) meets the union in intervals of **total** length at most \((w_1+w_2)/\cos(\theta/2)\); the bound for \(e_-\) is \((w_1+w_2)/\sin(\theta/2)\). The Dirichlet interval inequality, applied to every connected interval of a slice, gives for any chamber trial \(u\)
\[
 \|\partial_{e_+}u\|_2^2\ge
    \frac{\pi^2\cos^2(\theta/2)}{(w_1+w_2)^2}\|u\|_2^2,\qquad
 \|\partial_{e_-}u\|_2^2\ge
    \frac{\pi^2\sin^2(\theta/2)}{(w_1+w_2)^2}\|u\|_2^2 .
\]
Use zero extension of \(H^1_0(C)\) trials. Adding both bounds and using the ground state yields \(k(w_1+w_2)>\pi\). For parallel strips, slicing along their common normal gives this directly. Minimizing independently over the two strip orientations proves the first assertion. In any spatial dimension the same proof works in the plane spanned by the two normals, discarding the other nonnegative derivative terms.

The sum threshold cannot be increased in a test that only counts modes in the filled union of the two strip enclosures. For any \(k(w_1+w_2)>\pi\), take parallel strips with a small positive overlap \(\delta\) and \(k(w_1+w_2-\delta)>\pi\). The union contains rectangles of transverse size \(w_1+w_2-\delta\) and arbitrarily large length. The first three longitudinal sine modes with transverse index one have Rayleigh quotients strictly below \(k^2\) for large enough length. This is a limit of the spectral comparison, with no collision asserted for such rectangles.

## The cross at a specified angle

For nonparallel strips translate their center-line intersection to the origin. The coordinates \((s,t)=(n_1\cdot x,n_2\cdot x)\) turn their union into the right-angle cross \(\{|s|<w_1/2\}\cup\{|t|<w_2/2\}\), up to boundary. The Jacobian is constant. The kinetic form matrix in the new coordinates is \(\bigl(\begin{smallmatrix}1&\cos\theta\\\cos\theta&1\end{smallmatrix}\bigr)\), which under (2) dominates \(\operatorname{diag}(\gamma_1^2,\gamma_2^2)\). Enlarge the form domain for this latter anisotropic operator by putting Neumann cuts on the four edges of the central rectangle. Each arm has Dirichlet transverse threshold \(k^2\); the central Neumann rectangle has just its constant mode strictly below \(k^2\), as its two first coordinate energies both equal \(k^2\). Thus the Dirichlet operator of the original cross has spectral projection of dimension at most one strictly below \(k^2\).

This argument includes equality in (2). If a bounded discrepancy supplied three nonpositive trials for the form shifted by \(k^2\), a nonzero combination could be taken orthogonal to its entire strictly lower spectral subspace. The spectral theorem forces that combination to be a threshold eigenfunction of the full cross. It has compact support because all the trials are supported on the bounded discrepancy. On the connected open cross unique continuation forces it to vanish, a contradiction. The closed-strip confinement suffices here: the zero-extended trial is \(H^1\) on the plane and vanishes off the closed cross, hence belongs to the Dirichlet form domain on its Lipschitz interior. Related crossed-strip spectra are studied in the quantum-waveguide literature. The bounds used here follow directly from slicing and Neumann bracketing. [Plane waveguides with corners, Section 1](https://perso.univ-rennes1.fr/monique.dauge/publis/DaRay12.pdf)
