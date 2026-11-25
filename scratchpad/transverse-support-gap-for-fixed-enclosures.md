# A transverse support gap separates fixed sound-soft obstacles at high frequency

In dimensions two and three, fix a bounded Lipschitz star-shaped sound-soft obstacle \(K\), or a smooth one with nontrapping exterior. Let \(D\) be any fixed bounded \(C^1\) sound-soft obstacle with \(K\Subset D^\circ\). Assume the obstacle exteriors are connected. Then there is a finite \(k_0(K,D)\) such that every real incident direction distinguishes this pair for all \(k\ge k_0(K,D)\), using one full complex far-field pattern. The entire set of matching pairs of positive frequency and incident direction is finite. The outer obstacle can be nonconvex, have trapped rays, and have no symmetry.

More generally the high-frequency conclusion holds in any dimension \(n\ge2\) for fixed smooth \(D\) if the physical conormal \(q_K=\partial_{\nu_K}U_K\) obeys \(\|q_K\|_{L^2(\partial K)}\le C(1+k)^M\) uniformly in direction. Only a smooth patch on \(D\) is needed for a particular transverse supporting direction. In dimensions two and three, the exterior Dirichlet-to-Neumann bound applied to the scattered trace \(-e^{ikd\cdot x}\) gives \(\|q_K\|_2=O(k)\) for the stated Lipschitz star-shaped and smooth nontrapping classes. The argument below needs only a \(C^2\) patch with that bound. [Baskin, Spence and Wunsch, Theorem 1.4](https://epubs.siam.org/doi/10.1137/15M102530X)

## Directional statement without nesting

Let \(d_*\) be a real unit incidence. Write \(h_E(e)=\max_{x\in E} e\cdot x\) for the support height in a unit direction \(e\). Suppose that for some \(e\perp d_*\),

\[
                      h_D(e)>h_K(e),
\]

and at least one maximizing point \(z_0\) of \(D\) in direction \(e\) has the stated smoothness. Then there is a neighborhood of \(d_*\) and a finite frequency threshold such that no direction in that neighborhood can give a match above the threshold. Here the rest of \(D\) is unrestricted within the admissible obstacle class. In particular, if both fixed obstacles have the conormal bound and smoothness required of both roles, a limit of directions of any high-frequency matching sequence must give identical orthogonal projections of their convex hulls onto \(d_*^\perp\).

At \(z_0\) the exterior normal is \(e\), and \(d_*\) is tangent. Set \(g=h_D(e)-h_K(e)>0\). A small boundary patch \(z(u)\), \(u\in\mathbb R^{n-1}\), around \(z_0\) lies in \(e\cdot x>h_K(e)+g/2\) and its exterior side lies in the unbounded common exterior. Indeed locally it is an upper graph over \(e^\perp\); on a smaller patch the positive \(e\)-rays first lie above this graph and then exceed \(h_D(e)\). They stay above \(h_K(e)\) throughout. Under a match exterior uniqueness gives the zero trace of \(U_K\) on this patch. Choose chart coordinates with \(\partial_{u_1}z(0)=d_*\).

The physical field in the exterior of \(K\) is

\[
 U_K(z)=e^{ikd\cdot z}-\int_{\partial K}\Phi_k^+(z-y)q_K(y)\,dS_y .
\]

For \(y\in\partial K\) the direction \(v=(z_0-y)/|z_0-y|\) has \(e\cdot v\ge g/\max_{y\in K}|z_0-y|>0\). It follows that \(d_*\cdot v-1\) is uniformly strictly negative. For the oscillatory phase \(\phi_{y,d}(u)=|z(u)-y|-d\cdot z(u)\), this is precisely \(\partial_{u_1}\phi_{y,d_*}(0)\). Compactness gives \(\partial_{u_1}\phi_{y,d}(u)\le-c<0\) on a smaller fixed patch for all \(y\in\partial K\) and all \(d\) in a fixed neighborhood of \(d_*\).

Multiply the zero trace by \(f(u)e^{-ikd\cdot z(u)}\) and integrate in the chart, where \(f\) is a fixed smooth compactly supported nonnegative bump of integral one. The contribution of the incident wave is exactly one. On the compact separated ranges of \(r=|z(u)-y|\), the scaled kernel \(k^{-(n-3)/2} e^{-ikr}\Phi_k^+(r)\) is bounded together with every fixed number of \(r\)-derivatives and converges smoothly as \(k\to\infty\). These facts follow from the fixed-order outgoing Hankel expansion, or directly from the three-dimensional kernel. Thus for a smooth patch repeated integration by parts in \(u_1\) gives

\[
 \left|\int f(u)\Phi_k^+(z(u)-y)e^{-ikd\cdot z(u)}\,du\right|
       \le C_N k^{(n-3)/2-N}
\]

uniformly in \(y,d\). With \(N>M+(n-3)/2\), the whole layer integral tends to zero, contradicting its required value one.

For a \(C^2\) patch the integral on the left is still \(k^{(n-3)/2}o(k^{-1})\) uniformly in \(y,d\). In fact one integration by parts produces \(k^{-1}\) times the Fourier integral of a continuous compactly supported amplitude. Change variable from \(u_1\) to \(\phi_{y,d}(u)\), keeping all other variables. The Jacobian stays uniformly away from zero. The transformed amplitudes, extended by zero past their compact supports, form a precompact set in \(L^1\) by continuous parameter dependence, including convergence of the scaled kernels as \(k\to\infty\). The Riemann–Lebesgue lemma is uniform on this compact set by a finite-net argument. Since \(\|q_K\|_1=O(k)\), this proves the contradiction in both dimensions two and three.

In the plane a direct estimate already works for \(C^{1,\alpha}\) patches with \(\alpha>1/2\). Change the boundary coordinate to \(v=\phi_{y,d}(u)\) before integrating. After factoring out the kernel scale \(k^{-1/2}\), the amplitudes have fixed compact supports and uniformly bounded \(C^{0,\alpha}\) norms. Translating by \(\pi/k\) reverses the Fourier phase, giving a Fourier integral bounded by half the \(L^1\) difference of the translated amplitudes, which is \(O(k^{-\alpha})\). With the physical conormal bound \(O(k)\) the layer test is \(O(k^{1/2-\alpha})\).

For **fixed** obstacles a \(C^1\) patch suffices in every dimension with any polynomial conormal bound. If the pair ever matches, choose one such wave at any frequency. A nontrivial real quadrature of its field is real analytic near the accessible patch and vanishes there. Its gradient is nonzero somewhere in every relatively open subpatch. Otherwise both its trace and gradient vanish on an entire subpatch. Extending this quadrature from one side of the chart by zero across it then gives a weak solution of the same Helmholtz equation on a ball by Green's formula, since the two traces of the Cauchy data are zero. Analytic continuation from the zero side forces vanishing on an open set of the exterior of \(K\), a contradiction. At a point of nonzero gradient the implicit function theorem identifies an open analytic piece of the wall. Continuity of the original \(C^1\) tangent planes keeps the nonstationary derivative bound on the chosen smaller patch. Apply the smooth test on this one fixed analytic piece for *every later wave*. The argument requires no uniform analytic continuation estimates across a family of changing obstacles.

For a compact smooth family of pairs of walls with uniform polynomial conormal bounds, one has a uniform high-frequency conclusion whenever every limiting pair and limiting direction has a transverse support discrepancy in the available order. In convergent local charts one can retain the same bump, positive derivative lower bound, support separation, and accessibility as for the limiting pair. Thus the differentiated kernel bounds and integrations by parts above are uniform along a hypothetical matching sequence. The \(C^2\) and planar \(C^{1,\alpha}\) direct tests likewise apply to compact families in their indicated norms when the physical conormal is uniformly \(O(k)\). The argument through a single fixed analytic patch only gives the fixed-pair result.

## Finiteness for prescribed nested obstacles

If \(K\Subset D^\circ\), then \(K+\delta\overline B\subset D\) for some \(\delta>0\). Hence \(h_D(e)-h_K(e)\ge\delta\) for every normal \(e\). For each \(d_*\), take any \(e\perp d_*\); a finite covering of the sphere by the direction neighborhoods above gives one \(k_0(K,D)\) valid for all directions.

At any matching frequency the restriction of the total field to \(D^\circ\setminus K\) is a nonzero Dirichlet eigenfunction of eigenvalue \(k^2\). The restrictions associated with distinct matching directions are linearly independent. A relation on the shell would extend through the connected exterior of \(K\) by unique continuation. The corresponding combination of distinct incident plane waves would then be outgoing. Its mean square on expanding balls tends to the sum of the squared coefficients; an outgoing field of this kind has vanishing volume-averaged mean square. Thus all coefficients vanish. The total number of matching \((k,d)\) is at most the shell Dirichlet counting function below \(k_0^2\), including multiplicities. The threshold here depends on the fixed geometry. [Earlier uniform-in-rival result for convex inner walls](homothetic-single-wave-all-frequencies.md) · [Independent reflected-ray proof for convex enclosures](curved-reflected-ray-at-a-fixed-enclosure.md)
