# A wavelength-scale separation for convex sound-soft candidates

Let \(j=j_{0,1}=2.4048255\ldots\), the first positive zero of the ordinary Bessel function \(J_0\). All far fields below use the same one prescribed plane wave, with wavenumber \(k>0\), in \(\mathbb R^N\), \(N\ge2\). Let \(K\) be a bounded open convex obstacle with \(C^2\) boundary. Define \(K_h=\{x:\operatorname{dist}(x,\overline K)<h\}\) for \(h>0\).

**One-sided theorem.** If an admissible rival \(D\) is contained in \(\overline{K_h}\), \(kh\le j\), and the two Dirichlet far fields agree, then \(D\subseteq K\). In particular, two distinct **convex** equal-data candidates must have Hausdorff distance between their closures strictly greater than \(j/k\). This includes pairs that intersect transversely. There is no bound on the candidates' length, area or volume. For nested pairs it suffices for the inner candidate to be convex.

There is a refinement if the maximum principal curvature \(\kappa_*\) of the convex reference is known. Set \(b=1/\kappa_*\). Replace the condition \(kh\le j\) by \(k^2\le\lambda_1(A_{b,b+h})\), the first Dirichlet eigenvalue of the **planar circular annulus** with those radii. This bound tends to \(\pi^2/h^2\) as \(b/h\) increases.

## Experiment 1. Estimate the spectrum of an outer layer

For any \(C^2\) convex \(K\) the exterior coordinates \((p,t)\mapsto p+t\nu(p)\), \(p\in\partial K,\ t>0\), are globally one-to-one and onto the exterior. Each exterior point has a unique closest point on the closed convex body. The outer normal ray from any boundary point has that point as its projection. The curvature convention is that the principal curvatures \(\kappa_i\) of a convex surface are nonnegative. In principal directions the coordinate differential has factors \(1+\kappa_i t\), hence the volume Jacobian is \(J(p,t)=\prod_{i=1}^{N-1}(1+\kappa_i t)\).

For a smooth test compactly supported in \(K_h\setminus\overline K\), fix \(p\), denote its normal restriction by \(v(t)\), and set \(w=\sqrt J\,v\). Integration by parts in \(t\) gives
\[
\int_0^h |v'|^2J\,dt=\int_0^h (|w'|^2+V|w|^2)\,dt,\qquad
V=\tfrac14\left(\sum_i c_i\right)^2-\tfrac12\sum_i c_i^2,
\quad c_i=\frac{\kappa_i}{1+\kappa_i t}.
\]
For any numbers \(a_i\in[0,1]\) the minimum of \((\sum a_i)^2-2\sum a_i^2\) is at least \(-1\). Indeed the expression is concave in each coordinate separately, so a minimum occurs at a vertex. If exactly \(m\) coordinates equal one, its value is \(m(m-2)\). Applying this to \(a_i=t c_i\) gives \(V\ge-1/(4t^2)\).

The positive function \(\psi(t)=\sqrt t\,J_0(jt/h)\), \(0<t<h\), solves \(-\psi''-\psi/(4t^2)=(j/h)^2\psi\), by the Bessel equation. Writing \(w=\psi(w/\psi)\) and integrating by parts gives
\[
\int_0^h\left(|w'|^2-\frac{|w|^2}{4t^2}-\frac{j^2}{h^2}|w|^2\right)\,dt
=\int_0^h\psi^2|(w/\psi)'|^2\,dt\ge0 .
\]
The tests here vanish near both endpoints, so the critical coefficient at zero gives no boundary term. Integrate in \(p\), use \(|\nabla v|\ge|\partial_t v|\), and pass by density to all \(H^1_0\) tests in the layer. This proves \(\lambda_1(K_h\setminus\overline K)\ge j^2/h^2\). [Bessel equation](https://dlmf.nist.gov/10.2.E1)

For the curvature refinement, apply the vertex inequality to \(a_i=(t+b)c_i\). These lie in \([0,1]\) since \(\kappa_i\le 1/b\). Now \(V\ge-1/[4(t+b)^2]\). The first Dirichlet eigenvalue of \(-d^2/dt^2-1/[4(t+b)^2]\) on \((0,h)\) is precisely \(\lambda_1(A_{b,b+h})\). Its positive annulus ground state is radial by rotation invariance and simplicity, and conjugation by \(\sqrt{t+b}\) gives this one-dimensional operator. Poincaré's interval inequality and the bound on the potential bracket this eigenvalue between \(\pi^2/h^2-1/(4b^2)\) and \(\pi^2/h^2\).

**What worked.** The ray estimate uses only one normal derivative. The vertex inequality accounts for all principal curvatures and picks the same two-dimensional Bessel constant in every dimension.

**Where it stops.** Negative curvature and loss of unique nearest-point projection prevent the use of this global coordinate calculation for an arbitrary nonconvex inner wall.

## Experiment 2. Apply the estimate to a single-wave disagreement

Write \(E_K=\mathbb R^N\setminus\overline K\) and \(G\) for the unbounded common exterior of \(K,D\). The exterior of \(\overline{K_h}\) is connected, so it is contained in \(G\). If \(D\) protrudes outside \(K\), then \(D\cap E_K\) contains an open ball. A connected component \(C\) of \(E_K\setminus\overline G\) meeting this ball is a nonempty bounded open set in \(K_h\setminus\overline K\). At boundary points of \(C\) in \(E_K\) the true field \(u_K\) vanishes by equality in \(G\) and the Dirichlet trace of \(D\). At the remaining boundary points it vanishes on the wall of \(K\). Its real and imaginary parts are in \(H^1_0(C)\) by compactly supported truncations; both solve the eigenvalue equation at \(k^2\). They are linearly independent, since a real combination vanishing on \(C\) would vanish by unique continuation throughout \(E_K\), contrary to the traveling plane wave at infinity. The positive ground state on connected \(C\) is simple, so \(\lambda_1(C)<k^2\). [Discrepancy argument](phase.md)

On the other hand domain monotonicity and Experiment 1 give \(\lambda_1(C)\ge j^2/h^2\). This contradiction proves inclusion, also at \(kh=j\); the curvature-dependent version follows in the same way. For two convex candidates at Hausdorff distance \(\le j/k\) apply the result in both orders. In the special case of a true ball in three dimensions all the principal curvatures are equal and \(V=0\) identically, so the analogous inclusion holds up to \(kh=\pi\). That improvement uses the sphere's equal curvatures.

**What worked.** The layer contains every possible discrepancy from the reference exterior, including a pocket of the joint exterior. No regularity of the discrepancy boundary or convexity of its rival is required for this direction of inclusion.

**Where it stops.** The argument permits a rival wholly inside a convex reference. To reverse inclusion by this test, the other candidate must itself provide a suitable exterior layer.

## Experiment 3. Test sharpness of the layer estimate

Take planar concentric disks with a very small inner radius \(\epsilon\) and fixed layer width \(h\). Their layer is the annulus \(A_{\epsilon,\epsilon+h}\), whose first eigenvalue tends to \(j^2/h^2\) as \(\epsilon\downarrow0\). For an elementary upper bound, take a smooth compactly supported test in the radius-\(h\) disk and multiply by a cutoff rising from zero to one linearly in \(\log r\) on \((\epsilon,\sqrt\epsilon)\). The gradient of the cutoff costs \(O(1/|\log\epsilon|)\) in squared \(L^2\) norm. The resulting Rayleigh quotients approach the uncut one, and such tests approximate the disk ground state. The universal lower bound was proved in Experiment 1.

In dimensions \(N\ge3\) even the third eigenvalue of convex layers can approach this same number. Write \((y,z)\in\mathbb R^2\times\mathbb R^{N-2}\) and use the smooth compact convex body
\[
K=\left\{|y|^2/\epsilon^2+\eta(|z|^2/L^2)<1\right\}.
\]
Here \(\eta(s)=0\) for \(s\le1\), \(\eta\) is smooth, convex, increasing for \(s>1\) and unbounded. For example take a twice-integrated smooth function equal to zero on \(s\le1\) and equal to \(\exp[-1/(s-1)]\) above 1. The level surface is regular. On \(|z|<L\) the parallel layer contains the product of \(A_{\epsilon,\epsilon+h}\) with this \((N-2)\)-ball: radial projection to \(|y|=\epsilon\) realizes the true distance. Use an annulus ground state times three mutually disjoint long-scale smooth bumps in \(z\), each with gradient-to-mass quotient \(O(L^{-2})\). The min–max principle then gives \(\lambda_3\le\lambda_1(A_{\epsilon,\epsilon+h})+O(L^{-2})\). Send \(L\to\infty\) and then \(\epsilon\downarrow0\). [Deterministic annulus root calculation](range_test.py)

**What worked.** The test realizes the weakest effective curvature geometry: one sharply bent transverse direction and long flat directions. Thus a larger universal threshold in \(N\ge3\) cannot follow solely from the multiplicity-two eigenvalue test in the enclosing layer.

**Where it stops.** These are enclosing-layer spectra. The construction exhibits no scattering pair with identical single-wave data.

## Experiment 4. Bound the packing of convex candidates

The separation theorem gives an independent finite ambiguity bound. All candidates for a fixed physical datum lie in some common ball \(B_R\), by the true field's decay and the outermost-point argument. Set \(\delta=j/k\); the support functions \(s_K(\theta)=\max_{\overline K} x\cdot\theta\) are \(R\)-Lipschitz on the unit sphere in Euclidean distance. Choose \(\epsilon=\min(1,\delta/(4R))\), take a finite \(\epsilon\)-net of the sphere, and quantize each support value at the net points in bins of width \(\delta/2\), starting at \(-R\). Candidates sharing a list have sup-norm support-function distance at most \(2R\epsilon+\delta/2\le\delta\). For compact convex sets that sup distance equals the Hausdorff distance, by separation by support planes and the identity \(s_{\overline K+\overline B_\delta}=s_K+\delta\). Thus each bin list represents at most one candidate.

A maximal \(\epsilon\)-separated net has at most \(N\omega_N /[\omega_{N-1}(\epsilon/4)^{N-1}]\) points. Indeed its disjoint caps of chord radius \(\epsilon/2\) project onto tangent-plane disks containing radius \(\epsilon/4\), and their surface area is at least the area of each such disk. At each net point there are at most \(1+\lfloor4R/\delta\rfloor\) bins. This bounds the candidate count by the latter number raised to the net cardinality, uniformly over all convex candidates in the measuring ball.

**What worked.** The packing uses only support values accessible as geometric descriptors of the candidates. At large \(kR\) the logarithm of this bound grows at most as \(O_N((kR)^{N-1}\log(kR))\).

**Where it stops.** The data need not specify which bin list corresponds to the true obstacle. Far-field equality at a single incidence still allows this test to leave more than one well-separated convex candidate.
