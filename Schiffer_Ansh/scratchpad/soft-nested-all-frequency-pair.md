# A fixed nested pair with a smooth-wave collision and separation by every single plane wave at every frequency

## 1. The pair

Given any target \(k_*>0\), there exist two strictly nested strictly convex analytic planar sound-soft obstacles \(K,D\), each with trivial Euclidean symmetry group, such that

- every traveling plane wave at every positive frequency distinguishes \(K\) from \(D\);
- at \(k_*\), a nonzero Herglotz wave with a smooth angular density produces identical complete far fields for \(K\) and \(D\);
- the Dirichlet shell \(D\setminus\bar K\) has \(k_*^2\) as a double eigenvalue and every other eigenvalue is simple.

The shape of the inner obstacle may be any prescribed smooth star-shaped Jordan domain \(K_*\) containing the origin, up to a translation and a sufficiently small dilation selected below. In particular one may prescribe a strictly convex nonsymmetric analytic shape for it. The outer obstacle is also nonsymmetric. We construct a specific family and select its scale by avoiding isolated zeros of countably many analytic functions. No probability or generic uniqueness assumption enters.

Start from the nonsymmetric analytic strictly convex planar free chamber \(D_0\) in Sections 2–6 of soft-entire-chamber-doublet.md, rescaled to \(k_*\). Its spectrum is simple except for the double eigenvalue \(k_*^2\), and a nonzero real entire smooth-density Herglotz eigenmode \(v_0\) is known. We use a further fact from that construction: the chamber is the nearly circular branch of the zero set of a real Herglotz family with an explicit parameter \(\eta\) changing the companion eigenvalue transversely. Its two simple nodal saddles on the wall can be held at critical value zero by independent smooth-density Herglotz controls \(b_0,b_1\). Namely the determinant of their two value evaluations was nonzero at the disk, from \(J_0(q)J_3(q)\ne0\), and the transverse derivative of the companion in \(\eta\) was nonzero there by the Hadamard calculation. Both persist at the sufficiently small nonsymmetric all-frequency member selected in that note. Fix its other parameters. Translate and recenter the three controls so the reference solution corresponds to \(\eta=b_0=b_1=0\). All fields under consideration are finite linear combinations of four fixed real Herglotz waves, the given \(v_0\), its \(\eta\) variation and the two corrections. Their angular densities are smooth by the faster-than-factorial decay of the series used for \(v_0\).

Choose \(c\in D_0\) and remove \(K_t=c+tK_*\) for small \(t>0\). Replace each of the four entire real Herglotz waves \(I\) by the real field \(\Re U_{K_t}^{I}\) obtained by adding its physical outgoing Dirichlet scattered field. They vanish on the new inner boundary, tend to zero at infinity, and vary only slowly in any fixed collar of the original outer wall, as quantified next.

## 2. A small obstacle produces an integrable derivative on the outer collar

For a fixed one of the four incident waves \(I\), write its outgoing field outside \(K_t\) as
\[
 w_t(x)=\int_{\partial K_*}\Phi_{k_*}(x-c-t y)\,\sigma_t(y)\,ds_y .
\]
The density includes the length rescaling. In scaled coordinates the boundary single-layer operator is
\[
 S_t = S_0 + C_t P+R_t,\qquad
 S_0\sigma(x)=-\frac1{2\pi}\int_{\partial K_*}\log|x-y|\,\sigma(y)\,ds_y,\quad
 P\sigma=\left(\int_{\partial K_*}\sigma\right)1,\quad
 C_t=-\frac{\log t}{2\pi}+c_{k_*}.
\]
For \(0<t<t_0\), \(\|R_t\|_{H^{-1/2}\to H^{1/2}}=O(t^2|\log t|)\) and \(\|\partial_tR_t\|=O(t|\log t|)\). These bounds follow termwise from the convergent small-argument series of \((i/4)H_0^{(1)}\). After its log and constant terms, the remainders start with \(t^2|x-y|^2\) times a power series in \(t^2|x-y|^2\), with coefficients affine in \(\log t+\log|x-y|\). On a smooth compact curve the kernel \(|x-y|^2\log|x-y|\) has local convolution order minus three, and the terms with extra even powers are yet smoother; even \(H^{-1/2}\to H^{1/2}\) bounds suffice. The factorial series provides uniform summability including one derivative in \(t\). The family is analytic for \(t>0\). [Hankel and integer Bessel series](https://dlmf.nist.gov/10.8)

Introduce \(b=C_t\int\sigma\) and solve
\[
 \left(S_0\sigma+b1+R_t\sigma,\ \int\sigma-b/C_t\right)
   =\left(-I(c+t\,\cdot),0\right).
\]
The limiting augmented Laplace layer \((\sigma,b)\mapsto(S_0\sigma+b1,\int\sigma)\) is invertible on \(H^{-1/2}\times\mathbb C\to H^{1/2}\times\mathbb C\). It is Fredholm of index zero by ellipticity of the self-adjoint scalar log layer and a finite-rank adjustment. For injectivity, a zero-total-charge potential decays at infinity and has constant value \(-b\) on the boundary. Kelvin inversion about an interior point of the obstacle sends its exterior to a punctured bounded domain and makes infinity removable for this bounded harmonic function. Constant boundary data give a constant interior function, and the value at the removed infinity is zero. Thus \(b=0\); interior uniqueness and the layer jump give \(\sigma=0\). The block operators are therefore uniformly invertible for small \(t\). At \(t=0\) their solution is \((0,-I(c))\). Perturbation and differentiation of the block inverse give
\[
 \|\sigma_t\|_{H^{-1/2}}=O(|\log t|^{-1}),\qquad
 \|\partial_t\sigma_t\|_{H^{-1/2}}=O((t|\log t|^2)^{-1}).
\]
The ordinary derivative of \(1/C_t\) sets the latter scale. Since the observation collar is separated from \(c\), every fixed spatial derivative of the layer there has a uniformly smooth kernel. Consequently the distorted real fields converge in every fixed collar \(C^M\) norm to their respective entire real waves, their errors are \(O(|\log t|^{-1})\), and their \(t\) derivatives are \(O((t|\log t|^2)^{-1})\). The single layer has the required Dirichlet boundary value and is outgoing, so the direct-problem uniqueness identifies it with the physical scattered wave. Singular support remains inside the occupied hole.

## 3. Move the outer wall and retain the target smooth wave and eigenvalue

For small \(t,\eta,b_0,b_1\) use these inner-obstacle fields in the same real linear combination as the original family. The two nondegenerate critical points continue uniquely on the outer collar. Their two critical values have an invertible differential in \((b_0,b_1)\), which gives exact corrections \(b_i(t,\eta)\) keeping both values zero. On tangent–normal slope charts about these moving saddles, division by the square of the tangent coordinate followed by the simple-root implicit function theorem supplies the nearly tangential branch through the critical point. Away from the two points the nonzero normal derivative gives ordinary zero graphs. The charts glue to one strictly convex real-analytic outer Jordan wall \(D(t,\eta)\). These maps are real analytic for \(t>0\), continuous down to \(t=0\) in every fixed spatial \(C^M\) norm, and satisfy
\[
 \|\partial_t\partial D(t,\eta)\|_{C^M}=O((t|\log t|^2)^{-1}),\qquad
 \|\partial_\eta\partial D(t,\eta)\|_{C^M}=O(1).
\]
Here the outer wall is described in fixed local graphs or a radial graph about the center of the initial near-disk. To verify the estimates, differentiate the finite critical point and critical value equations, whose Jacobian inverses remain bounded. At a pinned saddle use the integral remainder for the zero value and gradient after translating to that point; division loses two fixed spatial derivatives. The slope roots retain bounded inverse derivatives there, and the other normal graph equations have uniform nonzero denominators. Section 2 gives the estimates in all the additional required derivatives. The \(\eta\) derivatives of the graphs also converge to the reference family as \(t\downarrow0\).

The constructed mode is nonzero locally, vanishes on both walls, and supplies a \(k_*^2\) eigenvalue throughout. Let \(L(t,\eta)\) be the trace of its isolated two-dimensional spectral cluster minus \(k_*^2\), the companion eigenvalue. This spectral cluster exists uniformly near \((0,0)\), including when the hole opens. To see this, identify nearby outer domains by a collar diffeomorphism equal to the identity near \(c\). A point has zero \(H^1\) capacity in dimension two: logarithmic cutoffs vanishing on \(B_{at}(c)\supset K_t\) and equaling one away from a small ball have energy tending to zero. The min-max principle with cutoff smooth trial functions gives upper convergence for every ordered Dirichlet eigenvalue; extension by zero and compact \(H^1_0\hookrightarrow L^2\) give the lower bound for moving domains and convergence of eigenspaces in any fixed finite isolated cluster. In the fixed outer collar, boundary elliptic estimates also give \(C^1\) convergence after flattening the smooth uniformly converging graphs and taking an orthonormal basis subsequence. At a limiting double eigenvalue this subsequence may give any orthonormal frame of the limiting cluster, which suffices for the trace.

The \(\eta\) derivative of \(L\) is the Hadamard cluster trace against the outer speed only, since the core is fixed in this derivative. By the conormal convergence and convergence of the outer \(\eta\)-speeds, this derivative tends to the nonzero reference derivative as \((t,\eta)\to(0,0)\). Cluster trace is real analytic for \(t>0\), even through an internal crossing. Uniform nonzero \(\eta\) derivative and continuity yield a unique small \(\eta(t)\to0\) with \(L(t,\eta(t))=k_*^2\), analytic for \(t>0\). Both modes are now pinned exactly.

For an integrable bound on \(\eta'(t)\), it remains to estimate the inner-boundary term of the \(t\)-derivative of the cluster trace. Let \(u\) be any normalized eigenfunction of the two-mode cluster. Its frequency is uniformly bounded. The Dirichlet heat semigroup, dominated by the full-plane heat kernel, gives a uniform \(L^\infty\) bound for \(\|u\|_2=1\), hence \(|\Delta u|\le C\). Write \(B_{bt}\subset K_t-c\subset B_{at}\). In a fixed ball of radius \(r_0\) about \(c\), compare both signs of a real \(u\) on the exterior of \(K_t\) with
\[
 H_t(r)=B\,\frac{\log(r/(bt))}{\log(r_0/(bt))}
             +\frac C4((bt)^2-r^2).
\]
Choose fixed \(B\) sufficiently large to dominate \(|u|\) at \(r=r_0\). Since \(-\Delta H_t=C\), \(H_t(bt)=0\), and \(H_t(r_0)>0\), the radial function is nonnegative throughout that annulus by the maximum principle. It bounds both signs on \(\partial K_t\), where \(u=0\). Interior comparison gives \(\|u\|_{L^\infty(B_{2at}(c)\setminus K_t)}=O(|\log t|^{-1})\). Rescale this inner collar to the fixed \(K_*\) geometry; homogeneous Dirichlet boundary gradient estimates for \((-\Delta-t^2\lambda)u=0\) give
\[
 |\partial_\nu u|_{\partial K_t}\le C/(t|\log t|).
\]
The hole perimeter is \(O(t)\) and its normal speed is bounded. Each inner Hadamard moment is therefore \(O((t|\log t|^2)^{-1})\). The outer moments have the same bound by the graph speed and the cluster conormal bounds. The trace formula and implicit differentiation give
\[
 |\eta'(t)|\le C/(t|\log t|^2),\qquad
 \|\partial_t\partial D_t\|_{C^2}\le C/(t|\log t|^2),\quad D_t=D(t,\eta(t)).
 \tag{1}
\]
The last expression is integrable at zero. The pinned target mode is a real distorted Herglotz mode. Section 4 of soft-fixed-core-shell-modes.md identifies the unique nonzero smooth incoming density of this real mode, yielding the asserted physical equality for that density and strict separation for every individual plane wave at \(k_*\).

## 4. Keep every other frequency simple for the same pair

On \(0<t<t_0\) the shells and their Dirichlet operators depend real analytically on the single parameter locally. Compact subintervals are identified by diffeomorphisms moving the two disjoint walls separately. The one-parameter Rellich theorem provides global real-analytic eigenvalue branches on this interval, with multiplicities. One may equivalently continue local branches over overlapping compact intervals. No branch can escape to infinite energy at a positive interior endpoint, by the usual relative elliptic form derivative bound there. [Kriegl and Michor, Theorem A](https://www.mat.univie.ac.at/~michor/perturb.pdf)

At the degenerating endpoint \(t=0\), boundedness needs a separate argument. The contribution to the Hadamard derivative of **any** eigenbranch \(\lambda(t)\) from the expanding star-shaped inner hole is nonnegative, since the shell's exterior normal there points into the hole. The possible negative contribution at the outer wall is bounded by \(C\|\partial_t\partial D_t\|_{C^1}\lambda(t)\). Indeed extend its velocity to a collar-supported vector field with this \(C^1\) norm using fixed uniform graph charts, taking it zero near the core. The Dirichlet volume form derivative controls the gradient energy and the mass-form derivative controls \(\lambda\|u\|_2^2\), both equal to \(\lambda\) for the normalized eigenvector. This estimate also holds for any instantaneous eigenvector diagonalizing the derivative at an eigenvalue crossing. Equation (1) thus gives
\[
 (\log\lambda(t))'\ge -C/(t|\log t|^2).
\]
Integrating backwards from any positive \(t_1\) bounds \(\lambda(t)\) uniformly for \(0<t<t_1\). In particular no pair of permanently identical analytic branches can arrive from infinity at the puncture.

All bounded branches for sufficiently small \(t\) lie in separated neighborhoods of finitely many eigenvalues of the limiting free chamber: the shells have a common containing ball giving a uniform bound on the number below any fixed energy, and the ordered eigenvalues converge by Section 3. Continuity of a branch keeps it in one such neighborhood for all sufficiently small \(t\). Every limiting cluster has rank one except the target cluster, and the latter consists of exactly two constant branches. Thus the target branches are the only pair of *identical* analytic branch functions. All other branch coincidences lie in a countable union of isolated zero sets. Select any sufficiently small positive \(t\) outside this union, for example by nested closed rational intervals avoiding one zero set at a time as in Section 4 of soft-entire-chamber-doublet.md. For the resulting one fixed pair every non-target eigenvalue is simple. Equality of the two physical far fields at any frequency would require two real independent shell eigenfunctions, the real and imaginary quadratures of the inner total field. At the target the real decaying shell mode excludes these two by the radiation argument; away from it multiplicity already excludes them.

Finally \(D_t\to D_0\) in \(C^2\), hence strict convexity persists. Trivial planar Euclidean symmetry is also open for bounded strictly convex domains in this situation. Center each domain at its area centroid. A sequence of reflection symmetries would have a subsequence converging to a reflection of the limit. For rotations with angles bounded away from zero modulo \(2\pi\), a subsequential limit is a nonidentity rotation. For angles tending to zero, take integer powers with angles approaching \(\pi\). All would contradict the lack of symmetry of \(D_0\).

**What worked.** Removing a small shaped hole preserves the prescribed standing mode by using actual scattered Herglotz waves. Its logarithmic boundary response makes the outer wall speed integrable. The sign of the inner shape derivative then controls the complete spectrum through a topology-changing endpoint, including arbitrarily high eigenbranches.

**Where it stops.** The scale selection excludes a countable list of shell-eigenvalue crossings and gives a class of fixed pairs. It does not rule out a specific uncontrolled nested pair with an additional multiple shell eigenvalue. It gives no uniform separation as frequency tends to infinity.

## 5. A round-hole check on the endpoint estimates

For a unit wavenumber, round inner disk of radius \(t\), and incident radial wave \(J_0(r)\), the exact outgoing coefficient is \(A(t)=-J_0(t)/H_0^{(1)}(t)\). The Bessel Wronskian gives \(|A'(t)|=2/(\pi t|H_0^{(1)}(t)|^2)\). Hence \(|\log t|\,|A(t)|\) and \(t\log^2(t)|A'(t)|\) both tend to \(\pi/2\). In the annulus \(t<r<1\), normalize the ground radial eigenfunction by
\[
 u_t(r)=J_0(\rho r)-\frac{J_0(\rho t)}{Y_0(\rho t)}Y_0(\rho r),\qquad
 u_t(1)=0,\quad \lambda(t)=\rho^2 .
\]
Its conormal obeys \(u_t'(t)=-2/(\pi tY_0(\rho t))\), so \(t|\log t|\,|u_t'(t)|\to1\). The Hadamard identity \(\lambda'(t)=2\pi t|u_t'(t)|^2/\|u_t\|_2^2\) and \(\|u_t\|_2^2\to\pi J_1(j_{0,1})^2\) give \(t\log^2(t)\lambda'(t)\to 2/J_1(j_{0,1})^2\).

The standard-library checker soft-small-hole-check.py evaluates both Bessel series, solves the determinant for the annular root, and differentiates that determinant directly. At \(t=e^{-256}\) it returned \(1.570056,1.569316,1.002994,7.484391\) for the four rescaled quantities; the respective limiting values are \(1.570796,1.570796,1,7.420761\). Its seven diminishing-size checks passed. The logarithmic powers in both the exterior scattering derivative and the inner conormal estimate are attained already in this round example. These computations are a diagnostic of the endpoint scales, independent of the analytic nonsymmetric construction.
