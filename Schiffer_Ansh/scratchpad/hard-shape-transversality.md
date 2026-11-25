# A dense deterministic one-wave uniqueness class for planar sound-hard obstacles

Fix \(k>0\) and a traveling plane wave of any prescribed direction. In every \(C^2\) normal-graph chart of bounded admissible planar obstacles with connected exterior, a dense \(G_\delta\) set is identified by its complex far field against **every** admissible \(C^2\) sound-hard competitor. The comparison obstacle can be disconnected. The proof gives explicit countably many conditions on the true obstacle, plus a local variation theorem for smooth true walls. There is no probability measure or averaging over illuminations.

## Experiment 1. Nonzero response of an arbitrary real jet functional

Let \(D\) be a bounded planar smooth true obstacle, \(E\) its connected exterior, \(\Gamma=\partial D\), and \(U\) the sound-hard total field. Write \(\nu\) for the unit normal pointing into \(E\). Consider a smooth real functional \(H\) of the field near an interior probe \(p\in E\). For a field variation \(w\), suppose its first differential at \(U\) has the form
\[
T(w)=\Im\sum_{|\beta|\le b} c_\beta\partial^\beta w(p),
\]
and is nonzero on some local homogeneous Helmholtz solution. Suppose also that the contribution of the second field differential to the shape Hessian has a smooth kernel on \(\Gamma\times\Gamma\). These conditions hold for functions of finite jets and the simple implicit probe used below, by the chain rule. Then on **every** nonempty open patch of \(\Gamma\), some real smooth compactly supported normal velocity makes the first or second shape derivative of \(H\) nonzero. If all the first shape derivatives on the patch vanish, the Hessian cannot have a smooth kernel even locally on that patch.

Use the outgoing Neumann Green function \(G(x,y)\) for \(-\Delta-k^2\), normalized to have source \(\delta_y\), and set \(V(y)=\sum c_\beta \partial_p^\beta G(p,y)\). It is reciprocal without conjugation, and \(\partial_\nu V=0\) on \(\Gamma\). With our normal the outgoing solution for a Neumann load \(f\) is \(-\int_\Gamma G(x,y) f(y)\,ds_y\). Denote arclength derivatives by primes. The shape derivative \(w_h\) under the normal velocity \(h\) has Neumann data
\[
B_h U=(hU')'+k^2hU .
\]
Indeed differentiating the moved normal condition gives \(\partial_\nu w_h=-h U_{\nu\nu}+h'U'\); on the true wall \(U_{\nu\nu}=-U''-k^2U\). The fields are twice differentiable in any finite-dimensional family of smooth boundary displacements. This follows by smooth pullback of the exterior variational problem truncated on a large circle with exact radiating boundary condition, inverse stability, and local boundary and interior elliptic estimates. Evaluating \(T(w_h)\) and integrating by parts shows that first-order failure on all bumps forces
\[
\Im\{k^2 V U-V'U'\}=0 \quad\text{on the patch}. \tag{1}
\]

Take disjointly supported velocities \(h,g\) in that patch, with boundary graphs \(th+vg\). The mixed Eulerian derivative has Neumann data \(B_h w_g+B_g w_h\). To see this at the support of \(h\), the \(g\)-deformation is identically zero on a neighborhood. There the \(g\)-varied field already obeys zero Neumann data on the original wall, and differentiating its first \(h\)-response gives \(B_h w_g\). The same argument applies on the other support and the mixed load is zero off the union. Consequently, up to an overall sign which does not affect the argument, the off-diagonal kernel of \(T(w_{hg})\) is the imaginary part of
\[
\big(k^2 V(y)-V'(y)\partial_y\big)\big(k^2 U(z)-U'(z)\partial_z\big)G(y,z)
\ +\ (y\leftrightarrow z). \tag{2}
\]
The derivatives here act on \(G\) alone. The remaining shape Hessian comes from the second field differential and has a smooth kernel.

On a smooth boundary arc the trace of \(G\) has leading real singularity \(-\log|y-z|/\pi\) in arclength. Its mixed tangential derivative has leading term \(-1/(\pi|y-z|^2)\), while single derivatives are \(O(1/|y-z|)\). One justification is the inverse of the exterior Dirichlet-to-Neumann operator, which has principal symbol \(-|\xi|\) in arclength. Both exterior boundary problems are uniquely solvable, and the Green trace is minus that inverse, with principal symbol \(|\xi|^{-1}\). Its two tangential derivatives have real principal symbol \(|\xi|\), whose off-diagonal kernel is \(-1/(\pi r^2)\). All lower symbol terms are of strictly smaller singular order. The imaginary part is smoothing, by comparison with a collar carrying a real Neumann condition at the obstacle and a Dirichlet condition on a remote parallel boundary. A sufficiently thin collar has a mixed spectral gap above \(k^2\), by one-dimensional Poincaré along its normals. The local symbol calculation may also be based on [Lagacé and St-Amant, §2.2](https://arxiv.org/pdf/2003.02143).

If the full shape Hessian vanishes, it vanishes on all disjoint bump pairs. Multiplying its off-diagonal kernel by \(|y-z|^2\) and taking \(z\to y\) in (2) forces \(\Im(V'U')=0\) everywhere on the patch. The same necessary condition holds if the kernel merely extends smoothly. By (1), \(\Im(VU)=0\). Take any subarc on which \(U\ne0\), which exists by uniqueness for zero Cauchy data. There \(V=L\bar U\) with real \(L\). The derivative condition gives
\[
0=\Im(V'U')=L'\Im(\bar U U').
\]
The current \(\Im(\bar U U')\) cannot vanish on any open subarc with \(U\ne0\). Otherwise the phase is constant there, so a nonzero real component of \(U\), after phase rotation, has zero Cauchy data. Local extension by zero and unique continuation imply a fixed real line contains the whole complex total field. This contradicts its incident traveling wave along the incident ray far from the wall. Hence \(L\) is constant on the subarc. Both normal derivatives vanish, so unique continuation gives \(V=L\bar U\) on the punctured exterior.

This contradicts the hypothesis on \(T\), including when some distributional parts of a Green multipole are supported at the probe. For any solution \(w\) of \((\Delta+k^2)w=0\) near \(p\), choose a smooth cutoff \(\chi\) supported in that neighborhood, identically one near \(p\). The fundamental-solution equation gives \(\sum c_\beta\partial^\beta w(p)=\langle V,(-\Delta-k^2)(\chi w)\rangle\) by distributional transposition. The last test function vanishes near \(p\), so substitute \(L\bar U\) and integrate by parts to obtain zero. This would make \(T\) zero on every homogeneous germ. A nonzero mixed derivative gives a nonzero diagonal derivative by polarization in the two velocities.

**What worked.** In the Neumann problem the first shape response mixes the wall value and its first derivative. The most singular term in the second response isolates just the derivative product, so both first-order terms must separately have zero imaginary part. Together with the varying trace phase that forces the forbidden Green multipole continuation. **Limit.** The conclusion needs a field differential nonzero on actual Helmholtz germs. A differential that is a multiple of the Helmholtz equation cannot meet that condition.

## Experiment 2. A finite jet at a transverse crossing

Write \(A=\Re U\), \(B=\Im U\), \(J=\det(\nabla A,\nabla B)\). Use either \(X=\nabla A\) or \(X=\nabla B\), one of the coordinate directions \(e\), and any integer \(j\ge0\). Set \(R=D_e^j J\). Suppose a point \(p\in E\) satisfies
\[
R(p)=(X\cdot\nabla R)(p)=0,\qquad D_e R(p)\ne0,\qquad X(p)\ne0. \tag{3}
\]
No wall through \(p\) is assumed. For any finite-dimensional deformation family, solve \(R_b(p+s_b e)=0\) for the unique nearby real root by the implicit function theorem. Shrink the closed segment so this root is the only one there for every small deformation. The scalar functional \(H_b=(X_b\cdot\nabla R_b)(p+s_b e)\) is well defined. Its field differential is a real linear combination of jets of order at most \(j+2\) at \(p\). Its second field differential is a finite sum of products of jets at \(p\), since differentiating the scalar implicit root only uses that same probe. Evaluating any such jet on a first shape response gives a smooth kernel on the distant true wall.

For \(X=\nabla A\), test the differential on a purely imaginary local solution \(iw\) whose jets below order \(j+2\) vanish. The first variation of the probe position vanishes because it only sees derivatives of order at most \(j+1\). At top order the variation of \(H\) is, up to sign,
\[
D_{X(p)}D_e^j D_{X(p)^\perp}w(p).
\]
This is nonzero on some real homogeneous Helmholtz germ. In coordinates about \(p\), take a regular cylindrical harmonic of angular order \(j+2\). Its leading Taylor polynomial can be chosen proportional to \(\Re(c(x_1+i x_2)^{j+2})\), with arbitrary complex \(c\), by the power series of \(J_{j+2}(k r)\). The displayed derivative is the real part of \(c\) times a nonzero product of complex representatives of the \(j+2\) directional vectors and a nonzero real constant. Choose \(c\) accordingly. For \(X=\nabla B\), vary only the real component instead.

The first experiment therefore provides a bump direction on any given true-wall patch for which \(H_b\ne0\) at every sufficiently small nonzero amplitude. Hence that segment has no simultaneous zeros of \(R_b,X_b\cdot\nabla R_b\). A finite list of such probes, which can use different \(j,e,X\), can be cleared simultaneously: take the span of one witness direction from each probe; the product of their nonzero first- or second-directional derivative polynomials on that finite-dimensional space is nonzero. A rational-coordinate direction outside its zero set suffices.

**What worked.** The transverse derivative makes the implicit crossing simple at any tested order. The trace-free leading Taylor jet avoids obstruction from the PDE. **Limit.** A hard wall with a very high determinant vanishing order may require a correspondingly high test order; the proof supplies no uniform bound on \(j\).

## Experiment 3. Countably many tests detect any exposed hard curve

Use the \(C^2\) topology in a normal-graph chart over any smooth compact reference wall. Choose \(X,e,j\) as above, one line in direction \(e\) with rational transverse basepoint, a compact interval \(I\) with rational endpoints on that line, and positive rational thresholds \(a,b,c\). The open condition is the absence of points \(p\in I\) satisfying
\[
\mathrm{dist}(p,\overline D)\ge a,\quad |X(p)|\ge b,\quad |D_e R(p)|\ge c,
\quad R(p)=X\cdot\nabla R(p)=0.
\tag{4}
\]
It is open because the complement is closed: compactness of \(I\) gives a limiting witness and all field jets converge locally in the exterior under \(C^2\) boundary convergence. For the latter property use fixed-domain pullback on an enclosing circle with its exact outgoing condition, inverse continuity on energy spaces, and interior elliptic estimates at positive distance from the limiting wall.

The open condition is dense. Start with a smooth obstacle in the chart, as close as desired to the given shape. Its witnesses on \(I\) are finite. Indeed, the set is compact and each witness is an isolated line zero of \(R\), by \(|D_eR|\ge c\). Experiment 2 clears a small interval about each witness by one common arbitrarily small perturbation. No violators of (4) elsewhere can persist along amplitudes converging to zero, since they would have a subsequence converging to an original witness and would eventually enter a cleared interval. Taking the intersection over these countably many tests gives a dense \(G_\delta\) in the chart.

The exterior determinant \(J\) is never identically zero for a physical nonempty planar hard obstacle. The far field \(F\) is nonzero, since otherwise the incident wave alone is Neumann on the wall, impossible at a support maximum in its incident direction \(d\). Choose \(\omega\ne\pm d\) with \(F(\omega)\ne0\). The differentiated outgoing expansion on that ray gives the leading term
\[
J(r\omega)=k^2 r^{-1/2}\det(d,\omega)\Im\big(e^{ikr(1-d\cdot\omega)} F(\omega)\big)+O(r^{-1})
\]
in a normalization of \(F\) absorbing the usual nonzero constant. Along suitable radii the leading coefficient stays away from zero. Thus \(J\) is a nontrivial analytic function on the connected exterior.

Suppose there were a relatively open \(C^2\) hard curve in that exterior. Both gradients are tangent, and some \(X\) is nonzero at a point. Otherwise the field would be constant on an arc with zero gradient; projecting away that constant gives the fixed-phase contradiction from Experiment 1. Shrink around a nonzero point. The curve is an analytic integral curve of the nonvanishing analytic field \(X\), by uniqueness and analyticity of the ODE. In analytic coordinates \((s,t)\) with the curve at \(t=0\), the determinant vanishes there. Since it is nontrivial analytically, a smallest normal Taylor order \(m\ge1\) has coefficient not identically zero as a function of \(s\). Shrink further where that coefficient is nonzero. There \(J=t^m C(s,t)\) with analytic nonzero \(C\). Choose a coordinate direction \(e\) transverse to the curve at a point, then in a smaller arc everywhere. With \(j=m-1\), \(R=D_e^j J\) vanishes on that entire arc, \(D_eR\ne0\), and \(X\cdot\nabla R=0\) by tangency. The arc projects onto an open interval transverse to \(e\), so it intersects a line with rational basepoint. The intersection violates (4) for suitable positive rational bounds and a compact rational interval. This contradiction proves there is no such hard curve in the exterior of a shape passing all the tests.

If a rival \(K\not\subset D\) had the same datum, a path from infinity through the connected exterior of \(D\) to a point of \(K\) outside \(\overline D\) gives an exposed open boundary arc of \(K\) there. In a small boundary chart its exterior side is connected and meets the incoming path. Rellich and continuation identify the fields on that side, hence \(U_D\) satisfies the hard condition on that arc, which its exterior tests forbid. If instead \(D\not\subset K\), reverse the roles: the field of \(K\) is analytic across an exposed arc of the true boundary and tangent there in both real gradients. On a subarc some real gradient is nonzero, and its analytic flow makes the true arc analytic. A dense \(G_\delta\) of \(C^2\) true boundaries has no open \(C^3\) patch, which excludes this possibility. For completeness, in each smooth chart take a countable basis of compact coordinate subintervals and all positive integer bounds on the Lipschitz constants of second graph derivatives there. Each bounded-Lipschitz condition is closed and has empty interior: at any member add a small cutoff times \(|s-s_0|^{2+\alpha}\), \(0<\alpha<1\), centered inside the subinterval. The perturbed second derivative has unbounded difference quotients there. Intersect the open dense complements with the countably many exterior tests. Distinct regular open obstacles fail at least one of the two inclusions. This proves the stated one-wave uniqueness theorem. The compact charts, deterministic nested-ball selection and topology are the same as for the [sound-soft category argument](rational-line-uniqueness.md).

**What worked.** Every possible exposed invariant streamline has an arc detected by one finite transverse jet on one rational line, even when its determinant has multiple normal zeros. Stronger tests eliminating incidental simultaneous zeros are open and dense. No compactness hypothesis on the competitors is required. **Limit.** This proves uniqueness for a dense deterministic class of true \(C^2\) shapes. It leaves the full claim for every prescribed true shape unresolved.

## Experiment 4. A single perturbation breaks even a multiple-contact rival arc

The category proof tests a fixed transverse multiplicity at a time. A stronger local conclusion rules out neighboring invariant walls of *any* multiplicity near a specified regular part of a planar rival arc. Assume the true wall is smooth. Choose an analytic subarc as in Experiment 3, with \(J=t^m C\), \(C\ne0\) and \(X\) nonzero and tangent. The quotient
\[
c=\frac{X\cdot\nabla J}{J}
\]
extends analytically to a whole neighborhood of the subarc. Indeed \(X\cdot\nabla t\) is analytically divisible by \(t\) there. Hold \(c\) fixed for the field variations. Define \(H_b=X_b\cdot\nabla J_b-cJ_b\). It vanishes throughout that neighborhood for the unperturbed field. Every hard wall for a varied field obeys \(H_b=J_b=0\). At any point \(p\) of the chosen subarc the field differential of \(H\) is nonzero on homogeneous Helmholtz germs. With \(X=\nabla A\) and a purely imaginary variation vanishing to first order, its top variation is \(D_X D_{X^\perp}w(p)\), realized by a regular order-two cylindrical harmonic. Exchange components if needed.

If some true-wall velocity makes the first variation of \(H(p)\) nonzero, continuity of that variation and uniform Taylor expansion clear \(H=0\) on an entire small transverse segment for every sufficiently small nonzero amplitude. Otherwise all first variations vanish at \(p\). Fix a transverse unit vector \(e\), and restrict velocities \(h\) by the finitely many linear conditions \(D_e^i H'_h(p)=0\) for \(1\le i\le m\). Their kernels on the true wall are smooth, since the probe is away from it. The Hessian \(H''(p)\) still has a nonzero diagonal direction on their common nullspace. To justify this last fact, let \(\ell_i\) be an independent basis of the constraints and choose smooth compactly supported velocities \(a_i\) on the allowed patch dual to them. The projection onto the nullspace is \(P h=h-\sum_i\ell_i(h)a_i\). For the bilinear shape Hessian \(Q\), \(Q- Q(P\cdot,P\cdot)\) has a smooth finite-rank kernel on that patch. Indeed each \(Q(a_i,h)\) is a smooth boundary density in \(h\). This follows by first varying in the fixed smooth direction and differentiating the first-variation density for \(H\), pulled back to the original smooth wall; the varying physical/adjoint fields, Jacobians, and tangential derivatives are smooth on the patch. Equivalently the full second shape response consists of local differential terms with smooth coefficients and boundary pseudodifferential terms that carry smooth inputs to smooth outputs. Experiment 1 proved that under first-order failure \(Q\) has no smooth kernel even off the diagonal approaching it. Thus its restriction cannot vanish. By polarization choose \(h\) in the nullspace with \(H''[h,h](p)\ne0\).

Write \(\epsilon\) for the scalar amplitude and \(s\) for displacement on the transverse segment through \(p\). At any zero of \(J_{\epsilon h}(p+s e)\) in a sufficiently short fixed segment, \(|s|^m=O(|\epsilon|)\), by the exact base multiplicity and the uniform \(O(|\epsilon|)\) perturbation there. The imposed linear conditions give \(H'_h(p+s e)=O(|s|^{m+1})\). Uniform Taylor expansion of \(H_{\epsilon h}\), whose zeroth-order field is identically zero nearby, gives at any such zero
\[
H_{\epsilon h}(p+s e)/\epsilon^2
=\tfrac12 H''[h,h](p)+o(1).
\]
The linear term after division is \(O(|s|^{m+1}/|\epsilon|)=o(1)\); continuity of the quadratic coefficient gives the other limit. Hence there is no simultaneous zero on that fixed segment for every sufficiently small nonzero amplitude. For an exposed rival nearby in global signed-distance topology, preserve one segment endpoint strictly inside it and the other endpoint in the unbounded common exterior with a cleared path to infinity, keeping the whole segment outside the varied true obstacle. The first rival boundary crossing from the exterior endpoint would require a simultaneous zero, excluding that rival.

**What worked.** Subtracting the analytically continued quotient makes the defect vanish identically before perturbation. The nonsmooth Hessian survives finitely many smooth linear constraints, enough to dominate the possible drift at a multiple zero. **Limit.** This local segment argument supplies no uniform perturbation size or derivative order for all possible rivals.
