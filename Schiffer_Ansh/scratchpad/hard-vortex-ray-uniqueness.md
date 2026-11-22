# A nonanalytic support germ identifies a vortex-bearing hard planar obstacle

Fix any compact positive wavenumber band and any diameter bound. There are symmetric, nonconvex \(C^\infty\) planar hard Jordan obstacles inside that diameter bound for which, at **each** frequency in the band, a **single axis-aligned incident plane wave** simultaneously has the following properties.

* Its physical exterior total field has compact positive-degree and negative-degree tests at zero.
* Its far field identifies the obstacle against every admissible single-component competitor, of either boundary type. Every disconnected competitor must have the exact true hard component; only finitely many choices of additional hard components remain. Additional soft components are impossible.

Thus one can identify a connected wall even when a global exterior phase is impossible. The proof also gives a fixed-field condition independent of this particular family.

## Experiment 1. A ray ending at a nonanalytic saddle

Let \(D\) be a bounded \(C^{3,\alpha}\) hard Jordan obstacle invariant under reflection in \(y=0\). The incident direction is \(d=(1,0)\). Suppose \(p=(a,0)\in\partial D\) is a left support point, \(D\subset\{x>a\}\), its boundary germ is nonanalytic, and the physical total field satisfies
\[
 \begin{split}
 U(x,0)\ne0,\quad U_x(x,0)\ne0 \quad &(x<a),\\
 U(p)\ne0,\qquad \Im\big(\overline{U(p)}U_{xx}(p)\big)&\ne0 .
 \end{split}
\]
Any equal-data admissible competitor has a hard boundary component equal to the true Jordan wall.

Indeed the physical total field is even in \(y\). Follow the ray from \(-\infty\) toward \(p\). No competitor can first touch it at \(x<a\): a soft trace would require \(U=0\); for a hard trace choose a fixed real component \(v\) with \(v_x\ne0\) at the contact. The gradient of \(v\) is tangent to the candidate curve there and throughout its local exposed arc. The true field is analytic across this whole box, which misses \(D\); the connected exterior side of the competing boundary touches the ray in the common exterior. The real axis is a gradient trajectory since \(v_y=0\) there, and uniqueness for the ordinary differential equation forces the candidate boundary to contain an open interval of the axis, contradicting first contact from the left.

If no rival touches \(p\), it is exterior to the rival by the same ray. Its physical field then analytically continues the true field across \(p\) by agreement on the small true-exterior side connected to that ray. A continued planar hard wall must be analytic at \(p\), contradicting the marked germ. Thus a component touches \(p\), and it must be hard since \(U(p)\ne0\). The true tangent is vertical by support, and \(U_x(p)=U_y(p)=0\) by Neumann and reflection. Put \(v=\Im(\overline{U(p)}U)\), so \(v(p)=0\). Write \(A=v_{xx}(p)\ne0\); evenness gives \(v_{xy}(p)=0\), and the equation gives \(v_{yy}(p)=-A\). The leading real Taylor polynomial is \((A/2)[(x-a)^2-y^2]\).

If the rival tangent has any nonzero \(x\)-component, its branch with \(x<a\) is an exposed arc of the hard wall, where the true gradient of \(v\) is tangent. Indeed this half-plane is wholly outside the true solid; near the contact straighten the rival arc as a graph over \(x\). For \(x<a\) the left axial ray stays off the rival and in its exterior, and its local side of the graph lies in the common exterior. The leading Neumann condition for the displayed quadratic evaluated on that tangent forces it to be horizontal (the only available directions are the two eigenlines). Write this branch as \(y=h(x)=o(|x-a|)\). On it \(v_x=[A+o(1)](x-a)\) and \(v_y=[-A+o(1)]h(x)\); the second identity integrates \(v_{yy}\) from the symmetry axis in the free left half-plane. Hence
\[
                    h'=-[1+o(1)]\,h/(x-a).
\]
On any nonzero branch this forces blowup toward \(a\), by integrating the logarithmic derivative with respect to \(\log(a-x)\). An intervening zero also forces the branch identically zero near that zero by local ODE uniqueness since \(v_x\ne0\). Both cases contradict the clear left ray. The competitor tangent therefore is vertical, and the left ray makes its interior side the right side. The small common exterior to the left of the two graphs connects to the ray. The same-side planar contact and propagation theorem identifies the entire connected wall. [Continued germs](planar-wall-germs.md) · [One-sided contact proof](hard.md)

**What worked.** The nonanalytic marker forces a rival to reach the ray endpoint. The physical saddle at that point allows just two tangent directions, and its hyperbolic graph equation eliminates the direction parallel to the ray. **Where it stops.** The argument identifies a component. It does not directly test other disjoint closed walls of the physical field.

## Experiment 2. Checking the ray for the small hard disk

Scale the disk radius to one and let \(q=kR\). On each fixed rear collar \(1\le r\le M\) the total disk field satisfies, in \(C^2\) up to its circle,
\[
    U=e^{iqx}+iq\,x/r^2+O_M(q^2(1+|\log q|)) .
\]
For example its exact radiating series has outgoing coefficients
\(-\epsilon_n i^n J_n'(q)/H_n^{(1)\prime}(q)\), multiplying \(H_n^{(1)}(qr)\cos(n\theta)\), with \(\epsilon_0=1,\epsilon_n=2\) otherwise. The monopole is \(O_M(q^2(1+|\log q|))\); the dipole is \(iq\cos\theta/r+O_M(q^3(1+|\log q|))\), including two derivatives. The remaining factorially convergent series is \(O_M(q^2)\) in \(C^2\), by \(J_n'(q)=O(n(q/2)^n/(q n!))\), \(|H_n^{(1)\prime}(q)|\gtrsim n(n-1)!(2/q)^n/q\), and the fixed small-argument bounds for \(H_n^{(1)}(qr)\) with two derivatives, losing at most a quadratic polynomial in \(n\). These estimates follow from the integer-order power series or the recurrence bounds in [the disk calculation](hard-disk.md).

On the axis \(x=-r\), the static derivative of \(x+x/r^2=x+1/x\) is \(1-1/x^2>0\) when \(r>1\), and its second derivative at \(x=-1\) is \(-2\). The physical first derivative vanishes at the wall. Thus for \(q\) sufficiently small the imaginary part of the second derivative has a strict sign throughout a fixed short rear collar about \(r=1\), and the imaginary first derivative has a strict sign on its complement in \(1<r\le M\). At the rear wall \(\Im(\bar U U_{xx})=-2q+o(q)\) and \(U\ne0\).

For \(r\ge M\) a direct exterior estimate avoids an unbounded-interval expansion. Write the scattered wave as a single layer on the unit circle, whose continuous density has size \(Cq\) by invertibility of the static exterior normal-trace operator and the small-frequency perturbation. At distance \(\rho\ge M-1\) the gradient of the Hankel kernel is bounded by \(C(\rho^{-1}+\sqrt{q/\rho})\) from its small- and large-argument estimates. Choosing \(M\) large first, then \(q\le1/M\), therefore gives \(|\nabla(U-e^{iqx})|<q/2\) past \(M\). The uniform bound \(|U-e^{iqx}|\le Cq(1+|\log q|)\) also holds throughout the closed exterior. Choose \(R\) small enough that these results hold for all \(q=kR\) in the prescribed band, and so that \(k_+^2\) is below the positive first Neumann eigenvalue of \(B_R\) and the first Dirichlet eigenvalue of \(B_{2R}\). [Small-frequency layer estimate](hard-low-frequency-ovals.md)

**What worked.** Relative derivative control past a large fixed scaled radius and a nonzero static second derivative at the rear endpoint cover the two places where compact-subinterval first-derivative convergence does not suffice.

## Experiment 3. A vortex-bearing physical shape with the required marker

Use the smooth C-shaped thin arcs \(D_j\) of [the closing-door experiment](hard-closing-door-vortices.md). Modify just the outer radial endpoint on a fixed small angular interval about the rear point \(\theta=\pi\) by adding
\(\alpha_j\chi(\theta-\pi)e^{-1/(\theta-\pi)^2}\), extended by zero at \(\pi\). Here \(\chi\) is an even smooth cutoff equal to one near zero and supported away from the two tips, and \(\alpha_j>0\) tends to zero sufficiently fast, for example \(\alpha_j=t_j^2/R\). This retains a single radial interval on each ray, the same door, the unperturbed radius \(R+t_j\) at the rear, and reflection symmetry. For all large \(j\), the rear point is a global left support because the unperturbed outer radial graph near that angle has strictly positive \(x\)-second derivative with a lower bound independent of \(j\), and there is a uniform positive support gap outside a fixed rear neighborhood. The added term is flat but nonzero arbitrarily near the marker; polar angle is an analytic boundary coordinate there, so the perturbed wall is nonanalytic at the rear point. The actual wall is \(C^\infty\).

The limit compactness, interior mixed-eigenvalue trial, reflection, and vortices of the closing-door proof only used radial sections, the shrinking door, and smooth reflection symmetry. They give the same disjoint nonzero degrees for the modified physical obstacles everywhere on the prescribed band. The physical fields converge to the limiting hard-disk field in the closed exterior away from the circle, uniformly also with their first derivatives beyond \(2R\), by outgoing Green representation on a smaller circle. On a fixed rear angular arc the walls converge in every \(C^m\) to the outer circle. After flattening that arc, local homogeneous Neumann boundary regularity on successively smaller charts, the uniform energy estimate, and uniqueness of the limit yield \(C^2\) convergence right up to the moving rear wall. Equivalently, use local high-order elliptic estimates on the flattened smooth half disk with uniformly bounded coefficients, then compact embedding. All limit assertions are uniform for \(k\) in the prescribed band by subsequences \(k_j\to k>0\).

The ray and saddle conditions of Experiment 1 now transfer from the small disk. The normal derivative is exactly zero at each symmetric rear contact of the physical wall. Uniform \(C^2\) convergence supplies a strict signed second derivative on its short rear ray, thus a nonvanishing first derivative away from the endpoint. On the remaining compact ray the first derivative and field of the disk are bounded away from zero, and toward infinity the uniform convergence and disk estimates apply. The same estimates give \(|U_j|>0\) throughout \(|x|\ge2R\).

Any rival now has the true wall as a hard component by Experiment 1. A separate soft component would have its entire boundary in \(\{U_j=0\}\) and so, by the exterior lower bound, must lie inside \(B_{2R}\). The entire solid of that separate component is in the analytic physical exterior. The restriction of \(U_j\) to its interior would be a nontrivial Dirichlet eigenfunction at \(k^2\), impossible since \(\lambda_1^D(B_{2R})>k_+^2\) and Dirichlet domain monotonicity applies. Every remaining possible hard component is a compact physical Neumann wall wholly inside the true exterior. Only finitely many such walls exist for one fixed physical planar hard datum. [Finiteness of visible walls](hard-finite-visible.md)

**What worked.** The thin ring has a nonresonant limiting disk field near its rear face despite the forced vortices elsewhere. Modifying the rear face gives an obstruction to analytic continuation at exactly the endpoint required by the ray.

**Where it stops.** For a disconnected rival the proof leaves finitely many possibilities for additional hard components. It neither constructs nor excludes all such extra components. An analytic true rear germ would also remove the current proof that the rival must reach the endpoint.

## Experiment 4. Disconnected rivals with at most one nonconvex component

Choose the outer scaled radius \(M\) in Experiment 2 so the disk bound on the scattered gradient past \(M\) is \(q/4\), then choose \(R\) smaller if needed so \(2\sqrt2 M R\,k_+<\pi\). The uniform convergence of physical gradients past \(MR\) for the C-shaped sequence (in original units, compare to the positive lower bound \(k_-\)) gives \(|\nabla (U_j-I)|<k/2\) there for all sufficiently large \(j\). Every extremum of a compact hard wall in either direction \(e_\pm=(1,\pm1)/\sqrt2\) thus lies in \(B_{MR}\): its normal is parallel to \(e_\pm\) there, while outside \(B_{MR}\) the incident directional derivative has modulus \(k/\sqrt2\). Hence every added hard component lies in \(B_{\sqrt2 MR}\), and its diameter is less than \(\pi/k\).

On any added solid the two real phases of \(U_j\) are linearly independent Neumann eigenfunctions at \(k^2\). A convex connected solid of diameter \(b<\pi/k\) has first positive Neumann eigenvalue at least \(\pi^2/b^2>k^2\). Thus **every possible added component is nonconvex** and would have a multiple eigenvalue at the specified \(k^2\). The true obstacle already has a nonconvex component, so this proves uniqueness among *all* admissible mixed competitors with at most one nonconvex component, with no advance bound on how many convex components or their sizes. [Payne–Weinberger](https://doi.org/10.1007/BF00252910)

**What worked.** Directional derivatives control the dimensions of all possible added hard solids from the physical field. The convex Poincaré inequality then excludes each, including highly eccentric convex solids. **Where it stops.** Multiple small chambers joined by narrow necks can have small positive Neumann eigenvalues. Diameter alone gives no analogous exclusion for arbitrary nonconvex hard additions.
