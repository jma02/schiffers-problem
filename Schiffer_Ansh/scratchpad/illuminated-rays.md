# A zero-free reflected ray and an unperturbed high-frequency one-wave result

Let \(D\) be a bounded strictly convex smooth planar sound-soft obstacle of strictly positive curvature. Fix an incident direction \(d\), and let \(J\) be a compact subarc of the open illuminated part of its boundary, where \(d\cdot\nu<0\). Write \(\beta(p)=-d\cdot\nu(p)\), \(\kappa(p)>0\) for curvature, and \(a(p)=d+2\beta(p)\nu(p)\) for the reflected unit direction. At every sufficiently large \(k\), depending only on \(D,d,J\), the scattered field \(w_k\) satisfies
\[
              |w_k(p+t a(p))|<1
              \qquad(p\in J,\;0<t<\infty).
\tag{1}
\]
In particular the physical total field of the prescribed plane wave has no zero on those rays, including at distances \(o(1/k)\). No incident-frequency interval is used in making the comparison at any one \(k\).

## Experiment 1. Control the field down to the physical wall

The exact outgoing layer formula is \(w_k(x)=-\int_{\partial D}\Phi_k(x-y)\partial_\nu u_k(y)\,ds_y\), where \(\Phi_k=(i/4)H_0^{(1)}(k|\cdot|)\). We use the following proved boundary-current asymptotics. The normalized density
\[
             b(y,k)=k^{-1}e^{-ikd\cdot y}\partial_\nu u_k(y)
\]
has a full classical expansion on compact subsets of the illuminated side, with leading term \(2i\,d\cdot\nu(y)\). On compact subsets of the open shadow it and each fixed number of its tangential derivatives are \(O(k^{-\infty})\). Globally its \(j\)-th tangential derivative is \(O_j(k^{j/3})\), by its order-zero symbol estimate of type \((2/3,1/3)\). The authors' full asymptotic expansion gives the ordinary derivative bounds on compact illuminated subarcs. [Ecevit–Eruslu, Thm. 1, pp. 5–6](https://arxiv.org/pdf/1609.02216) · [Ecevit–Reitich, Thm. 3.1 for \(m=0\)](https://webdoc.sub.gwdg.de/ebook/serien/e/MPI_Math_Nat/preprint2006_137.pdf)

Fix \(p\in J\), use \(p\) as origin, the outward unit normal as vertical axis, and divide the field by its constant incident phase at \(p\). Write \(d=(\alpha,-\beta)\), \(a=(\alpha,\beta)\), \(\beta>0\). The local boundary has graph \(y=(s,f(s))\) with \(f(0)=f'(0)=0\), \(f''(0)=-\kappa\), and \(f\le0\). At \(x=ta\), every point of the backward incident half-ray \(x-ud\), \(u\ge0\), has height \((t+u)\beta\), so that half-ray misses \(\overline D\) for \(t>0\).

For \(0\le t\le 1\), separate the boundary into a small illuminated graph neighborhood and its complement by a smooth cutoff equal to one near \(p\). Locally use the outgoing tangential Fourier representation
\[
 \Phi_k(X,Z)=\frac{i}{4\pi}\int_{\mathbb R}
        e^{ik(Xv+Z\gamma(v))}\frac{dv}{\gamma(v)},\quad Z>0,\qquad
 \gamma(v)=
 \begin{cases}\sqrt{1-v^2}& |v|\le1,\\
 i\sqrt{v^2-1}& |v|>1.
 \end{cases}
\]
This follows by transforming the fundamental-solution equation in \(X\) and using the outgoing one-dimensional solution. The representation is first applied at \(t>0\); its limit at zero below is the continuous single-layer trace.

The localized integral for \(w_k(ta)\) consequently has prefactor \(-ik/(4\pi)\), amplitude the cutoff times \(b(s,k)\sqrt{1+f'(s)^2}/\gamma(v)\), and phase
\[
 \Psi(s,v;t)=t(\alpha v+\beta\gamma(v))
       +s(\alpha-v)-f(s)(\beta+\gamma(v)).
\]
A small fixed neighborhood of \(v=\alpha\) lies inside \((-1,1)\). Outside it, after shrinking the support in \(s\), \(|\partial_s\Psi|=|\alpha-v-f'(s)(\beta+\gamma)|\ge c(1+|v|)\). This uses the positive distance to \(\alpha\) on the bounded part and domination by \(|v|\) at infinity. Its imaginary part as a phase is nonnegative since \(t\beta-f(s)\ge0\). Integrating by parts \(L\) times in \(s\) bounds the inner integral by \(C_L[k(1+|v|)]^{-L}\). The derivatives of the normalized illuminated current are bounded there. Derivatives in \(s\) of \(1/\partial_s\Psi\) obey the same \(O((1+|v|)^{-1})\) bound as \(1/\partial_s\Psi\). The factor \(1/\gamma\) is integrable at both endpoints \(v=\pm1\); at infinity the integration by parts ensures absolute convergence. A \(t\)-derivative after division by \(e^{ikt}\) costs at most \(Ck(1+|v|)\). Thus this discarded part and that first derivative are \(O(k^{-\infty})\), uniformly down to \(t=0\). For positive \(t\) the initial evanescent integral converges absolutely, justifying the order of operations.

At the remaining joint stationary point \((s,v)=(0,\alpha)\) the phase equals \(t\), and its Hessian in \((s,v)\) is
\[
 \begin{pmatrix}2\kappa\beta&-1\\-1&-t/\beta^2\end{pmatrix}.
\]
Its determinant is \(-1-2\kappa t/\beta\), so it stays nondegenerate at the wall. Compactness in \(t\) permits fixed sufficiently small supports containing only that critical point in the central frequency interval, by the parameter-dependent implicit function theorem. Alternatively any other stationary point would describe a second reflected ray from an illuminated point to \(x\), which is excluded below. Ordinary stationary phase with parameters gives an asymptotic expansion in \(C^1([0,1])\) after factoring \(e^{ikt}\). Indeed the parameter-dependent Morse lemma makes the phase minus its critical value a fixed quadratic form on a common small patch. Differentiation in \(t\) then acts on the transformed amplitude. Away from this patch repeated integration by parts works after any fixed number of parameter derivatives. The Hessian has signature zero, and at the critical point \(b(0,k)/\gamma(\alpha)=-2i+O(k^{-1})\). Including the prefactor and the two-dimensional stationary-phase factor \(2\pi/k\) gives
\[
 e^{-ikt}w_k(ta)=-B_p(t)+O_{C^1}(k^{-1}),\qquad
 B_p(t)=(1+2\kappa(p)t/\beta(p))^{-1/2}.
\tag{2}
\]

To verify that the rest of the *physical* boundary contributes \(O(k^{-\infty})\), its distance from \(x\) has a positive lower bound uniform on this compact parameter set. Factor the ordinary Hankel asymptotics from its kernel. The angular phase in the remaining one-dimensional boundary integral is \(d\cdot y+|x-y|\). At a stationary point write \(a_y=(x-y)/|x-y|\). Tangential equality forces either \(a_y=d\) or \(d-a_y=2(d\cdot\nu_y)\nu_y\). The first possibility is excluded by the supporting half-plane, also at \(t=0\) when \(y\ne p\). The second cannot occur at a distinct illuminated point: the convex function \(L(y)=d\cdot y+|x-y|\) would attain its strict minimum over \(\overline D\) at that point. Indeed its gradient is a nonzero inward normal, and strict convexity puts all other points strictly on the inner side of the supporting tangent. For \(t>0\), \(p\) is already that strict minimizer by the same argument. For \(t=0\), the triangle inequality gives \(L(y)\ge d\cdot p=L(p)\) and equality would require a backward incident point on the body. No glancing point is stationary either, since there the two possible reflected directions coincide with \(d\). Thus on an open neighborhood of the compact glancing and remaining illuminated arcs the phase derivative is bounded away from zero where the complementary cutoff is supported. Repeated integration by parts gains \(k^{-2/3}\) per derivative even on the transition, by the global current bounds. The residual compact shadow arcs have rapidly decaying currents. Differentiating in \(t\) costs at most a power of \(k\), which is absorbed. This proves (2) for the physical scattered field.

Equation (2) has a stronger consequence than an \(O(k^{-1})\) error in field values. At \(t=0\) the exact trace is \(-1=-B_p(0)\). Thus the error is \(O(t/k)\) on \([0,1]\). Meanwhile \(1-B_p(t)\ge c t\) on this interval, with \(c>0\) for \(p\in J\). This proves (1) for \(0<t\le 1\). Positive curvature and the lower bound on \(\beta\) on the compact arc give uniform constants in finitely many graph charts.

**What worked.** Ordinary far-field stationary phase becomes singular at the source point as \(t\downarrow0\). Partial Fourier transformation restores a nonsingular two-variable stationary point there. The exact boundary trace then converts a derivative estimate into a value estimate valid on subwavelength gaps.

## Experiment 2. Cover the rest of the ray and deduce contact

For \(t\ge1\) put \(\tau=1/t\). With source positions \(y\) relative to \(p\), the phase after removing \(e^{ikt}\) is
\[
 d\cdot y+\frac{-2a\cdot y+\tau |y|^2}{|a-\tau y|+1}.
\]
It is smooth even at \(\tau=0\), since \(|a-\tau y|\) stays bounded away from zero by the supporting plane and \(\beta>0\). The leading Hankel amplitude, after extracting \(t^{-1/2}\), is a constant times \(|a-\tau y|^{-1/2}\). The Hankel remainder has a uniform classical expansion since \(k|ta-y|\ge k\beta t\). The unique illuminated stationary point remains \(p\) by the argument above; at \(\tau=0\) the phase is linear \((d-a)\cdot y\) and its only illuminated stationary point is \(p\). In arclength, its Hessian at \(p\) equals \(2\kappa\beta+\tau\beta^2\), including at zero. Stationary phase on this compact parameter set, with the same nonstationary glancing and decaying shadow estimates, gives
\[
 e^{-ikt}w_k(ta)=-B_p(t)+O_J(k^{-1}t^{-1/2}),\qquad 1\le t<\infty.
\]
Here the leading constant is the outgoing Hankel factor \(e^{i\pi/4}/\sqrt{8\pi k}\), times the current \( -2ik\beta\), the layer sign, and the one-dimensional stationary-phase factor \(e^{i\pi/4}\sqrt{2\pi/k}\), with \(|ta|^{-1/2}\) and the reciprocal square root of the Hessian. Since \(\sup_{p\in J,t\ge1} B_p(t)<1\), this proves (1).

Every matching rival \(K\) avoids the entire open ray starting at each \(p\in J\). If its compact closure met one, take the farthest meeting point on that ray. All points beyond it lie in the unbounded joint exterior, while the Dirichlet trace at the meeting point would force \(u_D=0\). For \(p\) in the relative interior of \(J\), the rays from a neighborhood of \(p\) fill a one-sided neighborhood of the wall: the map \((p,t)\mapsto p+t a(p)\) has nonsingular boundary differential, because \(a(p)\cdot\nu(p)=\beta(p)>0\). This exterior collar is accessible through the same rays from infinity.

Consequently **every strictly enclosing rival is excluded**. For a fixed positive-curvature smooth \(D\), this conclusion is uniform over sizes, regularities allowed in Problem 1, and the topologies of enclosing competitors once \(k\) is large enough. In particular a fixed strictly nested pair with that inner obstacle has at most finitely many coincident wavenumbers at a fixed incidence: a discrepancy requires a Dirichlet eigenvalue \(k^2\) of the fixed bounded shell, and only finitely many eigenvalues lie below the high-frequency threshold.

Suppose, additionally, some illuminated point \(p\) is a nonanalytic germ of \(\partial D\). If \(p\notin\overline K\), the rival field extends across \(p\) and vanishes on the full local true wall, because the accessible exterior collar identifies the fields there. A \(C^\infty\) nodal hypersurface in a nonzero analytic scalar germ is analytic by [Malgrange's graph theorem](nodal-marker-regularity.md); in the plane even a \(C^1\) nodal curve is analytic. Thus \(p\in\overline K\). The zero-free exterior collar implies that \(p\in\partial K\) and that the two \(C^2\) walls have the same exterior normal and an exposed common exterior above their local graphs. The [Dirichlet contact theorem](cusp.md) identifies the whole connected boundary \(\partial D\) with a component of \(\partial K\).

For **every connected admissible rival** this forces \(K=D\). More generally the component of any rival adjacent to this boundary equals \(D\): by Jordan separation and the same side, it fills the bounded side, since any omitted open exterior point on that side could not connect to infinity in \(E_K\). A separate component added outside remains possible under this argument. The hypotheses place the nonanalytic point only on the true obstacle. Smooth analytic ovals still enjoy the strict-enclosure exclusion (1).

For example, fix the unperturbed oval with polar radius
\[
 r(\theta)=1+\varepsilon\exp[-1/(1-\cos\theta)]\quad
 (\theta\ne0\bmod 2\pi),\qquad r(0)=1.
\]
At any fixed sufficiently small \(\varepsilon>0\), it has positive curvature by \(C^2\) closeness to the circle. At \(\theta=0\) the added function is flat and positive on either punctured side, so this is a smooth nonanalytic germ. The normal there is \((1,0)\). For every fixed incidence with \(d_1<0\), every sufficiently large single \(k\) identifies this one oval among all connected admissible planar rivals. None of the curve parameters varies with \(k\).

**What worked.** A single nonanalytic point on the illuminated side becomes accessible for every equal-data rival by the geometric-optics estimate. No perturbation, genericity assumption or knowledge of the rival's curvature enters.

**Where it stops.** The frequency threshold depends on the true body and on illumination, and is not evaluated numerically. The shadow side has different asymptotics. Rays confined to the illuminated exterior do not exclude additional disconnected obstacles in the shadow. An analytic illuminated wall provides no marked contact point for a nonnested rival.
