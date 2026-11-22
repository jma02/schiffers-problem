# Directional current and phase tests for nonzero connectedness

Let \(U=e^{ikd\cdot x}+w\) be the physical Dirichlet total field for a bounded \(C^2\) solid with connected exterior \(E\) in dimension \(N\ge2\). Put \(V=\{x\in E:U(x)\ne0\}\) and \(J=\operatorname{Im}(\bar U\nabla U)\). Every sufficiently distant point belongs to the same component of \(V\). These tests concern any possible bounded component \(A\) and require no symmetry of the true solid or of a rival.

## Experiment 1. Slice the conserved current, rather than excluding all its zeros

For a unit \(e\) with \(d\cdot e>0\) let
\[
 B_e=\overline{\{x\cdot e:\ x\in E,\ J(x)\cdot e<0\}}\subset\mathbb R .
\]
It is compact since \(J\to kd\) uniformly at infinity. **Every bounded component \(A\) of \(V\) satisfies \(p_e(A)\subset B_e\)**, where \(p_e(x)=x\cdot e\). Consequently if \(B_e\) contains no interval of length strictly greater than \(\pi/k\), \(V\) is connected. This criterion permits a nonempty reverse-current set and complex zeros.

Indeed \(J{\bf1}_A\), extended by zero to all of space, has distributional divergence zero. Cut off at \(|U|\le\eta\), equal to one above \(2\eta\), in the physical divergence identity. The test after restriction to \(A\) has compact support there because \(|U|\) is continuous and zero on the entire boundary of bounded \(A\), including portions on the soft wall. The cutoff error is bounded by \(C\int_{A\cap\{0<|U|<2\eta\}}|\nabla U|^2\to0\). For each real test of the single variable \(s=x\cdot e\), this identity shows that the \(L^1\) pushforward of \({\bf1}_A J\cdot e\) has zero distributional derivative, hence is zero because its support is bounded. Equivalently
\[
 \int_{A\cap\{x\cdot e=s\}}J\cdot e\,d{\cal H}^{N-1}=0
 \quad\hbox{for almost every }s .
\]
If an open interval inside \(p_e(A)\) missed \(B_e\), the integrand would be nonnegative throughout the corresponding open slab in \(A\). The zero slice flux forces \(J\cdot e\) to vanish on that nonempty open set. It is real analytic on the connected physical exterior and tends to \(k\,d\cdot e>0\) at infinity, a contradiction. Since \(p_e(A)\) itself is an interval this proves its inclusion.

The real or imaginary component of \(U\) on \(A\), extended by zero, is a nonzero Dirichlet eigenfunction on \(A\) at \(k^2\). Membership in \(H^1_0(A)\) follows by truncation on its strict sign sublevels and density. If the enclosing slab has width \(W\), the one-dimensional Dirichlet Poincaré inequality on each parallel line gives \(\|\partial_e f\|_2^2\ge \pi^2 W^{-2}\|f\|_2^2\). The remaining derivatives have strictly positive summed energy for a nonzero function boundedly supported in dimension \(N\ge2\). Thus \(W>\pi/k\) as claimed.

For several directions intersect the lifted bands \(p_e^{-1}(B_e)\). Each bounded chamber lies in one connected component of the intersection of their interiors, since \(A\) is open and connected. Such a component must have third Dirichlet eigenvalue at most \(k^2\), by zero extension of the two independent real chamber solutions and its positive lower ground state. With orthogonal directions the sum of the corresponding factors \(\pi^2/W_e^2\) gives a lower bound, also allowing an omitted direction as \(W_e=\infty\). The criteria imply that every equal-data soft rival is contained in the true solid because a path in the connected nonzero exterior cannot cross its zero wall. Either a strict third Dirichlet eigenvalue gap on the true solid or the established nonanalytic wall conditions can exclude the remaining nested rivals. [Containment and nested comparison](connected-field.md)

**What worked.** Conservation holds for the current of each chamber separately, on every affine slice rather than only after averaging over the whole chamber. A connected projection and the Dirichlet slab bound turn a direction of measured forward flow into a frequency-dependent test. **Where it stops.** The reverse-flow set can have a long projection even when the nonzero exterior is connected.

The current in this criterion is evaluated in the actual exterior, or in a common continuation region known to cover the portion being tested. For a specified candidate this is its ordinary direct field. A far-field column always supplies it outside an enclosing sphere; the criterion does not claim that this outer measurement alone identifies which interior points are fluid before a candidate or continuation region is supplied.

## Experiment 2. A nonsymmetric physical target with reverse current

In \(\mathbb R^3\) take a smooth solid with a straight blind bore parallel to \(d\). For all axial parameters in a fixed interval \(I\), its bore cross-section is a disk bounded by the true wall, and the pocket from its closed bottom to this disk has no other opening. Such a smooth solid can be obtained by revolving a smooth capped meridian bore, smoothing the lips beyond the chosen interval, and placing unequal bumps on remote exterior wall patches to destroy rotational symmetry. At every \(s\in I\), integration over the capped pocket gives zero flux of \(J\cdot d\) through the entire cross-section. The rest of its boundary is Dirichlet. Thus negative and positive flux densities occur somewhere over every open subinterval, for otherwise \(J\cdot d\) would vanish throughout an open bore segment and hence the whole physical exterior. This proves \(I\subset B_d\) at **every** \(k>0\).

For this fixed body and all sufficiently small \(k>0\), \(V\) is nevertheless connected by Experiment 1 itself. To give a uniform estimate, represent scattering by a Dirichlet single-layer density on the fixed true wall. The positive three-dimensional Laplace single-layer operator \(H^{-1/2}\to H^{1/2}\) is invertible on the smooth closed wall and the Helmholtz operator converges to it in norm as \(k\to0\). The incident trace is uniformly bounded. Thus the densities have uniformly bounded \(H^{-1/2}\) norm. Smooth elliptic regularity on this fixed wall also gives a uniform \(L^1\) density bound, either by the invertible maps \(L^2\to H^1\) at zero and sufficiently small \(k\) or by applying the smooth pseudodifferential parametrix to the smooth incident trace. Hence outside a fixed large enclosing sphere the free Green formula yields \(|w|\le C/r\), \(|\nabla w|\le C(k/r+r^{-2})\). It follows that \(J\cdot d=k+O(k/r+r^{-2})>0\) for \(r>C'/\sqrt{k}\), with fixed sufficiently large \(C'\). Thus the length of the entire reverse projection is at most \(2C'/\sqrt k<\pi/k\) for small \(k\). The strict third eigenvalue gap on this fixed true solid also holds then, giving unique one-wave identification against every soft rival. Rescaling transfers the example to any prescribed frequency. This example demonstrates the test with genuine reverse flow; its small-frequency uniqueness was also known by a separate argument.

Conversely at any fixed \(k\), choose the blind interval longer than \(\pi/k\). Apply the deterministic wall perturbation theorem on a remote outer boundary patch. Its sufficiently small nonzero perturbations have connected \(V\) and preserve the entire bore, so \(B_d\) still contains that long interval by the exact cross-section identity. This is an actual counterexample to the necessity of the single-direction slab test. [Patch-supported path opening](connected-field.md)

**What worked.** Zero current flux through a bore mouth is exact for the true scattering solution, even with an arbitrary nonsymmetric remainder of the obstacle. The small-frequency far bound gives a concrete class on which the sign test succeeds without pointwise current positivity. **Where it stops.** Strong reverse flow around bottlenecks cannot by itself prove a second wall.

## Experiment 3. The phase-energy measure on any bounded chamber

Set \(a=|U|>0\) on a bounded chamber \(A\). The image of its phase winding homomorphism \(\pi_1(A)\to\mathbb Z\) is \(g\mathbb Z\) for some \(g\ge1\). In fact \(g=0\) would give a global real lift \(\varphi\); apply \(\operatorname{div}J=0\) on \(A\) with \(\arctan(\varphi)\) and the preceding cutoff at small \(a\). This forces \(\int_A a^2|\nabla\varphi|^2/(1+\varphi^2)=0\), hence constant phase on an open set, incompatible with the traveling incidence. [Earlier winding argument](phase.md)

Lift the physical circle-valued phase through the degree-\(g\) circle covering, so \(U=a e^{ig\theta}\), with \(\theta:A\to\mathbb R/(2\pi\mathbb Z)\) of primitive winding. In particular it maps onto the whole circle. The finite measure \(a^2|\nabla\theta|^2\,dx\) pushes forward by \(\theta\) to **a positive constant \(c\) times ordinary angle measure**. Indeed \(J=g a^2\nabla\theta\), and testing its divergence against an arbitrary smooth periodic \(f(\theta)\) with the cutoff above gives zero integral against \(f'(\theta)\). This characterizes the uniform measure on the circle, and its mass is nonzero by analyticity at infinity.

There is also an exact shifted energy formula, for every smooth complex periodic \(f\):
\[
 \int_A (|\nabla(af(\theta))|^2-k^2|af(\theta)|^2)
        =c\int_0^{2\pi}\bigl(|f'|^2-g^2|f|^2\bigr)\,d\theta .
\]
The real part of the Helmholtz equation for \(ae^{ig\theta}\) is \(-\Delta a=(k^2-g^2|\nabla\theta|^2)a\). Test this locally with \(a|f(\theta)|^2\) times the same cutoff. The extra error is bounded by a constant times \(\int_{0<a<2\eta}|\nabla U|^2\) and tends to zero. Expanding the gradient, the mixed terms cancel and the remaining phase energy has the uniform pushforward already proved. The functions \(af(\theta)\) belong to \(H^1_0(A)\) by the same cutoff since their gradients are bounded by a constant times \(|\nabla U|\), and \(|af|\le C a\).

Thus the Dirichlet form on \(A\) has at least \(2g-1\) negative directions relative to \(k^2\), by taking Fourier frequencies \(|m|<g\). Frequencies \(\pm g\) supply the actual two zero modes \(U,\bar U\). The injection follows from surjectivity of \(\theta\) and positivity of \(a\). In particular \(\lambda_{2g-1}(A)<k^2\) and \(\lambda_{2g+1}(A)\le k^2\). Each of the \(2g\) disjoint open phase bands \(j\pi/g<\theta<(j+1)\pi/g\) is nonempty, since \(\theta\) is onto. In each band a nonzero real projection \(a\sin(g\theta)\) vanishes on the entire boundary, so its restricted zero extension is a valid Dirichlet test of quotient \(k^2\). Faber–Krahn yields the volume consequence
\[
 |A|\ge 2g\,\omega_N (j_{N/2-1,1}/k)^N .
\]
The familiar two-sign lower bound corresponds to \(g=1\). Higher winding divisibility of the *whole* phase map improves it independently of the number of holes or smoothness of chamber walls.

**What worked.** The weighted phase current fixes its circle pushforward exactly; this gives an explicit variational subspace and a higher spectral index at winding divisibility \(g\). **Where it stops.** The primitive case \(g=1\) remains possible for genuine bounded eigendomains. For example the first radial Dirichlet eigenfunction in angular order one times \(e^{i\phi}\) on a planar annulus has \(g=1\). Such local eigendomains do not by themselves specify a physical plane-wave scattering solution.
