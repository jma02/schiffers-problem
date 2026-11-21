# One wave identifies every fixed rational planar hard oval at low frequency

Let the true sound-hard obstacle be the bounded Jordan solid whose normalized exterior Riemann map \(f(t)=a t+a_0+O(1/t)\), \(a>0\), is rational and regular through the closed exterior unit disk. There exists \(k_0(D)>0\), **uniform in the incident direction**, such that one prescribed traveling plane wave at each \(0<k<k_0(D)\) identifies this obstacle among **all** bounded admissible planar \(C^2\) hard obstacles with connected exterior. Competitors may be disconnected, resonant, and arbitrarily far from a convex class. This includes rational maps with poles at arbitrary locations in the open disk, in addition to exterior Laurent polynomials.

## Experiment 1. Classify the static common streamlines

Rigidly translate to set \(a_0=0\), and normalize the incident phase. Identify the unit incident direction with \(d\in\mathbb C\). The first two nonconstant orders of the continued field have the form
\[
 U_k=1+C(k,d)+ikX+k^2Y+o(k^2),\qquad
 X=a\Re Z,\qquad Z=\bar d\,t+d/t,\qquad
 Y=-|f(t)|^2/4+\Re H(t).
\]
The spatially constant term may involve \(k^2\log k\). The static Neumann condition gives a rational derivative \(H'\). Indeed in the physical exterior it is holomorphic with polynomial growth at infinity (allowing a logarithmic primitive for \(H\)); its difference from the incident harmonic quadratic derivative decays up to a radial logarithmic term. Put \(h=f^*(1/t)\), \(P=tH'\). On the circle,
\[
       P(t)+\overline{P(1/\bar t)}
               =\tfrac12 t\bigl(f'h-fh'\bigr).
\]
This follows from zero radial derivative of \(Y\). The reflected term supplies a meromorphic continuation through the disk, including its center. Thus \(H'\) is rational on the sphere. The spatial derivatives of both \(X\) and \(Y\) are single valued in the inner disk away from the finite poles, zero parameter, and any ordinary critical coordinate points used in change of variables. A possible additive real period of \(Y\) will play no role.

We claim that no regular interior common Neumann arc can lie on \(\Im Z=c\ne0\). The map \(t\mapsto Z\) has critical parameters only at \(\pm d\), both on the true circle. Since \(X=a\Re Z\), every common Neumann arc in its regular chart lies on a horizontal line in the \(Z\)-plane. Let \(F(Z)=f(t(Z))\) and set \(H_Z=H'(t)/Z'(t)\). On a horizontal arc the condition for the second static coefficient is \(\partial_{\Im Z}Y=0\). With a star denoting the coefficient conjugation of the chosen analytic branch, this gives the meromorphic identity
\[
 2\{H_Z(Z)-H_Z^*(Z-2ic)\}
 = F'(Z)F^*(Z-2ic)-F(Z)(F^*)'(Z-2ic).                    \tag{1}
\]
For example \(\partial_{\Im Z}(-|F|^2/4)=\tfrac12\Im(F'\bar F)\), while the harmonic part contributes \(-\Im H_Z\). This proves (1) first on the arc and then as an identity of algebraic functions.

The two independent quadratic function fields in (1) are
\[
 \mathbb C(Z)\bigl(\sqrt{Z^2-4}\bigr),\qquad
 \mathbb C(Z)\bigl(\sqrt{(Z-2ic)^2-4}\bigr).
\]
They have disjoint branch values if \(c\ne0\), hence their compositum has independent deck involutions \(\tau_1,\tau_2\). Equivalently their defining square classes are independent since each quadratic has simple zeros absent in the other. Apply \((1-\tau_1)(1-\tau_2)\) to (1). The left side vanishes, and with \(A=(1-\tau_1)F,\ B=(1-\tau_2)F^*(Z-2ic)\) the right side becomes \(A'B-AB'\). Neither \(A\) nor \(B\) is identically zero. In fact \(\tau_1\) sends \(t\) to \(d^2/t\), and \(f(t)=f(d^2/t)\) would identify distinct points of the physical unit circle. The conjugate statement applies to \(B\). Thus \(A/B\) is a nonzero constant by its zero derivative on a connected algebraic surface. But \(\tau_1\) negates \(A\) and fixes \(B\), a contradiction.

The remaining level \(\Im Z=0\) in \(0<|t|<1\) is precisely the diameter in the incident direction, with the origin removed: writing \(t=d r e^{i\phi}\) gives \(\Im Z=(r-r^{-1})\sin\phi\). The proof allows a true symmetry streamline on that diameter.

**What worked.** One static field is a coordinate. Taking the two independent quadratic sheet differences removes both harmonic terms in the other field, and leaves a Wronskian that cannot vanish. This treats all rational coefficients, including real-symmetric geometries with vanishing logarithmic residues. **Where it stops.** The two-function-field calculation uses rationality of \(f\) and \(H'\). An arbitrary analytic germ need not belong to the indicated quadratic fields.

## Experiment 2. Force a rival wall to meet a fixed regular path

If the conclusion were false, take \(k_j\downarrow0\), \(d_j\to d\) after a subsequence, and distinct equal-data competitors \(K_j\). The [fixed-shape phase-current argument](hard-low-frequency-ovals.md) gives \(K_j\subseteq D\), uniformly for small \(k_j\). Planar contact excludes touching unless the obstacles coincide. The [uniform fixed-wall collar theorem](low-k-limit.md) then puts every remaining \(K_j\) outside a common neighborhood of the true wall on its inner side, that is, \(\bar K_j\) misses a fixed tubular neighborhood of \(\partial D\). This theorem uses only the true analytic Jordan shape, regardless of the number of rival components.

If \(f\) is affine it describes the disk, already determined at every frequency. Otherwise \(f\) has a pole at some \(b\) in the open unit disk, since its only exterior pole is its simple pole at infinity. Choose a fixed piecewise analytic path \(\gamma\) starting on the unit circle and thereafter in *one* open half of the unit disk cut by the diameter in direction \(d\), ending at a point \(t_1\) near \(b\) where \(f(t_1)\) is in the physical exterior of \(\bar D\). If \(b\) belongs to the diameter, including \(b=0\), take \(t_1\) on either side sufficiently near it. If \(b\) lies in an open half, use that half. The path is compact and avoids \(0\), all poles, all zeros of \(f'\), and the diameter including at its initial endpoint. It can be chosen piecewise smooth with a short regular initial portion through the fixed collar. The endpoint is a *different* preimage of its physical value from the true conformal exterior preimage, since \(|t_1|<1\).

For each \(K_j\), let \(\Omega_j\) be the component of \(f^{-1}(\widehat E_{K_j})\) containing infinity. By [the nested rational inverse-map theorem](joint-exterior-winding.md), including for a disconnected \(K_j\), \(f\) maps \(\Omega_j\) univalently onto the spherical physical rival exterior. The true closed exterior unit disk belongs to \(\Omega_j\). Its complement therefore has a first contact with \(\gamma\) before or at \(t_1\): if \(t_1\) were in \(\Omega_j\), the exterior physical preimage of \(f(t_1)\) would give a different preimage in that same univalence domain. In fact \(t_1\) is in the open preimage of the physical rival exterior on another component. At the first contact \(t_j\), the preceding path is in \(\Omega_j\), \(f'(t_j)\ne0\), and \(f(t_j)\in\partial K_j\). The regular local inverse and the preceding path identify the physical rival solution with the continued chart field on its exterior-side patch there. Pass to a subsequence \(t_j\to t_*\) on the fixed path. The uniform true-wall collar keeps \(t_*\) away from the initial endpoint, so it is in the open half-disk and \(\Im Z(t_*)\ne0\).

On the fixed path and on a fixed chart neighborhood of its limiting parameter value, the differentiated low-frequency expansion of Experiment 1 holds with uniform \(o(k^2)\) error, including two spatial derivatives. The local physical expansion is [the fixed-shape layer expansion](low-k-limit.md). Its path transport follows either by [the one-sided Neumann Goursat continuation](rational-map-infinite-monodromy.md) or the explicit [characteristic Volterra kernel](hard-rational-all-rivals.md). All paths here stay in the open inner disk after starting. The separated physical layer on its given edge has its differentiated compact-path small-\(k\) expansion; the entire Riemann kernels on the fixed continuation path have uniformly convergent Picard expansion and start at \(1+O(k^2)\). The same bounds hold in small complex endpoint neighborhoods, and Cauchy estimates give the derivatives. The error and all compact constants can be taken uniform for \(d_j\to d\): the plane-wave data and their fixed-order derivatives are uniform on the direction circle, while the fixed-domain boundary inverse and the Volterra kernels do not depend on that direction. In particular the vector fields
\[
       k_j^{-1}\nabla\Im U_{k_j}\longrightarrow\nabla X,\qquad
       k_j^{-2}\nabla\Re U_{k_j}\longrightarrow\nabla Y
\]
converge in \(C^1\) on a small disk at \(t_*\), using the branch reached along the path. Additive period constants in \(Y\) do not change these limits.

The first limiting gradient is nonzero at \(t_*\). Its short trajectory is the limit of trajectories through \(t_j\) of the first scaled vector fields. Each of those trajectories stays on the lifted rival wall while it is in the small inverse patch: it starts tangent by the Neumann condition, both physical gradients remain tangent by local equality on overlapping exterior-side boundary charts, and uniqueness of the smooth tangent flow preserves that wall. The same exterior branch remains valid through this patch, since \(f'\) is nonzero there and the field is analytically continued across it. Hence the second scaled gradient is tangent along each of these trajectories. Passing to the limit gives a common static Neumann arc through \(t_*\). By conformality of \(t\mapsto Z\) it lies on the line of height \(\Im Z(t_*)\ne0\), which Experiment 1 excluded. This contradiction proves the theorem.

**What worked.** A point near a true pole returns to physical exterior on a different inverse sheet. A single path to that point therefore must meet every nested rival. The path can stay in one static half-disk and avoids all singular ends, including when a rival has an arbitrarily thin neck. **Where it stops.** The threshold is qualitative and shape-dependent. The argument relies on a rational chart and the small-\(k\) field expansion, so it does not yield unrestricted uniqueness at general frequency for that whole class.
