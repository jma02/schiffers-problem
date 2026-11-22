# Low-frequency uniqueness from the extrema of the hard wall trace

For a fixed simply connected planar hard obstacle consider its normalized exterior conformal map
\[
z=f(t)=a t+a_0+O(t^{-1}),\qquad a>0,\quad |t|>1 ,
\]
regular and injective up to the wall. Suppose \(f\) is holomorphic on \(|t|>e^{-A}\) for some \(A>0\). Assume that a circle \(|t|=e^{-T}\), with \(0<T<A\), maps strictly outside a closed disk \(\overline B_R\) whose interior contains \(\overline D\). The disk can have any center.

**Theorem.** There is a \(k_0(D)>0\), uniform in incident direction, such that one prescribed plane wave at any \(0<k<k_0(D)\) identifies \(D\) among all admissible \(C^2\) hard competitors, including disconnected ones. Every conformal exterior Laurent polynomial with a nonzero negative-power term satisfies the hypothesis, regardless of critical-point degeneracies or repeated critical values. Indeed it tends uniformly to infinity at its pole \(t=0\). For a disk, the negative-power term is absent and the [separate disk proof](hard-disk.md) applies.

## Experiment 1. Track field extrema on the full needed part of the parameter surface

Translate to remove \(a_0\), and normalize the incident constant phase. With \(t=e^{s+i\theta}\), \(e^{i\alpha}\) the incident direction, put
\[
X(s,\theta)=2a\cosh(s)\cos(\theta-\alpha),\qquad L=\Re(e^{-i\alpha}f(t)).
\]
The difference \(X-L\) on the physical sheet is decaying and harmonic. The static total potential has zero \(s\)-derivative on the true wall and so equals \(X\).

Let \(U_k\) be the total field of \(D\) in these coordinates. Its continuation to the compact cylinder \([-T,S]\times S^1\) for any fixed \(S>0\) obeys
\[
\|U_k-1-ikX\|_{C^2([-T,S]\times S^1)}=O_{D,T,S}\big(k^2(1+|\log k|)^2\big),\qquad k\downarrow0 .
\tag{1}
\]
The implicit constant is uniform in \(\alpha\). Experiment 2 proves (1), including the needed continuation through critical points.

Consequently \(k^{-1}\Im U_k\to X\) in \(C^2\) on this compact cylinder. The only critical points of \(X\) are \((0,\alpha)\) and \((0,\alpha+\pi)\). Each is a nondegenerate saddle, with Hessian \(\operatorname{diag}(2a,-2a)\) or its negative. On the complement of two fixed small coordinate neighborhoods the gradient has a uniform positive lower bound, using angular translation to see uniformity in \(\alpha\). In each such neighborhood the gradient of \(k^{-1}\Im U_k\) has at most one zero. Indeed its derivative is uniformly close to the nonsingular constant Hessian at the saddle. On a convex coordinate neighborhood the mean-value integral of the derivative then gives a lower Lipschitz bound for the gradient map. One zero exists there on \(s=0\): the normal derivative there vanishes exactly by the physical Neumann condition, and the tangential derivative has opposite signs on the two sides of the nearby simple critical point of \(X|_{s=0}\). Thus **every** critical point of \(\Im U_k\) on the chosen compact cylinder lies on the true wall \(s=0\).

Let \(D'\) be an equal-data rival and \(u'_k\) its physical field. The fixed-shape low-frequency layer bound gives \(\sup_{\overline E_D}|u_k^s|<1\) for all sufficiently small \(k\); the phase-current comparison on the common exterior gives \(D'\subseteq D\). The threshold and bound are uniform in \(\alpha\). [Layer estimate and inclusion proof](hard-low-frequency-ovals.md)

Choose any connected component of \(\partial D'\). At a point \(p\) maximizing \(\Im u'_k\) on it, the tangential derivative of the trace vanishes, and the normal derivative vanishes by Neumann. Hence \(\nabla\Im u'_k(p)=0\), using physical \(C^1\) boundary regularity. The empty rival is excluded since a plane wave cannot have zero normal trace at the maximum support point of \(D\) in direction \(e^{i\alpha}\).

Choose \(S\) large enough that \(f(|t|\ge e^S)\) misses \(\overline B_R\). The inverse images of that disk in the closed annulus \(e^{-T}\le|t|\le e^S\) avoid both boundary circles. In this annulus only finitely many critical points lie over the disk, by compactness and isolated zeros of \(f'\). Choose exterior points \(z_n\to p\) avoiding their critical values. Each can be reached from a point in \(B_R\setminus\overline D\) on the exterior physical sheet by a path in \(E'\cap B_R\) avoiding those finitely many values. Indeed take a path in the connected \(E'\) from infinity, retain its final segment inside \(B_R\), and detour around any critical values there. The initial portion in a sufficiently thin collar inside \(\partial B_R\) is in the connected unbounded common exterior. The starting inverse of \(f\) is the true exterior branch there.

Each path lifts along \(f\) to the specified annulus: locally use the holomorphic inverse, and at any finite stopping parameter compactness of the allowed preimages plus regularity at its target value provides continuation. Equivalently the restriction over the regular values in \(B_R\) is a finite proper covering on this annulus. Along that single lift, \(U_k\) expressed through the successive local inverses solves the physical Helmholtz equation and agrees with \(u'_k\) by unique continuation from the starting exterior patch. A globally single-valued continuation of \(U_k\) in physical space is unnecessary.

Let \((s_n,\theta_n)\) be the endpoints of the lifts, and select a convergent subsequence to \(q=(s_*,\theta_*)\) in the compact annulus. The chain rule and conformality give
\[
|\nabla_{\rm cyl}\Im U_k(s_n,\theta_n)|
=|t_n f'(t_n)|\,|\nabla\Im u'_k(z_n)|\longrightarrow0,
\qquad t_n=e^{s_n+i\theta_n}.
\]
The first factor stays bounded on the compact annulus, and the second tends to zero by the physical extremum. Thus \(q\) is a critical point of \(\Im U_k\) with \(f(e^{s_*+i\theta_*})=p\), even if the limiting inverse value itself is ramified. As proved above \(s_*=0\), so \(p\) lies on the true wall. By nesting, this is a same-sided contact exposed to the unbounded common exterior. The [planar hard contact and propagation theorem](hard.md) fixes the complete true Jordan boundary as a rival boundary component. Connectedness of \(E'\) excludes any missing interior exterior point; one-sided \(C^2\) regularity then gives \(D'=D\).

**What worked.** Every compact rival hard wall has a critical point of one real phase component. The static potential has just two such points on the whole bounded portion of the parameter surface that can lift a rival extremum, and they persist on the physical wall. This removes the sign and rotational symmetry restrictions in the [individual critical-ray experiment](nonellipse-static.md).

**Where it stops.** An arbitrary analytic exterior map can lose its continuation before any suitable inner contour. Without compact inverse lifts a sequence of wall extrema could approach a singular end of the parameter surface. The estimate is for a fixed true shape and does not give a uniform radius bound over all maps. No estimate is asserted at arbitrary frequency.

## Experiment 2. Control the small remainder through the true wall

Write \(K(s,\theta)=|t f'(t)|^2\); the cylinder equation is \(\Delta_{\rm cyl}U_k+k^2K U_k=0\). The boundary condition reads \((U_k)_s(0)=0\). On every fixed *physical* collar \(0\le s\le L_0\) the remainder \(W=U_k-1-ikX\) is \(O_{D,L_0}(\varepsilon_k)\) in the uniform norm, where \(\varepsilon_k=k^2(1+|\log k|)^2\). To see this, on this compact physical region the incident wave is \(1+ikL+O(k^2)\). The exterior single-layer density is \(ik\sigma_1+O_D(k^2)\), where \(\sigma_1=(-I/2+K_0')^{-1}(-\partial_\nu L)\) has zero total charge by flux. On each fixed physical compact set including the boundary, the logarithmic small-argument expansion of the Helmholtz kernel gives \(S_k=S_0+c(k)\int(\cdot)+O_{D,L_0}(k^2(1+|\log k|))\) in the sup norm for continuous densities, with \(c(k)=O(1+|\log k|)\); \(S_0\) itself has bounded sup norm there. Thus \(S_0\sigma_1=X-L\) by exterior static Neumann uniqueness and decay. These estimates follow from the kernel and static inverse bounds proved in the [fixed-shape layer experiment](hard-low-frequency-ovals.md). All constants can be chosen independently of \(\alpha\).

The physical remainder satisfies
\[
(\partial_s^2+\partial_\theta^2+k^2 K)W=F,\qquad F=-k^2 K(1+ikX),\qquad W_s(0)=0 .
\]
Reflect \(W,K,F\) evenly across \(s=0\) on \([-L_0,L_0]\), preserving the weak equation. On a fixed physical collar and any angular complex strip of width \(A'<A\), \(K\) is holomorphic in the complexified angular variable and uniformly bounded. Indeed its holomorphic extension is the product of \(e^{s+i\theta} f'(e^{s+i\theta})\) and its coefficient-conjugate evaluated at \(e^{s-i\theta}\). Both arguments have modulus greater than \(e^{-A}\). Thus the Fourier coefficients of the reflected \(K\) and \(F\) have bounded sums with weight \(e^{A''|m|}\) for each \(A''<A'\), the latter sum being \(O(k^2)\).

Choose \(T<B<A''<A'<A\). Take \(L_0>S+1\) sufficiently large and \(0<\alpha_0<1\) with \(\alpha_0L_0=B\), increasing \(L_0\) if needed so \(\alpha_0(L_0-S)>0\). Use \(w(s)=\alpha_0(L_0-|s|)\). For the Fourier coefficient \(W_n\), the Green kernel for \(-\partial_s^2+n^2\) on the reflected interval is bounded by \(e^{-|n||s-s'|}/(2|n|)\) at nonzero \(n\). The homogeneous contribution from its endpoint values is \(O(\varepsilon_k)e^{-|n|(L_0-|s|)}\). Put
\[
H_M=\sup_{n,s}e^{w(s)\min(|n|,M)}|W_n(s)|.
\]
When multiplying the \(K_mW_{n-m}\) convolution by the weight, transfer to the earlier coefficient costs at most \(e^{\alpha_0 |n||s-s'|+B|m|}\). The angularly analytic forcing coefficients yield the corresponding \(O(k^2)\) weighted term. Integration against the scalar Green kernel gives a bound \(C\varepsilon_k+C(k^2H_M+k^2)/n^2\). The finitely many low modes are bounded by \(C\varepsilon_k\) from the physical sup estimate and the finite weight for them. Absorb the \(H_M\) term for all sufficiently high modes and let \(M\to\infty\). In particular
\[
|W_n(0)|\le C\varepsilon_k e^{-B|n|},\qquad W_n'(0)=0 .
\]
On physical compact subcollars \(0\le s\le S\) the same bounds retain a positive angular width; the mode equation bounds the second radial derivatives, and \(W_s(0)=0\) bounds the first. Polynomial losses in \(|n|\) are absorbed by shrinking the positive width. This proves the positive-side \(C^2\) estimate.

On the negative side use the original, unreflected \(K,F\). For \(0\le\tau=-s\le T\) propagate in the norm
\[
\sum_n e^{(b_*+T-\tau)|n|}\left(|W_n|+\frac{|W_n'|}{1+|n|}\right)
\]
with fixed \(0<b_*<B-T\). On this interval the width available from \(f\) for \(K,F\) is \(A-\tau\), which exceeds \(b_*+T-\tau\) by a fixed positive margin. Thus the respective weighted convolution norm of \(K\) and weighted forcing norm of \(F\) are bounded by constants and \(Ck^2\), uniformly in \(\tau\). The free one-dimensional mode propagation costs at most \(C_T e^{|n|(\tau-\sigma)}\) on the normalized pair, paid by the decrease in weights. Duhamel iteration yields a bound \(C\varepsilon_k\) throughout the strip, since the initial traces obey the stronger decay \(e^{-B|n|}\). The remaining positive width gives the angular derivatives, and the ODE gives the second radial derivative. The continued full field matches both physical Cauchy data at \(s=0\) and solves the analytic equation through the interface, hence is regular, including at any zero of \(f'\). This proves (1).

**What worked.** Estimating the inhomogeneous remainder on the outer collar preserves its small physical norm in the exponentially weighted trace. Losing a portion of the small power of \(k\) in a separate interpolation step is unnecessary here.

**Where it stops.** A \(C^2\) map without a holomorphic extension supplies no angular exponential weights in this calculation.

## Experiment 3. Test the extent of the conformal class

Every exterior Laurent polynomial with a pole at zero has a sufficiently small inner radius for the contour test. It can additionally be perturbed by any holomorphic Laurent tail sufficiently small uniformly on that inner contour and in a collar of the true boundary, provided exterior univalence and regularity persist. An explicit transcendental example is
\[
f(t)=t+\frac1{8t^2}+\epsilon(e^{1/t}-1),
\]
for every sufficiently small nonzero real or complex \(\epsilon\). At \(|t|=1/10\), the first two terms have modulus at least \(12.4\). The tail there has modulus at most \(|\epsilon|(e^{10}+1)\). For instance \(0<|\epsilon|\le10^{-5}\) places that whole inner image outside \(B_3\), while the physical unit-circle image is inside \(B_2\). The exterior difference estimate from \(|t^{-j}-u^{-j}|\le j|t-u|\) and \(\sum_{j\ge1}j/j!=e\) gives exterior univalence and regularity since \(1/4+|\epsilon|e<1\). Holomorphy on \(\mathbb C^*\) provides \(A>T=\log 10\). The theorem applies for this explicit range of shape coefficients, with a shape-dependent qualitative low-frequency threshold.

**What worked.** The critical-point argument uses only compactness of lifted points over the enclosing physical disk. An inner contour suffices even when the map has an essential singularity farther inward.

**Where it stops.** Laurent polynomials can approximate more general shapes on their boundary while the relevant inner contours or constants of (1) degrade; the individual thresholds do not imply a common frequency theorem by density.
