# A weak soft column excludes all convex hard rivals

Fix a ball for the true sound-soft obstacle and a compact positive frequency band. Every true sound-soft obstacle of sufficiently small relative capacity is identified by the full far field of its one plane wave among **all sound-soft rivals and all convex sound-hard rivals**, with unrestricted initial rival size and position. If the true soft obstacle is star-shaped, sufficiently small measured far-field norm alone suffices. The same holds for any other class satisfying the [small-column inverse capacity test](soft-capacity-compactness-audit.md). These conclusions also exclude up to \(n\) hard balls with arbitrary radii, placements and clearances in dimension \(n\ge2\).

## 1. Forward sign in a common physical normalization

Use \(I_\omega=e^{ik\omega\cdot x}\) and the following normalization shared by both types (their physical outgoing far amplitudes are the same dimensional constant times \(-F\)). With true total field \(U\) and incident direction \(d\), Green representation gives
\[
 F_{\rm soft}(\omega)=\int_{\partial D}\partial_\nu U\,\bar I_\omega,\qquad
 F_{\rm hard}(\omega)=-\int_{\partial D}U\,\partial_\nu\bar I_\omega.
\]
For the soft small-capacity class the [uniform equilibrium-measure expansion](capacitary-far-pattern.md) gives, for some fixed \(\epsilon>0\),
\[
              \Re F_{\rm soft}(d)\ge\epsilon\|F_{\rm soft}\|_2>0
\]
once capacity is sufficiently small, and the norm tends to zero with capacity. A weak small-capacity far pattern has a positive *real* forward signal of first order in its norm. [Star-shaped small-norm criterion](soft-star-small-column.md)

For any hard obstacle in a fixed enclosing ball \(B_T\), let \(w=U-I_d\) be its scattered field on \(\Omega=B_T\setminus\bar D\) and \(A_\Omega\) the outgoing truncated form. The homogeneous total Neumann condition and the plane wave give the exact sign-sensitive identity
\[
                 A_\Omega(w,w)=-\overline{F_{\rm hard}(d)}.
\]
Indeed the weak right side is \(\int_{\partial D} ik(d\cdot\nu)I_d\bar w\), and \(\int_{\partial D}d\cdot\nu=0\). Thus a hard pattern with the soft forward signature above requires a **nonpositive real** diagonal energy for its scattered field.

## 2. Compactness for a normalized hard field

Suppose a sequence of bounded convex hard obstacles in \(B_{T-2}\) produced matching weak soft columns. Put \(a_j=\|w_j\|_{H^1(\Omega_j)}>0\). On a fixed free outer collar the trace inequality is uniform, so boundedness of the outgoing form gives
\[
                C a_j^2\ge\Re F_j(d_j)\ge \epsilon\|F_j\|_2 .
\]
The normalized fields \(v_j=w_j/a_j\) therefore have far fields tending to zero, even if the physical near fields decay at a different rate. Extract \(k_j\to k>0\) and convex Hausdorff limit \(K\). As in the earlier compactness arguments, unit interior energy gives bounded traces on a free sphere; outgoing continuation supplies a larger free collar, compact smooth convergence there and a zero limit by the far field. Continuation off \(K\) gives local smooth convergence to zero throughout its connected complementary exterior.

If \(K\) has interior, compact subsets of that interior are eventually filled solid and therefore contain no normalized hard-field mass. If \(K\) has no interior it has zero volume. In both cases the only possible missing mass lies near the zero-volume convex boundary. On that inner enclosing region the normalized fields obey a uniform \(L^p\) bound for some \(p>2\): cut off near the obstacle and use the convex-exterior Sobolev inequality, with the \(L^4\) form when \(n=2\). Its derivation by coordinate-wise external rays applies in every dimension. Thus the mass in a shrinking boundary neighborhood tends to zero uniformly, and \(\|v_j\|_{L^2(\Omega_j)}\to0\). The normalized outer traces converge smoothly to zero. It follows that
\[
  \Re A_{\Omega_j}(v_j,v_j)=\|\nabla v_j\|_2^2-k_j^2\|v_j\|_2^2
       -\Re\langle\Lambda^+_{k_j}v_j,v_j\rangle\ \longrightarrow\ 1.
\]
This contradicts the nonpositive sign in experiment 1. Equivalently, for bounded convex hard obstacles at small nonzero far norm, the positive part of \(\Re F_{\rm hard}(d)/\|F_{\rm hard}\|_2\) tends to zero. [Uniform exterior Sobolev, including \(n=2\)](hard-thin-screens-all-dimensions.md)

The hard rival need not have been assumed enclosed. Small true soft capacity gives \(\|\nabla w_{\rm soft}\|<k/(2\sqrt n)\) on the entire exterior of a fixed large ball, uniformly in the band, by differentiating the free cutoff representation from the fixed true enclosing annulus. Choose an orthonormal basis \(e_i\) with \(|e_i\cdot d|=1/\sqrt n\) for every \(i\). If the hard rival extended past the box associated to the \(2n\) support directions, an extremal point in one of those directions would be reachable from infinity along the outward supporting ray, disjoint from the true body. Its Neumann condition would require \(|\partial_{e_i}w_{\rm soft}|=k/\sqrt n\) there, impossible. The fixed box encloses the entire initially unknown rival. The unrestricted same-type conclusion follows from the [soft capacity theorem](capacity.md).

**What worked.** The outgoing quadratic form at a hard wall has the opposite real forward sign. Weakly radiating normalized convex exterior fields have their mass in the gradient, enforcing positivity of that form. **Limitation.** A nonconvex geometry can retain normalized \(L^2\) mass in a nearly closed chamber. The proof does not exclude all hard rivals.

## 3. Several hard balls and isolated limiting contacts

The same argument works for up to \(n\) convex rival components whose subsequential Hausdorff limits intersect pairwise at only finitely many points. This includes up to \(n\) round balls, since a positive-radius pair with disjoint interiors meets at most at a single point and collapsed balls limit to individual points. The complement of the union of at most \(n\) compact convex sets is connected: at an exterior point strictly separate each set by an affine hyperplane through that point. For its at most \(n\) oriented normals one can find a nonzero direction having nonpositive inner product with all of them, by taking a nullspace direction when the normals do not span, or solving for all inner products equal to \(-1\) when they form a basis. A ray in that direction reaches infinity and misses the union.

Away from the finite contact set, use finitely many local cutoffs each supported where only one of the limiting convex sets is near, or none is near. The corresponding one-obstacle Sobolev inequality gives no mass concentration near those individual boundaries. At each contact \(p\) apply the [support-diameter inequality for up to \(n\) hard cores](mixed-small-diameter-independent-audit.md) to a cutoff of \(v_j\) in \(B_{2h}(p)\). It gives
\[
     \int_{B_h(p)\cap\Omega_j}|v_j|^2\le C h^2\|\nabla v_j\|_2^2+
                 C\int_{(B_{2h}(p)\setminus B_h(p))\cap\Omega_j}|v_j|^2 .
\]
At fixed small \(h\) the annulus is separated from every contact, so its mass tends to zero. Then let \(h\downarrow0\). This restores the global \(L^2\) compactness needed in experiment 2. No clearance lower bound is imposed on the balls.

**Limitation.** Intersections of positive dimension require further analysis. For example, two nearly parallel hard faces may enclose a thin fluid channel supporting \(H^1\)-bounded sequences with positive \(L^2\) mass.
