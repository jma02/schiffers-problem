# A nonaxial plane wave distinguishes sound-hard obstacles with common rotational symmetry

**Theorem.** Let \(N\ge2\), let \(L\) be an affine subspace of codimension two, and let \(D_1,D_2\) be bounded \(C^2\) sound-hard obstacles with connected exteriors, both invariant under the circle of rotations in \(L^\perp\) fixing \(L\) pointwise. Fix any \(k>0\). A single plane wave of direction \(d\) with nonzero projection onto the rotating two-plane distinguishes \(D_1,D_2\), unless they are equal. In dimension three these are arbitrary obstacles of revolution about a common axis, at any nonaxial incidence. No regularity of the intersection or difference of the two obstacles is assumed. This gives a nonaxial alternative for a true spheroid against all common-axis hard rivals.

## 1. Isolate a high azimuthal Fourier mode of the measured field

Translate the origin onto \(L\), and write \(g_\theta\) for the one-parameter rotations and \(\rho=\operatorname{dist}(x,L)\). For any integer \(m\), apply the projection

\[
  u_{j,m}(x)=\frac1{2\pi}\int_0^{2\pi}e^{-im\theta}u_j(g_\theta x)\,d\theta
\]

to the total field of \(D_j\). Invariance of the obstacle puts every integrand on the same physical exterior, and commutation of rotations with the Euclidean Neumann condition gives a homogeneous Neumann condition for \(u_{j,m}\) on each whole wall. The projected scattered field is outgoing. By Rellich and unique continuation the total fields agree throughout the unbounded component \(G\) of the common exterior. This component is rotation invariant (every rotation fixes its unique unbounded-component property), so \(u_{1,m}=u_{2,m}\) throughout \(G\), using only the original single-incidence datum.

Each mode satisfies \(u_{j,m}(g_\theta x)=e^{im\theta}u_{j,m}(x)\). The derivative along the orbit has norm contribution \(|m u_{j,m}|/\rho\). In any bounded region \(\rho\le R\),

\[
 |\nabla u_{j,m}|^2-k^2|u_{j,m}|^2
 \ \ge\ (m^2/R^2-k^2)|u_{j,m}|^2
\]

almost everywhere. Its incident part is nonzero for *every* \(m\), by the Fourier–Bessel expansion of \(e^{ik\rho |d_\perp|\cos\theta}\), whose \(m\)-th coefficient is a nonzero constant phase times \(J_m(k\rho|d_\perp|)\). It is an entire Helmholtz solution. If the total mode vanished on an exterior open set, connectedness and unique continuation would make this nonzero entire incident mode equal to the negative of an outgoing field near infinity. An entire outgoing Helmholtz solution is zero, by the imaginary flux identity and Rellich's lemma. This proves every total mode is nontrivial on every exterior open subset. [Plane-wave Jacobi–Anger expansion](https://dlmf.nist.gov/10.12)

## 2. A zero-flux discrepancy identity without Neumann spectral compactness

Choose a ball \(B_R\), centered on \(L\), strictly enclosing both obstacles with an outer collar. For each \(j\) and each \(m\) consider the real flux \(X_j=\Re(\overline{u_{j,m}}\nabla u_{j,m})\). Its divergence is \(|\nabla u_{j,m}|^2-k^2|u_{j,m}|^2\), and its normal component on \(\partial D_j\) is zero. Integrating over \(B_R\cap E_j\), where \(E_j=\mathbb R^N\setminus\bar D_j\), leaves only the outer-sphere flux.

Integration over \(B_R\cap G\) gives exactly the same outer flux. Here is a justification for a potentially nonsmooth common exterior. Its topological boundary is contained in \(\partial B_R\cup\partial D_1\cup\partial D_2\), since components are relatively closed in the open, locally connected intersection of the exteriors. This is a finite union of compact smooth hypersurfaces of finite \((N-1)\)-measure, so the bounded open set \(B_R\cap G\) has finite perimeter. Its measure-theoretic exterior unit normal on the reduced boundary agrees up to sign almost everywhere with a normal to the containing smooth wall or outer sphere. This follows from agreement of approximate tangent planes of rectifiable sets at almost every common point. At a point on the \(j\)-wall use the homogeneous condition; at a point on the other wall in \(E_j\), the gradients agree with the other field upon approach from \(G\). Multiple-wall intersections with distinct tangent planes have \((N-1)\)-measure zero. Common points with the same tangent plane again have zero flux regardless of which side occurs.

The Gauss–Green formula applies to the flux up to these reduced boundaries. For example, fixed-domain Neumann regularity on a bounded \(C^2\) wall gives \(u_{j,m}\in W^{2,q}\) locally up to it for finite \(q>N\), by local \(W^{2,q}\) elliptic estimates and bootstrap. Thus \(X_j\) has a local \(W^{1,q}\) extension through its own wall. Smooth approximants of an extension on the compact truncation converge both in \(W^{1,q}\) and uniformly, so ordinary finite-perimeter Gauss–Green passes to this flux. A field of the other candidate is only needed for equality of the limiting traces from \(G\). [Finite-perimeter criterion](https://msp.org/apde/2020/13-5/apde-v13-n5-p07-p.pdf), [Chen, Torres and Ziemer, Gauss–Green theorem](https://arxiv.org/abs/0709.3673)

Subtracting the two integrals for the same \(j\) gives the exact identity

\[
 \int_{(E_j\setminus G)\cap B_R}
        \big(|\nabla u_{j,m}|^2-k^2|u_{j,m}|^2\big)=0.
\]

The bounded discrepancy is inside \(B_R\). If the obstacles differ, regular openness gives a nonempty open subset of the interior of one obstacle in the exterior of the other. This subset lies in \(E_j\setminus G\) for the appropriate \(j\). Take an integer \(|m|>kR\). The positive pointwise estimate forces \(u_{j,m}=0\) throughout that open subset, contrary to Experiment 1. This proves the theorem.

**What worked.** A common rotation separates angular order directly on each true exterior. For high order the centrifugal term gives strict pointwise positivity on the bounded disagreement, so no discreteness assertion for a Neumann Laplacian on a cusp is needed. The argument also admits disconnected obstacles. **What fails for an unrestricted nonaxial rival.** Projecting a field in the rotation parameter requires every orbit point to remain in the same exterior and every rotated normal to remain a wall normal. These properties are not known for an arbitrary rival of a nonaxially illuminated spheroid.

## 3. Soft and hard boundary conditions can also be distinguished

The same argument applies if each obstacle has a homogeneous boundary condition of unknown type, Dirichlet or Neumann. The rotation projection preserves both types, and both impose \(\Re(\bar u_m\partial_\nu u_m)=0\) on the relevant wall. All discrepancy-energy identities above remain valid even when the two obstacles have different types. Once the shapes have been identified, mismatched types on any relatively open known wall portion would make the common exterior total field have zero Cauchy data there, contradicting continuation and nonzero incidence. This also allows a constant but unknown soft/hard type on each connected boundary component: the connected rotation group fixes each member of the finite set of components.

The one-oblique-incidence sound-soft axisymmetric setting is also studied by Borges and Lai. The present flux proof handles both homogeneous types, their comparison, and arbitrary \(C^2\) disagreement geometry. [Borges and Lai, *Inverse scattering reconstruction of a three dimensional sound-soft axis-symmetric impenetrable object*](https://arxiv.org/abs/2005.01541)
