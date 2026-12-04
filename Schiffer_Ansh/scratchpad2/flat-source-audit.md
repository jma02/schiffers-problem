# Affine reflection tests for one complex soft far field

Let \(n\ge2\), \(k>0\), \(p(x)=e^{ik d\cdot x}\), and \(U=p+w\) be the physical total field of a nonempty bounded \(C^2\) sound-soft obstacle \(W\) with connected exterior. Let \(F\) be its complex far column in the convention \(w(r\omega)=r^{-(n-1)/2}e^{ikr}(F(\omega)+O(r^{-1}))\). Rellich and the nonzero incident boundary value imply \(F\ne0\).

## 1. Can the scattered wave be odd about a plane?

Write \(H=\{x\cdot\nu=b\}\), \(\sigma x=Rx+2b\nu\), \(R=I-2\nu\nu^\top\). If also \(W\) itself is connected, the scattered wave cannot satisfy \(w(\sigma x)=-w(x)\) throughout a neighborhood of infinity, for *any* \(H\).

Indeed this parity gives \(w=0\) on the far part of \(H\). If \(\overline W\) meets \(H\), take a line in \(H\) through a point of contact and take the first contact point when traversing the line from infinity. The preceding open half-line is in the physical exterior. The restriction of \(w\) to that half-line is real analytic and vanishes on its far tail. It vanishes all the way to the contact. Continuity of the physical Dirichlet solution there contradicts \(w=-p\ne0\). This part works for any number of obstacle components.

If \(\overline W\) misses \(H\) and \(W\) is connected, the compact obstacle is contained on one side a positive distance from \(H\). Analyticity on the entire plane now gives \(w|_H=0\). Take the physical scattered wave on the empty side and extend it oddly through \(H\). This gives an entire Helmholtz solution by odd reflection of a zero Dirichlet trace. For example the reflected function matches normally across the plane to first order and solves the equation weakly. It agrees with \(w\) in a full neighborhood of infinity by the assumed parity (use the complement of a large reflection-invariant ball centered on \(H\)). It is therefore outgoing and zero. This contradicts \(F\ne0\). The same argument works whenever the whole obstacle is on one side.

Now suppose a real *entire Helmholtz solution* \(f\) equals \(\Re(\alpha U)\) on the physical exterior for some \(\alpha\ne0\), and vanishes on a relatively open patch of \(H\). Analyticity along \(H\) and uniqueness for analytic Cauchy data give \(f=-f\circ\sigma\) everywhere: \(f+f\circ\sigma\) has both Cauchy traces zero. The standing incident part \(a=\Re(\alpha p)\) tends to zero along \(H\) at infinity, since \(f=0\) there and \(w\) decays. Any nonzero tangent wave vector would give an unbounded sequence along a tangent direction where \(a=|\alpha|\). Thus \(d=\pm\nu\), and the constant trace on \(H\) must vanish. Consequently \(a\) too is odd about \(H\). On a full outer region \(\Re(\alpha(w+w\circ\sigma))=0\). The sum is outgoing. An outgoing solution with vanishing real part in an outer region is zero there: along every direction take two sequences of radii with \(e^{ikr}=1,i\) to recover its whole far field, then apply Rellich. Hence \(w\) is odd near infinity.

**What worked.** A nonvanishing traveling incident value furnishes a contradiction at the first material contact, even for a plane tangent at one point. The argument rules out the hypothesized entire quadrature with a planar nodal patch for any connected soft obstacle, independently of how one proposes to generate its column.

**Where it stops.** A disconnected obstacle can have components in both open halfspaces while its closure avoids the plane. The empty-halfspace reflection in the second case then lacks its required domain. The preceding flat-patch implication still forces odd scattered parity in that case.

## 2. Distance to compact plane-source patterns

On complex \(L^2(S^{n-1})\) the reflected field has column
\[
 (T_H F)(\omega)=e^{-2ikb\,\omega\cdot\nu}F(R\omega).
\]
This follows by expanding \(|\sigma(r\omega)|=r-2b\,\omega\cdot\nu+O(r^{-1})\). The operator is a unitary involution, and hence self-adjoint. Write \(P_\pm=(I\pm T_H)/2\).

A compact \(H^{-1}(\mathbb R^n)\) source supported on \(H\) is reflection-even. Its action depends only on the \(H^{1/2}\) trace there: a zero-trace \(H^1\) test can be approximated from the two halfspaces by functions supported off the plane. In particular its outgoing potential and far field are even under spatial and twisted angular reflection, respectively. [Earlier flat-charge argument](../scratchpad/affine-screen-collapse-properness.md)

The closure in \(L^2(S^{n-1})\) of the resulting far fields is exactly \(\operatorname{ran}P_+\), even if all source densities must be smooth and supported in any *fixed nonempty open footprint* in \(H\). Center coordinates on the plane by first multiplying the pattern by \(e^{ikb\omega\cdot\nu}\). In these coordinates the angular reflection is ordinary reflection. The radiating monopole pattern for tangential density \(\phi\) is a nonzero dimensional constant times \(\widehat\phi(k\omega_{\rm tan})\). If an even \(L^2\) function is orthogonal to all these patterns, its Herglotz integral restricted to the plane vanishes on the footprint. This is the Fourier transform of the finite pushforward measure from the sphere under \(\omega\mapsto k\omega_{\rm tan}\), with the orthogonal function or its conjugate as density. It is entire in the tangential variables, hence vanishes identically. Fourier uniqueness for finite measures and the two-to-one projection on the two hemispheres give zero even density almost everywhere. The equator has zero surface measure. This proves density and the exact formula
\[
 \inf_{\substack{\mu\ {\rm compact},\ {\rm supp}\,\mu\subset H\\\mu\in H^{-1}}}
 \|F-F_\mu\|_2=\|P_-F\|_2.
\]
No norm bound on the source is imposed. In particular the flat-quadrature hypothesis of experiment 1 gives distance **\(\|F\|_2\)** to sources on its nodal plane, even without connectedness of \(W\).

There is a complementary quantitative consequence for every connected \(W\), with *no* quadrature-extension hypothesis. Its datum has strictly positive distance to the union of the odd angular subspaces over all affine planes:
\[
 \inf_{\nu\in S^{n-1},\,b\in\mathbb R}\frac12\|F+T_H F\|_2>0 .
\]
For each fixed plane, a zero norm would make \(w+w\circ\sigma\) outgoing with zero far field, contradicting experiment 1. The norm is continuous in the normal and offset. As \(|b|\to\infty\), \(\langle F,T_H F\rangle\to0\) uniformly in \(\nu\). To prove uniformity by contradiction, pass to a subsequence of normals converging to \(\nu_*\) and choose rotations tending to the identity carrying \(\nu_*\) to them. After changing variables by these rotations the amplitudes in the integral converge in \(L^1\), and the oscillatory frequency points in the fixed \(\nu_*\) direction. The limit amplitude pushed forward by the spherical height coordinate has an \(L^1([-1,1])\) density, including in dimension two, by spherical slicing. The Riemann–Lebesgue lemma finishes the proof. The squared distance tends to \(\|F\|_2^2/2\) at unbounded offsets. Compactness on bounded offsets now gives positivity.

**What worked.** The orthogonal projections give exact distances using the specified complex column. A factor of \(\omega\cdot\nu\) multiplies the even footprint patterns for normal dipole layers; their closure is the odd subspace by the same orthogonality argument. The strictly positive second bound therefore also excludes approximation by pure dipole layers with arbitrary affine supporting planes.

**Where it stops.** Normal derivatives of delta layers are outside ambient \(H^{-1}\) and belong to the dipole test only. The ordinary monopole-source distance can be zero for an even column. Angular density of available sources does not ensure realization by a bounded source norm or by a particular soft screen.

## 3. Locate all exact parity planes from the column

An explicit point determined by the measured complex data lies on *every* exact even or odd plane. For a nonzero \(C^1\) far field define
\[
 Q=\int_{S^{n-1}}|F|^2(I-\omega\omega^\top)\,dS,\quad
 c_F=-\frac1k Q^{-1}\int_{S^{n-1}}\Im(\overline F\nabla_SF)\,dS .
\]
The quadratic form \(Q\) is positive definite since for each nonzero vector \(v\) its integrand on \(v\) is positive wherever \(F\ne0\) and \(\omega\ne\pm v/|v|\). Expanding the squared norm shows \(c_F\) uniquely minimizes \(E_F(c)=\int|\nabla_S(e^{ikc\cdot\omega}F(\omega))|^2\,dS\). Reflection and spherical change of variables give \(E_{T_HF}(c)=E_F(\sigma c)\). If \(T_HF=\pm F\), the unique minimizer is fixed by \(\sigma\). Thus \(b=\nu\cdot c_F\). In the planar-zero-quadrature hypothesis the only possible plane is \(d\cdot x=d\cdot c_F\).

**What worked.** The center uses the phase gradient without dividing by \(F\), so angular zeros cause no singular integrals. It eliminates the offset from the exact affine mirror test.

**Where it stops.** Passing through this point is necessary for exact parity. The offset minimizing an *approximate* projection distance need not satisfy the same formula.
