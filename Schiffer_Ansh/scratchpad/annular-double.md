# The annular double and a nonsymmetric algebraic-arc exclusion

Fix one positive \(k\) and a single incident plane wave in the plane. There are two limits on the conformal-double strategy for a pair of analytic nested Dirichlet walls. The fourth normal derivative prevents physical odd reflection across any curved open arc. A fixed finite angular subspace for the conformal operator requires the actual walls to be concentric circles or confocal ellipses.

There is also a positive result for nonsymmetric, nonseparable true shapes. Suppose their conformal exterior parametrization is
\[
 f(t)=a t+a_0+\sum_{\ell=1}^{p}b_\ell t^{-\ell},\qquad a b_p\ne0,\quad p\ge1 ,
\]
one-to-one and regular on \(|t|\ge1\), and set \(m=p+1\). For either homogeneous boundary condition, full complex far-field data from the specified single wave distinguish this true obstacle from every rival having an open arc on either of the following curves:

* Any polynomial lemniscate \(|P(x+iy)|=R\), with \(P\) a nonconstant complex polynomial and \(R>0\). In particular this includes every circular arc.
* Any complex-projectively-smooth irreducible plane algebraic curve of degree greater than \(m^2\) containing a real boundary arc.

These assertions allow arbitrary remaining rival walls, arbitrary nesting, and repeated true critical points or critical values. The second degree cutoff can be lowered to \(\min(m^2,4m-2)\) by the refinement below. The earlier [ellipse argument](ellipse-algebraic-arcs.md) separately handles every projectively smooth rival degree at least three when the true shape is a noncircular ellipse.

## 1. The first defective jet of ordinary odd reflection

Map a periodic strip \(0<s<L,\ \theta\bmod 2\pi\), conformally to the physical annulus by \(F(s+i\theta)\). For analytic Jordan walls the conformal map extends through the boundary as a local regular conformal map. The physical equation is \(U_{ss}+U_{\theta\theta}+V U=0\), with \(V=k^2|F'|^2\). On a zero wall level \(s_0\) write \(q=U_s(s_0,\theta)\). Differentiating the PDE and the wall identity yields
\[
 U_{ss}=0,\quad U_{sss}=-q_{\theta\theta}-Vq,\quad U_{ssss}=-2V_s q
 \quad\text{at }s=s_0 .
\]
The last equality uses \((U_{ss})_{\theta\theta}=0\). The signed curvature of the parametrized wall \(F(s_0+i\theta)\) is \(\kappa=\Re(F''/F')/|F'|\), in the increasing-\(\theta\) convention. Therefore \(U_{ssss}=-4k^2\kappa |F'|^3 q\).

The physical field has zero Dirichlet trace and nonzero Cauchy normal trace on an open dense part of every wall patch, by uniqueness from zero Cauchy data and its nonzero incident behavior. On any arc with curvature nonzero somewhere this fourth derivative is not identically zero. Ordinary odd reflection demands its identical vanishing. In particular the **actual pure-plane-wave scattering solution for a disk**, at any \(k,d\), fails physical odd reflection in its annular log coordinate: its fourth jet is \(-4k^2a^2 q\) at radius \(a\). This uses the prescribed incident wave itself. Reperiodizing a whole shell by reflecting \(V\) as well yields a legitimate weak solution with the even-folded coefficient; the normal derivative of that coefficient changes sign at each seam. Its compact doubled PDE does not supply the continuation entering the outgoing far field.

In fact the only boundary arcs admitting physical odd reflection of a nonzero total field in these coordinates are straight. Necessity follows from the curvature formula. For sufficiency on a straight segment, the conformal map itself satisfies Schwarz reflection into the reflected physical plane, and the ordinary Euclidean odd Dirichlet reflection gives the desired local identity.

**What worked.** The error occurs already in a finite normal jet and can be checked on a bounded obstacle illuminated by a genuine single plane wave.

**Where it stops.** Nonlocal reflection formulas for Helmholtz fields remain possible. Closed-wall periodicity of a different, folded PDE supplies no radiation or spectrum result on the Euclidean continuation.

## 2. Classify the angular separation needed for the ellipse argument

Suppose the angular operators \(A_s=-\partial_\theta^2-V(s,\theta)\) all preserve some common nonzero finite-dimensional subspace of smooth angular functions on a strip interval. Their differences act there by multiplication by \(V(s,\theta)-V(s_0,\theta)\). Every such multiplication has a complex eigenvector in the subspace. Since the eigenvector is continuous and nonzero on an open arc, real analyticity in \(\theta\) makes the multiplier constant on the entire circle. Thus \(V(s,\theta)=a(s)+b(\theta)\).

Write \(F'(\zeta)=\sum c_n e^{n\zeta}\). Its mean coefficient \(c_0\) vanishes since \(F\) is single-valued and periodic. For a nonzero angular frequency \(d\), the Fourier coefficient in \(|F'|^2\) is \(\sum_n c_n\bar c_{n-d}e^{(2n-d)s}\). Independence of \(s\) forces \(c_n\bar c_{n-d}=0\) unless \(2n=d\), by Laurent uniqueness on the convergence annulus. Thus every distinct pair of nonzero exponents in the support are opposites. Integrating gives \(F=\alpha+\beta e^{n\zeta}+\gamma e^{-n\zeta}\) for a positive integer \(n\), allowing a missing term. Univalence around a full \(2\pi\) period forces \(n=1\). The physical walls are concentric circles or confocal ellipses, by the elementary Joukowski parametrization (rotations and translations allowed).

One restricted cutoff survives outside this list. If the pair has a common rotation symmetry of order \(M\) and the conformal parametrization satisfies \(F(s+i(\theta+2\pi/M))=e^{2\pi i/M}F(s+i\theta)\) about the common center, \(V\) is \(2\pi/M\)-periodic. This equivariance holds for an annular map with boundary orientations preserving that symmetry: its conjugate on the round annulus is a rotation, and the step agrees up to the orientation of parametrization. In particular it holds directly for \(f(t)=at+bt^{1-M}\). The projection of the physical field into each of the \(M\) cyclic characters is nonzero. Otherwise the corresponding nontrivial complex linear combination of \(M\) rotated incident plane waves would be purely outgoing on the inner obstacle exterior, by continuation of the field projection from the shell. Distinct plane waves are independent modulo outgoing decay, as one sees by ball-averaging squared modulus at infinity. In the character with minimum Fourier order \(\ell=\lfloor M/2\rfloor\), separation of the *free* strip energy gives
\[
 k^2\max_{\overline{\rm strip}}|F'|^2
 \ \ge\ (\pi/L)^2+\ell^2
\]
as a necessary condition for a Dirichlet collision. Indeed the projected shell field has zero trace at both levels, and its angular Fourier frequencies are all of modulus at least \(\ell\). Alternatively enclose both physical obstacles in a disk of radius \(B\) about the symmetry center. Zero extending the character component from the shell to the disk and using the radial Dirichlet energy gives \(kB\ge j_{\ell,1}\), with strict inequality when the shell omits an open part of the disk, by unique continuation for equality in the Rayleigh bound in that character. Both tests concern the single attained incident direction and unperturbed shapes.

**What worked.** Full finite angular invariance characterizes the conic coordinate systems. Finite cyclic symmetry of a nonconic shell still forces a nonzero high angular class and gives an explicit frequency and geometry criterion.

**Where it stops.** The absence of a common invariant angular subspace does not itself preclude an isolated global shell eigenfield with a particular angular dependence.

## 3. Replace reflection by complex characteristic estimates

For the finite Laurent conformal map in the statement write \(z=x+iy,\ w=x-iy\), \(z=f(t),\ w=f^*(s)\), where the star conjugates coefficients. The independent parameters \(t,s\) are nonzero. The scattered and total fields extend to entire functions in \((\log t,\log s)\).

Here are the details needed beyond the [real-coordinate continuation](algebraic.md). On the physical cylinder \(S=\log|t|\), the conformal potential is analytic and has finitely many angular Fourier coefficients \(v_j(S)\), entire in the complex variable \(S\). The real positive outer collar of every finite width and the homogeneous total boundary condition give wall Fourier Cauchy coefficients decaying faster than \(e^{-b|n|}\) for every \(b\), by odd/even reflection of both field and metric and finite-band Green estimates in that note. Only this trace estimate uses the reflected coefficient. For the original coefficient, extend on any chosen complex \(S\)-disk using the Fourier system \(u_n''-n^2u_n=-\sum_j v_j(S)u_{n-j}\). The free fundamental matrix on \((u_n,u_n'/(1+|n|))\) grows at most \(C_T e^{|n||S-S'|}\) along straight paths of length at most \(T\). In Duhamel iteration use the decreasing exponential weight \(e^{(b+T-v)|n|}\) at arclength \(v\). Each finite Fourier shift costs at most \(e^{(b+T)\max |j|}\), and the coefficients are uniformly bounded on the disk. Time-ordered integrals cost \(T^l/l!\) at order \(l\); the holomorphic series converges locally uniformly, as does its angular Fourier series for \(|\Im\theta|<b\). Since both \(T,b\) are arbitrary this yields the entire joint continuation in \(S,\theta\), hence in both logarithms. Subtracting the entire incident field gives the claim for the scattered part \(W\).

In these coordinates \(4W_{ts}=-k^2f'(t)(f^*)'(s)W\). The proof of [the ellipse pole estimates](ellipse-algebraic-arcs.md) therefore applies without separation. Specifically, at \(t\to\infty\) and \(s\to s_*\in\mathbb C^*\), the scattered field and its first coordinate derivatives grow at most \(Ce^{C\sqrt{|t|}}\) along any fixed local parameter ray. Start at large exterior \(t_0,s_0\); the compact-source Hankel layer gives this bound for \(W(t,s_0)\) on its logarithmic sheets. Continue to \(s_*\) by the integrated mixed PDE. The two path lengths measured by \(|df|,|df^*|\) are \(O(|t|)\) and \(O(1)\), respectively; the \(n\)-fold double integral costs \((C|t|)^n/(n!)^2\). The same holds with \(t,s\) interchanged. At \(t,s\to\infty\) both coordinates are on the actual outer sheets. There the compact-source Hankel estimates only use \(z=f(t)\sim at,w=f^*(s)\sim\bar a s\), so the unequal-pole-order and equal-pole-order estimates in the ellipse proof apply verbatim.

If the two obstacles share their datum, analytical continuation from infinity through the connected rival exterior identifies the true germ up to a regular point of the rival arc. The path and the patch can avoid the finitely many finite critical values of \(f\) (no simplicity or transitivity assumption). Lifting the real path uses conjugate \(t,s\); local inverse charts supply the ellipse-proof argument, including the hard identity \(t'U_t-s'U_s=0\). On the normalized algebraic curve of the rival arc, pull back both inverse equations \(f(t)=z,\ f^*(s)=w\) and take the connected component selected by this real germ. Its normalization is compact, and the zero identity can be followed to any punctured approach in that component on appropriate logarithmic sheets.

First suppose \(z,w\) have no common pole on the rival curve. The nonconstant meromorphic \(t\) on the selected component has a pole, hence \(z\) has a pole there and \(w\) stays finite. Since *both* zero and infinity of \(s\) are poles of \(f^*\), \(s\) takes a finite nonzero limiting value. The incident exponent \(ik(d_-z+d_+w)/2\), \(d_\pm=d_x\pm id_y\), has real part growing at least \(c|t|\) on one local-parameter ray. Its hard normal differential also has a nonzero meromorphic prefactor with a pole, since the transverse phase \((d_-z-d_+w)/2\) has a pole. The scattered estimates contradict either homogeneous trace. On any component of \(P(z)P^*(w)=R^2\), a pole of \(z\) forces \(w\) to stay finite; this proves the lemniscate result.

**What worked.** At a single pole of the lifted complex characteristic variable the incident has exponential order one and the scattered field has order at most one half. The double-Volterra bound reaches even a critical finite value of the other physical coordinate.

**Where it stops.** A second coordinate level of the same finite Laurent map has \(ts=\mathrm{constant}\) and only mixed outer/inner infinities. The one-pole bound does not distinguish such a pair.

## 4. A degree bound making every pair of sheets accessible

Over \(K=\mathbb C(z,w)\), the extension \(\mathbb C(t,s)/K\) has degree \(m^2\): \(f\times f^*\) has \(m^2\) distinct inverse pairs at general \((z,w)\). Choose a constant \(\gamma\) so that \(\eta=t+\gamma s\) has distinct values on all these generic pairs. Each two distinct pairs exclude at most one constant; if one coordinate alone differs the same statement follows directly. Thus \(\eta\) is primitive and
\[
 B(z,w,Y)=\prod_{i,j}(Y-t_i(z)-\gamma s_j(w))
\]
is an irreducible polynomial over \(K\) of degree \(m^2\). Its monic coefficients are polynomials in \(z,w\), since the \(t_i,s_j\) solve monic equations with polynomial coefficients and the product is separately symmetric in the two sets of roots. Its coefficient of \(Y^{m^2-i}\) has total degree at most \(i\), by the global root bound \(O(1+|z|+|w|)\) and ordinary polynomial growth.

Let \(C\) be a smooth irreducible projective plane curve of degree \(n>m^2\), with its infinity divisor \(D_\infty\). If the monic \(B\) factors into two positive-degree monic factors over its function field, each coefficient in position \(i\) of either factor is a symmetric sum of products of \(i\) of the roots, counted with multiplicities if necessary. At each place of a splitting extension every such root has poles bounded by the pullback of \(D_\infty\), since \(|t_i|,|s_j|\le C(1+|z|+|w|)\). Thus the coefficients over \(C\) have poles bounded by \(iD_\infty\) and no affine poles. Smoothness makes them sections of \(\mathcal O_C(i)\), after homogenization. Each has a polynomial representative of total degree at most \(i\) by hypersurface restriction and \(H^1(\mathbb P^2,\mathcal O(d))=0\). [Projective-space cohomology](https://stacks.math.columbia.edu/tag/01XS)

Lift both putative monic factors in this way. The difference of their product from \(B\), coefficient by coefficient at position \(i\), is a polynomial of degree at most \(i\le m^2<n\) vanishing on \(C\). Every difference vanishes identically, contradicting the proved irreducibility over \(K\). Thus \(B\) stays irreducible on \(C\); in particular it has distinct roots there in characteristic zero. A selected component of the joint inverse cover contains a preimage for each of these \(m^2\) branches: a root \(\eta\) has field degree \(m^2\), while adjoining \(t,s\) costs at most \(m^2\). This proves access to the complete set of inverse pairs, not just separate transitivity on the \(t\)- and \(s\)-roots.

Choose a pole of the nonconstant meromorphic \((d_-z-d_+w)/2\) on \(C\). If one coordinate is finite use the outer root of the other and experiment 3. If both have poles, take both outer roots. For unequal orders the incident grows exponentially faster on a ray than the layer bound \(e^{C\sqrt{|zw|}}\). For equal positive orders, the selected transverse phase has a pole; the exact radial variable \(\sqrt{zw}\) and the finite ray average in the ellipse proof give decay of the scattered trace relative to the incident along a subsequence, including for the hard normal differential. This proves the second exclusion.

A minor improvement for large \(m\) uses univalence of \(f\) on its exterior. At most one inverse root of \(f(t)=z\) has modulus greater than one, for each \(z\), and similarly for the roots of \(f^*(s)=w\). Therefore at most \(2m-1\) of the \(m^2\) sums \(t_i+\gamma s_j\) can be unbounded. Each lifted coefficient at position \(i\) can now be taken of degree at most \(\min(i,2m-1)\). In a product of two factors the coefficient differences consequently have degree at most \(\min(i,4m-2)\). The preceding proof goes through as soon as \(n>\min(m^2,4m-2)\).

**What worked.** A possible factor on the rival curve would lift back to an impossible factor of a fixed irreducible polynomial in the unrestricted plane. This forces access to the physical outer sheets at some complex infinity without any common symmetry or separation of angular modes.

**Where it stops.** The degree argument uses smoothness of the complex projective curve, including its non-real points. Singular projective models and two different radii in one Laurent coordinate family can require separate arguments.
