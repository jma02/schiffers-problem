# A test for a solid ellipsoid from one sound-soft far field

Fix a proposed center \(c\), a positive semidefinite real symmetric matrix \(B\) with smallest eigenvalue zero, a unit incidence \(d\), and \(k>0\) in dimension \(N\ge2\). The associated confocal family consists of the solid ellipsoids with shape matrix \(B+sI\), \(s>0\), centered at \(c\). A zero matrix gives concentric balls. Translate the measured complex pattern by \(e^{ikc\cdot(\hat x-d)}\) to obtain its expression about \(c\). Expand in an orthonormal eigenbasis of

\[
 A_B=-\Delta_{S^{N-1}}+k^2\omega^\mathsf{T}B\omega .
\]

Label eigenvalues by the round degree \(n\) using the min–max ordering with multiplicity. In particular they equal \(n(n+N-2)+O_B(1)\). Then a physical pattern from a nonempty admissible sound-soft obstacle satisfies

\[
  |F_j|\le M^{n+1}/(n!)^2\quad\text{for all }j,\qquad M<\infty ,
\]

if and only if its generator is one ellipsoid in that confocal family. The two-dimensional specialization uses a Mathieu operator. The test characterizes shape from exact data; the value of \(s\) is identified within that family by uniqueness. [Geometric ellipsoid proof](soft-confocal-ellipsoid-all-k.md) · [Planar coefficient proof](confocal-far-field-test.md)

## Experiment 1. Check necessity in the physical Euclidean measure

Use the common angular eigenbasis \(\Phi_j\) of the confocal separation operators of the geometric proof. It suffices to use this basis since the multiplicity of each angular degree is at most polynomial and, apart from finitely many low labels, an eigenspace of \(A_B\) lies in just one degree label. Changing the orthonormal basis preserves the stated estimate after adjusting \(M\).

Diagonalize \(B\) and put \(X_i(\xi,\omega)=\sqrt{\xi^2+b_i}\,\omega_i\) at a positive true radius \(\xi=a\). The metric factor for the orthogonal radial coordinate is \(h_\xi=|\partial_\xi X|=\xi\sqrt g\), where \(g=\sum\omega_i^2/(\xi^2+b_i)\). The surface area element is \(h\sqrt g\,d\omega\) with \(h=\prod\sqrt{\xi^2+b_i}\). Consequently

\[
 dS\,\partial_\nu=(h/\xi)\,d\omega\,\partial_\xi,
\]

where the scalar \(h/\xi\) is independent of angle. The trace of a plane wave has the form \(\exp(i v\cdot\omega)\) for a fixed bounded vector \(v\). Its projections are \(O(C^{n+1}/n!)\) by spherical spectral compression: the potential of \(A_B\) has round-degree bandwidth two and the real plane-wave Taylor expansion has a factorial tail in ordinary polynomial degree. Multiplication by a linear form in \(\omega\) shifts that initial tail by at most one; the polynomial factor in the bound is absorbed into \(C^{n+1}\).

The outgoing field for unit boundary trace \(\Phi_j\) has radial form \(h_j(\xi)\Phi_j\), with \(h_j'(a)\) at most polynomial in \(n\). Its far pattern is \(B_j\Phi_j(\hat x)\), obtained by evaluation on large real confocal levels with \(X=\xi\omega+O(\xi^{-1})\). Taking the norm on that sphere shows the far coefficient \(B_j\) is bounded by the uniform size of its physical Green far integral. By the surface identity, both terms in this integral are projections onto \(\Phi_j\) of an observation plane wave, multiplied in one term by a linear form and in the other by the polynomially bounded scalar \(h_j'(a)\). This proves \(|B_j|\le C^{n+1}/n!\), uniformly in observation. Multiplication by the incident projection contributes the other factorial. This proves necessity.

**What worked.** Although the surface Jacobian varies with angle, its combination with the physical normal derivative cancels exactly. This lets the same measured angular basis control illumination and observation.

## Experiment 2. Propagate a candidate pattern inward

For one normalized \(\Phi_j\) of degree label \(n\), write its round spherical harmonic series with blocks \(P_l\Phi_j\). The compressed angular equation gives \(\|P_l\Phi_j\|_2\le C^{u+1}/(u!)^2\) for \(l\ge n\), \(u=\lfloor(l-n)/2\rfloor\), and the elementary bound one for lower degrees. Start with a circular or spherical outgoing series whose far pattern is exactly \(\Phi_j\), multiplying each round degree by its far-normalized radial Hankel wave. At \(X(\xi,\omega)\) with real \(\omega\) and \(\xi\) in a large complex sector about the positive ray, \(r=(X\cdot X)^{1/2}=\xi+O(1/\xi)\); the normalized vector \(X/r\) lies on a fixed compact subset of the complex unit quadric. The supremum of a degree-\(l\) harmonic block there is bounded by \(C_0^{l+1}\|P_l\Phi_j\|_2\) by the addition theorem or polarization, with one fixed \(C_0\) for all sufficiently large sector radii.

Let \(\nu=(N-2)/2\). After extracting the outgoing factor \(e^{ikr}r^{-(N-1)/2}\), the modulus of a radial Hankel mode is bounded by \(C_L(C_N/L)^l l!\) uniformly on \(|kr|\ge L,\ |\arg r|\le \pi/3\). This follows by recurrence from the two fixed orders \(\nu,\nu+1\): the successive maxima have the extra factors \(1+2(j+\nu)/L\), whose product is \((2/L)^l l!\) times a fixed power of \(l+1\) and a constant depending on \(L,N\). Absorbing that fixed power into \(2^l\) gives a base \(C_N/L\) independently of \(L\). For \(l=n+2u\) the factorial estimate \((n+2u)!\le3^{n+2u}n!(u!)^2\) controls the tail; for \(l=n+2u+1\) there is one additional polynomial factor. Thus, by choosing \(L\) large enough first, summation in the far sector gives

\[
 |e^{-ik\xi}\xi^{(N-1)/2}v_j(X(\xi,\omega))|\le C^{n+1}n!.
\]

The far series defines an outgoing field in an outer real region. Its finite sums converge with derivatives on a fixed large sphere, so the continuity of the exterior Dirichlet solution and its far-field operator identify the outgoing limit with the prescribed pattern \(\Phi_j\). The round spectral compression also makes the identification directly possible by termwise dominated convergence on positive radii.

In the real confocal exterior this pure far pattern gives a pure separated mode. Angular projection of the outgoing solution yields outgoing separated solutions there, as in Experiment 2 of the geometric proof; projections orthogonal to \(\Phi_j\) have zero far pattern and vanish by Rellich. Equivalently the scalar radial equation for each unused mode, after factoring the asymptotic radius weight, is a free oscillatory equation with an integrable \(O_j(\xi^{-2})\) potential as in the planar coefficient proof. Projection on the real sphere gives the bound for the remaining scalar \(h_j^\infty\). Cauchy estimates give the same factorial bound for its Cauchy data at a fixed large positive real radius. On any compact path set in the regular radial cover the scaled first-order radial ODE costs at most \(C_K^{n+1}\). Thus \(|h_j^\infty|\le C_K^{n+1}n!\) there.

Multiply these modes by the assumed \(F_j\). The remaining factorial controls the angular eigenfunctions on the entire complex quadric, and the sum of the compact and far-sector majorants gives exactly the angular exponential-type estimates in Experiment 2 of the geometric proof. Its physical real exterior sum is outgoing and has the measured far pattern, by convergence of the traces on a fixed large confocal surface in \(H^{1/2}\) and continuity of the forward problem there. The reflection and scalar incident phase therefore give precisely the two common-zero estimates on each nonexceptional meridian.

**What worked.** The spherical harmonic upper tails of the angular eigenfunctions pay for the large-degree growth of the free radial Hankel functions. Moving the initial surface far enough makes the remaining series converge before inward propagation.

## Experiment 3. Identify a physical boundary without a prescribed true level

The trace, lifting, and transverse-section argument in Experiment 3 of [the ellipsoid proof](soft-confocal-ellipsoid-all-k.md) applies to the physically generating wall. On each open patch meeting the regular coordinate set it forces a subpatch onto a single confocal radial level, and continuation makes the entire angular level zero. The radial energy proof uses only two putative full real zero levels and the nonzero incident wave at infinity, so it permits at most one such level. A compact smooth hypersurface cannot consist of the excluded focal locus of codimension at least two. When the shortest semiaxis is simple, the degenerate radial level \(\xi=0\) maps to the filled focal disk in a hyperplane. A compact smooth boundary cannot consist of that disk; off the hyperplane a regular wall patch must occur, supplying a positive or negative nondegenerate level instead. Thus a nonempty physical generator supplies one nondegenerate ellipsoid. Any other open patch disjoint from it would force a second full level, which is impossible.

The datum can satisfy the test for only one center and matrix normalized by \(\min\operatorname{spec}B=0\): a Euclidean ellipsoid has a unique center and a unique positive definite shape matrix, and subtracting its smallest eigenvalue times the identity recovers \(B\). This uniqueness also includes spheres. The proof establishes a necessary and sufficient test for each proposed confocal pencil, with no assumption on the actual rival.

**What worked.** The physical boundary selects the confocal level after the spectral test identifies the pencil. **What remains.** The argument requires the specified angular decay. Identifying a general smooth obstacle whose data fail that decay requires another mechanism.
