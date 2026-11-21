# A soft ellipsoid against every admissible rival at any frequency

**Theorem.** In any dimension \(N\ge2\), the complex far field of one prescribed traveling plane wave at any \(k>0\) identifies a true solid ellipsoid among all bounded admissible \(C^2\) sound-soft obstacles with connected exterior. The ellipsoid can be triaxial in three dimensions, have repeated or distinct semiaxes in higher dimensions, and have arbitrary orientation and center.

This proof uses the [fixed-meridian angular trace argument](soft-spheroid-all-k.md) for spheroids after constructing a common angular eigenbasis for confocal ellipsoids. Translate and rotate coordinates to the true center and principal axes. Write the squares of the semiaxes as \(s_0+a_i\), \(s_0>0\), \(a_i\ge0\), \(\min_i a_i=0\). Equal weights are allowed. Set
\[
 X_i(s,\omega)=\sqrt{s+a_i}\,\omega_i,\qquad \omega\in S^{N-1}.
\]
For positive real \(s\) choose the positive square roots. The physical true boundary is \(s=s_0\). The spherical case is already covered by the [ball proof](soft-disk-angular-fibers.md).

## Experiment 1. A commuting angular family for the pulled-back equation

Let \(h=\prod_i\sqrt{s+a_i}\), \(g=\sum_i\omega_i^2/(s+a_i)\), \(L_{ij}=\omega_i\partial_j-\omega_j\partial_i\), and \(T_{ij}=L_{ij}^2\). Radial and angular directions are orthogonal since \(\omega\cdot d\omega=0\), and their volume form in these coordinates is \(hg\,ds\,d\omega/2\). Indeed the radial metric coefficient is \(g/4\) and the angular area element of the affine image of the sphere is \(h\sqrt g\,d\omega\). For tangential covectors represented by Euclidean gradients \(v,w\), multiplication of their angular inverse-metric pairing by \(g\) gives
\[
 g\sum_i \frac{v_iw_i}{s+a_i}
 -\left(\sum_i\frac{v_i\omega_i}{s+a_i}\right)
  \left(\sum_i\frac{w_i\omega_i}{s+a_i}\right)
 =\sum_{i<j}\frac{(\omega_i v_j-\omega_j v_i)(\omega_i w_j-\omega_j w_i)}
 {(s+a_i)(s+a_j)} .
\]
This identity follows by expanding both sides; the first expression is the inverse diagonal metric restricted to \(\omega^\perp\), removing its normal constraint. Integration by parts on the sphere uses the skew-adjointness of \(L_{ij}\). Thus the Helmholtz equation multiplied by \(g\) is exactly
\[
 4 h^{-1}\partial_s(h\partial_s U)
 +\sum_{i<j}\frac{T_{ij}U}{(s+a_i)(s+a_j)}
 +k^2\sum_i\frac{\omega_i^2}{s+a_i}U=0 . \tag{1}
\]

Group the indices into blocks \(G_\alpha\) of common weight \(b_\alpha\), the \(b_\alpha\) distinct. Define \(W_\alpha=\sum_{i\in G_\alpha}\omega_i^2\), \(T_\alpha=\sum_{i<j\in G_\alpha}T_{ij}\), and \(T_{\alpha\beta}=\sum_{i\in G_\alpha,j\in G_\beta}T_{ij}\). The angular operator in (1) is
\[
 \sum_\alpha\frac{A_\alpha}{s+b_\alpha}
 +\sum_\alpha\frac{T_\alpha}{(s+b_\alpha)^2},
 \qquad A_\alpha=k^2 W_\alpha+
       \sum_{\beta\ne\alpha}\frac{T_{\alpha\beta}}{b_\beta-b_\alpha} .  \tag{2}
\]
All \(A_\alpha,T_\alpha\) commute on smooth functions. For distinct blocks, \([T_{\alpha\beta},T_{\gamma\delta}]=0\) if the pairs are disjoint, and \([T_{\alpha\beta},T_{\alpha\gamma}+T_{\beta\gamma}]=0\). The latter follows by summing \([T_{ij},T_{il}+T_{jl}]=0\) over triples, since the three coordinate rotations form the ordinary three-dimensional rotation algebra and \(T_{ij}+T_{il}+T_{jl}\) is its central quadratic Casimir. Terms with disjoint individual indices vanish. These relations cancel the triple-block terms in the commutator of the quadratic parts of \(A_\alpha,A_\beta\): for \(x=b_\beta-b_\alpha,\ y=b_\gamma-b_\alpha\) the common commutator has coefficient \(1/[x(y-x)]-1/(xy)-1/[y(y-x)]=0\). Mixed potential commutators cancel by \([T_{\alpha\beta},W_\alpha+W_\beta]=0\). Finally each \(T_{\alpha\beta}\), each \(W_\beta\), and each internal-block Casimir is invariant under the rotations within any one block; this proves the required commutation with every \(T_\alpha\).

Their elliptic combination is
\[
 A=\sum_\alpha b_\alpha A_\alpha-\sum_\alpha T_\alpha
   =-\Delta_{S^{N-1}}+k^2\sum_i a_i\omega_i^2 . \tag{3}
\]
The operators preserve every finite-dimensional eigenspace of \(A\); restricted there they are commuting symmetric matrices. Simultaneously diagonalize on each to get an orthonormal basis \(\Phi_j\). The eigenvalue of \(A\) in round degree label \(n\) differs from \(n(n+N-2)\) by at most the fixed potential norm, by min-max ordering. Local degeneracies cause no difficulty. The joint eigenvalues in (2) have size \(O((1+n)^2)\), since every quadratic rotation expectation is bounded by the angular Dirichlet energy and \(W_\alpha\) is bounded.

**What worked.** Confocal stretching keeps a single angular basis for *all* radial levels. Its controlling elliptic operator differs from the round Laplacian by a quadratic polynomial on the unit sphere. This yields strong angular estimates without estimates for triaxial Lamé functions.

## Experiment 2. Focal set, signed radial continuation, and angular estimates

Let the smallest weight zero have multiplicity \(q\), with the corresponding coordinates first. Set \(s=\xi^2\), \(X_i=\xi\omega_i\) for \(i\le q\), and \(X_i=\sqrt{\xi^2+a_i}\,\omega_i\) otherwise. Write \(h_*=\prod_{i>q}\sqrt{\xi^2+a_i}\) and \(h_r=\xi^{q-1} h_*\). After multiplying (1) by \(\xi^2\), each joint mode solves a scalar radial equation
\[
 h_r^{-1}(h_r R_j')'+B_j(\xi)R_j=0, \qquad
 B_j(\xi)\Phi_j=\xi^2\left(\sum_\alpha\frac{A_\alpha}{\xi^2+b_\alpha}
 +\sum_\alpha\frac{T_\alpha}{(\xi^2+b_\alpha)^2}\right)\Phi_j . \tag{4}
\]
If \(q=1\), \(T_0=0\) for the smallest block, and all coefficients of (4) are regular at zero; continue in the full signed \(\xi\)-coordinate. The real regular map is a proper two-sheeted cover off the focal rim
\[
 x_1=0,\qquad \sum_{i>1} x_i^2/a_i=1 .
\]
For \(x_1\ne0\) the strictly decreasing level equation \(\sum_i x_i^2/(s+a_i)=1\) uniquely specifies \(s>0\); there are two real signed preimages. If \(x_1=0\) outside the disk the same holds. In the interior of the disk one has \(\xi=0\), \(\omega_i=x_i/\sqrt{a_i}\) for \(i>1\), and two nonzero opposite choices for \(\omega_1\). The Jacobian after the signed change is \(h_*[\omega_1^2+\sum_{i>1}\xi^2\omega_i^2/(\xi^2+a_i)]\), positive at all those points. Bounded physical compacts have bounded \(\xi\), proving properness away from the discarded rim.

If \(q\ge2\), take only \(\xi>0\). The map is a diffeomorphism onto the complement of the filled focal disk \(x_1=\cdots=x_q=0,\ \sum_{i>q}x_i^2/a_i\le1\), of codimension at least two. The same monotonicity solves \(s\) uniquely, and then every \(\omega_i\) is determined. The regular complex radial base is the universal cover of the complex plane excluding the finitely many zeros of \(\xi^2+a_i\) for \(i>q\), and additionally zero if \(q\ge2\). Take the branches specified from the physical real level. These choices also cover the two-dimensional ellipse with \(q=1\) and two focal points as the rim.

The full proof of the angular and radial estimates in [Experiments 1 and 2 of the spheroid argument](soft-spheroid-all-k.md) applies to (3) and (4). Explicitly the potential in (3) has bandwidth two in the round spherical harmonic basis. The low and high spectral gaps at degrees \(n-2h,n+2h\) are at least \(nh,h(n+h)\) for the admissible \(h\) and large enough \(n\). The compression iterations and factorial incident projection therefore do not change. For general dimension the round multiplicity is polynomial in \(n+1\); on the complex unit quadric a degree-\(l\) block has sup norm at most \(C(1+l)^M(C|\omega|)^l\) times its spherical \(L^2\) norm. This follows by the addition theorem and the Gegenbauer bound at \(\omega\cdot\bar\omega\ge1\) (or by writing a spherical harmonic as a homogeneous polynomial and bounding it by its sup norm on the real sphere via polarization). In dimension two use the two Fourier modes. Consequently
\[
 |g_j|\le C^{n+1}/n!,\qquad
 |\Phi_j(\omega)|\le C^{n+1}(1+|\omega|)^n\exp(C(1+|\omega|)),
\]
where \(g_j\) is the coefficient of the incident trace on the true wall; that trace is an exponential of a linear form in \(\omega\).

For the unit Dirichlet mode \(\Phi_j\) on the true wall, the exterior outgoing solution separates as \(R_j(\xi)\Phi_j(\omega)\), \(R_j(\sqrt{s_0})=1\). Indeed every joint projection satisfies (4) and the physical outgoing condition survives the projection since \(X(\xi,\omega)=\xi\omega+O(1/\xi)\) with the corresponding differentiated estimates at real infinity. Reconstructing each projected solution in physical coordinates, the ones with zero wall trace vanish by exterior uniqueness. The normal derivative of the unit mode is bounded by a polynomial in \(n\) by the fixed smooth boundary Dirichlet-to-Neumann estimate; conversion to coordinate derivative uses a bounded smooth positive factor. On compact radial path sets (4) in the scaled variables \((R_j,R_j'/(n+1))\) costs at most \(C_K^{n+1}\) by Grönwall. Thus the scattered field \(-\sum_j g_jR_j\Phi_j\) is holomorphic on the radial cover times the complex angular quadric, and has at most linear angular exponential type there on compact radial sets.

On the physical far sector \(|\arg\xi|\le\pi/4\), for **real** \(\omega\) the complexified distance from \(X\) to a compact real boundary source is \(\xi-\omega\cdot y+O(1/\xi)\). The outgoing fundamental solution and its first normal source derivative are at most \(C|\xi|^{-(N-1)/2}e^{-k\Im\xi}\) there by the fixed-order Hankel asymptotic, choosing its physical sector sheet. The unit-mode representation by real boundary layers therefore gives
\[
 |R_j(\xi)|\le C(1+n)^M |\xi|^{-(N-1)/2}e^{-k\Im\xi}
\]
after taking the real spherical norm to cancel its normalized angular eigenfunction. Summing with the two angular estimates yields the uniform exponential bound \(C|\xi|^{-(N-1)/2}e^{C(1+|\omega|)}\) for \(e^{-ik\xi}U^{\rm sc}\) and its reflected incoming counterpart. All these steps take place on the physical far radial sheet. [Fixed-order Hankel asymptotics](https://dlmf.nist.gov/10.17)

**What worked.** The focal region needing a signed continuation occurs exactly when the smallest semiaxis is simple. Its possible two sheets are handled in real regular coordinates. For repeated smallest semiaxes the entire missing real disk has codimension at least two.

## Experiment 3. The incident phase and the angular pole select one radial level

Fix a unit vector \(v\perp e_1\). On a coordinate meridian use \(\omega=\cos\theta\,e_1+\sin\theta\,v\), \(z=e^{i\theta}\). If \((d_1,d\cdot v)\ne(0,0)\), the projection
\[
 w=u z+\bar u/z-1=d\cdot\omega-1,\qquad u=(d_1-i d\cdot v)/2,
\]
is proper and two to one from \(\mathbb C^*\) to \(\mathbb C\), and \(|\omega|\le C_v(1+|w|)\). The departure of the normalized incident phase \(k(d\cdot X-\xi)\) from \(k\xi w\) is
\[
 k\sin\theta\sum_{i>q}d_i v_i(\sqrt{\xi^2+a_i}-\xi)
 =O_v((1+|w|)/|\xi|).
\]
Thus all hypotheses of [the proper angular projection and holomorphic trace calculation](soft-spheroid-all-k.md) hold. To recall the decisive steps, multiply the two values of \(e^{-ik\xi}U\) over the \(w\)-fiber to obtain a holomorphic divisor, tending to one at \(w=0\) on the far sector. The image of the **simultaneous** zeros of \(U,U^\#\) on the same meridian lift is closed analytic by the quadratic angular map. On a putative nonconstant radial curve in that image its reciprocal angular fiber traces are holomorphic off a discrete radial set; normalized angular Jensen bounds give \(O_v(e^x R)\) roots up to radius \(R\) throughout the far strip \(\xi=e^{x+iy}\). At each zero both radiation signs give \(|w|\gtrsim_v x\) and \(|\Im(\xi w)|/|\xi w|\le C_v e^{-x}\). The holomorphic sum \(\sum(\xi w)^{-2}\) has positive real part if nonempty, argument at most \(C_v e^{-x}\) in absolute value, and tends to zero like \(O_v(e^{-x}/x)\). The harmonic interior estimate on its log argument bounds the derivative of its real log modulus by an integrable \(C_v e^{-x}\) along the far real ray, contradiction. The empty far fibers propagate to the whole connected radial base off the discrete exceptional values via all even reciprocal traces. Thus each simultaneous-zero curve at this fixed meridian has constant \(\xi\). This uses only \((N-1)/2>0\).

If an equal-data rival had an open boundary patch a positive distance from the true surface, choose a subpatch avoiding the exceptional real focal set, which has codimension at least two. From infinity approach the rival wall within its connected exterior along a path avoiding the focal set, possible by local path detours around the disk or rim. The true continuation agrees along this path with the rival field from the common exterior. On a sufficiently small final regular chart this gives a consistent lift with zero Dirichlet trace. Signed real \(\xi\), when needed, follows the nonsingular whole real radial line on the complex cover. The one-dimensional axis \(\omega=\pm e_1\) can also be avoided on a subpatch. In \(N\ge3\) it has dimension less than the wall dimension. In \(N=2\) a wall interval on it would give an interval of radial zeros of one of the two analytic axial fields \(\xi\mapsto U(\xi,\pm e_1)\). Its nonvanishing at sufficiently large positive real radius contradicts the identity theorem.

In that lift consider projection of the wall onto the transverse unit direction \(v=\omega_\perp/|\omega_\perp|\in S^{N-2}\). For \(N\ge3\), its differential has ambient kernel of dimension two, hence restricted rank at least \(N-3\). If less than \(N-2\) throughout an open wall patch, it has constant rank \(N-3\) there and contains two-dimensional relatively open pieces of coordinate meridians by the constant rank theorem. Zero on such a piece, followed by analytic continuation over that meridian to arbitrarily large positive real \(\xi\), contradicts unit incident modulus and radiation decay. The coordinate meridians need not be physical planes for a triaxial ellipsoid; the argument uses only their analytic parametrization. Thus a subpatch has full rank and its transverse directions cover an open set. Shrink to nonexceptional \(v\); if \(d_1=0\) the excluded directions satisfy \(d\cdot v=0\) and have empty interior. For \(N=2\) there is just the single meridian plane and the projection is nonexceptional automatically.

On each connected section in this local wall product patch, the nonconstant real meridian curve projects finitely into the common analytic zero set. All its curve components have constant \(\xi\), so local finiteness of the components implies that the section has one constant radial value. At this value there is an angular interval of zeros, hence zeros for all \(z\), in particular \(\omega=e_1\). The axial field \(U(\xi,e_1)\) is independent of \(v\), holomorphic, and not identically zero by its unit-amplitude asymptotic on the positive real exterior. Its radial zeros are discrete. A continuous family of the sections over their connected transverse parameter patch must use one radial value \(\xi_*\). Thus angular analyticity gives \(U(\xi_*,\cdot)=0\) on the whole sphere.

**What worked.** Although the physical meridians of a triaxial ellipsoid bend with the radial coordinate, every coordinate meridian passes through the same angular pole. The discrete axial zero set makes the radial value independent of direction.

## Experiment 4. Coercivity of high modes through the focal disk

Suppose \(\xi_*\ne\xi_0=\sqrt{s_0}\). Both real endpoints of the intervening interval have zero total trace. If \(q\ge2\) both endpoints are positive, and the negative angular quadratic form of (4) controls \(c\|\nabla_\omega\Phi_j\|_2^2-k^2\) throughout this compact positive interval, because all the pairwise rotation coefficients \(\xi^2/[(\xi^2+a_i)(\xi^2+a_j)]\) are bounded below by a positive constant. Its potential term is bounded by \(k^2\). Hence \(-B_j\to+\infty\) uniformly as \(n\to\infty\).

If \(q=1\), the signed interval may cross zero. In this case the coefficient for every rotation \(L_{1j}\), \(j>1\), equals \(1/(\xi^2+a_j)\) and is uniformly positive. It suffices that the form \(\sum_{i>1}\|L_{1i}\Phi_j\|_2^2\) tends to infinity. On the round degree-\(l\) harmonic space this form has lower bound \(l\): the full positive rotational Casimir is \(l(l+N-2)\), and the part from the transverse rotations in \(N-1\) variables has largest eigenvalue at most \(l(l+N-3)\). Indeed restricting a degree-\(l\) polynomial to transverse parallels uses only transverse harmonic degrees through \(l\); on \(S^{N-2}\) their Casimir eigenvalues are \(m(m+N-3)\). For \(N=2\) there are no transverse rotations and the full eigenvalue \(l^2\) suffices for \(l\ge1\). All rotations preserve each round degree. The low compression bounds of Experiment 2 give \(\|P_{\le n/2}\Phi_j\|=o(1)\). Thus the lower bound is at least \((n/2)(1-o(1))\). This proves the same uniform high-mode positivity throughout the signed interval. Here \(h_r=h_*>0\) even at zero.

For each total scalar radial mode \(u_j\), the energy identity from the zero endpoints in (4) is
\[
 \int_{\min(\xi_*,\xi_0)}^{\max(\xi_*,\xi_0)}
         h_r(|u_j'|^2-B_j|u_j|^2)\,d\xi=0 .
\]
Hence every sufficiently high total angular mode vanishes first on the interval and then everywhere on the physical exterior by radial uniqueness. This contradicts the high-radius plane wave: its traces on \(X(\xi,\omega)\) differ from \(e^{ik\xi d\cdot\omega}\) by \(O(1/\xi)\) uniformly on the real angular sphere, tend weakly to zero by Riemann–Lebesgue, and have fixed nonzero norm. The scattered field tends uniformly to zero. A finite-dimensional angular span cannot contain such a total trace family. Necessarily \(\xi_*=\xi_0\), contrary to the chosen separated rival patch. Therefore the entire rival boundary is contained in the true ellipsoidal surface. Equal-dimensional embedding and compactness give equality of a whole boundary component with this connected surface, leaving no room for additional components. Boundedness and one-sided regularity identify the solid obstacle.

**What worked.** At a simple smallest axis the full angular metric degenerates on the signed focal level, but the rotations involving that axis still control at least \(l\) on *every* round degree \(l\). **Scope.** This proof uses confocal ellipsoidal geometry. It does not provide the corresponding all-size theorem for arbitrary nonspherical shapes or for a general hard ellipsoid.
