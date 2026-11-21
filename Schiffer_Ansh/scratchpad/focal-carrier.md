# The exact convex carrier of an ellipsoid's field, including hard scattering

Let \(E=o+\{x:x^TAx<1\}\) be a solid ellipsoid in \(\mathbb R^N,\ N\ge2\), with \(A\) real symmetric positive definite. Write \(c\) for its shortest semiaxis and set
\[
        L_E=o+(A^{-1}-c^2 I)^{1/2}\overline B_1.
\]
This is the filled focal ellipsoid. For a triaxial ellipsoid in three dimensions it is the filled elliptical disk in the plane of the two longer axes. For a ball it is the center.

At every real \(k>0\) and every prescribed traveling plane wave, the **least compact convex set outside which the outgoing far-field germ continues as a single-valued real-analytic Helmholtz solution is precisely \(L_E\)**, for either the soft or hard wall. In particular any admissible obstacle producing this one datum contains \(L_E\) in its convex hull. The competitor need not be convex, connected or nested. Two ellipsoids producing the same datum must coincide, even if their global choice of Dirichlet or Neumann boundary condition was unspecified and could differ. The soft full uniqueness result of [the confocal proof](soft-confocal-ellipsoid-all-k.md) already excludes even nonellipsoidal soft rivals. The hard ellipsoid-pair conclusion only assumes that both obstacles are ellipsoids, and the focal convex-hull test applies to general rivals.

## 1. A real characteristic sphere and an optimized complex meridian

Translate \(o\) to zero, carrying along the constant incident phase. At a complex observation point \(X=P+iQ\), the compact-source kernel can be singular at a real \(y\) only if
\[
       (X-y)\cdot(X-y)=0
       \quad\Longleftrightarrow\quad
       (y-P)\cdot Q=0,\qquad |y-P|=|Q|.
\]
The dot is complex bilinear. For a real unit vector \(v\) choose \(T=c e\) with \(e\) a unit shortest principal axis. Provided
\[
          h=\sqrt{v^T(A^{-1}-c^2I)v}>0,
\]
set \(\alpha=\sqrt{v^TA^{-1}v-(v\cdot T)^2}\), \(C=(A^{-1}v-(v\cdot T)T)/\alpha\). Then \(C^TAC=T^TAT=1,\ C^TAT=C\cdot T=0,\ v\cdot C=\alpha\), and \(|C|>c\). Indeed \(C\) has some component on a longer semiaxis and is a unit vector in the \(A\) metric. The real ellipse \(C\cos t+T\sin t\) lies in \(\partial E\).

Set \(X(\tau)=C\cosh\tau+iT\sinh\tau\). Every real point \(y\) of the characteristic sphere of \(X(\tau)\) satisfies
\[
 v\cdot y\ \ge\ \alpha\cosh\tau-\beta|\sinh\tau|
          \ \ge\ \sqrt{\alpha^2-\beta^2}=h,\qquad
 \beta=\sqrt{c^2-(v\cdot T)^2}.
\]
The first inequality is just the support bound for the sphere in \(T^\perp\). The second is the elementary minimum of that hyperbolic linear form. The choice of meridian optimizes this bound: for any \(A\)-unit \(T'\), the maximal squared \(v\cdot C'\) under \(C'^T A T'=0,\ C'^T A C'=1\) equals \(v^T A^{-1}v-(v\cdot T')^2\). On subtracting \(|T'|^2-(v\cdot T')^2\), the largest difference is obtained at \(|T'|=c\).

Suppose an outgoing continuation has a compact convex carrier \(K\) strictly below the plane \(v\cdot y=h\), or suppose a matching obstacle has closure strictly below it. For a convex carrier, use a smooth compact enclosing surface sufficiently close to it to remain strictly below this plane. Its real exterior outgoing Green representation uses both Cauchy traces of the continued scattered field. For an actual rival use its physical boundary layers. The real ray \(\lambda C,\ \lambda\ge1\), lies in the unbounded common exterior except at its starting ellipsoid wall, since its support coordinate is at least \(\alpha\ge h\). Thus the represented total field satisfies the true ellipsoid boundary condition on a real wall neighborhood of \(C\). In particular it has zero trace, or zero unnormalized normal derivative \(AX\cdot\nabla U\), on the local real meridian. By analytic continuation in the one meridian parameter this identity holds on both paths \(X(\tau)\), \(\tau\ge0\) or \(\tau\le0\). The entire characteristic spheres stay strictly separated from every source.

For \(|\tau|\to\infty\) put \(r=\sqrt{X\cdot X}>0\). Then \(r\asymp e^{|\tau|}\), \(|X|=O(r)\), and every continued source distance
\[
          \rho_y=\sqrt{(X-y)\cdot(X-y)}=\pm r+O(1)
\]
has uniformly bounded imaginary part. There are only finitely many Hankel windings, uniformly in the compact source surface: the distances have a fixed positive clearance on the compact part of the path, and their squared values divided by \(r^2\) tend uniformly to one. A fixed continued outgoing kernel and its first two radial derivatives are \(O(r^{-(N-1)/2})\), from the real-axis Hankel expansions on both signs after the fixed continuation. First source derivatives of \(\rho_y\) are bounded. This gives \(U^{\rm sc}=O(r^{-(N-1)/2})\). On at least one of the two paths the incident wave has magnitude at least one for every \(|\tau|\), because \(\Im(d\cdot X)=(d\cdot T)\sinh\tau\). This excludes the soft identity. [Hankel continuation](https://dlmf.nist.gov/10.11) · [Hankel expansions and differentiated expansions](https://dlmf.nist.gov/10.17)

For the hard condition use \(L=AX\cdot\nabla\) and the exact identity \(X^TAX=1\) to compute
\[
                L\rho_y=(1-X^TAy)/\rho_y=O(1).
\]
Its first source derivative is also \(O(1)\) uniformly by direct differentiation, so \(LU^{\rm sc}=O(r^{-(N-1)/2})\) even for a double layer. The incident differential is \(ik(d\cdot AX)e^{ikd\cdot X}\). Its linear factor has modulus comparable to \(r\) if \(d\cdot AC\) or \(d\cdot AT\) is nonzero, because the two coefficients in \((d\cdot AC)\cosh\tau+i(d\cdot AT)\sinh\tau\) are real. If \(d\cdot AT=0\), then \(d\cdot T=0\) and \(d\cdot AC=(d\cdot v)/\alpha\). Thus the test works for the dense set \(d\cdot v\ne0,\ h>0\), and the support inequalities extend to all \(v\) by continuity for a nonround ellipsoid. Hence \(h_K(v)\ge h_{L_E}(v)\) in centered coordinates for every \(v\), proving \(L_E\subseteq\operatorname{conv}K\).

For a ball the same halfspace test handles \(h=0\) directly. Suppose all sources satisfy \(v\cdot y<-\delta\). Take \(T=cv\) and \(C\perp v,\ |C|=c\), choosing \(d\cdot C\ne0\) if \(d\cdot v=0\). The outward ray at \(C\) and nearby real points are source-clear. Along the same complex path the characteristic sphere lies in \(v\cdot y=0\) and
\[
\rho_y^2=c^2-2(C\cdot y)\cosh\tau-2i(T\cdot y)\sinh\tau+|y|^2.
\]
Its modulus is comparable to \(e^{|\tau|}\) uniformly for large \(|\tau|\) since \(|T\cdot y|\ge c\delta\). The leading coefficients of these squared distances stay nonzero also after shifting complex \(\tau\) through any fixed imaginary angle at large positive \(\Re\tau\). They gain a common phase under such shifts. Because \(d\cdot(C+iT)\ne0\), a suitable shift makes the incident magnitude grow like \(\exp(c_1 e^{\Re\tau})\), and its hard normal derivative has an additional nonzero linear exponential prefactor. The compact layers and their differentials cost at most a polynomial times \(\exp(C_1e^{\Re\tau/2})\). Both give contradictions.

**What worked.** Optimizing the support of a real characteristic sphere supplies the entire focal body's support function. The cancellation \(X^TAX=1\) keeps the continued hard normal from losing the decay that distinguishes the incident wave.

**Where it stops.** The separating halfspace detects the convex hull of an arbitrary carrier or rival. It does not prove that individual focal points belong to a nonconvex rival.

## 2. The positive confocal continuation for the hard wall

In principal coordinates write \(a_i=(\text{semiaxis}_i)^2-c^2\) and \(X_i(\xi,\omega)=\sqrt{\xi^2+a_i}\,\omega_i\) for \(\xi>0\). The physical exterior coordinate with positive square roots maps \((0,\infty)\times S^{N-1}\) diffeomorphically onto the complement of the filled focal body. The true level is \(\xi=c\). The [commuting-family and radial calculation](soft-confocal-ellipsoid-all-k.md) gives a common smooth angular basis \(\Phi_j\) and scalar radial ODE
\[
             h_r^{-1}(h_r R_j')'+B_j(\xi)R_j=0,
\]
where \(h_r>0\), \(B_j=O_I((n+1)^2)\) on each compact positive interval \(I\), and \(n\) labels round spherical harmonic degree up to bounded spectral perturbations. The [incident spectral compression](soft-spheroid-all-k.md) gives \(C^{n+1}/n!\) coefficients for an incident exponential of a linear form on the sphere, also after multiplication by a linear polynomial. For clarity the latter estimate follows by the same compression: the low-degree projection of the plane exponential has exponential Taylor tails of factorial order, and multiplication by a fixed linear form shifts round degree by at most one. The resulting factor polynomial in \(n\) is absorbed by enlarging \(C\).

The radial coordinate is normal to every level, with \(\partial_\xi=\gamma(\omega)\partial_\nu\) on the true wall, \(\gamma>0\) smooth there. Thus a homogeneous hard trace is \(\partial_\xi U=0\). The incident radial trace is \(ik(d\cdot\partial_\xi X)e^{ikd\cdot X}\); its linear prefactor gives exactly the same factorial angular coefficient estimate. For a unit coordinate derivative datum \(\Phi_j\), the unique exterior outgoing solution separates as \(R_j(\xi)\Phi_j(\omega)\), \(R'_j(c)=1\). To see this project onto the common angular basis. All off-mode projections have zero coordinate derivative and satisfy their own outgoing radial condition; physical exterior Neumann uniqueness kills them. The fixed smooth-boundary exterior Neumann-to-Dirichlet estimate bounds \(|R_j(c)|\) polynomially in \(n\), since the physical normal input is \(\Phi_j/\gamma\) and the angular basis vectors have polynomially bounded Sobolev norms. The first order radial system on \((R_j,R'_j/(n+1))\) costs only \(C_I^{n+1}\) over a fixed positive compact interval, by Grönwall. The incident factorial coefficients therefore sum the outgoing modes and all fixed real derivatives throughout every such interval. The sum solves the real Helmholtz equation, hence is real analytic, and agrees with the exterior field by the physical zero-derivative condition and uniqueness. The soft continuation follows from the same cited confocal argument with unit radial *values* on the true wall. For a ball this is also the usual spherical-wave continuation away from its center.

Consequently the single-valued continuation outside \(L_E\) exists for both wall types. Together with experiment 1 this proves that \(L_E\) is an attained least convex carrier. Rellich uniqueness makes this a property of the one complex measured far field alone.

**What worked.** Only positive confocal levels are needed to identify the convex carrier. The hard modal boundary condition separates because the angular metric factor multiplies the entire homogeneous normal derivative.

**Where it stops.** Determining this carrier alone leaves the common positive confocal level \(c\) unknown. The carrier can have codimension greater than one.

## 3. Two hard ellipsoids, or two ellipsoids with unspecified wall type

Equal far fields give equal least convex carriers, hence the two focal bodies coincide. A compact ellipsoid, including one in a proper affine subspace or a point, has a unique center of symmetry. Its centered support function squared determines the positive semidefinite matrix \(A^{-1}-c^2I\) by polarization. Thus the centers and matrix of squared semiaxis differences agree, including the nullspace and all repeated eigenvalues. The two ellipsoids are levels \(\xi=c_1,c_2>0\) of the same confocal coordinate.

If the levels differ, the one physical total field of the smaller obstacle is valid throughout the shell and has the corresponding homogeneous soft or hard trace at each end. The scalar angular modes \(u_j\) therefore satisfy \(u_j=0\) or \(u_j'=0\) independently at each endpoint. Integration by parts gives
\[
        \int_{c_1}^{c_2}h_r\bigl(|u_j'|^2-B_j|u_j|^2\bigr)\,d\xi=0
        \qquad(c_1<c_2).
\]
On this compact positive interval the angular rotation quadratic form from the confocal proof controls a fixed positive multiple of total spherical gradient energy minus a constant. Hence \(-B_j\to+\infty\) uniformly with degree \(n\). Every high mode vanishes on the interval and then on the exterior by radial ODE uniqueness. This contradicts the total field at large real \(\xi\): its angular trace differs uniformly from the plane-wave trace \(e^{ik\xi d\cdot\omega}\) by \(o(1)\), up to the constant translation phase. Those traces have fixed positive norm and tend weakly to zero, which cannot hold in a fixed finite-dimensional angular subspace. Therefore the levels coincide. If the boundary types differed on that same ellipsoid, the common total field would have vanishing full Cauchy data there, contradicting its incident-wave asymptotics.

**What worked.** A single measured field determines the center, orientations and squared axis differences before the different-radii issue is considered. The same high-mode energy identity handles all three endpoint pairs, including mixed boundary data.

**Where it stops.** For a general hard rival the convex-hull enclosure does not give a second confocal wall. This is a uniqueness theorem in the ellipsoid class for hard or unspecified wall type.

## 4. Exposed ellipsoidal pieces in arrays

For a finite union of pairwise disjoint solid ellipsoids with positive separation, the convex hull of every matching admissible rival contains the convex hull of the union of their individual focal bodies. The true ellipsoids may have differently oriented axes, different sizes and different homogeneous boundary types. Suppose a rival lies below a strict support value of a particular focal body. In the halfspace strictly above the rival, the complement of all true ellipsoids is connected. A path can detour each convex solid it crosses through a small exterior collar of its boundary cap within the halfspace; each cap is connected, and collars can be taken disjoint because the solids are positively separated. For an ellipsoid the cap is an affine image of a spherical cap or a whole sphere. Points on the selected ellipsoid wall in that halfspace are therefore accessible from the unbounded common exterior. The argument of experiment 1 applies there with the *rival's* compact sources only. The proof in the round case uses the halfspace with positive margin below the center to reach an open wall neighborhood. Taking all exposed support directions proves the claim. In a single nonspherical ellipsoid this argument also only needs the local real meridian arc for soft data, or matching normal on that arc for hard data, provided the arc is accessible.

**What worked.** The incident field remains exactly one traveling plane wave in the rival representation. Multiple scattering by the true array adds no terms to the complex continuation used to test this representation.

**Where it stops.** This lower bound on the convex carrier of an array does not supply an upper bound by the same focal union. Remote incident fields can affect the continuation through an individual true component.

## 5. Recovering the focal body from the measured angular coefficients

For a real center \(b\) translate the single far field \(F\) to \(F_b(\omega)=e^{ik b\cdot\omega}F(\omega)\). Let \(\Pi_n\) denote orthogonal projection onto spherical harmonics of round degree \(n\) and \(\nu=(N-2)/2\). For data of any one soft or hard ellipsoid,
\[
    \max_{x\in L_E}|x-b| =
      \frac{2}{k}\limsup_{n\to\infty}
        \left[\Gamma(n+\nu)\|\Pi_n F_b\|_{L^2(S^{N-1})}\right]^{1/n}.    \tag{1}
\]
Indeed the outgoing degree-\(n\) radial factor is \(r^{-\nu}H^{(1)}_{n+\nu}(kr)\). Its far normalization has \(n\)-independent modulus, and its fixed-\(r\) large-order asymptotic is a fixed \(r\)-dependent nonzero factor times \(\Gamma(n+\nu)(2/(kr))^n\). The root test gives normal convergence with all fixed derivatives above the right side, since every fixed spherical derivative costs at most a polynomial in \(n\). Conversely at a smaller positive radius the spherical \(L^2\) norm of a degree block is unbounded along a subsequence. Therefore the right side is the exact exterior continuation radius about \(b\). A closed ball is a convex carrier exactly when it contains the least carrier \(L_E\), which proves (1), including a zero infimum. [Fixed-argument large-order asymptotics](https://dlmf.nist.gov/10.19) · [Planar radius calculation](complex-support.md)

Writing this radius as \(R_F(b)\), its large-translation limit gives the recovered support function \(h_{L_E}(v)=\lim_{t\to\infty}(R_F(-t v)-t)\) for every unit \(v\), by expanding the compact maximum uniformly. Thus the center and squared axis differences used in experiment 3 come directly from exact angular data. The positive confocal level is the sole one where the continued total field has identically zero value or identically zero radial derivative.

**What worked.** The data determine each exterior continuation radius by a root test before any candidate parameters have been chosen.

**Where it stops.** Formula (1) uses arbitrarily high angular degrees and an infinite-degree limit. It gives an exact reconstruction criterion rather than a noise estimate.
