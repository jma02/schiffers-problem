# One sound-soft spheroid at every frequency against unrestricted rivals

**Theorem.** In dimension three fix any positive wavenumber and one prescribed traveling plane wave, of arbitrary incidence. If the true sound-soft obstacle is a solid prolate or oblate spheroid, its complex far field identifies it against every bounded admissible \(C^2\) sound-soft competitor with connected exterior. The competitor need not be axisymmetric or connected. The limit of equal semiaxes is the [ball theorem](soft-disk-angular-fibers.md).

Center the spheroid and choose its axis as the third coordinate. For focal scale \(f>0\), \(c=kf\), \(\sigma=1\) (prolate) or \(-1\) (oblate), put \(P=\xi^2-\sigma\) and
\[
 X(\xi,\omega)=f(\sqrt P\,\omega_1,\sqrt P\,\omega_2,\xi\omega_3),\qquad \omega\in S^2.
\]
The true wall is \(\xi=\xi_0>1\) in the prolate case, \(\xi=\xi_0>0\) in the oblate case. Choose the positive square root on the physical positive real ray and extend on the connected universal radial cover \(B\) of the complex plane with the two zeros of \(P\) removed. The chosen real oblate branch continues through \(\xi=0\) to every negative real \(\xi\). The real prolate branch covers physical space off the focal segment. For oblate fields the real signed coordinates give the double cover off the focal ring. [Coordinate and continuation details](spheroids.md)

## Experiment 1. The factorial bounds survive the spherical angular operator

Choose an orthonormal joint basis \(\Phi_j\) for \(A=-\Delta_{S^2}+\sigma c^2\omega_3^2\) and \(-i\partial_\phi\), with indices \(\lambda_j,m_j\). Assign each eigenvalue its round cluster label \(n\) by ordered min-max comparison: \(|\lambda_j-n(n+1)|\le c^2\), with \(2n+1\) labels at each \(n\). Crossings among low clusters are immaterial. The round harmonic projections are \(P_l\). We need
\[
 |\langle e^{ikd\cdot X(\xi_0,\cdot)},\Phi_j\rangle|\le C^{n+1}/n!,\qquad
 |\Phi_j(\omega)|\le C^{n+1} (1+|\omega|)^n e^{C(1+|\omega|)}
 \quad(\omega\cdot\omega=1).
\tag{1}
\]
In the complex estimate \(|\omega|\) is the Euclidean Hermitian norm. The incident wall trace is an exponential of a linear form on \(S^2\). Its round degree-\(l\) projection has norm at most \(C^{l+1}/l!\) by Taylor expansion and orthogonality to polynomials of degree below \(l\).

Here are details for transferring these estimates between angular bases. Write \(P_{\le L},P_{\ge L}\) for the low/high round spectral projections. The potential of operator norm at most \(c^2\) only couples indices at distance at most two, by polynomial degree and self-adjointness. For large enough \(n\), the gap from \(\lambda_j\) to the spectrum of the compression of \(A\) to degrees \(\le n-2h\) is at least \(nh\), for \(1\le h\le n/2\): subtract the two round eigenvalues and the two potential-norm errors. The projected eigen-equation consequently gives
\[
 \|P_{\le n-2h}\Phi_j\|\le(c^2)^h/(n^h h!).
\]
Likewise the high compression at \(n+2h\) has gap at least \(h(n+h)\), yielding \(\|P_{\ge n+2h}\Phi_j\|\le (c^2)^h/(h!)^2\). In the finitely many low clusters one can start the high iteration at a sufficiently large fixed cutoff, with its finite shift absorbed into the final exponential. For \(l\le n\) put \(h=\lfloor(n-l)/2\rfloor\). Multiplying the degree-\(l\) pairing bound for the trace by \(n!\) costs at most \(C^{n+1}n^{h+1}/h!\le C_1^{n+1}\), using \(n!/l!\le n^{2h+1}\). Summing the \(n+1\) indices and the factorial tail above \(n\) proves the first part of (1).

For the second part, on the complex unit quadric a degree-\(l\) spherical harmonic block \(u_l\) has
\[
 |u_l(\omega)|\le C\sqrt{2l+1}(C|\omega|)^l \|u_l\|_2 .
\]
Indeed the analytically continued addition theorem with arguments \(\omega,\bar\omega\) gives the diagonal kernel \((2l+1)P_l^{\rm Leg}(|\omega|^2)/(4\pi)\), and the real Legendre bound on \([1,\infty)\) gives the claim. Sum up to \(n\) directly. In degree pairs \(l=n+2h,n+2h+1\) above \(n\), use the high compression bound and \(\sum x^{2h}/(h!)^2\le e^{2x}\). Polynomial factors in \(n,h\) and the extra factor \(|\omega|\) can be absorbed in the constants in (1). The same proof gives local normal convergence and hence holomorphy on the entire quadric. [Spherical harmonic addition theorem](https://dlmf.nist.gov/14.30.E9)

For each angular mode consider its outgoing exterior solution with **unit mode Dirichlet trace** \(\Phi_j\) on the true wall. It is \(R_j(\xi)\Phi_j(\omega)\), \(R_j(\xi_0)=1\), and
\[
 (P R_j')'+(c^2\xi^2-\lambda_j-\sigma m_j^2/P)R_j=0.
\tag{2}
\]
Projection commutes with the PDE in these coordinates and preserves the outgoing condition at infinity, and exterior uniqueness gives the separated solution. Its wall derivative is polynomially bounded in \(n\), from the exterior Dirichlet-to-Neumann bound and angular elliptic regularity. Conversion between normal derivative and \(\partial_\xi\) uses fixed smooth positive factors. On any compact subset reached in \(B\), a finite collection of paths from the true wall avoids \(P=0\); the first-order system for \((R_j,R'_j/(1+n))\) has norm \(O_K(1+n)\), by \(m_j^2\le\lambda_j+c^2\). Thus \(|R_j|\le C_K^{n+1}\) on compact radial subsets. The separated scattered solution is \(-\sum_j g_j R_j\Phi_j\), with \(g_j\) the plane-wave coefficients in (1). This series is locally normally convergent on \(B\) times the complex angular quadric. On compact radial sets its positive log modulus is \(O_K(1+|\omega|)\). The incident term satisfies the same bound. The construction works for the reflected incoming field as well.

**What worked.** The potential changes round harmonic degrees by at most two, while the spectral denominators grow quadratically. Compressing whole degree blocks avoids any dependence on individual azimuthal recurrences or zeros.

## Experiment 2. Bound one outgoing radial mode on a full complex far sector

For \(|\xi|\) large on the physical sector \(|\arg\xi|\le\pi/4\), and **real** \(\omega\in S^2\), apply the exterior Green representation to the unit-mode solution of Experiment 1. For a real source point \(y\) on the compact physical wall, the continued outgoing distance with its physical square root is
\[
 \sqrt{(X(\xi,\omega)-y)\cdot(X(\xi,\omega)-y)}
 =f\xi-\omega\cdot y+O(1/\xi),
\]
uniformly in \(\omega,y\). This follows by expanding the square root around \((f\xi)^2\) and using \(\sqrt{P}=\xi+O(1/\xi)\) on the indicated sheet. The outgoing three-dimensional kernel and its first normal source derivative are \(O(|\xi|^{-1}e^{-\Im(c\xi)})\); the smooth fixed-wall source densities are polynomially bounded in \(n\) in \(L^1\) by exterior boundary Sobolev estimates for \(\Phi_j\). For example use \(H^1\to L^2\) boundedness of the fixed smooth outgoing Dirichlet-to-Neumann map; the Dirichlet trace is \(L^2\)-normalized in angular measure, uniformly equivalent to wall area. Equality with \(R_j(\xi)\Phi_j(\omega)\) propagates from the physical real exterior by holomorphy in \(\xi\). Its \(L^2(S^2)\) norm at real angles is \(|R_j(\xi)|\). Therefore
\[
 |R_j(\xi)|\le C(1+n)^M |\xi|^{-1} e^{-\Im(c\xi)} .
\]
The corresponding reflected bound uses \(e^{+\Im(c\xi)}\). Summing the separated series with (1) now gives, for all complex angles on the quadric,
\[
 |e^{-ic\xi}U^{\rm sc}(\xi,\omega)|+
 |e^{ic\xi}(U^{\rm sc})^\#(\xi,\omega)|
 \le C|\xi|^{-1}\exp(C(1+|\omega|)).
\tag{3}
\]
The angular exponential constant is independent of \(\xi\) throughout the far sector. Its independence follows because the radial estimate was obtained for one boundary mode at a time, using only **real** angular observation directions in its layer representation.

**What worked.** The compact source representation gives a uniform radial bound before the angular modes are summed. Extending that layer kernel directly in an unbounded complex angle would encounter moving square-root singularities.

## Experiment 3. A proper two-sheeted projection on every nonexceptional meridian

Fix a real azimuth \(\phi\) such that the plane spanned by the axis and \(e_\phi=(\cos\phi,\sin\phi,0)\) has nonzero projection of the incident direction. Write \(d_3=d\cdot e_3\), \(d_\phi=d\cdot e_\phi\), \(z=e^{i\theta}\), and
\[
 \omega(z)=\sin\theta\,e_\phi+\cos\theta\,e_3,\quad
 u=\frac{d_3-i d_\phi}{2}\ne0,\quad
 w=u z+\bar u/z-1=d\cdot\omega-1.
\]
Here sine and cosine are the usual Laurent polynomials in \(z\in\mathbb C^*\). The map \(z\mapsto w\) is proper of degree two; it has both a simple pole at zero and a simple pole at infinity. Consequently \(|\omega(z)|\le C_\phi(1+|w|)\) on each fiber, by the quadratic formula or by bounding \(|z|+|1/z|\) on the two ends of \(\mathbb C^*\). Reflection on the physical angular circle is \(z\mapsto1/\bar z\), yielding incoming field \(U^\#(\xi,z)=\overline{U(\bar\xi,1/\bar z)}\), with radial conjugation lifted from the original real reference point.

Set \(H=e^{-ic\xi}U\) and use its product over both \(z\)-values as the angular divisor \(H_*(\xi,w)\). It is holomorphic on \(B\times\mathbb C\), including the two ramification values by symmetry or the one-variable removable-singularity theorem. On compact radial sets \(\log^+|H_*|\le C_K(1+|w|)\). In the far sector the normalized incident exponent on either sheet is
\[
 c\xi w+c(\sqrt P-\xi)d_\phi\sin\theta
 =c\xi w+O_\phi((1+|w|)/|\xi|).
\]
At \(w=0\) both sheet values of \(H\) tend to one uniformly on the far sector, by (3). Hence \(H_*(\xi,0)\) has only discrete zeros on \(B\), with none in a sufficiently far strip.

The image of the simultaneous-zero locus \(U=U^\#=0\) in \((\xi,w)\) is closed analytic and both fields vanish on a **common** lift. For an elementary verification let \(q=uz-\bar u/z\), \(q^2=(w+1)^2-4|u|^2=:D(w)\). Decompose the two fields as \(L_0+qL_1\) and \(M_0+qM_1\), with their symmetric and divided antisymmetric parts holomorphic at branch values. The image is precisely the common zeros of \(L_0^2-DL_1^2,\ M_0^2-DM_1^2,\ L_0M_1-M_0L_1\), including at a branch value. The last determinant prevents spurious pairs of zeros on opposite sheets.

Suppose an irreducible curve \(C\) in this image has nonconstant \(\xi\). Its angular fibers are discrete. Away from the discrete base zeros of \(H_*(\xi,0)\), define holomorphic traces \(S_q(\xi)=\sum_{w\in C_\xi} w^{-q}\), with slice multiplicities, for integers \(q\ge2\). This is the local [angular trace lemma](soft-disk-angular-fibers.md) applied to \(H_*(\xi,w)/H_*(\xi,0)\) in any radial chart. Compact-radial linear exponential growth gives the needed Jensen and closed-current bounds.

On the far logarithmic strip \(\xi=e^{x+iy}\), \(x>X,\ |y|<\pi/4\), compare each simultaneous zero on its same lift with both estimates in (3). They give
\[
 e^{|\Im(c\xi w)|}\le C e^{-x} \exp(C_\phi(1+|w|)),
\]
absorbing the \(O_\phi((1+|w|)/|\xi|)\) phase correction. Therefore \(|w|\ge c_\phi x\) for large \(x\), and \(|\Im(\xi w)|/|\xi w|\le C_\phi e^{-x}\). On \(|w|\le2R, R\ge1\), the incident exponential and (3) bound \(\log^+|H_*|\le C_\phi e^x R\), and its value at \(w=0\) stays bounded away from zero. Jensen gives a slice count \(O_\phi(e^xR)\). Thus the holomorphic function \(T(\xi)=\xi^{-2}S_2(\xi)\) is a sum of terms \((\xi w)^{-2}\) in the narrow convex cone \(|\Im v|\le C_\phi e^{-x}\Re v\), \(\Re v>0\). Dyadic summation also gives \(|T|\le C_\phi e^{-x}/x\).

As in the ball argument, either \(T\equiv0\) or its real part is strictly positive throughout the strip and its holomorphic logarithm has argument bounded by \(C_\phi e^{-x}\). The harmonic interior gradient estimate on fixed-radius disks in the log strip then bounds \(|\partial_x\log|T(e^x)||\le C_\phi' e^{-x}\). Integrating contradicts decay of \(|T|\) to zero. Hence \(T\equiv0\) and strict positivity of the real part of each possible term makes every fiber empty on that open strip. All higher traces \(S_{2m}\) vanish there as well and vanish identically on the connected complement of the discrete exceptional base set in \(B\). The meromorphic generator \(\sum_{w\in C_\xi}(w^2-v)^{-1}\) has these traces as its Taylor coefficients; its residues at actual poles are negative integers, so it cannot vanish identically if a fiber contains a point. Thus all those fibers are empty, inconsistent with the open mapping theorem for the nonconstant projection. Every simultaneous-zero curve at this fixed nonexceptional azimuth has constant radial coordinate.

**What worked.** The physical incidence phase supplies a degree-two proper angular projection for each meridian with nonzero projected incidence. The phase correction induced by the unequal semiaxes is only \(O((1+|w|)/|\xi|)\). **Exceptional section.** Exactly transverse incidence has isolated azimuths with zero incident projection. They are unnecessary for recovering a two-dimensional boundary patch.

## Experiment 4. Recover the entire rival shape, including the oblate second sheet

On any rival wall patch away from the focal segment (prolate) or focal ring (oblate), the continued true field is zero on a consistent real coordinate lift. To see this, approach the wall from its connected exterior by a path from infinity avoiding the codimension-two focal set, and continue the germ from the common exterior along that path. Detours choose such a path inside the open exterior. A small final regular coordinate chart identifies the continuation with the rival field on its exterior side by uniqueness; continuity gives zero at its wall. For oblate shapes the signed radial coordinate on this chart can be negative or zero, and is retained throughout. A path in the real signed coordinate cover lies over the canonical real-radial path on the complex cover because the full real \(\xi\)-line has no oblate radial singularity.

Suppose a nonempty open piece of the rival wall at positive distance from the true spheroid exists. Work off the focal set and off the incident-independent spheroid axis; these lower-dimensional sets cannot contain an open wall patch. In these coordinates \(\phi\) cannot be constant on an entire relatively open patch. Otherwise that patch is an open subset of its fixed meridian plane, giving a two-real-variable open set of zeros in \((\xi,\theta)\). Holomorphic continuation to large positive real radius and any real angle on that meridian contradicts the unit incident modulus and the outgoing decay. This argument works even at exceptional azimuths. Thus shrink about a point where the restriction of \(d\phi\) to the wall is nonzero. A local product patch is foliated by its connected meridian sections, and its azimuth varies in an interval. After shrinking it again all its azimuths are nonexceptional.

For each such azimuth the section is a nonconstant real curve in \((\xi,z)\). Its finite projection to \((\xi,w)\) cannot collapse a varying radius; near any point, the common analytic zero image consists of finitely many local curve germs or isolated points. Every curve germ belongs to an irreducible component with constant radius by Experiment 3. Thus \(\xi\) is constant along each connected section. At its fixed radius the section covers a nontrivial angular interval, so the meridian field vanishes for every \(z\in\mathbb C^*\), in particular \(z=1\) or \(\omega=e_3\). This axial total field \(U(\xi,e_3)\) is independent of the azimuth and is not identically zero, by its real positive large-radius behavior. Its radial zeros on \(B\) are discrete. The continuous value of the sectional radius as the azimuth varies in a connected interval is therefore a single real number \(\xi_*\). The field vanishes on an angularly open patch at that radius, hence on the entire angular sphere by real analyticity.

If \(\xi_*\ne\xi_0\), project the total field onto the full spheroidal angular basis. For each projected mode \(u_j\), integration of (2) between these two real radii gives
\[
 \int_{\min(\xi_*,\xi_0)}^{\max(\xi_*,\xi_0)}
 \left(P|u_j'|^2+
 (\lambda_j+\sigma m_j^2/P-c^2\xi^2)|u_j|^2\right)d\xi=0
\]
by the zero Dirichlet endpoints. Prolate radial values lie strictly above one, so the coefficient of \(|u_j|^2\) is positive for sufficiently high \(\lambda_j\). For oblate values the interval may cross zero, but \(P\ge1\) and \(\lambda_j-m_j^2\to+\infty\) as \(\lambda_j\to\infty\). Indeed the lowest round eigenvalue in azimuthal class \(m\) is \(|m|(|m|+1)\), so \(\lambda_j\ge m_j^2+|m_j|-c^2\); bounded \(m_j\) and unbounded \(m_j\) both give the conclusion. Thus every sufficiently high mode is identically zero, first on that interval and then on the physical exterior by radial uniqueness. This is impossible: on large real spheroidal levels the plane-wave traces tend weakly to zero on \(S^2\) by Riemann–Lebesgue in \(d\cdot\omega\), have fixed positive norm, and the scattered trace tends uniformly to zero. The error from replacing \(X(\xi,\omega)\) by \(f\xi\omega\) in the exponent is uniformly \(O(1/\xi)\). In a fixed finite-dimensional angular span, weak convergence to zero would entail convergence in norm.

It follows that \(\xi_*=\xi_0\) on the open patch, contradicting its assumed positive separation from the true spheroid. Therefore the rival boundary lies entirely in the true spheroidal surface. Each compact smooth boundary component lying in that connected hypersurface of equal dimension is both open and closed in it, hence it is the whole true surface. Boundedness and one-sided regularity give equality of obstacles. A nonempty true obstacle has nonzero scattering since its incident plane wave is nowhere zero.

**What worked.** Meridional radii initially obtained separately cannot vary with azimuth because every complete angular zero meridian contains the same pole, and the pole has isolated radial zeros. The signed oblate level creates no exceptional small spectral gap: the actual azimuthal quantum number bound is stronger than \(m^2\le\lambda+c^2\). **Scope.** This proves the spherical-symmetry-of-the-shape family (prolate and oblate bodies of revolution of ellipsoidal type) at arbitrary incidence. A triaxial ellipsoid requires different separation coordinates; its wall is not a constant level of this spheroidal radial family.
