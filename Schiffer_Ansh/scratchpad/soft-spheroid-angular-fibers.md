# All sound-soft spheroids at arbitrary incidence against unrestricted three-dimensional rivals

**Theorem.** Fix a solid prolate or oblate spheroid \(D\subset\mathbb R^3\). One prescribed plane wave at any \(k>0\) and its full complex sound-soft far field identify \(D\) among all admissible bounded \(C^2\) obstacles with connected exterior. No prior axial symmetry of the rival is assumed. The spherical case follows from the [ball proof](soft-disk-angular-fibers.md).

Use the notation of [the separated spheroid equations](spheroids.md), with focal scale \(f\), \(\sigma=+1\) or \(-1\), \(P(\xi)=\xi^2-\sigma\), \(c=kf\). The true boundary is the physical coordinate level \(\xi=\xi_0\), where \(\xi_0>1\) for a prolate body and \(\xi_0>0\) for an oblate body. Write \(\eta=\omega_z\) and
\[
 X(\xi,\omega)=f(\sqrt{P(\xi)}\,\omega_x,\sqrt{P(\xi)}\,\omega_y,\xi\omega_z).
\]
For radial continuation take the simply connected domain \(\Omega=\mathbb C\setminus(-\infty,1]\) in the prolate case and \(\Omega=\mathbb C\setminus(i[1,\infty)\cup -i[1,\infty))\) in the oblate case, with \(\sqrt P\) positive on the positive physical radial interval. The oblate domain includes the whole real axis. Fixed compact subsets can be joined to \(\xi_0\) by uniformly bounded paths in a slightly larger compact of \(\Omega\). Both domains contain a far right-hand sector \(|\arg \xi|\le\pi/4\).

## Experiment 1. Transfer the plane wave's factorial decay to spheroidal eigenfunctions

Let \(\Phi_j\) be the normalized simultaneous eigenmodes of \(-\Delta_{S^2}+\sigma c^2\eta^2\) and \(-i\partial_\phi\), with eigenvalues \(\lambda_j,m_j\). By bounded potential perturbation and round-sphere min–max, group the large eigenvalues into bands \(|\lambda_j-n(n+1)|\le c^2\) of multiplicity \(2n+1\). In each band \(|m_j|\le n\) for all sufficiently large \(n\), since the lowest round eigenvalue in azimuthal sector \(m\) is \(|m|(|m|+1)\). The finitely many other modes are absorbed into constants.

The incident boundary trace \(g=e^{ikd\cdot X(\xi_0,\omega)}\) is an exponential of a real linear form on the sphere times \(i\). Its round spherical harmonic projection onto each degree \(l\) has \(L^2\) norm at most \(C_0^{l+1}/l!\). Indeed the Taylor terms through degree \(l-1\) are polynomials in \(\omega\) with no degree-\(l\) component. Write \(\Pi_L\) for the projection onto degrees at most \(L\). Projecting the angular eigen-equation and using the two-degree bandwidth of \(\eta^2\) gives
\[
 \|\Pi_{n-2h}\Phi_j\|_2\le\frac{c^2}{\lambda_j-(n-2h)(n-2h+1)}
          \|\Pi_{n-2h+2}\Phi_j\|_2
       \le \frac{C}{nh}\|\Pi_{n-2h+2}\Phi_j\|_2,\quad 1\le h\le n/2 .
\]
After \(s\) steps this is \((C/n)^s/s!\). At \(l<n\) put \(s=\lfloor(n-l)/2\rfloor\). From \(n!/(l!\,n^s s!)\le n^{s+1}/s!\le ne^n\), the inner product of the degree-\(l\) projections of \(g,\Phi_j\) is bounded by \(C_1^{n+1}/n!\). The \(l\ge n\) tail of \(g\) obeys such a bound directly. Thus \(|g_j|=|\langle g,\Phi_j\rangle|\le C_2^{n+1}/n!\).

Fix any real meridional azimuth \(\phi\). Set \(\omega=(\sin\theta\cos\phi,\sin\theta\sin\phi,\cos\theta)\), \(w=e^{i\theta}\), and \(W=\max(|w|,|w|^{-1})\). The restriction \(Y_j(\theta)=\Phi_j(\omega)\) extends to a periodic entire function. Specifically \(Y_j=e^{im_j\phi}\sin^{|m_j|}\theta\,T_j(\cos\theta)\); after this endpoint factor is extracted the angular ODE has analytic coefficients off \(\eta=\pm1\) and regular singular endpoints there. The smooth spherical eigenfunction selects the analytic Frobenius solution at both endpoints. Equivalently, at either pole expand the analytic mode in local Cartesian coordinates \(\omega_x\pm i\omega_y\). The single azimuthal order forces a factor \((\omega_x\pm i\omega_y)^{|m_j|}\) times an analytic series in \(\omega_x^2+\omega_y^2\). Thus \(T_j\) continues holomorphically across both endpoints. Continuation along the finite plane is single-valued since loops about those two endpoints generate the fundamental group of their complement. The function descends to \(\mathbb C^*_w\).

An estimate with the precise exponent \(n\log W\) is needed. On \(\theta=\pi/2\pm it\), \(t\ge0\), the meridional ODE has a first derivative coefficient bounded by one, and its zeroth-order coefficient has modulus at most
\[
       n(n+1)+c^2+C e^{2t}+m_j^2\operatorname{sech}^2t .
\]
This follows from the spherical Laplacian in polar coordinates. Propagate \((Y,Y_t/h)\) with \(h=n+C+C(n+1)e^{-2t}+Ce^t\). For fixed sufficiently large \(C\), \(h^2\) dominates the last display and \(|h'/h|\le2\). The system's row norm is at most \(h+3\). At the start its norm grows at most polynomially in \(n+1\) by elliptic Sobolev estimates on the real sphere. The integral of \(h+3\) is at most \((n+C')t+C'(n+e^t+1)\). For \(t\ge1\) move horizontally from \(\pi/2\pm it\) to any desired real part modulo \(2\pi\). There \(\cot\theta\) and \(\csc\theta\) are bounded, and propagation using normalization \(n+C+Ce^t\) costs at most \(e^{C(n+e^t+1)}\) over a uniformly bounded length. The maximum modulus principle fills in \(e^{-1}\le|w|\le e\) using its two bounding circles. Consequently, uniformly for real \(\phi\),
\[
                  |\Phi_j(\theta,\phi)|\le e^{C(n+1)}W^{n+C}e^{CW}.
\]
The absolute value of the separated azimuthal factor is one. An imaginary continuation of \(\phi\) on a fixed compact strip, if needed for local real analyticity, costs \(e^{C|m_j|}\).

**What worked.** The coordinate singularities at the poles can be bypassed at large imaginary angles, and their regularity on the sphere fills the bounded annulus. The azimuthal term contributes \(O(n)\) to the integrated exponential loss on the chosen vertical line, leaving the coefficient of \(n\log W\) equal to one.

## Experiment 2. Uniform outgoing radial normalization

Impose \(\Phi_j\) as Dirichlet datum on the true wall in the outgoing problem. The physical solution is \(V_j(\xi)\Phi_j(\omega)\), \(V_j(\xi_0)=1\), by the separated projection and exterior uniqueness argument in [the spheroid experiment](spheroids.md). The fixed-\(k\) exterior Dirichlet-to-Neumann map gives a polynomial \(H^{-1/2}\) bound on its physical normal trace. Smooth positive coordinate conversion on the true wall then gives a polynomial bound on \(V'_j(\xi_0)\). On compact subsets of \(\Omega\), the radial equation
\[
            (P V'_j)'=(\lambda_j+\sigma m_j^2/P-c^2\xi^2)V_j
\]
for the state \((V_j,V'_j/(1+n))\) yields \(|V_j|\le C_K e^{C_K n}\). All initial and continuation bounds are for the outgoing unit-boundary response, avoiding division by any special-function values.

For \(|\arg \xi|\le\pi/4\) large let \(R=f\xi\). Uniformly for real \(\omega\),
\(
 X=R\omega+O(1/R)
\)
with bounded symbol derivatives, and for every compact real boundary source \(y\) choose the branch \(|X-y|_{\mathbb C}=R-\omega\cdot y+O(1/R)\). In the outgoing representation \(e^{ik|X-y|_{\mathbb C}}/(4\pi |X-y|_{\mathbb C})\) and its source derivatives through order two are bounded by \(C|R|^{-1}|e^{ikR}|\). This follows by differentiating the explicit kernel and the square root. These bounds control the \(H^{1/2}\) test norms in the representation paired with the Neumann trace. Project the represented solution onto \(\Phi_j(\omega)\) over the *real* sphere; the projection equals \(V_j\) on the real interval and by analytic continuation on the sector. It follows that
\[
    |R e^{-ikR}V_j(\xi)|\le C(1+n)^C
\]
uniformly there. On each meridian the total field \(U=e^{ikd\cdot X}-\sum_j g_j V_j\Phi_j\) is holomorphic on \(\Omega\times\mathbb C^*\) and has log-positive growth at most \(C_K(1+W)\) on compact radial subsets. The preceding radial bound gives the same angular type for its scattered part multiplied by \(R e^{-ikR}\), uniformly on the far sector. The reflected field \(U^\#(\xi,w)=\overline{U(\bar\xi,1/\bar w)}\) obeys the corresponding incoming estimate. These claims follow by summing the single factorial against \(W^n\), the exponential losses in \(n\), and the \(O(n)\) multiplicity.

**What worked.** Projection over the real sphere reduces complex radial estimates to ordinary compact-source Green kernels and smooth boundary maps. **Limitation.** These estimates provide outgoing control on the positive far sector. Growth on a distant part of the other oblate sheet is unnecessary.

## Experiment 3. A common-zero curve on a meridian must have constant radial coordinate

For a fixed \(\phi\) put \(a=d_z,\ b=d_x\cos\phi+d_y\sin\phi\), and \(v=a\cos\theta+b\sin\theta-1\). Call the meridian regular for this calculation when \(a^2+b^2>0\). The other azimuths form a finite set, occurring only for transverse incidence. For regular \(\phi\), \(w\mapsto v\) is a finite proper quadratic map \(\mathbb C^*\to\mathbb C\). In particular \(W\le C_\phi(1+|v|)\). The elementary projection identity is
\[
            d\cdot X-R=Rv+
                 f b\,[\sqrt{\xi^2-\sigma}-\xi]\sin\theta .
\]
The correction in the far sector has modulus at most \(C_\phi(1+|v|)/|R|\). The preimages of \(v=0\) are fixed finite nonzero angular values. In general they are complex angles, for which the same angular bound applies.

Let \(H=e^{-ikR}U\). Its symmetric product over the two angular preimages of \(v\) is an entire function of \(v\), holomorphic jointly in \((\xi,v)\in\Omega\times\mathbb C\). At \(v=0\) each factor is \(1+O_\phi(|R|^{-1})\) in the far sector. Thus the exceptional set of radial parameters where the product vanishes at zero is discrete in \(\Omega\). A closed nonconstant-\(\xi\) common-zero curve of \(U,U^\#\) would project properly onto a closed curve in the zero set of this product. Each point of its image has a common lift satisfying
\[
     \exp\big|\Im\big(kRv+O_\phi((1+|v|)/|R|)\big)\big|
                       \le C_\phi |R|^{-1} e^{C_\phi(1+|v|)} .
\]
Consequently \(|v|\ge c_\phi\log|R|-C_\phi\) there, and \(|\Im(kRv)|/|kRv|\le C_\phi/|R|\) for all sufficiently far points of the curve. Jensen gives a uniform \(O_\phi(|R|T)\) bound on the number of curve fiber points in \(|v|\le T,\ T\ge1\), using the normalized symmetric product.

The angular trace argument in [the ellipse audit](soft-ellipse-angular-audit.md), Experiment 3, now applies literally on \(\Omega\). Locally normalize the entire-in-\(v\) product at \(v=0\) away from its exceptional base values. The traces \(\sum_C v^{-q}\), \(q\ge2\), are holomorphic there by the rescaled-divisor area estimate. On the far strip in the coordinate \(\log R\), \(\sum_C(kRv)^{-2}\) lies in a cone of angular width \(O(1/|R|)\) about the positive real axis and has magnitude \(O(1/(|R|\log|R|))\). A nonzero such function has harmonic argument with gradient \(O(e^{-\Re\log R})\) on the real centerline, preventing its modulus from tending to zero. Therefore every far fiber is empty. The remaining even moments vanish on the whole connected \(\Omega\) minus the discrete exceptional set. The poles with negative integer residues of \(\sum_C(v^2-z)^{-1}\) exclude every other fiber there. A nonconstant holomorphic projection cannot lie in the exceptional set. This proves verticality for each regular real meridian; it does not require estimates uniform as \(\phi\) approaches an exceptional azimuth.

**What worked.** Each meridian has its own complex forward normalization point. The physical incident direction need not belong to that meridional plane. **What could go wrong.** Projecting the full zero loci of the outgoing and incoming fields separately then intersecting could match different complex angular lifts. Instead project an actual common component.

## Experiment 4. Verticality on slices identifies arbitrary smooth walls

Define \(Z_{\mathrm{axis}}=\{\xi\in\Omega: U(\xi,\omega_{\mathrm{north}})=0\}\). At the north pole \(\omega_{\mathrm{north}}\) this function is independent of \(\phi\) by spherical regularity, including after radial continuation. It is holomorphic in \(\xi\), and its far real value is \(e^{ikRd_z}+O(R^{-1})\). Thus \(Z_{\mathrm{axis}}\) is discrete, for transverse as well as oblique and axial incidence.

At any rival boundary point away from the symmetry axis, prolate focal segment and oblate focal ring, choose a small one-sided boundary chart and reach its exterior through a path in the connected rival exterior avoiding the focal set. Removing those smooth sets of codimension at least two leaves the open set path connected. Lift to the spheroidal coordinate continuation. The prolate coordinates are globally regular off the segment, the oblate real coordinates form a regular two-sheeted cover away from the ring. The rival field and the chosen continuation agree along that path by Rellich and local unique continuation, hence through the one-sided chart. Its physical wall is consequently in \(U=U^\#=0\) on that single local sheet.

On a subpatch where \(\phi\) restricted to the wall is a submersion, intersect with a regular meridional plane. Its intersection is a smooth one-dimensional arc in \((\xi,\theta)\). On the meridian every common complex curve has constant \(\xi\), and common isolated zeroes are locally isolated. Local finiteness of irreducible germs therefore makes \(\xi\) constant along this arc. A one-dimensional complex component at that radial coordinate in \(\Omega\times\mathbb C^*\) fills its angular fiber, so continuation to \(\theta=0\) implies \(\xi\in Z_{\mathrm{axis}}\).

Such submersion points at regular azimuths are dense in each chart. Indeed an open wall portion on which its longitude differential vanished would lie locally in a single meridional plane. That portion would be open in the two-dimensional \((\xi,\theta)\) coordinates. The slice field would vanish identically by real analyticity and continuation on \(\Omega\times\mathbb C^*\), contradicting the incident wave plus \(O(1/R)\) at far real points on that slice. This argument applies at the exceptional azimuths too. On a submersion patch the inverse-function theorem then gives density after deleting the finitely many exceptional azimuths. Continuity and closed discreteness of \(Z_{\mathrm{axis}}\) force \(\xi\) to be constant throughout each connected chart. Its two-dimensional wall patch is open on that radial level, so the separated field vanishes on an open spherical angular patch and then everywhere on \(S^2\) by real analyticity. This also covers regular points of the oblate coordinate level \(\xi=0\).

No second real coordinate level \(\xi_*\ne\xi_0\) in the real continuation interval is possible. Every total radial mode would vanish at both ends, giving
\[
 0=\int_{\min(\xi_*,\xi_0)}^{\max(\xi_*,\xi_0)}
      P|R_j'|^2+(\lambda_j+\sigma m_j^2/P-c^2\xi^2)|R_j|^2\,d\xi .
\]
In the prolate case \(P>0\) on the whole interval. In the oblate case \(P\ge1\), and \(\lambda_j-m_j^2\ge n-c^2\) by the sector bound in Experiment 1. Thus all sufficiently high total modes vanish on the interval and, by the radial ODE, throughout the exterior. On large positive real levels the total trace differs uniformly from \(e^{ikR d\cdot\omega}\) by \(O(1/R)\). Such traces converge weakly to zero while their \(L^2(S^2)\) norm stays bounded below, contradicting confinement to a fixed finite-dimensional low-mode space. The weak convergence follows by integrating a continuous test over circles perpendicular to \(d\), then applying the Riemann–Lebesgue lemma; density handles \(L^2\) tests.

All rival wall points off the excluded curves therefore belong to the true physical spheroid. The excluded sets have dimension at most one and cannot contain any relative wall interior. Density and closedness give the same containment everywhere. Each nonempty connected compact smooth wall component is both open and closed in the true spheroid by invariance of domain and compactness. Thus it equals that full spheroid. The one-sided boundary and connected exterior then determine its filled interior.

**What worked.** The common value of the continued field on the axis fixes a discrete set of radial levels simultaneously for all longitudes. This avoids assuming rotational symmetry of either the incident field or the competitor. **Scope.** The angular separation and the common axis are properties of the true spheroid. General triaxial ellipsoids require a different coordinate and angular-growth analysis.
