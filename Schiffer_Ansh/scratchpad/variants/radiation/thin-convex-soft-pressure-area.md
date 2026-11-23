# A single measured column bounds the area of every convex planar generator

Fix a positive wavenumber and one prescribed traveling incident plane wave. A two-direction measurement gives an explicit volume inequality in every dimension for a convex soft candidate, independently of its aspect ratio. In the plane a finite family of computable tests for trial diameter segments removes every reflection-symmetry exception, at any frequency. The constants for these tests involve one-dimensional ODEs and measured Cauchy data; the candidate wall is absent.

## 1. A volume bound which survives arbitrary affine compression

Take a known outer soft obstacle \(D\) and a strictly smaller generating solid \(K\) for the same data. Write \(q_i=\partial_\nu U_i\), with the outward solid normal, and \(s_c(x)=(x-c)\cdot\nu(x)\). For \(c\) in the star kernel of \(K\), define
\[
 E_K(c)=\int_{\partial K}s_c|q_K|^2,\qquad
 P(c)=\int_{\partial D}s_c|q_D|^2 .
\]
The shell dilation identity gives \(E_K(c)=P(c)-2k^2\int_{D\setminus K}|U_K|^2\le P(c)\). Alternatively, with **no candidate outer wall known**, choose an enclosing surface \(\partial Q\) carrying the measured exterior Cauchy data. Replace \(P(c)\) by the outward flux there of
\[
 2\Re[((x-c)\cdot\nabla\bar U)\nabla U]
 -(x-c)(|\nabla U|^2-k^2|U|^2)+(n-2)\Re(\bar U\nabla U).
\]
Its divergence is \(2k^2|U|^2\), so it gives the same upper bound on \(E_K(c)\). Both versions allow subtraction of the measured energy on any already reached fluid region. For a bounded list of possible centers use the maximum \(P_*\) of the uncorrected \(P(c)\), which is affine in \(c\). [Rellich pressure bounds](../../gaussian-beam-conormal-and-eccentric-ellipse.md)

Suppose \(K=c+A K'\), where \(A\) is positive definite, \(|z|\le B\) on \(K'\), and \(z\cdot n_z\ge\sigma>0\) on its boundary. Let \(e\) be a shortest-axis eigenvector of \(A\), with eigenvalue \(b\), and \(t=(x-c)\cdot e\). Direct change of variables in surface measure gives
\[
 \int_{\partial K}{t^2\over s_c}\,ds
  =(\det A)\int_{\partial K'}{b^2(z\cdot e)^2|A^{-1}n_z|^2\over z\cdot n_z}\,ds_z
  \le n(B/\sigma)^2 |K| .
 \tag{1}
\]
Indeed \(b|A^{-1}n_z|\le1\), \(1/(z\cdot n_z)\le(z\cdot n_z)/\sigma^2\), and the remaining flux is \(n|K'|\). Every convex \(K\) admits this normalization with \(B=n,\sigma=1\) by its John ellipsoid. For centrally symmetric \(K\), \(B=\sqrt n\) suffices. Arbitrarily distorted affine images of nonconvex uniformly strictly star-shaped normalized solids are also covered. [John's ellipsoid containment](https://people.math.sc.edu/howard/notes/john.pdf)

For \(\xi\perp e,\ |\xi|^2+\eta^2=k^2,\ \eta\ne0\), use the exact entire receiver
\[
 v=e^{-i\xi\cdot(x-c)}\sin(\eta t).
\]
Its pairing \(B(v)=\int_{\partial K}q_Kv\) is a known linear combination of the measured far field at two reflected observation angles. Equivalently it is the bilinear Green flux \(\int_{\partial Q}(v\partial_\nu U-U\partial_\nu v)\). Since \(|v|\le|\eta t|\),
\[
             |B(v)|^2\le \eta^2 P(c)\,n(B/\sigma)^2|K| .
 \tag{2}
\]
If the scattered data have no affine mirror plane, this is a strictly positive uniform volume lower bound for all convex candidates: maximize \(|B(v)/\eta|\) at each proposed plane, then minimize over the compact parameter space of unit normals and offsets intersecting the enclosure, and use \(P_*\). A positive value of a single such pairing persists on a neighborhood. A zero supremum is exactly invariance of the center-phase-corrected far field under reflection, by the plane-wave difference formula. This makes the finite-cover form of the test explicit. There is no first-eigenvalue restriction on the full room, trial widths, or lengths.

For \(L^2\)-noisy angular data there is a convenient continuous version. Let \(y(\omega)=\widehat q(k\omega)\) in source normalization, \(z_c(\omega)=e^{ik\omega\cdot c}y(\omega)\), \(R_e\omega=\omega-2(\omega\cdot e)e\), and \(\delta(y)=\inf_{e,c}\|[z_c-z_c\circ R_e]/2\|_2\) over all trial normals and centers in the compact enclosure. The odd projection is a contraction and the center phase is unitary, so \(\delta\) is 1-Lipschitz. Integrating (2) in \(\omega\), with \(\eta=k\omega\cdot e\) and \(\int(\omega\cdot e)^2=|S^{n-1}|/n\), gives the noise-aware convex volume bound
\[
 |K|\ \ge\ {(\delta(y_{\rm measured})-\epsilon)_+^2
                 \over n^2 |S^{n-1}|\,k^2 P_*}
\]
when \(\|y-y_{\rm measured}\|_2\le\epsilon\) and the pressure upper bound is independently certified. Any angular convolution with a rotation-invariant normalized heat kernel applied **after** the odd projection can only reduce the numerator norm, giving a valid directly smoothed lower certificate. Uncertainty in an inwardly continued outer pressure is a separate issue.

For a planar centered ellipse with major semiaxis \(a\), minor semiaxis \(b\), there is an alternative sharper bound using \(s'=t(\nu\cdot e)\), where \(e\) is the minor-axis direction. The directional stress identity gives \(\int_{\partial K}s'|q_K|^2\le \int_{\partial D}s'|q_D|^2\). Parametrize both wall graphs by \(t=\pm b\sqrt{1-x^2/a^2}\); their exceptional endpoints have measure zero. Then \(\int_{\partial K}t^2/s'\,ds=\pi ab(1+b^2/a^2)\). Thus the geometric factor in (2) may be replaced by \(1+b^2/a^2\) when using the directional outer pressure. [Directional pressure identity](../../buried-affine-multipliers.md)

**Physical check.** For a true planar disk centered at zero, aim the incident wave along \(e=(1,0)\), and choose \(kR\) to be any positive zero of \(Y_1\). Use a tested plane \(x_1=0\), \(\eta=k,\xi=0\), and \(v=\sin(kx_1)\). In the disk's Fourier representation of its two-direction source difference, the real parts of all odd contributions have the same sign since \(\Re(J_m/H_m)=|J_m/H_m|^2\). In fact \(|B(v)|\ge4\sum_{m\ {\rm odd}}|J_m/H_m|^2\ge8\), including the orders \(1,-1\). For all \(c\in\bar D\), \(P(c)\le2P(0)\le4\pi+24\pi(kR)^2\) by the explicit forward bound on the circle. Every generating convex \(K\) with this particular shortest-axis plane would therefore have \(|K|\ge 8/[k^2(4\pi+24\pi(kR)^2)]\). Arbitrarily high roots may be selected. This test alone does not see the exact mirror plane parallel to the incidence.

## 2. Probes vanishing on a trial diameter segment

Use two spatial dimensions. Let \(S=[p_-,p_+]\) be a diameter segment of a convex candidate \(K\), of length \(L\). Closedness and convexity put the entire segment inside \(\bar K\). In Cartesian coordinates \(x,t\) along and transverse to \(S\), the candidate obeys
\[
   0\le x\le L,\qquad |t|\le w:=2|K|/L,\qquad |t|\le L .
\]
The first and third bounds follow from diameter, and the triangle with base \(S\) gives the second. Put \(\rho=\min(x,L-x)\).

Use elliptic coordinates \(\mu,\theta\) with these endpoints as foci and \(f=L/2\), so the physical complex coordinate relative to the midpoint is \(f\cosh(\mu+i\theta)\). Let \(\phi_j\) be a real \(L^2(d\theta)\)-normalized periodic eigenfunction of \(-\partial_\theta^2+(kf)^2\cos^2\theta\), of eigenvalue \(\lambda_j\). The real ODE
\[
 Y_j''+[(kf)^2\cosh^2\mu-\lambda_j]Y_j=0,\qquad
 Y_j(0)=0,\quad Y'_j(0)=1
\]
gives an explicit physical test \(W_j=Y_j(\mu)\phi_j(\theta)\) solving Helmholtz off \(S\), with zero trace on both lips of \(S\). No radiation condition is needed for testing a bounded enclosure. These tests include square-root endpoint singularities of the derivative; the solution has finite local energy and zero point trace at both ends.

For any candidate, the measured number
\[
 H_j(S)=\int_{\partial Q}(W_j\partial_\nu U-U\partial_\nu W_j)\,ds
       =\int_{\partial K}W_jq_K\,ds                                      \tag{3}
\]
obeys \(|H_j|^2\le P(c_J)\int_{\partial K}|W_j|^2/s_{c_J}\,ds\), where \(c_J\) is the John center. For a strictly nested \(K\) use \(\int_{\partial D}q_D W_j\) instead of the outer flux. For (3), apply Green in the fluid between the two walls, which avoids the interior of \(K\); at endpoint contacts put arbitrarily small circular cutoffs, with vanishing error since the worst derivative is \(O(r^{-1/2})\) and \(U_K\) has zero wall trace. On an overlapping flat arc of \(S\) and the candidate wall the same zero trace holds.

The derivative of the elliptic coordinate has magnitude \(|\nabla\mu|=1/\sqrt{|z-p_-||z-p_+|}\). Along a vertical segment from the slit the farther distance is at least \(L/2\) and the nearer distance at height \(y\ge0\) is at least \((\rho+y)/\sqrt2\). Integration yields
\[
  \mu(x,t)\le {2^{7/4}\over\sqrt L}\,{|t|\over\sqrt{\rho+|t|}},\qquad
  M=\min(4,2^{7/4}\sqrt{w/L})\ \ge\max_{\bar K}\mu .
\]
The ODE estimate for \(|Y'_j|+G_j|Y_j|\), with \(G_j=\sqrt{1+\lambda_j+(kf)^2\cosh^2 M}\), gives \(\sup_{[0,M]}|Y'_j|\le e^{M G_j}\). Also \(\|\phi_j\|_\infty\le(2\pi)^{-1/2}+\sqrt{2\pi\lambda_j}\) by the normalized angular energy. Consequently
\[
 |W_j(x,t)|\le C_j {|t|\over\sqrt{\rho+|t|}},\qquad
 C_j={2^{7/4}\over\sqrt L}\left((2\pi)^{-1/2}+\sqrt{2\pi\lambda_j}\right)e^{M G_j}.
 \tag{4}
\]
Direct enclosure of the two one-dimensional ODE solutions can improve these constants.

Write \(a\ge b\) for the John semiaxes. Then \(2a\le L\le4a\), \(\pi ab\le |K|\le4\pi ab\), and \(\pi b/2\le w\le4\pi b\). The angle between the diameter and the major axis has \(|\sin\gamma|\le4b/L\le2b/a\). For any wall normal, \(s_{c_J}\) dominates the support of the inner John ellipse in that direction. Hence \(s_{c_J}\ge b\), and \(a|\nu_\parallel|\le3s_{c_J}\) by resolving the diameter direction in the John axes.

On wall portions with \(|\nu_t|\ge1/2\), use \(ds\le2|dx|\), \(1/s_{c_J}\le4\pi/w\), (4), and at most two graph values above each \(x\). Their total integral of \(|W_j|^2/s_{c_J}\) is at most \(32\pi C_j^2 w\log(1+L/(2w))\). On the other portions, \(|\nu_\parallel|\ge\sqrt3/2\), \(ds\le2|dt|\), \(s_{c_J}\ge L/(8\sqrt3)\), again at most two values above \(t\), and \(|W_j|^2\le C_j^2|t|\). Combining the estimates gives
\[
 |H_j(S)|^2\le P_* C_j^2
 \left[32\pi w\log(1+L/(2w))+32\sqrt3\,w^2/L\right] .                 \tag{5}
\]
This handles arbitrary convex wall normals including almost vertical tips and does not divide by the smallest star angle. For any trial upper area \(A_0\) the right side may use \(w=2A_0/L\), since each factor increases in \(w\).

## 3. Why a finite positive certificate exists for every physical planar solid

For a fixed trial segment \(S\), failure of **every** left-hand test \(H_j(S)\ne0\) is equivalent to compatibility with that physical Dirichlet slit's far field. Indeed the physical slit solutions for all receiving plane waves \(U_S(\cdot;-\omega)\) expand in these separated Dirichlet radial modes. On the real elliptic cylinder their smooth traces and all needed spatial derivatives have locally uniform expansions by angular elliptic spectral convergence. Projection of the Helmholtz equation gives the radial ODE, and vanishing of the full trace on \(\mu=0\) yields a scalar multiple of \(Y_j\) in each mode. One may choose \(\partial Q\) outside the entire compact set of trial segments, away from the coordinate singularities. Thus if all (3) vanish, the exterior Green flux for \((U,U_S(\cdot;-\omega))\) vanishes for every \(\omega\). This flux is a nonzero fixed constant times \(F(\omega;d)-F_S(-d;-\omega)\): apply the outgoing representation to each cross term with a plane wave; the outgoing-outgoing and plane-plane Wronskians vanish. Slit reciprocity identifies the latter far field with \(F_S(\omega;d)\). Conversely a matching physical slit gives zero flux against each \(W_j\) by Green's identity inside \(\partial Q\) off the slit (both fields have zero trace there and finite tip energy).

No full-dimensional \(C^2\) soft generator has the column of a single straight slit: the slit total has no common real nodal arc outside the slit. An open exposed patch of the generating solid away from the slit would require such an arc, since a positive-area solid has a supporting point strictly on one side of the slit line. This uses the [straight-slit common-zero theorem](../../soft-thin-planar-screens.md). It follows that every trial segment has at least one nonzero measured \(H_j\); no mirror assumption survives.

The length can be explicitly bounded away from zero. For a strictly distinct nested candidate it suffices to require \(kL>1/128\) by the [small logarithmic capacity uniqueness result](../../soft-planar-capacity-projection.md). More generally, to bound the area of **every** convex candidate from the measured data only, use \(y=-\sqrt{8\pi k}e^{-i\pi/4}F\), \(Y=\|y\|_\infty>0\), and work in coordinates scaled to \(k=1\). Put \(B_1=\Gamma(3/4)^2/(2\sqrt\pi)\). The Yukawa transfer in the same reference writes \(w=V+2G*V\) with \(|V|\le p/(1-B_1m)\) when \(B_1m<1\); \(p\) is the equilibrium potential and its mass \(m\) satisfies \(\int p=m\). The Fourier moment of \(2V\) bounds \(Y\) by \(2m/(1-B_1m)\), since \(V\) decays exponentially beyond the support. It follows in both regimes \(B_1m<1\) and \(B_1m\ge1\) that \(m\ge m_*=Y/(2+B_1Y)\). The logarithmic-energy comparison in that reference gives
\[
 kL\ \ge\ k\,\operatorname{cap}_{\log}(K)\ \ge\
 2\exp(-\gamma_{\rm E}-2\pi/m_*)>0.
\]
The second inequality is automatic if the denominator in the logarithmic comparison is nonpositive. The first uses containment in a disk of radius \(L\).

All possible endpoints now range in a compact enclosure with length bounded below. For given physical exact data one may choose a ball in whose exterior the measured solution exists and is everywhere nonzero; every soft generator lies inside by testing its outermost support point on the outward ray. Take a still larger \(Q\) for (3). Parameterize oriented segments and resolve the angular eigenfunctions by reflection classes on the quarter period with Dirichlet or Neumann endpoints. Each resulting Sturm–Liouville branch is simple in that class and can be selected continuously locally in \(L\). Thus \(H_j(S)\) is continuous in segment parameters; each nonzero test persists on a neighborhood. A finite subcover gives a positive lower bound on at least one test at each segment, and upper bounds for the finitely many \(C_j\). The right hand side of (5) tends uniformly to zero as \(A_0\downarrow0\). By (5) it follows that **some positive \(A_0\) excludes every convex solid of area at most \(A_0\)** for each physical one-wave column. Formula (5), the finite certificate of nonzero tests and the explicit diameter bound give a way to certify a particular number; a global search over all smooth walls is unnecessary. Exact real input must supply effective evaluation/error control for its measured integrals for an interval implementation. Near-field continuation from a noisy column can have large errors.

## 4. A reproducible finite test at an exact mirror where all the odd probes vanish

Take \(k=1\), the true ellipse with semiaxes \(5,4\) and incidence in the major-axis direction \((1,0)\). The proposed convex rival has as a diameter the entire focal segment \([-3,3]\times\{0\}\), so \(L=6\) and \(f=3\). The true ellipse contains a disk of radius \(4\), already with three Dirichlet modes below \(1\). The measured far field and the slit are exactly mirror symmetric about the major axis. Test (2) across that axis returns zero identically.

Instead take the fourth Neumann–Neumann angular eigenfunction on \(0<\theta<\pi/2\), counting its ground as the first, and extend evenly by reflection. Min–max against the zero-potential eigenvalues \((2j)^2\), \(j=0,1,\dots\), gives \(36\le\lambda\le45\). On the quarter period \(V=9\cos^2\theta\) decreases, so the derivative of \(\phi^2+\phi'^2/(\lambda-V)\) is \(V'\phi'^2/(\lambda-V)^2\le0\). The maximum of \(|\phi|\) is exactly \(|\phi(0)|\). The true wall is the coordinate level \(\mu_D=\log3\). By separation, its pressure pairing with \(W=Y\phi\) is \(Y(\mu_D)\) times the derivative of its total angular coefficient there: the physical elliptic metric cancels between \(q_D\) and arclength.

For completeness, put \(R=(3/2)e^\mu\) and normalize the outgoing radial solution by \(O=R^{-1/2}g\), \(g\sim e^{iR}\) at infinity. The incoming coefficient of the incident plane projected onto normalized \(\phi\) has absolute value \(\sqrt{2\pi}|\phi(0)|\) by the two stationary-phase points in the angular integral. Its value at the incoming point equals \(\phi(0)\) by the chosen parities. The scattered term is entirely outgoing, and the modulus of the \(\mu\)-Wronskian of \(O,\bar O\) is \(2\) by this normalization. Therefore the exact measured quantity satisfies
\[
 \frac{|H(S)|}{\|\phi\|_\infty}
       =2\sqrt{2\pi}\,\frac{|Y(\log3)|}{|O(\log3)|}.
\]
We bound this ratio using real ODEs only. Since \(\lambda-9\cosh^2\mu\ge11\) before the wall, \(Y,Y'\) are positive there. On each of 16 equal \(\mu\)-intervals use the lower constant coefficient \(36-9\cosh^2\mu_{\rm right}\) in the positive transfer for \(Y''=(\lambda-9\cosh^2\mu)Y\). For the outgoing solution,
\[
  g''+Q(R)g=0,\qquad Q(R)=1-(\lambda-4.75)/R^2+81/(16R^4).
\]
On \(R\ge4.5\), \(Q\) is increasing. At \(R\ge7\), \(Q\ge1-40.25/49>0\), and \((|g'|^2+Q|g|^2)'=Q'|g|^2\ge0\) with limit \(2\) at infinity. This bounds both initial moduli at \(7\). On each of 16 successive backward intervals to \(R_D=4.5\), compare \((|g|,|g'|)\) with the positive constant-coefficient transfer for \(h''=\max|Q|h\); the maximum is at one of the two endpoints and extreme permitted eigenvalues by monotonicity. The directed computations yield \(Y(\log3)>18.83,\ |O(\log3)|<5.886\), and \(|H|/\|\phi\|_\infty>16.04\).

The true ellipse has \(s_0\ge4\), star-angle cosine at least \(40/41\), and \(s_c\le10\) for every \(c\in\bar D\). The forward Morawetz estimate thus yields \(P_*\le(10/4)\,4(41/40)^2(\pi/2+75\pi)\). With trial area at most \(10^{-4}\), (4)–(5) bound the same normalized pairing by \(14.215\), retaining the actual \(\|\phi\|_\infty\) factor on both sides. This excludes all such smooth convex rivals of the specified diameter without assumptions on boundary curvature or local aspect ratio. [Directed decimal replay](../../thin-convex-soft-pressure-check.py)

## 5. A uniform charge budget without a uniform star angle, and moving the cut

In (1)–(5) the weighted norm has a further use. For **every** qualitatively star-shaped matching candidate choose a star center \(c\), regardless of its smallest star angle. Rellich gives
\[
 2k^2\|U_K^0\|_{L^2(Q)}^2\le P_Q(c)\le P_*
\]
because the inner wall term is nonnegative. Here \(U_K^0\) vanishes on the solid and equals its physical total field elsewhere. Choose \(0\le\chi\in C_c^2(Q)\) equal to one on the common candidate enclosure. The positive measure \((\Delta+k^2)|U_K^0|\) contains \(|q_K|\,ds\) on the walls. This follows from Kato's inequality in the fluid and the zero-trace interior extension; at wall points with \(q\ne0\) the inward fluid derivative of the modulus is \(|q|\), and the omitted points have zero target density. Thus
\[
 \|q_K\|_1\le \|(\Delta+k^2)\chi\|_{L^2(Q)}
                    \sqrt{P_* /(2k^2)} .                                  \tag{6}
\]
This depends on the data and enclosure only, including at arbitrarily high index. If a directional or chord multiplier instead gives an upper mass bound, the same second step applies.

Strict nesting yields a sharper endpoint inequality directly on the real shell:
\[
 \|q_D\|_1+\|q_K\|_1+
 \int_{(D\setminus K)\cap\{U\ne0\}}|U|\,|\nabla\arg U|^2
 \le k^2\int_{D\setminus K}|U|
 \le k\sqrt{(|D|-|K|)P_D(c)/2}.
 \tag{7}
\]
Indeed the distribution \((\Delta+k^2)|U1_{D\setminus K}|\) has the two positive wall measures, the displayed nonnegative fluid density, and possibly additional positive nodal measure. Test with one on a neighborhood of the compact shell. Both wall masses enter with the same positive sign. Using any lower bound \(V_{\min}\) on the total variation of a source explaining the one column, e.g. \(\|\widehat q(k\cdot)\|_\infty\), forces \(P_D(c)\ge 2(V_{\min}+\|q_D\|_1)^2/[k^2(|D|-|K|)]\). Every point of a convex candidate is a star center, so (7) confines the *entire* convex solid to a measured half-space, since \(P_D(c)\) is affine in \(c\). This bound also gives a minimum cost in the area of the fluid shell. [Positive amplitude measure](../../soft-acoustic-amplitude-combs.md)

There is a separate extension that handles thin *nonconvex* connected solids. Choose the angular modes in §2 to have definite parity \(\phi_j(-\theta)=\pm\phi_j(\theta)\). The parity is available in the quarter-period construction. The radial IVP gives \(Y_j(-\mu)=-Y_j(\mu)\). The inverse elliptic coordinate \(\mu+i\theta=\operatorname{arccosh}((z-z_c)/f)\) is defined up to \(2\pi i\) periods and the simultaneous sign reversal. Under this reversal \(W_j\) either retains or reverses its sign globally. In particular its **absolute value is single-valued** away from the two endpoints. For a connected solid containing the two endpoints, every exterior loop has equal winding numbers about them: winding is constant on the connected set disjoint from the loop. The square root of \((z-p_-)(z-p_+)\) consequently has trivial monodromy in its exterior, and the logarithm's possible remaining periods do not affect \(W_j\). Thus the exterior branch selected from \(\partial Q\) is a genuine Helmholtz solution everywhere outside this connected solid, even where the straight segment itself lies in the fluid. Near the tips it has the same integrable derivative singularity. Formula (3) consequently continues to hold without \(S\subset\bar K\), and the pointwise modulus bound (4) is unchanged.

For a connected generator with diameter pair \(p_\pm\) that lies within \(|t|\le h\), (3)–(4) now imply \(|H_j(S)|\le C_j\sqrt h\,\|q_K\|_1\), with \(h\) in place of \(w\) in \(M\). Under qualitative star-shapedness alone, (6) or (7) supplies the uniform right side. This gives a quantitative exclusion width via §3 without requiring the tested line to be a reflection detector or to lie in the material. It can also use another independent charge bound on an already reached thin enclosure.

In particular the positive **area** certificate without mirror exceptions extends to all planar affine images of the normalized star-body class \(K'\) in §1 with fixed \(B,\sigma\). Indeed \(B_\sigma\subset K'\subset B_B\), \(2\sigma a\le L\le2Ba\), and \(b\le 2B|K|/(\pi\sigma^2 L)\). The tilt of the physical diameter to the major affine axis has \(|\sin\gamma|\le2Bb/L\). For its unit normal \(e_\perp\), \(|Ae_\perp|\le(1+B/\sigma)b\); the distance of any point from the diameter line is hence at most \(2B(1+B/\sigma)b\). Thus \(h\le4B^2(1+B/\sigma)|K|/(\pi\sigma^2L)\), sufficient for the same finite slit exclusion using (6). Uniformly many intersections with coordinate lines are not required.

**Why small area cannot replace small width for arbitrary stars in a stable test.** In a disk \(B_R\) take a smooth polar graph with base radius \(R/N\) and \(N\) disjoint smooth angular bumps of width \(O(N^{-3})\), each reaching \(R-R/N\) at its center. This is a connected smooth strictly star-shaped \(K_N\Subset B_R\) with area \(O(R^2/N^2)\). Every circle of radius below \(R-R/N\) meets material on \(N\) equally spaced rays. Angular Dirichlet Poincaré on the intervening arcs gives
\[
 \int_{B_{R-R/N}}|u|^2\le (2R/N)^2
          \int_{B_{R-R/N}}|\nabla u|^2
\]
for zero-extended admissible functions; density gives the same bound in the energy space. Any bounded weak energy limit vanishes throughout \(B_R\), while every smooth compactly supported exterior test is eventually permissible. This is the Dirichlet form convergence to the full disk. Outgoing truncation, compactness and uniqueness pass it to fixed-frequency scattering, including local smooth convergence in the free exterior and uniform angular convergence. For instance an unbounded \(H^1\) sequence normalized on a fixed enclosing circle would limit to the homogeneous outgoing disk solution and hence zero, then the real outgoing energy estimate contradicts the normalization. Thus columns of arbitrarily small-area strict stars converge to that of the unchanged disk at any fixed wave. Their widths stay macroscopic. The example gives no equality for two different full columns.

**What worked.** Affine normalization cancels the usual aspect-ratio loss. Slit-adapted waves retain the endpoint singularity that an entire odd plane-wave combination cannot see. The determinant sign of the elliptic cover lets these tests cross a trial segment outside a nonconvex solid, and positive amplitude plus signed pressure supplies the charge norm. **Limit.** The uniform area estimate uses geometric control beyond qualitative star-shapedness. Highly folded or perforated candidate walls and the radial comb example prevent replacing it by a noise-stable area estimate for all smooth shapes.
