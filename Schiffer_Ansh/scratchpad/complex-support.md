# What complex observation-angle growth detects in the plane

Fix one plane wave at a positive wavenumber \(k\), either homogeneous boundary condition, and the full complex far field. A planar connected admissible obstacle is a Jordan domain. All comparisons below use the same prescribed incidence. A nonanalytic point means a point where the boundary has no real-analytic embedded curve germ.

**Single-wave uniqueness from two boundary points.** Suppose a connected planar obstacle \(D\) has a diameter with two nonanalytic endpoints. Then it is identified among all connected admissible competitors of diameter at most \(\operatorname{diam}(D)\). Within the class having such a pair, even the diameter is unknown and is determined by the data. There is no restriction on \(k\), no convexity requirement, and the rest of the boundary may be analytic. A related test uses two or three nonanalytic contacts with the minimum enclosing disk in place of the diameter endpoints.

## 1. Recover the exterior expansion radius directly from the far field

Let \(\omega(\theta)=(\cos\theta,\sin\theta)\). For a center \(c\) define \(F_c(\theta)=e^{ikc\cdot\omega(\theta)}F(\theta)\). This is the far field relative to \(c\), up to an irrelevant constant incident phase. Write \(F_c=\sum_{n\in\mathbb Z} a_n(c)e^{in\theta}\). The continuation in \(z=e^{i\theta}\) is holomorphic on \(\mathbb C\setminus\{0\}\). For example, a Green representation on any enclosing circle gives this by continuing its plane-wave kernel and normal derivative.

Define \(R_F(c)\) as the infimum of the radii \(R\ge0\) for which the outgoing physical germ at infinity has a single-valued Helmholtz continuation on \(\{|x-c|>R\}\). There is an exact expression
\[
R_F(c)=\frac2k\limsup_{n\to\infty}
\big((n-1)!\max(|a_n(c)|,|a_{-n}(c)|)\big)^{1/n}.
\tag{1}
\]
In fact the outgoing Fourier–Hankel expansion at \(c\) has coefficients equal to the \(a_n(c)\) times a phase and a nonzero normalization whose absolute value is independent of \(n\). At fixed \(r>0\), \(|H_n^{(1)}(kr)|\sim (n-1)!(2/(kr))^n/\pi\). Above the displayed radius the radial series and its derivatives converge locally uniformly by a geometric bound, since fixed-order derivatives introduce at most polynomial factors. Conversely, a continuation outside any smaller radius would have bounded angular Fourier coefficients on each circle there. Separation of variables identifies these coefficients with the same outgoing Hankel modes by continuation of their radial ODE from infinity. Below the displayed radius they are unbounded on a subsequence. [Large-order Bessel asymptotics](https://dlmf.nist.gov/10.19)

Equivalently \(kR_F(c)/2\) is the larger of the two exponential types
\[
\limsup_{\rho\to\infty}\frac1{\rho}\log\max_{|z|=\rho}|F_c(z^{\pm1})|.
\tag{2}
\]
For the two halves of the Laurent series this is the elementary coefficient formula for an entire function of exponential type. Coefficient bounds by \((T+\epsilon)^n/n!\) give the upper bound by summation. A maximum modulus at most \(C_\epsilon e^{(T+\epsilon)\rho}\) gives the converse by Cauchy's estimate at \(\rho=n/(T+\epsilon)\) and Stirling's formula. Replacing \(n!\) by \((n-1)!\) has no effect on the root. The opposite Laurent half stays bounded at the relevant end. If one end has polynomial growth or decays algebraically its type in (2) is zero.

Put
\[
K_F=\bigcap_{c\in\mathbb R^2}\overline B(c,R_F(c)).
\]
For every obstacle producing \(F\), \(K_F\subseteq\operatorname{conv}\overline D\). Indeed \(R_F(c)\le\max_{\bar D}|p-c|\), and the intersection of all disks containing a compact set equals its convex hull. For the last fact, separate any exterior point by a line and approximate its containing half-plane on a fixed compact set by large disks. This construction is related to the convex scattering support of Kusiak and Sylvester. [The scattering support](https://doi.org/10.1002/cpa.3038)

**What worked.** The angular growth measures the smallest excluded disk for continuation from infinity about *each* center. The quantities (1) and (2) depend only on the data.

**Where it stops.** A continued field can satisfy its boundary condition on a smooth wall lying far outside its singularities. The resulting convex core can then have empty interior even when the obstacle has positive area.

## 2. Nonanalytic support points belong to the measured convex core

If \(p\in\partial D\cap\partial\operatorname{conv}\overline D\) is nonanalytic, then \(p\in K_F\). For contradiction take \(|p-c|>r>R_F(c)\), so that the outgoing continuation plus the incident wave gives an analytic field in a neighborhood of \(p\). It agrees with the true field outside both \(\operatorname{conv}\bar D\) and \(\overline B(c,r)\). This joint exterior is connected: intersecting compact convex sets have a star-shaped union, while disjoint convex sets can be bypassed by disjoint thin collars. A supporting line at \(p\) supplies points just outside \(\operatorname{conv}\bar D\), still in the disk exterior. The continuation therefore agrees throughout the connected physical exterior side of a small boundary chart at \(p\). Its trace satisfies the boundary condition on the entire curve germ there.

Here is the required planar local fact. A \(C^1\) Dirichlet or Neumann wall for such a continued field is analytic at \(p\), including a critical point of the continued field. Put the origin at \(p\), with tangent horizontal. For Dirichlet take the real part \(v\); for Neumann take a nonzero real projection of the complex field that vanishes at \(p\). Every nontrivial real projection is nontrivial as a function, since otherwise continuation to the connected physical exterior contradicts the incident plane wave along its axis. The analytic Helmholtz equation makes the first nonzero homogeneous term of \(v\) a harmonic polynomial of degree \(m\ge1\).

* In the Dirichlet case it is \(b\Im(s+it)^m,\ b\ne0\), from its zero on the tangent line. For a wall graph \(t=g(s)=o(s)\) the equation \(s^{-m}v(s,s w)=0\) is analytic in \((s,w)\) near \((0,0)\), with a nonzero \(w\)-derivative there. The implicit function theorem gives a unique analytic \(w\) on both sides and \(g(s)=s w(s)\).
* In the Neumann case the leading polynomial is \(b\Re(s+it)^m,\ b\ne0\), since its normal derivative vanishes on the tangent line. For \(w=g(s)/s\) the tangent flow condition is \(s w'=F(s,w)-w\), where \(F(s,w)=v_t(s,sw)/v_s(s,sw)\). Both partial derivatives have a common removable factor \(s^{m-1}\), and the denominator after removal is nonzero at zero. Here \(F(0,0)=0,\ F_w(0,0)=-(m-1)\). Thus \(s w'+mw=Q(s,w)\) with \(Q(0,0)=Q_w(0,0)=0\). The bounded solution with \(w(0)=0\) is uniquely analytic. Indeed its integral equation is \(w(s)=\int_0^1\tau^{m-1}Q(\tau s,w(\tau s))\,d\tau\). On a small closed sup-norm ball of bounded holomorphic functions on a small disk, this map preserves the ball and is a contraction by the smallness of \(Q_w\). The same contraction gives uniqueness for the continuous solution on a real interval, using the integral equation on both sides of zero.

In both cases analyticity contradicts the assumed point. This proves its presence in every disk defining \(K_F\).

**What worked.** An isolated loss of analyticity at a supporting point already obstructs moving the singular support past it. Local contact can be detected even if almost the whole wall is analytic.

**Where it stops.** A point in a concave indentation need not be approachable from outside the convex hull. The proof gives no such core membership there.

## 3. Turn recovered points into uniqueness at arbitrary frequency

More generally, suppose the observed \(K_F\) has positive diameter \(L\). There is at most one connected admissible candidate of diameter \(L\). Indeed choose endpoints \(p,q\) of a diameter of \(K_F\). Both lie in the convex hull of every candidate. For any candidate attaining the lower bound \(L\), the argument below forces its wall to reach both points, with common supporting lines. The same uniqueness conclusion holds at the lower bound supplied by the circumradius of \(K_F\), when that radius is positive. These are exact-data tests on a proposed candidate without any wall regularity beyond \(C^2\). The nonanalytic markers give sufficient geometric criteria for attaining those data bounds.

Let \(p,q\in\partial D\) be a diameter pair of nonanalytic points, \(L=|p-q|\). Both have supporting lines perpendicular to \(q-p\). By section 2 both lie in \(K_F\), so \(\operatorname{diam}K_F=L\). Suppose a connected equal-data rival \(D'\) has diameter at most \(L\). Its compact convex hull contains \(p,q\) and has diameter at most \(L\). On this hull the linear functional \(x\mapsto(q-p)\cdot x\) has unique minimum \(p\) and unique maximum \(q\). Indeed the hull is contained in both closed radius-\(L\) disks centered at \(p,q\); their supporting lines at the opposite endpoints meet those disks only at those endpoints. Maximizing and minimizing over \(\overline{D'}\) therefore gives \(p,q\in\partial D'\). At \(p\) the two walls have a common supporting line and the same exterior side towards the open free half-plane. By planar boundary-contact propagation for one wave they share their entire boundary. Connectedness of the planar obstacles and their exteriors gives \(D'=D\). For two shapes each satisfying the diameter-pair hypothesis their diameters both equal \(\operatorname{diam}K_F\), so the same proof applies with no prior size information. [Planar contact proof](hard.md)

There is a parallel test using circumradius. Suppose \(D\) is connected and a set \(S\) of its nonanalytic boundary points on its minimum enclosing disk already has that same minimum enclosing disk. Two antipodal points suffice, as do three circle points with the center in their convex hull. Section 2 implies \(S\subseteq K_F\subseteq\operatorname{conv}\bar D\), so \(K_F\) determines the disk including its center, by uniqueness of the minimum enclosing disk. A connected rival with at most this circumradius must lie in that very disk. Every \(p\in S\) is exposed uniquely on its supporting line to the disk, and \(p\in K_F\subseteq\operatorname{conv}\bar D'\) therefore puts \(p\in\partial D'\). Contact again yields equality. Within the class satisfying this circumdisk condition there is no prescribed circumradius.

For a concrete family choose three angular positions with successive gaps smaller than \(\pi\), and put \(r(\theta)=1-\epsilon\prod_{j=1}^3|\sin((\theta-\theta_j)/2)|^3\). For small positive \(\epsilon\) this positive \(C^2\) polar graph is strictly convex (its \(C^2\) distance to the unit circle tends to zero). Its three circle contacts are nonanalytic, since the other two factors are nonzero and \(|t|^3\) has a third-derivative jump. The circle's center lies in the triangle of contacts. Thus the proof permits walls analytic except at three points, with arbitrarily large diameter after dilation. The portions between the markers can vary between the candidates.

**What worked.** The maximum diameter or minimum disk makes a recovered point of a convex hull into an actual wall point. This avoids assuming that a rival has the same shape, symmetry, convexity or orientation.

**Where it stops.** A larger connected rival can contain the markers in the interior of its convex hull. For a disconnected rival the propagation step identifies the component that reaches the marker and can leave other components.

## 4. Exact tests on confocal ellipses and disks

For a noncircular ellipse with foci \(p_\pm\) the [focal continuation proof](phase-ellipses.md) gives
\[
R_F(c)=\max(|p_+-c|,|p_--c|),\qquad K_F=[p_-,p_+].
\]
Indeed a disk enclosing the segment leaves a single-valued exterior branch (take the exterior inverse of the Joukowski map off that segment). An open disk exterior with an uncovered focus would contain a based loop encircling just that focus, accessible by a path from infinity avoiding both foci. The nontrivial focal monodromy contradicts single-valued continuation along that loop. Apply the statement with radii above and below the claimed threshold. Consequently all confocal ellipses have identical first-order growth radii at *every* center, for every incidence and either boundary condition. Their full complex data distinguish them by the shell calculation in the cited note.

For a circular disk centered at \(c\), \(K_F=\{c\}\), either by the same continuation-radius argument using its unique nonremovable point or by the following asymptotic. Fix \(t=ka\), \(a\) its radius. Apart from phases and a fixed normalization, its positive and negative centered Fourier coefficients have moduli \(|J_n(t)/H_n^{(1)}(t)|\) in the soft case and the corresponding derivative ratio in the hard case. The fixed-argument large-order asymptotics give in both cases
\[
 |a_{\pm n}(c)|=(C+o(1))\frac{(t/2)^{2n}}{n!(n-1)!},\quad C>0.
\]
For derivatives use \(J'_n=nJ_n/t-J_{n+1}\) and \(H'_n=H_{n-1}-nH_n/t\). Thus the exponential type (2) at the disk center is zero, but the smaller growth scale retains its radius exactly:
\[
\lim_{\rho\to\infty}\rho^{-1/2}\log\max_{|z|=\rho}|F_c(z)|=ka .
\]
For the upper bound sum the coefficient majorant. With \(y=(t/2)\sqrt{\rho}\), the sum \(\sum n y^{2n}/(n!)^2\) is at most \((\sum n y^n/n!)(\sum y^n/n!)=y e^{2y}\). For the lower bound Cauchy's inequality gives \(M(\rho)\ge |a_n(c)|\rho^n\); choose \(n=\lfloor y\rfloor\) and use Stirling's formula to get logarithm \(2y+O(\log y)\). The negative Laurent half is bounded for \(\rho\ge1\). These estimates prove the actual limit without a favorable-phase assumption.

**What worked.** Two different growth scales measure center and disk radius, respectively. The ellipse gives an exact example where growth at the first scale ignores the entire confocal size parameter.

**Where it stops.** No formula relating the second growth scale to a general smooth wall has been established here. Extrapolating angular coefficients to high complex angles is an exact-data operation.

## 5. Sound-soft extension to every dimension

The diameter and minimum-enclosing-ball theorems of section 3 hold in all \(N\ge2\) for sound-soft obstacles with connected boundaries if the marked boundary germs are \(C^\infty\) and nonanalytic. The rest of each boundary may have the \(C^2\) regularity in the setup. Define \(R_F(c)\) in any dimension by continuation of the uniquely determined outgoing exterior germ, as in section 1; only the planar version of the explicit Laurent formula was needed above.

Two facts change in the proof. First, if the physical field continued through a marked point, its nontrivial real part would be analytic on a full ball and zero on the true wall. The zero set of a nonzero real analytic function has dimension at most \(N-1\). It contains this open smooth boundary germ, hence has dimension \(N-1\) there. Malgrange's theorem that a smooth submanifold in an analytic set of the same dimension is analytic would contradict the marker. Second, the exposed same-side tangency obtained in section 3 identifies the whole connected boundary by the dimension-independent Dirichlet contact theorem. The exterior of the union of two convex compact bodies used in section 2 remains connected in these dimensions. The unique enclosing-ball and diameter arguments are Euclidean and unchanged. [Malgrange's theorem and variants](https://arxiv.org/pdf/0710.3801) · [Dirichlet tangency proof](cusp.md)

For an example with just two exceptional directions, choose a diameter axis \(e\) and put \(r(\omega)=1-\epsilon b(1-(\omega\cdot e)^2)\), with \(b(s)=e^{-1/s}\) for \(s>0\) and \(b(0)=0\). This smooth polar hypersurface is analytic away from its north and south poles and is nonanalytic there (its contact to the unit sphere is flat without agreement). It is strictly convex for sufficiently small positive \(\epsilon\), by \(C^2\)-closeness to the sphere. The two antipodal points realize its diameter.

**What worked.** Convex geometry turns a pair of smooth but nonanalytic wall germs into exactly located contact points at any frequency, including for a rival with only \(C^2\) regularity.

**Where it stops.** The higher-dimensional step uses \(C^\infty\) specifically at the marked germs. No such added regularity is needed for the planar conclusions.
