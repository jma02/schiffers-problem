# One-wave recovery of hard and componentwise mixed ball arrays

In every dimension \(N\ge2\), let the true obstacle be a finite union of pairwise disjoint closed balls of positive radius. Each ball can separately be hard or soft. The gap between different balls need only be positive. At any \(k>0\) a single prescribed traveling plane wave determines the convex hull of the centers and the radius and label at each vertex. If every true center is a vertex, the obstacle is uniquely identified among **all finite ball arrays** with unknown component count, unknown centers, radii and labels. In particular two arbitrarily positioned hard disks or balls are identified against all such arrays. A single unknown ball is included. The comparison does not assume the rival centers are in convex position.

The soft planar argument is developed in [the two-circle proof](two-circles-reflection.md). The calculations here handle the Neumann reflection in all dimensions, give a local radial spectral proof with mixed endpoint conditions, and include the unknown-label bookkeeping.

## 1. Reflect a Neumann sphere in any dimension

About a center \(c\) and radius \(a\) put \(t=\log(r/a)\), \(p=(N-2)/2\), \(v=e^{pt}U\), \(q(t)=k^2a^2e^{2t}-p^2\). The total field satisfies
\[
 v_{tt}+\Delta_{\mathbb S^{N-1}}v+q(t)v=0 .
\]
At a hard wall \(v_t(0)=p v(0)\). At a soft wall \(v(0)=0\). Write \(Ty(t)=y(t)+\int_0^t K(t,s)y(s)\,ds\). For the hard condition the kernel is given on \(0\le s\le t\) by
\[
 K_{tt}-K_{ss}=[q(s)-q(-t)]K,\quad
 K(t,t)=g(t)=-2p+\tfrac12\int_0^t(q(u)-q(-u))\,du,\quad
 K_s(t,0)=pK(t,0).
\]
To construct it set \(\alpha=(t+s)/2,\ \beta=(t-s)/2\), \(P(\alpha,\beta)=q(\alpha-\beta)-q(-\alpha-\beta)\). In these variables \(K_{\alpha\beta}=PK\), \(K(\alpha,0)=g(\alpha)\). With \(h(\beta)=K(\beta,\beta)\) its integral equations are
\[
\begin{split}
K(\alpha,\beta)&=g(\alpha)+h(\beta)-g(\beta)
       +\int_\beta^\alpha\int_0^\beta P(u,v)K(u,v)\,dv\,du,\\
h(\beta)&=e^{-2p\beta}g(0)+2\int_0^\beta e^{-2p(\beta-u)}
       \left[g'(u)+\int_0^u P(u,v)K(u,v)\,dv\right]du .
\end{split}
\]
In fact \(h'=2K_\alpha(\beta,\beta)-2ph\) is precisely the Robin condition. After substituting the second line into the first, its Volterra iterates converge uniformly on every finite triangle. On \(\alpha+\beta\le T\) the linear integral terms are bounded by \(C_T\int_0^{\alpha+\beta}\sup_{u+v\le l}|K(u,v)|\,dl\), which yields a factorial majorant. Differentiation gives the PDE and smoothness to both edges.

Two integrations by parts give \((\partial_t^2+q(-t))Ty=T(\partial_t^2+q(t))y\) for \(y'(0)=py(0)\). The diagonal condition cancels the endpoint term at \(t\) and \(K_s(t,0)=pK(t,0)\) cancels the term at zero. Also \((Ty)'(0)=(p+K(0,0))y(0)=-py(0)\). Therefore \(v(-t,\omega)=Tv(t,\omega)\), \(t\ge0\), joins to the exterior with the correct first derivative and weak equation. Elliptic regularity makes this a genuine analytic continuation wherever the whole exterior radial segment \(a\le r\le ae^t\) is available on an angular neighborhood. For the soft condition use \(v(-t,\omega)=-Tv(t,\omega)\) with diagonal \(g(t)=\frac12\int_0^t(q(u)-q(-u))du\) and \(K(t,0)=0\); here the integral formula for \(K\) has \(h=0\). This proves the same exterior-ray rule for both labels.

**What worked.** The log-radius factor changes the physical Neumann condition to Robin. Its sign changes upon reflection and the nonzero kernel value \(K(0,0)=-2p\) implements that change.

## 2. Identify the measured center hull

Write \(B_i=\bar B(c_i,a_i)\), \(H=\operatorname{conv}\{c_i\}\), and \(I_i(y)=c_i+a_i^2(y-c_i)/|y-c_i|^2\). Start with \(K_i^0=B_i\) and set
\[
 K_i^{j+1}=\operatorname{conv}\left(\{c_i\}\cup
                   \bigcup_{h\ne i} I_i(K_h^j)\right).
\]
The compact convex sets are decreasing and, after the first step, lie strictly inside their own ball by positive separation. The field extends single-valuedly off their union at every step. Indeed an interior point outside \(K_i^{j+1}\) has an available radial reflection segment since any outer obstruction \(y\in K_h^j\) would put the point in \([c_i,I_i(y)]\). The reflected field agrees by continuation with existing values on the connected overlap \(B_i^\circ\setminus K_i^j\) and near its wall. Distinct ball interiors are disjoint. Distance to \(H\) contracts by a uniform factor at each step because \(I_i(y)=(1-\tau)c_i+\tau y\), where \(\tau\le \max_{i\ne h}a_i^2/(|c_i-c_h|-a_h)^2<1\), and distance to a convex set is convex. Hence the measured field extends outside \(H\). For one ball the first iteration already leaves only its center.

A compact convex carrier is a compact convex set off which the measured outgoing germ is a single-valued Helmholtz field. The complements of two compact convex sets have connected common exterior. For disjoint sets one can detour around each; for intersecting sets their union is star shaped about a point in the intersection, so its exterior is connected. Thus fields glue to the exterior of the intersection. It suffices to show every carrier contains each vertex of \(H\). Intersect such a carrier with \(H\); if the intersection is empty the outgoing field would be entire and zero, which is incompatible with the incident plane wave on any ball. Otherwise, if a vertex were absent, translate it to zero, let \(n\) expose that vertex and enclose the reduced carrier by a smooth compact integration surface confined to \(y\cdot n<-\delta\). On an open outward patch of the sphere of true radius \(a\), the Green representation of the scattered field and the reflected continuation agree and obey the true boundary condition.

Complexify a great circle there by \(X=a[\cos(t+is)n+\sin(t+is)e]\) with \(e\perp n\). Put \(m_t=\cos t\,n+\sin t\,e\), \(\ell_t=-\sin t\,n+\cos t\,e\). For small real \(|t|\) and all real \(s\),
\[
 (X-y)^2=a^2+|y|^2-2a\cosh(s)m_t\cdot y-2ia\sinh(s)\ell_t\cdot y .
\]
Uniformly on the integration surface its real part is at least \(a^2+a\delta\cosh(s)\) after reducing the margin. Its square root remains on the principal branch, in \(|\arg R|<\pi/4\), with \(|R|=O(e^{|s|/2})\). The outgoing fundamental solution is a constant times \(R^{-(N-2)/2}H^{(1)}_{(N-2)/2}(kR)\). The kernel, its first source derivatives, and also one further field derivative multiplied by \(X\) are bounded by \(C\exp(Ce^{|s|/2})\) by fixed-order Hankel asymptotics in this closed sector. Hence both the scattered value and its complex radial derivative \(a^{-1}X\cdot\nabla U^s\) have that bound. The incident wave grows as \(\exp(c e^{|s|})\) by choosing \(e,t\) with \(d\cdot\ell_t\ne0\) and the appropriate sign of \(s\). Its radial derivative has the additional factor \(ik d\cdot X/a\), of magnitude at least \(k|\sinh(s)d\cdot\ell_t|\). Either continued wall condition is impossible. Every vertex is forced into every convex carrier. Thus \(H\) itself is the least carrier, determined by the datum.

**What worked.** Differentiating the continued Green representation on the complex sphere costs only a polynomial in \(e^{|s|}\), while the normal derivative of the incident wave retains its larger exponential rate.

## 3. Two concentric radial boundary conditions on a sector are impossible

Suppose an exact Helmholtz total field is defined in an infinite open spherical cone about an origin, has unit traveling incidence plus decaying scattered field at radial infinity there, and satisfies a homogeneous wall condition on two positive radii throughout an open angular subcap. Either type can be chosen independently at the two radii. In \(t=\log r\) let \(v=e^{pt}U,\ q(t)=k^2e^{2t}-p^2\). On the interval \(t_1\le t\le t_2\) use a real orthonormal Sturm–Liouville basis \(\phi_j\) for \(L=-\partial_t^2-q(t)\), with Dirichlet or \(\phi_j'=p\phi_j\) separately at each endpoint according to its actual condition. Write \(c_j(\omega)=\int v(t,\omega)\phi_j(t)\,dt\). Then \(\Delta_{\mathbb S^{N-1}}c_j=\lambda_j c_j\). Moreover every angular derivative of every fixed order of \(c_j\) is \(O_b((1+|\lambda_j|)^{-b})\) for every \(b\), locally on the angular cap. Indeed \(L^b v=\Delta_{\mathbb S^{N-1}}^b v\) and each such function and all its angular derivatives obey the original radial boundary conditions. Integrate repeatedly against the self-adjoint radial eigenfunction; all large \(\lambda_j\asymp j^2\) are positive.

Continue \(\phi_j\) by its radial ODE for all \(t\ge t_2\). When \(\lambda_j+q(t)>0\),
\[
 \frac{d}{dt}\left(|\phi_j|^2+\frac{|\phi'_j|^2}{\lambda_j+q(t)}\right)
 =-\frac{q'(t)|\phi'_j|^2}{(\lambda_j+q(t))^2}\le0.
\]
Large \(j\) have positivity already on the original interval. The normalized eigenfunctions and their first derivatives have polynomial \(j\)-bounds there by one-dimensional elliptic estimates or the integral energy identity and Sobolev embedding. The finitely many low modes have positivity from some later time. Thus all extended eigenfunctions retain a fixed polynomial \(j\)-bound on \(t\ge t_2\); their first two derivatives have such bounds on every finite \(t\)-interval. Consequently \(\sum c_j(\omega)\phi_j(t)\) solves the transformed elliptic PDE throughout the outward cone by locally differentiating the series. It agrees with \(v\) on the initial interval by completeness, hence everywhere by unique continuation.

When \(N\ge3\), its uniform bound on each outward ray implies \(U=e^{-pt}v\to0\). When \(N=2\), each fixed \(\phi_j(t)\to0\) by ordinary fixed-order Bessel asymptotics after changing back to \(r=e^t\); the order can be real or imaginary. Dominated convergence using the polynomial eigenfunction bounds and rapidly decreasing coefficients gives the same conclusion. This contradicts unit incident modulus.

At each recovered vertex an open cone of directions exposing it misses \(H\) at every positive radius. The datum's continued field satisfies the true spherical condition at its true radius on this cone. No other radius can carry either condition. At the identified radius the two types cannot hold together by Cauchy uniqueness. This recovers both radius and label.

**What worked.** The series only needs two locally convergent derivatives to rejoin the physical field. Repeated radial integration by parts gives all polynomial orders uniformly on angular compact sets, and therefore works also for general angular dependence in dimension \(N>2\).

## 4. Eliminate extra balls at any eigenfrequency

If all true centers are vertices, a rival of any finite ball count has the same hull and consequently the same labeled ball at each true center. Any extra rival ball lies entirely in the true fluid. The true field solves Helmholtz through its interior and satisfies the rival condition on the entire sphere, by equality in the rival exterior and continuity. Its regular spherical harmonic expansion at that center can contain only finitely many degrees. Indeed for any individual degree \(\ell\) with \(\ell(\ell+N-2)>k^2a^2\), the angular energy in the interior ball already exceeds \(k^2\) times its mass, whereas integration by parts would give equality for either homogeneous boundary condition. Each remaining regular radial Bessel mode extends to the whole space and tends to zero on real rays at infinity. A finite sum of them agreeing with the total field on the ball would agree throughout the connected true exterior, contrary to the traveling incidence. Thus no extra ball exists.

**What worked.** Regularity in an extra ball removes all sufficiently high modes even when the measurement frequency is an interior Dirichlet or Neumann eigenfrequency. **Remaining case.** This proof identifies exposed vertices without assumptions on the positions of other centers, but an arbitrary interior true center is not recovered merely from comparison of the convex hulls. General smooth rival geometries need not supply a complete spherical boundary.

## 5. Recover the middle ball in a three-ball line arrangement

There is injectivity among arrays of at most three arbitrarily positioned balls, with componentwise unknown hard or soft conditions. The only case left by Experiment 4 has three distinct collinear centers. The datum's segment hull forces every other array to lie on the same axis. Identify this axis with the real line, in order from left to right. The two extreme balls and their labels are already recovered. The proof uses the actual outgoing fields contributed by individual balls.

Namely the exterior Green representation of \(U^s\) splits into a sum \(\sum_i w_i\), an outgoing simple or double layer (or the usual sum) on the \(i\)th sphere with its total Cauchy data. Green's identity for the entire incident wave on a filled ball supplies no exterior contribution, so either the total-field or the scattered-field formula gives the same individual outgoing germ. Each \(w_i\) is regular outside \(B_i\). Inside \(B_i\) it continues off \(K_i^\infty\) from Experiment 2 by \(U-I-\sum_{j\ne i} w_j\), since every other layer is already regular throughout this ball. The limiting set \(K_i^\infty\) lies on the center line and strictly inside \(B_i\). The least convex continuation carrier \(J_i=[l_i,r_i]\) of \(w_i\) is therefore a segment there, possibly a point. It is nonempty. Otherwise the outgoing field \(w_i\) is zero. Then the effective incident field \(I+\sum_{j\ne i}w_j\) is regular throughout \(B_i\) and satisfies its wall condition. The finite-degree expansion in Experiment 4 would make this effective incident field decay at infinity by continuation off the other disjoint balls, which contradicts its traveling incident part.

For precision, the least carrier exists here by intersecting all convex carriers with the known segment \(K_i^\infty\); the resulting closed intervals have a nonempty total intersection by compactness and the preceding entire-field exclusion. On the exterior of their intersection the continuation is obtained by gluing. Every endpoint of \(J_i\) is nonremovable as a germ of \(w_i\) from the complement of \(J_i\). An extension through a neighborhood of that endpoint would give a strictly shorter interval carrier (or no carrier for a point).

For configurations with a common known extreme ball, its physical Cauchy data, and hence the outgoing layer \(w_i\), agree for both. Indeed their outward collars agree by Rellich and the continuation in Experiment 2 off the center segment. A full thin spherical collar avoiding every other ball of both arrays is connected, so continuation propagates the equality around it. This reasoning also reconstructs the collar's traces uniquely from the exact data. Subtracting the two recovered end-ball contributions from \(U^s\) leaves the middle layer when there is just one middle ball.

Denote the right endpoint of the left known layer's carrier by \(\alpha\) and the left endpoint of the right layer's carrier by \(\gamma\). Let \(c,a\) be the middle center and radius, and \(J=[l,r]\) its individual outgoing carrier. Then
\[
      l=c-\frac{a^2}{c-\alpha},\qquad
      r=c+\frac{a^2}{\gamma-c}.
\]
First reflect the middle-wall total field as in Experiment 1. Its exterior effective incidence has only the two known interval carriers as possible singular sets, while \(w_i\) itself was already regular in the exterior of its middle ball. Every radial segment from its boundary is available except where it hits these intervals. Kelvin reflection therefore reconstructs \(w_i\) off the closed interval between the two displayed points, by subtracting its effective incidence inside its own ball. Conversely, if the total were regular across the displayed left point, reflect in the reverse direction. On the negative-log-radius side the same Volterra construction has potential \(q(-t)\) and Robin parameter \(-p\), or Dirichlet data if the wall is soft. The interior radial segment from the wall to the proposed left point is available on angular neighborhoods through and slightly past it, since all remaining singularities are on the enclosed interval. This would continue the total across \(\alpha\) and agree with its old germ on the connected local complement of the interval there. All pieces except the left known layer are regular at \(\alpha\). Its genuine endpoint singularity makes that impossible. The right endpoint is identical with left and right exchanged. In particular each endpoint of the middle carrier is actually detected, with \(\alpha<l<c<r<\gamma\).

Equating \((c-l)(c-\alpha)=(r-c)(\gamma-c)=a^2\) gives
\[
        c=\frac{r\gamma-l\alpha}{r+\gamma-l-\alpha},
        \qquad a=\sqrt{(c-l)(c-\alpha)}.
\]
Its label is determined from the continued Cauchy data on its exposed cap perpendicular to the axis: conflicting types at the same radius would give zero Cauchy data on that cap. If the true array has three balls, the residual outgoing field is nonzero by the individual nonvanishing argument, so a two-ball rival is impossible as well.

**What worked.** A pair of *known* outside singular endpoints is reflected to the two *measured* endpoints of the remaining outgoing contribution. The reverse reflection prevents cancellation exactly at either endpoint, for all positive frequencies and either wall type. **Remaining case.** A rival with several unresolved interior balls can split the residual interval carrier into several separate pieces. The two extreme endpoints of their total contribution alone do not give each middle radius.

## 6. Countable ambiguity for arbitrarily many collinear balls

For the full collinear problem take the data-defined closed subset \(\Sigma\) of the center line consisting of points where the physical field on the complement of that line does not extend across a neighborhood, agreeing with the given upper and lower germs. In two dimensions use the determined continuation off the bounded center segment to put both half-plane germs on the same branch. For an arbitrary compatible array let its individual segments \(J_i=[l_i,r_i]\) be in increasing order as above. The others' layers are regular near \(J_i\); hence both of its endpoints belong to \(\Sigma\) and \(\Sigma\subset\bigcup_i J_i\). Distinct segments have positive gaps by ball separation. The open intervals \((r_i,l_{i+1})\) are thus actual connected components of the relative complement of \(\Sigma\) on the center line. These complementary open intervals form a countable data-determined collection.

For each interior index the reverse-reflection proof from Experiment 5 applies with \(\alpha=r_{i-1}\), \(\gamma=l_{i+1}\). More distant carriers do not shorten either available first radial segment. It shows \(l_i<c_i<r_i\) and gives the same two-sided formulas for the actual center and radius. Consequently a compatible array of three or more balls is uniquely determined by the finite ordered list of complementary gaps which actually separate its individual layer carriers, together with its types; its two extreme balls are already known. The types of the reconstructed spheres are fixed by testing their Cauchy data on caps off the line. There are thus **at most countably many** generating finite ball arrays for any collinear, nonsingleton center hull, over all finite counts and physical labels. If \(\Sigma\) has finitely many complementary gaps inside its hull, the list is finite. If each individual singular set fills its segment and the ball count is specified, the actual gaps and hence the entire reconstruction are fixed whenever that count exhausts the available gaps.

**What worked.** The incident far column gives the full regularity locus along the recovered line; every gap between neighboring source segments is observable even if individual segments themselves have additional regular subintervals. **Remaining case.** The assignment of such internal gaps to component boundaries is not proved unique in general.

## 7. Finitely many candidate balls above each positive radius

For an arbitrary fixed collinear datum the collection of individual generating balls with radius at least \(\varepsilon>0\) is finite, over all compatible arrays and all their labels. Fix the real two-plane through the center line with direction space containing \(d\) (any such plane if \(d\) is parallel to the line). The physical field continues off the center line in this plane. On either open half-plane \(P\) in it consider the two real analytic scalars
\[
    A=\operatorname{Re}U,\qquad
    J=\operatorname{Im}(\overline{\partial_1 U}\,\partial_2 U)
\]
in oriented orthonormal planar coordinates. For the argument with \(J\) at least one half-plane with nonzero far field on an open arc is required. There is one: the measured forward far field has positive imaginary part by the optical theorem and nonzero scattering, and \(d\) belongs to the direction circle of this plane. On that half-plane neither scalar vanishes identically. For \(A\) use the traveling-wave limit along a ray and a suitable sequence of radii. For \(J\) take \(\omega\ne\pm d\) in the plane with \(F(\omega)\ne0\); the gradient far expansion has leading cross term a nonzero real multiple of
\[
 r^{-(N-1)/2}\det(d,\omega)
       \operatorname{Im}\!\left(e^{ikr(1-d\cdot\omega)}F(\omega)\right).
\]
A constant phase from the affine origin can be included in the nonzero amplitude. Along a sequence of radii this term dominates the smaller remainder.

Every candidate soft semicircle in \(P\) lies in \(A=0\); every candidate hard semicircle lies in \(J=0\) since both real meridian gradients must be tangent to that circle. All centers lie in the bounded measured segment. All radii are bounded above: the two extreme balls are known, and every interior ball is disjoint from them. If infinitely many distinct circles had radii at least \(\varepsilon\), a subsequence with fixed label would converge in center and radius to a genuine circle. Choose any interior point of its top arc. The planar real analytic zero set of the relevant scalar has only finitely many local one-dimensional branches. Infinitely many different nearby circular arcs are impossible. Equivalently each of the locally finite analytic arcs can agree with at most one circle, since distinct circles intersect in at most two points. This proves the finiteness. Consequently for every fixed positive lower radius the full obstacle list is also finite; the number of components need not be fixed in that assertion.

For a truly collinear three-ball array an additional geometric restriction holds on any possible many-ball rival. Its middle balls, if there are several, are **all strictly inside the true middle ball**. With the notation of Experiment 5, its first intermediate center \(x\) has radius \(\sqrt{(x-l)(x-\alpha)}\), and its last center \(y\) has radius \(\sqrt{(r-y)(\gamma-y)}\); the extreme endpoints \(l,r\) of the measured residual carrier are inherited from these first and last intermediate layers since the others are regular there. One has \(l<x<y<r\). The first radius function is strictly increasing with derivative greater than one; the second is strictly decreasing with derivative less than minus one. If \(x\ge c\), the first ball contains the true middle ball, including \(y\) because \(y<r<c+a\) and \(y>x\). That contradicts the disjoint rival balls. The analogous argument gives \(y>c\). Thus the first ball (\(x<c\)) and last ball (\(y>c\)) are both strictly contained in the true ball, by the same derivative bounds from their equality at \(c\). Every intervening ball has its axial interval between those of the first and last. For collinear balls this also implies strict containment.

**What worked.** The meridian determinant uses a single nonzero planar far-field coefficient, since the meridian can be chosen to include the incident direction. The two endpoint inversion formulas have strict radial monotonicity stronger than translation of their centers. **Remaining case.** Countless tiny candidate radii near singular points of the center line are not excluded by local analytic stratification away from that line.

## 8. No bound on the number of rivals for a small middle ball

For the collinear three-ball true case, suppose its measured middle radius \(a\) obeys \(ka<\pi/4\). If the middle ball is soft, it is identified against **arbitrarily many** componentwise mixed ball rivals. The two outer balls can have any radii and separation. The conclusion also holds for a hard middle ball if a constant real phase of its measured wall trace is strictly positive everywhere.

Indeed Experiment 7 leaves only the arrangement of several rival balls strictly inside the middle ball. In the shell between them, the rival field satisfies the true outer wall condition, and the assigned inner conditions. Choose a transverse direction perpendicular to the center axis. Every line in this direction meets at most one inner ball, since their axial projection intervals are disjoint. Fill all soft inner components by zero whenever testing an \(H^1\) function vanishing on them. The remaining section of the outer ball cut by a transverse line is either a single interval or two intervals, each with one of its endpoints on the outer wall and total length at most \(2a\). Therefore every function \(f\) with zero outer trace satisfies
\[
        \|f\|_2^2\le (4a/\pi)^2\|\nabla f\|_2^2
\]
by the sharp one-dimensional inequality with one endpoint fixed and integration over the parallel lines. If the middle wall is soft, the full complex shell field is such a test and its energy identity contradicts \(ka<\pi/4\). If that wall is hard, rotate the field by the specified constant phase; the negative part of its real component is the zero-outer-trace test. Its energy identity forces it to vanish. The real component is strictly positive in the connected shell by the strong minimum principle and its positive outer trace. The complex field has bounded phase there, and the imaginary current \(\operatorname{Im}(\bar U\nabla U)\) has zero normal flux on all walls. Testing this divergence-free current by the bounded phase gives \(\int |U|^2|\nabla\arg U|^2=0\). At a soft inner wall the usual collar cutoff has vanishing error since \(U\) goes to zero there and the physical first derivatives are bounded. The field would have fixed phase throughout the shell and then throughout the connected exterior of the rival by continuation, contrary to the traveling incident wave.

**What worked.** Multiple rival balls cannot produce multiple obstructions on a line orthogonal to their common center axis, regardless of their number. **Remaining case.** The proof uses the actual wavelength relative only to the middle radius. Above this threshold the elementary one-dimensional shell estimate no longer forces exclusion.

## 9. Uniform shell gap with arbitrary numbers of collinear hard cores

There exists \(c_N>0\) such that a three-collinear-ball true array with \(ka<c_N\), where \(a\) is only its middle radius, is uniquely identified against all finite mixed ball arrays, with every true and rival label unknown. No phase assumption is required. The shell between a ball and any finite union of strictly contained disjoint hard balls with centers on its diameter satisfies
\[
         \lambda_3^{\rm N}\ge c_N^2/a^2 .
\]
In \(N\ge3\) the same proof bounds \(\lambda_2^{\rm N}\). In \(N=2\) a nearly continuous chain of hard balls can almost separate the upper and lower half-disks; one constant for each half suffices.

Normalize the outer radius to one with center zero, put \(m=N-2\), let \(x\) be the axial coordinate, and use transverse cylindrical coordinates \(\rho,\omega\in\mathbb R_+\times\mathbb S^m\). In \(N=2\) these are the absolute transverse coordinate and its sign. Write \(x=\cos\theta,\ b(x)=\sqrt{1-x^2}=\sin\theta\). Each transverse fluid section is \(f(x)<\rho<b(x)\), where \(f\) is the largest inner-ball cross radius (zero when none). With largest inner radius \(A\), put \(\delta=1-A>0\); take \(A=0\) in the empty case. If \(g=b-f\) then
\[
      \tfrac14\delta b\le g\le C\min(b,\delta/b).
\]
Indeed for an inner ball of radius \(a_i\) and center \(c_i\) the squared-radius difference on its projection is \(B_i-2c_ix\), \(B_i=1-a_i^2+c_i^2\ge\delta\) and \(B_i\ge2|c_i|\) by containment. Hence \(b^2-f^2\ge\delta(1-|x|)\), also where \(f=0\). From the largest ball \(|c_L|\le\delta\) and \(B_L\le3\delta\), whence \(b^2-f^2\le 5\delta\) on its projection. Off its projection \(b^2\) is itself at most \(B_L-2c_Lx\le5\delta\), since the formal squared cross radius is nonpositive there. This proves the estimates.

For smooth \(u\) define \(v(\theta,\omega)\) as the average of \(u(\cos\theta,\lambda\sin\theta,\omega)\) over \(1-\delta/8<\lambda<1-\delta/16\), a layer wholly in the fluid. Replacing \(u\) by this average in physical \(L^2\) costs at most \(C_m\int|\partial_\rho u|^2\). On each fixed ray apply weighted Cauchy–Schwarz between \(\rho\) and \(B=\lambda b\); on the lower portion the coefficient after integration is at most \(\int_0^B \rho^m\int_\rho^B s^{-m}\,ds\,d\rho=B^2/(2(m+1))\). Above \(B\), \(\rho\asymp b\) and the ordinary interval estimate applies. Average in \(\lambda\) and integrate \(x,\omega\).

The physical mass per \(d\theta\,d\omega\) is \(b\int_f^b \rho^m\,d\rho\le C_m\delta b^m\). For one \(\omega\), use the elementary weighted Hardy–Poincaré estimate
\[
 \int_0^\pi\sin^m\theta\,|v-v_{\rm mid}|^2\,d\theta
       \le C_m\int_0^\pi\sin^{m+2}\theta\,|\partial_\theta v|^2\,d\theta,
\]
where \(v_{\rm mid}(\omega)\) is the mean of \(v\) on \([\pi/3,2\pi/3]\). On each half-interval anchored at \(\pi/2\), replace \(\sin\theta\) by the comparable distance to the adjacent endpoint; integration by parts with \((\theta^{m+1})'\) and Cauchy–Schwarz prove the inequality with the central point value. Ordinary interval Poincaré on the middle third permits its mean instead. Jensen bounds \(|v_\theta|^2\) by the \(\lambda\)-average of \(C|\nabla u|^2\), since the \(\theta\)-parametric speed is at most one. The reference layer volume is \(\lambda^m\sin^{m+2}\theta\,d\lambda\,d\theta\,d\omega\). Thus multiplying this Hardy estimate by \(\delta\) bounds the physical error of replacing \(v\) by \(v_{\rm mid}(\omega)\) by \(C_m\int|\nabla u|^2\). When \(m\ge1\), sphere Poincaré replaces \(v_{\rm mid}\) by its constant mean over \(\omega\): \(\delta\int|\nabla_\omega v_{\rm mid}|^2d\omega\le C_m\int|\nabla u|^2\) by the same averaging on the middle third where all factors are comparable. For \(m=0\) retain one constant on each of the two signs. Density extends the estimates to \(H^1\). The associated linear constants have rank at most two, giving the asserted eigenvalue gap by min–max.

In a hypothetical strictly nested shell from Experiment 7, the two real phases of its physical field are independent mixed-boundary eigenfunctions at \(k^2\); a real linear relation there would continue to infinity. The shell is connected. The first mixed eigenvalue is simple and lies strictly below \(k^2\), so there is a three-dimensional space with Rayleigh quotient at most \(k^2\). Fill the soft cores by zero for every member of that space. This is an isometric injection for both mass and energy into the shell having the hard cores alone, even if the outer wall had a Dirichlet condition. It contradicts the uniform Neumann gap when \(ka<c_N\).

**What worked.** The thickness of the outer layer along every transverse direction is at worst quadratic in angular distance from an axial tip relative to its mass. A weighted Hardy inequality absorbs precisely that degeneration without assuming a fixed number of cores, a radius bound, or separation ratios. **Remaining case.** The estimate is a dimension-only sufficient smallness condition on the middle radius; it does not exclude all shell resonances for a fixed larger central sphere.
