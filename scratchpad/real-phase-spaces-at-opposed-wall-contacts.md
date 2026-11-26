# Real phase spaces at a contact between opposed sound-soft walls

Let two compact \(C^2\) sound-soft solids in \(\mathbb R^n\), \(n\ge2\), have connected exteriors \(E_i\). For one prescribed traveling plane wave at \(k>0\), let \(U_i\) be their physical total fields and \(V_i=\operatorname{span}_{\mathbb R}\{\Re U_i,\Im U_i\}\). Each \(V_i\) has dimension two on every open native-fluid patch by analytic continuation and the incident wave at infinity.

**In the plane the two principal angles between the native phase spaces both tend to \(60^\circ\) in a narrowing gap at a contact with opposite exterior normals.** In every dimension a positive lower bound for the smaller principal angle holds near each such contact. The estimates apply whether or not the complete far fields agree.

For equal data, this gives a topological restriction on trapped fluid at every frequency. A bounded component carrying even one common real quadrature, after independent choices of coefficients on the two sides, has Lipschitz boundary and its closure is open and closed in the closed joint fluid. An excess of trapped components over the open-material homology count forces four independent real germs on a specified minimum number of components.

## Measuring the angle in a shrinking gap

Take the contact as the origin. Write the walls locally as \(x_n=f_i(x')\), with \(f_i(0)=0,\ \nabla f_i(0)=0\), the first exterior above and the second below. For any \(\xi\to0\) with \(h=f_2(\xi)-f_1(\xi)>0\), use the whole gap strip
\[
 T_\xi=\{(x',x_n):|x'-\xi|<h,\quad f_1(x')<x_n<f_2(x')\}.
\]
The gap stays positive throughout this tangential ball for small \(\xi\), by the vanishing slopes. Put \(p_i=(\xi,f_i(\xi))\). In coordinates \(x=p_1+h(X,Z)\), these strips converge to \(T=\{|X|<1,\ 0<Z<1\}\), including convergence of their indicator functions in \(L^1\). The principal correlations on a strip are the two singular values of the \(2\)-by-\(2\) cross matrix of any two \(L^2(T_\xi)\)-orthonormal bases of \(V_1,V_2\). Their arccosines are the principal angles.

### Positive separation in every dimension

For all sufficiently small \(\xi\) there is a constant \(c>0\), independent of \(\xi\) and of both quadratures, such that
\[
 \|a-b\|_{L^2(T_\xi)}^2
 \ \ge\ c\big(\|a\|_{L^2(T_\xi)}^2+\|b\|_{L^2(T_\xi)}^2\big),
 \qquad a\in V_1,\ b\in V_2.                                      \tag{1}
\]
The constant can depend on the two fields and the contact.

For one native space lift its real quadratures to harmonic functions \(e^{ks}a(x)\) in one extra real coordinate. They have homogeneous Dirichlet data on the lifted wall. On a fixed smaller wall chart their boundary-centered \(L^2\) doubling constants can be taken uniformly over all unit coefficient vectors. Indeed the boundary doubling estimate depends on an upper bound for the frequency at one fixed macroscopic radius. Its numerator and denominator are continuous quadratic forms on the coefficient circle. The denominator is positive for every coefficient vector. A zero spherical cap trace at that radius, together with the zero wall trace, would give a zero-energy Dirichlet harmonic function in the cap region and then a zero native quadrature by continuation. The same argument applies to the transformed divergence-form equation used to define the boundary frequency. Compactness supplies a finite bound. [Kenig and Zhao, Lemma 2.4, Remark 2.5 and the frequency bound in their proof](https://ems.press/content/serial-article-files/39111)

Around a sequence of \(p_i\) rescale space and the auxiliary coordinate by \(h\), and normalize a nonzero lift to unit mass on the centered unit ball, using zero extension across its own wall. Iterated doubling bounds its mass on every fixed ball by a fixed power of the radius. Caccioppoli and local compactness give a subsequential limit of unit mass, harmonic in its limiting half-space, with zero trace on the limiting plane. Odd reflection gives an entire harmonic function of polynomial growth, hence a harmonic polynomial. The limit is independent of the auxiliary variable since its original dependence in the new variables is the common factor \(e^{khs}\). Strong local \(L^2\) convergence of the physical rescalings also follows by integrating that factor on a fixed auxiliary interval. In common coordinates the two native limits vanish on \(Z=0\) and \(Z=1\), respectively. This applies to moving quadratures on both sides. [Boundary blowup at the actual gap width](../Schiffer_Ansh/scratchpad/cusp.md)

Each nonzero limiting polynomial has positive \(L^2(T)\) mass by interior uniqueness. The masses of the corresponding rescaled functions on the moving strips converge to those masses by strong local \(L^2\) convergence of the zero extensions and convergence of the strip indicators. Thus strip normalization also has bounded, nonzero subsequential blowups. If (1) failed, normalize the sum of squared strip norms to one in common scaled coordinates. The difference tending to zero forces both norm squares to tend to \(1/2\). Compactness gives two nonzero polynomials agreeing on \(T\), hence identical. That polynomial vanishes on both parallel planes. Odd reflection about each makes it periodic in \(Z\), and any such polynomial is independent of \(Z\). Its zero trace makes it identically zero, a contradiction.

### The sharp planar limit

In dimension two, under the same dilation the limiting phase spaces on \(T=(-1,1)\times(0,1)\) are
\[
       \operatorname{span}\{Z,XZ\},\qquad
       \operatorname{span}\{1-Z,X(1-Z)\}.                               \tag{2}
\]
This statement allows bases depending on \(\xi\), including when a physical conormal vanishes to high order at the limiting contact.

For one wall choose a conformal fluid half-disk chart \(F\) at the contact, taking the real parameter interval to the wall and the upper half-disk to the fluid. The chart is \(C^{1,\beta}\) with nonzero derivative up to a smaller interval for \(0<\beta<1\). After odd reflection each pulled-back quadrature solves \(\Delta w+Vw=0\) with \(V\) the even \(C^{0,\beta}\) extension of \(k^2|F'|^2\). Select two real phases \(w_m,w_l\) with distinct finite vanishing orders \(1\le m<l\) at zero. The leading harmonic polynomial at order \(j\) is a nonzero multiple of \(\Im z^j\), since it is odd. If necessary subtract leading terms of equal order. The rescaled functions \(r^{-j}w_j(r\,\cdot)\) converge through two derivatives on fixed smaller disks to their leading polynomials, by the boundary expansion and interior Schauder estimates in the reflected chart. This gives uniform equicontinuity of the rescaled Hessians along any sequence \(r\downarrow0\). [Conformal chart and distinct-order estimates on a \(C^2\) wall, §§1 and 5](../Schiffer_Ansh/scratchpad/planar-mixed-hausdorff-isolation.md)

Let \(t\) be the real parameter of \(p_i\) and write \(S_j(t)=\partial_y w_j(t,0)\). With nonzero real constants \(d_j\),
\[
 S_j(t)=d_jt^{j-1}+o(|t|^{j-1}),\qquad
 S'_j(t)=d_j(j-1)t^{j-2}+o(|t|^{j-2}).
\]
In particular \(S_m(t)\ne0\) for small \(t\ne0\). Use as the second basis element
\[
 b_t=w_l-\frac{S_l(t)}{S_m(t)}w_m,\qquad
 D_t=\partial_{xy}b_t(t,0)
     =d_l(l-m)t^{l-2}+o(|t|^{l-2}).
\]
Its value and first derivatives at \((t,0)\) vanish. Its two pure second derivatives vanish there by the zero trace and the equation. Thus only the mixed derivative survives.

Write \(\eta=h/|F'(t)|\). Since \(h=o(|\xi|)\) and \(|t|\) is comparable to \(|\xi|\), we have \(\eta=o(|t|)\). In the parameter coordinates \((t+\eta u,\eta v)\), uniformly for bounded \((u,v)\),
\[
 \frac{w_m(t+\eta u,\eta v)}{\eta S_m(t)}\ \longrightarrow\ v,
 \qquad
 \frac{b_t(t+\eta u,\eta v)}{\eta^2 D_t}\ \longrightarrow\ uv.
\]
For the first expansion the relative Taylor error is \(O(\eta/|t|)\) in the displayed normalization. For the second, the oscillation of the Hessian of \(b_t\) over this \(\eta\)-patch is \(o(|t|^{l-2})\). This follows from the equicontinuity at scale \(|t|\) for the two fixed basis functions and \(S_l/S_m=O(|t|^{l-m})\). This two-scale estimate is needed because the gap can be arbitrarily flat at the contact.

The derivative of the chart inverse gives \(u=\pm X+o(1)\) and \(v=Z+o(1)\) on the lower side, \(v=1-Z+o(1)\) on the upper side, uniformly on the moving strip. The tangential sign changes only the choice of basis. This proves (2) with uniform convergence of each chosen basis on its moving domain in the physical coordinates. Consequently both native Gram matrices and their cross matrix converge after this change of basis and the common area scaling.

The factors \(1,X\) are orthogonal on \((-1,1)\). In each of the two resulting blocks the limiting principal correlation is
\[
 \frac{\int_0^1 Z(1-Z)\,dZ}
 {\big(\int_0^1 Z^2\,dZ\int_0^1(1-Z)^2\,dZ\big)^{1/2}}=\tfrac12 .
\]
This proves the two limiting angles. Equivalently the best constant in (1) tends to \(1/2\). Evaluating both bases at the four scaled points \(X=\pm1/2,\ Z\in\{1/4,3/4\}\) already gives a nonsingular evaluation matrix for all sufficiently small gaps. The limiting functions in (2) span the four bilinear polynomials \(1,X,Z,XZ\), whose evaluations there are independent.

## How many pockets must carry four independent germs?

Assume the far fields agree. On every bounded component \(P\) of \(E_1\cap E_2\) set
\[
 s(P)=\dim\big(V_1|_P\cap V_2|_P\big)\in\{0,1,2\}.
\]
The two choices of coefficients in a common scalar field may differ. Write \(b\) for the number of bounded components with \(s(P)>0\), and \(u\) for the number with \(s(P)=0\). Write \(D_i\) for the open material interiors and
\[
 q=\dim\ker\!\left[\widetilde H_{n-2}(D_1\cap D_2)
     \longrightarrow \widetilde H_{n-2}(D_1)\oplus
                      \widetilde H_{n-2}(D_2)\right]
\]
over a field, with the signed inclusion map. Then
\[
                    q\ \ge\ b+\mathbf1_{\{u>0\}}.                         \tag{3}
\]
In particular if there are \(p>q\) bounded components, with both counts finite, at least \(p-q+1\) carry four independent real germs. In the planar connected case \(q\) is one less than the number of open material overlap components when that intersection is nonempty.

Indeed the closure of a component with \(s(P)>0\) cannot reach an opposed contact. Otherwise take points in it approaching the contact, and form the shrinking strips above using their tangential coordinates. Each connected strip contains the chosen point and lies in \(P\). A common nonzero scalar germ there contradicts (1). At every other point of \(\partial P\), there is a common strictly exterior direction for the incident walls. In a small cylinder the full joint fluid is the epigraph of one graph or the maximum of two graphs. It is connected, hence belongs to \(P\). Its closure gives all the local closed joint fluid. Thus \(P\) has Lipschitz boundary and its closure is open and closed in \(C=S^n\setminus(D_1\cup D_2)\). The unbounded joint-fluid component has the same property by actual agreement and compactification at infinity. These closures are disjoint, and a point of any \(s=0\) pocket lies outside them. Taking locally constant indicators modulo constants and using Alexander duality and open-cover Mayer–Vietoris gives (3). The argument applies to every finite selection if a count is infinite. [Homology identification and the planar component formula](open-material-overlap-and-trapped-fluid.md)

In fact the same count locates the missing dimensions at pinches. Let \(v\) count bounded pockets whose frontier contains a contact with opposite exterior normals and let \(g\) count all other bounded pockets. The graph-chart argument gives \(q\ge g+\mathbf1_{\{v>0\}}\), because each of the \(g\) closures is open and closed regardless of the field there. If \(p>q\) are finite, at least \(p-q+1\) distinct bounded pockets therefore admit shrinking strips on which (1) holds. In the plane each of these pockets has the four explicit evaluation points above at arbitrarily small scales and both principal correlations tend to \(1/2\). For \(q=1\) and \(p\ge2\), every bounded pocket reaches such a pinch.

The number \(b\) is finite without a topological finiteness assumption. Each common real germ on \(P\) has zero trace along its entire boundary, since each boundary point is on at least one native soft wall. It gives a Dirichlet eigenfunction on \(P\) at \(k^2\). One zero-extended eigenfunction per pocket gives disjoint tests of the same Rayleigh quotient in a fixed bounded enclosure. The enclosure has only finitely many levels through \(k^2\).

At the measured residual count three for an incomparable pair, the joint sign theorem forces at least one \(s=0\) pocket. Indeed at most one mismatched pocket can have \(s>0\), and in the single-mismatched-pocket case the four germs there are independent. Thus if \(q=1\), *every bounded joint-fluid pocket* has four independent native real germs, even when there are several pockets. [Residual count, sign restriction and exceptional pocket](both-signs-in-the-mismatched-fluid.md)

For a numerical check take unit disks centered at \((0,-1)\) and \((0,1)\), \(k=2\), and \(d=(4,3)/5\). The respective principal correlations for \(\xi=0.16,0.04,0.01\) are \((0.55168,0.46827)\), \((0.50944,0.49204)\), and \((0.50221,0.49789)\). These come from the separated physical disk series with angular orders \(-22\) through \(22\), a \(12\)-by-\(12\) Gauss–Legendre rule in the tangential coordinate and the fraction of the local vertical width, and QR orthonormalization of each sampled phase pair with area weights. The calculation checks the exact limit on genuine fields. The two disks have disjoint interiors, so their complete far fields differ.

For a hypothetical collision the estimates leave open a trapped component on which the two physical determinations span four dimensions and their boundary traces satisfy the independent gluing conditions for their respective exteriors. The local calculation supplies no identity connecting those determinations to one another in that component. [Pairwise interior overlap](../Schiffer_Ansh/scratchpad/fiber-extrema.md) · [Conormal gluing on every exposed patch](one-wave-conormal-test-on-every-exposed-patch.md)
