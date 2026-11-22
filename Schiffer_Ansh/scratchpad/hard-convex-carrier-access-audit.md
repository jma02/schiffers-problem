# What a measured exposed point determines for hard and mixed walls

Fix one incident traveling wave, one positive frequency and the complex full-aperture far field. A candidate is a nonempty bounded regular open solid \(K\) with \(C^2\) boundary and connected exterior. Each connected wall component has a homogeneous Dirichlet or Neumann condition. Write \(C\) for the least compact convex continuation carrier of the measured outgoing germ, \(E_C=\mathbb R^n\setminus C\), and \(U\) for the total field there. Two inputs are \(C\subset\operatorname{conv}\bar K\) and a measured direction-dependent support ceiling \(\beta(e)\ge h_K(e)\) whenever \(e\cdot d\ne0\). Both apply with unknown wall conditions. [Carrier construction](large-capacity-data-only.md) and [mixed ceiling and reachability](hard-mixed-data-carrier.md).

## 1. Test one supporting hyperplane

Suppose \(p\) is the unique maximizer on \(C\) in the direction \(e\), and the ceiling equals \(h_C(e)\). Then \(h_K(e)=h_C(e)\) for every candidate. On the supporting plane \(\Pi=\{x:e\cdot x=h_C(e)\}\), form \(T\subset\Pi\setminus\{p\}\) retaining every point that could pass either support jet test. In tangent coordinates with last axis \(e\), the hard test asks for

\[
 U_e=0,\qquad \nabla_T U_e=H\nabla_T U,\qquad H=H^{\mathsf T}\le0.
\]

The soft test asks for

\[
 U=0,\qquad \nabla_T U=0,\qquad D^2_{TT}U=-U_eH,\qquad H=H^{\mathsf T}\le0.
\]

The same real matrix must work for both phases. At any physical supporting wall point \(q\ne p\), \(U\) is analytic in a ball about \(q\). The ray \(q+te,\ t>0\), reaches infinity on the common exterior side, so equality with the physical solution holds locally on that side and all these boundary differentiations are legitimate. Thus \(\bar K\cap\Pi\subset T\cup\{p\}\). The weaker first-order tests suffice if they leave a small enough \(T\).

**Single-plane test.** If \(p\notin\operatorname{conv} T\), then \(p\in\partial K\) for every candidate, with known exterior normal \(e\). Indeed \(p\in C\subset\operatorname{conv}\bar K\). A finite convex representation by points of \(\bar K\) can involve only points of \(\Pi\), since they all have height at most \(h_C(e)\). Without any actual occurrence of \(p\), it would put \(p\) in \(\operatorname{conv}T\). In the plane it suffices that all other measured witnesses on the line lie strictly on one side of \(p\). Witnesses outside the universal data-selected ball can be discarded.

**Alternative using nearby directions.** Extend \(\beta\) homogeneously. Choose finitely many \(v_j\in e^\perp\) whose positive span is \(e^\perp\). If along a sequence \(t\downarrow0\) for each \(j\),

\[
  \beta(e+t v_j)-h_C(e+t v_j)=o(t),
\]

then the whole exposed face of \(\operatorname{conv}\bar K\) in direction \(e\) is \(\{p\}\). The support function of \(C\) is differentiable at \(e\) with gradient \(p\). For each \(q\) in the rival face use \(q\cdot(e+tv_j)\le\beta(e+tv_j)\), subtract the common height and divide by \(t\). The inequalities \((q-p)\cdot v_j\le0\) give \(q=p\). In particular equality of the ceiling and the carrier support throughout an open set of normals recovers every unique exposed point there. If those points form an open positively curved \(C^2\) patch by the inverse Gauss map, it is an actual patch of every candidate. The exterior Cauchy traces identify its label because simultaneous zero Cauchy data on a patch are impossible.

**What worked.** Positions of the surviving witnesses matter. A zero normal derivative elsewhere on the plane need not spoil identification. **Limit.** A height alone permits \(p\) to lie in the middle of a larger face spanned by two wall points. A single zero conormal supplies no normal by itself. At an axial pole of a physical hard sphere, rotation invariance and the wall condition give \(\nabla U=0\).

## 2. Recovering a planar component from one pinned point

If either test fixes \(p,e\), *all planar generators share the entire labeled boundary component through \(p\)*. Each pair has accessible same-sided contact there since the open support half-plane is connected to infinity. For two equal labels use the planar contact lemma and its open-and-closed boundary propagation. It allows other components of either generator. [Planar contact proof](hard.md).

For opposite labels, the common physical value vanishes at \(p\) by the Dirichlet condition. Take any nonzero real phase projection of the total. On the \(C^2\) wall of either candidate its one-sided leading polynomial at this zero is nonzero and homogeneous harmonic. Its order is finite by conformal flattening, reflection and unique continuation. A real phase projection cannot vanish identically because of the traveling incident wave. Taking the tangent to be horizontal, the Neumann polynomial is a nonzero multiple of \(\Re(x+iy)^m\), the Dirichlet polynomial is a nonzero multiple of \(\Im(x+iy)^\ell\). The fields coincide in an open cone on the common exterior. Scaling forces \(m=\ell\) and equality of these polynomials on the cone, impossible by their opposite parity. The one-sided expansion is proved in the preceding reference.

Consequently the single-plane criterion gives uniqueness among **connected planar candidates with unknown label**, without diameter, curvature, frequency or reach restrictions. If orbital density as in experiment 3 is available, every exposed point is pinned without either local test since \(C=\operatorname{conv}\bar K\). This gives connected-class uniqueness without strict convexity. It gives uniqueness against *all* planar mixed candidates if \(C\) itself has \(C^2\) boundary and \(U\) satisfies either homogeneous condition there with physical exterior regularity. Then \(\operatorname{int} C\) is a generating Jordan solid by exterior uniqueness. Compare any candidate to it at an exposed point. Their common boundary is \(\partial C\); connectivity of the candidate exterior fills \(C\), and containment precludes extra components.

**What worked.** The measured contact and its supporting half-plane supply the hypotheses of the planar point-contact theorem, including at a critical zero. **Limit.** A shared component alone permits additional components when neither connectedness nor filling is imposed. The same higher-dimensional hard-contact assertion needs a separate proof.

## 3. Auditing accessibility and separate rooms

On \(E_C\) form \(X=\Re(\bar U\nabla U)\), \(J=\Im(\bar U\nabla U)\). Let \(A\) be the orbit saturation of a common data-selected outer open region under their local flows, forward and backward. Let \(G\) be the unbounded component of \(E_K\cap E_C\). Any \(q\in\partial G\cap E_C\) is an actual wall point. In a graph box about \(q\) with closure in \(E_C\), its connected exterior side meets \(G\), so it belongs to \(G\). There the continued and physical fields coincide by continuation from infinity. Both fields are tangent along the full graph, by zero conormal on a hard wall and zero field on a soft wall. Their local flows are unique and preserve the graph. Thus \(A\subset G\), though unrestricted analytic continuation of \(U\) can pass through a true Neumann wall.

If \(A\) is dense, the regular closed solid satisfies \(\bar K\subset C\) and \(C=\operatorname{conv}\bar K\) is full-dimensional. For strictly convex \(C\), every boundary point is extreme and belongs to \(\bar K\) by Carathéodory's theorem. A point of its interior missing from \(\bar K\) could never reach infinity in the connected open exterior. The same filling works with flat faces if the union of boundary singular-germ points and extreme points is dense on \(\partial C\). If \(q\in\partial C\setminus\bar K\), the physical field extends through \(q\) and agrees with the data on \(E_C\).

In the several-room variant let \(C_i\) be the carriers of the separate far germs in disjoint trial balls. Their outgoing decomposition is unique since the sum of the outgoing discrepancies vanishes outside the balls and all other summands are regular through a selected ball. After orbital containment in \(\bigcup_i C_i\), regroup the actual outgoing Green sources by these disjoint sets. Uniqueness identifies their far germs, so \(C_i\subset\operatorname{conv}(\bar K\cap C_i)\) for each site with equality by containment. Each nonzero site contains a physical wall component and adjacent interior solid (balls are separated), so each \(C_i\) is full-dimensional. The extreme and filling tests apply site by site. In the planar version, if each \(C_i\) is itself a \(C^2\) convex solid and the measured total solves one homogeneous condition on each wall, their union is a reference generator. For every other candidate, each site has a pinned exposed wall point. The connected common exterior of all trial solids approaches it on the exposed side and lies in the exterior of the rival. Thus the local graph region above both walls meets the unbounded common exterior even when other sites lie ahead on the same ray. Contact identifies the complete component.

For the three-dimensional all-hard physical realization by separated small copies, the isolated layer bound is \(O(k\operatorname{diam}D_0)\). With \(N\) fixed, each off-diagonal density operator is \(O_k(1/s)\) at separation \(s\), and the non-nearest single layers contribute \(O_k(N/s)\) everywhere. The Newtonian potentials of \(N\) translated isolated equilibrium measures likewise have non-nearest contributions \(O(N/s)\). Thus sufficiently large \(s\) ensures both exterior nonvanishing and total capacity at least half the sum of the individual capacities. For the mixed extension, small scaled soft copies have strict exterior nonvanishing off a collar and a complex normal derivative with a positive modulus margin on the wall, by \(C^1\) convergence to the static conductor solution. Perturbations by the other sites are \(C^1\)-small in a fixed local window and preserve exact zero boundary traces. The collar estimate follows by integrating the normal derivative in its complex phase at the base point. Arbitrary finite \(N\) is allowed by choosing the separation last. [Detailed site estimates](hard-mixed-data-carrier.md).

**What worked.** Tangency on an accessible graph avoids a trace assumption on inaccessible portions. Localization of the physical sources precedes the convex-hull inference at a site. **Limit.** Analyticity of the data field outside a carrier alone supplies neither access nor filling.

## 4. A boundary-flux test with its sign

Suppose \(C\) has interior and \(V=aX+bJ\) for real locally \(C^1\) multipliers. Write \(H=E_C\setminus A\), a bounded invariant set. For smooth compactly supported scalar cutoffs \(\chi\) in \(E_C\), one has \(\int_H\operatorname{div}(\chi V)=0\). Apply change of variables under each local flow to the invariant indicator and multiply the tests by the corresponding coefficient. If \(\operatorname{div}V\ge0\) almost everywhere near \(H\), strictly positive almost everywhere there, it suffices that

\[
 \lim_{\epsilon\downarrow0}\epsilon^{-1}
 \int_{\epsilon<\operatorname{dist}(x,C)<2\epsilon}
       (V\cdot\nabla\operatorname{dist}(x,C))_-\,dx=0 .
\]

Take \(\chi\) increasing from zero to one across this collar, also cut off beyond an outer ball disjoint from \(H\). The nonnegative bulk integral is at most the negative flux error, so Fatou's lemma gives \(|H|=0\) and \(A\) dense. Positive outward flux needs no smallness.

For \(V\) continuous up to a full-dimensional convex \(C\), the a.e. trace sign \(V\cdot\nu_C\ge0\) implies the collar hypothesis even for nonsmooth \(C\). Radially parametrize \(\partial(C+t\bar B)\) from a center of an inner radius-\(r\) ball. The radial distances \(\rho_t\) are uniformly bounded by \(R\), and \(\nu_t\cdot\omega\ge r/R\). The radial area factors \(\rho_t^{n-1}/(\nu_t\cdot\omega)\) are uniformly bounded. At almost every radius direction there is a unique supporting normal on \(\partial C\), to which the parallel-surface normals converge. Dominated convergence and coarea give the limit.

For example, if \(U\ne0\) on the closed exterior and is \(C^1\) up to the wall, its real phase \(\phi\) lifts automatically on \(E_C\). Radial retraction takes it to a large sphere, on which \(|U/I-1|<1\) supplies a phase. Suppose some real \(s\) satisfies \((\phi-s)J\cdot\nu_C\ge0\) almost everywhere on \(\partial C\). Then \(V=\arctan(\phi-s)J\) has the required sign and divergence \(|J|^2/(|U|^2(1+(\phi-s)^2))>0\) almost everywhere, as the analytic \(J\) approaches \(kd\) at infinity. Allowing zeros, a simpler test is existence of \(v\cdot d\ne0\) and \(s\in\mathbb R\) for which \(v\cdot J\ge0\) in the bounded exterior test region containing \(H\), and \((v\cdot x-s)J\cdot\nu_C\ge0\) a.e. on \(\partial C\). Take \(V=(v\cdot x-s)J\). Its divergence \(v\cdot J\) has an analytic zero set of measure zero by its asymptotic. The unknowns enter the inequalities linearly.

**What worked.** Only inward flux obstructs this integration test. Separation of incoming and outgoing flux by the boundary phase or a linear coordinate suffices. **Limit.** A direction with appreciable reversed current need not pass the linear test.

## 5. How much nonanalytic physical wall is necessary?

Every uniquely exposed point \(p\) of the least carrier is nonremovable. If the field continued from \(E_C\) through a neighborhood of \(p\), trim a sufficiently shallow cap by moving its exposing hyperplane inward. By compactness and uniqueness of the maximizer the removed cap fits entirely in that neighborhood, giving a proper smaller compact convex carrier. For a singleton continuation would give an entire outgoing scattered field, contradicting nonzero data.

Under orbital density, every exposed \(p\) belongs to the physical wall, \(C=\operatorname{conv}\bar K\), and \(E_C\subset E_K\). An analytic physical wall germ at \(p\) would extend the exterior field analytically across it by elliptic analytic boundary regularity for homogeneous Dirichlet or Neumann data. This would remove \(p\). Thus every exposed point of \(C\) is nonanalytic on every physical generating wall. [Morrey and Nirenberg](https://doi.org/10.1002/cpa.3160100204).

Every fixed compact \(C^2\) physical wall has a uniform interior rolling-ball radius \(r>0\), decreased within its tubular radius if necessary. Its closure is a union of closed radius-\(r\) balls, using touching interior balls for the boundary collar and balls centered at deeper points. Thus \(\bar K=K_{-r}+r\bar B\), where \(K_{-r}=\{x:x+r\bar B\subset\bar K\}\), and

\[
 C=L+r\bar B,\qquad L=\operatorname{conv}K_{-r}.
\]

The normal \(\nu_C(x)=(x-\Pi_L x)/r\) is \(1/r\)-Lipschitz because the projection residual onto a convex set is nonexpansive. For almost every unit \(e\), the support maximizer is unique, by differentiability a.e. of the homogeneous support function and polar coordinates. Its point has outward normal \(e\) and belongs to the nonanalytic part \(N_K\) of the physical wall. The Lipschitz image measure bound gives

\[
 \mathcal H^{n-1}(N_K\cap\partial C)
 \ \ge\ r^{\,n-1}\mathcal H^{n-1}(\mathbb S^{n-1}).
\]

There is an intrinsic form using the actual wall curvatures. Let \(P\subset\partial K\) consist of points uniquely exposed in their own outward normal direction. This is measurable since the set of directions with singleton face is Borel and \(P\) is its normal preimage intersected with the closed set \(\{p:p\cdot\nu_K(p)=h_K(\nu_K(p))\}\). The Gauss map is injective on \(P\) and its image has full spherical measure. Its principal curvatures at \(P\) are nonnegative, using the outward convention positive on spheres, since the tangent plane supports the whole obstacle there. The area formula on the \(C^2\) physical boundary gives

\[
 \int_P\kappa_1\cdots\kappa_{n-1}\,d\mathcal H^{n-1}
      =\mathcal H^{n-1}(\mathbb S^{n-1}).
\]

Thus almost every support direction hits a strictly positively curved nonanalytic point. In the plane this subset of the nonanalytic boundary carries total curvature \(2\pi\). The conclusions apply to soft, hard and mixed walls and separately to each of several rooms. For the single-plane test alone, its one pinned exposed point must likewise be nonanalytic if \(C\) is full-dimensional. If the physical wall were analytic there, its continuation would agree with the data on a connected exterior graph neighborhood of the convex body by unique continuation from the exposed side, again allowing a cap to be trimmed.

**What worked.** Exposure and analytic boundary regularity give a surface-measure obstruction. In particular a piecewise real-analytic \(C^2\) physical generator with surface-null nonanalytic seams cannot pass the global orbital-density test. **Limit.** This restricts the data test. It supplies no nonuniqueness example for analytic walls.

## 6. A physical column passing the single-plane test at an isolated nonanalytic nose

Let \(D\) be a fixed strictly convex \(C^{4,\alpha}\) planar solid symmetric about the \(x\)-axis. Use the hard condition and incident wave \(I=e^{ikx}\). Suppose the unique rightmost point \(p\) is a nonanalytic wall germ. For all sufficiently small \(k>0\) the measured column passes the single-plane test in the \(+x\) direction, with an empty witness set \(T\). There is no restriction on the labels, size or component count of a competing solid. The true solid may be analytic away from \(p\), in which case global orbit density is impossible by experiment 5.

For the static insulated uniform potential \(h\), use the normalized exterior conformal map \(z=F(w)=aw+b+O(w^{-1})\) from the exterior unit disk, \(a>0\), \(b\) real. Symmetry gives \(F(\bar w)=\overline{F(w)}\), \(F(1)=p\), \(F'(1)>0\); the \(C^{4,\alpha}\) boundary gives the needed boundary derivatives. In the disk coordinate the solution is

\[
 h(F(w))=\Re\big(a(w+w^{-1})+b\big).
\]

Its normal derivative is zero on the circle and it equals \(x+O(|x+iy|^{-1})\) at infinity, which proves the formula by uniqueness. On the upper boundary the boundary trace \(2a\cos\theta+b\) and the wall's \(x\)-coordinate both decrease as \(\theta\) grows from zero to \(\pi\). On the lower boundary both increase. Convexity and symmetry give the coordinate monotonicity, since the upper and lower arcs are graphs over the \(x\)-interval between their axial endpoints. As \(\nabla h\) is tangent, \(h_x\ge0\) all around the wall. It is harmonic with limit one at infinity, hence strictly positive throughout the open exterior. At the nose the complex first derivative of the potential vanishes and its second derivative equals \(2a/F'(1)^2>0\), so \(h_{xx}(p)>0,\ h_{yy}(p)<0\).

Write \(v_k=\Im U/k\). On each fixed bounded exterior window \(v_k\to h\) in \(C^2\) up to the true wall. In the fixed-shape Neumann layer representation \(U=I+S_k\sigma_k\), the static normal-trace inverse gives \(\sigma_k/(ik)\to\sigma_0\), where \(\sigma_0\) solves the static uniform-flow problem and has zero total charge. On a fixed window the two-dimensional kernel splits as its static logarithm, a constant \(O(1+|\log k|)\), and a remainder \(O(k^2r^2(1+|\log(kr)|))\). The normalized density error is \(O(k+k^2|\log k|)\) in the uniform norm, so the constant term times its total charge is \(o(1)\). This proves uniform local convergence. Local Neumann boundary Schauder estimates upgrade it to \(C^2\): \(v_k-h\) has zero normal trace and Laplacian \(-k^2v_k\), and bounded \(v_k\) first gives uniform local Hölder bounds via \(W^{2,q}\) on this smooth wall. Also \(\|U-I\|_\infty=O_D(k(1+|\log k|))<1\) over the whole closed exterior. At \(|z|>R\) beyond a fixed sufficiently large radius, the Hankel derivative bounds and \(\|\sigma_k\|_\infty=O_D(k)\) give

\[
 |\nabla(U-I)|/k\ \le\ C_D\big(R^{-1}+\sqrt{k/R}\big)<1/2
\]

for \(R\) large and then \(k\) small. Consequently \(U_x\ne0\) there. [Static layer estimates](hard-low-frequency-ovals.md).

Near the nose write the right wall as \(x=g(y)\), \(g'(0)=0,\ yg'(y)\le0\). Throughout a small exterior box \(v_{k,xx}>0\) and \(v_{k,yy}<0\) with uniform margins. At the nose \(v_{k,y}=0\) by symmetry. The boundary derivative of \(y\mapsto v_{k,y}(g(y),y)\) equals \(g'v_{k,xy}+v_{k,yy}<0\) after shrinking the box. On this boundary \(v_{k,x}=g'v_{k,y}\ge0\) by the exact hard condition. Integrating \(v_{k,xx}>0\) horizontally to the right gives \(v_{k,x}>0\) for \(x>g(y)\) in the near-nose box. On the remainder of the fixed compact front \(x\ge p_x,\ |z|\le R\), after removing a small nose neighborhood, \(h_x>0\) has a uniform margin. Hence \(U_x\ne0\) on the entire closed front half-plane apart from \(p\). The displacement bound above gives \(U\ne0\) throughout that same region.

The true convex wall has \(C\subset\bar D\), while a planar nonanalytic supporting germ belongs to \(C\). Indeed continuation across it would force that Neumann wall germ to be analytic by the planar analytic wall-germ lemma. Thus \(p\) is also uniquely exposed on \(C\), measured \(U\) equals the physical field on the front, and the two support witnesses \(U=0,U_x=0\) are absent. The only possible support lies at \(p\), so experiment 2 identifies the true labeled wall within every competing solid. [Nonanalytic support lemma](complex-support.md).

To remove extra components, use the true global phase \(\phi=kx+\arg(U/I)\) from \(\|U-I\|_\infty<1\). After the true Jordan solid is shared, every other component of a rival lies in its exterior. The rival exterior is connected and contained in the true exterior, so its entire outer wall uses the physical \(U\). A soft add-on is excluded by nonvanishing. On the boundary of any hard add-on the true current \(J=|U|^2\nabla\phi\) has zero flux, while the true solution exists throughout its filled interior. Integrating \(\operatorname{div}(\phi J)\) there forces \(\nabla\phi=0\) inside, which would make a nontrivial real phase vanish in the true connected exterior. This final argument applies at any frequency whenever a verified generating Jordan component has nonzero field and a global phase in its own exterior.

An explicit example is the polar graph \(r(\theta)=1-\epsilon b(1-\cos\theta)\), with \(b(t)=e^{-1/t}\) for \(t>0\) and \(b(0)=0\). A sufficiently small \(\epsilon>0\) preserves positive curvature. The perturbation is nonzero arbitrarily close to \(\theta=0\) but has every derivative zero there, giving one nonanalytic point and analytic boundary elsewhere.

**What worked.** The static forward derivative has a simple saddle at the nose. Reflection, convexity and the exact conormal preserve its one-sided sign under finite-frequency perturbation. This makes the one-plane certificate realizable when the full convex-carrier certificate provably fails. The prior low-frequency uniqueness result for smooth nonanalytic walls uses the known true geometry; the new conclusion is the measured half-plane criterion itself. **Limit.** The frequency threshold here depends on the fixed oval. Reflection is used at the stagnation point; an arbitrary perturbation need not preserve it.
