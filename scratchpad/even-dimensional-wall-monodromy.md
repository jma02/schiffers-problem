# An algebraic sound-soft wall constrains every finite set carrying its scattered field

Let \(n\ge2\) be even. A nonempty bounded admissible sound-soft obstacle \(D\) has connected exterior. Illuminate it by one real traveling plane wave at any \(k>0\). Suppose its scattered field has a single-valued real Helmholtz continuation off finitely many distinct real points \(c_1,\ldots,c_s\), agreeing with the physical scattered field near infinity. Arbitrarily strong essential singularities are allowed.

Suppose first that the wall is a connected real analytic hypersurface with a nonempty relatively open real algebraic hypersurface patch. Then there are integers \(h_1,\ldots,h_s\) with \(\sum_j h_j\ne0\) and a constant \(C>0\) such that
\[
       \prod_{j=1}^s |x-c_j|^{2h_j}=C
       \qquad \text{on the wall away from the sites}.
       \tag{1}
\]
In particular, in the plane the wall lies on a rational lemniscate \(|R(z)|=\sqrt C\), where \(R(z)=\prod_j(z-c_j)^{h_j}\) and its numerator and denominator have different degrees (with \(c_j\) now written as complex coordinates). If the connected level component containing the wall is regular, the wall is that entire oval. For a single point the only possibility in any even dimension is a sphere centered there. Thus any other admissible \(C^2\) obstacle giving that same spherical column is the very same ball by the one-wave ball theorem. Multiple components are considered below. [Ball uniqueness against arbitrary competitors](../Schiffer_Ansh/scratchpad/soft-disk-angular-fibers.md)

## The regular wave gained around a characteristic detects the measured column

Write \(q_y(X)=(X-y)\cdot(X-y)\) with the complex bilinear dot product. Let \(F_d\) denote the physical scattered far field and \(H_{F_d}(X)=\int_{S^{n-1}}e^{ik\theta\cdot X}F_d(\theta)\,d\sigma(\theta)\). This entire Herglotz wave cannot vanish on the whole physical wall. Indeed that would make its scattered field zero by exterior uniqueness, so the physical far-field operator \(F\) would have \(F F_d=0\). The operator \(F\) on \(L^2(S^{n-1})\) is normal, by unitarity of the scattering operator \(I+\alpha F\) for the appropriate nonzero constant \(\alpha\). Smoothing an incoming direction delta shows \(F_d\in\overline{\operatorname{ran} F}=(\ker F)^\perp\). Thus \(F F_d=0\) would give \(F_d=0\), impossible by Rellich and the nonvanishing incident trace. [Angular scattering operator and distributional column](traveling-atom-range.md)

Take any closed complex path based at a physical wall point \(x_*\) away from the sites such that \(q_{c_j}(X)\ne0\) along the path. Denote its windings about zero by \(m_j\). Use disjoint small real spheres enclosing the sites. The squared distances \(q_y(X)\) for every source point \(y\) on the \(j\)-th sphere stay nonzero on the whole path and have the same winding \(m_j\), by compactness and homotopy. Choose these spheres small enough to miss a real access path from infinity to \(x_*\) away from the sites. Exterior Green representation of the continued scattered wave gives separate single and double layers on their union. Real unique continuation identifies this field with the actual physical one near the wall from its exterior side: finite point removal preserves connectivity of the physical exterior. The layer kernels analytically continue along the complex path by the determinations of the square roots and logarithms of \(q_y\).

For \(\nu=n/2-1\) integer the outgoing kernel is a nonzero constant times \(i q_y^{-\nu/2}H_\nu^{(1)}(k\sqrt{q_y})\). One positive winding of \(q_y\) sends \(\sqrt{q_y}\) through one positive half-turn. The parity of the radial prefactor cancels that of the Bessel factors, and \(Y_\nu\) gains \(2iJ_\nu\) after its parity factor. The increment of the outgoing kernel for \(m_j\) turns is therefore a fixed nonzero dimensional constant times \(m_j q_y^{-\nu/2}J_\nu(k\sqrt{q_y})\). This regular entire function is a nonzero dimensional multiple of the sphere average of \(e^{ik\theta\cdot(X-y)}\). The continued normal derivative has the derivative of this same increment, since the winding is constant in a neighborhood of each source point. Applying these formulas to the Green layers gives a regular Herglotz wave as increment. In particular, when all \(m_j=m\ne0\), the total increment is a **nonzero fixed scalar times \(mH_{F_d}\)**. Indeed the coefficient at \(\theta\) of the increment uses exactly the same layers applied to \(e^{-ik\theta\cdot y}\) and its source normal derivative as the physical far-field formula. No multipole expansion or algebraic growth at the punctures is required. [Integer-order analytic continuation](https://dlmf.nist.gov/10.11) [Radial sphere integral](https://dlmf.nist.gov/10.9)

If the path lies on the regular complexification of a physical zero patch, the zero germ persists along it by analytic continuation. Thus on returning to the initial patch both the original and continued total fields vanish. If the winding is \(m(1,\ldots,1)\) with \(m\ne0\), subtraction shows \(H_{F_d}=0\) on the real patch. On a connected real analytic wall, its analytic trace would then vanish everywhere, contradicting the first paragraph of this section.

## Divisors of the squared source distances

There is an irreducible complex algebraic hypersurface \(X\) containing an open part of the real patch with a regular real point \(x_*\) outside the finite sites. One can factor a real polynomial vanishing on the patch over the complex numbers; at least one factor vanishes on an open part. The singular locus of that irreducible factor cannot contain a real hypersurface patch, by stratification and the dimension bound for real points in a proper lower-dimensional complex algebraic set. The regular real patch is a maximal totally real submanifold of \(X_\mathrm{reg}\), so the physical zero trace is an identically zero germ on \(X\). None of the functions \(q_{c_j}|_X\) is identically zero, since it is strictly positive on this real patch.

Take a smooth projective resolution \(\widetilde X\) of the projective closure of \(X\), chosen isomorphic above a dense regular affine open set containing a seed from this patch. Use the meromorphic functions \(q_j=q_{c_j}|_{\widetilde X}\). For every prime divisor \(E\) in any of their divisors set
\[
                   v_E=(\operatorname{ord}_E q_j)_{j=1}^s .
\]
There are finitely many such \(E\). Every \(v_E\) is realized by a loop based at the seed with affine image in \(X_\mathrm{reg}\) avoiding all \(q_j=0\). Join the seed to a small transverse circle about a generic smooth point of \(E\), go around it and retrace the access. Along that circle each \(q_j\) is a nonvanishing local unit times a transverse coordinate to its displayed order. For access remove all relevant divisors, the preimages of infinity and the complement of the isomorphic regular open set. The remaining connected complex manifold is path connected since proper complex analytic subsets have real codimension at least two. Choose the circle at a generic divisor point away from the other components of all removed sets; if \(E\) itself is among those components, its punctured transverse disk is still available. The image of the resulting compact loop has finite affine coordinates and positive characteristic clearance. Negative and repeated circuits allow their arbitrary integer sums. [Resolution of singularities](https://arxiv.org/abs/alg-geom/9508005)

By the regular-wave obstruction, \(\mathbf1\) cannot belong to the rational linear span of these integer vectors: clearing denominators would produce a nonzero common winding. Rational linear algebra supplies an integer vector \(h\) orthogonal to every \(v_E\) with \(h\cdot\mathbf1\ne0\). The meromorphic function \(\prod_j q_j^{h_j}\) has zero divisor. On the smooth projective connected \(\widetilde X\) it is therefore nonzero constant (a rational function without poles is regular on the normal projective variety). Its value is real positive on the original real patch. Clearing denominators makes its identity polynomial, so the restriction extends over the entire connected real analytic physical wall by the identity theorem. This proves (1).

In particular, if \(s=1\), constant \(q_1\) means constant radius from the one site across the wall. A compact connected embedded hypersurface at that positive radius equals the whole sphere by invariance of domain. The result is a criterion for uniqueness of a *physical* single-column generator with one algebraic patch under the stated continuation hypothesis. The one-puncture hypothesis alone still allows essential singularities and does not force an arbitrary nonalgebraic wall to be spherical.

## Disconnected algebraic walls

If every connected component of the real analytic boundary has an algebraic patch, at least one component must satisfy (1). Otherwise the common-winding construction on each component forces \(H_{F_d}\) to vanish on every wall, giving the same contradiction. The winding integer may differ by component; each one is nonzero.

For one site \(c\) this gives full one-wave identification even with arbitrarily many algebraic boundary components. At least one is a complete sphere centered at \(c\). The punctured-space total field is an outgoing correction to the plane and vanishes on this sphere. Its restriction to the entire exterior of that sphere is the unique ball scattering solution, so its far field is the ball's. The physical one-wave uniqueness theorem for a ball then identifies the full original generator and every competing \(C^2\) generator with the ball.

## An explicit convex oval forces infinitely many sites in any totally disconnected carrier

Take the planar domain \(D=f(\mathbb D)\) with \(f(t)=t+t^2/K,\ K>4\) real. It is bounded and analytic; \(f\) is univalent on a slightly enlarged closed disk since its nontrivial fiber relation is \(t+t'=-K\). Its boundary has positive curvature since \(\Re(1+t f''/f')\ge1-2/(K-2)>0\) on the circle.

This oval is no level of the modulus of a nonconstant rational function \(R\). Otherwise \(G(t)=R(f(t))\) is invariant under \(I(t)=-K-t\), and constant modulus on the unit circle gives \(G(Jt)=C/\overline{G(t)}\) as a rational identity for \(Jt=1/\bar t\), \(C>0\). Hence \(G\) is invariant under \(JIJ\), and also under the composition \(IJIJ\). The latter has a real Möbius matrix of determinant one and trace \(2-K^2<-2\), so it has infinite order. A nonconstant rational function cannot be constant on the infinite orbit of an ordinary nonfixed point. By (1) the scattered field of this oval cannot continue off any finite set, at any positive frequency and any incidence.

In fact every compact totally disconnected real carrier \(S\) of a single-valued scattered continuation must contain the following specific countably infinite set inside the oval, together with its limit:
\[
  p_0=0,\qquad p_{j+1}=-1/(K+p_j),\qquad
  c_j=f(p_j),\qquad c_j\longrightarrow -1/K .
\]
Here \(p_j\) decrease strictly to the attracting root \(p_*=(-K+\sqrt{K^2-4})/2\) of \(p^2+Kp+1=0\), so all \(p_j\in\mathbb D\) and \(f(p_*)=-1/K\).

To prove this, use the physical zero arc on the parametrized complex wall \(z=f(t),\ w=f(1/t)\), in the coordinates \(z=X_1+iX_2,\ w=X_1-iX_2\). For a site \(c\) the characteristic is \(q_c(t)=(f(t)-c)(f(1/t)-\bar c)\). Put \(T=f^{-1}(S)\cup J f^{-1}(S)\cup\{0,\infty\}\) on the parameter sphere. It is a compact zero-dimensional set. The inverse image of a totally disconnected compactum under a finite rational map is totally disconnected since each connected subset maps into a point and each fiber is finite. Compact metric totally disconnected sets have covering dimension zero and a finite closed union of them still has dimension zero. Thus the complement of \(T\) is path connected. The same statements apply to finitely many inverse images under Möbius or anti-Möbius transformations. One can also see the avoidance directly by taking small neighborhoods with boundary missing the set and making polygonal detours in disks. A real seed on the boundary circle avoiding \(T\) exists. The actual physical field and the continuation agree from the exterior there: compact totally disconnected subsets of the plane do not disconnect a connected open set. [Planar continuation avoiding totally disconnected sets](../Schiffer_Ansh/scratchpad/algebraic-wall-point-carrier.md)

Suppose \(c_n\notin S\) for some finite \(n\). Take a small smooth bounded neighborhood \(P_0\ni0\) in the parameter plane and set
\[
       P_{j+1}=JI(P_j),\quad Q_j=I(P_j),\qquad 0\le j<n .
\]
Choose \(P_0\) so small that these neighborhoods lie near the respective finitely many distinct points \(p_j,I(p_j)\), their closures have the corresponding separations, \(J(P_0)\) misses the bounded \(f^{-1}(S)\), and \(f(\bar P_n)\) misses \(S\). Require also that \(\partial P_0\) and every \(\partial Q_j\) miss \(T\). For this, pull the finitely many forbidden compact sets back to the initial parameter plane. Their union is zero-dimensional. Inside the desired small disk take a clopen part of that union containing zero and separated from its complement; choose a smooth neighborhood of that clopen part in the gap with compact closure in the disk. If zero is outside the forbidden union a small disk suffices. Multiple smooth boundary components are permissible throughout.

Orient all domain boundaries positively in their own planes. Use the signed cycle
\[
               \partial P_0+\sum_{j=0}^{n-1}(-1)^{j+1}\partial Q_j .
\]
Each boundary circle can be joined to the seed avoiding \(T\), and returning by the reverse path realizes the cycle's windings by one based loop. Write \(\chi_j(c)\) for the number, with multiplicities, of solutions of \(f(t)=c\) in \(P_j\). The roots in \(Q_j=I(P_j)\) have the same count; those of \(f(1/t)=\bar c\) in \(Q_j\) are counted by \(\chi_{j+1}(c)\), since \(J(Q_j)=P_{j+1}\). Thus the winding of \(q_c\) over \(\partial Q_j\) is \(\chi_j+\chi_{j+1}\). Over \(\partial P_0\) it is \(\chi_0-2\): the second factor has the double pole at zero and no roots there in the neighborhood for \(c\in S\). The total winding telescopes to \(-2+(-1)^n\chi_n(c)=-2\) for every \(c\in S\), including when \(n=0\).

The complex loop and \(S\) are compact, so all \(q_c\) have a common positive clearance there. Choose a thin smooth bounded neighborhood of \(S\) preserving this clearance, the common winding and a real seed access path from infinity outside its closure. Apply the same Green-layer monodromy on its boundary in place of the finite spheres. The resulting increment is a nonzero multiple of \(H_{F_d}\), which must consequently vanish on the real-analytic wall, an impossibility. This proves the site assertion; it does not require the existence of any totally disconnected carrier in the first place.

## Every physical rival for the quadratic oval straddles a fixed segment

Let \(B\) now be the closed solid of **any** admissible \(C^2\) rival with the same one-plane column as this true \(f(\mathbb D)\). No continuation through \(B\) is assumed. For every \(k>0\) and real \(d\),
\[
       B\cap[0,+\infty)\ne\varnothing,\qquad
       B\cap(-\infty,-1/K]\ne\varnothing
\]
on the real symmetry axis. In particular \([-1/K,0]\subset\operatorname{conv}B\), \(\operatorname{diam}B\ge1/K\), and a convex rival contains the segment itself.

For the first conclusion a whole family of curves is available. Let
\[
       \Gamma_\phi=\{ f(v e^{i\phi}):0\le v<\infty\},
                  \qquad |\phi|\le\pi/2 .
\]
Then \(B\) must meet each \(\Gamma_\phi\). Suppose it misses one. For \(v>1\) this curve is exterior to the true body: the preimages of its closure under \(f\) lie in the unit disk and its image under \(I(t)=-K-t\), and the positive-half-plane ray avoids both disks for \(v>1\). This gives common real access from infinity to the true wall seed \(f(e^{i\phi})\). Use the exterior Green layers of \(B\) on its own wall. On the complexified true wall take \(t=v e^{i\phi}\) from \(v=1\) down to a small positive value. The two projected real locations \(z=f(t)\) and \(\bar w=f(Jt)\) both belong to \(\Gamma_\phi\); hence \(q_y(t)\ne0\) for every \(y\in B\). Follow the full small circle about \(t=0\) and retrace the access. Uniformly in \(y\in B\), \(f(t)-y\) has winding zero on the small circle since \(0\notin B\), and \(f(1/t)-\bar y\) has winding \(-2\) by its leading term \((Kt^2)^{-1}\). The same contour argument as above therefore forces \(H_{F_d}=0\) on the seed's true wall germ. The trace extends around the true analytic wall, contradicting \(FF_d\ne0\) for the true obstacle. Taking \(\phi=0\) proves the positive ray hit.

For the negative ray suppose that \(B\) misses \((-\infty,-1/K]\). Start at \(t=-1\), reached from the left by the real ray since \(f(-1)\) is the leftmost point of the true wall (\(\cos\varphi+\cos(2\varphi)/K\) increases with \(\cos\varphi\) for \(K>4\)). Let \(t\) increase along the real interval \([-1,p_*]\). Both \(f(t)\) and \(f(1/t)\) stay in the omitted ray. The former increases to \(f(p_*)=-1/K\); the latter is bounded above by its endpoint maximum since \(f\) is convex on the real interval of reciprocal arguments. At \(t=p_*\) the two equal \(-1/K\): \(1/p_*=I(p_*)\). Thus the analytically continued wall has reached an ordinary **real** spatial point outside \(B\).

The real-germ determinations reached here for both the outgoing total and its conjugate are the physical ones. Indeed the two real projections of the path lie in the same real ray disjoint from \(B\). Interpolating their two paths there to one common real path preserves avoidance of \(q_y=0\), with fixed endpoints, for every layer point. The resulting physical real trajectory stays outside \(B\). Both real quadratures therefore vanish on the complex wall branch through this real endpoint. Its characteristic-coordinate tangent satisfies
\[
          \frac{dw}{dz}
           =-\frac{f'(1/p_*)}{p_*^2 f'(p_*)}=p_*^{-2}>1 ,
\]
using \(f'(I(t))=-f'(t)\) and \(f'(p_*)\ne0\). This is impossible for a nonzero real Helmholtz solution near a real point. Its first nonzero Taylor term at a zero is a real homogeneous harmonic polynomial of degree \(j\ge1\), of the form \(A(\delta z)^j+\bar A(\delta w)^j\) with \(A\ne0\); every finite tangent slope of its complex zero germ has absolute value one. At least one real quadrature is nonzero by unique continuation to the incident wave at real infinity. This proves the negative ray hit.

There is also a two-dimensional bound when the rival misses zero by distance \(\delta>0\). Put \(v_\delta=K(\sqrt{1+4\delta/K}-1)/2\). Each required intersection with \(\Gamma_\phi\) has \(v\ge v_\delta\) because \(|f(v e^{i\phi})|\le v+v^2/K\). For a support direction \(e^{i\alpha}\), \(-\pi\le\alpha\le\pi\), choose \(\phi=\alpha/2\). Its support in the rival therefore obeys
\[
             h_B(e^{i\alpha})
               \ge v_\delta\cos(\alpha/2)+v_\delta^2/K.
\]
Consequently \(\operatorname{conv}B\) contains the closed disk of radius \(v_\delta^2/K\) about zero. These ray and support conclusions concern exact physical rivals, including rivals with nonanalytic and disconnected walls, at the original single incidence. They do not identify the entire footprint of every rival.

## The least convex carrier of that column is exactly the segment

For the quadratic oval the field in fact continues as a single-valued real Helmholtz field off \([-1/K,0]\). Moreover every compact convex carrier of the exterior germ contains this segment, so the segment is determined by the exact single-column data. Under a physical similarity \(z\mapsto az+c\) its endpoints become \(c-a/K,c\), with no advance knowledge of the pose or the frequency needed for the geometric assertion at a specified \(k>0\).

For the lower inclusion, repeat both physical ray arguments with a proposed compact convex carrier \(C\). If \(C\) misses either closed ray, its positive clearance from that ray permits a sufficiently small smooth bounded enclosing neighborhood disjoint from the ray. Its exterior layers represent the continued field on the ray and the same complex paths. The positive-ray winding or the negative-ray acnode contradiction applies. Convexity now gives the claimed inclusion. This reasoning compares every proposed carrier against the known physical zero oval and does not require its smooth boundary to be a Dirichlet wall.

To prove that the segment itself suffices, pull the physical total back to the real parameter plane. The function \(v(t)=U(f(t))\) is defined on the exterior of the two disjoint closed unit disks about \(0,-K\), since the whole preimage of \(f(\overline{\mathbb D})\) is the union of these disks. It vanishes on both circles and solves
\[
           \Delta_t v+k^2|1+2t/K|^2 v=0 .
\]
This includes the critical point \(-K/2\) in the original fluid by direct composition and continuity. We use the following radial consequence of Yu's analytic reflection theorem. Around either disk center \(a\) consider a ray and a compact segment \(1\le r\le r_0\) on it, with a neighborhood of the part \(r>1\) in the known field region and the homogeneous zero arc at \(r=1\). Then the native solution continues analytically to its reflected radial segment \(1/r_0\le r\le1\). In fact use coordinates \((\theta,s=\log r)\) with \(t=a+e^{s+i\theta}\). On a narrow open rectangle in \((\theta,s)\) above \(s=0\), the equation has Laplacian principal part and potential
\[
 k^2 e^{2s}
       (1+2(a+e^{s+i\theta})/K)
       (1+2(\bar a+e^{s-i\theta})/K).
\]
This finite exponential polynomial is entire in the two independent complex characteristic coordinates. The rectangle is simply connected, its boundary on \(s=0\) has identically zero trace, and the coefficient is analytic on the whole requisite product of original and reflected domains. Yu's theorem for the second-order equation extends the solution to the entire reflected rectangle. One can take a slightly longer original segment when proving extension on a neighborhood of its endpoint. The reflected functions in overlapping angular wedges agree where the overlap connects to the original circle by uniqueness of analytic continuation. [Chung Ling Yu, *Reflection Principle for Solutions of Higher Order Elliptic Equations with Analytic Coefficients*](https://doi.org/10.1137/0120038)

Here are the continuation domains to which this applies. Write \(a_1=0,\ a_2=-K\), \(J_i(t)=a_i+1/\overline{(t-a_i)}\). Start with the two closed disks \(M_i^0\). Set
\[
      M_i^{j+1}=\operatorname{conv}\big(\{a_i\}\cup J_i(M_{3-i}^j)\big).
\]
They shrink by inclusion and after the first stage lie inside the respective open unit disks. If \(t\) in disk \(i\) lies outside \(M_i^{j+1}\), the exterior radial segment from the circle to \(J_i(t)\) misses \(M_{3-i}^j\): otherwise the inverse of a hit lies on the same ray at least as far from \(a_i\) as \(t\), putting \(t\) in the indicated convex hull. The radial reflection gives continuation there. Each such ray is available throughout the interval from \(t\) to the circle, by convexity about the center. Thus the wedge extensions glue around the full circle and agree with the previous field on the connected overlap between the circle and its old convex excluded set. The two disks have disjoint interiors. This inductively gives a single-valued solution outside \(M_1^j\cup M_2^j\) at every stage. [Two-disk convex inversion construction](../Schiffer_Ansh/scratchpad/two-circles-reflection.md)

For clarity the limiting sets are precisely \([p_*,0]\) and \(I([p_*,0])\). Reflection writes \(J_i(t)=a_i+\tau(t-a_i)\) with \(0<\tau\le(K-1)^{-2}<1\) on the other disk. Distance to the center segment \([-K,0]\) contracts by that factor, also after convex hull; compare with \(a_i+\tau(h-a_i)\) for a nearest \(h\) in the segment. Thus both limiting sets lie on that segment. Symmetry under \(I\) switches them. Their maximal radii \(b_j\) about the respective centers are attained at their inward-facing axial points: this is true for \(b_0=1\), and for the next set inversion maximizes \(1/|t-a_i|\) at the previous opposite set's nearest axial point, after which convexification preserves the maximum. Hence \(b_{j+1}=1/(K-b_j)\) decreases to \(-p_*\). Compactness, convexity and the retained centers give exactly the stated intervals. Nested compactness yields continuation throughout the complement of their union.

The lifted solution remains \(I\)-invariant on this connected open complement by analytic uniqueness from the initial fluid. It thus descends through both inverse roots of \(f\) to one field on the complement of \(f([p_*,0])=[-1/K,0]\). The only finite branch value, \(-K/4=f(-K/2)\), lies in the original physical exterior, where the descent is the regular native solution. Everywhere else the local conformal change gives Helmholtz directly. It remains the physical outgoing correction to the fixed incident wave near infinity. This proves the matching upper inclusion and the exact least convex carrier claim.

**Unknown scale and pose in the quadratic family.** Consider all templates \(c+a(t+t^2/K)\), \(a\ne0,\ K>4\), including their interiors, with \(a,c\) complex. Reflections are already included since the unposed oval is invariant under complex conjugation. The measured segment restricts them to two strictly nested one-parameter families. Namely choose which endpoint is \(c\); the other endpoint then fixes \(\eta=a/K\ne0\). For this labeling the templates are \(c+\eta(Kt+t^2)\), with only \(K\) free. To see the strict nesting, for a unit support direction \(v\) let \(t\) maximize \(\Re(\bar v(Kt+t^2))\) on \(|t|=1\). Comparison with \(t=v\) gives \(\Re(\bar v t)\ge1-2/K>0\). Increasing \(K\) by \(s>0\) therefore raises every support function by at least \(s(1-2/K)\). These positively curved convex sets are strictly nested, with positive clearance. If the scale \(|a|\) is known, the segment length gives \(K=|a|/|\eta|\) and at most two poses survive. The continued column separates the two endpoints and determines the missing scale at the direct endpoint, which identifies the entire family from the same data. [Endpoint growth and identification](quadratic-oval-endpoint-growth.md)

## A local parity obstruction in odd dimensions

If \(n\ge3\) is odd, every real algebraic patch on **any** admissible physical wall with a continuation off \(c_1,\ldots,c_s\) has a different necessary property. For its irreducible complexification \(X\) there is a subset \(J\subseteq\{1,\ldots,s\}\) of **odd** cardinality such that
\[
                  \prod_{j\in J}q_{c_j}
      \quad\text{is a square in the rational function field }\mathbb C(X).
\]
For a single puncture this says the distance to the puncture has a rational square root on the wall's complexification. The rest of the real physical wall may be nonalgebraic.

In dimension three the outgoing Green kernel \(e^{ikr}/(4\pi r)\), continued under \(r\mapsto-r\), is minus its incoming counterpart. The dimension-raising radial derivative recurrence preserves this property in every odd dimension. Thus if one loop based on the wall seed has *odd* winding at every site, the sum of the original and continued outgoing layers is a fixed nonzero multiple of \(H_{F_d}\): the outgoing kernel minus the incoming kernel is the regular spherical Bessel wave. Both continued total and original total vanish on the same wall germ, hence \(2e^{ikd\cdot x}+C_nH_{F_d}(x)=0\) on that real open patch. The traveling-atom theorem excludes even such a local patch. [Single traveling atom plus angular density](traveling-atom-range.md)

On a smooth connected Zariski open part \(X^\circ\subset X\) where the affine chart is regular and all \(q_j\) are nonzero, take the image \(V\subseteq\mathbb F_2^s\) of the winding homomorphism on based loops. Since \(\mathbf1\notin V\), there is a vector orthogonal to \(V\) with odd coordinate sum. Let \(J\) be its support. All loops give even winding of \(\prod_{j\in J}q_j\), so the unbranched square-root double cover on \(X^\circ\) has trivial monodromy and is disconnected. If the product were nonsquare in \(\mathbb C(X)\), the algebraic cover given by adjoining its square root would be irreducible, and its smooth nonempty Zariski open over \(X^\circ\) would have connected complex analytification. This contradiction proves the square condition. This uses all loops, including ones that are not small prime-divisor meridians.
