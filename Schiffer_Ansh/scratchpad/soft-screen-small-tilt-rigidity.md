# A planar soft screen at a small nonzero tilt cannot represent any bounded sound-soft solid

Fix \(k>0\), a bounded connected planar footprint with nonempty interior and compact \(C^2\) rim in \(P=\{z=0\}\subset\mathbb R^3\), and a unit tangent vector \(d_0\). Write \(S\) for the closed screen. There is an \(\epsilon=\epsilon(k,S,d_0)>0\) such that at each traveling incidence
\[
 d_\alpha=\sqrt{1-\alpha^2}\,d_0+\alpha n,\qquad 0<|\alpha|<\epsilon ,
\]
the ideal Dirichlet screen's one complex far-field column differs from that of **every** bounded full-dimensional soft solid with \(C^2\) boundary and connected exterior. The solid can have several components, arbitrary genus and arbitrarily fine geometry. Neither side of the solid is assumed accessible from a chosen screen lip. The conclusion concerns each individual column. The limiting argument varies the columns to prove the uniform statement.

## 1. Fixed-angle geometry and the forward measurement

Use \(I_\alpha=e^{ikd_\alpha\cdot x}\), \(U_\alpha=I_\alpha-\Phi_k*q_\alpha\), \(\Phi_k=e^{ik|x|}/(4\pi |x|)\), \(y_\alpha(\omega)=-4\pi F_\alpha(\omega)=\widehat q_\alpha(k\omega)\). Here \(q_\alpha\in\widetilde H^{-1/2}(S^\circ)\) is the planar screen source. With \(T_\alpha=e^{ik\sqrt{1-\alpha^2}d_0\cdot x}\),
\[
 O_\alpha=iT_\alpha\sin(k\alpha z),\qquad
 V_\alpha=T_\alpha\cos(k\alpha z)-\Phi_k*q_\alpha,\qquad U_\alpha=O_\alpha+V_\alpha .
\]
The scattered field, \(V_\alpha\), and \(q_\alpha\) depend evenly and real analytically on \(\alpha\) near zero. The fixed invertible screen single-layer equation has smooth right side \(T_\alpha|_S\). This gives analytic dependence into local \(H^1\) for the potential, into every compact interior derivative norm off \(S\), and into such norms for its reflected germs on interior faces. The even field \(V_\alpha\) has zero traces on the open faces. Its odd continuation from one face interchanges the signs of its two physical values there. Consequently on each small off-plane ball in the exterior of a matching solid, the physical field is one of \(O_\alpha\pm V_\alpha\). The same holds in interior face balls with \(V_\alpha\) replaced by either analytic odd continuation. Join a free point to infinity along its connected exterior, avoiding the rim and crossing the plane transversely finitely often. Each crossing in the open screen reverses the sign of the even germ. This reasoning also applies on the connected exterior side of a small wall chart away from the rim. [Single-layer screen formulation](https://centaur.reading.ac.uk/72974/1/FractalScreens_SIMA_revised.pdf)

In the actual screen's normalization the real forward measurement is strictly positive. Pair the screen equation \(S_k q_\alpha=I_\alpha\) on \(S^\circ\) with \(q_\alpha\). The planar outgoing multiplier is \(i/(2\sqrt{k^2-|\xi|^2})\) with positive imaginary square root above threshold. Hence
\[
 \Re y_\alpha(d_\alpha)
 =\frac1{(2\pi)^2}\int_{|\xi|>k}
           \frac{|\widehat q_\alpha(\xi)|^2}{2\sqrt{|\xi|^2-k^2}}\,d\xi>0 .
 \tag{1}
\]
One may approximate the compact density in its screen norm by smooth densities of fixed bounded support. At infinity the multiplier is bounded by a constant times \((1+|\xi|^2)^{-1/2}\), and on compact frequency disks the transforms converge uniformly. The threshold singularity is integrable. Strictness follows because the entire transform of a nonzero compact charge cannot vanish on the evanescent region. A zero charge would leave the nonzero incident wave on the open screen.

## 2. A matching solid cannot use an open patch of the screen as a flat wall

This holds at every incident angle. Suppose a nonempty open patch of the solid wall equals the screen plane inside \(S^\circ\). The patch propagates throughout \(S^\circ\). Indeed the set of local coincidences is relatively open. At a limit point \(p\in S^\circ\) the \(C^2\) wall is still present and tangent to \(P\). In a ball about \(p\) its exterior side has a single analytic branch as in §1. That nontrivial branch vanishes on the wall and on the plane. The two cannot detach tangentially. For detail, a departing wall has points above or below \(P\) along a sequence, with heights \(h_j\to0\). Center on the plane below the points and rescale at \(|h_j|\). The tangent graphs converge locally uniformly to parallel planes a unit apart. A normalized nonzero real Helmholtz phase of the fixed analytic branch has uniformly bounded doubling on a smaller ball, e.g. by the interior analytic harmonic lift \(e^{ks}\Re(cU)\). Its rescalings have a nonzero harmonic polynomial limit, by interior estimates and the iterated doubling growth. It vanishes on both planes, which makes it periodic by two odd reflections, hence zero. This proves closure of the coincidence set. Connectedness of the open footprint proves the assertion about propagation. [Variable-gap proof, including uniform doubling](cusp.md)

On all of \(S^\circ\) the solid is on a fixed side of its planar face, and the same sign relates its exterior field to the analytic lip there, by continuation along the connected patch. The planar charge is the jump of the normal derivative of \(V_\alpha\), twice either signed lip derivative. It is therefore the restriction of a \(C^{0,\beta}\) function to the closed footprint for any fixed \(1/2<\beta<1\). Indeed the physical gradient is \(C^{0,\beta}\) up to the compact \(C^2\) solid wall by local \(W^{2,p}\) boundary regularity with large \(p\), and the odd incident part is smooth. Equality on the open face determines the full planar distribution: no \(H^{-1}\) distribution in ambient space can be supported on the \(C^2\) rim, which has zero Sobolev capacity by logarithmic tubular cutoffs.

This face density \(a\) must vanish at each rim point \(p\). Let \(t\) denote the planar inward rim normal. With \(z\) signed toward the solid exterior, as \(z\to0\)
\[
 \partial_t(\Phi_k*(a1_S))(p+zn)
      =\frac{a(p)}{2\pi}\log(1/|z|)+O(1).
 \tag{2}
\]
Indeed subtract \(a(p)\) near \(p\), introducing an absolutely bounded \(O(|y-p|^{\beta-2})\) integrand. The footprint differs from its tangent half-plane near \(p\) in an angular sector of width \(O(r)\) on radius \(r\). That error is integrable. The leading radial integral on the half disk is \((2\pi)^{-1}\int_0^c r^2(r^2+z^2)^{-3/2}\,dr\). Differentiating the regular Helmholtz correction also gives a bounded contribution. The ray lies in the local solid exterior since the wall has tangent plane \(P\). The two-branch identity bounds the left side of (2) by the physical gradient there plus smooth incident terms, so \(a(p)=0\).

Extending \(a\) by zero consequently gives a compact \(C^{0,\beta}(P)\) function, hence \(a\in H^{1/2}(P)\) by the fractional difference norm. For each nonzero planar \(t\), the source \((\partial_t-ikd_\alpha\cdot t)a\) then belongs to \(H^{-1/2}(P)\). Its potential is, up to sign, the outgoing field \(W=(\partial_t-ikd_\alpha\cdot t)U_\alpha\). It has zero traces on the open faces by tangential differentiation, is locally \(H^1\), and the polar rim adds no Dirichlet condition. Outgoing homogeneous screen uniqueness gives \(W=0\). Its far field is \(ik(\omega-d_\alpha)\cdot t\,F_\alpha(\omega)\), nonzero since the column is analytic and nonzero. This contradiction proves the fixed-angle assertion. [Tangential translation energy obstruction](soft-screen-strict-projection.md)

**What worked.** Flat contact propagates independently of the unknown shape. A nonzero boundary limit of its induced planar density would cause logarithmic growth in a tangential derivative that is physically bounded. **Limitation.** This argument uses a connected screen interior, so propagation reaches the whole charge.

## 3. Compactness without a geometric prior

Suppose \(\alpha_j\to0\) are nonzero and each screen column matches some admissible solid \(K_j\). They all lie inside a common ball. The incident amplitude is one and the screen's scattered field has uniformly small magnitude far away, by its fixed bounded support and the uniform density norm. A farthest point of any protruding solid would be accessible from infinity along its radial ray outside this ball, contradicting the Dirichlet trace there. Denote the solid's actual total, extended by zero inside, by \(u_j\). Its physical conormal distribution is \(Q_j=(\Delta+k^2)u_j\). At almost every point, \(u_j\) and its gradient are either zero or the values and gradients of one of \(O_j\pm V_j\). Thus on every bounded ball
\[
 \|u_j\|_{H^1}\le\|O_j\|_{H^1}+\|V_j\|_{H^1}
\]
(equivalently apply the triangle inequality to the vector of the function and its gradient). This bound covers narrow bays and the rim. A subsequence converges strongly in local \(L^2\), almost everywhere, and weakly in local \(H^1\) to \(u_*\). Write \(Q_*=(\Delta+k^2)u_*\); it has compact support and is locally in \(H^{-1}\). It agrees in its far measurement with \(q_0\). In particular, testing \(Q_j\rightharpoonup Q_*\) with a fixed cutoff times \(\overline{I_0}\) gives
\[
       \Re\langle Q_*,\overline{I_0}\rangle=\Re y_0(d_0)>0 .
       \tag{3}
\]
Here and below brackets for distributions are bilinear. For finite \(j\), the same test gives \(y_{\alpha_j}(d_0)\), since the two measured columns agree for every receiving direction, and the cutoff is one on every source.

## 4. The limiting in-phase conormal vanishes

Let \(\tau=\Re(\overline{I_0}Q_*)\in H^{-1}_{\rm loc}\). First work off \(P\), where \(V_0=U_0\) is analytic Helmholtz. Almost everywhere \(u_*\) is a selection of \(0,\pm U_0\). On each connected nonzero patch the quotient \(u_*/U_0\) is locally \(H^1\) and has discrete real values, so is constant there. In particular \(Q_*\) is supported on \(\{U_0=0\}\) off \(P\).

Off a locally countable union of smooth sets of dimension at most one, every remaining common zero lies on an analytic sheet \(\Gamma\), \(U_0\) vanishes on the whole sheet, and a real Helmholtz phase has nonzero gradient there. Indeed stratify the zero set of a nontrivial fixed real phase of \(U_0\). Its critical zero set has dimension at most one since Cauchy uniqueness excludes any analytic surface in it. On regular zero charts its other phase either vanishes identically or its zero set on the chart has dimension at most one, by real analytic stratification. Near each of the retained sheets \(u_*=c_\pm U_0\) on its two sides for constants \(c_\pm\in\{0,1,-1\}\). Thus \(\tau\) there is a surface measure with density given, up to orientation, by
\[
       (c_+-c_-)\Re(\overline{I_0}\,\partial_\nu U_0).
 \tag{4}
\]
At a point \(p\) where the last real factor is nonzero, **no physical wall can enter a fixed smaller neighborhood** for large \(j\). To see this, put \(f=\Re(\overline{I_0}U_0)\), \(g=\Im(\overline{I_0}U_0)\). Then \(f=0\) is locally exactly \(\Gamma\) by the nonzero gradient and \(g=0\) on \(\Gamma\). For each sign the two real equations for \(O_j\pm V_j=0\) are
\[
    0=\pm f+O(\alpha_j^2),\qquad
    0=\pm g+k\alpha_jz+O(\alpha_j^2).
\]
The errors are uniform on the small ball: \(\overline{I_0}O_j=ik\alpha_jz+O(\alpha_j^3)\), and \(V_j=U_0+O(\alpha_j^2)\). The first equation implies distance \(O(\alpha_j^2)\) to \(\Gamma\); hence \(g=O(\alpha_j^2)\). The second is impossible with \(|z|\) bounded below. On every physical wall in this small ball at least one of the two branches must be zero. It follows that \(Q_j=0\) there eventually, so (4) vanishes. At all remaining sheet points its real factor is already zero. Thus \(\tau=0\) off \(P\) and a relatively closed polar exceptional subset, and it vanishes there too by \(H^{-1}\) removability. More precisely, the complement of all neighborhoods where \(\tau=0\) is relatively closed and contained in the described countable union of polar manifolds.

On \(P\setminus S\), the even solution \(U_0\) is analytic. Its trace cannot vanish identically on any open planar patch, since its normal derivative there already vanishes by evenness, and the field is nonzero. The planar zero set on each such patch therefore has dimension at most one. Near its nonzeros neither perturbed branch can vanish, so \(\tau=0\) there.

On \(S^\circ\) choose the analytic odd germ of \(V_0\) from the upper lip. Its normal derivative \(a_0\) on the plane is analytic, and cannot vanish on an open set by Cauchy uniqueness. Away from \(\{a_0=0\}\), both \(O_j\pm V_j\), with the odd germ, vanish on \(P\) and have normal derivatives bounded away from zero. In a fixed smaller ball their only zero surface or points are in \(P\), because after division by \(z\) these analytic complex functions are uniformly nonzero. A physical wall meeting this ball would locally be contained in \(P\), hence would contain an open flat patch in \(S^\circ\), excluded in §2. Consequently \(Q_j=0\) in the ball eventually, even if the solid fields use opposite sign labels on opposite physical lips. The omitted screen conormal zeros form a set of dimension at most one. The rim itself is polar as well. The closed support of \(\tau\) is now entirely contained in a countable union of zero-capacity sets. Local \(H^{-1}\) removability proves \(\tau=0\) globally. This contradicts (3).

**What worked.** The two continued solutions control the energy uniformly without any compactness of the competing geometries. Near a limiting wall, tilt separates the two real equations at different orders wherever the in-phase conormal is nonzero. The positive forward measurement requires exactly this conormal. **Limitation.** The argument supplies no numerical size for the excluded angular interval. It does not exclude the single exactly tangent incidence, or every prescribed tilt for an arbitrary fixed screen.

## 5. A fixed solid and a fixed screen at the tangent direction

Without any forward test, their equality directions on the displayed great circle cannot accumulate at \(\alpha=0\), for every \(k>0\). Both far columns are analytic in \(\alpha\). The derivative of the screen's scattered column at zero is zero because the incident trace on its plane is even. For a fixed solid, the derivative is the scattered column for the entire Helmholtz incident \(ikz I_0\). If it were zero, Rellich would force this incident itself to vanish on the entire solid boundary, impossible for a bounded full-dimensional solid. Thus their columns can agree at most at the central direction in some neighborhood, with the neighborhood allowed to depend on both objects. The derivative argument also shows that the matching directions on this entire great circle are locally finite, since the pair defines a nonidentically zero analytic column difference on the full circle.

## 6. A wall-independent pressure budget at any prescribed angle

At the fixed actual \(k,d\), calculate the two branches \(B_\pm=O\pm V\) and, off \(P\), set \(f_\pm=\Re(\bar I B_\pm)\), \(g_\pm=\Im(\bar I B_\pm)\). Choose a finite ball \(B_R\) outside of which both branches are nonzero, as is possible by their unit incident magnitudes at infinity. A matching solid necessarily satisfies
\[
 0<\Re y(d)\ \le\
 \liminf_{\delta\downarrow0}
 \sum_{\sigma=\pm}\frac1{2\delta}
 \int_{\substack{B_R\setminus P,\ |f_\sigma|<\delta\\
                              |g_\sigma|<\sqrt{\delta}}}
                       |\nabla f_\sigma|^2\,dx.                    \tag{5}
\]
Only the real absolute conormal on regular simultaneous two-dimensional zero sheets is needed on the right before relaxation. The strict lower input in (5) is the explicit positive evanescent energy (1). Thus the absence of an off-plane simultaneous sheet with nonzero in-phase conormal excludes every solid. The same holds if the total weighted area of all such sheets is less than (1), even if they do exist.

To prove the claim, the plane has zero surface area on any matching wall. In the open screen, the only possible contacts occur at zeros of one of the two analytic lip normal derivatives: elsewhere the two branch zeros near the face are confined to \(P\), contrary to §2. Neither derivative can vanish identically on an open patch since its branch would then be identically zero. On the perforated plane, \(V|_P\) cannot vanish on any open set because its normal derivative is already zero there. The common wall's planar portion therefore lies in planar analytic loci of dimension at most one and the rim. At an off-plane wall point with \(\Re(\bar I q_K)\ne0\), one of \(B_\pm\) is the physical exterior germ and vanishes on the wall. The corresponding \(f_\pm=0\) is a regular analytic sheet there, \(|\Re(\bar I q_K)|=|\nabla f_\pm|\), and \(g_\pm\) vanishes identically on that sheet locally. Integrate over these patches, taking each geometric wall point once. This bounds \(\Re y(d)\) by the total \(|\nabla f_\pm|\)-weighted area of all regular \(f_\pm=0\) sheets with \(g_\pm\) identically zero locally. For any finite collection of disjoint compact subpatches of these sheets for one sign, use \(s=f_\pm\) as transverse coordinate. Its \(s\)-parallel patches satisfy \(|g_\pm|\le C|s|\), so for all sufficiently small \(\delta\) the whole \(|s|<\delta\) slab of these patches passes the second filter. The coarea formula and continuity yield its normalized energy limit equal to the weighted area. Inner exhaustion gives (5), including infinite area. Disjoint patches for opposite signs are counted independently.

**What worked.** The unknown solid contributes to a single signed measured scalar only on identifiable regular parts of the two screen solutions. A codimension-two zero carries no such budget. **Limitation.** A finite small value of the slab integral at one selected \(\delta\) does not by itself certify its limiting value. Quantitative error estimates or identification of the regular sheets are needed for a finite computation.

## 7. Convex solids with edges and screens with several components

The small-tilt theorem also holds against **all compact convex solids with interior**, including nonsmooth convex boundaries. For this version the fixed planar screen need only be the closure of a bounded relatively open set, with polar rim, ordinary two-lip Dirichlet formulation and nonempty open faces. It may be disconnected. A flat part of a convex rival's boundary may end at an edge, so §2 cannot be applied. Instead the largest possible contribution from a planar face in the limiting forward integral is exactly half of (1).

Suppose \(K_j\) are matching compact convex solids. Each open halfspace with \(K_j\) removed is connected to infinity: at each positive or negative height the complement of a compact convex horizontal section in the horizontal plane is connected to infinity. Thus the solid's field equals the physical screen \(U_j\) on both open halfspaces outside \(K_j\). Each \(K_j\) contains \(S\). Otherwise some planar point in the support of the charge has a ball free of \(K_j\). The physical solid total agrees there almost everywhere with \(U_j\), contradicting the nonzero source in the ball. The charge support is the entire screen: if absent on an open face patch, the even channel's Dirichlet and Neumann data there would both vanish, and the polar rim carries no extra source.

By far enclosure and compactness take \(K_j\to K_0\) in Hausdorff distance. The limit has interior. Indeed choose a compact face disk \(B\) where the grazing screen lip derivative is nonzero. For all large \(j\) the physical screen has no zeros at points \(p+tn\) with \(p\in B\), \(0<|t|\le h\) for one common \(h>0\). If \(K_j\) contains any point of positive height, its sections above every \(p\in B\) have positive length by convexity (choose the disk in a slightly larger open face). The outer endpoint is a physical screen zero and has height greater than \(h\). Thus \(B+[0,h]n\subset K_j\). A point of negative height gives \(B+[-h,0]n\subset K_j\). After selection some such fixed cylinder lies in every \(K_j\). For this full-dimensional limit, each compact subset of \(\operatorname{int}K_0\) eventually lies in \(K_j\), by convexity and convergence of supports; points outside \(K_0\) are eventually outside \(K_j\). Consequently the limit from §3 is \(u_*=1_{\mathbb R^3\setminus K_0}U_0\) almost everywhere.

If \(P\) cuts the interior of \(K_0\), its planar wall section is the relative boundary of a convex planar body and is polar. In \(S^\circ\) each point lies in \(\operatorname{int}K_0\) because \(S\subset K_0\) and \(P\) cuts its interior. Thus \(\tau=0\) there. On \(P\setminus S\) we have the same conclusion outside the polar planar wall section, since \(u_*\) is either zero or analytically \(U_0\). The off-plane exclusion in §4 required only screen zeros on the physical walls, which here also follows from halfspace access and the Lipschitz Dirichlet trace (or Dirichlet boundary continuity by the convex exterior cone on the body side). Removability yields \(\tau=0\) globally as before.

If \(K_0\) lies on just one side of \(P\), each \(p\in S^\circ\) is in the relative interior of a planar face of \(K_0\). A sufficiently small vertical half-cylinder on the solid side is inside \(K_0\), and the opposite half-cylinder is free. Thus \(u_*\) has zero conormal contribution on one side of \(P\) and the physical grazing screen conormal on the other. Evenness gives \(Q_*=q_0/2\) on \(S^\circ\). There can be no extra open area of the planar face outside \(S\), since there \(U_0\) is analytic through \(P\) with zero normal derivative, and the \(H^1\) trace of \(u_*\) would force \(U_0=0\) on that open planar patch. Therefore the closed base face equals \(S\) by closure and convexity; in particular this case already requires \(S\) convex. The off-plane argument gives \(\tau=0\) there. Subtracting the planar \(H^{-1}\) distribution \(\tfrac12\Re(\overline{I_0}q_0)\), any discrepancy left on the rim has polar support and is zero. Integrating the resulting equality contradicts (3) and strict positivity (1). This proves the assertion for the full convex class.

**What worked.** Halfspace access determines the correct sign on the free side of a prospective flat face. Even without smoothness there, that face can account for at most half of the required real forward measurement. **Limitation.** A general nonconvex Lipschitz solid can have several inaccessible bays on the same side of \(P\), and this one-sided argument does not apply to it.

## 8. Wall regularity and accuracy

For the connected \(C^2\)-rim footprint, the unrestricted theorem actually permits \(C^{1,\gamma}\) solid walls for every \(\gamma>0\). Only §2 needs adjustment. The wall graph there is \(C^1\), which suffices for parallel plane rescaling of the fixed analytic branch. By boundary Schauder estimates the physical gradient is \(C^{0,\beta}\) up to the wall for \(0<\beta<\min(1,\gamma)\). Thus the face density \(a\) is Hölder with exponent \(\beta\) and (2) still forces it to vanish on the rim. The extra regularity \(a\in H^{1/2}(P)\) follows even for small \(\beta\), since its nonsmoothness is confined to the rim.

Indeed write \(\rho=\operatorname{dist}(p,\partial_P S)\) for points in \(S^\circ\). A ball of radius \(c\rho\) centered on the face has an analytic odd Helmholtz continuation of the actual half-ball field, for all sufficiently small \(\rho\) and a fixed \(c>0\). The upper physical half-ball is free because of the uniform local graph radius of the fixed compact \(C^{1,\gamma}\) wall and the completely flat patch. On the physical half-ball, subtract its linear normal Taylor polynomial at \(p\) to leave \(O(\rho^{1+\beta})\); the odd reflection preserves the estimate. Interior elliptic estimates with the lower-order Helmholtz term give \(|\nabla_P a(p)|\le C\rho^{\beta-1}\), accounting also for the smooth odd incident correction. For a translation vector of length \(h<1/4\), the strip \(\rho\le2h\) and its outside neighbor have area \(O(h)\); both shifted density values there are \(O(h^\beta)\). Elsewhere integrate the preceding gradient bound on segments of length \(h\). For the zero extension this gives
\[
 \|a(\cdot+h e)-a\|_{L^2(P)}^2
 \ \le C\bigg(h^{1+2\beta}+h^2\Big[1+\int_h^1 \rho^{2\beta-2}\,d\rho\Big]\bigg)
 \quad (|e|=1).
\]
Dividing by \(h^2\) and integrating \(dh\) gives the \(H^{1/2}\) seminorm, finite for every \(\beta>0\). Section 2 concludes as before.

There is no positive far-field distance between these exact screen columns and the entire class of smooth solids: smoothly rounded neighborhoods shrinking to the two-lip screen approximate it in the exterior Dirichlet problem. If the approximation is required to range only over convex solids of volume at least \(v>0\) in a fixed ball, §7 and compactness do give a positive far-field distance at each excluded incidence. A Hausdorff limit of that restricted convex class still has positive volume and its Dirichlet column is continuous under the limit. [Convex and two-lip convergence](three-dimensional-convex-volume-and-screen-lips.md)
