# An exact Gaussian-weighted receiver beam distinguishes nested convex walls

In three dimensions let \(D\) be a fixed \(C^\infty\) sound-soft convex obstacle with positive principal curvatures. Prescribe the one incident plane \(e^{ikd\cdot x}\), and use \(u^s(r\omega)=r^{-1}e^{ikr}(F(\omega,d;k)+O(r^{-1}))\). The following detector reads **just this one measured column**. The angular kernel is positive and Gaussian to leading order in the angular distance from its central direction. It is integrated over receivers, so the physical illumination is unchanged.

For every strictly nested pair \(K\Subset D\) of such obstacles, without symmetry or concentricity assumptions, one scalar complex reading distinguishes them for **every sufficiently large single frequency**. Three placements illuminate different features. A ray missing \(K\) and crossing the projected interior of \(D\) gives limiting readings \(0,iL\). A true grazing ray at \(D\) gives \(0,iL/2\). An off-forward specular ray gives \(0\) and an explicit nonzero curvature-dependent complex number. The constants below use the standard physical far convention above.

## 1. Exact focusing, diffraction, and an a posteriori cancellation test

Choose a unit receiver direction \(a\), waist point \(p\), and length \(L>0\). Write
\[
 W_{k,L,a}(\omega)=\frac{kL e^{kL a\cdot\omega}}{4\pi\sinh(kL)},\qquad
 J_D=e^{-ikd\cdot p}\int_{S^2} W_{k,L,a}(\omega)e^{ik\omega\cdot p}F_D(\omega,d;k)\,d\omega .
\]
The weight has integral one. For \(X=x-p,\ z=a\cdot X,\ r=|X-za|\), the exact Herglotz field in the single-layer pairing is
\[
 B(X)=\int W_{k,L,a}e^{-ik\omega\cdot X}\,d\omega
   =\frac{kL}{\sinh(kL)}\,\frac{\sinh(kV)}{kV},
 \qquad V^2=(L-iz)^2-r^2.                                      \tag{1}
\]
Use the continuous even function at \(V=0\); choose \(\Re V\ge0\) for estimates. The identity follows by analytically continuing the sphere integral \(4\pi\sinh(\sqrt{h\cdot h})/\sqrt{h\cdot h}\). This is an entire exact Helmholtz solution and needs no evanescent waves.

Put \(u=\Re V\). Then \(u\le L\), with strict inequality for \(r>0\), and
\[
 L-u\ \ge\ \tfrac18L\min\{1,r^2/(L^2+z^2)\},\qquad
 |B|\ \le\ \frac{2kL}{1-e^{-2kL}}\,e^{-k(L-u)}.               \tag{2}
\]
Indeed for \(u>0\), \(r^2=(L-u)(L+u)(1+z^2/u^2)\); split at \(u=L/2\). At \(u=0\) the inequality is immediate. For the modulus use \(\sinh(kV)/(kV)=\int_0^1\cosh(skV)\,ds\). On \(r\ll L\), \(|V|\ge L/2\) and the prefactor in (2) can be bounded by a constant (for \(kL\ge1\)). For fixed \(L,\ |z|\le Z\), putting \(r=|v|/\sqrt{k}\) gives, uniformly on bounded \(v\),
\[
 e^{ikz}B(X)=
 \frac L{L-iz}\exp\left[-\frac{|v|^2}{2(L-iz)}\right]+o(1).
                                                                    \tag{3}
\]
The transverse one-standard-deviation modulus width is \(\sqrt{(L^2+z^2)/(kL)}\); the worst width over \(|z|\le Z\) is minimized at \(L=Z\). This diffraction penalty matters if the wall depth is unknown.

For \(q_D=\partial_{\nu}U_D\), the exact boundary formula is
\[
 J_D=-\frac{e^{-ikd\cdot p}}{4\pi}\int_{\partial D}q_D(x)B(x-p)\,dS.
                                                                    \tag{4}
\]
For the sign convention here, the proven physical-current estimate is
\[
 \big|e^{-ikd\cdot x}q_D(x)-2ik\min(d\cdot\nu(x),0)\big|
 \le C_D k^{2/3}.                                                  \tag{5}
\]
Taylor writes the outgoing Dirichlet solution with boundary value \(e^{-ikx\cdot\omega}\). Take \(\omega=-d\) and subtract that solution from the incident wave to obtain (5). The uniform bound includes the shadow boundary. [Taylor, §5, Eq. (5.6)](https://mtaylor.web.unc.edu/wp-content/uploads/sites/16915/2018/04/diffscat.pdf#page=18) · [Melrose–Taylor, original corrected Kirchhoff theorem](https://www.sciencedirect.com/science/article/pii/0001870885900933)

More generally, at a **particular** frequency let \(E_i\) bound \(|q_i(x)-2ik\min(d\cdot\nu_i,0)e^{ikd\cdot x}|\) pointwise on each candidate wall, and compute \(J_i^{\rm PO}\) by (4) with that leading physical-optics current. The directly checkable sufficient test is
\[
 |J_D^{\rm PO}-J_K^{\rm PO}|
 >\frac1{4\pi}\sum_{i=D,K}\int_{\partial i}E_i(x)|B(x-p)|\,dS.    \tag{6}
\]
It gives a quantitative data gap equal to the left side minus the right side. Geometry alone computes the two leading terms; at arbitrary finite \(k\), true-current error bounds are still required. A common column forces the same detector value for every placement. For a separated missed line, (2), (4), and (5) give \(|J_K|\le C k^2 e^{-c k}\) at fixed \(L\), with \(c=(L/8)\min\{1,\delta^2/(L^2+Z^2)\}>0\) if its whole wall is within \(|z|\le Z\) at transverse distance at least \(\delta\).

## 2. Read the forward shadow, including the tangent transition

Set \(a=d\), write \(S=\operatorname{proj}_{d^\perp}D\), and choose an impact point in \(S^\circ\). The line has one illuminated and one shadow intersection, both transverse. On each local chart the wall area with beam weight is \(O(k^{-1})\) by (2) and the projection Jacobian. The remaining wall lies away from the ray. Hence (5) contributes \(O(k^{-1/3})\). On the illuminated face \(|d\cdot\nu|dS=db\) under transverse projection. The leading term of (4) is therefore exactly
\[
             \frac{ik}{2\pi}\int_S e^{ikz_-(b)} B(b-p_\perp,z_-(b))\,db ,
                                                                    \tag{7}
\]
where \(z_-(b)\) is the illuminated graph's axial coordinate relative to the waist. For fixed \(p_\perp\in S^\circ\) use \(b=p_\perp+v/\sqrt k\). Formula (3) and the Gaussian majorant give
\[
 J_D\longrightarrow
 \frac{i}{2\pi}\frac L{L-iz_0}
 \int_{\mathbb R^2} e^{-|v|^2/(2(L-iz_0))}\,dv=iL.
\]
Thus longitudinal diffraction changes the pointwise field but cancels out of this leading surface reading.

For exact grazing, choose a smooth silhouette point \(p_0\in\partial D\) with \(d\cdot\nu(p_0)=0\), set \(n=\nu(p_0)\), and center the waist at \(p_k=p_0+h n/\sqrt k\), with \(h\) any fixed real number. In an orthonormal tangent-plane chart \((s,t)\) at \(p_0\), \(s\) is the \(d\)-coordinate, \(t\) the transverse tangent, and the normal height is \(-\tfrac12{\rm II}((s,t),(s,t))+O((|s|+|t|)^3)\). Positive curvature gives
\[
         |(x-p_k)_\perp|^2\ \ge c(t^2+s^4)-C_h/k .
\]
The line at \(p_0\) is supporting and has no other wall intersection. Estimate (2) thus gives \(\int_{\partial D}|B|\,dS=O(k^{-3/4})\). The **whole physical current error**, including the true glancing transition, contributes only \(O(k^{-1/12})\). In (7), \(b=(p_k)_\perp+v/\sqrt k\) stays on the illuminated projection precisely on a set approaching the half-plane \(v\cdot n<-h\); its local depth tends to zero. Dominated convergence in (3) gives
\[
                     J_D\ \longrightarrow\ iL\,\Phi(-h/\sqrt L),    \tag{8}
\]
where \(\Phi\) is the standard real Gaussian cumulative distribution. In particular the tangent ray has half the interior limit. This argument avoids replacing the current at an individual glancing point by a nonzero normal reflection: that point has zero physical-optics conormal.

For the strictly smaller \(K\), every supporting line of \(D\) at this silhouette stays a positive distance from \(K\), hence so do the shifted lines for all large \(k\). The missed detector is exponentially small. A transversely crossing ray in \(S^\circ\setminus\operatorname{proj}K\) also gives the full interior value against the same zero limit. The arguments hold whenever two projected shadows differ by an open set, even without nesting.

## 3. A genuinely off-forward specular test

Choose an illuminated \(p\in\partial D\) with \(\beta=-d\cdot\nu(p)>0\). Take \(a=d+2\beta\nu(p)\) with waist \(p\). On the tangent plane define \(M=I-a_T\otimes a_T>0\), \(\det M=\beta^2\). The measured limit is
\[
       J_D\ \longrightarrow\
       \frac {i\beta}{\sqrt{\det(M/L-2i\beta\,{\rm II}_p)}}\ne0 .   \tag{9}
\]
The square-root convention is given by the complex Gaussian integral, continued from the positive matrix \(M/L\). Indeed in tangent-plane coordinates \(s=v/\sqrt k\), the wall phase relative to \(p\) is \(k(d-a)\cdot(x-p)=\beta\,{\rm II}_p(v,v)+o(1)\). The other beam factor tends to \(\exp[-v^TMv/(2L)]\); \(dS=k^{-1}(1+o(1))\,dv\). Substitution in (4) produces (9).

There is one further point on the wall's intersection with the beam line. It is transverse, since the line passes through the solid interior and any tangent line is supporting. Its weighted surface area is \(O(k^{-1})\), as is that of the first chart, so (5) again gives total error \(O(k^{-1/3})\). If the phase is stationary there, its normal is parallel to \(d-a\) and must be \(-\nu(p)\), by injectivity of the Gauss map. This is strictly in the shadow and its leading weight vanishes. Otherwise the phase on its chart has nonzero linear tangential part \(g\). After rescaling by \(1/\sqrt k\) there remains \(e^{i\sqrt k g\cdot v}\) times an amplitude converging in \(L^1\) by (3), Gaussian domination and the ordinary wall Taylor expansion. Riemann–Lebesgue gives zero regardless of the second point's label as illuminated, shadow or glancing. All other wall portions have positive distance from the line. This handles coherent cancellation from the reverse half of a *physical entire* focused beam.

For any strict inner \(K\) one can choose such a specular ray missing \(K\). Start at a silhouette \(p_0\) in §2; its supporting line has positive distance from the compact \(K\). Move \(p\) slightly to the illuminated side. The full lines \(p+\mathbb R a(p)\) tend to \(p_0+\mathbb R d\); their distances to a fixed compact set are continuous. Fix one such \(p\) before taking \(k\) large. The two limits (2), (9) distinguish the candidate columns. This witness works even if the curvature tensors and source phase origins of the two shapes are unrelated.

The missed obstacle only needs a polynomial bound for its conormal. Even a polynomial \(H^{-1/2}\) bound suffices, since each of the beam's first derivatives on a fixed missed wall is exponentially small with a polynomial prefactor. To see the derivative bound differentiate (1); equivalently stress the defining angular integral with one direction cosine and use the derivative of \(\sinh(kV)/(kV)\). At the apparent singularity \(V=0\) the even entire expression and its derivative in \(V^2\) are bounded by a polynomial in \(k\) times \(e^{k\Re V}\) (the power series or its integral representation controls the range \(k|V|\le1\), direct differentiation the complementary range). Interpolation gives the \(H^{1/2}\) test bound. A fixed smooth **nontrapping** inner obstacle therefore also qualifies even if nonconvex, by the polynomial exterior Dirichlet-to-Neumann bound for its smooth plane-wave trace. The same conclusion holds whenever \(k^{-1}\log^+\|q_K\|\) has limsup less than the chosen ray's attenuation exponent in (2). [Lakshtanov–Vainberg, Theorem 1](https://arxiv.org/abs/1011.5261)

## 4. Resolution when the tangent waist depth is known

Set \(w=k^{-2/3+\varepsilon}\), \(0<\varepsilon\le1/6\), \(L=k w^2\), take \(a=d\), and move the tangency waist outward by \(hw\). Then
\[
                     J_D/L\ \longrightarrow\ i\,\Phi(-h).          \tag{10}
\]
Here \(w\) is the physical waist width and \(\sqrt w\) the longitudinal depth of the illuminated tangency region. One has \(\sqrt w/L=1/(k w^{3/2})\to0\). In the tangent chart of §2, outside \(|s|,|t|\le c L\), (2) is superalgebraically small: for \(|s|\ge cL\) the squared transverse distance dominates \(s^4\), and the exponent is bounded below by \(c'\min(kL,kL^3)\), while for \(|t|\ge cL\) with \(|s|<cL\) the same conclusion follows from \(r\gtrsim |t|\). The shift \(hw\ll L^2\) costs only a fixed factor in the estimates. In fact \(kL^3=(k w^{3/2})^4=k^{6\varepsilon}\). On the inner chart the prefactor in (2) is bounded, and the envelope is \(C_h\exp[-c(t^2+s^4)/w^2]\). Thus the normalized physical-current error from (5) is
\[
           O(k^{2/3} w^{3/2}/L)=O(k^{-1/3}w^{-1/2})=O(k^{-\varepsilon/2}).
\]
For (7) write \(b=(p_k)_\perp+wv\). For each fixed interior half-plane \(v\), the axial depth at the illuminated graph tends to zero relative to \(L\) by \(z=O(\sqrt w)\). Also \(k w^2/L=1,\ w/L\to0\), so the normalized Gaussian limit on this scale is \(\exp(-|v|^2/2)\), with the same integrable majorant on the inner chart. On the complement the preceding superalgebraic localization dominates all factors \(k/L\). This proves (10). At the exact \(w\asymp k^{-2/3}\) scale the true glancing current has the same order as the desired signal under this estimate; the Gaussian half-height proof no longer decides the profile. If a missed wall lies far outside the focal depth, (2) also involves its axial distance. A waist-width claim alone would overstate cross-range resolution at such a wall.

## 5. Physical partial-wave control

The [sphere verifier](soft-receiver-beam-check.py) uses the full outgoing spherical partial-wave series and two angular quadrature resolutions. It uses no geometric-optics conormal substitution. For a unit sphere and \(L=1\), at \(k=512\) the interior reading at projected radius \(0.5\) was \(i\) to the five displayed decimal places and the exterior reading at radius \(1.5\) vanished to those places. The true tangent reading was \(-0.12182+0.56402i\), illustrating the slow convergence of the grazing correction. For an off-forward reflection at \(\beta=0.6\), (9) predicts \(-0.377806+0.203023i\); the physical error was \(0.029808,\ 0.007836,\ 0.003919\) at \(k=32,128,256\). Independent angular grids differed by less than \(5\times10^{-8}\) in the reported experiments. This finite numerical comparison checks normalizations and phase, not arbitrary-geometry convergence.

A separate [asymmetric wall experiment](soft-asymmetric-beam-test.py) tests the acoustic boundary condition by outgoing interior source collocation. The outer support is that of the triaxial ellipsoid with semiaxes \(1.06,0.96,0.91\), plus \(0.010 n_x^2n_y+0.008 n_y^2n_z+0.006 n_z^2n_x\). Its radius-of-curvature tensor remains positive: the triaxial minimum is at least \(0.91^2/1.06\), while the cubic perturbation's \(\|\nabla_S^2P+P I\|\le8(0.024)\) by differentiating each cubic. Its even support fixes the three principal directions, the odd cubic fixes their signs up to translation (the nonzero degree-three harmonic components cannot be canceled by translation). The inner body is a \(0.47\)-scaled copy, rotated \(0.41\) radians about \(z\) and shifted by \((-0.15,0.04,0.035)\); its enclosing radius is below the outer inradius. The incident wave points along \(+z\). We use the hit ray at impact \((0.76,0)\), the true tangent at normal \((1,0,0)\), and the specular ray at normal \((0.8,0,-0.6)\).

| \(k\) | Crossing-ray outer-minus-inner | Tangent-ray difference | Specular-ray difference | Max tested outer / inner trace error |
|---|---|---|---|---|
| 8 | \(-0.07761+0.75993i\) | \(-0.22168+0.55646i\) | \(-0.31689+0.13108i\) | \(0.00190/0.000428\) |
| 14 | \(-0.06565+0.86849i\) | \(-0.21135+0.56822i\) | \(-0.35995+0.07247i\) | \(0.00758/0.000795\) |

These are the 740-source results. They were compared to 320 and 500 source resolutions and independently tested at 2,221 boundary points per obstacle. The beam readout of the resulting outgoing field is evaluated from (1) at its point sources. These finite diagnostics have no certified continuum supremum residual, so (6) is not asserted to pass at either reported \(k\). The qualitative large-\(k\) theorem applies independently.

An independent researcher checked the three-dimensional physical-current hypothesis, the grazing area estimate, both specular contributions, and the moving-waist error in (10).

## 6. Uniform near-Airy projection bound for every buried star-shaped rival

Let \(K\Subset D\) be a sound-soft solid star-shaped about any one of its points and sharing the one physical column of \(D\) at \(k\). The inner shape and its star center may vary with \(k\) and have no uniform area, curvature or reach bounds. For all sufficiently large \(k\),
\[
 d_H\big(\operatorname{proj}_{d^\perp}K,\operatorname{proj}_{d^\perp}D\big)
             \ \le\ C_{D,d}\left(\frac{\log k}{k}\right)^{2/3}.                \tag{11}
\]
These are the actual filled projected sets, including the potentially nonconvex projection of \(K\). Fix any length unit beforehand in this high-frequency formula.

Indeed if equality of columns holds, the [buried-shell Pohozaev and modulus identities](nested-soft-double-flux.md) give a geometry-independent source budget. For a star center \(c\in K\), set \(B_D(c)=\int_{\partial D}(x-c)\cdot\nu_D\,|q_D|^2\). The identical exterior fields match their Cauchy data at \(\partial D\); the shell field is the physical field of \(K\). Its weighted conormal quadratic integral on \(\partial K\) is nonnegative. Hence \(2k^2\int_{D\setminus K}|U_K|^2\le B_D(c)\), while integrating the scalar modulus inequality on that shell gives \(\int_{\partial K}|q_K|\le k^2\int_{D\setminus K}|U_K|\). The published uniform conormal estimate (5) on the **fixed outer shape alone** gives \(B_D(c)\le C_D k^2\) for every possible star center. Combining yields \(\int_{\partial K}|q_K|\le C_D' k^2\). No estimate for a free native inner boundary solver is needed. [Finite-frequency receiver form of the same budget](exact-gaussian-receiver-nested.md)

Write \(S=\pi D\) for the projection. At any silhouette \(b\in\partial S\) let \(p\in\partial D\) be its unique lift and \(n=\nu_D(p)\in d^\perp\). For \(x\in\bar D\) let \(\eta=n\cdot(p-x)\ge0\), \(r=|\pi(x-p)|\), \(z=d\cdot(x-p)\). Positive curvature and compactness yield \(z^2\le C\eta\le Cr\), uniformly for the entire silhouette: locally the true surface lies below a supporting quadratic paraboloid, and the complementary pairs with \(|x-p|\) bounded below have a uniform strictly positive support deficit. Now take
\[
 g=A(\log k/k)^{2/3},\qquad L=\sqrt g,\qquad w=\sqrt{L/k}.
\]
Choose \(A\) sufficiently large depending only on the true reference. The §4 tangent proof at \(h=0\) extends uniformly over the silhouette at this logarithmic endpoint. Its normalized current error is \(O(k^{-1/3}w^{-1/2})=O_A((\log k)^{-1/12})\), its typical relative axial depth is \(\sqrt w/L=(kL^3)^{-1/4}\to0\), and the discarded charts are bounded by fixed powers of \(k\) times \(\exp[-c kL^3]=k^{-c A^{3/2}}\). Compactness provides uniform constants in finitely many tangent charts. Thus \(|J_D|\ge L/3\) for all large \(k\), uniformly in \(b\).

If \(\operatorname{dist}(b,\pi K)\ge g\), then \(r\ge g\) on \(K\). The monotonicity of \(r^2/(L^2+Cr)\) gives
\[
 \min\{1,r^2/(L^2+z^2)\}\ \ge\ c_1g .
\]
By (2) and the uniform \(O(k^2)\) inner source budget, \(|J_K|/L \le C k^3 e^{-c_2 kL g}= C k^{3-c_2 A^{3/2}}\). Enlarging \(A\) makes this less than \(1/3\) eventually, contradicting equality with \(J_D\). Every boundary point of \(S\) must therefore be within \(g\) of \(\pi K\). To pass to the **whole** projection, write any \(x\in S\) on a segment from \(\pi c\) to some \(b\in\partial S\), using convexity of \(S\). Take \(b'\in\pi K\) within \(g\) and the point of the same segment parameter on \([\pi c,b']\subset\pi K\). Its distance to \(x\) is at most \(g\) by star-shapedness. Since \(\pi K\subset S\), this proves (11).

Thus every fixed strictly inner star-shaped rival is excluded eventually; (11) also controls sequences of arbitrarily varying candidates approaching the outer silhouette. Neither the argument nor its numerical beam plots imply Hausdorff recovery of the three-dimensional solid from its one projected silhouette.

## 7. A fixed positive-volume three-dimensional core for all buried convex rivals

For every fixed smooth positively curved \(D\) in three dimensions and every \(d\), there are a ball \(B(D,d)\) of positive radius and \(k_0(D,d)\) such that
\[
       B(D,d)\subset K
\]
for **every convex strictly buried** \(K\) sharing that column at any \(k\ge k_0\). Both the ball and the frequency threshold are independent of the inner shape, including sequences of inner shapes that vary with \(k\).

First, every point \(p\) of the physical silhouette curve \(\mathcal C\) is within \(C\sqrt g\) of \(K\), where \(g\) is as in §6: select \(x\in K\) at projected distance \(r\le g\), then \(z^2\le Cr\). Convexity gives \(H=\operatorname{conv}\mathcal C\subset K+C\sqrt g\,\bar B_1\), hence \(H\ominus C\sqrt g\,\bar B_1\subset K\) by the supporting-plane representation of the convex \(K\). If \(\mathcal C\) is nonplanar this already proves the claim; its convex hull contains a tetrahedron with interior. For the tested triaxial cubic support, the four silhouette points with normals \(\pm e_1,\pm e_2\) are \((\pm1.06,0.010,0)\) and \((0,\pm0.96,0.008)\); their tetrahedron volume is \(0.0054272\).

Second, for any fixed compact family of illuminated specular points with \(\beta\) bounded below, (9) and its proof are uniform, giving a nonzero lower bound for \(|J_D|\) on that family at all large \(k\). Compactness, positive curvature and the transverse chord ensure uniform two-chart localization. At the reverse crossing one may partition its compact parameter family into points uniformly in the open shadow and points with tangential phase gradient bounded below, using compactness and the stationary-shadow dichotomy. Uniform Riemann–Lebesgue in the latter case follows from compactness in \(L^1\) of the rescaled amplitudes and uniform nonzero linear frequencies. Taking \(L\) fixed and using (2) with the §6 source budget implies that the distance from \(K\) to every such full specular line is \(O(\sqrt{\log k/k})\).

It remains to treat a planar silhouette, lying in an affine plane \(P\). Its projection contains a full-dimensional planar shadow, in the sense that the projected *curve* bounds that shadow, so \(\pi|_P\) is an affine isomorphism. The filled planar convex hull \(H\) projects onto the entire shadow; hence it consists of the affine graph \(z=g_0(b)\) over that shadow. By strict convexity its relative interior lies in \(D^\circ\). The illuminated face, the lower graph over the open shadow, lies strictly on the incident side of \(P\).

Choose a silhouette \(p_0\) and use the tangent chart of §2 with \(d\) its \(s\) axis and outward normal as height. Move from \(p_0\) to \(p=p(-s,0)\), \(s>0\) small. Write \(\kappa={\rm II}_{p_0}(d,d)>0\). Then \(\beta(p)=\kappa s+O(s^2)\) and \(a=d+2\kappa s\,\nu(p_0)+O(s^2)\). The second wall intersection of \(p-\tau a\) lies at \(\tau=2s+O(s^2)\). Indeed at the start the derivative along the backward ray of its normal height minus the wall graph is \(-\kappa s+O(s^2)\), and its second derivative is \(\kappa+O(s+\tau)\). Divide by the known root \(\tau=0\), or solve by the intermediate value theorem with the strictly positive derivative of that quotient. Its tangent coordinate is \(-3s+O(s^2)\), so \(d\cdot\nu=-3\kappa s+O(s^2)<0\) there as well. Fix one such \(s\). Both endpoints of this specular chord lie strictly on the incident side of \(P\), hence so does its entire closed segment, with positive minimum distance \(h\) to \(P\).

Take any sequence \(k\to\infty\) with matching convex buried rivals. Pass to a Hausdorff limit \(K_\infty\) in \(\bar D\). Silhouette proximity puts \(H\subset K_\infty\), and the single specular line estimate puts some point \(x\) of that chord in \(K_\infty\). Pick a planar disk of radius \(r>0\) about \(o\) inside \(H\) and the unit normal into its incident side. In these coordinates write \(x=o+\xi+\alpha n\), with \(\alpha\ge h,\ |\xi|\le R=\operatorname{diam}D\). At height \(0\le t\le h r/[2(r+R)]\), the convex hull of the disk and \(x\) contains the horizontal disk about \(o+tn\) of radius \(r/2\): its available disk has center offset \((t/\alpha)\xi\) and radius \((1-t/\alpha)r\). Every possible Hausdorff limit therefore contains this fixed solid cylinder. Choose a closed ball strictly inside the cylinder. Convergence of supporting functions for convex sets implies this same closed ball is contained in all sufficiently late rivals, which proves the uniform assertion by contradiction.

For a more explicit example suppose the inverse Gauss map of \(D\) differs in position from that of a sphere of radius \(A\) centered at the origin by at most \(\epsilon\), with the same normal parametrization. Take every equatorial unit vector \(e\perp d\). At normal \((e-d)/\sqrt2\), the specular direction is exactly \(e\); for the comparison sphere those lines all pass through \(x_0=-A d/\sqrt2\). For each unit support normal \(\eta\) choose \(e\) also perpendicular to \(\eta\). Its actual specular line has constant \(\eta\)-coordinate within \(\epsilon\) of \(\eta\cdot x_0\). The line proximity estimate implies \(h_K(\eta)\ge\eta\cdot x_0-\epsilon-C\sqrt{\log k/k}\). Thus \(K\) comes within this distance of \(x_0\) by convex separation. The silhouette estimate likewise puts the equatorial radius-\(A\) disk within \(\epsilon+C\sqrt g\) of \(K\). By convexity and supporting planes, \(K\) contains the solid right circular cone joining this disk to \(x_0\), eroded by \(\epsilon+C\sqrt g\) on all sides. In particular its axial inscribed ball, of radius \(A(\sqrt3-\sqrt2)\), is compulsory after subtracting that margin. The construction allows nonsymmetric reference shapes.

## 8. What an arbitrary trapping inner rival would cost

Suppose \(K\Subset D\) is any admissible smooth soft obstacle producing the same column. It need not have a star center. If some outer silhouette point \(b\) is at transverse distance at least \(g\) from \(\pi K\), for \(A(\log k/k)^{2/3}\le g\le g_*\) with fixed small \(g_*>0\), set \(L=\sqrt g\). The tangent proof of §§4,6 is uniform over this range. Indeed \(\sqrt w/L=(kL^3)^{-1/4}\to0\), the normalized conormal error is \(O((kL^3)^{-1/12})\), and \(kL^3\ge A^{3/2}\log k\). Here \(w=\sqrt{L/k}\). The exterior test still has modulus at least \(L/3\), while (2) on \(K\) gives \(\sup|B|\le C kL\exp(-c k g^{3/2})\). Now read (4) as a **necessary lower bound** without any upper estimate for \(K\):
\[
 \int_{\partial K}|q_K|\ge c_0 k^{-1}e^{c k g^{3/2}},\qquad
 \|U_K\|_{L^2(D\setminus K)}\ge c_1 k^{-3}e^{c k g^{3/2}} .
\]
The second inequality uses only the two-wall modulus identity from §6, valid for any shell geometry. A fixed separated trapping competitor at any putative large-frequency coincidence must therefore have exponentially large physical energy in a fixed bounded region.

This is visible as a frequency derivative at the collision. Write \(Y=\partial_k F_K-\partial_kF_D\) and \(F=F_K=F_D\) there, keeping the solids and \(d\) fixed in the derivatives. Apply the second Green identity to \(\partial_kU_i,\bar U_i\) on separate truncated physical exteriors and subtract: the interior Dirichlet wall terms vanish, the outer Cauchy data of \(U_i\) match, and \((\Delta+k^2)\partial_kU_i=-2kU_i\). The common bounded portion of the exterior cancels. The outgoing difference \(\partial_k(U_K-U_D)\) at this frequency has far field \(Y\); terms from differentiating \(e^{ikr}\) cancel because the undifferentiated fields coincide outside \(D\). For the flux on a large sphere, pairing with the conjugate incident plane gives \(-4\pi Y(d)\) by the far representation in (4), and pairing with the conjugate outgoing common field gives \(2ik\int_{S^2}Y\bar F\). Thus
\[
 -4\pi Y(d)+2ik\int_{S^2}Y\bar F
   =-2k\int_{D\setminus K}|U_K|^2,\qquad
 \left|-4\pi Y(d)+2ik\int Y\bar F\right|
   \ge c_2 k^{-5}e^{2c k g^{3/2}} .
\]
The scalar is a frozen-column linear observable on the *extra* derivative. The two-wall energy bound already follows using just the prescribed monochromatic column. This gives a quantitative form of [frequency-derivative separation](stress.md) for trapped rivals missing the outer silhouette.

## 9. A fixed physical width reads the Gaussian convolution of the projection

With \(a=d,\ L=k\ell^2\), \(\ell>0\) fixed, (1) gives \(e^{ikz}B=\exp(-r^2/(2\ell^2))+O(k^{-1})\) uniformly on each fixed compact physical region. Expand its square root about \(L-iz\); here \(r/L=O(k^{-1})\). Formula (5) on each fixed reference and the projected Jacobian in (7) therefore yield
\[
 \frac{J_D}{k}=\frac{i}{2\pi}\int_{\pi D}
       e^{-|b-p_\perp|^2/(2\ell^2)}\,db+O_D(k^{-1/3}).
\]

For two fixed strictly nested smooth positive-curvature references the integral over their projected set difference is strictly positive for *every* waist center, and the modulus of the unscaled focused difference grows at least linearly in \(k\). This is a wide-beam quantitative comparison of known fixed candidates. Its spatial resolution is the chosen fixed \(\ell\); the near-Airy result in §6 uses a different scaling to resolve the boundary.

## 10. Positive response at a sufficiently large fixed multiple of the Airy width

Take \(L=B k^{-1/3}\), \(w=\sqrt B\,k^{-2/3}\) with \(B\ge1\), and center at a true tangency with offset \(hw\) for fixed real \(h\). For every tolerance \(\delta>0\) there is \(B_0(D,h,\delta)\) such that for every fixed \(B\ge B_0\),
\[
             \limsup_{k\to\infty}|J_D/L-i\Phi(-h)|<\delta .                     \tag{12}
\]
In particular the true response is uniformly positive at \(h=0\), already for **a fixed sufficiently large multiple** of \(k^{-2/3}\). An exact universal profile limit at one specified finite \(B\) is a stronger assertion.

For the sharper domination underlying (12), remove the polynomial prefactor from (2) by halving its exponent constant. When \(\Re V\ge L/2\), the exact quotient gives a bounded prefactor; otherwise \(C kL e^{-kL/2}\le C'e^{-kL/4}\). Write the local wall coordinates \(s=\sqrt w\,S,\ t=wT\). The previous quadratic curvature estimate gives \(r^2\ge c(t^2+s^4)-C_h w^2\), \(z=s\), and \(w/L^2=B^{-3/2}\le1\). Hence, except for a \(C_h e^{-c kL}\) term on the compact wall, the rescaled beam is dominated by
\[
          C_h\exp[-c(S^4+T^2)/(1+S^2)] .
\]
Indeed bound \(\exp[-c kL\min(1,v)]\le e^{-c kL}+e^{-c kL v}\). The latter majorant is integrable on the entire \((S,T)\) plane, since the \(T\) integral contributes \(O(\sqrt{1+S^2})\) and the \(S\) tail is Gaussian. The parts of the wall outside the fixed local silhouette chart also contribute \(O(e^{-c kL})\). Thus \(\int_{\partial D}|B(X)|\,dS\le C_h w^{3/2}\) uniformly for bounded \(L\), \(k\) large and \(B\ge1\). Notationally \(B(X)\) here denotes the beam (1), whereas \(B=Lk^{1/3}\) is its fixed scale coefficient. The error in the normalized physical current is bounded by \(C_h(kL^3)^{-1/12}=C_h B^{-1/4}\).

For the projected integral rescale \(b=(p_k)_\perp+wv\). The silhouette geometry gives \(z^2\le C_h w(1+|v|)\), and hence \(|z|/L\le C_hB^{-3/4}\sqrt{1+|v|}\). Outside a \(C e^{-c kL}\) term integrated over area \(O(w^{-2})\), the integrand is bounded by \(C_h\exp[-c_h|v|^2/(1+|v|)]\), integrable independently of \(B\ge1\). On each fixed \(v\)-disk, the square-root expansion is uniform for large \(B\) and \(k\), with exponent remainder \(O(|v|^4/(kL))\). Therefore its difference from \(\exp(-|v|^2/2)\) tends uniformly to zero in the ordered limit \(k\to\infty,\ B\to\infty\). The projected domains tend to the same half-plane as in (8). Enlarging the \(v\)-disk and using the majorant proves (12). The same argument gives actual Gaussian profile convergence for \(B=B(k)\to\infty\) arbitrarily slowly with \(L\) bounded. The positive endpoint signal alone does not remove the logarithmic cost of suppressing an unknown rival's polynomial source budget in §6.
## 11. A fixed preselected receiver can be exactly blind to a nested pair

At every fixed \(k,L,a,p,d\), this **single complex scalar** agrees for some distinct strictly nested smooth soft solids. Choose any fixed strictly nested templates \(K_0\Subset D_0\), which may both be nonsymmetric. Translate their \(t\)-scaled copies together. The exact translation law and the ordinary static small-body limit give, uniformly in the center \(c\) on compact sets and with its first derivatives,
\[
 \frac{J_{c+tD_0}-J_{c+tK_0}}{t}
 \ \longrightarrow\
 -\frac{\operatorname{cap}(D_0)-\operatorname{cap}(K_0)}{4\pi}
      e^{ikd\cdot(c-p)}B(c-p).
\]
The capacitance difference is strictly positive. The small-body limit follows by the rescaled single-layer proof in [the physical-monopole experiment](soft-satellite-exterior-bridges.md) with the Newtonian equilibrium density on each fixed template. The center enters only through its known plane phase in the angular integral, so uniform derivative convergence requires no source-position singular limit.

Restrict \(c-p\) to \(r e+za\), where \(e\perp a\) is fixed. At \(z=0,\ r=\sqrt{L^2+(\pi/k)^2}\) the factor \(\sinh(kV)/(kV)\) has a simple zero as a function of \((kV)^2\). The derivatives of \((kV)^2\) in \(r,z\) there are respectively \(-2k^2r\) and \(-2i k^2 L\). They span the complex plane over the reals; the limiting zero is regular. On a small real \((r,z)\)-disk around it the limiting boundary mapping has nonzero winding and hence the same holds at every sufficiently small \(t>0\). A zero inside this disk gives the exact physical scalar coincidence. The full columns of the two sufficiently small bodies are distinct already by their leading capacity difference at one unweighted observation. Choosing spheres of radii \(t,2t\) produces a particularly simple test: at \(k=L=1,\ a=d,\ t=0.1\), the [partial-wave checker](soft-receiver-beam-check.py) located the center \(r=3.3167325,\ z=0.0186002\), with normalized scalar residual \(6.5\times10^{-15}\) and independent angular-grid agreement better than \(10^{-10}\). The degree argument, rather than numerical zero finding, supplies exact coincidences for all sufficiently small \(t\).

**What worked.** A forward Gaussian receiver beam yields a half-height tangent profile through the genuinely glancing region. A specular beam has a nonzero complex curvature response even after accounting for the entire reverse ray. Both measurements use the actual one-plane-wave column.

**Where it stops.** The sufficient frequency for a specified pair depends on its geometric separation and physical current constants. Arbitrary \(C^2\) or trapping competitors need not satisfy (5). At a fixed low or moderate frequency, normalization and focusing alone do not exclude complex conormal cancellation.
