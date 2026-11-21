# Off-axis regular spheres for a single traveling-wave column in three dimensions

Fix \(k>0\) and an incident direction \(d\). The measured complex far column and the known incident wave give the total-field germ \(f=(\Re U,\Im U)^T\) near infinity by the outgoing spherical-wave expansion. Every construction below uses this one germ. The singularities concern analytic continuation of that germ, which may pass inside the physical solid. A center for one phase can be reachable even when the other phase has stopped extending.

## 1. Exact regular-ball and sheet tests

Fix a reached center \(c\) and use real orthonormal spherical harmonics. The unique germ expansion is
\[
 f(c+t\omega)=\sum_{\ell,m} b_{\ell m} V_\ell(t)Y_{\ell m}(\omega),
 \qquad V_\ell(t)=(2\ell+1)!!\,k^{-\ell}j_\ell(kt).
\]
The vectors \(b_{\ell m}\) are obtained from the jets, since the leading term of \(V_\ell\) is \(t^\ell\). The radial power series gives \(V_\ell(t)=t^\ell(1+O_{k,T}(1/\ell))\) uniformly on \(0\le t\le T\). In fact the power series after its leading term is bounded in absolute value by \(\exp(k^2T^2/[2(2\ell+3)])-1\). If \(B_\ell\) has columns \(b_{\ell m}\), the exact radius of the largest centered real ball on which the vector germ extends is
\[
 R(c)=\big(\limsup_\ell\|B_\ell\|_{\rm HS}^{1/\ell}\big)^{-1}.
\]
In one direction a strict geometric majorant gives smooth locally uniform convergence on the ball, by the spherical harmonic addition formula and polynomial derivative bounds (or distributional convergence and elliptic interior regularity). Conversely any ball solution has finite Parseval norm on each strictly smaller sphere, with its regular radial coefficients by separation of variables. Finite-degree Dirichlet zeros of \(V_\ell(t)\) do not affect the limit.

For the scalar projection with coefficient \(\xi\in\mathbb R^2\), replace \(B_\ell\) by \(\xi^TB_\ell\). Alternatively form the monotone positive matrices
\[
 G_M(t)=\sum_{\ell\le M}|V_\ell(t)|^2 B_\ell B_\ell^T .
\]
Extendibility on the open ball of radius \(a\) means boundedness of \(\xi^TG_M(t)\) over \(M\) at every positive rational \(t<a\). At a fixed \(t\) the space of finite-energy phases is linear. Some unit phase has finite energy if and only if \(\sup_M\lambda_{\min}G_M(t)<\infty\): a subsequence of minimizing unit vectors converges, and monotonicity bounds its limit against each fixed \(G_m\). If the finite-energy space is a line, the minimizing lines converge to it. When several rational radii are tested, intersect their phase spaces. This intersection step avoids assuming that an eigenvector at one radius works at all others.

The same construction gives a deterministic projection theorem for arbitrary measured data. Take all finite intersecting rational-ball chains starting inside the far germ (equivalently use chains with the next center in the preceding ball). For each chain the coefficient vectors admitting continuation along its balls form a linear subspace of \(\mathbb R^2\), by linear uniqueness. Compute it successively on a basis of surviving phases. For each pair of chains ending in overlapping balls also take the subspace of phases that extend on both and have equal endpoint germs on the overlap. Equality is checked on all Taylor coefficients at a common rational point. A proper nonzero subspace for any of these countably many tests is just one projective direction. Outside the union of these specified lines, the successful chains and endpoint agreements for a single scalar projection coincide with those for both phases together. Rational chains suffice since any analytic continuation along a compact path has a finite rational-ball refinement. Any surplus scalar local extension or scalar sheet identification has a rational witness, by taking its end balls sufficiently small. Thus such a projection recovers the entire continuation domain over real space including its sheet identifications. This countable-exception statement is deterministic. No distribution on projection angles or frequencies enters it.

**What worked.** Interior regular spherical waves measure extension across real balls directly. The two-dimensional phase space permits a countably specified exceptional set for analytic continuation and sheet agreement. **Limit.** At a phase-specific singularity there can be a genuinely exceptional real projection, and its longer continuation may itself be the informative one.

## 2. First-hit singularities on a critical sphere

Let \(R>0\) be the first singular radius about \(c\). Suppose on the closed sphere the germ extends locally except at finitely many \(p_j=c+R\omega_j\). In a neighborhood of each, from the ball side, assume
\[
 f(x)=\frac{a_j}{4\pi |x-p_j|}+O(1),\qquad a_j\in\mathbb R^2\setminus\{0\}.
\]
One may apply every formula just to a known scalar phase if only it has this extension. These hypotheses allow both radiating and real Helmholtz monopoles and arbitrary regular backgrounds. For the unit angular area measure and continuous scalar window \(\psi\) define \(M_t[\psi]=\int_{S^2}\psi(\omega)f(c+t\omega) f(c+t\omega)^T\,d\omega\). The full matrix is available for \(t<R\) from the regular spherical coefficients by multiplication and integration. Then as \(s\downarrow0\),
\[
 \frac{M_{R-s}[\psi]}{\log(R/s)}
 \longrightarrow
 \frac1{8\pi R^2}\sum_j\psi(\omega_j)a_ja_j^T . \tag{1}
\]
Indeed \( |(R-s)\omega-R\omega_j|^2=s^2+2R(R-s)(1-\cos\theta)\). The integral of the reciprocal squared distance over a fixed cap centered at \(\omega_j\) is \(2\pi R^{-2}\log(R/s)+O(1)\). The squared regular remainder and the cross term with \(1/|x-p_j|\) have uniformly bounded integrals. The bounded part of the sphere disappears. Continuity of \(\psi\) and shrinking the caps give (1). The positive matrix at each bearing recovers its vector residue up to overall sign. The sign is also determined since \(4\pi s f(c+(R-s)\omega_j)\to a_j\).

For maximal multipole order \(m\ge1\), assume at each pole of this order that
\[
 f(x)=\frac{\mathbf H_j(x-p_j)}{|x-p_j|^{2m+1}}+O(|x-p_j|^{-m})
\]
with vector of real degree-\(m\) homogeneous harmonic polynomials. Assume the other poles have strictly lower multipole orders. Replacing \(1/\log(R/s)\) by \(s^{2m}\) in the left side of (1) yields at each order-\(m\) bearing the matrix
\[
 \frac1{R^2}
 \int_{\omega_j^\perp}
 \frac{\mathbf H_j(v-\omega_j)\mathbf H_j(v-\omega_j)^T}{(1+|v|^2)^{2m+1}}\,dv . \tag{2}
\]
In local tangent coordinates of size \(s/R\), the physical displacement divided by \(s\) tends to \(v-\omega_j\), and the angular area divided by \(s^2\) tends to \(R^{-2}\,dv\). The squared singularity is dominated after rescaling by \(C(1+|v|^2)^{-m-1}\) on a fixed angular cap with bounded coordinate Jacobian. Lower orders and the remainder vanish in the scaled norm, including an \(O(\log(1/s))\) squared remainder at \(m=1\). Positivity shows that the rank of the atom equals the dimension of the span of the two leading polynomials. Indeed a vanishing quadratic form forces the corresponding homogeneous polynomial to vanish on the translated tangent plane, hence everywhere by dilation. A compactly supported test at the angular scale \(s/R\) measures its tangent-plane density. Alternatively the linear trace multiplied by \(s^{m+1}\) directly recovers the signed polynomial pair restricted to \(v-\omega_j\), hence its full coefficients by homogeneity.

**What worked.** A tie of first-hit distances does not merge singular bearings, and oppositely signed residues cannot cancel the positive angular measure. For \(m=1\), choosing \(\omega_j=e_3,\mathbf H=(x_3,x_1)\) gives the explicit rank-two matrix \(R^{-2}\operatorname{diag}(\pi/2,\pi/4)\). **Limit.** An arbitrary analytic-continuation singularity need not have finite multipole order or divergent raw trace energy. Formula (2) resolves the highest singular order at a tied radius. Lower orders need their own local windows or subtraction of known principal fields.

## 3. A focal line in an actual physical two-quadrature datum

Consider any interior point \(p\) of a straight line source with a \(C^1\) real two-vector line density \(\lambda\), using kernel \(\cos(k|x-y|)/(4\pi|x-y|)\) plus a regular background. A complex outgoing density in the two real quadratures has the same singular part, since the imaginary sine kernel is entire. Let \(c=p+Rn\), where \(n\) is a unit normal to the line, and suppose this is the only first contact with the compact singular set. Near \(p\), with cylindrical line coordinates \((z,r)\), the field is \((\lambda(z)/(2\pi))\log(1/r)+O(1)\). Its transverse gradient is \(-\lambda(z)e_r/(2\pi r)+O(1+|\log r|)\) and its axial derivative is \(O(1+|\log r|)\). These bounds follow by freezing the \(C^1\) density at the nearest line point in the transverse derivative kernel and integrating by parts for the axial derivative with a smooth cutoff. For \(\omega_0=-n\) and \(t=R-s\), the matrix-valued measures have the limit
\[
 \sqrt{s}\,(\nabla f_i\cdot\nabla f_j)_{ij}(c+t\omega)\,d\omega
 \ \rightharpoonup\
 \frac{\sqrt{2R}}{4R^2}\lambda(p)\lambda(p)^T\,\delta_{\omega_0}. \tag{3}
\]
To check it, parametrize the nearby sphere by physical tangent coordinates \(u\) along the source and \(v\) transverse to it. The component parallel to \(n\) is \(q=R-\sqrt{t^2-u^2-v^2}=s+(u^2+v^2)/(t+\sqrt{t^2-u^2-v^2})\), so \(r^2=q^2+v^2\), and angular area is \(du\,dv/[t\sqrt{t^2-u^2-v^2}]\). Scale \(u=\sqrt{s}\,\xi,\ v=s\eta\). The integral determining the constant is
\[
 \int_{\mathbb R^2}\frac{d\xi\,d\eta}{(1+\xi^2/(2R))^2+\eta^2}=\pi^2\sqrt{2R}.
\]
A fixed small cap admits the integrable majorant \(C/[(1+c_0\xi^2)^2+\eta^2]\) after scaling the squared leading gradient. The logarithmic derivative remainders also vanish by this majorant, since \(r(1+|\log r|)\to0\). The sign and absolute normalization can further be checked on the normal ray, where \(s\,\partial_n f(c-t n)\to-\lambda(p)/(2\pi)\).

A translated sound-soft prolate spheroid under axial incidence supplies a physical realization of this **full complex** line measurement at every \(k>0\). Its outgoing continuation has a complex line density on its focal segment. The angular series for the density has superexponentially decaying coefficients and admits termwise angular differentiation on every compact interior subsegment. It cannot vanish identically because a vanishing scattered wave would impose zero plane-wave trace on the wall. Formula (3) applies at every interior point; at a zero of the density its leading mass is simply zero. The off-axis probe distinguishes the selected axial coordinate of the two quadrature singularity. The cited line-charge construction proves the complete physical representation. [Focal source derivation, Experiment 5](soft-distributed-phase-sources.md)

**What worked.** The anisotropic contact with the line turns the first derivative into a measurable singular matrix even though the undifferentiated logarithmic singularity has finite spherical trace energy. **Limit.** The coefficient depends on the source density at the touching point. A vanishing local density, a terminal first contact, or a source of different dimension calls for a different normalization.

## 4. Compulsory projections and capacity for every compatible solid

This test imposes **no model for the singularities**. Fix a unit \(e\). For each \(y\in e^\perp\), carry the spatial germ along the entire oriented straight line \(y+\mathbb R e\), starting on its negative far exterior ray. Mark \(y\) if the germ fails to continue along the line or if its germ on the opposite far ray disagrees with the measured exterior germ there. Denote the resulting set of offsets by \(S_e\). The outgoing angular coefficients determine the exterior germ at both ends; regular spherical balls test the intervening continuation and all Taylor coefficients test the final match. This tests spatial germs along the line. Mere real analyticity of the one-variable restriction is insufficient. Continuing in the reverse direction gives the same accepted offsets by uniqueness and reversal of an accepted chain. The opposite-end match matters if the continuation has several sheets.

For every compatible closed solid \(K\), in either wall label, one has
\[
 S_e\subseteq\pi_e K,\qquad
 \operatorname{cap}_3(K)\ \ge\ \operatorname{cap}_3(S_e),
 \quad \pi_e x=x-(e\cdot x)e. \tag{4}
\]
A straight line missing \(K\) is wholly in its physical exterior and passes all the tests. Good offsets form an open set: take a finite chain for a compact segment between far points on an accepted line; a small transverse translation still works in its open balls and in the far germs at both endpoints. Bad offsets are closed and are bounded by the projection of any actual solid, so they are compact. The same proof for rays from a chosen exterior point gives a perspective shadow if both end germs are known on physical exterior independently of the ray under test; starting centers outside a common enclosing ball qualify. The bad lines are completely data-defined. Testing a nonremovable singularity by divergence of infinitely many partial-wave coefficients is an exact-data operation.

For the capacity inequality, take a probability on the compact planar set \(S_e\) with finite Newton energy, using kernel \(1/|x-y|\) so that a three-dimensional ball of radius \(a\) has capacity \(a\). Lift it to \(K\) by selecting the maximal \(e\)-height in each occupied fiber. This height is upper semicontinuous on \(\pi_e K\) by compactness, hence measurable. Pairwise distances can only increase in the lift. Optimizing the energy gives (4). In particular if \(S_e\) has planar area \(A>0\),
\[
 \operatorname{cap}_3(K)\ge \sqrt A/(2\sqrt\pi).
\]
Use uniform area probability and bound each single potential integral by that over a centered disk of the same area, equal to \(2\sqrt{\pi A}\) before normalization. The capacity bound can be positive even when all such area bounds vanish.

There is an equality case of the measured projection test which recovers nonconvex singular sets. Suppose for **one known real projection** the far germ has a single-valued realization on \(\mathbb R^3\setminus P\), with compact \(\mathcal H^2(P)=0\), and its germ from that complement has no analytic extension through any \(p\in P\). Define \(S_e\) just for this phase. Then
\[
 S_e=\pi_e P,\quad
 P=\bigcap_{e\in\mathcal E}\pi_e^{-1} S_e,\qquad
 P\subset K\quad\text{for every compatible }K, \tag{5}
\]
where \(\mathcal E\) can be any fixed countable dense set of unit directions. A line missing \(P\) passes. On a line hitting \(P\), a continuation at the first contact would agree with the single-valued field throughout a small ball minus \(P\) by connectedness and analytic uniqueness, contradicting nonremovability. Removing a closed \(\mathcal H^2\)-null set preserves path connectivity inside any connected open subset of \(\mathbb R^3\): inside a ball two points can be joined through a generic intermediate point because the two cones of forbidden directions have zero volume. Concatenate over a finite ball chain. For \(x\notin P\), the set of unit line directions meeting \(P\) from \(x\) is closed and has zero spherical area, by Lipschitz radial projection and its antipode. Its open complement meets \(\mathcal E\). This proves the point reconstruction in (5). To obtain actual forced occupancy, the physical phase in the connected exterior of \(K\) agrees with the global realization off \(P\) by that same connectivity lemma; any \(p\in P\) in this exterior would provide a local extension. Equivalently the regular-ball radius at every \(c\notin P\) equals \(\operatorname{dist}(c,P)\). One can reach all such centers along chains avoiding \(P\), since its complement is connected.

For example choose the positive product of Lebesgue measure on \([0,1]\) and the natural probability on the middle-thirds Cantor set \(C\), supported on \(P=[0,1]\times C\times\{0\}\). A nonzero charge in each neighborhood prevents analytic removability by testing its distributional Helmholtz source (the potential is locally integrable). The measured perpendicular shadow is exactly this planar \(P\). Set \(d_C=\log 2/\log 3\). For \(0<r\le1\), choose \(3^{-m-1}<r\le3^{-m}\); a diameter-\(2r\) interval meets at most three level-\(m\) Cantor intervals, of mass \(2^{-m}\) each. The product probability gives mass at most \(12r^{1+d_C}\) in each radius-\(r\) ball. Layer integration of the Newton energy gives \(I\le1+12/d_C\). Thus the data force \(\operatorname{cap}_3(K)\ge d_C/(12+d_C)>0\) for every compatible solid. An overall source-strength factor chosen as in the physical construction leaves this bound unchanged. The [physical positive-measure realization, Experiment 3](soft-distributed-phase-sources.md) supplies a genuine sound-soft traveling-wave source with precisely this real projection at small positive \(k\) for the indicated lengths. One can dilate it to any preassigned positive \(k\). Equations (4)–(5) themselves have no frequency or size restriction.

**What worked.** Bad straight continuations, including wrong terminal sheets, force projected occupancy for every physical generator. A thin nonremovable carrier is exactly recoverable from countably many projection directions, including its holes, all other projections, and its own Newton capacity. **Limit.** In (4), matching a line does not certify free physical space there. Bad projections on different lines can correspond to different points of \(K\). Inferring that their inverse-projection intersection is contained in an arbitrary nonconvex \(K\) would require additional information such as the global thin-carrier hypothesis in (5).

## 5. Interior site in an asymmetric one-wave configuration

Place positive point strengths in ratios \(1,2,3,5,7\) at \(p_0=0,p_1=4e_1,p_2=4e_2,p_3=4e_3,p_4=(1,1,1)\); the marked weighted configuration has trivial Euclidean stabilizer. The same physical realization theorem gives an actual soft obstacle and one incident plane wave in a prescribed direction whose real phase is a regular entire background minus the real Green potentials with those strengths times one positive common amplitude. Its singular field is single-valued off the five sites. Taking \(d=e_3\), the center \(c=(1,1,5/4)\) isolates \(p_4\) at distance \(1/4\) despite this site being strictly inside the convex hull of the other four. A different center \(c=(1/2,1/2,1/2)\) sees \(p_0,p_4\) simultaneously at \(R=\sqrt3/2\) on opposite oblique bearings. Their two local angular residue *squares* have ratio \(1:49\), independent of the unknown overall amplitude. Translation by any vector simply translates the source and centers; the incident phase may be removed by a known constant quadrature rotation. Only the exhibited real quadrature is prescribed in this example.

The scalar model test evaluates the angular weights \((1\pm\omega\cdot(1,1,1)/\sqrt3)/2\) explicitly, including the cross term between the two poles. A second test uses the full pair of dipoles \(H=(x_3,x_1)\) and the rank-two limit (2). A third checks the anisotropic integral in (3). [Numerical and exact integral checks](off-axis-singular-sphere-check.py)

For concentric sound-soft balls of different physical radii and the same prescribed incident plane wave, the **full complex** continuation has the same isolated singular carrier \(\{0\}\). The standard sphere solution has singular radial coefficient proportional to \(j_\ell(ka)/h_\ell^{(1)}(ka)\) in every sufficiently large angular degree (choose zonal axis \(d\)); it is nonzero for all sufficiently large \(\ell\). At each positive radius the series converges locally since its singular radial part decays superexponentially in \(\ell\) there, by the fixed-argument spherical Bessel asymptotics. An analytic continuation through zero would have regular radial coefficients only, contradicted by any of the nonzero singular coefficients. Thus the singular distance functions and the unweighted bad-line sets of the full field do not determine even the radius of this family. Its full far columns can still distinguish these balls.

**What worked.** A center near an interior charge detects geometry invisible to a supporting plane, and a tied first contact gives separate residues in an actual measured physical quadrature. **Limit.** Neither the shadow sets nor their carrier capacity generally equal the physical solid's projections or capacity. No conclusion about a universal inability to recover these from the complete complex column follows from the sphere comparison.

## 6. Exact minimal continuation capacity and a uniform physical rolling-radius gap

Take an actual sound-hard or sound-soft triaxial ellipsoid with simple shortest semiaxis, arbitrary center and prescribed \(k>0,d\). With all three semiaxes distinct and all components of \(d\) nonzero in its principal frame, no nonidentity isometry preserves both this configuration and the incident direction. The one-wave focal theorem recovers its planar elliptic focal disk \(P\), of semiaxes \(a\ge b>0\). The same proof gives a single-valued continuation off \(P\) and nontrivial exchange of germs on crossing its interior transversely once. For every \(e\) transverse to that plane the marked offset set in §4 therefore equals \(\pi_e P\). A line outside that projection misses the disk. A line through a relative interior point crosses once and has the wrong terminal germ. Rim cases follow by closedness of the marked offsets. In particular the orthogonal bad-line shadow is the entire focal disk, with positive area. These statements concern the actual complex datum, for arbitrarily large \(k\). [Physical radial cover and nontrivial monodromy](focal-disk-from-data.md)

Call a compact set \(T\) a continuation carrier if the germ near infinity is single-valued throughout the unbounded component of \(\mathbb R^3\setminus T\). The line test (4) applies equally to any such \(T\), since a whole line that misses \(T\) belongs to this unbounded component. The minimum of the capacities of **all** compact carriers is exactly
\[
 C=\operatorname{cap}_3(P)
   =\frac{2}{\displaystyle\int_0^\infty
      \frac{dt}{\sqrt{t(t+a^2)(t+b^2)}}}
   =\frac{a}{\mathsf K(\sqrt{1-b^2/a^2})},  \tag{6}
\]
where \(\mathsf K(m)=\int_0^{\pi/2}(1-m^2\sin^2 u)^{-1/2}du\) uses the modulus convention. Indeed \(P\) is a carrier and every carrier projects over \(P\) in its normal direction. For \(b=a\) the value is \(2a/\pi\).

For the energy and measure in (6), flatten the ordinary ellipsoids with semiaxes \(a,b,\epsilon\). Their equilibrium potential on confocal coordinate \(t\), defined by \(\sum x_j^2/(a_j^2+t)=1\), is \(u(t)=I(t)/I(0)\), where \(I(t)=\int_t^\infty \prod_j(a_j^2+s)^{-1/2}ds\). Direct differentiation of the confocal coordinate verifies \(\Delta u=0\); its trace is one and its far coefficient is \(2/I(0)\). On the ellipsoid \(x=A\omega,\ A=\operatorname{diag}(a,b,\epsilon)\), one has \(|\nabla t|=2/|A^{-T}\omega|\) and \(dS=(\det A)|A^{-T}\omega|\,d\omega\). Hence normalized equilibrium measure is the pushforward of uniform unit-sphere probability. On decreasing compact ellipsoids the capacities converge to that of their intersection: take weak limits of equilibrium probabilities, use lower semicontinuity of the energy and monotonicity of capacity. The limit probability on \(P\) has density
\[
 d\mu(u,v)=\frac{du\,dv}{2\pi ab\sqrt{1-u^2/a^2-v^2/b^2}} .
\]
This proves the integral in (6); substitution \(t=b^2\cot^2 u\) gives the elliptic integral. In particular \(\mu\) has support the whole closed disk.

In fact the minimizing carriers are precisely the compact sets containing \(P\) and differing from \(P\) by a set of zero Newton capacity. Here is the equality argument. Lift \(\mu\) as in §4 to any minimizing carrier. Equality of energies forces its selected heights over \(P\) to be constant \(\mu\)-almost everywhere (any unequal pair strictly increases its spatial distance). Thus the carrier contains a translated parallel disk \(D=P+hn\), since \(\mu\) has full support and the carrier is closed. Any compact added subset at positive distance from \(D\) has zero capacity: otherwise its finite-energy probability mixed in a small proportion with the disk equilibrium probability lowers the energy strictly. Indeed the equilibrium potential of the disk equals its equilibrium energy on the disk, is harmonic on its connected complement, and strictly decreases below that energy there by the strong maximum principle. By countable subadditivity of polar sets, the whole carrier outside \(D\) is polar. This step also follows directly from the energy definition: a finite-energy measure cannot charge any of the zero-capacity compact pieces at distances at least \(1/j\).

If \(h\ne0\), project onto a plane normal to an oblique \(e\), neither tangent nor perpendicular to \(P\). The full shadow \(\pi_eP\) has positive-area difference from \(\pi_eD\), an equal ellipse translated by a nonzero vector. The polar supplement of the carrier has polar projection, by the compact fiber lifting in §4 applied to each separated compact piece. It cannot cover that difference. Thus \(h=0\). Conversely adding a polar set to \(P\) preserves its capacity, and preserves the continuation by restriction. No three-dimensional solid with interior achieves (6). A sequence of physical confocal ellipsoids flattening to \(P\) shares these projected shadows and has physical capacities decreasing to \(C\); this sharpness concerns the shadow constraint, and does not assert equality of their complete columns.

There is a quantitative gap for a rival with a geometric interior scale. Let a compatible closed solid \(T\) lie in a ball of radius \(L\), and let \(E\subseteq S_e\) be any positive-capacity compact planar set, with equilibrium probability \(\mu_E\). Write \(w(y)\) for the distance between the extreme heights in the fibers of \(T\) over \(y\in E\). Without a curvature assumption,
\[
 \frac1{\operatorname{cap}_3(E)}
 -\frac1{\operatorname{cap}_3(T)}
 \ \ge\ \frac{1}{32L^3}\int_E w(y)^2\,d\mu_E(y).                \tag{7}
\]
Lift the probability by choosing the maximal or minimal height with equal weights at each \(y\). For two independent lifts \((y,H),(y',H')\), their planar distance \(q\) and spatial distance \(Q\) satisfy
\[
 1/q-1/Q=(H-H')^2/[qQ(q+Q)]\ \ge (H-H')^2/(16L^3).
\]
The diagonal \(y=y'\) has zero product probability. Integrating and minimizing the left lift energy gives a deficit at least \(\operatorname{Var}(H)/(8L^3)\); conditional variance contributes \(\int w(y)^2\,d\mu_E/4\). This proves (7). The probabilistic notation here only abbreviates a product-measure integral in a deterministic inequality.

Specifically, for the focal disk take \(E=P\) and \(e\) its normal. Suppose \(T\) has an interior tangent ball of radius \(\rho\) at every wall point, as for a two-sided reach bound. Set \(r=\min(\rho,b/2)\). A top point of \(T\) on the normal fiber over the center of \(P\) is on its wall. Its interior tangent ball of radius \(r\) has projected center at horizontal distance at most \(r\) from the center of \(P\). The middle projected disk of radius \(r/2\) lies in \(P\), and every fiber in that subdisk has width at least \(\sqrt3 r\). Since \(d\mu/du\,dv\ge1/(2\pi ab)\), this subdisk has mass at least \(r^2/(8ab)\). Combining with (7),
\[
 \boxed{\displaystyle
 \frac1C-\frac1{\operatorname{cap}_3(T)}
 \ \ge\ \frac{3r^4}{256abL^3}.}                                \tag{8}
\]
Neither the label of the rival nor an inverse uniqueness premise enters. The effective class constraints here are the one-wave datum, an enclosing ball and an interior rolling radius.

**What worked.** A measured positive-area shadow in a physical asymmetric configuration determines the exact minimum continuation capacity and its minimizer up to polar additions. Retaining the height dependence in the projection energy gives a nonzero deterministic gap for every physically sized competitor in (8). **Limit.** A generic measured shadow need not identify its minimizing carrier. Without an interior scale the confocal examples show that a uniform gap above the disk capacity cannot follow from these shadows alone.
