# How accurately must a prolate Born coating preserve its angular mode?

Fix one traveling incident plane, one real \(k>0\), two confocal prolate soft walls with outer coordinate \(a\) and inner coordinate \(b<a\), and one excited **real** normalized angular spheroidal mode \(\phi\). Use the angular Hilbert-space measure of separation. Let \(g_b\) be the native total trace on the outer wall in the presence of the inner obstacle, and \(M_b\) the outgoing layer trace for the coordinate-derivative jump. Let \(Q=1+p\) be multiplication by a real function, representing the physical coating \(Q/h_r\) on the outer wall. Write \(F_{K,j}\) for the native far-field coefficient and \(b_n(b;Q)\) for coefficient \(n\ge1\) of the model with variable coupling \(tQ/h_r\).

The native trace and layer are separated *at zero coupling* for every \(Q\). With the same fixed calibrations as in the [ideal circular-channel theorem](confocal-two-born-coefficients-and-stability.md),
\[
 M_b\phi=z_b\phi,\quad (g_b)_j=\eta z_b,\quad
 F_{D,j}-F_{K,j}=\beta z_b,\quad
 \Im z_b=|z_b|^2/L,\qquad L=p_{\rm rad}(a)|O(a)|^2>0.
\]
Here \(\eta,\beta\ne0\) are independent of \(b\), and the far readout on an arbitrary coordinate-jump source is \(-(\beta/\eta)z_b\) times its \(j\)-th angular coefficient, with sign according to the layer convention. This follows from the same diagonal radial matching as for \(\phi\). Consequently, with \([v]_j=\int\phi v\), the coefficients have the exact form
\[
 b_n(b;Q)=(-1)^{n-1}\frac{\beta}{\eta}\,z_b
                   [Q(M_bQ)^{n-1}g_b]_j.                         \tag{1}
\]
The ordinary far field is the zeroth coefficient. The additional Taylor coefficients are available if one solves or varies the coating model. Seeing a single native column by itself supplies none of its model derivatives without further geometry. Conversely, if one supplies the native scalar \(F_{K,j}\) and the known outer model, subtracting already gives the endpoint sought here. The results below concern recovery from **positive-order coefficients only** at a prescribed scalar receiver.

## A sharp uniform accuracy bound for the first coefficient

Suppose \(\|p\|_\infty\le\epsilon\), and \(\|g_b\|_2\le G\) over the specified family. Every compact interval of smooth confocal inner radii strictly between the degeneracy and the outer wall has such a finite \(G\) by continuous dependence of the physical outgoing problem. A supplied native trace or an independently validated family forward bound can furnish the numerical \(G\). The normalized first observation \(y=b_1/\beta\) satisfies
\[
     y=z^2+ze,\qquad |e|\le E=\epsilon G/|\eta|.
\]
For two possible endpoints \(z,w\), let \(s=|z-w|,\ t=|z+w|\), and let \(\nu\) bound the difference of their exact normalized observations. The circle gives \(t\ge\Im(z+w)\ge s^2/(2L)\); the observation gives \(st\le\nu+E(s+t)\), using \(|z|+|w|\le s+t\). If \(s>2E\), then \(s^3/(4L)\le\nu+Es\). Hence
\[
 |z-w|\le\max\{\,2E,\sqrt{8LE},(8L\nu)^{1/3}\,\}.             \tag{2}
\]
For a noisy scalar \(\widetilde y\) with absolute error \(\sigma\), retain on the known circle the compact set \(|\widetilde y-z^2|\le E|z|+\sigma\). It contains the true endpoint. Its diameter obeys (2) with \(\nu=2\sigma\); multiply by \(|\beta|\) for far-field units. Away from silence, a lower bound \(|z|,|w|\ge\rho>0\) gives \(t\ge2\rho^2/L\) and \(s\le L(\nu+2LE)/(2\rho^2)\), since \(|z|,|w|\le L\).

### Exact inversion for one known imperfect coating away from silence

Keep \(p\) fixed and known. Choose a compact interval of inner radii \(I\) entirely between consecutive silences, or any interval on which \(\rho=\min_I|z_b|>0\) and the outgoing phase \(\theta(b)=\arg O(b)\) has increment \(0<\Delta<\pi\). Its Wronskian gives \(\theta'>0\). The circle formula gives
\[
 |z_b-z_c|=L|\sin(\theta(b)-\theta(c))|\ge\mu |b-c|,
 \qquad \mu=L(\sin\Delta/\Delta)\min_I\theta'>0 .
\]
Write \(G_1=\sup_I\|\partial_b g_b\|_2\), finite by smooth dependence on the confocal inner boundary. Subtract the same-coating first signals and use Cauchy–Schwarz for both terms in \(z_b[p g_b]_j-z_c[p g_c]_j\). This gives the directly checkable bound
\[
 |y_b-y_c|\ \ge\
 \left[\frac{2\rho^2}{L}-\frac{\epsilon}{|\eta|}
                     \left(G+\frac{LG_1}{\mu}\right)\right]|z_b-z_c|.
\]
If the bracket is positive, the complex scalar forward curve is injective on \(I\), with a Lipschitz inverse for both the endpoint and radius. For known \(p\), minimizing the scalar residual on \(I\) recovers the exact radius at zero noise and bounds its endpoint error by twice the noise divided by this bracket, in normalized units. This positive criterion needs no derivatives of the coating and applies at arbitrary \(k\). The bounds \(G,G_1\) concern the separate confocal native forward models.

## Exact ambiguity at every silent prolate mode

Suppose \(b_*\) is an interior silent radius, \(z_{b_*}=0\). The Wronskian of the radial regular and outgoing waves gives \(z'_{b_*}\ne0\). For every sufficiently small \(h>0\), there is a **single common, calibrated, smooth positive** multiplier \(Q_h=1+p_h\) such that for \(b_\pm=b_*\pm h\),
\[
    b_1(b_+;Q_h)=b_1(b_-;Q_h),\qquad
    \|p_h\|_\infty=O(h^2),\qquad
    |F_{K_+,j}-F_{K_-,j}|=2|\beta z'_{b_*}|h+O(h^3).           \tag{3}
\]
The perturbation may have support in **any prescribed open patch** of the outer wall. Its angular average can simultaneously be fixed at zero. Thus the square-root dependence on the coating tolerance in (2) is sharp even for an exactly specified common positive coating, across an interior silent radius. Distinct small \(h\) may require different \(Q_h\).

To see the control rank, write \(g_*=g_{b_*}\). It cannot have constant complex phase everywhere on the outer spheroid. Otherwise some real quadrature \(v=\Re(cU_{K_*})\) would vanish on both walls. On the finite confocal shell such a quadrature is either identically zero or a Dirichlet eigenfunction. Only finitely many angular indices occur in that eigenspace: separation makes the orthogonal angular projections invariant, and each nonzero mode gives an independent eigenfunction of the bounded Dirichlet problem at \(k^2\). Extend the resulting finite real radial sum into \(r>a\) using the regular radial equations, agreeing with the physical quadrature by continuation. Each fixed-index real radial solution is \(O(1/r)\) at spatial infinity, whereas \(\Re(ce^{ikd\cdot x})\) does not decay there. This proves the contradiction, including the zero-shell case.

The outer trace \(g_*\) is analytic on the entire spheroid (the outer surface is in the inner obstacle's free exterior). Thus the real-linear map \(p\mapsto[p g_*]_j\) has full real rank two on smooth real tests in every open patch. Indeed a real annihilator gives \(\Re(c\phi g_*)=0\) on an open patch and then globally. The real analytic \(\phi\) has dense nonzero set. With zero-mean tests an annihilator instead gives a real constant on that patch, hence everywhere. Its angular average is zero since \([g_*]_j=\eta z_{b_*}=0\), so this also contradicts the preceding argument.

The same conclusion holds for the usual complex azimuthal mode \(S(\eta)e^{im\varphi}\) with real meridian factor \(S\), using \([g]_j=\int\bar\phi g\) throughout. For \(m\ne0\), choose the incidence meridian at \(\varphi=0\). The native reflection symmetry gives \(g_*(\eta,\varphi)=g_*(\eta,-\varphi)\). If \(\bar\phi g_*\) were contained in a fixed real line in the complex plane, its values at reflected nonzero points would have real quotient \(e^{-2im\varphi}\) on an open set, which is impossible. Patch restriction and zero-mean tests work as before. The case \(m=0\) was covered above.

Two calibrated positive coating settings \(1+p\) and \(1-p\), with the same incident plane, exactly restore the ideal first coefficient by taking their arithmetic mean in (1). This requires two modeled first coefficients from two different spatial profiles. Scaling one fixed imperfect profile gives only its original first coefficient times the known scale.

For fixed real controls \(p_1,p_2\) witnessing the rank, substitute \(Q=1+t_1p_1+t_2p_2\) in (1). The difference of first coefficients at \(b_\pm\), divided by \(2h\beta/\eta\), has constant term \(O(h^2)\). Its real two-column control matrix converges to the columns \(z'_{b_*}[p_i g_*]_j\). Solve the two real linear equations; \(t_i=O(h^2)\) and positivity hold. For an alternative unlocalized one-sided example multiply all of \(Q_h\) by a constant \(1+Ch^2\) so \(Q_h\ge1\); exact first-coefficient equality is preserved by homogeneity.

### One fixed profile can restore uniqueness or create a true crossing

Choose a **single** real profile \(p\) once, and write \(Q_\epsilon=1+\epsilon p\), \(\epsilon>0\). Near a simple silence, \(x=\Re z_b\) is a real analytic radius coordinate, since \(z'_{b_*}\) is nonzero and real. Parametrize the physical circle by
\[
 z(x)=x+i v(x),\qquad
 v(x)=(L-\sqrt{L^2-4x^2})/2=x^2/L+O(x^4).
\]
Set \(e(x)=[p g_{b(x)}]_j/\eta\) and \(e_0=e(0)\). The sign of the single real model number \(\Im e_0\) determines the following alternatives.

* If \(\Im e_0>0\), one fixed neighborhood of the silent radius has an injective first-coefficient curve for every sufficiently small \(\epsilon>0\). Indeed \(\Im (z^2)'=2v+2xv'\ge0\), while \(\Im (z e)'\ge\Im e_0/2>0\) throughout a sufficiently short fixed interval. Hence \(x\mapsto\Im y(x)\) increases with slope at least \(\epsilon\Im e_0/2\). This gives explicit local Lipschitz conditioning for the endpoint, with a further bounded factor \(\sup|z'(x)|\). Even one real quadrature of the calibrated first coefficient suffices on this interval.
* If \(\Im e_0<0\), for every sufficiently small \(\epsilon>0\) the same profile produces two distinct radii in that neighborhood with **exactly equal complex first coefficients**. Define \(H(m,u,\epsilon)=(y(m+t)-y(m-t))/(2t)\), \(u=t^2\), extending by the even convergent Taylor series to real \(u\) of either sign. At zero, \(H=0\), and its two real derivatives in \((m,u)\) are \(2\) and \(2i/L\), from \(z^2=x^2+2i x^3/L+O(x^4)\). The real implicit function theorem gives the unique nearby zero
\[
 m=-\epsilon\Re e_0/2+O(\epsilon^2),\qquad
 u=-\epsilon L\,\Im e_0/2+O(\epsilon^2)>0.
\]
The two inputs \(x_\pm=m\pm\sqrt u\) have endpoint separation \(|z(x_+)-z(x_-)|/\sqrt\epsilon\to\sqrt{-2L\Im e_0}\). This proves sharp square-root ambiguity with a prechosen profile, without fitting a spatial multiplier separately for each pair.

The patch rank theorem supplies one profile with \(\Im e_0\ne0\) on any requested open wall patch, even at fixed mean. Replacing \(p\) by \(-p\) switches the conclusions. If \(\Im e_0=0\) the displayed first-order sign test is inconclusive. In the spherical experiment below \(p=P_1\) gives \(e_0\simeq0.3792734965-0.3792734965i\) and \(L=1\). Thus \(1+\epsilon P_1\) produces splitting asymptotic to \(0.87094603\sqrt\epsilon\), whereas \(1-\epsilon P_1\) has the monotonicity property.

For a tangential perturbation \(e_0\in\mathbb R\), the same unique real analytic solution \(H=0\) decides local self-intersections exactly by \(u(\epsilon)>0\). Its next Taylor coefficient is
\[
 u(\epsilon)=\epsilon^2\left(\frac{L e_0\Im e'(0)}2-\frac{e_0^2}{4}\right)+O(\epsilon^3).
\]
Indeed the imaginary terms to this order are \(2(3m^2+u)/L+2\epsilon m(\Im e'(0)+e_0/L)\) and \(m=-\epsilon e_0/2+O(\epsilon^2)\). If \(e_0=0\), \(m=u=0\) solves the divided-difference equation identically for every \(\epsilon\), so its local uniqueness excludes nearby pairs of distinct radii with the same first reading.

## No prescribed finite list of coefficients restores scalar exactness at a prolate silence

Fix **any** confocal prolate pair and single traveling plane with a silent active channel at \(b_*\). For every prescribed finite \(N\), **all first \(N\) model coefficients** at \(b_\pm=b_*\pm h\) can agree exactly for the same smooth positive near-ideal \(Q_h\), with the native endpoint gap in (3). The perturbation may be supported in an arbitrary fixed open outer wall patch and have zero mean. The coating, constants and allowed \(h\) may depend on \(N\).

In fact on any separated shell a sufficient rank condition is real independence on an open control patch of the \(2N\) real and imaginary functionals associated with
\[
 p\longmapsto [p M_*^{\,n-1} g_*]_j,\qquad n=1,\ldots,N.
\]
For \(Q_t=1+\sum_i t_i p_i\) divide the two physical model coefficient differences by \(2h\), extending analytically to \(h=0\). At \((0,0)\) the result is zero since the ideal \(n\)-th coefficient is proportional to \(z^{n+1}\). In its derivative in a control direction, every multiplication position except the first one in (1) carries an extra leading factor \(z\), because \(M_b\) is diagonal on the row. Thus that derivative equals a nonzero scalar times the displayed functional. Real analytic dependence of the outgoing layer and trace follows on the compact radial interval by analytic variation of the nested smooth boundary. With \(2N\) independent controls the ordinary finite-dimensional implicit function theorem gives \(t(h)=O(h^2)\), since the divided differences are even in \(h\). A common upward rescaling of \(Q_t\) preserves all equalities, by degree-\(n\) homogeneity of (1).

To verify this rank for the general prolate pair, take a real antipodal-parity angular basis \(\phi_\ell\), with the multi-index \(\ell\) including azimuthal order and multiplicities. Normalize each radial outgoing solution \(O_\ell=J_\ell+iY_\ell\) with \(J_\ell\) real and regular. Put \(T_\ell(s)=J_\ell(s)/O_\ell(s)\). Both \(T_\ell(a)\) and \(T_\ell(b_*)\) tend to zero as the angular indices leave every finite set. Indeed take the regular incident Herglotz wave with density \(\phi_\ell\) as an auxiliary calculation of a **known single-body operator**. Orthogonality in the separated plane-wave expansion gives just this mode. Its free outgoing coefficient is half its regular radial amplitude; the soft wall's scattered outgoing coefficient is minus that regular amplitude times \(T_\ell(s)\). The free outward far amplitude of this unit angular density has constant norm (the universal outgoing part of the Herglotz stationary-phase formula). Hence the scattered far-field norm is a fixed positive constant times \(|T_\ell(s)|\). The single-body far-field operator has smooth kernel on the two spheres and is compact, so these norms tend to zero along any orthonormal sequence. Equivalently one may use the directly separated scattering matrix. This auxiliary proof does not supply any additional experimental plane waves. [Separated plane and soft-wall coefficient, equations 8 and 10](https://users.umiacs.umd.edu/~ramanid/pubs/Adelman_Gumerov_Duraiswami_JASA_2014.pdf)

Now set \(m_\ell=(M_*)_\ell\) and
\[
 D_\ell=J_\ell(a)-T_\ell(b_*)O_\ell(a)
 =\frac{J_\ell(a)Y_\ell(b_*)-J_\ell(b_*)Y_\ell(a)}
             {Y_\ell(b_*)-iJ_\ell(b_*)}.
\]
The compact layer \(M_*\) has \(m_\ell\to0\): its smoothly weighted weakly singular trace gains one derivative on the outer smooth wall. Except for finitely many indices, \(D_\ell\ne0\), since each zero gives a distinct shell Dirichlet angular eigenmode at the fixed energy. Since \(T_\ell(b_*)\to0\), \(D_\ell\) has asymptotically real phase modulo sign, regardless of how small its nonzero modulus is. The exact formula \(m_\ell=i c_\ell O_\ell(a)D_\ell\) with real nonzero Wronskian factor \(c_\ell\) gives \(m_\ell\ne0\) and the same asymptotically real phase: \(T_\ell(a)\to0\) makes \(iO_\ell(a)\) asymptotically real modulo sign.

Remove the constant incident phase at the confocal center. The incident regular radial amplitude \(A_\ell\) is real on the even angular modes and purely imaginary on the odd ones, since under antipodal inversion the centered plane is its conjugate. Each parity has infinitely many active indices. Otherwise the corresponding real cosine or sine incident quadrature is a finite sum of separated regular radial waves, which decay uniformly at infinity, a contradiction. The actual trace coefficient \(g_\ell=A_\ell D_\ell\) therefore has asymptotically real phase along infinitely many active even modes, and asymptotically imaginary phase along infinitely many active odd modes.

Suppose there is a real linear dependence of the \(2N\) functionals. For real receiver \(\phi\), this says \(\Re(\phi P(M_*)g_*)=0\) on the control patch with a nonzero complex polynomial \(P\) of degree \(<N\). Analytic continuation makes it global. Indeed \(g_*\) is analytic on the outer wall. Each application of the layer preserves analytic traces there: locally solve the analytic Helmholtz Cauchy problem with zero value and the specified analytic normal derivative jump. Subtract this solution on one side of the physical layer interface. Both jumps then vanish; the resulting weak homogeneous field is analytic across the interface. Iteration proves the assertion for all the finitely many powers. Zero-mean control tests give at first a real constant; its full angular average is zero because \([M_*^qg_*]_j=m_j^q[g_*]_j=0\), including \(q=0\). Dividing by \(\phi\) on its dense nonzero set gives \(\Re(P(M_*)g_*)=0\). Thus \(\Re(P(m_\ell)g_\ell)=0\) for every \(\ell\). Let \(c_r\) be the lowest nonzero coefficient of \(P\). On high active modes, \(P(m_\ell)/m_\ell^r\to c_r\). The phase estimates imply \(\Re c_r=0\) from the even subsequence, and \(\Im c_r=0\) from the odd subsequence. This contradiction proves full rank. For a complex receiver \(S(\eta)e^{im\varphi}\), \(m\ne0\), the inner trace and all its layer iterates are invariant under incidence-meridian reflection. Apply the same reflected quotient argument as for the first coefficient: any dependence forces \(P(M_*)g_*\equiv0\). The infinitely many active nonzero \(m_\ell\to0\) contradict a nonzero polynomial. The finite controlled ambiguity follows.

### Independent spherical example with a silent ground mode

For a separated real Neumann or Robin inner wall law \(B_b\) and a Dirichlet outer endpoint, the same finite-jet rank argument applies at every selected **simple** silence. The real numerator of \(D_\ell\) becomes \(J_\ell(a)(B_bY_\ell)-(B_bJ_\ell)Y_\ell(a)\); compactness of the single-wall \(B_b\) far operator gives \((B_bJ_\ell)/(B_bO_\ell)\to0\). The possible zero eigenvalues again arise from a bounded mixed shell eigenspace. Simplicity in \(b\) must be checked for the chosen Robin family.

On spheres use the incident direction as polar axis. In the ordinary Legendre basis the native trace and layer eigenvalue at degree \(\ell\) are
\[
 g_\ell=(2\ell+1)i^\ell\big[j_\ell(a)-j_\ell(b_*)H_\ell(a)/H_\ell(b_*)\big],\qquad
 m_\ell=i a^2 H_\ell(a)\big[j_\ell(a)-j_\ell(b_*)H_\ell(a)/H_\ell(b_*)\big],
\]
where \(H_\ell=h_\ell^{(1)}\). For fixed \(0<b_*<a\), the fixed-argument large-order Bessel series give \(g_\ell/((2\ell+1)i^\ell j_\ell(a))\to1\), \(m_\ell/[a/(2\ell+1)]\to1\). Indeed \(j_\ell(x)\sim x^\ell/(2\ell+1)!!\), \(H_\ell(x)\sim-i(2\ell-1)!!/x^{\ell+1}\), and the inner-wall correction divided by \(j_\ell(a)\) is \(O((b_*/a)^{2\ell+1})\).

Any real dependence implies \(\Re(\phi\,P(M_*)g_*)=0\) for a complex polynomial \(P\) of degree \(<N\). This is globally valid even if tested on only a patch, since the angular series has factorial decay there and every power of the bounded diagonal layer preserves it. Divide by the real mode off its nodal set. The Legendre coefficients imply \(\Re(P(m_\ell)g_\ell)=0\) for every degree. If \(c_r\) is the lowest nonzero coefficient of \(P\), divide by the positive \((2\ell+1)j_\ell(a)(a/(2\ell+1))^r\). The even subsequence forces \(\Re c_r=0\), and the odd subsequence forces \(\Im c_r=0\). This contradiction proves the rank claim. For patch-supported controls of zero average the same argument applies: the annihilator is a constant, but every functional above has zero full angular average at silence upon removing \(p\).

Continue the spheres to confocal prolates of fixed outer semimajor axis \(a\), parameterizing each by its semimajor axis \(r\) (so both physical surfaces have a smooth limit as the focal half-length \(f\downarrow0\)). The axisymmetric ground angular eigenmode is simple, analytic on this chart, and excited by the fixed axial plane. The scalar real Dirichlet radial characteristic on \([b,a]\) vanishes simply with respect to \(b\) at \((1,0)\); e.g. \(\sin(a-b)=0\) with nonzero derivative in the reduced spherical equation. The implicit function theorem supplies a nearby exact silent \(b_*(f)\). Pull back the finitely many control tests; the finite rank minor stays nonzero by continuous dependence of \(M,g,\phi\) under the smooth deformation. This proves the claim for genuinely prolate shapes. Transport of zero-average controls can equivalently use subtraction of a fixed patch-supported test of integral one.

## Finite interval checks

The [Arb test](prolate_mixed_born_collision.py) uses exact spherical propagation with \(k=1,\ a=1+\pi,\ b_\pm=1\pm h,\ j=0\). The smooth polynomial \(Q=1+t_1 P_1+t_2 P_2\) is fixed by two real linear equations. For \(h=.04,.02,.01,.005,.001\) the script bounds \(|t_1|+|t_2|<3.44 h^2\), checks its determinant excludes zero and \(|z_+-z_-|>1.99 h\), and encloses the coefficient residual below \(10^{-65}\). Equality follows exactly from the two real equations, independently of their rounded evaluation. For instance at \(h=.001\) this changes the ideal multiplier by at most \(3.44\,10^{-6}\) and leaves a channel-parameter gap greater than \(0.00199999\). The controls \(P_1,\ldots,P_{2N}\) separately pass the required rigorous rank check for \(N=1,2,3,4\), with determinants approximately \(0.0333715,\ 0.00091793,\ 5.7176\,10^{-8},\ -2.6733\,10^{-14}\).

**What worked.** A single imperfect first coefficient still gives a quantitatively shrinking endpoint set even across silence. The losses \(\epsilon^{1/2}\) from coating error and \(\sigma^{1/3}\) from noise are both sharp uniformly. **What failed.** Exact scalar recovery by any prescribed finite jet order fails on the above jointly constructed positive coatings. This does not produce identical full native columns, identify two obstacles using a single model independent of the chosen pair at every scale, or obstruct infinite-jet summation. It is an obstruction for a selected angular receiver with no zeroth-order input.
