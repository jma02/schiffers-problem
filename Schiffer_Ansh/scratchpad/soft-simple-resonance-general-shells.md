# Two-aperture shells at every simple Dirichlet resonance of a smooth reference

Let \(O\subset\mathbb R^n,\ n\ge2\), be bounded, connected, with smooth connected boundary \(\Gamma\) and connected exterior. Fix one traveling plane, and suppose the closed obstacle's native nonzero component reaching infinity has full exterior measure. Suppose **\(k^2\) is a simple Dirichlet eigenvalue of \(O\)**. There exist two distinct points of the wall such that, after cutting sufficiently small comparable round apertures there and taking sufficiently thin admissible soft solid thickenings, the resulting solid is identifiable against *every* admissible sound-soft rival by this one column. More generally the smoothly edged apertures may be different shapes if each contains and is contained in concentric surface disks at uniformly comparable radii. The uniform quantifiers, thickening inclusions and planar possibly two-component topology are those of [the nonresonant smooth-reference theorem](soft-two-aperture-general-shells.md). Thickness is chosen after aperture size.

## Experiment 1. A two-source field at the sealed spectral pole

Let \(\varphi\) be a real normalized generator of the eigenspace, \(h=\partial_\nu\varphi\), \(q=\partial_\nu U_0\) the complex physical closed conormal. Choose two sites \(p_j\) as specified in Experiment 2. In particular \(h_j=h(p_j)\ne0\) and \(q_1=q(p_1),q_2=q(p_2)\) are real-linearly independent.

Let \(G^r\) be the real reduced Dirichlet Green kernel of \(-\Delta-k^2\) with the eigenspace removed, and \(P^r(x,p)=-\partial_{\nu_p}G^r(x,p)\). For compatible boundary data \(\int_\Gamma h g=0\), \(P^rg=\int P^r(x,p)g(p)dS_p\) is the orthogonal interior solution with trace \(g\), by Green's identity. The general solution is \(A_\epsilon\varphi+P^rg\). The smooth interior kernels and their derivatives on any interior compact set follow by ordinary separated elliptic regularity. To see the bounded remainder in its Dirichlet-to-Neumann map, write \(H g\) for the fixed harmonic extension, \(\Pi_\varphi\) for the interior orthogonal eigenspace projector, \(R^r=(-\Delta_D-k^2)^{-1}(1-\Pi_\varphi)\) for the bounded reduced inverse. A regular extension to all traces is \(Hg-\Pi_\varphi H g+k^2 R^r H g\). It agrees on compatible data. The harmonic lift maps \(L^2(\Gamma)\) to \(L^2(O)\) by transposition (the zero-Dirichlet inverse has a bounded normal trace from \(L^2(O)\) to \(L^2(\Gamma)\)). The correction has bounded \(H^2(O)\) norm from \(L^2(\Gamma)\), hence bounded \(L^2\) conormal. Thus the regular interior map minus the ordinary static interior map is \(L^2\)-bounded.

Denote the difference of this regular interior and the outgoing exterior Dirichlet-to-Neumann maps by \(L_k\). Its difference from the positive reference of order one in the nonresonant proof has order at most zero in the stated \(L^2\) sense. With restriction and zero extension on both aperture traces implicit, \(T_k\) denotes the inverse of the compressed \(L_k\). The cap Sobolev estimates, the separated reference cross-kernel and its single-cap solutions \(t_j\) give, for every fixed smooth complex boundary field \(w\),
\[
 T_k w=\sum_j w(p_j)t_j+e,\quad
 \|e\|_1\le C_w\epsilon^{n+1},\quad
 M_j:=\int t_j\asymp\epsilon^n,\quad \|t_j\|_1\le C\epsilon^n.
\]
This includes dimension two by the exterior-interval fractional energy bound. The same estimate holds uniformly over a bounded linear span of fixed smooth fields with bounded coefficients. In particular
\[
   \int h\,T_kw=\sum M_j h_j w(p_j)+O_w(\epsilon^{n+1}).
\]

The transmission conditions are \(L_k g+A_\epsilon h=q,\ \int h g=0\). Thus
\[
 A_\epsilon=\frac{\int h\,T_kq}{\int h\,T_k h},\qquad
          g=T_k(q-A_\epsilon h).
\]
The denominator has leading positive real part \(\sum M_jh_j^2\); it is nonzero for all sufficiently small openings. Pass to any subsequence on which \(M_2/M_1\to\lambda\in(0,\infty)\). Define
\[
 D=h_1^2+\lambda h_2^2,\qquad
 A=\frac{h_1q_1+\lambda h_2q_2}{D},\qquad
 c=\frac{\lambda(h_2q_1-h_1q_2)}D .
\]
Then \(A_\epsilon\to A\ne0\), and \(M_1^{-1}P^r g\to cW\) locally with all derivatives, where
\[
           W(x)=h_2P^r(x,p_1)-h_1P^r(x,p_2)
\]
is real. Indeed the two limiting mass weights for \(g/M_1\) are \(q_1-Ah_1=c h_2\) and \(\lambda(q_2-Ah_2)=-c h_1\). The reduced source in this combination satisfies the same exact real compatibility condition as \(g\). The real \(2\times2\) transformation \((q_1,q_2)\mapsto(A,c)\) has determinant \(-\lambda/D\ne0\). Hence \(\Im(c/A)\ne0\). Divide the physical interior total by the **actual** \(A_\epsilon\). Its real part tends to \(\varphi\); its imaginary part divided by \(M_1\) tends to \(\Im(c/A)W\). This order of operations removes the resonant contribution from the second quadrature exactly, with no assumed rate of convergence of \(M_2/M_1\).

The exterior equals the closed sphere-independent reference field \(U_0\) plus its usual outgoing Poisson lift of \(g\). The estimates bound \(g\) in \(H^{1/2}\) by \(O(\epsilon^{n/2})\), and \(A_\epsilon\) is bounded. The fixed-screen Mosco argument and diagonal thickness then preserve both interior limits for the admissible thickened solids. It suffices to choose errors \(o(M_1|A_\epsilon|)\) on the compact interior exhaustion. Compactness in \(\lambda\) and the uniformly nonsingular two-source coefficient guarantee a single sufficiently-small-thickness choice for each aperture pair.

**Experiment outcome.** The scalar compatibility equation changes the two leading monopole coefficients into a real conormal-orthogonal combination. Real independence of the actual measured \(q_1,q_2\) prevents the resonant coefficient and this new coefficient from having the same phase.

## Experiment 2. Choose the sources on the nodal strata of the sealed mode

The nonzero loci of \(h\) and \(q\) are open dense by boundary Cauchy uniqueness. Choose \(p_1\) there. Let \(x_j\) be one point on each connected component of the regular interior zero hypersurface of \(\varphi\). Such components are at most countable. For each \(x_j\) the function of \(p\)
\[
          h(p)P^r(x_j,p_1)-h_1P^r(x_j,p)
\]
has a zero set with empty interior on \(\Gamma\). Otherwise \(P^r(x_j,p)=c_jh(p)\) on an open wall patch. In the boundary variable the reduced Green kernel satisfies
\[
 (-\Delta-k^2)G^r(x_j,\cdot)=\delta_{x_j}-\varphi(x_j)\varphi
                              =\delta_{x_j},\qquad G^r|_\Gamma=0 .
\]
Then \(G^r(x_j,\cdot)+c_j\varphi\) has both Cauchy traces zero on that patch. Zero extension and unique continuation in the connected punctured cavity contradict its pole at \(x_j\). This use of \(\varphi(x_j)=0\) is necessary: away from its nodal set the reduced Green function has a smooth, nonzero right-hand side in the punctured interior.

The open set \(\Im(\overline{q_1}q(p))\ne0\) is nonempty by Cauchy uniqueness for closed reference scattering, and intersects \(h(p)\ne0\). In this open set select \(p_2\) passing every countably many preceding nonzero tests, for instance by nested closed coordinate disks with shrinking radii. This deterministic selection uses no extra illumination. Then \(W\) is not identically zero on any connected regular nodal component of \(\varphi\). The critical zero set of \(\varphi\) has dimension at most \(n-2\) by analytic stratification and Cauchy uniqueness. Real-analytic continuation along each regular nodal component shows that \(\{\varphi=W=0\}\) also has local dimension at most \(n-2\). The fact that \(W\) is an analytic interior Helmholtz field follows already from the compatibility combination of its sources. The joint zero set is locally \(H^1\)-polar and its complement is path connected.

If there are no interior nodal points of \(\varphi\), the source selection only needs \(h_j\ne0\) and independent \(q_j\). Nodal multiplicity poses no additional condition.

## Experiment 3. Recovering the solid from the fixed traveling wave

The exterior accessible sea gives vanishing exterior volume of any bounded true-side discrepancy \(\Omega_\epsilon\) along an equal-data sequence. Its native Dirichlet eigenfunctions imply a positive Faber–Krahn volume. As in the [two-aperture audit](soft-two-aperture-audit.md), fix a persistent point in the interior joint-nonzero set. Compact nonzero paths then put every compact subset of that joint-nonzero set inside the chosen discrepancy eventually. Choose two real \(L^2(\Omega_\epsilon)\)-orthonormal functions in the native real/imaginary eigenspace. Both zero extensions have squared gradient norm \(k^2\). They converge along a subsequence strongly in \(L^2\) and weakly in \(H^1\) on the uniform enclosure. Uniform Sobolev integrability places both limits in \(H^1_0(O)\). Testing on compact patches and removing the polar set make the two orthonormal limits Dirichlet eigenfunctions at \(k^2\), contradicting simplicity. The opposite-side discrepancy of a strictly contained rival cannot fit in the true thickness by its positive volume cost.

**Experiment outcome.** The pole may have any simple eigenfunction with any number of nodal domains. Boundary selection is performed only at its regular nodal components, precisely where the reduced resolvent loses its interior forcing. This completes all simple resonance frequencies for every fixed reference satisfying the exterior-access assumption. The argument does not handle a sealed eigenspace of dimension two or more.

## Experiment 4. One anisotropic aperture suffices even at the pole

The same conclusion holds with just one suitably oriented small elliptical aperture, giving a connected thin solid also in two dimensions. The orientation construction and flat covariance limits used here originate in the [single smooth-chamber aperture calculation](nonresonant-single-aperture-general-chambers.md). The selection of centers is simpler at a simple resonance because the first limiting spatial mode \(\varphi\) is independent of the aperture position.

On an open wall patch with \(h\ne0\), put \(Q=q/h\). For each of the fixed points \(x_j\) in Experiment 2, \(p\mapsto P^r(x_j,p)/h(p)\) cannot be constant on any open subpatch by the reduced-Green argument there. Thus its tangential gradient is nonzero on an open dense subset. Also \(q\ne0\) and \(\beta=\Im(\nabla q/q)=\Im(\nabla Q/Q)\ne0\) hold together on an open dense subset by physical Cauchy uniqueness. Select \(p\) in the intersection of these countably many open dense conditions, and let \(\alpha_j=\nabla_p(P^r(x_j,p)/h(p))\ne0\). If the nodal set of \(\varphi\) is empty, no \(\alpha_j\) checks are needed.

Take local orthonormal tangent coordinates \(\xi\), surface dimension \(s=n-1\), and an aperture \(\epsilon{\cal E}\) centered at this fixed \(p\). Since \(h\) is real and nonzero in the chart, write
\[
    w=hg,\qquad \widetilde L=h^{-1}L_k h^{-1},\qquad
    \widetilde L w+A_\epsilon=Q,\qquad \int w=0.
\]
Only the compression to the aperture is used, so \(h^{-1}\) can be smoothly continued as a multiplier on a neighborhood before quantizing. The real symmetric part of \(\widetilde L\) has positive elliptic principal symbol \(2|\eta|_g/h^2\). Its imaginary part \(W_0\) has a smooth real kernel: the regular interior map can be chosen real symmetric from the reduced Green kernel and the difference of outgoing and incoming exterior maps is smoothing. For the interior the real regular extension in Experiment 1 is the reduced spectral finite part: integration against \(G^r\) gives the same boundary kernel and the bilinear Green formula shows symmetry (its residual forcing is an eigenfunction while its range is orthogonal to that eigenfunction). Denote the inverse of the compressed real part by \(S\). It has \(L^2\) norm \(O(\epsilon)\) by the supported energy. The compressed complex inverse \(\widetilde T\) has the same bound and differs from \(S\) by \(O(\epsilon^2)\). Its mass \(\int\widetilde T1\) has leading positive real part \(\mu=\int S1\asymp\epsilon^{s+1}\). Indeed the inverse difference costs \(O(\epsilon^{s+2})\); the upper and lower scaling for \(\mu\) uses the same rescaled positive test and supported norm as in Experiment 1.

The scalar compatibility condition gives \(A_\epsilon=\int\widetilde TQ/\int\widetilde T1=Q(p)+O(\epsilon)\ne0\). Consequently \(\|w\|_2=O(\epsilon^{s/2+2})\), \(\|w\|_1=O(\epsilon^{s+2})\), and \(\|W_0 w\|_\infty=O(\epsilon^{s+2})\). Define real finite-aperture moments \(b_i=\int S\xi_i,\ C_{ij}=\int\xi_i S\xi_j\); they are \(O(\epsilon\mu)\), \(O(\epsilon^2\mu)\), respectively. Write \(l=\nabla Q(p)/A_\epsilon\), \(c_0=Q(p)/A_\epsilon-1\). The exact equation and Taylor expansion give
\[
       w/A_\epsilon=S(c_0+l\cdot\xi+O(\epsilon^2)).
\]
Here the smooth imaginary-operator error is included in the uniform remainder. Since \(\int w=0\), \(c_0=-b\cdot l/\mu+O(\epsilon^2)\). Taking the first moment and eliminating \(c_0\) gives
\[
  \int \xi\,w/A_\epsilon=(C-bb^\top/\mu)l+O(\epsilon^3\mu).
\]
Moreover \(\Im l=\beta+O(\epsilon)\).

The matrix \(\epsilon^{-2}(C/\mu-bb^\top/\mu^2)\) tends to the real covariance \({\cal C}_{\cal E}\) of the inverse of \(2|D|\) compressed to the fixed ellipsoid \({\cal E}\) in \(\mathbb R^s\). The constant \(h(p)^{-2}\) in the frozen symbol cancels in the normalized moments. In any surface dimension the proof works on half-densities: the order-one symbol difference from the frozen coefficient is a sum of \(\xi_i\) times bounded order-one symbols plus an order-zero remainder. For supported \(v\), \(\|\xi_i v\|_{H^{1/2}}\le C\epsilon\|v\|_{H^{1/2}}\) by the localized multiplier difference estimate and the supported Poincaré bound. In its squared Gagliardo seminorm the multiplier variation costs \(C\epsilon\|v\|_2^2\) since the radial integral is bounded by \(\int_0^\infty\min(r,\epsilon)^2r^{-2}dr\). Symmetric compressed forms thus differ by \(O(\epsilon)\) in relative norm. Scaling by \(\epsilon^{s-1}\) now gives relative energy convergence and convergence of their inverses; density factors in the loads tend uniformly to the frozen ones. In surface dimension one the exterior-interval fractional energy lower bound gives the same conclusion.

By compatibility, the constant in the source-coordinate Taylor expansion of \(P^r(x,p)/h(p)\) paired with \(w/A_\epsilon\) vanishes. Its quadratic remainder is \(O(\epsilon^2)\|w/A_\epsilon\|_1=O(\epsilon^{s+4})\) on compact interior test sets, including spatial derivatives. The two limiting profiles are therefore
\[
    \Re(U_\epsilon/A_\epsilon)\longrightarrow\varphi,\qquad
    (\mu\epsilon^2)^{-1}\Im(U_\epsilon/A_\epsilon)\longrightarrow
                  v\cdot\nabla_p(P^r(x,p)/h(p)),\qquad v={\cal C}_{\cal E}\beta .
\]
The second field is real analytic in the interior: it is the compact limit of real Helmholtz fields; equivalently differentiation after division by \(h\) cancels the nonhomogeneous eigenmode forcing.

For \(s=1\) the covariance is a positive scalar, so \(\alpha_j\cdot v\ne0\) automatically. For \(s\ge2\) take a fixed ellipsoid with one short semiaxis \(\delta\) and the other \(s-1\) semiaxes one. Its covariance has one short-axis eigenvalue at most \(\delta^2\): the flat inverse preserves the pointwise order and \(|\xi_{\rm short}|\le\delta\). Each long-axis eigenvalue is bounded below independently of sufficiently small \(\delta\). The strip-supported Poincaré bound gives \(\mu_{\rm flat}\le C\delta^2\). A smooth test in a scaled product subbox where the chosen long coordinate stays positive has pairing of order \(\delta\) with that coordinate and half-order energy bounded by \(\|v\|_2\|\nabla v\|_2=O(1)\). Its variational moment is at least \(c\delta^2\). The strip estimate in dimension \(s\) follows from integrating the difference energy in a fixed angular sector to the complement at distances of order \(\delta\). Fix a \(\delta>0\) making the two distinct covariance eigenvalues \(\lambda_{\rm short},\lambda_{\rm long}\). When the short axis is \(u\in S^{s-1}\), the attainable vector is
\[
 v_u=\lambda_{\rm long}\beta+
        (\lambda_{\rm short}-\lambda_{\rm long})(u\cdot\beta)u .
\]
For each \(\alpha_j\ne0\), the real analytic function \(\alpha_j\cdot v_u\) is not identically zero. If \(\alpha_j\cdot\beta\ne0\), choose \(u\perp\beta\), and if it vanishes choose \(u\) with both individual projections nonzero. A deterministic choice of orientation thus avoids all the countably many null conditions. With this single aperture the second profile is nontrivial on each regular nodal component of \(\varphi\). The polar-set and orthonormal-limit proof of Experiment 3 applies unchanged; use thickness errors \(o(\mu\epsilon^2|A_\epsilon|)\) on the expanding interior exhaustion.

**Experiment outcome.** A single suitable aperture suffices at simple resonance even for a smooth non-spherical reference. Its exact weighted compatibility, rather than mean-zero pressure at a spherical monopole, determines which physical derivative survives. Both the aperture orientation and sufficient thickness depend on the reference, frequency and incident direction.

## Experiment 5. A round aperture when the common divisor can be signed globally

Suppose in addition \(H^1(O;\mathbb Z/2)=0\), for example \(O\) is a smooth topological ball. Then the selected single aperture can be round. The source-arc argument was suggested and established in the nonresonant setting by [the aperture covariance study, Experiment 4](nonresonant-single-aperture-general-chambers.md).

Fix a connected regular interior nodal component \(S\) of \(\varphi\). There is no open boundary patch with \(h,q,\beta\ne0\) on which every \(p\) satisfies \(\beta(p)\cdot\nabla_p(P^r(x,p)/h(p))=0\) for **all** \(x\in S\). Otherwise follow a short nonconstant integral arc of \(\beta\). For every \(x\in S\) the quotient in question stays constant along the arc. Choose \(N+1\) distinct source points \(p_0,\ldots,p_N\) on this arc sufficiently close to \(p_0\), where \(N\) exceeds the full Dirichlet count on \(O\) up to \(k^2\). The \(N\) fields
\[
 W_i(x)=P^r(x,p_i)/h(p_i)-P^r(x,p_0)/h(p_0)
\]
are actual homogeneous Helmholtz solutions by compatibility. They are linearly independent by their distinct boundary point-source traces. Each \(W_i\) and \(\varphi\) vanishes on the same spatial patch of \(S\). Their common real-analytic hypersurface divisor defines a real line bundle on \(O\), with local defining functions differing by analytic units as in [the common-divisor proof](fixed-obstacle-discrete-wall-frequencies.md). The cohomological assumption trivializes this bundle. Its signed section has a sign change across the regular common patch, since the divisor divides \(\varphi\) and \(\varphi\) has a simple zero on \(S\). The divisor is absent from a fixed connected inward collar of \(p_0\), since \(\varphi\) has nonzero conormal there. Choose the arc points inside this collar's boundary base. A connected room on the sign opposite to that collar then stays away from fixed neighborhoods of all the sources. Its interior frontier consists of common divisor zeros; on its original boundary portion all \(W_i\) have ordinary zero Dirichlet traces. Each restricted \(W_i\) is a finite-energy Dirichlet eigenfunction on that room by signed truncation to compact support. They remain independent by interior unique continuation. Domain comparison with the count on \(O\) contradicts the choice of \(N\).

The set of centers where this fixed \(S\) admits at least one nonzero such spatial test is open by continuity and dense by the preceding argument. Intersect over its countably many possible components. At each selected center the round covariance is a positive scalar matrix, so its second profile is the tested derivative in the actual direction \(\beta\). This proves the same single-aperture all-soft-rival conclusion with a round hole.

**Experiment outcome.** A finite spectral dimension bound rules out a stationary wall-source arc. The sign-definite reference collar here follows directly from the sealed eigenfunction's conormal. The ellipsoidal construction in Experiment 4 remains valid without a hypothesis on mod-two cohomology.
