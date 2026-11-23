# Six oval intensities, narrow Gaussian arrays and the first dipole obstruction

For the native \(k=16\) nonsymmetric soft oval, six individual intensities on its original 96 angular nodes force the circumradius of every compatible sound-soft obstacle to be greater than \(3.8317059/16\). I independently reran the interval certificate, checked how its real phase depends on the translating center, and tested its spectral limitation on physical scatterers. [Six-receiver theorem](oval-antipodal-circumradius.md) · [Interval certificate](oval-antipodal-circumradius.py)

## 1. Recentring and the sign of the real energy

Under \(x=c+x'\) and division by the incident phase at \(c\), the pattern changes to \(y_c(\omega)=e^{ikc\cdot(\omega-d)}y(\omega)\). Its \(L^2\) norm, pointwise moduli, and complex forward value are preserved. The complex Fourier coefficients generally all change. The real-field decomposition must therefore be made after this operation.

Let \(v=\Re(e^{-i\phi}U^0)\) in the centered disk, where the full physical field is extended by zero through all the soft material, and let \(L(v)\) be the free regular Helmholtz solution with the same real trace. The map \(v\mapsto w=v-L(v)\) is real linear. When the disk has one strictly negative Dirichlet mode \(e\) and \(k^2\) is outside its spectrum, \(\langle w,e\rangle=0\) is one real linear equation on two real coefficients. A unit pair satisfies it even if both coefficients vanish. Then \(Q(w)=\int(|\nabla w|^2-k^2w^2)\ge0\). The weak physical Green identity gives \(Q(v)=\int v\partial_r v\) on the reporting circle, because \(v=0\) on every material wall. Pairing \(w\) against \(L(v)\) vanishes. Hence the measured boundary deficit is \(Q(w)\), with the sign in the note. No assumption on physical energy in a trapped room enters.

In outgoing complex angular coefficients \(b_l=-(i/4)i^{|l|}\widehat y_{c,l}\) the real irregular \(Y_{|l|}\)-coefficients are \(h_l=(i e^{-i\phi}b_l-i e^{i\phi}\overline{b_{-l}})/2\). Therefore
\[
 \sum_l i^{-|l|}h_l e^{il\theta}
 =\tfrac18\{e^{-i\phi}y_c(\theta)+e^{i\phi}\overline{y_c(\theta+\pi)}\}.
\]
Both centered samples may acquire different phases. Lower bounding the forward antipodal difference of their moduli and upper bounding the adjacent pair by their sum is valid for every such center and admissible phase. Inserting the Wronskian \(J_nY_n'-J_n'Y_n=2/(\pi z)\) into the deficit leaves \(+\sum_l(Y_n/J_n)|h_l|^2\) in \(Q\), as required. The complementary projection \(p_l\) uses the real part of \(e^{-i\phi}b_l\); the two projection norms sum to \(\sum|b_l|^2=-\Im y(d)/4\le |y(d)|/4\). The projected incident coefficients have squared magnitudes \(\cos^2\phi\) in the even modes and \(\sin^2\phi\) in the odd modes, justifying the maximum of the two inverse-weight sums.

My interval rerun gave a six-point measured lower bound \(3.5405982855\) versus the guard upper bound \(2.651970049550\). For ten points it gave \(2.6357298539\) versus \(1.903495417961\) at \(kR=3.83170597\). The per-node PDE residual allowance was \(0.1385407835\). The separate single Fejér-weighted Gaussian receiver gave \(64.9598525995\) versus \(58.31065383335\) at \(kR=2.4048\). The six-point and ten-point bounds use only magnitudes, including at the forward receiver. The strict gaps with slightly larger nonresonant radius handle solids touching a closed guard.

## 2. Transfer to actual finite Gaussian receivers

The six intensities in section 1 are individual angular samples. The experiment's original single broad focused Gaussian supplies a different linear combination. The \(3.8317059\) guard also follows from new banks of narrow, positive-width Gaussian receivers as follows.

At each desired node \(j\) on the original 96-point circle, use normalized positive angular weights proportional to \(\exp(\tau\cos(\theta_l-\theta_j))\) on all 96 original directions, with the usual unit-modulus focusing phases if desired. This is an exact finite sum of plane-wave receivers. Its mass outside the central node is at most
\[
 \delta_\tau=95\exp[-\tau(1-\cos(2\pi/96))].
\]
For any sampled vector \(y\) its focused Gaussian modulus differs from \(|y_j|\) by at most \(2\delta_\tau\|y\|_{\ell^\infty}\). This estimate is independent of all translations and focusing phases.

* **Six narrow Gaussian intensities.** At the strict guard \(kR=3.8317059<j_{1,1}\), the uniform one-wave second-threshold theorem bounds the raw \(\|y_K\|_{\ell^\infty}\) by a finite \(M\) across all solid configurations and enclosing centers. The true oval has raw sup below \(601\), by the original coefficient norm below \(600\) and its per-node residual. Choose \(\tau\) so \(2\delta_\tau(M+601)<1.6\). Equal six Gaussian moduli would then put the six raw moduli within the certified \(1.6\) tolerance, contradicting section 1. The same calculation with its \(1.2\) tolerance applies to the ten-point guard. The concentration furnished by this argument is finite and depends on the uniform bound. [Uniform bound for sub-second-threshold sizes](one-wave-second-guard-threshold.md)
* **An explicit concentration using 96 intensities.** Use \(\tau=8000\) at every one of the 96 centers, so \(\delta_\tau<5\cdot10^{-6}\), from \(1-\cos(2\pi/96)>0.0021\). Let \(M_K\) be the maximum raw modulus on the nodes of a putative rival. Its Gaussian centered at a node attaining \(M_K\) has modulus at least \((1-2\delta_\tau)M_K\). Equality of the 96 measured moduli yields \(M_K\le601/(1-2\delta_\tau)\). At each of the original six or ten selected nodes the raw rival and true moduli differ by at most \(2\delta_\tau(M_K+601)<0.013\). This exact finite-aperture corollary uses the interval margins directly and no abstract upper bound for unseen nodes. Each of the 96 probes consists of one fixed physical receiver applied to the same incident wave. All its phases may be focused at the original waist.

For continuous angular quadrature the above exponentially small off-node mass estimate does not apply. A translation can create very rapid phase variation inside a continuous Gaussian window. The assertions here concern the exact 96-plane-wave receivers of the native numerical experiment.

## 3. All real phase deficits can be negative on one physical column immediately beyond the dipole threshold

Scale \(k=1\), set \(d=(1,0)\), and use two disjoint sound-soft disks of a common sufficiently small radius \(\epsilon\), centered at \(p_1=(\pi/2,0)\), \(p_2=(0,1)\). The complex outgoing coefficient vectors for the two real degree-one harmonics \(\cos\theta,\sin\theta\) are denoted \(B_x,B_y\), multiplying the common \(H_1^{(1)}(r)\). They are linearly independent over \(\mathbb R\) as complex numbers. In fact, to leading order in \(1/|\log\epsilon|\), the pair is a common nonzero complex scalar times
\[
       (i J_1(\pi/2),\ J_1(1)),
\]
with both Bessel factors positive.

For clarity, use the outgoing single layer on the two circles, rescaled to fixed angular measures, and denote their total charges by \(q_i\). In the mean equations their self-interaction is \((|\log\epsilon|/2\pi+O(1))q_i\); mutual interactions have bounded mean coefficients. On the zero-mean subspace of each boundary the static logarithmic circle layer is an isomorphism of \(H^{-1/2}\) onto \(H^{1/2}\) with the constant removed, by its nonzero Fourier multipliers of size \(1/|l|\). The remaining varying cross kernels are \(O(\epsilon)\) in smooth norm, the self Helmholtz error is \(O(\epsilon^2|\log\epsilon|)\) between these spaces by the Bessel expansion, and the incident trace variation is \(O(\epsilon)\). Solving gives \(q_i=-2\pi e^{id\cdot p_i}/|\log\epsilon|+O(|\log\epsilon|^{-2})\) and zero-mean density norm \(O(\epsilon)\). The outgoing dipole coefficients are consequently a common nonzero factor times \(\sum_i q_i J_1(|p_i|)(\cos\arg p_i,\sin\arg p_i)+o(1/|\log\epsilon|)\) by Graf addition. This proves the stated real independence for every sufficiently small fixed \(\epsilon\).

Put \(z_*=j_{1,1}\). On the centered test circle of radius \(z_*\) the regular incident degree-one trace is zero. There the real-phase boundary trace in the two dipoles is the pair \(\Re(e^{-i\phi}iB_x),\Re(e^{-i\phi}iB_y)\) times \(Y_1(z_*)\ne0\). Its Euclidean norm has a positive minimum over the phase circle by the proven independence. For \(z\downarrow z_*\) from above the free interior DtN eigenvalue \(J_1'(z)/J_1(z)\) tends to \(+\infty\). Its complementary modes stay uniformly bounded as an operator \(H^{1/2}\to H^{-1/2}\), since no other angular order has a radial zero there. The actual physical boundary data on this free annulus are uniformly smooth. Hence
\[
   \sup_\phi\,\left[\int_{\partial B_z}v_\phi\partial_r v_\phi
       -\langle v_\phi,\Lambda_{B_z}v_\phi\rangle\right]
       \ \longrightarrow\ -\infty .
\]
This is an actual one-plane-wave counterexample to extending the positive-phase assertion through the first dipole threshold. At \(z=z_*\) itself no phase of this field has a free regular lift of its boundary trace, because its dipole trace is always nonzero.

The example can force the same failure **for every center of an enclosing disk of one fixed radius** \(z>z_*\) sufficiently close to \(z_*\). Fix that \(z\); near center zero the just-proved strict negativity for all phases persists by continuity. Add three much smaller soft disks, centered at \((z-\eta)e_j\) for the three equally spaced unit directions \(e_j\). For any center \(c\) of an enclosing radius-\(z\) disk there is an \(e_j\) with \(c\cdot e_j\le-|c|/2\). The support-center inclusion gives \(|c|\le[z^2-(z-\eta)^2]/(z-\eta)\). Choose \(\eta\) so small this is within the strict-negativity neighborhood. The added disks fit the center-zero guard for radii below \(\eta\).

Rephasing the original incident plane or adding more angles to its receiver bank yields no further real incident-field directions beyond the span of \(\Re U,\Im U\). Reciprocity supplies a row at the reversed receiver from a single column, but this row does not determine the Cauchy data of the full fields from arbitrary rotated incidences. Section 4 uses a genuine common obstacle symmetry to obtain the missing projected solution in that narrower class.

As their radii decrease to zero the zero-filled outgoing totals converge strongly in \(H^1\) on a fixed larger disk to the two-disk total. One verification is to use three radial logarithmic cutoffs of vanishing Dirichlet energy to approximate every limiting Dirichlet test, while zero extension gives the converse weak inclusion. On a fixed larger truncated ball the outgoing DtN Gårding bound, compact \(L^2\) convergence and uniqueness of the limiting scattering problem give a uniform \(H^1\) bound and weak convergence by the normalized-contradiction argument. Strong convergence follows by testing with the solution minus a strongly approximating sequence for the limiting solution and using the same Gårding bound. For fixed nonresonant \(z\), the operators sending the zero-filled field to \(v-L(v)\) on any translated guard in the small center neighborhood have a common \(H^1\)-operator bound, by the trace theorem and the fixed disk Dirichlet inverse. The deficit quadratic forms therefore converge uniformly over all those centers and phases. Choosing positive sufficiently small added radii gives a bounded five-component physical obstacle with all the asserted strict inequalities. This pins the center without using any fictitious Cauchy data.

## 4. Four intensities certify a greater radius if the unknown rival has quarter-turn symmetry

The native oval's **four** intensity readings in its forward, backward and two perpendicular directions imply that every compatible quarter-turn invariant soft obstacle has circumradius greater than \(5.12/16=0.32\). The symmetry center and trapping geometry are unknown. The test also applies to obstacles possessing a higher-order rotational symmetry that includes a quarter-turn. Each datum still comes from the original single plane wave. [Reproducible interval calculation](oval-quarterturn-radius-check.py)

Suppose a compatible obstacle with that symmetry lies in a radius-\(R\) disk. Its minimum enclosing disk is centered at its symmetry center \(c\): the least-radius disk is unique by the parallelogram identity and is taken to itself by the quarter-turn. Recenter at \(c\), and write \({\cal P}\) for the projection onto Fourier indices \(l\equiv2\bmod4\). On the field it is the alternating average of the four quarter-turn rotations. This is a legitimate physical field for the same obstacle since its four rotated zero traces and zero extensions coincide on the same material; its effective incident field is the corresponding projected sum. The points used to calculate the projected far field all lie in the one measured angular column. This projection would not have the necessary boundary condition on an arbitrary unsymmetric rival.

In this sector the first disk Dirichlet eigenvalue is \(j_{2,1}^2/R^2\), by the separated radial energy and monotonicity of its \(|l|^2/r^2\) term. It exceeds \(k^2\) at \(z=kR=5.12\), above the ordinary dipole threshold. To check this with elementary intervals, write \(s=x^2/4\). The normalized \(J_3(x)\) is bounded below on \(0\le x\le5.12\) by \(1-s/4+s^2/40-s^3/720\), using its alternating tail. The cubic decreases, and its right endpoint is strictly positive. Hence \(J_2(x)/x^2\) is decreasing there; the certified \(J_2(5.12)>0\) proves the claim.

For this complex projected field the regular and irregular coefficients are \(g_l=a_l+b_l\), \(h_l=i b_l\) in the sector. The spectral gap gives positivity of the regular lift deficit for both of its real phases, equivalently for the complex field. The Bessel Wronskian yields
\[
 \sum_{l\equiv2(4)}[-Y_{|l|}(z)/J_{|l|}(z)]|b_l|^2
 \le \Re\sum_{l\equiv2(4)}(-i\bar b_l)a_l .
\]
The restricted flux identity is \(\sum_{l\equiv2(4)}|b_l|^2=-\Re\sum_{l\equiv2(4)}\bar b_l a_l\); it follows by applying zero-flux conservation to this same projected physical solution. With \(t>0\) and \(s_l=t-Y_{|l|}(z)/J_{|l|}(z)>0\), add \(t\) times the latter equality and use weighted Cauchy, noting \(|a_l|=1\). This gives \(\sum s_l|b_l|^2\le(1+t^2)\sum 1/s_l\). Consequently at the forward node
\[
 |{\cal P} y_c(d)|\le 4\sqrt{1+t^2}\sum_{l\equiv2(4)} s_l^{-1}.
\]
On the other hand the alternating quarter-turn projection gives a center-independent lower bound \((|y(d)|-\sum_{j=1}^3|y(R_{j\pi/2}d)|)/4\). The original certified residual and interval evaluation give lower \(>17.36\) and upper \(<17.21\) for \(z=5.12,t=1000\), a contradiction. The metric tails are bounded by twice the geometric majorant for \((z/2)^l/l!\) past \(l=42\), since \(Y_{41}(z)<Y_{40}(z)<-1\) and \(Y_l\) decreases thereafter by recurrence. The strict Bessel and data margins persist for a slightly larger radius, allowing contact with the test circle. This conditional above-threshold bound is stronger than the six-intensity unrestricted bound precisely for rivals having the indicated rotational symmetry.

**What worked.** The one negative direction in the disk can be removed by a choice between the two measured real quadratures. The antipodal bounds retain this gain after arbitrary rephasing of raw samples by translation. Finite narrow Gaussian banks preserve the numerical separation. With a known quarter-turn symmetry of the putative rival, a genuinely available angular projection of the same physical field crosses the first dipole threshold.

**Limit.** Even allowing an enclosing center to vary does not supply additional physical quadratures for arbitrary one-wave competitors above the dipole threshold. The five-disk example concerns this particular sign method; it does not preclude larger circumradius bounds from other PDE identities.
