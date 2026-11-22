# A strongly coupled elliptic sheet cannot be an impenetrable soft solid

Fix any \(k>0\), dimension \(N\ge2\), and a filled flat \((N-1)\)-dimensional ellipsoid \(S\) in a plane \(P\). There is a finite \(t_*=t_*(k,S)\) such that the real semitransparent screen \(-\Delta+\alpha\delta_P\), for **any measurable bounded real \(\alpha\) supported on \(S\) with \(\operatorname*{ess\,inf}_S\alpha>t_*\)**, produces a different full complex far field from **every** impenetrable sound-soft \(C^2\) solid under each single incident traveling plane wave. The bound can be chosen uniformly over incidence directions and over any compact subinterval of positive wavenumbers. The possible rival has unrestricted size, shape and topology. The theorem concerns exact data at large **finite** coupling, allowing unconstrained finite essential supremum, oscillation and discontinuities. Experiments 2–3 give a separate local convergence result and proof for constant density. Experiment 4 treats the full measurable case.

## Experiment 1. Prove some ideal-screen edge coefficient is nonzero

Use planar coordinates \(x=(y,z)\), \(P=\{z=0\}\). The single-layer trace \(V_k\) has the translationally invariant planar kernel \(\Phi_k((y,0))\), where \((\Delta+k^2)\Phi_k=-\delta_0\). Write \(\mu_\infty\) for the charge of the ideal Dirichlet plate, defined by its outgoing field \(w_\infty=-\Phi_k*(\mu_\infty\delta_P)\). It satisfies \(V_k\mu_\infty=I|_S\), \(I=e^{ikd\cdot x}\). The scattered part is even across \(P\); so is the even part of its total field. At the simple zero confocal level, the signed \(\xi\)-coordinate is regular and the ideal two-lip solution, and its radial derivative, are analytic on the angular sphere. To recall how the angular coordinates determine the jump, let \(\omega_n=w,\ \omega'=\sqrt{1-w^2}\theta\), \(z=\xi w\), \(y_i=\sqrt{\xi^2+b_i}\,\omega_i\), \(b_i>0\). Evenness makes the \(\xi\)-derivative of the even total analytic in \(s=w^2,\theta\). Since \(\partial_\xi x=w e_n\) at \(\xi=0\) and the odd part of the incident wave has no derivative jump, the ideal charge at the rim has the form
\[
           \mu_\infty(y)=B(s,\theta)/\sqrt{s},
    \qquad s=1-\textstyle\sum_i y_i^2/b_i,\qquad B\ \text{real analytic}.
\]
The statement includes both endpoints in dimension two. Away from the rim its charge is analytic. There is no isolated rim source in the finite-energy ideal-screen solution: a compact smooth codimension-two set has zero \(H^1\) capacity, hence supports no ambient \(H^{-1}\) source. [Ideal elliptic screen continuation](soft-ellipsoidal-screens.md) · [Signed coordinate and two lips](flat-delta-screen.md)

Suppose \(B(0,\theta)=0\) at **every** rim point. The zero extension of the planar charge would then be a smooth tangential coefficient times \(s_+^{1/2}\) locally. Its first derivatives are functions bounded by \(Cs_+^{-1/2}\) near a compact smooth edge, without a rim delta since its trace is zero there. In \(p=N-1\) tangential dimensions these derivatives have compact support in \(\overline S\) and belong to \(\widetilde H^{-1/2}(S^\circ)\). One direct justification is that they belong to \(L^b(P)\) for every \(1\le b<2\); choose \(b>2p/(p+1)\), or \(1<b<2\) for \(p=1\). Sobolev embedding by duality gives \(L^b\hookrightarrow H^{-1/2}\) on compact supports. Cutting away the rim gives convergence in \(L^b\), followed by ordinary smooth interior approximation. The charge itself has the same membership. The pointwise interior expression equals the physical layer charge: \(s_+^{-1/2}\) itself belongs locally to the same \(H^{-1/2}\), whose lift to the normal-plane delta belongs locally to \(H^{-1}\); the only possible remaining distribution would be an \(H^{-1}\) charge supported on the polar rim.

For any nonzero vector \(e\) parallel to \(P\), tangential differentiation of the convolution gives
\[
 V_k[(\partial_e-ikd'\cdot e)\mu_\infty]=0\quad\text{on } S^\circ.
\]
The density in brackets would be an admissible screen charge. The outgoing single layer of any admissible charge with zero trace has zero field by the ideal homogeneous Dirichlet screen uniqueness, and its jump therefore vanishes. Hence \((\partial_e-ikd'\cdot e)\mu_\infty=0\) on all of \(P\). Multiplying by a plane-wave phase gives a distribution constant in the noncompact \(e\) direction; compact support forces it to be zero. This contradicts \(V_k\mu_\infty=I\). Consequently \(B(0,\theta)\ne0\) somewhere. In particular some **interior** point \(y_0\) has
\[
                          |\mu_\infty(y_0)|>2k|d_n|.                     \tag{1}
\]

**What worked.** The translation eigenfunction property of the incident trace contradicts a globally softened edge. It gives a large charge at a regular interior point without determining where the nonzero edge coefficient occurs. **Where a weaker singularity argument stops.** A nonzero analytic interior charge can still taper to zero at every rim point. The differentiation and screen injectivity exclude precisely that possibility for the ideal Dirichlet problem.

## Experiment 2. Pass from the large-coupling sheet to both physical lips

Set \(\mu_t=t u_t|_S\), extended by zero outside. The positive-energy compactness argument for increasing constant coupling gives uniform local \(H^1\) bounds on the total fields and convergence off \(S\) to the ideal solution. In particular \(\|\mu_t\|_{H^{-1/2}(P)}\) is uniformly bounded: its ambient-plane delta is \((\Delta+k^2)u_t\) of bounded local \(H^{-1}\) norm; extend an \(H^{1/2}\) test on \(P\) to \(H^1\) by a bounded trace right inverse, and multiply by a fixed spatial cutoff equal to one near \(S\). The distributional limit of \(\mu_t\) is \(\mu_\infty\), by weak \(H^1\) and zero volume of the screen. Its equation on the open footprint is
\[
                      (t^{-1}+V_k)\mu_t=I|_P .
\]

Here is an interior regularity proof uniform in \(t\). The Fourier multiplier of \(V_k\) on the plane is \(i/(2\sqrt{k^2-|\zeta|^2})\), the square root with nonnegative imaginary part. This follows by solving the one-dimensional normal outgoing ODE after transforming tangentially; for \(|\zeta|>k\) it is \(1/(2\sqrt{|\zeta|^2-k^2})>0\). Choose a smooth positive symbol \(m\asymp\langle\zeta\rangle^{-1}\) equal to the latter for \(|\zeta|>2k\). The inverse of \(t^{-1}+m(D)\) maps \(H^{a+1}\) to \(H^a\) uniformly for every real \(a\), by the pointwise lower bound on its multiplier. On the compactly supported uniformly \(H^{-1/2}\) family, the difference \(V_k-m(D)\) produces uniformly smooth functions on compact sets: its compactly supported multiplier has only an integrable inverse-square-root singularity and the Fourier transforms of the charges are uniformly bounded on compact frequency sets by compact support and duality.

For \(\eta\in C_c^\infty(S^\circ)\), commuting \(m(D)\) with \(\eta\) gains two orders, since it is an order \(-1\) smooth classical symbol and the order \(-1\) multiplication terms cancel in the commutator. Equivalently in Fourier variables its kernel has the factor \((m(\zeta)-m(\eta'))\widehat\eta(\zeta-\eta')\); the symbol derivative is order \(-2\) and the cutoff transform decays to all orders. The identity for \((t^{-1}+m(D))(\eta\mu_t)\) therefore gains a full derivative on any smaller patch. When iterating, split \(\mu_t\) with a previous cutoff equal to one near \(\operatorname{supp}\eta\). The remainder contributes \(-\eta m(D)\) of a source supported away from that patch, uniformly smooth by the off-diagonal kernel bound and compact support. Iteration from the \(H^{-1/2}\) bound and uniform convergence on smaller compact sets give \(\mu_t\to\mu_\infty\) in \(C^m_{\rm loc}(S^\circ)\) for each \(m\).

The two side restrictions of \(u_t\) satisfy the homogeneous Helmholtz equation up to the plane with local Dirichlet data \(\mu_t/t\) now uniformly smooth. Local half-ball Dirichlet regularity with the \(H^1\) bound gives uniform \(C^2\) bounds on smaller closed halfballs, including up to the individual lips. At the plane \(u_t(y,0)=\mu_t(y)/t\) and its incoming odd part gives the exact derivatives into the two halfspaces:
\[
       \partial_{\rm into\,\pm}u_t(y,0^\pm)
                          =\frac12\mu_t(y)\ \pm\ ikd_n I(y,0).
\]
Choose a phase \(c=\mu_\infty(y_0)/|\mu_\infty(y_0)|\). By (1) the real parts after multiplication by \(\bar c\) of **both** derivatives are bounded below by a positive constant for all sufficiently large \(t\). Uniform \(C^2\) bounds give the same property on short opposite normal segments of a fixed length \(h>0\) from \(y_0\). The real projection of the trace is also strictly positive. Both complete segments are thus free of complex zeros, including their common charged endpoint. Their endpoints have nonzero ideal field by the limiting derivative bound and zero ideal trace.

**What worked.** A sum of a large complex charge and a bounded odd incoming derivative allows the *same* phase to work on both sides. Local uniform regularity keeps the open segments at a fixed length, even as the trace itself tends to zero. **Where it stops.** Arbitrarily rough growing densities are not covered by this particular Fourier commutator; the previously established grazing argument permits such densities.

## Experiment 3. Compare an arbitrary impenetrable solid

The ideal plate's nonzero exterior is path connected. From each endpoint \(y_0\pm h e_n\) choose a compact nonzero path to a common sufficiently distant sphere in the complement of the closed footprint. Both paths persist for all sufficiently large \(t\) by off-screen convergence; outside a common large ball the fields are uniformly nonzero. A putative matching solid cannot meet either path or either short normal segment approaching \(y_0\) from its own side by the first-contact argument from that infinity. Nor can \(y_0\) be on its wall because the physical trace is nonzero and accessible. In an exterior ball of the rival containing \(y_0\), its free field must then agree with both actual sheet lips, giving zero derivative jump there. This contradicts \(\mu_t(y_0)\ne0\).

For uniformity in direction, take any false sequence with \(t_j\to\infty\) and \(d_j\to d\) after a subsequence. The ideal limiting direction supplies \(y_0,c,h\) with strict inequalities; the uniform energy, local convergence and two preserved paths apply to the sequence. On a compact positive frequency interval also pass to a limiting \(k>0\); choose the multiplier completion above a common high-frequency cutoff, for which all smooth symbol seminorms and the low-frequency square-root integrals are uniformly bounded. This proves the asserted uniform version.

**What worked.** Two nonzero physical access paths to the same charged point exclude all soft rival configurations without assuming they enclose \(S\). No zero projection, shape symmetry or bound on the rival's diameter enters. **Where it stops.** A Neumann obstacle can have nonzero trace at first contact, so the final path argument does not extend to arbitrary hard solids. The separate mirror-symmetric and weak-sheet conclusions cover either homogeneous condition under their stated hypotheses. [Other screen comparisons](flat-delta-screen.md)

## Experiment 4. Remove all regularity requirements on the positive coupling

Consider an arbitrary false sequence with \(\operatorname*{ess\,inf}_S\alpha_j\to\infty\), \(k_j\to k>0,\ d_j\to d\). The real couplings are individually bounded. The full-space positive-form compactness in [the earlier screen note](flat-delta-screen.md) gives weak \(H^1\), strong \(L^2\), and local smooth off-screen convergence of \(u_j\) to the physical ideal screen solution. This applies equally to their reflected even parts \(u^e_j=(u_j+u_j\circ R)/2\), since the scattered field is even and the smooth odd part is known. The total odd part is exactly \(i e^{ik_jd'_j\cdot y}\sin(k_jd_{n,j}z)\).

Take the point \(y_0\) from (1), \(c=\mu_\infty(y_0)/|\mu_\infty(y_0)|\), and a fixed \(C\) strictly between \(k|d_n|\) and \(|\mu_\infty(y_0)|/2\). On a neighborhood of this point in \(P\), the ideal even part has zero trace and its inward normal derivatives from both sides are \(\mu_\infty/2\). Smooth one-sided regularity on the open plate makes
\[
 B_\infty(y,z)=\Re(\bar c\,u_\infty^e(y,z))-C|z|
                            \ \ge\ c_1|z|
\]
throughout a whole small cylinder about \((y_0,0)\), for some \(c_1>0\). The corresponding \(B_j=\Re(\bar c\,u^e_j)-C|z|\) satisfies in that cylinder
\[
 (-\Delta-k_j^2+\alpha_j\delta_P)B_j=2C\delta_P+k_j^2 C |z|\ge0 .
\]
Its negative part \(B_j^-\) satisfies \(-\Delta B_j^-\le k_j^2 B_j^-\) distributionally. This follows from the negative-part Kato inequality, or convex truncation: on \(\{B_j<0\}\), the nonnegative forcing and nonnegative surface potential have favorable signs. Since \(B_j^-\to0\) strongly in \(L^2\) on the cylinder, the interior subsolution mean-value estimate gives uniform convergence of \(B_j^-\) to zero on every smaller closed cylinder. For instance \(e^{k_j s}B_j^-(x)\) is subharmonic after adding one real variable, so the ordinary ball mean-value bound suffices with uniform constants.

Choose an inner closed cylinder \(|y-y_0|\le R,\ |z|\le h\), with \(R\) small enough that its first Dirichlet eigenvalue exceeds \(\sup_j k_j^2\), shrinking \(h\) further below. The ideal \(B_\infty\) is at least \(c_1 h\) on its top and bottom. For a fixed \(\delta>0\) define
\[
  \phi_j(y,z)=A z^2-\delta|y-y_0|^2+\tau_j,\qquad
  A=\delta\big(N+R^2\sup_j k_j^2\big).
\]
Choose \(h\) so \(Ah^2<\delta R^2/4\) and \(Ah^2<c_1h/4\). Take \(0<\tau_j\le\min(\delta R^2/4,c_1h/4,C/(1+\|\alpha_j\|_\infty))\). Then \(\phi_j\le-\delta R^2/2\) on the lateral boundary and \(\phi_j\le c_1h/2\) on the two bases. The preceding subsolution estimate bounds \(B_j\) from below on the lateral boundary; smooth convergence off \(P\) does so on the bases. Thus \(B_j\ge\phi_j\) everywhere on the cylinder boundary for all large \(j\).

In its interior \((-\Delta-k_j^2)\phi_j=-2A+2(N-1)\delta-k_j^2\phi_j\le0\) and \(\alpha_j\phi_j(y,0)\le C\). Consequently \(B_j-\phi_j\) is a supersolution of the same positive-potential operator with nonnegative Dirichlet data. Testing its weak inequality by the negative part and using the free first-eigenvalue gap gives \(B_j\ge\phi_j\) throughout. This comparison is independent of derivatives or any modulus of continuity of \(\alpha_j\). At the center line it yields
\[
 \Re(\bar c\,u_j(y_0,z))
   \ge \tau_j+A z^2+(C-k_j|d_{n,j}|)|z|>0,\qquad |z|\le h .
\]
For finite bounded densities the individual solutions are continuous up to and across \(P\), by the even Robin problem plus the known odd part. Although \(\tau_j\) can be arbitrarily small, the trace is strictly nonzero at each \(j\). Since \(\alpha_j>0\) almost everywhere there, every small footprint neighborhood of \(y_0\) has nonzero jump as a distribution. The ideal endpoints at heights \(\pm h\) have nonzero fields (including their known odd parts), and their two off-screen paths persist. The exact two-sided contact contradiction of Experiment 3 applies unchanged.

**What worked.** A real positive barrier for the even part dominates the known odd standing wave along an entire normal line. The trace lower bound may depend on the individual essential supremum, while the required lower coupling and the two fixed lip segments are uniform. **Where it stops.** Positivity of the real surface potential is used in both compactness and the negative-part estimates.

The comparison and the theorem extend to **unbounded** real densities in \(L^p(P)\), \(p>N-1\), retaining the large uniform essential lower bound on \(S\). The direct surface form and continuity of the physical trace still hold at these exponents by the compact subcritical trace embedding, Hölder, and the Robin theorem cited in [the reconstruction proof](flat-delta-screen.md). The positive-energy bound, the negative-part inequality and the small-cylinder comparison then follow exactly as above. Remove \(\tau_j\) from the barrier and carry out the comparison with its center at every \(\zeta\) in a small fixed open disk about \(y_0\). All boundary and interior estimates are uniform for these translated cylinders after starting on a slightly larger patch where \(B_\infty\ge c_1|z|\). This gives \(B_j(\zeta,z)\ge A z^2\) along every central normal segment, with \(B_j(\zeta,0)\ge0\) throughout that disk. The trace of the real even part cannot vanish identically on the disk: zero trace also gives zero Robin normal data there, which would kill this nontrivial real solution. Its continuous trace is thus positive at some \(\zeta_j\) in the disk. At that point the ray estimates for the full field are strict even at zero. Shrink the disk initially so both sets of endpoints at \(\pm h\) belong to small compact ideal nonzero balls, centered on the two original endpoints. Those balls permit passage to the same two fixed paths. Vanishing of the jump in a small neighborhood of \(\zeta_j\) is again impossible since the trace is nonzero and the density is positive almost everywhere. No upper uniform \(L^p\) norm is needed.
