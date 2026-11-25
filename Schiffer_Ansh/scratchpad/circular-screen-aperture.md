# Nearly complete circular soft screens at unrestricted size

Fix a circle of radius \(a\), a traveling wave \((k,d)\) and assume \(k^2\) is outside the Dirichlet spectrum of the filled disk. Write \(q(\theta)=\partial_\nu U_{\rm disk}(ae^{i\theta})\). Put the center of an angular gap at a point where \(\Im(\bar q q')\ne0\). These are all but finitely many positions: \(q\) is real analytic, and constant phase on any regular arc would annihilate both Cauchy data of one real phase of the disk field there, contradicting the incident wave at infinity.

For every sufficiently small positive half-gap \(\epsilon\), the **physical nonzero exterior of the remaining circular Dirichlet screen is connected**. Every connected admissible planar soft solid sufficiently near this screen in **two-sided filled-set Hausdorff distance** is uniquely identified against arbitrary admissible rivals by this single wave. The diameter of the circle may be arbitrarily many wavelengths. Neither the screen nor its nearby solid is assumed to approximate a straight segment.

## Experiment 1. The two phase profiles transmitted by one gap

Rescale to \(a=1\), absorb the scale in \(k\), and place the gap at \(\theta=0\). Let \(g(\theta)\) be the total trace on the circle, zero off \(I=(-\epsilon,\epsilon)\). Outside the circle the actual solution is \(U_{\rm disk}+P_+g\), where \(P_+\) denotes the outgoing exterior Poisson operator. Inside it is \(P_-g\), with the real Dirichlet Poisson operator for the nonresonant disk. Continuity of radial derivative on \(I\) gives

\[
(\Lambda_- -\Lambda_+)g=q\quad\hbox{on }I,\qquad
m_n=kJ_{|n|}'(k)/J_{|n|}(k)-kH^{(1)\prime}_{|n|}(k)/H^{(1)}_{|n|}(k)
\]

for the symbol of the operator on the full circle. Both derivatives use the same increasing radius orientation. Conversely this equation on the supported \(H^{1/2}\) trace space glues a finite-energy solution; the traces coincide on the full circle and the normal fluxes agree against tests supported in the aperture. Smooth screen-domain tests avoid the tips, and the usual Dirichlet closure extends the weak identity to all tests. Homogeneous uniqueness follows by exterior radiation, connectedness through the gap, and unique continuation.

The fixed-argument Bessel series give \(m_n=2|n|+O_k((1+|n|)^{-1})\). Thus the remainder \(B=m(D)-2|D|\) is reflection invariant and bounded from \(L^2\) to \(L^\infty\), by Cauchy–Schwarz on its square-summable multiplier. On \(V_\epsilon=\{h\in H^{1/2}(S^1):h=0\ {\rm a.e.\ off}\ I\}\), write \(T\) for the inverse of the compressed \(2|D|\). This is positive, real, self-adjoint and parity preserving. Its norm on \(L^2(I)\) is at most \(C\epsilon\): the form is a positive constant times \(\iint|h(\theta)-h(\phi)|^2/|e^{i\theta}-e^{i\phi}|^2\,d\theta d\phi\), and the part with \(\theta\in I,\ 2\epsilon<\phi<3\epsilon\) controls \(\|h\|^2/\epsilon\). For small \(\epsilon\) the equation \(g=T(q-Bg)\) is invertible by a Neumann series. [Bessel power series](https://dlmf.nist.gov/10.8)

Put \(a_\epsilon=\langle 1,T1\rangle,\ b_\epsilon=\langle\theta,T\theta\rangle,\ c_\epsilon=\langle\theta^2,T1\rangle\) using real \(L^2(I,d\theta)\) pairings. Then \(a_\epsilon\asymp\epsilon^2,\ b_\epsilon\asymp\epsilon^4,\ |c_\epsilon|\le C\epsilon^4\). The upper estimates follow by the operator norm. For each lower estimate use \(\langle h,Th\rangle\ge|\langle h,\psi\rangle|^2/\langle\psi,2|D|\psi\rangle\) with a smooth test \(\psi=\psi_0(\theta/\epsilon)\) supported in \(I\), even of nonzero mean or odd of nonzero first moment respectively. Its homogeneous order-one energy stays bounded above under this one-dimensional dilation. This also follows directly from the difference-quotient form by rescaling, including its interaction with the zero exterior.

Decompose into even and odd parts. The even part of \(q\) is \(q(0)+O(\epsilon^2)\), its odd part is \(q'(0)\theta+O(\epsilon^3)\). Hence \(\|g_e\|_2=O(\epsilon^{3/2})\) and \(\|g_o\|_2=O(\epsilon^{5/2})\). In the equation for each part use \(\|(Bg)_\mathrm{part}\|_{L^2(I)}\le C\sqrt\epsilon\|g_\mathrm{part}\|_2\). This yields

\[
\|g_e-q(0)T1\|_2=O(\epsilon^3),\qquad
\|g_o-q'(0)T\theta\|_2=O(\epsilon^4).
\]

Write \(M_j=\int_I\theta^jg(\theta)\,d\theta\). It follows that \(M_0=q(0)a_\epsilon+O(\epsilon^{7/2})\),

\[
M_1/M_0=(b_\epsilon/a_\epsilon)q'(0)/q(0)+o(\epsilon^2),\qquad
M_2/M_0=c_\epsilon/a_\epsilon+o(\epsilon^2).
\]

The displayed leading coefficient of \(M_2/M_0\) is real. Let \(P(z,\phi)\) be the real interior Helmholtz Poisson kernel, normalized against \(d\phi\), and \(P(z)=P(z,0)\). On compact interior sets Taylor expansion in \(\phi\) gives

\[
\Re\{P_-g/M_0\}\longrightarrow P,\qquad
\frac{a_\epsilon}{b_\epsilon}\Im\{P_-g/M_0\}
\longrightarrow \Im(q'(0)/q(0))\,\partial_\phi P(z,0).
\]

The third-order remainder is \(O(\epsilon^3\|g\|_1/|M_0|)=O(\epsilon^3)\), also after any fixed derivatives on a compact interior set. The same expansion extends in \(C^1\) to compact boundary neighborhoods strictly away from the aperture center using the smooth off-diagonal Poisson kernel.

**What worked.** Aperture parity separates the first nonconstant phase from a larger real second moment. Positive energy estimates suffice for both leading moments; no tip profile or precise capacitance constant is needed. **Where it stops.** At a disk Dirichlet eigenvalue \(P_-\) requires a pole subtraction. If the wall phase has zero slope at the gap, the second limiting profile above vanishes.

## Experiment 2. Classify the common interior zeros

Rotation invariance gives \(\partial_\phi P(z,0)=-\partial_{\arg z}P(z,0)\). Their common zero set in the open disk is locally discrete. A real-analytic common arc has regular points for \(P\) since a singular arc would give zero Cauchy data. Away from the origin at any such point its angular derivative is zero, so its radial derivative is nonzero. The implicit zero curve \(r=r(\theta)\) then has \(r'=0\) on the common arc. Analyticity forces the whole circle of that radius to be a zero circle. Yet the \(n\)-th angular coefficient is \(J_{|n|}(kr)/(2\pi J_{|n|}(k))\), nonzero for all sufficiently large \(n\) at any \(r>0\), by the fixed-argument series. Real-analytic local stratification rules out any other nondiscrete common zero set.

On every interior compact path avoiding this discrete set the two rescaled phases from experiment 1 give a joint lower bound, so the actual \(P_-g\) stays nonzero on the path for small gaps. Outside the circle the solutions converge on compact exterior sets to the disk field, whose complex zeros are locally discrete by the [disk angular-fiber result](soft-disk-angular-fibers.md). The outgoing tails are uniformly small beyond a fixed disk, since \(\|g\|_2\to0\) and its exterior field can be represented on a fixed larger circle with uniformly bounded smooth Cauchy data.

**What worked.** Moving a boundary source on a circle is a true rotational derivative. The two profiles can share an arc only on a full concentric zero circle, which the high angular modes exclude. **Where it stops.** Connectedness on each side separately would permit a closed nodal barrier inside the aperture.

## Experiment 3. A positive bridge across the actual aperture

Let \(p=1\). In a sufficiently small neighborhood of \(p\), the interior Poisson kernel \(P(z)\) is strictly positive away from the circle and has strictly positive inward derivative on the boundary away from \(p\). For an explicit check write \(r=|z|\), \(\theta=\arg z\), \(s=1-r\). Its Fourier series differs from the Laplace disk Poisson kernel by

\[
O_k\!\left(s[1+|\log|1-re^{i\theta}||]\right),\qquad 1/2<r<1.
\]

In fact the uniformly differentiated Bessel series gives
\[
J_n(kr)/J_n(k)=r^n\big[1+k^2(1-r^2)/(4n)+O_k((1-r)/n^2)\big]
\]
for large \(n\). Factor the leading power from the series and use its derivative on the whole compact radial interval to retain the factor \(1-r\) in the remainder. Sum the \(1/n\) term via \(-\log(1-re^{i\theta})\) and bound the remaining absolute series. The finitely many low modes contribute \(O(s)\). The Laplace kernel is \((1-r^2)/(2\pi|1-re^{i\theta}|^2)\), which dominates the error at all points sufficiently close to \(p\). At a fixed nearby boundary point distinct from \(p\), dividing the estimate by \(s\) and passing to the limit gives strict positivity of the inward derivative. Off-diagonal kernel smoothness is ordinary elliptic regularity, or follows by localization of its Fourier expansion.

Choose a small fixed ball \(B_\eta(p)\) with \(k^2<\lambda_1(B_\eta)\). On its boundary inside the disk, \(\Re(U_\epsilon/q(0))>0\) for all small gaps, except at the intersections with the unit circle, where it vanishes. Indeed \(U_\epsilon/M_0\to P\) in \(C^1\) on these compact pieces away from \(p\), \(M_0/q(0)\sim a_\epsilon>0\), and both traces vanish on the unit circle there. The strictly positive inward derivative of \(P\) controls points arbitrarily close to these intersections. On the outside of the disk \(\Re(U_{\rm disk}/q(0))\) is strictly positive on shrinking the fixed ball, by its zero Dirichlet trace and continuous outward derivative, equal to one at \(p\). The small exterior correction \(P_+g\) tends to zero in \(C^1\) on the compact test pieces away from \(p\), up to the unit circle; here too it has zero wall trace. Thus the rotated real phase is nonnegative on all of \(\partial B_\eta(p)\), strictly positive off the unit circle. It vanishes on both lips of the remaining screen.

The negative part on the ball minus the screen belongs to \(H^1_0\) there. One can use the finite-energy screen variational space (the function has zero trace on both lips), then the negative-part contraction and the nonnegative outer trace. Alternatively remove the two tips by logarithmic cutoffs after bounded truncation; single points have zero planar \(H^1\) capacity. Its Rayleigh identity and \(k^2<\lambda_1(B_\eta)\) imply it vanishes. The connected open ball with the two slit portions removed joins both sides through the gap. Strong positivity there follows since the real solution is nonnegative, nontrivial and superharmonic. In particular a fixed short radial path from inside to outside across \(p\) is zero-free. Its two fixed endpoints may be chosen off the exceptional sets of experiment 2.

**What worked.** The fixed ball compares signs on separated compact arcs and then proves positivity throughout the aperture. No uniform expansion on the shrinking tip scale is needed.

## Experiment 4. Pass to nearby jagged physical solids

If there were arbitrarily small gaps with a bounded component of the nonzero screen field, pass to such a sequence. At almost every fixed point in the interior disk choose a compact interior path, avoiding the discrete joint zeros, to the inner bridge endpoint. Complete it through the bridge and the exterior disk nonzero region to infinity. The path carries nonzero actual field for all sufficiently small gaps. The same assertion holds at almost every fixed point outside the disk directly. All bounded nonzero components are confined to a fixed ball; dominated convergence gives that their areas tend to zero. But every nonempty bounded nonzero component supports two independent real Dirichlet phases at \(k^2\), giving the fixed two-ball Faber–Krahn lower area bound. The field has continuous zero trace on the smooth screen including its tips: in an analytic squareroot tip chart its pullback belongs to \(H^1\) on a half disk, with homogeneous Dirichlet data and smooth potential; boundary elliptic regularity gives continuity at the flattened tip. Standard truncation of positive and negative parts establishes \(H^1_0\) on the rough nodal component. Independence follows by continuation to the traveling incidence. This excludes the bounded components.

Fix such an open circular arc. For connected solids with closures tending to the **entire arc** in Hausdorff distance, planar complement compactness gives convergence of the zero-extended energy spaces and physical fields to those of the arc, including any extremely corrugated or narrow-neck true shapes. In a fixed truncating ball the removed continuum is connected. A uniform Lipschitz constant or length bound is unnecessary; the number of components of the removed set is the relevant hypothesis. A cutoff equal to one near the carrier transfers the zero-outer-boundary Mosco theorem to the free outer trace in the radiating variational form. All points in the arc's nonzero exterior have nonzero paths to infinity for late shapes. The arc and the physical zero set have area zero. Thus the filled union of any true shape with a matching rival has area tending to zero, contradicting Faber–Krahn if they differ. Rivals are never passed to a Mosco limit. [Šverák compactness in the formulation of Baroncini–Fernández Bonder, Thm. 5.9](https://arxiv.org/pdf/1311.6757#page=20) · [Filled-union argument](soft-thin-planar-screens.md)

**What worked.** The limiting disk can have arbitrarily many interior eigenvalues below \(k^2\); two-phase access through one small opening still rules out all competing solids near the resulting screen. **Where it stops.** A solid merely contained in a thin tube about this arc can collapse to a shorter subarc with a large opening. The argument requires proximity to the whole chosen arc. It does not establish the same assertion for a semicircle, an arbitrary fixed gap, or exactly resonant wave numbers.

## Experiment 5. Symmetric incidence with a nonzero second phase derivative

If the gap diameter is parallel to \(d\), the disk current \(q\) and the aperture trace are even about its center. The first derivative in experiment 1 necessarily vanishes. Assume instead that \(\Im(\bar q q'')(0)\ne0\). The same conclusion holds.

Include the real part of the remainder multiplier \(B\) in the positive compressed operator and call its inverse \(T_R\). Its form is comparable to that of \(2|D|\) for sufficiently small \(\epsilon\), by the aperture Poincaré bound and boundedness of that remainder on \(L^2\). The imaginary part of \(m_n\) is rapidly decreasing by the Hankel Wronskian, so its convolution \(B_Ig\) is even and smooth with all fixed derivatives \(O(\|g\|_1)=O(\epsilon^2)\). Write the equation as

\[
g=T_R\{Q_0+Q_2\theta^2/2+O(\epsilon^4)\},\qquad
Q_0=q(0)-i(B_Ig)(0),\quad Q_2=q''(0)-i(B_Ig)''(0).
\]

The remainder bound is uniform on \(I\) by evenness. Both \(Q_j\) tend to the indicated derivatives of \(q\). Define \(a=\langle1,T_R1\rangle,\ c=\langle\theta^2,T_R1\rangle,\ e=\langle\theta^2,T_R\theta^2\rangle\), and \(\sigma=e/a-c^2/a^2\). Then \(a\asymp\epsilon^2,\ c=O(\epsilon^4),\ e=O(\epsilon^6)\), and \(\sigma\asymp\epsilon^4\). For the last lower bound use \(a\sigma=\inf_s\langle\theta^2-s,T_R(\theta^2-s)\rangle\) and the dual test \(\psi_0(\theta/\epsilon)\) with zero mean and nonzero second moment. The preceding variational estimate gives a lower bound of order \(\epsilon^6\), independent of \(s\). Expansion and division of the moments now give

\[
\frac{M_2}{M_0}
   =\frac ca+\frac12\frac{Q_2}{Q_0}\sigma+O(\epsilon^6),\qquad
\frac{M_4}{M_0}
   =\frac{\langle\theta^4,T_R1\rangle}{a}+O(\epsilon^6).
\]

All odd moments vanish. For example the forcing remainder gives \(L^2\)-error \(O(\epsilon^{11/2})\) in \(g\), hence \(O(\epsilon^8)\) error in \(M_2\). The second moment ratio has imaginary part comparable to \(\epsilon^4\) with leading coefficient \(\Im(q''(0)/q(0))/2\); the fourth moment ratio is real to this order. The Taylor expansion thus gives the two independent limiting profiles \(P\) and \(P_{\theta\theta}\) after normalizing the imaginary phase by \(\sigma^{-1}\). The latter has nonzero prefactor \(\Im(q''(0)/q(0))/4\).

These two functions also have locally discrete common zeros. On a common regular zero arc away from the origin use \(s=\log r\). Both \(P_{ss}\) and \(P_{\theta\theta}\) vanish there by the Helmholtz equation. Along the nodal tangent \(T=-P_\theta\partial_s+P_s\partial_\theta\) it follows by differentiation that \(T(P_s P_\theta)=0\). Hence \(P_s P_\theta=C\) is constant on the continued regular nodal arc, as is the identity \(P_{\theta\theta}=0\) by one-dimensional analyticity. If \(C\ne0\), this arc cannot end at a critical point. It cannot approach the source, where \(P\) is positive, the origin, where \(P(0)=1/(2\pi J_0(k))\ne0\), or the source-free boundary, where \(P_\theta=0\) and derivatives are bounded. It therefore remains in a compact interior subset. The tangent field is smooth there and its \(s\)-velocity \(-P_\theta\) has a fixed sign and is bounded away from zero by \(C\ne0\) and boundedness of \(P_s\). Continuing its integral curve contradicts boundedness of \(s\). If \(C=0\), analyticity gives \(P_s=0\) or \(P_\theta=0\) identically on a regular subarc. The zero arc would then be radial or concentric. A radial zero continues toward the nonzero origin; a circular zero is excluded by the high angular coefficients as before. The bridge and the solid-neighborhood proof are unchanged.

At either aligned direction the new condition holds except possibly at discrete positive wave numbers. Indeed \(q,\ q''\) at the fixed point depend real-analytically on \(k>0\). In the unit-radius normalization, the disk Wronskian gives angular coefficients \(-2i\,i^{|n|}e^{-in\arg d}/(\pi H^{(1)}_{|n|}(k))\). The \(n=0\) term of \(q\) has real leading order \(1/|\log k|\) at small \(k\). The \(n=\pm1\) terms give a nonzero purely imaginary leading term in \(q''\) of order \(k\), with sign reversed at the opposite orientation; all higher terms are \(O(k^2)\) by the Bessel series. Consequently \(\Im(\bar q q'')\) is not identically zero.

**What worked.** Even aperture symmetry postpones the phase separation by two further powers of the gap. The strictly positive variance in the real compressed inverse preserves that term. The nodal tangent identity for the disk Poisson kernel excludes shared arcs of the new profiles. **Where it stops.** Higher-order flatness of the wall phase and exactly resonant disk frequencies require other profiles.

## Experiment 6. Arbitrarily prescribed broken-arc length

For any physical \(L>0\), any fixed \(k>0\) and direction, take \(L/(3\pi)<a<L/(2\pi)\) avoiding the discrete disk resonances and choose a regular gap center. A sufficiently small opening gives a certified circular arc of length strictly between \(L/2\) and \(L\), of diameter comparable to \(L\). Choose an embedded polygonal approximation in a sufficiently small Hausdorff neighborhood of this arc. In a thin rectangle along one of its edges and disjoint from the other edges, replace a compact interior subinterval by a simple fine zigzag graph. Its length ranges continuously from that of the subinterval to arbitrarily large values as the amplitude grows inside the chosen rectangle with sufficiently many teeth. This realizes total length exactly \(L\) while staying arbitrarily Hausdorff-close to the original certified arc. Every connected admissible solid sufficiently Hausdorff-close to this broken arc is therefore uniquely identified against all rivals. The construction permits \(kL\) arbitrarily large and a turn spanning almost a full circle. It does not classify a prescribed polygonal arc of that length.

For a *circular* arc of exact length \(L\) one can directly vary the radius as \(a_\epsilon=L/(2\pi-2\epsilon)\), whenever \(kL/(2\pi)\) is outside the unit-disk Dirichlet resonances. The estimates in experiments 1–4 are uniform under convergence to a nonresonant radius and a gap center with nonzero phase slope. Thus arbitrarily small openings work for this prescribed length as well.
