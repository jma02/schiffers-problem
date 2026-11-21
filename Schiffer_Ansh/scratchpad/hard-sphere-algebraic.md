# A hard sphere against competitors with algebraic patches, at every frequency

In three dimensions let the true obstacle be a ball of any radius \(a>0\), with sound-hard boundary, illuminated by one prescribed plane wave at any \(k>0\). Every boundary component of an equal-data \(C^2\) rival that contains a relatively open patch in a proper real polynomial hypersurface **is the true sphere**. Hence this single measurement distinguishes the ball from every competitor having at least one algebraic patch on each connected boundary component. In particular it distinguishes the ball from arbitrary connected-boundary competitors with just one algebraic patch, and from arbitrary globally algebraic competitors, including disconnected ones.

Scale to \(k=1\), center the sphere at zero, and remove the constant incident phase. Put \(x=ka,\ s=p\cdot d,\ r=|p|,\ \mu=s/r\). The true field \(U(r,s)\) continues on punctured real space. It agrees with the physical rival field on the entire rival exterior punctured at the origin. Its normal derivative consequently vanishes on any rival boundary patch away from that origin. Recorded earlier, one such zonal column makes every rival invariant under rotations about the incident axis. [Sphere continuation](modes.md) · [Single-column symmetry](zonal-data.md)

## Experiment 1. Complex bounds along an algebraic meridian

In dimension three the meridian continuation is single-valued and holomorphic on \(\{(r,s)\in\mathbb C^2:r\ne0\}\), and has the form
\[
 U(r,s)=e^{is}+ \frac{e^{ir}}r A(1/r,s/r),\qquad
 A(0,\mu)=F(\mu).
\]
Here \(F\) denotes the zonal far-field amplitude in the convention \(u^s=e^{ir}F/r+O(r^{-2})\). For \(|q|\le 1\) there are constants, depending only on \(x\), with
\[
 |A(q,\mu)|+|A_q(q,\mu)|+|A_\mu(q,\mu)|
 \le C_x\exp(C_x|\mu|).
\]
To see this, use the expansion of the incident wave in Legendre polynomials and the exact outgoing spherical Hankel formula \(h_l(r)=(-i)^{l+1}e^{ir}p_l(i/r)/r\). The amplitude in degree \(l\) is a constant phase times \((2l+1)j_l'(x)/h_l'(x)\), multiplied by \(p_l(iq)P_l(\mu)\). At fixed \(x>0\) the magnitude of its constant coefficient is bounded by
\[
 C_x(2l+1)\frac{x^{2l+1}}{(2l+1)!!(2l-1)!!}
\]
by fixed-argument large-order Bessel asymptotics and the derivative recurrences. All denominators are nonzero on the positive real axis by the Wronskian. For the degree-\(l\) Bessel polynomial \(p_l(t)=\sum_{m=0}^l c_m t^m\), \(c_m=(l+m)!/[2^m m!(l-m)!]\). Its leading coefficient is \((2l-1)!!\), and \(c_{l-j}/c_l\le 1/j!\): multiply the factors \(2(l-h)/(2l-h)\le1\) for \(0\le h<j\). On \(|q|\le2\) this gives \(|p_l(iq)|\le e\,2^l(2l-1)!!\), and the same calculation works on any fixed larger \(q\)-disk with modified constants. The Laplace integral for \(P_l(\mu)\) bounds its modulus by \((2|\mu|+1)^l\), also for complex \(\mu\) by polynomial continuation. Since \((2l-1)!!\ge l!\), summation gives the exponential bound and local holomorphy, and Cauchy estimates on fixed disks give the derivative bounds. [Spherical Hankel formulas](https://dlmf.nist.gov/10.49) · [Large-order estimates](https://dlmf.nist.gov/10.19) · [Legendre Laplace integral](https://dlmf.nist.gov/14.12)

Move the polynomial patch off the axis. A generic meridian plane cutting the patch has a nonzero restricted polynomial \(P(\rho,s)\), with \(\rho\) a signed transverse coordinate. Indeed the patches span an open interval of azimuths; a nonzero polynomial cannot vanish on all those planes. The even polynomial \(P(\rho,s)P(-\rho,s)\) becomes a nonzero polynomial in \((r,s)\) after \(\rho^2=r^2-s^2\). Thus some meridian subarc lies on an irreducible algebraic curve \(C\) in those coordinates. One can choose an arc away from intersections and singular points of the finitely many distinct factors. If \(r\) is nonconstant on \(C\), take a subarc away from critical points of this projection, so \(s=S(r)\) there. The normal to the meridian surface is proportional to \(\nabla s-S'\nabla r\). Since \(\nabla r\cdot\nabla s=\mu\), the Neumann condition becomes
\[
  (\mu-S')\,U_r+(1-\mu S')\,U_s=0. \tag{1}
\]
Both partial derivatives here are with the other coordinate held fixed. Define \(U^*(r,s)=\overline{U(\bar r,\bar s)}\). The same equation holds for \(U^*\) on the original real wall, and hence for both fields along the complex curve by holomorphic continuation. More precisely, on the compact normalization of the projective completion of \(C\), the coordinates \(r,s\) and \(S'=ds/dr\) are meromorphic. Remove their finitely many poles, the zeros of \(r\), and any ramification points as needed. The remaining surface is connected and the identity theorem propagates (1) from the real arc over it.

**What worked.** The three-dimensional outgoing radial functions are elementary exponentials times polynomials in \(1/r\). This allows complex continuation around the entire punctured \(r\)-plane without radiation-branch choices. Continued Neumann data give two distinct identities, for \(U\) and \(U^*\).

**Where it stops.** A general smooth or analytic wall need not continue along a complex curve with meromorphic coordinate functions on a compact normalization. The argument needs access to a controlled branch at infinity.

## Experiment 2. Remove all nonconstant radial branches

Suppose \(r\) is nonconstant. First consider the exceptional identity \(1-\mu S'\equiv0\). It gives \(S^2-r^2=\text{constant}\), which makes \(\rho^2\) constant on the original patch. The constant transverse radius is positive away from the axis. The conic is irreducible and has a place with \(S=r+O(1/r)\). At this place \(\mu-S'\not\equiv0\) since both coefficients could vanish identically only on \(s=\pm r\), the axis. Thus (1) gives \(U_r=0\), contrary to \(r e^{-ir}U_r\to iF(1)\ne0\) as \(r\to+\infty\) on that branch. Nonvanishing of the forward amplitude follows from the strict optical theorem used below.

Otherwise take any place with \(r\to\infty\), which exists by meromorphic surjectivity. Let \(t\) be a local uniformizing parameter tending to zero, so \(r,s,\mu,S'\) are meromorphic there. If \(D=S-r\) has a pole, choose a ray in the \(t\)-plane on which \(-\Im D\ge c|D|\to\infty\) by its leading Laurent term. Then \(\mu=1+D/r=o(|D|)\). In (1) the incident contribution has modulus \(|1-\mu S'|\cdot|e^{is}|\). Its algebraic prefactor has at most a finite-order zero. All scattered terms are bounded by \(|e^{ir}|\) times a power of \(|t|^{-1}\) times \(\exp(C_x|\mu|)\), by Experiment 1 and the chain rule. The incident-to-scattered upper-bound ratio tends to infinity by \(|e^{i(s-r)}|=e^{-\Im D}\). This contradicts (1).

It remains that \(D\) is bounded at the place. Write \(S=r+C+o(1)\) and \(S'=1+o(1/r)\), differentiating the Puiseux expansion. Take a lift with \(r\to+\infty\) real along this same place (in a suitable coordinate \(r=t^{-m}\)). Then
\[
 \mu-S'=C/r+o(1/r),\qquad 1-\mu S'=-C/r+o(1/r).
\]
Here \(U_r=O(1/r)\) while \(U_s=i e^{is}+O(1/r^2)\); \(e^{is}\) is bounded above and away from zero. Multiplication of (1) by \(r\) forces \(C=0\). Thus the only remaining possibility approaches the forward, grazing configuration \(\mu\to1,\ S-r\to0\).

At this place the explicit expansion gives
\[
 \lim_{r\to+\infty}r\,U_r/U_s=F(1),\qquad
 \lim_{r\to+\infty}r\,U_r^*/U_s^*=\overline{F(1)}.
\]
For example, with \(q=1/r\) and \(\mu=s/r\),
\[
 U_r=\frac{e^{ir}}r \left[iA-\frac{A+\mu A_\mu}{r}-\frac{A_q}{r^2}\right],\qquad
 U_s=i e^{is}+\frac{e^{ir}}{r^2}A_\mu .
\]
The starred representation has \(e^{-ir},e^{-is},-i,A^*\) instead. Thus the limits hold on complex Puiseux sheets as well as on a real one. Both \(U_s,U_s^*\) are nonzero near this limit. The two equations (1) require \(U_r/U_s=U_r^*/U_s^*\) wherever their two meromorphic coefficients do not vanish simultaneously. Points with \(\mu-S'=0\) and \(1-\mu S'\ne0\) already contradict \(U_s\ne0\); simultaneous zeros are isolated unless the curve is the excluded axis \(s=\pm r\). Consequently \(F(1)\) must be real.

But the three-dimensional optical theorem in the above convention is \(\Im F(1)=(4\pi)^{-1}\int_{S^2}|F(\omega)|^2\,d\omega>0\) at normalized \(k=1\). The integral is nonzero since otherwise the scattered field vanishes, while the incident wave alone has nonzero normal derivative at a sphere pole. A direct flux derivation is recorded in the [forward-amplitude audit](intensity-symmetry.md). This concludes the contradiction.

**What worked.** Exponential growth excludes a pole of \(S-r\). The relative order of the incident and radiated derivatives removes a nonzero constant limit. Finally the forward optical theorem excludes the remaining bounded zero-limit branch, where the two complex phases have identical exponential scale.

**Where it stops.** The single unstarred condition on a grazing branch does not by itself yield the contradiction. It could describe complex trajectories of the gradient. Reality of the original physical wall supplies the second condition.

## Experiment 3. From a constant-radius patch to the whole wall

The preceding argument leaves only \(r=b>0\). The radial Neumann trace of the continued field vanishes on the whole sphere \(r=b\) by real analyticity in angle. If \(b\ne x\), each angular coefficient \(R_l(r)\) of the true total field satisfies \(R_l'=0\) at both ends of the interval between \(b\) and \(x\). In the radial equation multiply by \(r^2\overline{R_l}\) and integrate by parts; for \(l(l+1)>\max(b,x)^2\) the positive integral of \(r^2|R_l'|^2+(l(l+1)-r^2)|R_l|^2\) must vanish. Thus each such \(R_l\) vanishes identically, contrary to the nonzero regular incident component and the regular/outgoing Wronskian. Therefore \(b=x\).

On the original connected component, the coincidence of the meridian germ with the true sphere extends globally. Away from the axis the meridional field obeys \(\Delta v+\rho^{-1}\partial_\rho v+v=0\) in \((\rho,s)\). At a limiting common point the two \(C^2\) meridians have the same tangent. The [analytic hard-wall germ lemma](planar-wall-germs.md) applies to this meridional equation verbatim: choose a nontrivial real phase with value zero at that point; its leading positive-degree Taylor polynomial is still harmonic, and the gradient tangency ODE is unchanged. The local wall germ is unique for the limiting tangent, so coincidence propagates from the patch to the full off-axis spherical meridian. Rotation and closure give the whole sphere. Compact smooth connected embedded surfaces containing this entire sphere coincide with it, by equal dimensionality and connectedness. [Meridional propagation and axis endpoints](sphere-center.md)

**What worked.** A single local algebraic patch on a component determines that whole connected wall. An algebraic equation for its remaining points is unnecessary.

**Where it stops.** A separate connected component having no algebraic patch is not tested by the hypothesis. This distinction matters for rivals consisting of the true sphere plus another exterior component.

## Experiment 4. Odd-dimensional extensions and the forward phase

The same theorem holds at **every frequency in dimensions \(N=3,7,11,\ldots\)**. For \(N=5,9,13,\ldots\) the proof applies whenever the standard outgoing spherical amplitude has \(\Im F(1)\ne0\); the sizes failing this data-dependent test form a discrete set in \((0,\infty)\).

Put \(\alpha=(N-2)/2\) and \(p=(N-1)/2\), an integer for odd \(N\). The outgoing radial function is \(r^{-\alpha}H_{l+\alpha}^{(1)}(r)\), a degree-\(l+p-1\) spherical Hankel polynomial times \(e^{ir}r^{-p}\) and a degree-dependent constant phase. In the representation \(W=e^{ir}r^{-p}A(1/r,\mu)\), Gegenbauer polynomials replace Legendre polynomials. The uniform estimates of Experiment 1 still hold. In detail, the outgoing coefficient has order
\[
 O_x\!\left((l+\alpha)(x/2)^{2(l+\alpha)}
 /[\Gamma(l+\alpha)\Gamma(l+\alpha+1)]\right).
\]
Multiplying by the Bessel polynomial bound \(C^l(2l+2p-3)!!\) leaves \(O_x(C_x^l(1+l)^b/l!)\) for some fixed \(b\), by gamma ratios. The Gegenbauer recurrence bounds \(|C_l^\alpha(\mu)|\le [C_\alpha(1+|\mu|)]^l\) by induction. The resulting bound is exponential in \(|\mu|\) after slightly increasing its constant; the Cauchy derivative estimates again apply. The polynomial-patch reduction still works: if every meridian plane through a nonempty open transverse angular patch annihilated the polynomial identically, their union would contain an open subset of ambient space, contradicting properness of the polynomial hypersurface.

The algebraic identities (1) contain no dimension-dependent factor. The estimates in the bounded-\(S-r\) case now have \(U_r=O(r^{-p})\), \(U_s=i e^{is}+O(r^{-p-1})\), still sufficient to force \(S-r\to0\). The two limits in Experiment 2 use the multiplier \(r^p\) in place of \(r\) and again force \(F(1)\) to be real. The meridional wall-germ lemma gains \((N-2)/\rho\) in the first-order term, as in the [dimension-independent propagation proof](sphere-center.md).

For the forward phase a direct partial-wave calculation avoids a convention-dependent optical-theorem statement. Let \(b_l\) be the ratio of the \(x\)-derivatives of \(x^{-\alpha}J_{l+\alpha}(x)\) and \(x^{-\alpha}H_{l+\alpha}^{(1)}(x)\). Then, for \(C_N>0\),
\[
 F(1)=-C_N e^{-i\pi p/2}
     \sum_{l\ge0}(l+\alpha) C_l^\alpha(1)b_l .
\]
This follows by cancellation of the incident degree phase with the Hankel degree phase. Each weight is positive. Also \(\Re b_l=|b_l|^2\ge0\), strictly positive at all sufficiently large degrees. Thus \(\Re(e^{i\pi p/2}F(1))<0\). For \(p\) odd this forces \(\Im F(1)\ne0\), as required at all sizes.

For \(p\) even the same inequality controls the real part. However, \(\Im F(1)\) is real analytic in \(x>0\) and does not vanish identically. Real analyticity follows from uniform convergence on a small complex \(x\)-neighborhood of each positive \(x\): finitely many Hankel denominators stay nonzero by continuity and all high degrees are nonzero by uniform large-order asymptotics. For the low-frequency check write \(q_l\) for the ratio of derivatives with \(Y\) in the denominator. At small \(x\),
\[
 q_0\sim -\frac{\pi x^{2\alpha+2}}
 {2^{2\alpha+2}\Gamma(\alpha+1)\Gamma(\alpha+2)},\qquad
 q_1\sim -q_0/(2\alpha+1).
\]
These follow from the first two power-series terms for \(x^{-\alpha}J_\alpha(x)\) and the leading small-argument Bessel terms otherwise. Since \(b_l=q_l/(q_l+i)\), the first two imaginary parts are asymptotic to \(-q_0,-q_1\). Their weights are \(\alpha, 2\alpha(\alpha+1)\), giving a nonvanishing leading forward sum. The weighted tail \(l\ge2\) is \(O(x^{2\alpha+4})\). For this last estimate the Bessel series bounds the numerator derivative by \(C(l+1)x^{l-1}/[2^{l+\alpha}\Gamma(l+\alpha+1)]\). In the denominator, the normalized singular \(Y\)-factors and their adjacent orders are uniformly \(1+o_x(1)\) for \(l\ge2\) by the recurrence in [the center estimate](sphere-center.md); the radial derivative identity then gives a uniform lower bound \(c(l+2\alpha)2^{l+\alpha}\Gamma(l+\alpha)x^{-l-2\alpha-1}\). Summing the resulting degree ratios with the polynomial weights proves the tail bound. Since \(e^{-i\pi p/2}\) is real for even \(p\), \(\Im F(1)\ne0\) at all sufficiently small \(x\). Its zeros are therefore discrete. This is a deterministic exception criterion in the known sphere parameter.

**What worked.** The relative incident and radiated phases persist in all odd dimensions. Positive partial-wave forward weights give an unconditional contradiction in every dimension congruent to \(3\) modulo \(4\).

**Where it stops.** In dimensions congruent to \(1\) modulo \(4\), the strict forward optical identity alone does not imply the required nonzero imaginary part at every size. Even dimensions require a different monodromy argument because the Hankel functions no longer reduce to single-valued elementary radial factors.

## Experiment 5. Hankel monodromy settles every even dimension, including the plane

The theorem at the beginning of the note holds at all \(ka>0\) in every **even** dimension \(N\ge2\). In dimension two the true obstacle is a disk, and a rival need not be symmetric. Its local plane curve is already a meridian. The optical coefficient that enters the proof only needs to be nonzero, a fact valid in all dimensions.

Let \(\alpha=(N-2)/2\) be a nonnegative integer, \(p=(N-1)/2\), and \(\nu=l+\alpha\). For \(N=2\) the mode expansion uses \(\epsilon_l i^l T_l(\mu)\), with \(\epsilon_0=1,\ \epsilon_l=2\) for \(l>0\) and \(T_l(\cos\theta)=\cos(l\theta)\); the mirror symmetry here belongs to the *true* disk field. For \(N\ge4\) the Gegenbauer expansion above applies and the rival is axially symmetric. Restrict any putative algebraic patch to \((r,s)\) as before. It suffices to exclude an irreducible branch with nonconstant \(r\).

For the outgoing expansion \(W=U-e^{is}\), define \(V\) by using the same degree coefficients, angular polynomials and factors \(r^{-\alpha}\) while replacing every \(H_\nu^{(1)}(r)\) by \(J_\nu(r)\). Since all \(\nu\) and \(\alpha\) are integers, \(V\) is single-valued on \(r\ne0\). The logarithm in the exact integer-order \(Y_\nu\) formula shows that one positive winding of \(r\) around zero changes \(H_\nu^{(1)}\) by \(-4J_\nu\), independently of \(\nu\). The locally normally convergent modal series can be continued termwise on the cover of \(r\ne0\) (the bounds below give convergence on a compact part of each sheet; crossing a cut adds a convergent regular series). A small loop on the normalized algebraic curve around a pole of \(r\) of order \(m\ge1\) winds \(r\) around zero \(-m\) times. Continuing (1) around the loop and subtracting its initial value proves the same Neumann identity for \(V\), first locally and then on the entire punctured normalization. Consequently the choice of outgoing branch on *any* chart can be changed by an arbitrary number of \(r\)-windings: its difference is an integer multiple of \(4V\), already annihilated by the conormal. [Integer-order logarithmic series](https://dlmf.nist.gov/10.8.E1)

For clarity, here are estimates on the branch used to test a place at infinity. On any fixed \(r\) ray avoiding the negative imaginary axis, choose \(-\pi/2<\arg r<3\pi/2\). The standard outgoing factor after extracting \(\sqrt{2/(\pi r)}\,e^{ir-i\pi\nu/2-i\pi/4}\) from \(H_\nu^{(1)}(r)\) is
\[
 B_\nu(r)=\frac1{\Gamma(\nu+1/2)}
 \int_0^\infty e^{-t}t^{\nu-1/2}
       \left(1+\frac{it}{2r}\right)^{\nu-1/2}\,dt .
\]
One obtains the formula on the positive imaginary \(r\)-axis by the substitution \(t=(-ir)(v-1)\) in the standard \(K_\nu(-ir)\) integral over \(v\ge1\). The right hand side is analytic on the slit plane with the chosen argument, so continuation proves the representation there. On any closed angular subsector disjoint from the removed ray,
\(\left|1+it/(2r)\right|\ge c(1+t/(2|r|))\). For \(|r|\ge1\), both \(B_\nu\) and its derivative in \(q=1/r\) are bounded by \(C^{\nu+1}\Gamma(\nu+3)\) for a constant on the subsector. Indeed \((1+t/2)^{\nu+1}\le 2^{\nu+1}(1+t^{\nu+1})\), a \(q\)-derivative contributes at most \(C(\nu+1)t\) times the same bound, and the resulting gamma integrals satisfy this estimate by gamma duplication or Stirling. The finitely small orders are covered by the same lower bound, including \(\nu=0\). An increase in the exponential constant absorbs fixed polynomial factors of \(\nu\). For each fixed degree, \(B_\nu(r)\to1\) by dominated convergence. The estimates extend to any fixed lower bound \(|r|\ge r_0>0\) after increasing the constant. [Laplace representation](https://dlmf.nist.gov/10.32.E8) · [Hankel and modified Bessel connection](https://dlmf.nist.gov/10.27.E8)

The fixed-\(x\) coefficients decay as in Experiment 4; for \(N=2\) there is only the degree-independent angular weight \(\epsilon_l\) and the order is \(l\). Angular Gegenbauer or Chebyshev polynomials satisfy the exponential-in-degree bound used above. Thus in each such subsector \(W=e^{ir}r^{-p}A(q,\mu)\) with \(|A|+|A_q|+|A_\mu|\le C\exp(C|\mu|)\). For bounded \(\mu\) the limit \(A(0,\mu)=F(\mu)\) holds locally uniformly, by dominated convergence of the degree series. This argument does not assert that \(A\) is holomorphic *at* \(q=0\). It provides the required asymptotics and derivative bounds as it is approached in a sector. On real \(r>0\), the analogous incoming bounds for \(H_\nu^{(2)}\) follow by conjugation of its radial factor.

At a place where \(S-r\) has a pole choose a favorable ray as in Experiment 2, avoiding the finitely many excluded limiting \(r\)-directions by a slight change in the parameter angle. The sector estimates then give the same contradiction unless \(1-\mu S'\equiv0\). For that exceptional cylinder take its \(S=r+O(r^{-1})\) place and use \(U_r\ne0\) there since \(F(1)\ne0\). At a place where \(S-r\) is bounded the real-\(r\) order comparison from Experiment 4 forces \(S-r\to0\), and \(U_r/U_s=O(r^{-p})\).

On the grazing branch both \(U\) and \(V\) satisfy (1). Apart from isolated points its nonzero conormal and \(U_s\ne0\) therefore require \(V_r=(U_r/U_s)V_s\). Because \(J_\nu=(H_\nu^{(1)}+H_\nu^{(2)})/2\), on this branch the two far-field expansions along positive real \(r\to\infty\) give
\[
 V_s=O(r^{-p-1}),\qquad
 r^p V_r= i e^{ir}F(1)/2-i e^{-ir}G(1)+o(1),
\]
where \(G(1)\) is the limiting amplitude of the half incoming sum. The derivatives hold \(s\) or \(r\) fixed as in (1); in particular angular differentiation costs \(1/r\) in \(V_s\). The \(o(1)\) along \(\mu\to1\) follows from the uniform sector estimates. Hence \(e^{ir}F(1)/2-e^{-ir}G(1)\to0\). The sequences \(r=n\pi\) and \(r=n\pi+\pi/2\) force \(F(1)=0\). This contradicts the strict forward optical identity; equivalently the positive forward weights in Experiment 4 give a nonzero phased real part, with positive weights \(\epsilon_l\) in the plane. This excludes every nonconstant-\(r\) branch.

Once \(r=b\) is constant, the two-radius radial energy argument applies in any dimension with weight \(r^{N-1}\) and centrifugal eigenvalue \(l(l+N-2)\). In the plane local hard-wall germ uniqueness holds along the whole true circle including its intersections with the incidence line by using Cartesian coordinates and the regular planar equation. No symmetry assumption was made on the competing plane curve.

**What worked.** The logarithmic monodromy provides an entire regular standing wave that must share the hard wall. Its outgoing and incoming forward oscillations cannot both disappear at a grazing end. This yields the all-frequency result in even dimensions and includes a planar rival with no known symmetry.

**Where it stops.** Half-integer Hankel functions in odd dimensions have no corresponding additive monodromy. The remaining odd dimensions congruent to \(1\) modulo \(4\) retain the forward-amplitude test and its discrete exceptional set from Experiment 4.

## Experiment 6. Test the remaining odd-dimensional forward criterion

The [floating-point partial-wave calculation](odd-forward.py) sampled \(0.3\le ka\le120\) in dimensions 5, 9 and 13. It computes \(\Im\sum w_l b_l/\sum |w_l b_l|\) with \(w_l=(l+\alpha)C_l^\alpha(1)>0\), using downward recurrence for the regular half-integer Bessel factors and upward recurrence for the outgoing factors. In dimension 5 the normalized quantity ranged from \(-0.348\) to \(-0.0857\), in dimension 9 from \(-0.335\) to \(-0.0594\), and in dimension 13 from \(-0.329\) to \(-0.0402\).

**What worked.** All grid values had the same strict sign as the proven small-size asymptotic. There were no observed sign changes.

**Where it stops.** This is a finite grid in frequency and dimension, computed in floating point. It neither certifies the sign between samples nor establishes it at arbitrary frequency.
