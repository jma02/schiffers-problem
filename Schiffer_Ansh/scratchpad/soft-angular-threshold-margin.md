# One-wave exclusion beyond the first ball dipole eigenvalue

Scale a three-dimensional trial ball to \(B=B_1\), center zero, and remove the constant incident phase. Write \(k\) for the dimensionless original \(kR\), \(a=j_{3/2,1}\in(4.493409,4.493410)\) and \(b=j_{5/2,1}\in(5.7,5.9)\). Use one prescribed traveling plane wave \(I=e^{ikd\cdot x}\) and its measured outgoing part \(w\). Two distinct admissible \(C^2\) soft solids generating the column are called a collision. There is no requirement on the count of their components.

* If the measured outgoing expansion converges on and outside the trial ball and \(\sup_{r\ge1}|w|<1\), there is at most one generator for every \(k\le a+10^{-8}\).
* With the stronger absolute harmonic majorant \(A_F(1)<1\) from the [measured enclosure test](soft-fiber-binary-bound.md), the proof below gives at most one generator for every \(k\le a+3\cdot10^{-5}\). The [independent calculation](soft-ball-threshold-explicit.md) improves this last margin to 0.0005.
* With only a geometric enclosing ball, every collision at \(k\downarrow a\) forces its measured far field to be within \(O((k-a)^{3/5})\) of the full soft ball's at the same \(k,d\), in every fixed \(C^m\) observation norm. There is the same rate for the scattered field on a fixed sphere \(r>1\). This is a stability statement, without the amplitude hypotheses above.

The first two claims include unrestricted rivals: the indicated strict measured test itself places every possible generator strictly inside the ball by taking its farthest point. At and below \(a\), strict Dirichlet eigenvalue comparison already proves uniqueness. The gain above \(a\) comes from using the physical incoming and outgoing fields.

## Experiment 1. Use the field on the joint unbounded exterior

For two putative distinct generators in the ball let \(G\) be the unbounded component of their joint exterior, \(Q=G\cap B,\ \mu=|Q|\). Their total fields coincide on \(G\) by Rellich and continuation. There is a bounded connected discrepancy \(C\subset B\setminus G\) supporting a real three-dimensional subspace of \(H^1_0(C)\) with Rayleigh quotients at most \(k^2\), by the two independent real phases and the simple lower ground state. The fields used in this assertion live on one individual exterior, whereas the common exterior is the one used for the ensuing energy estimates. [Discrepancy trace and multiplicity](phase.md)

Zero-extend the common total \(U\) from \(G\) through its complement. On compact sets this is \(H^1\), with gradient zero almost everywhere in the filled region. Indeed all frontier points lie on one of the two compact smooth walls. Approaching from \(G\) gives the zero physical trace there using that wall's field. The physical field and its gradient have finite local \(L^2\) norms up to each individual smooth wall. Multiplication of \(U\) by a cutoff of its modulus from zero below \(\epsilon\) to one above \(2\epsilon\) gives a function vanishing in a relative neighborhood of the compact frontier on a fixed compact patch. Its zero extension is admissible, and it converges locally in \(H^1(G)\); the extra differentiated term has squared integral bounded by \(4\int_{0<|U|<2\epsilon}|\nabla U|^2\to0\). This justifies the Helmholtz energy identity using the zero extension even at touching or intersecting walls. Each measured enclosing ball has a free collar for each particular pair. For a bare geometric closed enclosure, use slightly larger balls with arbitrarily small increase of the dimensionless parameters and pass to the limit.

Write \(m=\int_B|U|^2,\ E=\int_B|\nabla U|^2\), let \(\Lambda\) be the outgoing spherical DtN map, and put \(g=(\partial_r-\Lambda)I|_{S^2}\). Green's formula gives
\[
 E-k^2m=\operatorname{Re}\langle\Lambda U,U\rangle_{S^2}
                 +\operatorname{Re}\int_{S^2}\overline g\,U.
\]
Here \(\operatorname{Re}\Lambda\le0\) follows from radial decrease of the spherical Hankel modulus. If posing the rough filled exterior problem independently, zero-extension makes its bounded-truncation energy space a closed subspace of \(H^1\), with compact \(L^2\) embedding. The shifted spherical form is coercive and radiation uniqueness follows from the imaginary flux, Rellich and connectedness of \(G\). The energy identity above only needs the already existing physical common field.

**What worked.** The collective field can be tested and zero-filled on an irregular joint exterior. **Limit.** The common far field is generally not the scattering field of either discrepancy eigenfunction zero-extended in the whole ball. Taking that extension in the energy identity would lose the physical forcing term.

## Experiment 2. Two dipole gradients force a small accessible volume

Let \(W\) be the three-dimensional discrepancy trial space extended by zero to \(B\). Intersect it with the orthogonal complement of the ball ground state. The resulting subspace has dimension at least two. For \(a\le k<b\), projection of that subspace into the degree-one ball eigenspace has trivial kernel because the next eigenvalue is \(b^2\). Choose two orthonormal dipoles \(g_i\) in its image and preimages \(f_i=g_i+h_i\) in \(W\), where \(h_i\) is orthogonal to the ground and dipole spaces. From \(\|\nabla f_i\|_2^2\le k^2\|f_i\|_2^2\) and \(\|\nabla h_i\|_2^2\ge b^2\|h_i\|_2^2\) it follows that
\[
   \int_Q (|\nabla g_1|^2+|\nabla g_2|^2)
     \le 2b^2\,\frac{k^2-a^2}{b^2-k^2}.                                      \tag{1}
\]
Indeed \(f_i=0,\ \nabla f_i=0\) almost everywhere on \(Q\). The same upper bound applies on all of \(B\setminus C\).

Represent the orthonormal dipoles as \(g_i=w(r)v_i\cdot\omega\) with orthonormal real vectors \(v_i\), and let \(\vartheta\) denote polar angle from the normal to their plane. Set \(w=c j_1(ar),\ c=\sqrt{3/(2\pi)}/|j_2(a)|,\ d_*=a\sqrt{3/(8\pi)}\). Radial and angular differentiation gives the sum of squared gradients
\[
           H=w'(r)^2\sin^2\vartheta+(w(r)/r)^2(2-\sin^2\vartheta).
\]
The product formula for \(j_1\), on factoring out its first zero at \(ar=a\), gives \(w(r)/r\ge d_*(1-r^2)\). Indeed the remaining factors decrease on \(0\le r\le1\), and their product at \(1\) is determined by \(j_1'(a)=-j_2(a)\). For \(r\ge7/8\), \(5\pi/4<ar<3\pi/2\), \(a<4.5\), and \(j_1(ar)\ge0\); hence \(|w'|=ca|j_0(ar)-2j_1(ar)/(ar)|\ge c/\sqrt 2>d_*\). Thus \(H<d_*^2t^2\) for \(0<t\le1/8\) requires \(r>1-t\) and \(\sin\vartheta<t\). The volume of these two boundary caps of thickness \(t\) is bounded by \(4\pi t^3\). Consequently whenever \(\mu\ge\mu_0>0\),
\[
  2b^2\,\frac{k^2-a^2}{b^2-k^2}
       \ \ge\ d_*^2t^2(\mu_0-4\pi t^3),
  \qquad 0<t\le1/8.                                                            \tag{2}
\]
Taking \(t=(\mu/(8\pi))^{1/3}\) when small gives \(\mu=O((k-a)^{3/5})\); first take \(t\) fixed arbitrarily small to see \(\mu\to0\). The dipole projections and gradient-sublevel argument were independently derived in the cavities worktree. [Bessel product and zero interlacing](https://dlmf.nist.gov/10.21), [Bessel norm integrals](https://dlmf.nist.gov/10.22)

**What worked.** The two dipoles' gradients vanish simultaneously only at two poles on the wall. Integrating the gradient error is stronger than integrating dipole intensities, which vanish all along the boundary sphere. **Limit.** Thin concentric annuli with tiny inner radius already have a repeated eigenvalue arbitrarily close above \(a^2\), as in the [earlier endpoint model](rough-squeeze-spectral-endpoint.md).

## Experiment 3. A bare-enclosure collision forces the actual ball column at a quantitative rate

For any \(C^1\) scalar \(H_0\) on the closed ball one has, by the divergence theorem applied to \(xH_0U\),
\[
 \left|\int_{S^2}H_0 U\right|\le\sqrt\mu
   \big(\|H_0\|_\infty\sqrt E+\|\operatorname{div}(xH_0)\|_\infty\sqrt m\big).  \tag{3}
\]
All mass and gradients are zero off \(Q\). At bounded \(k\) near \(a\), \(g\) has a smooth extension with both norms uniformly bounded: its spherical degree coefficients decay factorially by the regular plane-wave expansion and the Hankel Wronskian below. The ball Sobolev embedding and Hölder give \(m\le C\mu^{2/3}(E+m)\), so \(\sqrt m=O(\mu^{1/3}\sqrt E)\). For sufficiently small \(\mu\), apply (3) to the smooth extension of \(\bar g\) in the energy identity and absorb \(k^2m\). It follows that \(\sqrt E=O(\sqrt\mu)\). Equation (3) now gives \(O_{H_0}(\mu)\) for every smooth boundary moment.

Outside the ball the difference between \(w\) and the true ball's scattered field \(w_B\) is the outgoing solution with Dirichlet trace \(U\) at \(r=1\). At a fixed \(r>1\) its evaluation kernels on \(S^2\) have exponentially decaying angular coefficients \(h_\ell^{(1)}(kr)/h_\ell^{(1)}(k)\). The evaluation kernels for its far field have factorially decaying coefficients proportional to \(1/h_\ell^{(1)}(k)\). Their solid-harmonic extensions, also after any fixed number of observation derivatives, are uniformly bounded with the first derivatives used in (3). Therefore the measured far column and any fixed exterior-sphere trace are \(O_m(\mu)=O_m((k-a)^{3/5})\) from the full soft ball in \(C^m\), uniformly over pairs. Alternatively the Dirichlet spaces of the zero-filled \(G\)'s in a fixed truncation converge in the Mosco sense to the ball's exterior space: bounded-norm weak limits vanish in \(B\) by shrinking fluid volume and compact \(L^2\) embedding, and tests compactly supported outside \(\bar B\) recover on every \(G\). The energy argument gives the quantitative rate directly.

**What worked.** Compactness of the individual shapes is unnecessary. The chamber fills almost all the trial ball and the collective exterior field scatters like the full ball. **Limit.** The limiting ball is itself a legitimate one-wave scatterer. An arbitrary bare-enclosure column can approach its column, so this implication alone does not exclude every pair on an interval above \(a\).

## Experiment 4. A certified forward observation excludes collisions for the raw amplitude test

The [directed integer interval script](soft-ball-forward-margin.js) proves, for every \(4.49340\le k\le4.49350\),
\[
                |w_B((3/2)d)|>1.14.
\]
It sums the centered Dirichlet ball series \(-\sum_{\ell\ge0}(2\ell+1)i^\ell j_\ell(k)h_\ell^{(1)}(3k/2)/h_\ell^{(1)}(k)\) through degree 18, and uses the exact finite Bessel polynomials for the Hankel quotient after removal of the common unit factor \(e^{ik/2}\). For the absolute tail \(|h_\ell(3k/2)/h_\ell(k)|\le2/3\); for \(\ell\ge19\) the alternating regular series bounds \(|j_\ell(k)|\le k^\ell/(2\ell+1)!!\). The terms in the majorant of the tail decrease by at least a factor of eight.

Let \(K(x)\) be the regular solid-harmonic extension into \(B\) of the evaluation kernel at \((3/2)d\) with unit-sphere Dirichlet data. Its degree-\(\ell\) Legendre coefficient is \((2\ell+1)h_\ell(3k/2)/(4\pi h_\ell(k))\); multiplying each degree by \(r^\ell\) gives the extension. The script verifies \(\|K\|_\infty<3,\ \|\operatorname{div}(xK)\|_\infty<20\) for \(k\le4.5\). Similarly the extension of the incident forcing \(g\) has the bounds \(34,230\): by the Wronskian its coefficient modulus is \((2\ell+1)/(k|h_\ell(k)|)\). The kernel estimates use the exact positive coefficients of \(z^2|h_\ell(z)|^2\) and their leading term for tails. The squared quotient \(|h_\ell(Rk)/h_\ell(k)|^2\) is increasing in \(k\) for \(R>1\): after removing \(R^{-2}\) it is the average of \(R^{-2j}\) under weights proportional to \(a_jk^{-2j}\), \(a_j>0\). Increasing \(k\) shifts these weights toward smaller \(j\). [Finite spherical Hankel formulas](https://dlmf.nist.gov/10.49)

Under the raw test the trace of \(U\) on \(S^2\) has modulus at most two. Write \(M=\sup_Q|U|\), finite for each given pair. Kato's inequality in \(Q\) gives \(-\Delta|U|\le k^2|U|\). Compare with \(2+k^2M\int_Q(4\pi|x-y|)^{-1}dy\) by the ordinary weak maximum principle. The positive part of the difference has zero trace, with the compact-support truncation as in Experiment 1. The largest possible Newton integral at fixed volume is attained by the ball centered at \(x\). Thus
\[
              M\le \frac{2}{1-\tfrac12k^2(3\mu/(4\pi))^{2/3}}
\]
when the denominator is positive. If \(\mu\le0.00075,\ k\le4.5\) this gives \(M<2.1\). Apply (3) to \(\bar g\) and use \(m\le M^2\mu\). The energy identity for \(y=(E/\mu)^{1/2}\) gives \(y^2\le k^2M^2+34y+230M\), hence \(y<47\). But (3) applied to \(K\) would give
\[
       |w((3/2)d)-w_B((3/2)d)|\le(3\cdot47+20\cdot2.1)\mu<0.14,
\]
contradicting \(|w|<1\) at this exterior point. Consequently a collision passing the raw test requires \(\mu>0.00075\). In (2) put \(t=(0.00075/(8\pi))^{1/3}\). With the certified brackets for \(a,b\), its lower bound exceeds \(8\cdot10^{-7}\) whereas \(0\le k-a\le10^{-8}\) makes its left side less than \(5.3\cdot10^{-7}\). This proves the first extended interval.

**What worked.** The scattered component of the exact dipole-threshold ball exceeds the incident amplitude in the forward direction at a strictly exterior point. One such observation and the sphere energy identity suffice. **Limit.** The exterior modulus bound used here is a measured condition. No bound on \(\sup|w|\) follows from geometry alone.

## Experiment 5. The absolute harmonic certificate forces a larger fluid volume

If \(A_F(1)<1\), the sum of the degree-by-degree sup majorants of \(w|_{S^2}\) is less than one. The harmonic coefficients of \(\bar I\) then imply
\[
 \operatorname{Re}\int_{S^2}\bar I\,U\ge4\pi\big(1-\sup_\ell|j_\ell(k)|\big)\ge 8\pi/3
\]
for \(a\le k\le a+3\cdot10^{-5}\). Indeed the integral of \(\bar I w\) is bounded by \(4\pi\sup_\ell|j_\ell(k)|\,A_F(1)\) from orthogonality and the addition formula. For \(\ell\ge4\) one has \(|j_\ell(k)|\le(2\ell+1)^{-1/2}\le1/3\) by the unit mean-square plane wave identity. At \(a\), \(j_1=0,\ |j_0|=j_2=1/\sqrt{1+a^2}\), \(j_3=5/(a\sqrt{1+a^2})\). The derivative bound \(|j_\ell'|\le1/2\) from the Legendre integral and the bracket for \(a\) keep the first four orders below \(1/3\) here.

If instead \(\mu\le0.07\), the same Newton comparison gives \(M\le6\) since \(k\le4.5\). A convenient forcing bound is \(\|g\|_{L^2(S^2)}<40\). Indeed orthogonality gives its squared norm \(4\pi\sum_{\ell\ge0}(2\ell+1)/(k^2|h_\ell(k)|^2)\). Through degree 10 the sum without \(4\pi\) is at most \(121\) since \(k|h_\ell(k)|\ge1\). Beyond degree 10 use \(1/(k|h_\ell(k)|)\le k^\ell/(2\ell-1)!!\), whose degree-10 value is less than one and whose subsequent ratio is below \(1/4\) for \(k\le4.5\). This bounds the full sum by \(125\). The energy and \(\|\operatorname{tr}U\|_2\le2\sqrt{4\pi}<7.1\) give \(E\le4.5^2\cdot36\cdot0.07+40\cdot7.1<336\). In (3) take \(H_0=\bar I\); this bounds the demodulated integral by \(\sqrt{336\cdot0.07}+(3+4.5)6\cdot0.07<8<8\pi/3\). Thus \(\mu>0.07\). Set \(t=1/8\) in (2). Its right side exceeds \(0.0017\) while the left side is below \(0.00155\) throughout \(0\le k-a\le3\cdot10^{-5}\). This proves the second interval.

**What worked.** Demodulating the sphere trace uses the angular spread of the traveling wave, which is unavailable for a single real standing mode. The absolute majorant makes this reading large and the chamber cannot leave sufficient fluid volume for it. **Limit.** The constants deliberately use simple enclosures. The other worktree derives a larger margin with sharper trace control.

## Experiment 6. The leading angular pattern consists of two nonnegative antipodal responses

This part uses only geometric enclosure. Write \(\delta=k-a\), and let \(p\) be a unit normal to the plane of the two projected dipoles in Experiment 2. Uniformly in \(p\), their gradient intensity \(H\) dominates \(c\,\operatorname{dist}(x,\{p,-p\})^2\) on \(\bar B\). On \(r\ge7/8\) this follows from the lower bounds for \(w/r,w'\) and \(|x\mp p|^2=(1-r)^2+2r(1\mp\cos\vartheta)\). On the smaller ball \(w/r\) is bounded below. Therefore \(\int_Q\operatorname{dist}(x,\{p,-p\})^2=O(\delta)\).

Denote by \(K_\infty(\hat x,\omega)\) the ordinary outgoing unit-ball Dirichlet-to-far-field kernel at this \(k\), with area measure \(d\omega\). At an actual collision there are real numbers \(\tau_\pm\ge0\) with \(\tau_\pm=O(\delta^{3/5})\) such that for every fixed observation derivative order \(m\)
\[
 F-F_B=\tau_+g(p)K_\infty(\,\cdot\,,p)
       +\tau_-g(-p)K_\infty(\,\cdot\,,-p)+O_{C^m}(\delta^{4/5}).               \tag{4}
\]
Here \(g=(\partial_r-\Lambda)I\) is precisely the conormal of the physical Dirichlet ball total with normal pointing out of the solid. All kernels and \(g\) are known at the prescribed \(k,d\). Thus a data column whose difference from the ball lies too far from every such two-point pattern excludes a collision, including when the amplitude test fails.

For the proof, solve the auxiliary problem on the **filled common** geometry with any smooth spherical forcing \(f\) in place of \(g\), and write \(u_f,t_f\) for its zero-filled interior total and sphere trace. Take the closed energy space generated in the ball by smooth functions vanishing in a neighborhood of the filled solid, with free trace on the rest of the measuring sphere. The modulus truncations in Experiment 1, followed by smooth approximation, put the physical common total in exactly this space, including where a true wall coincides with the sphere. The small-volume inequality \(m\le C\mu^{2/3}E\) and the outgoing DtN estimate give coercivity on the subspace vanishing on the solid. Thus the auxiliary solutions exist, for instance by the complex Lax–Milgram theorem on that closed energy space. This introduces no additional measured incident waves. The proof of Experiment 3 gives \(E_f=O(\mu),\ m_f=O(\mu^{5/3})\), with uniform constants for smooth forcings in a bounded set. If a smooth sphere test \(h\) vanishes at \(p,-p\), a uniform smooth extension into the ball obeys \(|h(x)|\le C\operatorname{dist}(x,\{p,-p\})\). In the divergence formula the term differentiated on \(u_f\) is at most \(C\sqrt{\delta E_f}\); the other is \(O(\sqrt{\mu m_f})\). Hence
\[
                         \int h\,t_f=O(\delta^{4/5}).                            \tag{5}
\]

Choose smooth real angular cutoffs \(\psi_\pm\) supported in two disjoint fixed-radius caps about \(\pm p\), each equal to one in a smaller cap. Their norms can be uniform under rotations. The complex bilinear response \(L(f,h)=\int h t_f\) is symmetric by Green's identity, since the outgoing sphere DtN is symmetric for the bilinear pairing. Let \(M_{ij}=L(\psi_i,\psi_j)\). Interpolation of both smooth tests at \(p,-p\) and (5), using symmetry for the first test, gives
\[
       L(g,h)=\sum_{i,j}g(p_i)M_{ij}h(p_j)+O_h(\delta^{4/5}).
\]
Initially every \(M_{ij}=O(\mu)\). Each real diagonal part is nonnegative by the energy coercivity on the actual response, tested against itself with real forcing \(\psi_i\). Its imaginary part has magnitude \(k\) times the squared far-field \(L^2\) norm of the outgoing exterior solution with trace \(t_{\psi_i}\), by the usual outgoing flux identity. That entire far field is \(O(\mu)\) by Experiment 3 applied to this smooth forcing, so \(\operatorname{Im} M_{ii}=O(\mu^2)\).

For completeness the off-diagonal terms also gain the full remainder power. First \(\|t_f\|_{H^{-1/2}(S^2)}=O(\mu^{5/6})\). Indeed extend an arbitrary \(H^{1/2}\) test to \(H^1(B)\), bounded also in \(L^6(B)\), in the divergence identity. The term with \(\nabla u_f\) is bounded by \(C\mu^{1/3}\sqrt{E_f}\|h\|_{H^{1/2}}\); terms differentiating the test are bounded by \(C\sqrt{m_f}\|h\|_{H^{1/2}}\). The identity follows for these test functions by smooth density.

Use \(u=u_{\psi_+}\), take a smooth extension \(\chi\) of \(\psi_-\) to the ball and test with \(\chi^2 u\). There is zero boundary forcing contribution because the supports are disjoint. The outgoing multiplier is
\[
    \Lambda=-1-\Lambda_{\mathrm{harm},\mathrm{int}}+\mathcal R,\qquad
    \mathcal R:H^{-1/2}(S^2)\longrightarrow H^{1/2}(S^2)
\]
uniformly for these \(k\). Indeed its remainder in degree \(\ell\ge1\) is \(k h_{\ell-1}(k)/h_\ell(k)=O((1+\ell)^{-1})\) by the spherical recurrence: \(|h_{\ell-2}/h_{\ell-1}|\le1\) follows from the positive squared-modulus polynomial, giving the ratio bound in every sufficiently large degree. Finitely many degrees are harmless. For the harmonic extension \(v\) of \(t=t_{\psi_+}\), its \(r^\ell\) series gives \(\|v\|_{L^2(B)}\le C\|t\|_{H^{-1/2}}\). Its weak Green formula yields
\[
 -\operatorname{Re}\langle \Lambda_{\mathrm{harm},\mathrm{int}}t,\chi^2t\rangle
     =-\|\nabla(\chi v)\|^2+\int|\nabla\chi|^2|v|^2
     \le C\|t\|_{H^{-1/2}}^2 .
\]
The scalar multiplier \(-1\) contributes nonpositively and the bounded remainder contributes at most \(C\|t\|_{H^{-1/2}}^2\). Localizing the weak energy identity now gives
\[
 \|\nabla(\chi u)\|_{L^2(B)}^2
    \le C\big(m_f+\|t\|_{H^{-1/2}}^2\big)=O(\mu^{5/3}).
\]
Applying the divergence formula to \(\chi u\) with constant sphere test gives \(|M_{+-}|=O(\mu^{4/3})=O(\delta^{4/5})\). Set \(\tau_i=\operatorname{Re}M_{ii}\). Substituting \(h=K_\infty(\hat x,\cdot)\), also after observation derivatives, proves (4). The same formula holds for fixed strictly exterior observation points with their outgoing evaluation kernels.

**What worked.** Spectral saturation localizes the fluid at two antipodal boundary points. Reciprocity, positivity of the small-volume response and localization of its forcing give a known phase and a nonnegative leading coefficient at each pole. **Limit.** Both weights may be smaller than the remainder; no nonzero normalized limit of the weights is asserted.

## Experiment 7. A genuine outer-column example saturating the three-fifths rate

Fix a pole \(p\) where the threshold ball conormal \(g(p)\ne0\). Such a point exists by exterior Cauchy uniqueness for the traveling wave. For small \(s>0\) replace the ball radius \(1\) by
\[
       1-s\eta\big((1-\omega\cdot p)/s^2\big)
\]
where \(\eta\ge0\) is a smooth cutoff, positive and constant near zero with compact support in \([0,1)\) on this half-line. Denote this true soft solid with an inward dimple by \(D_s\), and place a second soft solid \(B_{s^2}(0)\) inside. The region \(Q_s=B\setminus\overline{D_s}\) has volume comparable to \(s^3\), lies within \(O(s)\) of \(p\), and contains a fixed-shape cap-scale ball patch touching the unit sphere.

In the axially symmetric shell \(D_s\setminus\overline{B_{s^2}}\), take its lowest Dirichlet eigenvalue \(k_s^2\) in azimuthal order one. Rotation and reflection give two independent real eigenfunctions; the positive ground state is lower. Use the ball order-one mode orthogonal to \(p\) multiplied by axis-preserving cutoffs removing balls of radii \(Cs\) at \(p\) and \(2s^2\) at the center. The original mode is \(O(s^2)\) in the first removed neighborhood (both its trace and its gradient vanish at \(p\)) and \(O(s^2)\) in the second one by ordinary linear vanishing at the center. The Dirichlet Rayleigh defect of the cutoff mode from \(a^2\) is exactly the integral of the squared cutoff gradient times squared mode divided by its retained squared norm. The two costs are \(O(s^5)\) and \(O(s^6)\), respectively. Thus \(k_s-a=O(s^5)\). Conversely (1)–(2) require \(k_s-a\gtrsim s^5\) because \(Q_s\) is disjoint from this shell and has volume comparable to \(s^3\). This lower estimate uses only the spectral shell.

The actual one-wave far field of \(D_s\) at \(k_s\) differs from the full ball's at \(k_s\) by an amount comparable to \(s^3\), even in \(L^2\). For the upper estimate apply the physical energy argument to \(Q_s\). For the lower one, write the response norm \(\|u\|_{\mathcal H}^2=\|\nabla u\|_2^2+\|\operatorname{tr}u\|_{H^{1/2}}^2\). On this small-volume room the sphere variational form is uniformly coercive and bounded in this norm. Indeed \(-\operatorname{Re}\Lambda\) is bounded below uniformly by a positive constant times the \(H^{1/2}\) norm squared, by radial decrease and the high-degree decomposition in Experiment 6. Choose a smooth bump of unit size on radius \(c s\) about \(p\), supported sufficiently close to \(p\) that its support on the inner side of the trial sphere is entirely in the dimple. Its real nonnegative trace has integral comparable to \(s^2\), while its energy norm is \(O(s^{1/2})\) by three-dimensional scaling and the usual trace estimate on the full ball. For the physical forcing the bump therefore has pairing of modulus \(\gtrsim s^2\), since the conormal is smooth and \(g(p)\ne0\). Boundedness of the form forces \(\|u\|_{\mathcal H}\gtrsim s^{3/2}\); coercivity then gives \(\operatorname{Re}\int \bar g\,t\gtrsim s^3\).

For any fixed smooth test whose value vanishes at \(p\), (3) restricted to this one room improves to \(O(s^4)\): its undifferentiated coefficient is \(O(s)\) throughout \(Q_s\), and \(\sqrt{\mu m}=O(s^4)\). Hence the preceding lower bound forces \(|\int t|\gtrsim s^3\). The entire far residual is \(K_\infty(\cdot,p)\int t+O(s^4)\) uniformly by the same estimate. This kernel is nonzero, as is evident already from its constant spherical harmonic coefficient. This proves the matching lower bound. The data on the closing portion of the trial sphere have zero trace; the weak identities also follow from a slightly larger free sphere by a limit.

**What worked.** An actual traveling-wave outer column, two genuinely smooth nested walls and a repeated inner-shell eigenfrequency exhibit far-field variation of order exactly \((k_s-a)^{3/5}\). Thus stronger uniform powers cannot be obtained from these three inputs alone. **Limit.** The small centered inner ball's column tends to zero, whereas the dimpled outer column tends to the nonzero full-ball column. This family does not produce equal data.

## Experiment 8. Dimension dependence and a raw-amplitude interval in the plane

In any dimension let \(a_n=j_{n/2,1}\) and let \(b_n>a_n\) be the next distinct ball Dirichlet wave number. The projection proof of (1) is unchanged. The first excited dipoles have radial factor \(w_n\) positive on \((0,1)\), with \(w_n/r\) positive also at zero and a simple zero of \(w_n\) at the wall. For a chosen two-dimensional plane of dipoles \(P\) their gradient sum is
\[
       w_n'^2 |\Pi_P\omega|^2+(w_n/r)^2(2-|\Pi_P\omega|^2).
\]
It is bounded below away from the wall. Near the wall its lower bound is a constant times \((1-r)^2+|\Pi_P\omega|^2\). If \(n\ge3\), the vanishing locus is the boundary great sphere \(S^{n-3}\) perpendicular to \(P\), with sublevel tubes of halfwidth \(t\) and ambient volume \(O(t^3)\). Therefore \(\mu=O((k-a_n)^{3/5})\) as in dimension three. In dimension two \(P=\mathbb R^2\), and the gradient sum is bounded below everywhere. Thus \(\mu=O(k-a_2)\). The energy and smooth-trace estimates of Experiment 3 work in every dimension: use \(m=O(\mu^{2/n})(E+m)\) for \(n>2\) and any fixed positive exponent below one for \(n=2\), by the bounded-domain Sobolev embeddings. The spherical DtN has nonpositive real part by Nicholson's formula including the prefactor \(r^{-(n-2)/2}\). Every bare-enclosure collision therefore forces full-column convergence to the ball at rate \(O((k-a_n)^{3/5})\) for \(n\ge3\) and \(O(k-a_2)\) for \(n=2\).

These estimates also give a strict positive enlargement of the absolute-harmonic-majorant threshold in every dimension. For the true ball at its wall \(w_B=-I\). Let \(p_\ell\) be the fraction of the plane-wave spherical \(L^2\) mass in degree \(\ell\), and \(d_\ell\) its multiplicity. The absolute majorant for the ball is \(\sum_\ell\sqrt{d_\ell p_\ell}>1\), because \(\sum p_\ell=1\) and a nonconstant plane wave on the sphere occupies at least two degrees (indeed infinitely many). Already a finite partial sum exceeds one. Convergence of the full far columns implies convergence of those finitely many wall-mode coefficients to the ball values for a sequence \(k\downarrow a_n\). A sequence of collisions passing the majorant test is impossible. This argument controls the stronger test independently of whether a raw-amplitude overshoot has been verified in the given dimension.

For the planar disk the **raw** condition \(\sup_{r\ge1}|w|<1\) ensures uniqueness through \(k\le j_{1,1}+3\cdot10^{-6}\). Here \(a_2\in(3.831705,3.831707),\ b_2=j_{2,1}\in(5.1,5.2)\). To make the gradient bound explicit use \(w_2=cJ_1(a_2r)\), \(c=\sqrt{2/\pi}/|J_2(a_2)|\). For \(r\le3/4\) the Bessel product gives \(w_2/r\ge a_2\sqrt{2/\pi}(1-r^2)/2\), whose square exceeds \(0.4\). For \(r\ge3/4\), \(a_2r>2.87\), and \(J_0\) is decreasing on this interval by \(J_0'=-J_1\). The interval calculation gives \(J_0(2.87)<-1/6\) and \(|J_0(a_2)|=|J_2(a_2)|<1/2\), so \(|w_2'|=ca_2|J_0(a_2r)-J_1(a_2r)/(a_2r)|>1\). Thus \(H=w_2'^2+(w_2/r)^2>0.4\) globally.

The [same certified script](soft-ball-forward-margin.js) gives \(|w_B((3/2)d)|>1.04\) on \([3.831705,3.831711]\), the bounds \(2,15\) on the solid-harmonic forward kernel and its \(\operatorname{div}(xK)\), and \(30,200\) on the incoming forcing and its divergence extension. It uses the convergent cylindrical \(J_\ell\) power series, the logarithmic series for \(Y_0,-Y_0'=Y_1\), and forward recurrence for \(Y_\ell\). For \(\ell\ge25\) the ratio-growth factor of \(|H_\ell(3k/2)/H_\ell(k)|\) is at most \((2\ell/(3/2)+k)/(2\ell-k)\) by the Hankel recurrence and Nicholson monotonicity in the nonnegative order; the linearly weighted series therefore has a geometric upper tail. The small uncertainty in Euler's constant is certified by bounding the trapezoid error in the integral of \(1/x\).

If \(\mu\le0.0003\), apply Kato's inequality with \(v=(|U|-2)_+\in H^1_0(Q)\). Since \(\lambda_1(Q)\ge\pi j_{0,1}^2/\mu>12/\mu\), one has \(\|v\|\le(k^2/\lambda_1(Q))\|U\|\) and hence \(\sqrt m\le 2\sqrt\mu/(1-k^2/\lambda_1(Q))<2.01\sqrt\mu\). The positive-part test has the required zero trace also at the artificial circle, where \(|U|\le2\). The same energy and divergence estimates for \(y=\sqrt{E/\mu}\) give \(y^2\le k^2(2.01)^2+30y+200(2.01)\) and \(y<45\). The forward field difference would be at most \((2\cdot45+15\cdot2.01)\mu<0.04\), impossible. Thus \(\mu>0.0003\). The gradient lower bound implies the left side of (1) exceeds \(0.00012\), whereas the certified \(a_2,b_2\) brackets put it below \(0.000112\) for \(0\le k-a_2\le3\cdot10^{-6}\). This proves the claimed extension.

The spectral and physical powers are sharp for the information used here also outside three dimensions. For \(n>3\) place an inward groove of depth \(s\) on the angular tube \(|\Pi_P\omega|\lesssim s\) about the entire great \(S^{n-3}\), equal to a positive constant times \(s\) on a smaller tube. Keep rotation symmetry in \(P\), remove the same centered core, and use the azimuthal order-one trial. The groove volume is comparable to \(s^3\), both dipoles vanish to second order in the transverse variables there, and the shell eigenvalue cost is \(O(s^5)\) as before. A boundary bump on a small fixed patch of the great sphere, with transverse dimensions \(s,s\) at the wall and normal dimension \(s\), again has test energy norm \(O(s^{1/2})\) and forcing pairing \(\gtrsim s^2\). Choose \(P\) so that its perpendicular great sphere contains a prescribed nonzero-conormal point, and localize the fixed patch sufficiently there. The real energy pairing is then \(\gtrsim s^3\). For full-column \(L^2\) lower control, the traces divided by \(s^3\) are bounded on \(C^1\) tests by (3); a subsequential distributional limit is nonzero by that same \(g\) pairing. If the normalized far fields could tend to zero in \(L^2\), testing their individual spherical harmonics would annihilate every coefficient of this nonzero distribution, since each outgoing Dirichlet-to-far-field multiplier is nonzero. This is impossible. In dimension two use three identical inward dimples on a regular triangle of circle locations, choosing one with nonzero ball conormal. The two conjugate nontrivial characters of the cyclic order-three group give an exact double shell eigenvalue near \(a_2^2\). The ball order-one trial and invariant cutoffs cost \(O(s^2)\) because the mode is \(O(s)\) in a dimple of area \(O(s^2)\). The gradient lower bound supplies the reverse inequality. One dimple-scale forcing bump has energy norm \(O(1)\) and trace pairing \(\gtrsim s\), resulting in an actual outer-column change comparable to \(s^2\), by the same distributional lower-bound argument. The centered small core's column does not equal these outer columns.

**What worked.** The number of normals to the common dipole zero set determines the rate. In two dimensions the two dipole gradients never vanish simultaneously, which gives a linear physical stability bound and a verified raw-amplitude interval. **Limit.** Only dimensions two and three have certified raw overshoots in this note; the qualitative majorant statement uses a different, angular energy argument in all dimensions.

## Experiment 9. Extra collision directions improve the bare-enclosure rate

If \(h\ge2\) is the actual multiplicity on one connected discrepancy, using its entire eigenspace and ground state provides \(h\) orthonormal projected ball dipoles by the same trial-space argument near \(a_n\). Necessarily \(h\le n\). Replace \(P\) by their \(h\)-dimensional plane. The gradient intensity is
\[
 w_n'^2|\Pi_P\omega|^2+(w_n/r)^2(h-|\Pi_P\omega|^2).
\]
When \(h<n\) the sublevel tubes near the wall have volume \(O(t^{h+1})\). Thus every such collision has \(\mu=O(\delta^{(h+1)/(h+3)})\), and its full-column deviation has the same rate. When \(h=n\), the gradient sum has a positive lower bound on the whole closed ball, so both rates are linear.

In three dimensions, if \(d,-d\) both collide then \(h\ge3\) by the [independence of the conjugate-minus-opposite physical field](soft-incidence-jet-separation.md). The multiplicity is therefore three in the first ball gap. In particular a residual appreciably larger than the linear bound rules out antipodal ambiguity even if it passes the two-dipole proximity test. An explicit version is available under the raw amplitude condition. For the complete three-dipole projection the gradient intensity exceeds \(0.26\) (on \(r\le7/8\) use \(2d_*^2(1-r^2)^2\), and on the rest use \(w'^2>d_*^2\)). A raw-tested collision has \(\mu>0.00075\) by Experiment 4. But for \(0\le\delta\le2\cdot10^{-6}\), the three projected high-mode errors sum to at most \(3b^2(k^2-a^2)/(b^2-k^2)<0.000155\), below \(0.26\cdot0.00075\). Hence any such collision has \(h=2\), and at that \(k\) no other incident direction at all can give equal columns for this pair.

**What worked.** Independent plane waves or the time-reversed additional field can contribute a third saturated dipole, removing the two exceptional poles. **Limit.** A single unpaired incident wave forces only the two real phases.
