# Upper bounds for an unobserved pressure peak and its phase spread

Let \(p=e^{ikd\cdot x}\), \(U=p+w\), and let \(C\) be a bounded nonzero chamber of the native total field. A reporting ball \(B=B_b\) strictly contains the native solid. Use an assigned set \(I\subset\partial B\) of chamber intervals or patches, with masked total trace \(f=\mathbf1_I U\). For a genuine assignment this is the trace of the zero extension \(Y=\mathbf1_C U\in H^1_0(C)\), and the scattered pressure has Dirichlet value \(-p\) on the chamber frontier. All the bounds below apply to the actual incident plane at its given frequency. They also hold on the whole native fluid inside the ball when its full outer trace is used. [Chamber traces](311-chamber-traces.md) · [Lower volume required by a winding peak](317-scattered-peak.md)

## A pointwise upper bound from measured phases

Suppose \(kb<j_{n/2-1,1}\), so the empty ball has positive Helmholtz Poisson kernel. Denote its regular Dirichlet extension by \(P_B\), and write \(u_\alpha(z)=\Re(e^{-i\alpha}z)\). At every \(x\in C\cap B\),
\[
 u_\alpha(U(x))\le P_B[(u_\alpha(f))_+](x),\qquad
 |w(x)|\le H_I(x):=\max_\alpha\{P_B[(u_\alpha(f))_+](x)-u_\alpha(p(x))\}.       \tag{1}
\]
Indeed the regular extension of the positive boundary data is nonnegative by the subcritical weak maximum principle. It majorizes the physical quadrature on the rim and on the rest of the chamber boundary, where that quadrature has zero trace. Testing their difference with its positive part and using \(\lambda_1(B)>k^2\) proves the comparison. For rough chamber walls one can use the zero extension: the positive difference vanishes quasi-everywhere outside \(C\) and has zero trace on the rim, hence belongs to \(H^1_0(B\cap C)\). Formula (1) uses the same true wall value \(w=-p\) for every phase. It also bounds the missing intensity excess at threshold \(s\ge1\) by \(\int_B(H_I^2-s^2)_+\), or by the integral on any smaller region certified to contain \(B\cap C\).

The opposed point on a winding loop has \(U(x)=-a p(x)\), with \(a\) at least the loop's pressure floor \(r\). Such a point inside the ball requires
\[
 r\le \inf_{t\in\mathbb R}P_B\!\left[\bigl(-\Re(\overline{p(x)} f)+t\Im(\overline{p(x)} f)\bigr)_+\right](x).       \tag{2}
\]
For each \(t\) the linear functional inside the brackets takes value \(a\) at \(U(x)\). Applying the first inequality of (1) after rescaling proves (2). For example, if the nonzero masked traces lie in a strict half-plane that separates them from the ray \(-a p(x)\), the right side is zero. A proposed last chamber fails if the measured exterior and every possible interior location both fail to supply this opposed return at its required floor. These tests require the true rim assignment, or exclusion of every possible one.

For a physical check take the unit sound-soft disk with \(k=1\), incidence along the positive horizontal axis, reporting radius two and target \(x=(1.5,0)\). Use the full native trace on the reporting circle. In the Fourier series the scattered coefficient of order \(m\ge0\) at radius \(r\) is \(-i^m J_m(1)H_m^{(1)}(r)/H_m^{(1)}(1)\), with the same coefficient at \(-m\). The empty-disk Poisson multiplier is \(J_m(r)/J_m(2)\). With 25 scattering orders, 60 Poisson orders and 4096 equally spaced angles both on the rim and for the clock, one finds \(|w(x)|\simeq0.91434\) and the right side of (1) about \(1.66435\); 1024 angles give \(1.66435\) as well. Merely extending the constant upper bound on the rim modulus would give \(1+\|f\|_\infty J_0(1.5)/J_0(2)\simeq4.28353\). These sampled numbers illustrate the pointwise comparison for the native field; the disk has no hidden chamber in this check.

## Two opposite hidden peaks share the same volume

The next bound continues past the first ball resonance. At a fixed clock angle take \(q=u_\alpha(U)\) or \(q=u_\alpha(w)\), and put \(M_\sigma=\sup_{C\cap B}(\sigma q)_+\) for \(\sigma=\pm1\). For the total field put \(a_\sigma=\sup_I(\sigma q)_+\), taking zero on an empty assignment. For the scattered field take the maximum of that number and \(\sup_{x\in B}(-\sigma u_\alpha(p(x)))_+\), a bound on its value at hidden walls. Let \(V\) be any upper bound for \(|C\cap B|\), for instance \(|B|\). Use the radial profile \(\Phi_n\) and first-resonant volume \(v_k\) from the peak comparison. Define \(c_\sigma=0\) when \(M_\sigma\le a_\sigma\); otherwise put
\[
 c_\sigma=\omega_n k^{-n}\,[\Phi_n^{-1}(a_\sigma/M_\sigma)]^n .
\]
Then
\[
                      c_+ + c_-\le V .                               \tag{3}
\]
Indeed \((\sigma q-a_\sigma)_+\), cut off to the chamber in \(B\), has zero trace on its entire excursion boundary, including the rim. For the scattered field it is bounded pointwise by \(|Y|\) when formed using \(Y-p\), because its threshold dominates the signed plane-wall value throughout \(B\). Poisson comparison and rearrangement on its excursion give a cost \(c_\sigma\), by the same proof as the [single-peak bound](317-scattered-peak.md). At zero threshold a nonempty excursion costs at least \(v_k\) by Faber–Krahn, or by letting the threshold decrease to zero. The two excursions are disjoint. A measured lower bound for either signed maximum can be substituted in (3). In particular an observed negative excursion with cost \(c_-\) leaves at most \(V-c_-\) for a positive peak. If this is less than \(v_k\), inversion bounds the positive peak itself even when \(V\ge v_k\).

When \(V<2v_k\), put \(K_V=1/\Phi_n(k(V/(2\omega_n))^{1/n})\). For every \(\alpha\) at least one sign satisfies \(M_\sigma\le K_V a_\sigma\), since one signed excursion occupies at most \(V/2\). There is also one clock angle for which **both** inequalities hold simultaneously. Indeed choose \(\alpha\) to bisect \(C\cap B\) into its two strict sign sets of the scalar quadrature. Their volumes depend continuously on \(\alpha\) and interchange after a half-turn. For the total field each scalar zero set has volume zero by analyticity and independence of the physical quadratures. For the scattered field a constant phase on an open ball would continue to the connected native exterior, where outgoing uniqueness would force \(w=0\), impossible on a nonempty sound-soft solid. Thus the same bisection works for that field, with its own angle. In dimension two one may take \(V=\pi b^2\) throughout \(kb<\sqrt2\,j_{0,1}=3.40093\ldots\). At \(kb=2.367\) the two-sign factor is \(1/J_0(2.367/\sqrt2)=2.42045065\ldots\); the single-sign full-disk factor exceeds 50.

There is a directly observable consequence for two large values. Use \(T=K_V\|f\|_\infty\) for total pressure or \(T=K_V\max(1,\sup_I|w|)\) for scattered pressure. If two values inside \(C\cap B\) have moduli at least \(H>T\), their smaller angular separation is at most \(2\arcsin(T/H)\). Project onto the normalized difference of their unit directions. Each of the two opposite signed projections is at least \(H\sin(\theta/2)\), and one sign is bounded by \(T\). In particular an entire loop of nonzero winding for \(U\) lying inside the ball cannot have floor greater than \(K_V\|f\|_\infty\). If a higher-floor loop crosses the reporting circle, two widely separated pressure orientations on it cannot both be hidden inside.

## The phase-spread bound lasts up to the second empty eigenvalue

Assume only \(k^2<\lambda_2(B)\), equivalently \(kb<j_{n/2,1}\), which in the plane means \(kb<3.83170597\ldots\). Use the common threshold \(a=\|f\|_\infty\) for total pressure, or \(a=\max(1,\sup_I|w|)\) for scattered pressure. At each clock angle at least one sign satisfies \(M_\sigma\le T_2\), where for any \(t>0\) one may take
\[
       T_2=a e^{k^2t}\left(1+
             \frac{k^2\sqrt{V}}{(8\pi t)^{n/4}(\lambda_2(B)-k^2)}\right).     \tag{4}
\]
There is a clock angle for which both signs satisfy the bound. The angular separation estimate above holds with \(T_2\) throughout this larger range.

Indeed let \(h_\sigma=(\sigma q-a)_+\) on \(C\cap B\) and zero elsewhere. These two disjointly supported Dirichlet trials satisfy
\[
           \|\nabla h_\sigma\|_2^2-k^2\|h_\sigma\|_2^2
                            =k^2 a\int h_\sigma .
\]
If either trial is zero its sign already obeys the bound. Otherwise min–max on their span shows that at least one has quotient at least \(\lambda_2(B)\). Its norm is therefore at most \(k^2a\sqrt V/(\lambda_2(B)-k^2)\). For both signs simultaneously, choose an angle making the two excess norms equal, by continuity and interchange after a half-turn. On its own excursion \(E\) the function \(h=h_\sigma\) solves \((-\Delta_E-k^2)h=k^2a\) with zero Dirichlet trace. The heat semigroup identity gives
\[
 h=e^{k^2t}e^{t\Delta_E}h+k^2a\int_0^t e^{k^2s}e^{s\Delta_E}1\,ds.
\]
Dirichlet heat domination by the free kernel gives \(\|e^{t\Delta_E}\|_{2\to\infty}\le(8\pi t)^{-n/4}\) and \(e^{t\Delta_E}1\le1\). Adding \(a\) proves (4). The same argument works on a bounded open reporting region using its actual second Dirichlet eigenvalue and suitable known traces.

The directional constraint matters at resonance. For a fixed prescribed plane there are smooth native obstacles tending to the surface of a first-resonant ball for which the interior total-pressure projection onto its positive radial ground state diverges, while the far fields and all Cauchy traces on any fixed strictly larger reporting circle converge smoothly. Hence neither \(\sup|U|\) nor \(\sup|w|\) on the full hidden native fluid admits a locally bounded ceiling from those data above that disk size. Inequalities (3) and (4) permit a large peak of one orientation in this experiment. The construction does not exhibit a bounded complex-nonzero chamber or a matching rival. The new bounds constrain such a chamber conditionally and give no larger unconditional singleton radius. [Physical near-resonator and convergence proof](168-ground-moment.md)
