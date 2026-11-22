# Testing frequency-derivative recovery on actual obstacles

The positive frequency-derivative statistic for a hypothetical nested collision is in [the Wronskian calculation](stress.md). Here we determine which part is supplied by conservation at the measured frequency and test proposed angular recovery on physical obstacles.

## 1. What the single column determines by conservation

In three dimensions use the outgoing amplitude \(e^{ikr}F/r\) and unnormalized spherical measure. Fix one measured column \(F(\omega)=F_D(\omega,d;k)\). For a scattered amplitude \(h\) define

\[
 L_F(h)=4\pi h(d)-2ik\int_{S^2}h(\omega)\overline{F(\omega)}\,d\omega.
\]

Let \(P_Dg\) be the far field for an incident Herglotz superposition with smooth complex density \(g\), so \(P_Dg(\omega)=\int F_D(\omega,e;k)g(e)\,de\). Then the single measured column determines this projection of the whole operator:

\[
 L_F(P_Dg)=4\pi\int_{S^2}g(\omega)\overline{F(\omega)}\,d\omega.
\]

Apply Green's identity to the total field for \(g\) and the conjugated total field for \(d\). For either real wall condition the inner flux is zero. At a distant sphere the incident-incident Wronskian integrates to zero exactly since both waves are entire. The scattered-incident and incident-scattered terms integrate to \(-4\pi(P_Dg)(d)\) and \(4\pi\int g\overline F\) by the outgoing Green formula. The last term tends to \(2ik\int(P_Dg)\overline F\). This also proves the identity for a delta density by taking one incident plane wave in the same calculation. At \(g=\delta_d\) it gives \(4\pi\operatorname{Im}F(d)=k\|F\|_2^2\). Differentiating this diagonal identity with fixed \(d\) yields the exact one-column formula

\[
                \operatorname{Im} L_F(\partial_k F)=\|F\|_2^2 .
\]

**What worked.** Real boundary conditions give a projection of every incoming response and the imaginary part of the differentiated response from the known column. **Where it stops.** For coincident columns this imaginary-part difference is zero. The strictly positive nested mass is the *real* part of the same functional.

## 2. The real statistic for translated sound-soft balls

For a translation by \(t\), \(F_t(\omega)=e^{ik t\cdot(d-\omega)}F(\omega)\). Direct differentiation gives the exact formula

\[
 \operatorname{Re}L_{F_t}(\partial_kF_t)
 -\operatorname{Re}L_F(\partial_kF)
   =2k\, t\cdot V_F,\qquad
 V_F=\int_{S^2}(d-\omega)|F(\omega)|^2\,d\omega .
\]

For a nonempty obstacle \(d\cdot V_F>0\), since the nonzero continuous column cannot be supported at \(\{d\}\). A zero column would leave the incoming plane wave satisfying the homogeneous wall condition, which is impossible by the Dirichlet value or a hard support point normal to \(d\).

Choose actual sound-soft balls with radii \(a\downarrow0\). Their columns tend to zero uniformly at fixed \(k\). For example, the ball partial-wave formula and \(|h_l^{(1)}(ka)|\ge(ka)^{-1}\) give \(|F_a|\le a\sum_l(2l+1)|j_l(ka)|=O(a)\). The Hankel inequality follows from the positive finite sum for \(z^2|h_l^{(1)}(z)|^2\), and the stated sum is bounded near zero by the Bessel Poisson integral. To each centered ball compare its translate by \(t_a=d/(d\cdot V_{F_a})\). The two real derivative statistics differ by exactly \(2k\); both angular columns have supremum tending to zero. Scaling the translation permits any prescribed real difference. Thus the real statistic has no uniformly continuous reconstruction from the sup norm on this unrestricted class, and no such reconstruction continuous at zero on its closure. Even their complete angular *moduli* coincide exactly. [Ball and Hankel estimates](modes.md)

One can remove the origin dependence explicitly using the angular phase of the measured column. On \(S^2\) let \(P_\omega=I-\omega\omega^{T}\),
\[
 M_F=\int |F|^2P_\omega,\qquad
 c_F=-k^{-1}M_F^{-1}\int\operatorname{Im}(\bar F\nabla_{S^2}F).
\]
For any nonzero continuous column \(M_F\) is positive definite since a nonzero fixed vector cannot be parallel to every direction in the open set where \(F\ne0\). The translation phase gives \(c_{F_t}=c_F+t\). Consequently \(\operatorname{Re}L_F(\partial_kF)-2k c_F\cdot V_F\) is invariant under translations. This explicitly separates the translation contribution to the obstruction.

**What worked.** This comparison uses nonempty physical obstacles and the precise real scalar that detects a nested collision. **Where it stops.** The centers in the small-ball sequence are unbounded. The example proves instability and dependence on the angular phase; it does not produce two equal full complex columns or contradict recovery of a translation-invariant statistic.

## 3. A disk calculation at fixed positive frequency

Fix any planar disk of radius \(a>0\), any \(k>0\), and \(d=(1,0)\). Write \(d_\beta=(\cos\beta,\sin\beta)\), parameterizing observation by \(\omega=-d_\beta\). Thus \(\beta=0\) is backscatter. The following results hold separately for sound-soft and sound-hard scattering.

1. For any finite integer \(J\), there are arbitrarily close strictly convex real-analytic ovals whose **entire angular jet through order \(J\) at backscatter is exactly the disk's**, but whose \(\partial_k F(-d,d;k)\) differs. The achievable changes of this complex derivative include a neighborhood of zero while the finite jet is held fixed.
2. Even using the full angular column, no recovery of \(\partial_k F(-d,d;k)\) can be locally Lipschitz in the uniform far-field norm at the disk over all nearby analytic strictly convex shapes. All these shapes can be placed in one fixed ball. Here the claimed Lipschitz estimate means \(|\partial_k F_D(-d)-\partial_k F_{\rm disk}(-d)|\le C\|F_D-F_{\rm disk}\|_\infty\) for all shapes in such a neighborhood.

Use normal graphs \(r=a+s h(\theta)\) with real even trigonometric \(h\). Their far fields are even in \(\beta\) by mirror symmetry. Write \(G_h(\beta)\) for the derivative with respect to \(s\) at zero, suppressing the fixed incident \(d\). For the soft case let \(q(\theta)\) be the disk total field's radial derivative at \(r=a\). For the hard case let \(U(\theta)\) be its Dirichlet trace there. Up to nonzero factors \(C_B(k,a)\) independent of \(h,\beta\), the physical shape derivative is

\[
 \begin{split}
 G_h^{\rm soft}(\beta)&= C_B\int h(\theta)q(\theta)q(\theta-\beta)\,d\theta,\\
 G_h^{\rm hard}(\beta)&= C_B\int h(\theta)
  [a^{-2}U'(\theta)U'(\theta-\beta)-k^2 U(\theta)U(\theta-\beta)]\,d\theta .
 \end{split}
\]

Indeed the outgoing Dirichlet derivative has boundary trace \(-hq\). The outgoing Neumann derivative has boundary flux \(\operatorname{div}_\Gamma(h\nabla_\Gamma U)+k^2hU\). This last formula follows on the disk by differentiating the normal graph condition: the linearized normal is \(-h'e_\theta/a\), and \(u_{rr}=-a^{-2}U''-k^2U\) at the disk. Green's identity with the reciprocal incident direction \(-\omega=d_\beta\), followed by tangential integration by parts in the hard case, gives the formulas. Joint smoothness in \(s,k,\beta\), including commutation of derivatives used below, follows from analytic inversion of the fixed truncated variational problem pulled back by the normal graph diffeomorphism. Only finitely many parameters are used at once. [Kirsch, domain derivatives](https://doi.org/10.1088/0266-5611/9/1/005)

Set \(z=ka\). The Fourier coefficients in the convention \(v=\sum v_m e^{im\theta}\) are even in \(m\) and, for \(m\ge0\),

\[
 q_m=\frac{-2i\,i^m}{\pi a H_m^{(1)}(z)},\qquad
 U_m=\frac{2i\,i^m}{\pi z {H_m^{(1)}}'(z)} .
\]

These follow by differentiating the circular separated solution in the soft case, evaluating it in the hard case, and using the Bessel Wronskian. Fixed-argument large-order Hankel asymptotics give

\[
 q_m=\frac{2}{a}i^m m\,\frac{(z/2)^m}{m!}(1+O(m^{-1})),\qquad
 U_m=2i^m\frac{(z/2)^m}{m!}(1+O(m^{-1})).
\]

Both coefficients have logarithmic \(k\) derivative \(m/k+O(m^{-1})\) at large \(m\). For \(q_m\) use \(H'_m/H_m=H_{m-1}/H_m-m/z\) and \(H_{m-1}/H_m=O(m^{-1})\). For \(U_m\) the Bessel equation gives \(\partial_k\log U_m=a(1-m^2/z^2)H_m/H'_m\) and the same estimate follows. A logarithmic derivative here means the quotient of the derivative by the coefficient. [Hankel asymptotics](https://dlmf.nist.gov/10.19) · [recurrences](https://dlmf.nist.gov/10.6)

For \(h_n=\cos(n\theta)\) and each fixed even \(j\ge0\), write \(L_{j,n}=\partial_\beta^jG_{h_n}(0)\), and \(M_n=\partial_k G_{h_n}(0)\). Then for a common nonzero complex factor \(C_*(k,a,B)\),

\[
\begin{split}
 L_{j,n}
 &=C_*\,i^{n+j}\frac{n^2 z^n}{n!}(n/2)^j(1+O_j(n^{-1})),\\
 M_n&=C_*\,i^n\frac{n^2 z^n}{n!}\frac{n}{k}(1+O(n^{-1})),\\
 \sup_\beta |G_{h_n}(\beta)|&\le C\,\frac{n^2 z^n}{n!}.
\end{split}
\]

To verify the first formula, evenness at \(\beta=0\) makes integration against \(\cos n\theta\) equal to \(2\pi\) times the \(n\)-th Fourier coefficient of the wall product. In the soft convolution each pair of positive indices \(m,n-m\) contributes a common factor times \(i^{n+j}(z/2)^n/n!\) times \({n\choose m}(n-m)m^{j+1}\), up to relative errors \(O(1/m+1/(n-m))\). In the hard case the factor \(-m(n-m)/a^2-k^2\) gives the same leading term, with an overall minus sign absorbed into \(C_*\). Its \(k^2\) summand costs two powers of \(n\). The exact binomial sum of the leading polynomial is \(2^n(n/2)^{j+2}(1+O_j(1/n))\), by the falling-factorial identities. The summed errors contain polynomials of at most one lower degree. The endpoints and opposite-sign index pairs contribute \(O_j((z/2)^n(1+n)^{j+2}/n!)\): for example the factor at indices \(-r,n+r\), \(r\ge0\), has an additional \((z/2)^{2r}/r!\) with at most fixed polynomial growth in \(r\), using \((n+r)!\ge n!\). The \(k\) derivative of each leading positive-index product multiplies it by \(n/k+O(1/m+1/(n-m))\). Differentiating \(C_B\) contributes only a bounded multiplier. This proves the second formula. For general \(\beta\), the positive and negative coefficient sums introduce phases of modulus one, and the undeformed \(j=0\) absolute majorant gives the third bound.

For \(j\in\{0,2,\dots,2\lfloor J/2\rfloor\}\), the complex \(L_j\) and the complex \(M\), viewed as linear functionals of real even graph heights, have jointly independent real and imaginary parts. In a putative real relation write the coefficients as the real part of a complex linear combination. Apply it to \(h_n\). Divide first by \(n^2 z^n/n!\) times the largest appearing power of \(n\). The relevant degrees are the distinct integers \(0,2,\ldots,2\lfloor J/2\rfloor\) and \(1\) for \(M\). Along \(n=0\bmod 4\) and \(n=1\bmod4\) the top coefficient has zero real and imaginary parts. Remove this term and descend. The nonzero factor \(C_*\) is common, so every coefficient vanishes. Finitely many cosine modes therefore suffice to make the differential onto. Use a square invertible subcollection as a finite-dimensional normal graph chart. The real inverse function theorem applied to the vector of even angular derivatives and the frequency derivative permits fixing all the former exactly at the disk values and varying the latter. All odd angular derivatives already vanish by reflection, and small graph parameters give analytic strictly convex ovals.

Finally a locally Lipschitz recovery estimate from the full uniform column would, upon differentiation in each normal velocity \(h_n\), give \(|M_n|\le C\|G_{h_n}\|_\infty\) with the same \(C\). The asymptotics have a ratio growing at least linearly in \(n\), which contradicts the estimate. The argument remains valid for a neighborhood in any fixed-width analytic strip with disk in its interior: each individual trigonometric velocity belongs to that space and its admissible graph amplitude may be taken arbitrarily small.

**What worked.** The exact disk traces distinguish a frequency derivative, of high-mode order one, from all the even angular derivatives, of orders zero, two, four, and higher. The inverse function theorem turns this infinitesimal separation into exact finite-jet coincidences for genuine obstacles. **Where it stops.** An exact complete angular germ determines the full real analytic column, and the calculation does not rule out a nonlinear, non-Lipschitz recovery from that entire column. The backscatter test controls one component of the frequency derivative, rather than its nested pressure pairing.

## 4. Check of the high-mode calculation

The [reproducible disk calculation](disk_jet_test.py) uses the platform Bessel functions and exact radial recurrence. At \(ka=1.37,\ a=1\), before the harmless global \(k\)-dependent factor \(C_B\), the real parts of \(kM_n/(nL_{0,n})\) at \(n=16,32,64\) were \(0.981303,\ 0.995934,\ 0.999037\) for soft walls and \(0.990919,\ 0.996952,\ 0.999158\) for hard walls. The ratios \(-4L_{2,n}/(n^2L_{0,n})\) were \(1.052856,\ 1.029148,\ 1.015121\) for soft walls and \(1.054748,\ 1.029223,\ 1.015125\) for hard walls.

**What worked.** Both derivative ratios approach their predicted limit of one, and increasing the opposite-sign tail cutoff from 16 to 28 changed no displayed digits. **Where it stops.** Finite-precision checks do not establish independence for arbitrary jet order; the distinct-power argument above does.
