# One plane wave, a shape Born series, and the power in a high circular harmonic

Fix a known center, positive wavenumber \(k\), and one plane incident direction \(\theta_d\). At \(k=1\) three real readings of two low outgoing harmonics recover the relative phase of simultaneous \(0.1\%\) wall corrugations at orders 16 and 17, to within \(1.546^\circ\) even with absolute coefficient noise \(10^{-8}\), an unknown mean radius and an unknown common corrugation phase. A second experiment using just order 16 distinguishes every corrugated wall from every centered disk of radius in \([.99,1.01]\). Both experiments certify the physical data using the same incident plane.

## 1. Fixed-reference direct and inverse expansions

Write \(z=ka,\ H_n=H^{(1)}_n\), and \(A_n=i^{|n|}e^{-in\theta_d}\). Use outgoing coefficients \(b_n\) multiplying \(H_{|n|}(kr)e^{in\theta}\). These differ from the usual far Fourier coefficients only by a known scalar and a phase depending on \(n\). The disk of radius \(a\) has
\[
 b_n^0=-A_n J_{|n|}(z)/H_{|n|}(z),\qquad
 q_n=\widehat{\partial_r U_0}(n)=-2iA_n/(\pi a H_{|n|}(z)),\qquad
 \lambda_n=kH'_{|n|}(z)/H_{|n|}(z).
\]
The second formula follows by the Wronskian. The third is the disk exterior Dirichlet-to-Neumann map \(\Lambda\), using increasing \(r\). Every \(q_n\) is nonzero. [Hankel Wronskian](https://dlmf.nist.gov/10.5.E2)

For a smooth graph \(r=a+t h(\theta)\), let \(U_j\) denote the coefficient of \(t^j\). For \(j\ge1\), \(U_j\) is outgoing and has disk boundary value
\[
 g_j=-\sum_{p=1}^j \frac{h^p}{p!}\partial_r^p U_{j-p}(a),\qquad
 b_{j,n}=\widehat g_j(n)/H_{|n|}(z).
 \tag{1}
\]
In particular \(g_1=-hq\) and \(g_2=h\Lambda(hq)+h^2q/(2a)\). The disk equation gives \(\partial_r^2U_0=-q/a\) on its wall.

For convergence, fix an annulus with the exact outgoing DtN condition on its outer circle. Pull the exterior problem back with \(r\mapsto r+\eta(r)th(\theta)\) for a fixed smooth cutoff equal to one near \(a\), zero near the outer circle. The reference variational operator on \(H^1\) with zero inner trace is invertible by exterior Dirichlet uniqueness and Fredholm theory. The metric coefficients in the bilinear form and the Jacobian are holomorphic functions of \(th,t\partial_\theta h\) in a fixed neighborhood of zero in \(W^{1,\infty}\). The inverse Neumann series and a fixed incident lift give a bounded holomorphic map to the outer trace, hence to the far field, for \(|t|\|h\|_{W^{1,\infty}}<c(a,k)\). Taylor's estimate bounds its remainder after order two by \(C(|t|\|h\|_{W^{1,\infty}})^3\) on a smaller ball. For smooth \(h\), finite-order differentiation of the wall value and the equation gives (1) by uniqueness; one may derive it using the pullback material derivatives to avoid evaluating the true field inside its physical obstacle. For a trigonometric polynomial \(h\), all the reference fields in (1) continue through the reference circle term by term.

The same construction on normal graphs over a fixed smooth spheroid has \(g_1=-hq\) and \(g_2=h\Lambda(hq)+\tfrac12(\operatorname{div}_\Gamma\nu)h^2 q\). Here \(\partial_{\nu\nu}U_0=-(\operatorname{div}_\Gamma\nu)q\) since the tangential trace of \(U_0\) vanishes. For smooth graphs use normal segments at fixed footpoint in (1). On any chosen finite-dimensional model of continuous real heights the linear far map is injective by Rellich and boundary Cauchy uniqueness, since its kernel satisfies \(hq=0\) and \(q\) cannot vanish on a relatively open patch. Finitely many measured angular projections thus give a left inverse, which yields a local analytic inverse on the model. Each spheroidal derivative solves an exterior reference problem at the same frequency.

On the disk, in the \(L^2\) closure of smooth heights, the exact linearized range consists of sequences \(\dot b\) for which \(g=\sum_n H_{|n|}(z)\dot b_n e^{in\theta}\in L^2\) and \(-g/q\) is real and belongs to \(L^2\). The nontrivial real-analytic function \(q\) has at most finitely many zeros on the circle. A bounded inverse from weighted \(L^2\) to \(L^2\) exists precisely when \(\inf|q|>0\). For a smooth-height class require that the quotient extend in that class.

For real trigonometric heights of degree at most \(L\), take \(\sigma_L^2\) to be the least eigenvalue of the Hermitian matrix \((\widehat{|q|^2}(i-j))_{|i|,|j|\le L}\). It is positive, also on the complexified height space. If \(\tau_s=\sum_{|n|>s}|q_n|<\sigma_L\), the measured rows \(|n|\le L+s\) obey
\[
 \|P_{L+s}(qh)\|_2\ge\sqrt{\sigma_L^2-\tau_s^2}\,\|h\|_2 .
 \tag{2}
\]
Indeed \((1-P_{L+s})[(P_s q)h]=0\), and the high output norm is at most \(\tau_s\|h\|_2\). All constants in (2) come from disk Bessel coefficients. Apply a real left inverse of the weighted finite derivative to the nonlinear selected-row measurement. The resulting map has derivative identity and an analytic local inverse. More explicitly, if \(L_0\) is that left inverse and \(\mathcal F_p\) are the symmetric polarized homogeneous response coefficients, then \(h_1=L_0 y\) and
\[
 h_j=-L_0\sum_{p=2}^j\ \sum_{j_1+\cdots+j_p=j,\ j_\ell\ge1}
       \mathcal F_p[h_{j_1},\ldots,h_{j_p}].
\]
This expansion converges for sufficiently small data on each fixed model. Actual noise in row \(n\) is amplified by \(|H_{|n|}(z)|\) when forming (2), a factorial cost at fixed size and frequency.

## 2. A quadratic statistic using two low angular harmonics

Consider the real displacement \(h=s+\epsilon\cos(M\theta+\phi)\). Let
\[
 \Delta_n=H_{|n|}(z)(b_n-b_n^0)/q_n .
\]
The linear radius term equals \(-s\) in every row. The linear ripple term is bounded in any fixed row by \(|\epsilon|\,(|q_{n-M}|+|q_{n+M}|)/(2|q_n|)\). In the quadratic ripple coefficient the terms returning to row \(n\) from \(q_n\) equal
\[
 \frac{\epsilon^2}{4}\big(\lambda_{M+n}+\lambda_{M-n}+a^{-1}\big).
\]
The remaining terms come from the indices \(n\pm2M\); their absolute sum is bounded by
\(\epsilon^2\sum_{\pm}|q_{n\pm2M}/q_n|\,|\lambda_{n\pm M}+1/(2a)|/4\).
In a fixed low mode the leading effect therefore imitates a uniform radius increase of size \(\epsilon^2(M/(2a)-1/(4a)+O(M^{-1}))\). Subtracting \(\Delta_0\) from \(\Delta_1\) cancels the first derivative in \(s\) and leaves the quadratic reading
\[
 \epsilon^2 L_M,\qquad L_M=\tfrac14(\lambda_{M+1}+\lambda_{M-1}-2\lambda_M)
              =\frac{k^2a}{4M^3}\big(1+O(M^{-1})\big).
 \tag{3}
\]
For a remainder valid after second differencing, the Hankel recurrence, applied twice using \(H_{m-1}(z)/H_m(z)=O_z(1/m)\), gives
\[
 \lambda_m=-m/a+\frac{k^2a}{2(m-1)}
       +\frac{k^4a^3}{8(m-1)^2(m-2)}+O_{k,a}(m^{-5}).
\]
The displayed rational cubic-order term has second difference \(O(m^{-5})\), giving (3). [Bessel recurrence](https://dlmf.nist.gov/10.6.E1) · [Fixed-argument large-order asymptotics](https://dlmf.nist.gov/10.19)

For example, take \(|\epsilon|=M^{-7}\) and \(|s|\le C M\epsilon^2\) with fixed \(C\). The third-order far remainder is \(O(M^3|\epsilon|^3)=o(\epsilon^2/M^3)\); terms containing \(s\) at order two are \(O(s^2+M|s\epsilon|)\), and the linear leakage and quadratic sidebands are factorially small. The two measured low harmonics divided by \(L_M\) recover \(\epsilon^2(1+o(1))\) uniformly in \(\phi,s\). The same proof applies when \(M^6|\epsilon|\to0\) and the low-row linear leakage is \(o(\epsilon^2/M^3)\). The raw absolute noise budget for the two-harmonic difference is \(o(\epsilon^2/M^3)\).

## 3. Rotation of a corrugation at finite amplitude

For a smooth star-shaped soft solid \(K\) in a fixed disk about the origin let \(T_{nm}\) map an incident \(V_m=J_{|m|}(kr)e^{im\theta}\) to outgoing row \(n\). The constants in the bound
\[
 |T_{nm}|\le C(1+|m|)(1+|n|)
             C_0^{|m|+|n|}/(|m|!\,|n|!)
 \tag{4}
\]
depend only on \(k\) and the fixed support disk. Here the star center can lie anywhere in \(K\). To prove (4), put \(\chi=1\) on that disk and cut off to zero in a fixed exterior annulus \(A\). If \(U_m\) is the physical total field, the outgoing zero-wall field \(U_m-(1-\chi)V_m\) has forcing \((\Delta\chi)V_m+2\nabla\chi\cdot\nabla V_m\). On \(A\) its total field has \(L^2\) norm at most a fixed constant times \(\|V_m\|_{H^1(A)}\), by the exterior star-shaped multiplier with its radial center at the star center. Green's identity against \(\chi V_{-n}\) bounds the reciprocal surface pairing defining \(4|T_{nm}|\) by \(C\|V_m\|_{H^1(A)}\|V_{-n}\|_{H^1(A)}\). The Sonine bound \(|J_m(x)|\le(x/2)^m/m!\), the derivative recurrence and the angular derivative bound give (4). [Cutoff and multiplier derivation, Experiment 3](beam-finite-grid-and-hidden-geometries.md) · [Bessel bounds](https://dlmf.nist.gov/10.14)

If \(K\) is invariant under angle \(2\pi/M\), \(T_{nm}\) vanishes unless \(n-m\) is a multiple of \(M\). Rotating the object by \(\gamma\) multiplies an entry by \(e^{i(m-n)\gamma}\). A single incident plane has coefficients \(A_m\) of modulus one. In the difference of two rotated copies, all diagonal entries cancel exactly; the surviving indices have \(|m|+|n|\ge M\). Summing (4) via the binomial theorem gives
\[
 \sup_{\theta_d,\theta_\mathrm{obs},\gamma}
 |F_{R_\gamma K}(\theta_\mathrm{obs},\theta_d)-F_K(\theta_\mathrm{obs},\theta_d)|
 \le C(1+M)^2(2C_0)^M/M! .
\]
The constants can be enlarged for finitely many small \(M\). The ripple pair with angle shift \(\pi/M\) has radial sup distance \(2|\epsilon|\), including the polynomial-amplitude sequence in §2. Thus the power statistic and the orientation have sharply different data scales even for the exact forward problem.

## 4. Interval experiments on actual scatterers

Both checkers use Python with Arb via python-flint. Run each file with ordinary Python from its directory. The scripts also locate the repository's bundled dependency. For an outgoing trial with correct incident wave and wall supremum residual \(\eta\), reciprocity and the star-shaped multiplier give
\[
 |b_n^\mathrm{actual}-b_n^\mathrm{trial}|\le(C_K/4)\eta,\qquad
 C_K=2(2\pi S/h_0)\sqrt{1/4+4k^2R^2}.
\]
Here \(S=\sup|x'(\theta)|,\ R=\sup|x|,\ h_0=\inf x\cdot\nu\). The factor \(1/4\) is the plane fundamental-solution factor in the normalization of the coefficients used here, obtained by expanding the outgoing single layer. The reciprocal regular mode is an average of unit plane waves with total density variation one. [Reciprocal residual estimate](mfs-beam-residual-validation.md)

* **Unknown mean, 32 ripples.** At \(a=k=1,\ |\epsilon|=10^{-16},\ |s|\le32\epsilon^2\), the order-two outgoing trial uses incident orders through 72. The true boundary residual is below \(5.218\,10^{-45}\) for every phase, by Taylor remainders of the cylindrical waves over the entire perturbed radial interval. Including the unknown mean and the linear and quadratic aliases, the relative error in (3) is below \(1.702\,10^{-6}\). The absolute normalized reading is \(8.41443\,10^{-38}\). [Interval checker](shape-born-ripple-certificate.py)
* **A 0.1% ripple and arbitrary orientation.** At \(a=k=1,\ s=0,\ |\epsilon|=.001,\ M=16\), (1) through order ten gives native physical uncertainty below \(4.121\,10^{-18}\) per raw outgoing coefficient for a reference orientation. Truncate the incident regular expansion to \(|n|\le32\) and account for its tail, then bound every omitted Taylor term of order eleven by differentiating the finite trial on \([.999,1.001]\). For row \(n\in\{0,1\}\), all orientation dependence comes from incident indices \(|m|\ge16-n\). The direct reciprocal formula for \(T_{nm}\) against \(V_m\) and the adjoint regular-mode conormal gives \(|T_{nm}|\le(C_K/4)((1+\epsilon)/2)^{|m|}/|m|!\). The sum over both signs and two orientations adds less than \(1.989\,10^{-17}\) to raw row zero and \(6.369\,10^{-16}\) to raw row one. [Interval checker](shape-born-finite-ripple.py)
* **Calibration matters.** The linear mean correction \(\Delta_1-\Delta_0\) has a 28.3% relative deviation at the second amplitude. Instead fit the exact concentric disk by the single real statistic \(\operatorname{Re}[(H_0/q_0)(b_0-b_0^0)]\). Its disk-radius derivative is \(<-.9\) on \([.99,1.01]\), validated directly from the Wronskian, and the fitted shift is \(7.7328070\,10^{-6}\pm5.51\,10^{-14}\). The remaining normalized dipole \((H_1/q_1)(b_1-b_1^{\rm fitted\ disk})\) has real part \(>7.45\,10^{-11}\). Its absolute discrepancy from \(\epsilon^2L_{16}\) divided by \(|\epsilon^2 L_{16}|\) is below \(0.000646\), uniformly in ripple phase. Any matching centered disk in that radius interval would have the fitted radius and zero dipole residual, which is impossible.

The output is exact-data discrimination against the specified reference model. The finite example requires raw angular coefficients with much better precision than the signal and an accurate known center. It does not localize individual ripple peaks at the polynomial accuracy of the power reading.

## 5. Relative phase from two high angular orders

Take \(h=s+\epsilon\operatorname{Re}(e^{i(M\theta+\psi)}A(\theta))\), where \(A\) has fixed degree \(p\) and bounded coefficients, \(\psi\) is arbitrary, and \(|s|\le CM\epsilon^2\). As \(M\to\infty\), on each fixed finite collection of weighted output rows we have
\[
 H_{|n|}(b_n-b_n^0)
 =-\widehat{q\,[s+M\epsilon^2 |A|^2/(2a)]}(n)+o(M\epsilon^2)
 \tag{5}
\]
provided \(M^2|\epsilon|\to0\) and the first-order sideband leakage is \(o(M\epsilon^2)\). Any fixed power \(|\epsilon|=M^{-p_0}\) with \(p_0>2\) suffices. To verify (5), write \(D=-i\partial_\theta\). On the low rows only the opposite-sign carrier factors can contribute at algebraic order. The input indices of \(q\) feeding those rows through an opposite-sign pair are within fixed distance of \(n\). On that finite set the symbol expansion in §2 gives
\[
 \begin{split}
 [h\Lambda(hq)]_{\rm opp}
 &=-\frac{\epsilon^2}{4a}\{\overline A(M+D)(Aq)+A(M-D)(\overline A q)\}
       +O(\epsilon^2/M)\\
 &=-\frac{\epsilon^2}{2a}
       [M|A|^2+\operatorname{Im}(\bar A A')]q+O(\epsilon^2/M).
 \end{split}
\]
Each equality is understood after the fixed low-row projection. Equal-sign pairs require \(q\) at orders near \(2M\). The curvature term is \(O(\epsilon^2)\), mixed radius terms are \(O(M|s\epsilon|+s^2)\), and the analytic third-order remainder is \(O(M^3|\epsilon|^3)\). All these estimates are uniform over the stated bounded inputs.

Applying (2) at degree \(2p\) recovers \(s+M\epsilon^2 |A|^2/(2a)\) to \(o(M\epsilon^2)\) from finitely many low angular rows independent of \(M\). The unknown mean affects only the zeroth recovered coefficient. For \(A=1+e^{i(p\theta+\phi)}\), the coefficient of \(|A|^2\) at \(p\) equals \(e^{i\phi}\), so the normalized recovered coefficient approximates the relative phase for every \(\psi,\phi\). A general envelope is recovered at the level of its intensity \(|A|^2\) up to an additive constant. Ordinary Fourier magnitude phase-retrieval ambiguities remain for general envelopes.

**Recovering all coefficients of a packet.** Suppose \(A(z)=c+\sum_{j=1}^p a_j z^j\) has no zero on the closed unit disk and the positive number \(c\) is known. An arbitrary physical common phase is already written as \(e^{i\psi}\). A sufficient verifiable prior is \(\sum_{j\ge1}|a_j|\le c-\eta\) for fixed \(\eta>0\). The recovered nonconstant coefficients in (5) determine \(w=|A|^2-\langle |A|^2\rangle\) to \(o(1)\) in supremum norm. Its missing constant \(\tau=\langle |A|^2\rangle\) is the unique solution on \(\tau>-\min w\) of
\[
 \big\langle \log(w+\tau)\big\rangle=2\log c .
\]
Existence at the true value is Jensen's formula. The left side is strictly increasing. Under a perturbation \(\|\widetilde w-w\|_\infty\le\delta<\min|A|^2/3\), its values at \(\tau\pm\delta\) bracket \(2\log c\), so \(|\widetilde\tau-\tau|\le\delta\). The normalized outer factor gives
\[
 A(z)=\exp\!\left(\tfrac12\left\langle
        \frac{e^{it}+z}{e^{it}-z}\log(w(t)+\tau)\right\rangle_t\right).
\]
On \(|z|=1/2\) the integral kernel is bounded by 3; the log changes by at most \(2\delta/(\min|A|^2-2\delta)\). Cauchy's estimate now bounds the error in each \(a_j\) by \(O_{p,c,\eta}(\delta)\) under the displayed dominant-reference prior. This recovers all \(p\) complex coefficients relative to the reference harmonic at order \(M\). Subtracting \(M\epsilon^2\widetilde\tau/(2a)\) from the recovered zeroth height coefficient also recovers the unknown \(s\) to \(o(M\epsilon^2)\).

**Loss of the common phase persists without rotation symmetry.** Fix \(p\ge1\), a bounded set of \(A(z)=\sum_{j=0}^p a_jz^j\), and a bounded \(s/\epsilon\). For two common carrier phases, the complete angular far fields for every plane direction differ by at most
\[
 C\left[(1+M)^2 C_1^{\lceil M/2\rceil}/\lceil M/2\rceil!
                +(C_2M|\epsilon|)^{\lceil M/(2p)\rceil}\right],
 \qquad C_2 M|\epsilon|<1/2.
 \tag{6}
\]
To prove this, scale the whole displacement by writing \(t[(s/\epsilon)+\operatorname{Re}(e^{i(M\theta+\psi)}A)]\); the true value is \(t=\epsilon\). The annulus inverse in §1 is uniformly bounded on \(|t|\le c/M\). For regular incidence \(V_m\) use a fixed outgoing field with a volume source supported on the fixed cutoff annulus, as in §3, which bounds the total field on a fixed unperturbed exterior annulus there by \(C\beta_m\) in \(H^1\), where \(\beta_m=(1+|m|)C_0^{|m|}/|m|!\). This estimate holds for the complex analytic extension of \(t\) because the pullback has a uniformly bounded inverse. Taking the radial Wronskian with \(V_{-n}\) on that annulus, averaged over radii, bounds \(|T_{nm}(t)|\le C\beta_m\beta_n\) even for complex \(t\). The two regular parts of the Wronskian cancel. Thus every order-\(j\) coefficient is bounded by \(C\beta_m\beta_n(M/c)^j\).

By (1), any monomial in such a coefficient changes angular index from \(m\) to \(n\) by a sum of \(j\) indices picked from \(0,\pm M,\ldots,\pm(M+p)\). Its common phase factor is \(e^{i\ell\psi}\) with \(\ell\) the number of positive indices minus negative indices. If \(\ell\ne0\), then \(|n-m|\ge M-jp\). Below order \(M/(2p)\), the two Taylor coefficients therefore agree whenever \(|n|+|m|<M/2\); all others are bounded by their Cauchy estimates. Summing the factorial tails as in §3, followed by the geometric Taylor remainder for later orders, proves (6). In particular \(\epsilon=M^{-p_0}\), \(p_0>2\), gives a bound \(\exp[-c M\log M]\). For \(A=1+\tfrac12 z\), the two distinct consecutive orders give no nontrivial rotational symmetry, yet the estimate still applies. A change in \(\psi\) by \(\pi\) has radial sup distance at least \(3|\epsilon|\) if the initial \(\psi=0\), by evaluation at zero. Thus relative phases are accessible at polynomial measurement precision on this same family, while the common phase can be superexponentially less visible.

**Finite physical inverse.** Put \(k=a=1,\ d=(1,0),\ M=16,\ \epsilon=.001\), with
\[
 h=s+\epsilon[\cos(16\theta+\psi)+\cos(17\theta+\psi+\phi)],
 \qquad |s|\le16\epsilon^2 .
\]
The following procedure works for every \(s,\psi,\phi\) in these ranges. Write \(\mathcal P=\{\pm16,\pm17\}\), \(a(p)=\operatorname{sgn}(p)\mathbf1_{|p|=17}\). For \(j=-1,0,1\) form known coefficients
\[
 C_{nj}=\frac14\sum_{\substack{p,t\in\mathcal P,\ pt<0\\a(p)+a(t)=j}}
                q_{n-p-t}\,(\lambda_{n-p}+1/2).
\]
Subtract \(C_{n0}\) from \(H_{|n|}(b_n-b_n^0)/\epsilon^2\). The resulting row equals
\[
 \big[-q_n,\ C_{n1}+C_{n,-1},\ i(C_{n1}-C_{n,-1})\big]
              \,[s/\epsilon^2,\cos\phi,\sin\phi]^{\mathsf T}+e_n .
\]
The three real rows \(\operatorname{Re}\) at \(n=-1\), then \(\operatorname{Re},\operatorname{Im}\) at \(n=0\), form an invertible real matrix. Invert it and read the argument of its last two entries as a complex pair. The checker bounds the first-order ripple leakage, equal-sign carrier pairs, and terms containing \(s\) in the Hessian. It recursively bounds each separate Fourier row at orders three through six, then bounds the physical wall residual by the order-seven radial Taylor remainders on the full displacement interval. It includes the truncation error in the plane-wave expansion. This gives a uniform physical outgoing correction below \(2.078\,10^{-8}\) per raw mode. The certified phase-vector Euclidean error is below \(0.024250\), and \(|\widehat s-s|<3.115\,10^{-7}\) for exact data. Propagating independent absolute errors at most \(10^{-8}\) in each complex \(b_n\) through the same inverse bounds its angular error by \(1.546^\circ\). Triangularly bounding the full order-three wall residual without tracking its Fourier rows loses most of this precision, since odd-order packets have very little low-order content. [Arb certificate](shape-born-beat-certificate.py)

## 6. Relation to existing perturbation approaches

Cakoni, Meng and Zhou develop a regularized inverse Born series for two function-valued **medium coefficients**, using prolate spheroidal wave functions and data at two fixed frequencies. The unknown here is the displacement of a perfectly sound-soft interface. After an exact change of variables it enters both principal and zeroth-order differential coefficients. The boundary derivative (1) has the disk DtN in its second iterate. Its linearized far weighting is Hankel, and data at one frequency and one incident direction suffice for the stated power and relative phase tests. [Cakoni–Meng–Zhou](https://arxiv.org/abs/2503.12289)

Analyticity of shape-dependent soft scattering, high-order boundary perturbation for scattering obstacles, and perturbative inverse algorithms about disks are established subjects. The additions here are the low-row power difference with an unknown mean, a finite-amplitude physical residual certificate with exact disk recalibration, and the accompanying all-orders orientation bound. [Dalla Riva, Luzzini and Musolino](https://arxiv.org/abs/2110.05393) · [Nicholls and Shen](https://homepages.math.uic.edu/~nicholls/papers/Final/bo2d.sisc.pdf) · [Near-disk scattering coefficients](https://www.sciencedirect.com/science/article/abs/pii/S0021999115001230)
