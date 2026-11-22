# Harmonic constants for the first excited 3D Dirichlet ball enclosure

Normalize the outer sphere to unit radius, write \(\kappa=kR\) and \(\alpha=4.493409\ldots\) for the first positive zero of the spherical Bessel function \(j_1\). Use the probability measure \(d\mu=d\omega/(4\pi)\) for harmonic norms and the usual surface measure for volume integration by parts. Write \(P_l\) for orthogonal projection onto spherical degree \(l\), \(w\) for the scattered trace, \(U=I_\kappa+w\), \(I_b=e^{ibd\cdot x}\). Assume the measured harmonic sum \(\sum_{l\ge0}\sqrt{2l+1}\|P_l w\|_{L^2(d\mu)}<1\).

## Experiment 1. Exact harmonic cost of the desired boundary pairing

For any unit \(q\) put \(D_q(\omega)=1-(q\cdot\omega)^2\). The exact uniform dual norm for the scattered part of this test is
\[
 \sup_{q,l}\frac{\|P_l(D_q\bar I_\alpha)\|_{L^2(d\mu)}}{\sqrt{2l+1}}
       =|j_0(\alpha)|=\frac1{\sqrt{1+\alpha^2}}<0.218.
\]
The norm is attained as a scope-wide functional norm at \(q\perp d,\ l=0\). In particular the real part of the total pairing (in ordinary surface measure) is bounded below by
\[
 4\pi\left(\frac23-\frac{(\kappa-\alpha)^2}{3}
                     -\frac1{\sqrt{1+\alpha^2}}\right).
\]
Indeed \(\operatorname{Re}(I_\kappa\bar I_\alpha)=\cos((\kappa-\alpha)d\cdot\omega)\ge1-(\kappa-\alpha)^2/2\), and \(\int D_q\,d\mu=2/3\). The complex conjugation conventions in the harmonic pairing preserve each projection norm.

For the dual norm, choose \(d\) as the polar axis, \(t=d\cdot\omega\), \(v=(d\cdot q)^2\). The azimuthal orders of \(D_q\) are \(0,1,2\). Write \(\langle f\rangle=\frac12\int_{-1}^1 f(t)e^{-i\alpha t}\,dt\) and let \(p_l(t)\) be Legendre's polynomial. Put
\[
 A=\langle(1+t^2)p_l/2\rangle,\quad B=\langle(1-3t^2)p_l/2\rangle,\quad
 C=\langle t(1-t^2)p_l'\rangle,\quad D=\langle(1-t^2)^2p_l''\rangle .
\]
The square of the degree-\(l\) norm divided by \(2l+1\) equals
\[
 |A+Bv|^2+\frac{2|C|^2v(1-v)}{l(l+1)}
       +\frac{|D|^2(1-v)^2}{8(l-1)l(l+1)(l+2)} ,
\]
omitting orders exceeding \(l\). This follows by expanding in the three real harmonics with azimuthal factors \(1,\cos\phi,\cos(2\phi)\) and \(P_l^1=-\sqrt{1-t^2}\,p_l'\), \(P_l^2=(1-t^2)p_l''\). The result is a quadratic polynomial in \(v\), hence its maximum on \([0,1]\) is elementary. For degree zero the spherical plane-wave expansion gives \((2/3)[j_0(\alpha)+j_2(\alpha)p_2(d\cdot q)]\); at \(\alpha\), \(j_2=-j_0\), so the maximum magnitude is \(|j_0|\). For \(l\ge6\) the elementary bound \(\sqrt{8/(15(2l+1))}<0.21\) follows from \(\|D_q\|_2^2=8/15\).

The [rational certificate](../../ball_endpoint_pairing.py) bounds every remaining degree \(1\le l\le5\) by \(0.21\), strictly below \(|j_0(\alpha)|\). It integrates the degree-50 Taylor polynomial for the phase at \(4.4934\) against the indicated polynomials with exact rational coefficients, maximizes each quadratic, and adds \(5^{51}/51!\) and the certified distance between \(\alpha\) and this rational argument. Those errors bound the dual norm directly because \(D_q\le1\) and orthogonal projection is a contraction. It certifies the signs of \(\sin x-x\cos x\) at 4.493 and 4.494, whose derivative \(x\sin x\) is strictly negative there. The positive values at the rational center for \(l=1,\ldots,5\) are respectively \(0.096691,0.161454,0.176547,0.129153,0.090108\), rounded for reference.

**What worked.** At the precise resonance the monopole costs only \(|j_0|\), and computing the low projections prevents the elementary \(1/\sqrt3\) cost of the degree-one sector from obscuring this optimum. **Scope.** The norm is optimal for the spherical harmonic unit ball; not every trace in that ball has to arise from a physical obstacle.

## Experiment 2. An upper bound for the physical sphere flux

For \(4.493\le\kappa\le4.53\), the real flux \(B_{\rm sph}=\operatorname{Re}\int_{S^2}\partial_rU\,\bar U\,d\omega\) satisfies \(B_{\rm sph}<12.983\). Let \(\Lambda_l=\kappa h_l^{(1)\prime}(\kappa)/h_l^{(1)}(\kappa)\) denote the exterior outgoing normal symbol; here the normal points toward increasing radius. Put \(s_l=\sqrt{2l+1}\|P_l w\|_2\). The incident self-flux is purely imaginary pointwise. The plane-wave expansion, the outgoing symbol, and degreewise Cauchy–Schwarz give
\[
 B_{\rm sph}/(4\pi)\ \le\ \sum_l \big(b_l s_l-c_l s_l^2\big),\qquad
 b_l=|\kappa j_l'(\kappa)+\overline{\Lambda_l}j_l(\kappa)|,\quad
 c_l=(-\operatorname{Re}\Lambda_l)/(2l+1).
\]
With \(\sum s_l<1\), every \(\rho>0\) gives the dual bound
\[
 B_{\rm sph}/(4\pi)\le\rho+\sum_l\frac{(b_l-\rho)_+^2}{4c_l}.
\]
The rational script certifies \(b_l<(1.02,0.985,1.24,0.85,0.38,0.13,0.06)_l\) for \(l=0,\ldots,6\) and \(-\operatorname{Re}\Lambda_l\ge1,1.04,1.16\) in the first three degrees. With \(\rho=0.87\) this gives \(B_{\rm sph}<12.982312\).

For reproducibility put \(H_l=\kappa^2|h_l|^2=\sum_{m=0}^l d_m\kappa^{-2m}\), \(d_0=1\), \(d_{m+1}=d_m(2m+1)[l(l+1)-m(m+1)]/[2(m+1)]\). Then \(\operatorname{Re}\Lambda_l=-1-\sum m d_m\kappa^{-2m}/H_l,\ \operatorname{Im}\Lambda_l=\kappa/H_l\). These exact spherical identities follow from differentiating the squared modulus and the real Wronskian. On 32 rational subintervals the script bounds \(j_l,j_l'\) by the Legendre integral and its degree-50 phase polynomial at the midpoint; the uniform derivative bounds \(1/2,1/3\) for \(j_l',j_l''\) follow by integrating \(|t|,t^2\) and using \(|p_l|\le1\). The outgoing symbols are bounded by direct interval evaluation of the positive polynomial. For \(l\ge7\), \(|h_{l-1}|\le|h_l|\) by their positive polynomials, hence \(|\Lambda_l|\le l+1+\kappa\). The regular spherical Bessel integral or alternating expansion gives \(|j_l|\le \kappa^l/(2l+1)!!\). Using \(\kappa j_l'=l j_l-\kappa j_{l+1}\), the resulting bound for \(b_l\) is below 0.42 at \(l=7,\kappa=4.53\) and decreases thereafter.

**What worked.** The usually discarded real negative self-flux has a separate coefficient at every degree. Only the first three degrees can be active after the scalar dual bound. **Scope.** This is a uniform upper bound; the actual signed flux can alternatively be integrated from the individual column.

## Experiment 3. Check the spatial current identity

Normalize the two first-angular ball modes \(g_i\) in volume \(L^2\), with initial axes \(e_1,e_2\); they solve \((\Delta+\alpha^2)g_i=0\), vanish on \(S^2\), and \(\partial_\nu g_i\) there is, up to a common sign, \(\alpha\sqrt{3/(2\pi)}(e_i\cdot\omega)\). This normalization follows from the Rellich identity and \(\int_{S^2}(e_i\cdot\omega)^2 d\omega=4\pi/3\). Set \(a_i=(e_i\cdot x)e^{-i\alpha d\cdot x}\) and
\[
 X=\sum_i(a_i\nabla g_i-g_i\nabla a_i).
\]
Its divergence is \(2i\alpha\sum_i (e_i\cdot d)g_i e^{-i\alpha d\cdot x}\). Its boundary normal trace is, with the same sign convention, \(\alpha\sqrt{3/(2\pi)}D_q\bar I_\alpha\), \(q=e_1\times e_2\). With \(Q\) the fluid component inside the ball, use the total field extended by zero across its soft walls. Then the ordinary volume divergence identity, valid weakly for this \(H^1\) extension, yields
\[
 \int_{S^2} U\,X\cdot\nu\,d\omega
 =\int_Q \big(\nabla U\cdot X+U\,\operatorname{div}X\big)\,dx .
\]
Thus all derivatives of \(U\) appear only at first order. The sign of the radial normalization does not change the absolute pairing. These constants can be combined with the independently derived discrepancy dipole estimates; this file verifies the pairing and sphere flux, not all ingredients of the enclosing-radius theorem.

## Experiment 4. The accessible volume controls its own Helmholtz norm

Let \(m=|Q|\), \(r_m=(3m/(4\pi))^{1/3}\) and assume \(\kappa r_m<\pi\). The measured trace implies \(|U|\le2\) on the measuring sphere, and \(U=0\) on the remaining boundary. Put \(h=(|U|-2)_+\in H^1_0(Q)\); ordinary truncation in the extended physical field gives the assertion even with rough wall contacts. The weak Kato inequality and the positive-part truncation give \(-\Delta h\le\kappa^2(h+2)\) in \(Q\). Testing on \(h\) and using Faber–Krahn first gives the elementary bound
\[
 \|U\|_{L^2(Q)}\le \frac{2\sqrt m}{1-\kappa^2 r_m^2/\pi^2}.
\]
A sharper comparison uses \(B_m\), the ball of volume \(m\). The maximum principle and Talenti's Dirichlet Poisson comparison give \(h^*\le K(h^*+2)\) on \(B_m\), where \(h^*\) is the positive symmetric decreasing rearrangement and \(K=\kappa^2(-\Delta_{B_m})^{-1}\). Indeed first solve the Dirichlet Poisson problem on \(Q\) with right side \(\kappa^2(h+2)\), which bounds \(h\) above, then rearrange. For rough \(Q\), exhaust the Poisson solution variationally by smooth inner domains and pass to strong \(L^2\) limits; the rearrangement is contractive in \(L^2\). The rearranged right-hand side is bounded by \(\kappa^2(h^*+2)\) on the comparison ball, also at inner exhaustion. Iterating the positive inequality leaves an \(L^2\) remainder tending to zero since \(\|K\|_{2\to2}=(\kappa r_m/\pi)^2<1\). The limiting upper function for \(h^*+2\) solves \((\Delta+\kappa^2)W=0\) with constant trace 2, thus \(W(r)=2j_0(\kappa r)/j_0(\kappa r_m)\). [Talenti's Poisson rearrangement theorem](https://numdam.org/item/ASNSP_1976_4_3_4_697_0/)

Consequently, with \(z=\kappa r_m\),
\[
 L^2:=\|U\|_{L^2(Q)}^2
 \le 4m\frac{3}{2z^2j_0(z)^2}\big(1-j_0(2z)\big).
\]
The right side increases with both \(\kappa,m\) for \(0<z<\pi\). It is \(4m\) times the normalized radial average of \([j_0(tz)/j_0(z)]^2,\ 0<t<1\). The logarithmic derivative \(t\cot(tz)-\cot z\) is nonnegative since \(x\cot x\) decreases on \((0,\pi)\). Also \(E=\|\nabla U\|^2_{L^2(Q)}=\kappa^2 L^2+B_{\rm sph}\). These estimates remain useful even if the rough accessible region has several parts.

**What worked.** The energy depends on \(L^2\) mass; bounding it through its equal-volume ball greatly reduces the loss from a global supremum estimate.

## Experiment 5. Exact current cancellation and a coupled geometric test at 4.530

Let \(\beta=5.763459\ldots\) be the first zero of spherical \(j_2\), and \(\eta=(\kappa^2-\alpha^2)/(\beta^2-\kappa^2)\) for \(\kappa\ge\alpha\). For a collision the two normalized dipoles are \(g_i=y(r)e_i\cdot\omega\), \(y=\sqrt{3(1+\alpha^2)/(2\pi)}\,j_1(\alpha r)\). Their discrepancy tail estimates give \(\int_Q \sum_i g_i^2\le2\eta\), \(\int_Q\sum_i|\nabla g_i|^2\le2\beta^2\eta\), and the \(L^2(Q)\) bound for any unit real linear combination is \(\sqrt\eta\). The reason is that one can select the projections onto the two-dimensional image of the three-dimensional discrepancy eigenspace orthogonal to the ball ground state. Its nonpositive form at \(\kappa^2\) and the next ball eigenvalue \(\beta^2\) control each high-mode preimage tail, which equals minus its projected dipole in \(Q\). [Full enclosing-ball proof and spectral construction](../../soft-ball-dipole-cauchy-test.md)

Put \(s=1-(q\cdot\omega)^2\). All real tangential terms in the test current cancel:
\[
 X=e^{-i\alpha d\cdot x}s[(ry'-y)\omega+i\alpha r y\,d],\qquad
 |X|^2=s^2[(ry'-y)^2+\alpha^2r^2y^2].
\]
Also \(G=\sum g_i^2=y^2s\) and \(H=\sum|\nabla g_i|^2=y'^2s+(y/r)^2(2-s)\). The [one-dimensional rational checker](../../ball_endpoint_pairing.py) gives \(|X|^2\le1.10(H+8G)\): after division by \(s^2\) the right-hand side decreases to its minimum at \(s=1\); the remaining radial quotient is verified on 4096 cells.

The sharper two-dimensional estimate couples the accessible volume with the part of the current on it. Pointwise compare \(6+|X|^2\) against \(1.71(H+4G)\) and its positive deficit. Integrating gives
\[
 6m+\int_Q|X|^2\le 1.71\cdot2(\beta^2+4)\eta+
         \int_B[6+|X|^2-1.71(H+4G)]_+ .
\]
This inequality needs no assumption about the geometry of \(Q\). Maximizing its volume and its squared current separately had charged for different possible locations of the accessible material.

The [standalone exact arithmetic certificate](../../ball_joint_current.py) bounds the last integral on \(1024\times1024\) rational cells in \(r\) and \(t=|q\cdot\omega|\). With \(v=j_1(\alpha r)/(\alpha r),\ d_1=j_1'(\alpha r)\), and \(C_0^2=3(1+\alpha^2)\alpha^2/(2\pi)\), the radial coefficients of \(H,G\) use \(C_0^2d_1^2,C_0^2v^2,C_0^2r^2v^2\). The coefficient of \(s^2\) in \(|X|^2\) is \(C_0^2[r^2(d_1-v)^2+\alpha^2r^4v^2]\). The checker uses upper endpoint bounds for this coefficient and lower endpoint bounds for \(H+4G\) in each cell, then integrates the outward-rounded constant against \(4\pi r^2\,dr\,dt\). The series and derivative errors for \(v,d_1\) come from their elementary cosine integrals and are included even at the origin and unit outer sphere.

At \(\kappa=4.530\) the full joint upper budget is \(4.337077\) rounded upward. It in particular forces \(m<0.723\), whence \(\kappa r_m<\pi\). Partition the possible volume into intervals of length \(0.001\). Bound \(L^2\) at the upper endpoint via Experiment 4, \(E\le13+\kappa^2 L^2\), and \(\int_Q|X|^2\) at the lower endpoint by the joint budget minus \(6m_{\rm low}\). The divergence term is bounded by \(2\alpha\sqrt\eta L\). After division by \(\alpha\sqrt{3/(2\pi)}\), the Cauchy estimate for the absolute boundary pairing is **less than 5.451557**, while Experiment 1 gives a real part **greater than 5.632500**. The same contradiction applies on the entire interval \([\alpha,4.530]\) by monotonicity of \(\eta\), the mass bound and the energy factors, and by the uniform flux estimate. Below \(\alpha\) the three-dimensional discrepancy space is already excluded by ball spectral counting. Thus the measured absolute harmonic enclosure certifies one-wave uniqueness through \(\kappa=4.530\) against arbitrary soft rivals.

**What worked.** The eigenfunction estimates constrain the volume and the current simultaneously. Retaining this dependence gives a larger measured radius than independently maximizing the two factors. **Scope.** All constants here require the recorded strict measured harmonic sum. No conclusion for arbitrary columns in an a priori enclosing ball beyond the dipole root follows from this test.
