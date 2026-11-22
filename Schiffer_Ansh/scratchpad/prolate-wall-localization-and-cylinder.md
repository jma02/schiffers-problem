# Wall localization in long prolate enclosures from one plane wave

Let \(K\subset D\Subset E\) be three-dimensional sound-soft solids, with the same prescribed incident plane and frequency \(k\). Here \(E\) is a reporting enclosure and the known reference is \(D\). Let \(\Delta=F_D-F_K\), \(P_D=-4\pi\Delta(d)+2ik\int\Delta\overline{F_D}\), and \(q_D=\partial_\nu U_D\). The relative optical identities give \(\operatorname{tr}G=\Re P_D\), \(k\|\Delta\|_2^2=\Im P_D\). Write \(M_B\) for the real \(2\times2\) Gram of the known source quadratures \((\Re q_D,\Im q_D)dS\) restricted to a ball \(B=B_r(p)\Subset E\), \(p\in\partial D\), in the dual of \(H^1_0(B)\) equipped with \(\|\nabla\cdot\|_2\). Each eigenvalue of \(M_B\) is positive. A zero eigenvalue would make a real conormal quadrature vanish on an open true wall patch, giving both Cauchy data zero for a nonzero standing component of the native incident field. [Existing second-eigenvalue relative estimate, §9](native-nested-pressure-rotation-and-slab.md)

## 1. A local dual estimate with coefficient one

For a nonresonant prolate enclosure use the compact potentials \(\phi_1,\phi_2\), native angular correction \(C_L\), and \(Q(v,w)=\int_E(\nabla v\cdot\nabla w-k^2vw)\) from the [prolate index proof](prolate-cosine-index-and-polar-guards.md). The list \(L\) includes every negative weight. If \(K\cap B=\varnothing\) and \(\lambda_1(E)>k^2\), one has
\[
                         M_B\preceq G-C_L .
\]
Indeed for any real two-vector \(u\) and real \(h\in H^1_0(B)\), the local conormal pairing is \(Q(\phi_u,h)\), where \(\phi_u=\sum u_i\phi_i\), since the equivalent surface source is outside \(B\). Cauchy–Schwarz for \(Q\) and \(Q(h)\le\|\nabla h\|^2\) give \(u^TM_Bu\le Q(\phi_u)\le u^T(G-C_L)u\).

If \(\lambda_1(E)<k^2<\lambda_2(E)\), select a unit \(u\) so \(\phi_u\) is \(L^2\)-orthogonal to the first real mode. Then \(Q(\phi_u,h)=Q(\phi_u,h_+)\), where \(h_+\) omits the first projection. The form is positive on this spectral complement, and \(Q(h_+)\le\|\nabla h\|^2\) by the full Dirichlet spectral expansion. Thus
\[
 \lambda_{\min}(M_B)\le\lambda_{\max}(G-C_L).
\]
Consequently, with \(\tau=\max(0,\max_jY_j(t)/J_j(t))\), the finite native correction implies
\[
 2\lambda_{\min}(M_B)
      \le \Re P_D+4\pi|\Delta(-d)|+(1+2\tau)\Im P_D .
\]
This exact coefficient on the local dual norm uses the strict clearance of \(B\) inside the enclosure. A larger native matrix \(M_B\) than the indicated data allow forces \(K\cap B\ne\varnothing\). In the subcritical case tracing the matrix already gives \(\operatorname{tr}M_B\le\Re P_D+\tau\Im P_D\). The corrected angular version retains phase and can be stronger.

For an example that uses the second eigenvalue genuinely, take a prolate \(E\) of aspect \(a/b>10\) and \(k^2=(\lambda_1(E)+\lambda_2(E))/2\). Arbitrary fixed frequency can instead be obtained by scaling this enclosure. Its transverse circular-cylinder bound gives \(k b>j_{0,1}>2\), so its circumscribed ball has \(ka>20\) and its infinite circular cylinder already exceeds the first transverse threshold. Choose a slightly contracted copy as the true \(D\), close enough that \(\lambda_1(D)<k^2\), or any other admissible truth strictly inside. The finite prolate estimate still gives one-sided wall stability against every nested \(K\), using the calibrated optical reading and backscatter. For each fixed \(r\) less than the guard clearance, \(\min_{p\in\partial D}\lambda_{\min}(M_{B_r(p)})>0\) by compactness and local dual tests. Hence convergence of these two complex readings forces \(\sup_{p\in\partial D}\operatorname{dist}(p,K)\to0\).

## 2. Relative cylinder formula and a uniform zonal correction below cutoff

Suppose \(D\) fits strictly inside an infinite circular cylinder \(C\) of radius \(b\), with \(kb<j_{0,1}\). The same local conclusion holds with no axial length constant. Apply the [partial Fourier proof, §1](infinite-cylinder-and-slab-one-wave.md) to \(W=S_k\delta\), the outgoing potential of the physical conormal difference, whose pattern is \(-\Delta\). Its self-energy real part is \(\Re P_D\). Let \(\psi\in H^1_0(C)\) be its zero-trace Dirichlet source solution. Subtracting the regular interior lift, or integrating by parts before taking the axial Fourier transform, gives
\[
 \operatorname{tr} M_B\le Q_C(\psi)
 \le \Re P_D+
 k\sum_{m\in\mathbb Z}\int_{S^2}
 \frac{Y_{|m|}^{\rm cyl}(kb\sqrt{1-\omega_3^2})}
      {J_{|m|}^{\rm cyl}(kb\sqrt{1-\omega_3^2})}
       |\Pi_m\Delta_c(\omega)|^2\,d\omega .
\]
Here \(\Delta_c=e^{ik b_0\cdot\omega}\Delta\) with any \(b_0\) on the axis, \(\omega_3\) is the direction cosine along it, and \(\Pi_m\) is azimuthal Fourier projection. The first inequality applies the local dual estimate separately to the real and imaginary parts. The second drops the nonpositive evanescent boundary pairing. The axial Fourier normalization in the cited proof is \(2\pi\sum_m\int_{-k}^k|f_m(\eta)|^2\,d\eta=k\|\Delta\|_2^2\). The outgoing difference and its gradient decay as \(1/|z|\) at the two axial ends so the finite-energy argument applies directly. There is no second illumination and no assumption that the difference is itself a physical obstacle column.

This identity also compares the prolate and cylindrical radial functions. Take a single real prolate layer \(\Phi_{nm}\,d\omega\) on a confocal spheroid of waist \(b\). Its cosine energy is \(-kJ_{nm}Y_{nm}\), its radiated intensity is \(J_{nm}^2|\Phi_{nm}|^2\), and it has only absolute azimuthal order \(m\). The same argument with this source gives
\[
 \frac{Y_{nm}(t)}{J_{nm}(t)}
 <
 \int_{S^2}\frac{Y_m^{\rm cyl}(kb\sqrt{1-\omega_3^2})}
                  {J_m^{\rm cyl}(kb\sqrt{1-\omega_3^2})}
                  |\Phi_{nm}(\omega)|^2\,d\omega
 \le\frac{Y_m^{\rm cyl}(kb)}{J_m^{\rm cyl}(kb)} .
\]
To handle tangency at the prolate equator, first use cylinders of radius \(b'>b\). A fixed smooth local test inside \(C\) that pairs nontrivially with this layer supplies a strictly positive lower bound on \(Q_{C_{b'}}(\psi)\), independent of \(b'\). Dominated convergence of the angular integral holds as \(b'\downarrow b\), since at the poles the angular square vanishes as \((1-\omega_3^2)^m\) for \(m>0\) and the \(m=0\) logarithm is integrable. The angular projection is nonzero and \(J_{nm}(t)\ne0\) by the transverse Dirichlet gap. The last inequality is the radial Wronskian monotonicity of \(Y_m^{\rm cyl}/J_m^{\rm cyl}\). This comparison is direct and requires no interchange of a growing focal-length limit with an angular mode sum.

For \(kb=2\), \(Y_0^{\rm cyl}(2)/J_0^{\rm cyl}(2)<2.280\) and \(Y_1^{\rm cyl}(2)<0\). All higher order ratios are smaller by the adjacent-order Wronskian since the \(J_m^{\rm cyl}\) are positive before the first circular \(J_0\) zero. Thus **only prolate zonal modes can have a negative calibration weight at this waist, at every focal length**. The cylinder gives the following length-independent finite data estimate for a missed ball,
\[
 \operatorname{tr}M_B\le
       \Re P_D+2.280\, k\,\|\Pi_0\Delta_c\|_2^2
       \le\Re P_D+2.280\,\Im P_D .
\]
The first upper bound can also use the positive part of the latitude-dependent monopole weight inside the integral. For example take \(k=1,\ f=10,\ b=2,\ a=\sqrt{104}\) and any smooth true solid strictly inside that spheroid. If \(q_D(p)\ne0\), a fixed-sign quadrature and a rescaled nonnegative bump on \(B_r(p)\) give \(\operatorname{tr}M_{B_r(p)}\ge c_p |q_D(p)|^2 r^3\) for \(r\) sufficiently small. The wall integral has size \(\gtrsim |q_D(p)|r^2\) and the squared gradient norm costs \(O(r)\). Thus the cube root of the displayed statistic controls distance from \(p\) to every nested rival for sufficiently small data difference. The reporting constant \(2.280\) is independent of the length and of the rival. The local conormal constant depends on the true wall. [Interval check at electrical waist two](prolate_monopole_guard_certificate.py)

**What worked.** Testing the positive Dirichlet spectral subspace gives a unit coefficient on the localized reference pressure. The circular waist bounds the entire prolate nonzonal sector by its true propagating-energy sign. **What failed.** The infinite cylinder cannot carry the one-negative-mode argument above its transverse cutoff, since its negative axial-frequency band is infinite dimensional. The finite spheroid retains its second-eigenvalue interval in that regime.
