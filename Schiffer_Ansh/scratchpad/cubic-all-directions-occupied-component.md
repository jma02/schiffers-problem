# Every single incident azimuth identifies the occupied cubic component

Fix the sound-soft solid \(D\) bounded by \(f(e^{i\theta})\), with
\[
 f(w)=2w+.32e^{.22i}/w+.16e^{.85i}/w^2+.045e^{-.41i}/w^3,
\]
and \(k=16\). For **every** real incident azimuth \(\alpha\), if an admissible planar sound-soft solid \(K\) has the same single far-field column, then **\(D\) is a connected component of \(K\)**. In particular this single wave determines \(D\) uniquely among all connected \(C^2\) solid rivals, for every prescribed \(\alpha\). The experiment puts no curvature, diameter, convexity or reach bound on the competitor. For an unrestricted rival, the remaining question is whether separate soft components can be added in the forward region. Separate earlier exterior verifiers exclude such components for several explicit direction intervals. [All-incidence inward certificate](cubic-all-incidences-inward.md) · [Additional full-uniqueness and exterior sector tests](cubic-exterior-modal-sectors.md)

## 1. An accessible marked point fixes the component

Let \(t_*\) denote the critical point of \(f\) near \(.6742554918+.0781233970i\). Put \(T=-\log |t_*|\), \(w_*=t_*/|t_*|\), \(X(v)=f(e^{-Tv}w_*)\), and \(p=X(0)\). Its physical polar angle is \(\gamma=0.1311800181842441\) to \(10^{-14}\). The occupied-point argument only needs a nonzero path from infinity to the *exterior side* of \(p\), on which the native field is nonzero except at the wall endpoint. The inward certificate provides the native continued pullback \(W(v)\), with \(W(v)\ne0\) on \(0<v\le1\) and \(W'(1)\ne0\), for every incident direction.

Suppose a rival has the same far-field column. By Rellich, a nonzero native path from infinity cannot first hit its Dirichlet wall. Thus \(p\notin\operatorname{int}K\). If \(p\) lay in the open exterior of \(K\), its field there would agree with the native analytic germ. On the inward physical path \(X(v)\) this equality continues until first wall contact, which the nonzero \(W\) prevents, including at \(v=1\). At the endpoint the rival field would be analytic and the derivative of its composite with \(X\) would be zero because \(X'(1)=0\). Therefore \(p\in\partial K\). This argument needs no assumption comparing the two bodies by inclusion.

The lower bound for \(|W(v)|/v\) at zero implies a nonzero native conormal at \(p\). Native Dirichlet scattering off the real-analytic wall has a real-analytic continuation across a wall neighborhood. In a small ball about \(p\) its continuation equals the rival field throughout the connected rival-exterior side by unique continuation from the accessible exterior germ. Some real phase of the field has nonzero gradient at \(p\), and the local zero set of that phase is exactly the native wall. The rival wall coincides locally and its exterior has the native orientation there.

Propagate this coincident open arc around the native Jordan component. At a limiting point the rival exterior in a small ball is still connected and the equality of the two Helmholtz germs persists from the preceding shared open side. A nontrivial real phase vanishing on the walls is real analytic in the whole native ball. At a critical zero its distinct real nodal arcs have distinct tangent lines, by the planar harmonic leading homogeneous term and analytic resolution of its simple angular zeros. A \(C^1\) rival curve passing through the endpoint with the native tangent must therefore follow the same arc. This proves openness and closedness on the compact native Jordan curve, with the same material side throughout. The filled native interior is one rival component.

## 2. A nonzero ray over the complete rear half of the physical wall

Write \(z=f(e^{i\theta})\), \(u=z/|z|\), and
\[
 z_\eta=z+\eta(2.7u-z),\qquad 0\le\eta\le1.
\]
For every incidence \(d\) and each \(u\cdot d\le0\), the native outgoing field satisfies
\[
 1-|U^{sc}(z_\eta)|^2>.12\,\eta,\qquad0<\eta\le1.
\]
At larger radii the verified all-incidence \(60^\circ\) sector contains the whole rear hemisphere. Hence the full radial ray from \(z\) to infinity is nonzero except at its wall endpoint.

The known bank represents \(U=I-S+\text{error}\). For its finite scattered sum form
\[
 J(\theta,\alpha,b)=
 \frac{|S(z)|^2-|S(z_\eta)|^2}{\eta},\qquad
 \eta=(1-\cos b)/2 .
\]
At \(\eta=0\) this has its continuous derivative value. The verifier uses 4,096 wall angles, 1,024 incident angles and 640 points in the even periodic parameter \(b\). It pads the angular mask by \(2.775(2\pi/4096)/1.5+2\pi/1024\), since the derivative of the physical argument of \(z\) is at most \(2.775/1.5\). The smallest retained rear corner value exceeds .13659. The global observed second differences in the three coordinates are below .000210, .003909 and .001071, respectively.

### Pure-coordinate analytic bounds

In either one of the strips \(|\Im\theta|\le.02\) or \(|\Im b|\le\log(1.2)\), with the other arguments real, the quotient extends with modulus below \(10^{13}\). To remove its apparent zero denominator, use minus the integral over \(0\le s\le1\) of the derivative of \(|S(z_{s\eta})|^2\) with respect to the fraction. Complexify a conjugate field factor by Schwarz reflection of its arguments.

For the first strip the two Laurent wall characteristics move from the real coordinates by at most \(2.32(e^{.02}-1)+.16(e^{.04}-1)+.045(e^{.06}-1)<.057\). Each angular derivative has modulus below 2.87. The normalized outer target has characteristic \(2.7(g/g^\#)^{1/2}\); its modulus is below 2.81 and its differentiated logarithm is bounded by \(2.87/(1.5-.057)\). Its displacement is below .112. In the second strip the fraction moves by at most \((1.2-1)/2=.1\), so the target moves by at most .12 since the radial segment length is at most 1.2. The real target-source clearance throughout is \(>.14999\). The geometric-mean disk bound for the two characteristic factors gives \(\Re\rho>.0299\), \(|\Im\rho|\le.12\) for all the intervening complex distances, where \(\rho\) is the continued source distance. Direct differentiation of \(\rho^2\) bounds \(|\partial_\eta\rho|<210\) in the second strip and \(<186\) in the first. On this region \(|H_0^{(1)}(16\rho)|<8.0\), \(|H_1^{(1)}(16\rho)|<21\) by the rotated Hankel integral. The total source strength over incident orders is below 11,417. These estimates give \(2\sup|S|\sup|S_\eta|<10^{13}\). The incident angle dependence of \(J\) is an exact trigonometric polynomial of degree at most 224.

### From discrete differences to continuous bounds

Use trigonometric interpolation \(T_\theta\) at all wall nodes. Its Lebesgue norm is below 7.375 by summing the absolute cardinal kernels on one mesh interval (the two nearest each cost at most one). Its uniform error is at most \(4M e^{-.02(4096)/2}/(1-e^{-.02})<.003286\), \(M=10^{13}\). For the other two variables use the sampled de la Vallée Poussin kernel
\[
 V=(m F_m-nF_n)/(m-n),\quad m=N-n,
\]
with the mass-one Fejér kernel \(F_j\) of bandwidth \(j-1\). This discrete convolution reproduces every polynomial of degree at most \(n\): the higher reciprocal sampling frequencies lie beyond its support. Its norm is at most \(L=N/(N-2n)\), by positivity and unit discrete mass of each shifted Fejér kernel. Use \(n=224,N=1024\) for incidence and \(n=235,N=640\) in \(b\). The respective norms are below 1.778 and 3.765. Incidence interpolation is exact. The \(b\)-error is at most \(\epsilon_b=(1+L_b)2M(1.2)^{-236}/(1-1/1.2)<.000118\).

Here is the curvature estimate used for actual nodal second differences \(D\). For a trigonometric polynomial \(P\) supported in the Nyquist interval, the grid samples of \(-h^2P''\) are obtained from \(-\Delta^2 P\) by the multiplier
\[
 q(\omega)=\left[\frac{\omega/2}{\sin(\omega/2)}\right]^2
 =\left[\frac{\arcsin\sqrt{s}}{\sqrt{s}}\right]^2,\quad
 s=\sin^2(\omega/2).
\]
The power series in \(s\) has nonnegative coefficients with sum \(\pi^2/4\); \(s\) itself is a discrete convolution of norm one. Thus the sample supremum grows by at most \(\pi^2/4\). Reconstruct \(P''\) by the same interpolator of norm \(L\) and integrate twice between the linear endpoints. This bounds the departure from the linear chord by \(\pi^2 L D/32\). For the noninterpolatory \(b\)-kernel first apply the estimate to the true degree-235 Fourier truncation, which is reproduced. Its sample differences cost an additional \(4\epsilon_b/(1+L_b)\); the truncation and recovery also cost at most \(\epsilon_b\) in comparing the operator to the linear chord. Incidence already has the required degree. For wall-angle trigonometric interpolation use its own exact sample interpolant with no extra nodal loss.

Tensor telescoping bounds both the true-to-reconstructed error and the reconstructed-to-trilinear error by summing their one-variable errors with factors \(1,L_i,L_iL_j\) for an arbitrary permutation. Each may take its independently best order. The trilinear polynomial is bounded below by its smallest included corner. After numerical and native transfers the continuous rear-half lower bound exceeds .12.

### Numerical and physical error in the wall quotient

The source/target distance and point-source Taylor table are taken from the verified original network. Away from the first \(\eta=.001\), each source potential has target argument error \(<8\,10^{-14}\) using Arb target coordinates rounded to \(2\,10^{-15}\), with absolute final kernel error \(<5\,10^{-14}\). One complex length-448 classical dot product costs at most \(12\cdot449\,2^{-53}\) times its absolute term sum, including the four real products and summations. Adding the normalized Fourier-root and butterfly errors leaves less than \(2.5\,10^{-9}\) total sample error for a scattered field. The numerical fields have modulus below 2 and the wall modulus is at most \(1+3.309\,10^{-11}\). The resulting error in \(J\) is below \(3\,10^{-5}\) for \(\eta\ge.001\).

For \(0\le\eta<.001\) the same kernel-polynomial center is used for both targets; the argument offsets have magnitude below .053. Compute its divided difference by Horner, and multiply by the stable expression
\[
 16\,\frac{2\Re((z-y)\overline{v})+\eta|v|^2}{|z_\eta-y|+|z-y|},\qquad v=2.7u-z.
\]
The missing Taylor derivative is bounded by \(\sum_{j\ge11}.55j(.053)^{j-1}<1.2\,10^{-12}\) before the factor of at most 19.2. The geometry, table rounding, Horner arithmetic and 448-term summation leave less than \(10^{-6}\) error in the resulting first divided difference \(D\) after combining all source strengths. Its sampled modulus is checked below 50. Evaluate \(J=-2\Re(D\overline{S(z)})-\eta|D|^2\), so the same \(3\,10^{-5}\) reserve suffices down to the wall.

Finally let \(e\) be the native-minus-trial scattering error with the matching sign. Its initial magnitude is below \(3.309\,10^{-11}\), and its radial increment costs at most \(1.2\eta(3.197\,10^{-6})\). In expanding the native-minus-trial change in squared amplitude, group \((S(z_\eta)-S(z))\overline{e(0)}\) separately from \(S(z_\eta)\overline{(e(\eta)-e(0))}\). The first uses the direct gross real bound \(|S_\eta|<60000\); the second uses \(|S(z_\eta)|\le|S(z)|<1+3.309\,10^{-11}\) wherever the proved trial \(J\) is positive. Including the difference of \(|e|^2\) costs less than \(2\,10^{-5}\) after division by \(\eta\). [Near-hemisphere verifier](cubic-near-lit-hemisphere.py) · [Physical gradient certificate](cubic-incidence-native-residual.md)

## 3. Two wall collars reach the same critical mark

Let \(p'\) be the native wall point on the physical radial direction \(-p/|p|\). Star-shapedness gives a unique such point and splits the native wall into two arcs from \(p\) to \(p'\). When \(p\) is in the rear half, Section 2 supplies its accessible ray directly. Otherwise \(p'\) is in the rear half. For each such incident azimuth, one of the two closed arcs has a native radial conormal of modulus **greater than .001784** at every point. Because \(U=0\) on the wall and the radial direction is uniformly transverse, compactness of this chosen arc gives an adjoining connected exterior collar on which the complex field is nonzero. It joins the radial approach to \(p\) to the nonzero ray from \(p'\). Section 1 now applies for every azimuth.

The [conormal verifier](cubic-paired-conormal-certificate.py) checks the critical-point enclosure by Rouché, then uses 4,096 nodes in each of the wall and incidence angles. Evaluate \(Q=\partial_{z/|z|}(I-S)\), the true-wall radial derivative of the trial. For the analytic total it is a positive physical factor times the usual native conormal. The analytic interpolation uses a width .04 in the wall parameter and .15 in incidence. On the former strip the wall displacement is at most \(2.32(e^{.04}-1)+.16(e^{.08}-1)+.045(e^{.12}-1)<.116\), leaving real part of each continued \(\rho\) above .0339. The radial direction's two continued characteristics have modulus below 1.09. The distance derivative is bounded by \((4.974+.116)1.09/.0339<165\). The rotated order-one Hankel bound is below 18 there. This and the full source sum give \(|Q|<2\,10^8\). On the incidence strip the weighted strength is below \(11417e^{112(.15)}\), with real-axis \(|H_1(16\rho)|<.6\); the direct incident derivative is below \(10^4\), giving \(|Q|<10^{12}\).

Project each cell's four complex corners on a common unit direction chosen from their sum. Their smallest projection is a lower bound for its bilinear interpolant. The degree-eleven tensor correction uses the local second differences of \(Q\), exactly as in the previous sector proof, with \(L<1.633,C<.718\). Cauchy estimates on the two strips give combined pure remainder below \(5.345\,10^{-5}\). On the real source clearance the differentiated kernel-table derivative remainder is bounded by \(\sum_{j\ge11}.55j(1/32)^{j-1}\) before its factor at most 16. Input argument errors, all source-strength summations and the 12-stage Fourier transform together cost less than \(10^{-6}\) per conormal node. The native gradient correction is \(3.197\,10^{-6}\). Each angular arc is padded by .004 radians of *physical* angle at both endpoints, exceeding the physical change of angle in a spatial mesh interval. The tested front angular family has a further .01 cosine margin at its two ends. Compute the minimum over each separate closed arc in each incidence cell, then take the larger of its two arc lower bounds. The smallest result is .0017842846, attained in incidence cell 46.

**What worked.** One of two alternative wall arcs suffices. An isolated small conormal in one arc cannot obstruct the second path. The critical mark converts these exterior tests into recovery of an entire connected component. **What failed.** A stronger outgoing-intensity sign test on the complete near collar already has negative sampled values at some azimuths \(85^\circ\) from the incidence. The proof uses this intensity test only on the rear half. It does not yet eliminate every disconnected ghost in the remaining forward region.

Reproduce the verifications from the shell worktree:

    python cubic-corotating-sectors-certificate.py
    python cubic-near-lit-hemisphere.py
    python cubic-paired-conormal-certificate.py
