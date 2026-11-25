# Six receivers of the native oval exclude every soft solid in a disk through its first resonance

Use the same nonsymmetric soft oval, incidence \(e^{16ix_1}\), wavenumber and 96 equispaced angular receiving nodes as in the [original Gaussian certificate](gaussian-beam-nested-ovals.md). Let \(y(\omega)\) denote its measured angular column in the native normalization \(-F/c_k\). Six values of \(|y|\) imply that **every bounded admissible sound-soft solid with these six magnitudes has circumradius greater than \(3.8317059/16=0.23948161875\)**. Thus intensity measurements suffice by taking their square roots. The enclosing center, number of components, curvature, wall clearance and trapping of the rival are unrestricted. The guard's dimensionless radius lies above the first Dirichlet threshold \(j_{0,1}\simeq2.40483\) and just below the second, \(j_{1,1}\simeq3.8317059702\).

## 1. One real phase has positive interior energy deficit

Take a strictly enclosing guard disk \(B_R(c)\), \(z=kR\), with exactly one strictly lower Dirichlet eigenvalue and no eigenvalue at \(k^2\). Recenter the coordinates, and remove the common incident phase \(e^{ikd\cdot c}\) from the whole field. This changes the measured pattern to \(y_c(\omega)=e^{ikc\cdot(\omega-d)}y(\omega)\), preserving all angular magnitudes and the exact complex forward sample. Write the zero-filled total field as \(U^0\). For any real phase \(v=\Re(e^{-i\phi}U^0)\), let \(L(v)\) solve regular Helmholtz in the whole disk with the same outer trace. For some \(\phi\), the real \(H^1_0(B_R)\) function \(v-L(v)\) is orthogonal to the single negative Dirichlet eigenfunction. Indeed this imposes only a real homogeneous linear condition on \((\cos\phi,\sin\phi)\). The Dirichlet energy \(\mathcal Q(v-L(v))=\int_{B_R}(|\nabla(v-L(v))|^2-k^2(v-L(v))^2)\) is nonnegative. Green's identity, the zero trace on every possible material wall, and energy orthogonality of the regular lift give
\[
         \int_{\partial B_R}v\,[\partial_r v-\partial_r L(v)]\ge0 .
\tag{1}
\]
No uniform estimate for the norm of a possibly trapped total field enters (1).

Use complex angular harmonics \(e^{il\theta}\), with angular mean as the \(L^2\) normalization and \(n=|l|\). The centered incident plane has regular coefficients \(a_l=i^n e^{-il\theta_d}\). On the free circle the scattered field is \(\sum_l b_l H_n^{(1)}(kr)e^{il\theta}\), where
\[
 b_l=-(i/4)i^n\widehat y_{c,l},\qquad
 \sum_l|b_l|^2=-\Im y(d)/4=:B^2 .
\tag{2}
\]
The coefficient relation follows from the outgoing single-layer expansion and the plane Fourier series. The flux identity follows by splitting each incident \(J_n\) equally into incoming and outgoing waves: zero wall flux gives \(\sum_l(|b_l|^2+\Re(b_l\overline{a_l}))=0\). This sum converges absolutely by smoothness of the physical far pattern; the incoming plane coefficient vector itself is not square summable.

Write the chosen real phase outside \(K\) as \(\sum_l(g_lJ_n+h_lY_n)e^{il\theta}\). The coefficients of the projection of \(e^{-i\phi}b_l\) onto real angular functions are \(p_l\), and those of the projection of \(i e^{-i\phi}b_l\) are \(h_l\). In particular
\[
 g_l=a_l^\phi+p_l,\quad
 a_l^\phi=e^{-il\theta_d}\Re(e^{-i\phi}i^{|l|}),\qquad
 \|p\|_2^2+\|h\|_2^2=B^2 .
\]
On \(\partial B_R\), \(L(v)\) has coefficient \(g_l+(Y_n(z)/J_n(z))h_l\) multiplying \(J_n\). The identity \(J_nY'_n-J'_nY_n=2/(\pi z)\) in (1) gives
\[
     \sum_l[-Y_n(z)/J_n(z)]|h_l|^2
        \le \Re\sum_l\overline h_l(a_l^\phi+p_l).
\tag{3}
\]
All series here converge since there is a free collar about the strictly enclosing circle.

## 2. Center-independent antipodal filters

Define \(s_l=t-Y_{|l|}(z)/J_{|l|}(z)>0\) for a chosen \(t>0\). Put
\[
 A^2=\max\left\{\sum_{l\ {\rm even}}s_l^{-1},
                         \sum_{l\ {\rm odd}}s_l^{-1}\right\},\qquad
 C=\frac{t+\sqrt{1+t^2}}2 B^2,\qquad
 H=\frac{A+\sqrt{A^2+4C}}2 .
\]
Weighted Cauchy in (3) and the two real-phase parities of \(a^\phi\) show \(\sum s_l|h_l|^2\le H^2\). Indeed \(t\|h\|^2+\Re\langle p,h\rangle\le C\) by the largest eigenvalue of the real matrix with diagonal entries \(t,0\) and off-diagonal entries \(1/2\).

The regularized angular function corresponding to the real irregular coefficients has the exact identity
\[
 S(\theta)=\sum_l i^{-|l|}h_l e^{il\theta}
 =\tfrac18\left(e^{-i\phi}y_c(\theta)+
                       e^{i\phi}\overline{y_c(\theta+\pi)}\right).
\tag{4}
\]
Indeed \(h_l=(i e^{-i\phi}b_l-i e^{i\phi}\overline{b_{-l}})/2\); the \((-1)^{|l|}\) in the second term is precisely an antipodal shift. For \(\Delta=2\pi/96\), \(C_jS=(S(j\Delta)+S(-j\Delta))/2\), the weighted estimate now gives
\[
       |S(0)-C_jS|
           \le H\left(\sum_l(1-\cos(jl\Delta))^2/s_l\right)^{1/2}.
\tag{5}
\]
The target lower bound uses only magnitudes of six sampled directions. Uniformly in the unknown center and \(\phi\),
\[
  |S(0)|\ge D_0=\big(|y(0)|-|y(\pi)|\big)/8,\qquad
  |C_jS|\le D_j=\tfrac1{16}
       \sum_{\theta=\pm j\Delta}\big(|y(\theta)|+|y(\theta+\pi)|\big).
\tag{6}
\]
The prescribed incidence is \(\theta_d=0\). With actual optical power (2), (5)–(6) are a finite necessary condition for the data to come from any disk of radius \(R\). In fact \(B^2\le |y(d)|/4\) suffices, so the calculation uses only magnitudes, including at its forward node. The complete angular pattern need not be reconstructed, even for the unknown translated candidate. The real phase may depend on both the candidate and the center.

The [Arb certificate](oval-antipodal-circumradius.py) encloses the native outer readings independently of the numerical linear solver, using the original interval-validated RMS boundary residual technique. At \(z=3.8317059\), \(t=15000000\), it gives
\[
     D_0-D_1>3.54,\qquad H\left(\sum_l(1-\cos(l\Delta))^2/s_l\right)^{1/2}<2.66 .
\]
For the tail \(|l|\ge40\), \(J_{|l|}(z)>0\) and \(|Y_{|l|}(z)|>1\) with negative sign. The latter follows by the \(Y\) recurrence from the interval check at orders 39 and 40. Thus \(1/s_l\le (z/2)^{|l|}/|l|!\), by the real-axis Sonine inequality. The tail is summed geometrically. Every claimed guard has exactly one negative slot. For \(0<x<4\), \(J_l(x)>0\) when \(l\ge3\) by the first two alternating series terms, and \(J_2(x)>0\) by the first four: the reduced lower polynomial \(1-s/3+s^2/24-s^3/360\) decreases to \(7/45>0\) on \(s=x^2/4\in[0,4]\). Therefore \(J_1(x)/x\) is strictly decreasing there, and the certified \(J_1(z)>0\) gives \(J_1>0\) throughout \((0,z]\). Consequently \(J'_0=-J_1<0\) there and \(J_0(z)<0\) gives precisely one zero. Strict verified gaps and uniformly convergent modal tails persist at slightly larger radius, treating any candidate touching the closed test disk.

The same argument accepts more filters. For integer \(m>1\), the combination \(S(0)-(m^2C_1S-C_mS)/(m^2-1)\) cancels both the constant and the quadratic Taylor terms in its angular multiplier. Its measured lower bound is \(D_0-(m^2D_1+D_m)/(m^2-1)\). With \(m=4\) the ten receiving nodes at \(0,\pm\Delta,\pm4\Delta\) and their antipodes push \(kR\) to \(3.83170597\), with certified lower \(2.6357\) versus upper \(1.905\). These are angular observations of a single native traveling illumination.

The tested per-node PDE approximation uncertainty is less than \(0.138541\) in this normalization. The assertions survive additional complex errors from actual measurements of size \(1.6\) per node in the six-node test and \(1.2\) per node in the ten-node test. With an additional disk of radius \(\eta\) at every sample, \(B^2\) increases by at most \(\eta/4\), and (6) loses at most \(\eta/4\) in each separate \(D_j\) bound. These losses, propagated through (5), are verified in the same script.

**What worked.** The disk's only negative energy direction can be eliminated by choosing a real quadrature of a single physical field. Its angular curvature is bounded on the entire centered frame. The rapid fall of the original oval's forward peak, compared with weak amplitudes at all the antipodal nodes, is too large for every such quadrature and every translation. **Limitation.** Once the two dipole Dirichlet eigenfunctions have both crossed \(k^2\), the disk has three negative directions. Choosing one real quadrature no longer guarantees (1). The result is a lower circumradius bound and allows larger competitors.

## 3. A second Gaussian reading with nonnegative angular weights

At the same waist \(p=z_{\rm oval}(2.12)\), multiply each original positive Gaussian weight by the Fejér angular kernel of degree 47 and renormalize. Its values at \(\theta_j=2\pi j/96\) are \(48\) at zero, zero at other even nodes, and \(1/(48\sin^2(\theta_j/2))\) at odd nodes. The physical normalized modulus is \(>64.95\). For \(z=2.4048\) the positive-disk DtN scalar bound of the [subcritical guard](nonstar-beam-supercritical-guards.md), in this planar normalization, is
\[
     |L_K|\le4\sqrt{1+t^2}\sum_{l\in\mathbb Z}(t-Y_{|l|}(z)/J_{|l|}(z))^{-1}
        <59,\qquad t=80000 .
\]
Here \(J_0(z)>0\) and the positivity argument of §2 shows the guard is below its first Dirichlet eigenvalue. The factor four follows from \(2\pi R|\gamma_l|^2/\Im T_l=4\), where \(\gamma_l=-2i/(\pi R H_l^{(1)}(z))\) is the regular plane residual, and \(T_l=kH_l'/H_l\) the outgoing DtN eigenvalue. For each single plane receiver the disk center and radius in the rotated energy estimate are each at most \(2\sqrt{1+t^2}\sum_l1/s_l\): insert the Wronskian into the centered guard ellipsoid, giving center \(2(1-it)\sum_l e^{il(\theta_\omega-\theta_d)}/s_l\) up to a unit phase, and the stated radius. The unit-total-variation Gaussian filter preserves this bound under translation. Thus this positive Gaussian-based filter alone yields \(R>0.1503\). Its improvement over the original focused scalar is smaller than the one obtained by retaining the antipodal information in §2.

## 4. A radius greater than 0.95625 for every star-shaped rival at any location

Use only the 96 original intensities and their alternating mean
\[
               Q_{48}=\frac1{96}\sum_{j=0}^{95}(-1)^j|y(\theta_j)|^2 .
\]
This number is exactly invariant under translation. Write \(x'=k(x-c)\) to set \(k'=1\), \(z=kR\), and keep the native two-dimensional far-source normalization, which is unchanged under this scaling. Let \(w=U-I\). On \(A=\{z<r<z+e\}\), write \(W_l=\int_z^{z+e}r|H_{|l|}^{(1)}(r)|^2dr\). Parseval and (2) give \(\sum_l W_l|\widehat y_{c,l}|^2=16\|w\|_{L^2(A)}^2/(2\pi)\). With \(s_j=\sum_{l\equiv j\pmod {96}}1/W_l\), alias the complex amplitudes first. The discrete Fourier transform of their intensities then pairs each residue \(j\) with \(j+48\). Cauchy on each residue, followed by \(2ab\le a^2+b^2\) on opposite residues, yields
\[
 |Q_{48}|\le
     \frac{16\|w\|_{L^2(A)}^2}{2\pi}
             \max_{0\le j<48}\sqrt{s_j s_{j+48}} .                     \tag{7}
\]
The unknown center never affects the observable. All alias orders, including the highest discrete angular frequency, are retained.

For a solid star-shaped about any \(b\in K\subset\bar B_z(c)\), the inhomogeneous exterior Morawetz bound supplies \(\|w\|_{L^2(A)}\). Use a radial cutoff \(\chi\) equal to one in the disk, decreasing to zero over a width \(a=14\) by \(1-3u^2+2u^3\), \(u=(r-z)/a\). The outgoing \(v=w+\chi I\) has zero trace on the wall and forcing \(f=(\Delta+1)(\chi I)\) in this larger annulus. Set \(\ell=2z+a\) so this annulus and \(A\) are inside \(B_\ell(b)\). The multiplier \((x-b)\cdot\nabla +1/2-i\max(\ell,|x-b|)\) has nonnegative inner-wall term, zero flux at infinity and nonnegative bulk terms, with bulk energy \(|\nabla v|^2+|v|^2\) throughout \(B_\ell(b)\setminus K\). Cauchy on the source therefore gives
\[
 \|w\|_{L^2(A)}
 \le 2\sqrt{2\ell^2+1/4}\,
 \left(2\pi\int_z^{z+a}r[(\chi''+\chi'/r)^2+2(\chi')^2]\,dr\right)^{1/2}
           +\sqrt{\pi((z+e)^2-z^2)}.
\]
The angular integral of \(4(\partial_r\chi)^2|\hat x\cdot d|^2\) gives the coefficient two. The real radial and imaginary incident-derivative terms have zero cross contribution. The cutoff need not have any geometric relationship to \(b\) beyond the enclosing-radius estimate. [Integrated multiplier proof](beam-finite-grid-and-hidden-geometries.md)

At \(z=15.3\), \(e=.42\), the certified right side of (7) is \(<71\), while the native reading satisfies \(|Q_{48}|>80\) after the independent per-direction PDE errors. The integrand in the forcing norm is enclosed on 1024 radial panels. For each \(l\), Nicholson's positive integral makes \(|H_l^{(1)}(r)|^2\) decreasing in \(r\), so \(W_l\ge e(z+e/2)|H_l^{(1)}(z+e)|^2\). All residues of orders below 80 are enclosed directly, and the negative \(Y_l\) order recurrence bounds the entire remaining reciprocal-square tail geometrically. This proves \(R>15.3/16\) for every matching star-shaped candidate, including every convex candidate, wherever its enclosing disk may be located. [Nicholson's integral](https://dlmf.nist.gov/10.9.E30) · [Bessel recurrence](https://dlmf.nist.gov/10.6.E1) · [Bessel Wronskian](https://dlmf.nist.gov/10.5.E2)

**What worked.** Although translation can redistribute all of the complex field's angular modes, it leaves the intensity Fourier coefficients unchanged. A large intensity coefficient at the 96-grid Nyquist frequency requires appreciable amplitudes in two widely separated residues. **Limitation.** Inequality (7) holds for any solid in the disk, but the stated unconditional annulus bound uses star-shapedness. The six- and ten-direction results in §2 allow unrestricted trapping.

## 5. Testing extra real phases beyond the second disk eigenvalue

A natural extension tries to handle three negative disk slots by adjoining nonlinear functions of the one total field, for example \(|U|\), while keeping a linear space of trial functions whose interior energy is at most their measured boundary flux. There is an obstruction to obtaining that upper bound pointwise by the phase equation. Write \(U=\rho e^{i\vartheta}\) on its nonzero set. A homogeneous real phase observable \(v_f=\rho f(\vartheta)\) satisfies
\[
 (\Delta+k^2)v_f=\rho|\nabla\vartheta|^2(f''+f)(\vartheta).
\]
For every real linear combination in a space of such observables to give the desired pointwise sign, \(f(f''+f)\ge0\) must hold for every member at each phase angle. At every angle the two linear functionals \(L(f)=f(\vartheta)\), \(M(f)=(f''+f)(\vartheta)\) then obey \(M=tL\) for some \(t\ge0\) whenever \(L\ne0\): otherwise a vector in \(\ker L\) with nonzero \(M\) could reverse the sign by addition. If the original \(\cos\vartheta,\sin\vartheta\) belong to the space, at least one has nonzero evaluation and both have \(M=0\). Consequently \(t=0\) at every angle. Every new \(C^2\) observable must itself satisfy \(f''+f=0\), so the space still has dimension two. This rules out this particular pointwise expansion of the two-phase method. An integrated sign involving spatial phase distributions or a separate shape estimate may admit other trials.
