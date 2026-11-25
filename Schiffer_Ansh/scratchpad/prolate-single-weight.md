# A single weighted far-field reading for every soft confocal prolate radius

Fix a known three-dimensional prolate focal segment, a single incident plane wave, and any \(k>0\). One fixed smooth complex receiver weight on \(S^2\) determines the semimajor radius of a sound-soft confocal spheroid without an upper radius bound. For nonaxial incidence, **only the magnitude of this one weighted complex amplitude is needed**. Its magnitude increases strictly from zero to its limiting value as the true radius runs from the focal segment to infinity. The weights are signed linear combinations of two angular prolate functions. Each one of the uncombined functions has infinitely many radius ambiguities.

## Off the axis

Use the two adjacent angular ground modes \((n,m)=(M,M),(M+1,M+1)\) from [the common two-mode phase argument](prolate-hard-modal-phase.md), so both incident angular couplings are nonzero at every off-axis direction including on the equator. The same-order adjacent pair in [the quantitative example](prolate-two-mode-radius.md) also works when both couplings are excited. Define the **single** reading
\[
 L=\frac{k}{4\pi i}\int_{S^2}F(\omega,d)
 \left[\frac{\overline{\Phi_0(\omega)}}{\overline{\Phi_0(d)}}
       -\frac{\overline{\Phi_1(\omega)}}{\overline{\Phi_1(d)}}\right]d\omega
 =T_0-T_1=\tfrac12(E_1-E_0),
\]
where \(T_j=R_j^{(1)}/R_j^{(3)}\) and \(E_j=1-2T_j\). Include the known receiver translation phase if coordinates are not centered at the foci. From the Laplace modulus comparison and exact winding,
\[
 \frac{E_1}{E_0}=e^{2iG},\qquad 0<G<\pi/2,\qquad G'(ka)>0.
\]
Consequently \(|L|=\sin G\) increases strictly from \(0\) to \(1\) on the whole open semimajor-axis range. The physical receiver is linear in the **complex** measured far field before one takes its magnitude. Measuring intensities separately at the observation directions does not provide this integral.

For \(kf=1,d_z=1/2\), choose \(m=1,\ n=1,2\). Normalize the angular weight in square brackets to unit \(L^2(S^2)\) and omit the external \(k/(4\pi i)\). For any \(ka_1\le4,\ ka_2\ge5\), the resulting two physical scalar **magnitudes** differ by more than \(1/(100k)\). Indeed §4 of the [radial comparison](prolate-two-mode-radius.md) gives \(G(5)-G(4)\ge117/2968\). For \(z\ge5\) its same proof gives \(G'\ge(117/56)/(2z^2+3)\ge(117/56)(25/53)z^{-2}\). Integrating to infinity shows \(\pi/2-G(5)\ge585/2968\). Thus
\[
 \sin G(5)-\sin G(4)
 \ge (117/2968)\sin(585/2968).
\]
Both angular couplings exceed \(1/6\) in magnitude; the unit-norm physical conversion multiplier is at least \(4\pi/(6\sqrt2\,k)\). This proves the stated bound. At the two endpoints the [numerical separated solve](prolate_two_mode_check.py) gives physical scalar magnitudes approximately \(2.41435/k\) and \(2.55625/k\), a gap \(0.14190/k\).

## On the axis

Use the [all-focal comparison](prolate-two-axial-modes-all-focal-parameters.md) for two sufficiently high adjacent zonal degrees \(N,N+1\). On its tail \(z\ge b\), \(H_{N+1}>H_N\) and \(G=\arg R_N^{(3)}-\arg R_{N+1}^{(3)}\) increases strictly to \(\pi/2\). Its core phases both lie in a tiny arc in the fourth quadrant. One can choose the two modes so \(G\) stays **positive** also on that entire core, as follows.

At fixed focal parameter \(c\), every sufficiently high regular \(J_n=R_{n0}^{(1)}\) is positive on \(c<z\le b\), and \(J_n(b)\to0\). Therefore arbitrarily large \(N\) have \(J_{N+1}(b)<J_N(b)\), while satisfying all the large-degree conclusions of the axial theorem. The regular radial equations give
\[
 [p(J_{N+1}'J_N-J_N'J_{N+1})]'=(\lambda_{N+1}-\lambda_N)J_NJ_{N+1}>0,
\]
with vanishing left primitive at the regular focal endpoint. Thus \(J_{N+1}/J_N\) increases strictly, in particular \(0<J_{N+1}<J_N\) throughout the core. At \(b\), the irregular parts \(Y_n=R_{n0}^{(2)}\) are both negative. Together with \(H_{N+1}(b)>H_N(b)\) and the regular-value inequality, this shows \(Y_{N+1}/J_{N+1}<Y_N/J_N\) at \(b\). The derivative of their difference is positive on the core since \((Y_n/J_n)'=1/(pJ_n^2)\) in the \(z\)-variable. The strict inequality therefore persists backwards. The corresponding right-half-plane phase lifts give \(G>0\) everywhere on the core and, by the tail ordering, everywhere on the entire physical interval.

This gives \(0<G<\pi/2\), whether or not \(G\) is monotone within the axial core. From the complex \(L\) recover \(G=\arcsin|L|\), then the ordered eigenphases from \(E_0=2L/(e^{2iG}-1)\) and \(E_1=E_0e^{2iG}\). No division by zero occurs at a finite radius. The [axial theorem](prolate-two-axial-modes-all-focal-parameters.md) proves the ordered pair is injective on all radii. This establishes the single-complex-reading result on the axis without asserting a global monotonicity theorem for its magnitude there.

**What worked.** Unitary single-channel eigenphases encode two modal measurements on two circles. Ordering their relative angle within a fixed open semicircle makes their signed difference sufficient, and monotone nonaxial phase ordering even makes that difference's magnitude sufficient.

**What failed.** Either radial channel by itself wraps around its circle repeatedly. The conclusion relies on a coherent signed combination and known focal geometry and soft boundary type. The unknown-type theorem uses [two complex readings](prolate-hard-modal-phase.md).
