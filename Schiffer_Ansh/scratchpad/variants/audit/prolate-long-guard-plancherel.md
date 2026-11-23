# Long prolate support tests from a single forward phase and angular projections

Fix \(k,f>0\), \(c=kf\), and the prolate guard with semiaxes \(f\xi, f\sqrt{\xi^2-1}, f\sqrt{\xi^2-1}\), \(\xi>1\). Write \(F\) for a single measured far-field column in the normalization \(w=e^{ikr}F/r+O(r^{-2})\), \(S=\int|F|^2\), and \(H_d=-\Re F(d)/\Im F(d)\). Assume it comes from at least one nonempty sound-soft obstacle. Every enclosure conclusion below admits arbitrary smooth sound-soft configurations inside the proposed guard. All positions and orientations are permitted unless an angular projection is specified. The angular Wronskian and boundary-energy notation is that of the [prolate support budget](../../prolate-one-column-support-budget.md).

## Experiment 1. Does an \(L^\infty\) Yukawa comparison give a quadratic-form lower bound?

On the compact test wall put \(B=S_{im}\) (the positive Yukawa single layer), \(A=\Re S_k\) (the real part of the outgoing kernel), and \(N=S_0\), \(m>0\). If \(\mu\) is the Newton equilibrium measure, put \(h=\|(N_{\rm free}-Y_m)*\mu\|_\infty\). The potential \(Y_m*\mu\) has boundary values at least \(1-h\). For continuous complex traces \(g\), the decaying exterior and interior Yukawa lifts \(V[g]\) thus obey
\[
  |V[g]|\le (Y_m*\mu)\,\|g\|_\infty/(1-h).
\]
The resolvent identities for \((A-B)B^{-1}g\) and \((N-B)B^{-1}g\) are the boundary traces of \((m^2+k^2)(\Re G_k)*V[g]\) and \(m^2 N_{\rm free}*V[g]\), respectively. Since \(|\Re G_k|\le N_{\rm free}\) and \(m^2N_{\rm free}*Y_m=N_{\rm free}-Y_m\), the respective sup bounds are \((1+k^2/m^2)h/(1-h)\) and \(h/(1-h)\) times \(\|g\|_\infty\).

Both transformed operators are compact selfadjoint for the \(H^{1/2}\) inner product induced by \(B^{-1}\). In particular if \(g=B\sigma\) and \(g_1=B\sigma_1\), their pairings reduce to the symmetric bilinear layer difference on \(\sigma,\sigma_1\). The Yukawa lift of an \(H^{1/2}\) trace lies in \(H^1_{\mathrm{loc}}\) across the wall, hence the resolvent correction lies locally in \(H^3\) by elliptic regularity. Restriction to a \(C^2\) surface gives continuous traces and compactness into \(H^{1/2}\). Therefore every nonzero eigenvalue has a continuous eigenfunction, so the sup bounds also bound its absolute value. The compact selfadjoint spectral theorem gives the corresponding quadratic-form bounds. In particular
\[
 A\ge \left[1-(2+k^2/m^2)h\right]N
\]
when the bracket is nonnegative. Jensen's inequality with the Newton equilibrium measure gives \(h\le1-e^{-ma_{\mathrm{cap}}}\), \(a_{\mathrm{cap}}=\operatorname{cap}(E)/(4\pi)\), independently of the diameter and number of components. For \(m=k\), \(ka_{\mathrm{cap}}<\log(3/2)\) suffices, and \(m=0.832k\) increases the sufficient capacity radius to \(0.41216828/k\). [Detailed Yukawa envelope](../../soft-yukawa-comparison.md)

## Experiment 2. Use the longitudinal equilibrium measure of the test spheroid

The electrostatic potential of \(E_s\) in its exterior is \(\operatorname{arccoth}(\xi)/\operatorname{arccoth}(s)\). Since \(dS\,\partial_\nu=f(\xi^2-1)d\omega\,\partial_\xi\), the equilibrium measure equals \(a_{\rm cap}\,d\omega\) in the round parameter, with \(a_{\rm cap}=f/\operatorname{arccoth}(s)\). Its Newton potential uses the kernel \(1/(4\pi r)\), so its total mass is \(4\pi a_{\rm cap}\). The normalized projection onto the physical axis is uniform on \([-fs,fs]\).

The decreasing kernel \((1-e^{-mr})/r\) is bounded above by its value at the absolute longitudinal displacement. Any interval of length \(2fs\) has the largest integral of this even decreasing function when centered at zero. Consequently
\[
 h\le\frac{a_{\rm cap}}{fs}\operatorname{Ein}(mfs)
    \le\frac{\operatorname{Ein}(mf)}{\operatorname{arccoth}(s)},\qquad
 \operatorname{Ein}(x)=\int_0^x\frac{1-e^{-v}}v\,dv .
\]
The last inequality uses concavity of \(\operatorname{Ein}\) and \(s\ge1\). With \(\beta=m/k\), a certified positivity reference is \(s=\coth\tau\), where
\[
 \tau=(2+\beta^{-2})\operatorname{Ein}(\beta c).
\]
The strict inequality is applied first at a slightly smaller reference and then taken to its limit. Also ensure \(k^2<\lambda_1(E_s)\); the transverse slab bound suffices when \(h_s=c/\sinh\tau<\pi/2\), and the reference can always be decreased if necessary. Competing valid choices, including the capacity-only \(\tau=c/\kappa\) and the direct spherical reference \(s=\pi/(2c)\) when meaningful, may be compared freely.

## Experiment 3. Truncated Fourier estimates improve the long-axis exponent

Equip each angular sphere with probability measure. The plane kernel \(e^{ik X(\xi,\omega)\cdot d'}\) has eigenvalues \(i^nJ_j(\xi)\) in this normalization, where \(J_j\) is the regular prolate radial function. Its azimuth-\(m\) meridian operator on \(L^2([-1,1],d\eta/2)\) has kernel
\[
 i^{|m|}e^{ic\xi\eta\eta'}J^{\rm cyl}_{|m|}
    \left(h\sqrt{1-\eta^2}\sqrt{1-\eta'^2}\right),\qquad h=c\sqrt{\xi^2-1}.
\]
This follows from the azimuthal Fourier expansion of the elementary plane kernel. The operator with kernel \(e^{ic\xi\eta\eta'}\) on this finite interval has norm at most \(\sqrt{\pi/(2c\xi)}\) by extending the input by zero, applying ordinary Fourier Plancherel, then restricting its transform to \([-c\xi,c\xi]\). Expand the cylindrical Bessel factor in its power series. Each term multiplies the input and output by powers of \(\sqrt{1-\eta^2}\), so its operator norm is at most the bare Fourier norm times the absolute scalar coefficient. Summing gives
\[
 |J_j(\xi)|\le \sqrt{\pi/(2c\xi)}\,I_{|m|}(h)
       \le \sqrt{\pi/(2c)}\,I_0(h_s),\qquad 1<\xi\le s.
\]
The last comparison follows either from the Fourier integral for integer \(I_m\) or its standard positivity bound. Thus the total-phase Wronskian integral on \([t,s]\) is at least \(k^2 S[2c/(\pi I_0(h_s)^2)]L(t,s)\), with \(L=(\operatorname{arccoth}t-\operatorname{arccoth}s)/c\). If a soft obstacle were contained in \(\overline E_t\), that integral could not exceed \(-4\pi k\Re F(d)=k^2 S H_d\). In particular if \(H_d\ge0\), the minor semiaxis must satisfy
\[
       b\ \ge\ \frac{f}{\sinh\!\left[\tau+
                     \tfrac{\pi}{2}I_0(h_s)^2 H_d\right]}.                    \tag{1}
\]
For \(t\ge s\) the same bound is immediate from geometry. If \(H_d<0\), every \(t<s\) is already excluded. This proof uses only the complex forward value via the optical theorem. It does not use a second physical illumination.

At long focal parameters \(c\), choose for example \(\beta=\sqrt{\log c}\) for \(c>e\). Then \(\operatorname{Ein}(\beta c)\le 1+\log(\beta c)\), so \(\tau\le2\log c+\log\log c+O(1)\) and \(h_s\to0\) (the matching elementary lower growth \(\operatorname{Ein}(x)=\log x+O(1)\) follows by splitting at one). For fixed measured forward phase, (1) is at least a positive data-dependent constant times \(f/(c^2\log c)\) for all sufficiently large \(c\). Dropping the Plancherel step would insert another positive multiple of \(c\) in this exponent.

The Hilbert–Schmidt bound in a nonzero azimuthal order is stronger near the axis. In each complex azimuth block, or each real cosine/sine copy, Parseval gives
\[
 \sum_{n\ge m}J_{nm}(\xi)^2=
 \frac14\int_{-1}^1\int_{-1}^1
       |J_m^{\rm cyl}(h\sqrt{1-\eta^2}\sqrt{1-\eta'^2})|^2\,d\eta d\eta'.
\]
For \(m=1\), \(|J_1^{\rm cyl}(v)|\le v/2\) gives \(\sum J_{n1}^2\le h^2/9\). Denote by \(S_1\) the measured power in one such azimuthal copy; any certified lower bound from a finite collection of ordinary spherical harmonics in that copy suffices. If \(S_1>0\), the support budget requires
\[
 b\ \ge\ \frac{f}{\sinh[\tau+c h_s^2(-4\pi\Re F(d))/(9 k S_1)]}
\]
when \(H_d\ge0\). One can replace \(S_1\) by the square of a measured coefficient \(\ell^1\)-sum in the separated prolate angular basis in that copy. A finite set of ordinary spherical degrees in the copy supplies an \(\ell^2\) lower bound for the power, and disjoint common invariant subblocks can be combined as in the earlier support budget. This bound uses a specified axis and center, which determine the receiver projections.

## Experiment 4. Actual one-wave data of the unit soft ball

At \(k=1\), the ball's directed-interval column and selected spherical moments are those of the [earlier benchmark](../../prolate-forward-waist-ball.py). At \(f=4\), \(m/k=1.325\) gives \(h_s>0.02494269\). The capacity-only forward estimate gives a minor semiaxis bound \(1.93\,10^{-6}\); the longitudinal equilibrium reference plus the earlier translation-independent parity \(\ell^1\) estimate gives \(0.00065130\); the forward-only Plancherel estimate (1) gives \(0.00284291\) for every center and axis. At the actual center and a transverse candidate axis, the \(m=1\) receiver power improves the bound to \(0.02488351\).

At \(f=8\), \(m/k=1.625\) gives \(h_s>0.00908006\). The corresponding bounds are \(9.38\,10^{-13}\), \(6.19\,10^{-6}\), \(0.00103554\) and \(0.00907435\). Each displayed numerical lower bound rounds downward. The true unit ball remains much thicker than these conservative lower bounds. [Directed-interval computation](../../prolate-long-guards-ball.py)

## Experiment 5. A radius bound for an infinite cylinder in any pose

The complete physical column can also bound the support's longitudinal span independently of the proposed cylinder. From its spherical expansion choose \(R\) such that the measured wave is single-valued in \(r\ge R\), with \(|w|<1\) throughout that region. Such a radius exists for physical obstacle data. If a matching candidate protruded there, one of its outermost points would have its radial outward ray accessible from infinity in the common region where the continued field agrees with the native candidate exterior solution. Its limiting total value would simultaneously be nonzero and zero, a contradiction. This argument gives \(K\subset B_R\) with no connectivity assumption on the solid components. It uses the connected fluid exterior.

Suppose \(K\) lies in an infinite cylinder of radius \(b\) about some line. Take the foot of the perpendicular from the center of \(B_R\) to that line. Every point of \(K\) has longitudinal coordinate of absolute value at most \(R\) in the new frame. For any chosen \(f'>R\) it lies in a prolate guard of focal half-length \(f'\) and minor semiaxis \(b/\sqrt{1-(R/f')^2}\), since that guard's major semiaxis exceeds \(f'\). Multiply the uniform all-poses lower bound at \(f'\) by \(\sqrt{1-(R/f')^2}\). This gives a positive lower bound on the radius of *every infinite cylinder* containing any realization. The measurement needed to construct \(R\) in this argument is the full complex angular column.

For the \(k=1\) unit-ball column take \(R=1.75\). The partial-wave triangle bound at \(R\) is smaller than \(0.994829\). To bound its omitted tail, monotonicity of \(|h_l^{(1)}(r)|\) for all real \(r>0\) gives \(|h_l^{(1)}(r)|\le|h_l^{(1)}(1)|\) at every \(r\ge R\). Each omitted term then costs at most \((2l+1)|j_l(1)|\le1/l!\). The same monotonicity makes all retained term bounds valid at every \(r\ge R\). This monotonicity follows from Nicholson's integral for cylindrical Hankel modulus and the additional decreasing spherical radius factor. [Nicholson's integral](https://dlmf.nist.gov/10.9.E30)

Choose \(f'=1.9\) and the corrected spherical reference \(x=2.16\) in (7) of the [support budget](../../prolate-one-column-support-budget.md). For \(x<\pi\), \(j_l(x)>0\) and the adjacent-degree spherical Wronskian gives
\[
 \frac{y_l(x)}{j_l(x)}-\frac{y_{l+1}(x)}{j_{l+1}(x)}
             =\frac1{x^2j_l(x)j_{l+1}(x)}>0 .
\]
Consequently the finite correction in (7) is bounded by \([-\cot x]_+S\) at every center and orientation. The same antipodal intensity moment gives the required orientation-independent lower bound for the left side. The resulting certified radius of any containing infinite cylinder exceeds \(0.02870400\). This includes all finite prolate guards at any focal length. [Directed-interval test](../../prolate-long-guards-ball.py)

**What worked.** The spatial projection of the equilibrium charge controls the Yukawa comparison along the entire long guard. Truncated Fourier norm control and the first nonzero azimuthal order distinguish a narrow prolate guard from a ball of the same diameter. The full angular column provides a separate longitudinal extent bound when the original guard is arbitrarily long. These are lower thickness bounds for compatible realizations. They do not reconstruct the whole physical obstacle.
