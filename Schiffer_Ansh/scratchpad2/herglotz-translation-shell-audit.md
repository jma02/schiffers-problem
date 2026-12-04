# Angular weights, phase winding and analytic zero arcs on translation shells

The closed-shell flux proof in [the translation experiment, §§6–7](nested-positive-receiver-translation-zeros.md) works in every dimension \(n=m+1\ge2\), including receivers with nonzero phase winding on the observation circle. Each of its sufficiently large shells has a stronger alternative: either the entire shell is a real-analytic zero hypersurface, or its set of complex zeros has real-analytic dimension **exactly \(n-2\)**. Thus a three-dimensional shell contains a real-analytic arc of common zeros. In the planar non-full case there are finitely many isolated zeros, and at least two change sign in the shell quadrature. A simple extension also gives infinitely many exact complex cancellations for **any** smooth complex angular weight whose zero set contains no antipodal pair, including sign-changing weights without any smooth polar factorization.

## 1. Check both stationary phases and the normal flux

Write \(H(x)=\int_{S^m}A(\omega)e^{-ix\cdot\omega}d\omega\). In coordinates \(\omega=\pm\sqrt{1-|u|^2}v+u\), \(u\perp v\), the phase \(-\omega\cdot v\) has quadratic term \(+|u|^2/2\) at \(v\) and \(-|u|^2/2\) at \(-v\). Hence the two leading coefficients of \((s/2\pi)^{m/2}H(sv)\) are \(e^{-is+i\pi m/4}A(v)\) and \(e^{is-i\pi m/4}A(-v)\). Radial differentiation inserts \(-i\omega\cdot v\), giving multipliers \(-i,+i\) respectively; differentiating the radial normalization contributes only \(O(s^{-1})\). At the next order the equation of the normalized field is \(T_{ss}+T+s^{-2}LT=0\), \(L=\Delta_{S^m}-m(m-2)/4\). The incoming factor \(e^{-is}(A+B/s)\) requires \(2iB+LA=0\), so \(B=iLA/2\). For \(m=1,A=1\) this yields the positive \(+(8s)^{-1}\sin(s-\pi/4)\) correction of cylindrical \(J_0\). The angular variable in the two-dimensional integral carries ordinary arclength \(d\theta\); using angular mean changes both terms by the same positive scalar.

For the flux construction suppose \(A=a z\), where \(a\ge0,\ |z|=1\) are smooth and \(a(v)+a(-v)>0\). The quotient \(z(-v)/z(v)=e^{i\beta(v)}\) admits a smooth real lift. In the plane the antipodal map adds \(\pi\) to the angle and leaves the degree unchanged. The quotient therefore has degree zero even when \(z\) winds. In fact, if \(z\) has degree \(l\), the unit gauge \(B=z e^{i\beta/2}\) satisfies \(B(\theta+\pi)=(-1)^lB(\theta)\): for a real phase on the universal cover take \(\beta(\theta)=\arg z(\theta+\pi)-\arg z(\theta)\). Other lifts differ by a constant multiple of \(2\pi\). The gauge and the graph are always single-valued after a complete turn.

On the shell \(s_j(v)\) the real part \(\rho=\Re(\bar B H)\) is zero, with \(\partial_s\rho\) of uniform strict sign \((-1)^{j+1}\) and size at least \(c s^{-m/2}\). The shells are disjoint for large \(j\), since \(s_{j+1}(v)-s_j(v)=\pi+O(j^{-1})\) uniformly at the same \(v\). For the outward-oriented normal on \(s=s_j(v)\),
\[
 \nabla\rho=\partial_s\rho\,(v-s_j^{-1}\nabla_{S^m}s_j),\qquad
 \partial_\nu\rho=\partial_s\rho\sqrt{1+|\nabla_{S^m}s_j|^2/s_j^2}.
\]
With \(b=\Im(\bar B H)\), multiplication of \(H=B(\rho+ib)\) gives the exact normal current
\[
 \Im(\bar H\partial_\nu H)=-b\,\partial_\nu\rho+
           b^2\Im(\bar B\partial_\nu B).
\]
The last coefficient is \(O(1/s_j)\) and \(|b|=O(s_j^{-m/2})\), so the current has the sign of the first term wherever \(b\ne0\), for large \(j\). Its integral is zero by the entire Helmholtz equation. Consequently \(b\) either vanishes identically or has both signs. The gauge is used only near the shell; the current integrated in its interior belongs to \(H\) itself.

**What worked.** The radial derivative has a fixed sign even when the angular gauge winds. The normal derivative has exactly the same sign, with a factor at least one. The planar test \(A(\theta)=e^{il\theta}\) gives \(H=2\pi(-i)^l e^{il\arg x}J_l(|x|)\), independently checking the signs, periodicity and the possibility of an entire zero shell.

## 2. Identify the dimension of the true zero set without analyticity of the receiver

At the fixed large shell, take an annular tube within the intervals of uniform strict radial monotonicity from the translation proof. Every common zero of the entire \(H\) in this tube lies on the shell by uniqueness of the radial \(\rho\)-root. At a zero \(x_0=s_j(v_0)v_0\) the fixed-phase analytic function \(X(x)=\Re(\overline{B(v_0)}H(x))\) has nonzero radial derivative. Its local zero set is a real-analytic radial graph. The second fixed-phase component restricted to this analytic graph is real analytic as well.

An open patch of shell zeros propagates to the whole connected shell. Indeed at a limit \(x_0\) of such open patches they lie in the fixed-phase analytic graph just constructed. Their angular projections contain an open subset in the local graph chart; hence its second fixed-phase component vanishes there and then throughout the connected chart by the identity theorem. Every point of that chart is now a common zero. Shrinking the chart to the monotonicity tube identifies it with the moving shell there by radial uniqueness. Thus the shell interior of the zero set is both open and closed.

If the whole shell does not vanish, \(b\) has both signs. For \(m\ge2\), choose a smooth embedded path in the shell from a positive neighborhood to a negative neighborhood and an embedded thin tube \([0,1]\times\overline B^{m-1}_\delta\) around it, with the end disks retaining those signs. Every path with the transverse coordinate fixed meets a common zero. The transverse-coordinate projection is Lipschitz on this compact tube, so the zero set has positive \((m-1)\)-dimensional Hausdorff measure. The ambient common zero set is locally real analytic in the annular tube (\(\Re H=\Im H=0\)); a locally finite real-analytic stratification therefore has a stratum of dimension at least \(m-1\). A stratum of dimension \(m\) would be open in the shell, and by the preceding paragraph give a full zero shell. This proves the asserted dimension and supplies an actual analytic patch. When \(m=1\), the two arcs between opposite-sign points give at least two distinct zeros. Without a full shell the analytic fixed-phase restriction gives local isolated zeros, hence finitely many by compactness, with at least two sign changes. [Bierstone and Milman, Corollary 2.11](https://www.numdam.org/item/PMIHES_1988__67__5_0.pdf#page=11)

**What worked.** Real analyticity belongs to the entire Herglotz field in the physical variables even for a merely smooth angular density. Radial uniqueness confines its ambient analytic zero set to the smooth shell. A path tube gives the dimension lower bound independently of derivatives of the sign-changing trace.

## 3. Extend exact cancellations to complex angular weights with zeros

Suppose the smooth \(A\) has a nonempty zero set \(Z\) with \(Z\cap(-Z)=\varnothing\). The compact sets \(Z,-Z\) have positive spherical distance. Choose a shortest geodesic segment between them. Every point in its open interior avoids both sets, since an interior intersection would produce a shorter pair. As one moves from its \(Z\) endpoint to its \(-Z\) endpoint, \(q(v)=|A(-v)/A(v)|\) runs from arbitrarily large values to arbitrarily small values. On a fixed compact interior subsegment both factors are nonzero and the two endpoint ratios lie strictly on opposite sides of one. The two-stationary-point rectangle test in §1 of the translation proof gives exact complex zeros at \(|x|=\pi j+O(1)\) for every large \(j\). In the plane the antipodal subsegment has disjoint directions and supplies a second zero in the same width-\(O(1)\) annulus. This holds also when the shortest segment is a semicircle: the compact chosen subarcs avoid both endpoints. If \(Z\) is empty, §7 gives the canonical flux shell instead.

For the fixed small nested ellipsoid pair let \(G\) be its everywhere nonzero physical pattern difference. With \(A=wG\), the condition just proved is \(|w(v)|+|w(-v)|>0\) for every \(v\), with arbitrary complex or sign-changing smooth \(w\). No global smooth choice of the phase of \(w\) across its zeros is needed. The geodesic proof gives the distant zero sequence even where the global rotated-shell construction itself has not been specified.

## 4. Test transversality and proposed parameter conclusions

In two dimensions take any \(R>3\) which is a zero of \(J_0\). Choose \(\epsilon>0\) small enough that the following real-analytic angular density is strictly positive:
\[
 A(\theta)=1+\epsilon\left[-\frac{3\cos\theta}{4J_1(R)}
                               +\frac{\cos3\theta}{4J_3(R)}\right].
\]
At a zero of \(J_0\), \(J_1(R)\ne0\) by simplicity, and \(J_3(R)=(8/R^2-1)J_1(R)\ne0\) by recurrence. With \(x=(r\cos\psi,r\sin\psi)\), the real part of \(H/(2\pi)\) is exactly \(J_0(r)\), while on \(r=R\) its imaginary part equals \(\epsilon\cos^3\psi\) by the cylindrical Fourier expansion. Thus a shell at an arbitrarily chosen sufficiently far \(J_0\) zero can have exactly two isolated **nontransverse** common zeros, each of cubic tangential order. For the strictly positive density \(1+\epsilon\cos\theta,\ 0<\epsilon<1\), the same computation gives exactly two transverse zeros on every positive \(J_0\) shell. Hence two is sharp.

Adding \(-\epsilon t\sin\theta/J_1(R)\) keeps the density positive for small real \(t\), keeps its real-part shell fixed, and changes the shell equation to \(\cos^3\psi+t\sin\psi=0\). Near either of the two original zeros each branch shifts in angle by order \(|t|^{1/3}\). Analytic density dependence and a smooth radial shell therefore do not give differentiable common-zero locations in the parameter. A single Fourier mode instead gives whole zero circles at the discrete Bessel radii; the shell spacing is asymptotically \(\pi\), and common zeros need not occur at every prescribed large radius.
