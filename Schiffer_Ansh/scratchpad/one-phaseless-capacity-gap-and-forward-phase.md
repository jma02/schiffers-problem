# One phaseless receiver and the capacity sum from the forward phase

Take nested soft solids \(K\subsetneq D\subset B_R\) in dimension \(n\ge3\), with connected exteriors and \(C^2\) walls. Write \(g=g_{n,k}\) for the outgoing point-source far coefficient, \(A_J=F_J/g\), \(C_J={\rm cap}(J)\), \(t=kR\), and \(\Delta=A_K-A_D\). In signed formulas center the enclosing ball at zero; the magnitudes and forward values are translation invariant. Use \(c_J=1\) except in dimension four, where \(c_J=(1+k^2C_J\log(1/t)/(8\pi^2))^{-1}\). Let \(C_J^\sharp=c_J C_J\). Each claim uses the given plane illumination only.

For \(t<t_n\) the amplitude \(|F_J(\omega,d)|\) and the differential cross section \(|F_J(\omega,d)|^2\) are **strictly increasing under every proper inclusion**, for every individual incidence and receiver. More precisely, for any fixed prescribed \(d,\omega\),
\[
 \begin{split}
 |A_D|-|A_K|&=\Re\Delta(d,d)[1+O_n(t^2)],\\
 |A_D|^2-|A_K|^2&=(C_D^\sharp+C_K^\sharp)\Re\Delta(d,d)[1+O_n(t^2)].
 \end{split}                                                        \tag{1}
\]
The single complex forward reading gives the independent capacity sum
\[
 \boxed{\displaystyle
 {-\,\Im\Delta(d,d)\over k|g|^2 |S^{n-1}|\,\Re\Delta(d,d)}
 =(C_D^\sharp+C_K^\sharp)[1+O_n(t^2)].}                             \tag{2}
\]
The errors are uniform even for arbitrarily small capacities, gaps, or clearance between the walls. They also apply when a folded interior passage gives an arbitrarily large ratio of the signed forward measurement to its *static* capacity gap. In three dimensions (2) reads \(-\Im(F_K-F_D)(d,d)/(k\Re(F_K-F_D)(d,d))=(a_K+a_D)[1+O(t^2)]\), \(a_J=C_J/(4\pi)\). Optical phases here use the ordinary physical forward amplitude, with the single scattering convention specified above.

## A positive directional comparison

On the reporting sphere \(S_{3R}\) let \(P_J\) denote the Helmholtz lift with boundary data \(1-p_J\) and zero data on the inner wall, where \(p_J\) is the Newton equilibrium potential. The [renormalized fixed-sphere estimate](ordered-capacity-critical-dimension.md) and the subcritical Dirichlet maximum principle give
\[
 \Re U_J^e=c_J P_J(1+O_n(t^2)),\qquad
 |\Im U_J^e|\le C_n t\,c_J P_J
\]
for each individual direction \(e\). The corresponding statements for the wall-normal derivative hold by taking one-sided difference quotients. The scalar
\[
 B=c_Kc_D\int_{\partial D}P_K\,\partial_\nu P_D
\]
is positive, independent of both directions, and at least \(c_Kc_D(C_D-C_K)\). The exact reciprocity identity \(\Delta=\int_{\partial D}U_K^d\,\partial_\nu U_D^{-\omega}\) implies simultaneously
\[
         \Re\Delta=B[1+O_n(t^2)],\qquad |\Im\Delta|\le C_nt B .       \tag{3}
\]
This retains a *single shared* positive scale, however large the dynamic enhancement may become. Likewise for an individual obstacle against empty space, \(\Re(-A_J)=C_J^\sharp[1+O_n(t^2)]\) and \(|\Im A_J|\le C_nt C_J^\sharp\). For the upper size bound in this last assertion use the [inner-star trial](capacity-gap-one-star.md) with empty inner obstacle: \(H_\varnothing=1,\ U_\varnothing=e^{ikd\cdot x}\), \(\phi=p_J\), \(\int|\nabla p_J|^2=C_J\). The real and imaginary error estimates for this trial follow directly from the plane in the reporting ball; the four-dimensional reference energy is \(c_J C_J\). The universal signed lower bound supplies the matching lower size. There is no geometric restriction on \(J\). In particular
\[
 |\!A_J\!|=C_J^\sharp[1+O_n(t^2)].
\]

The real integrand \(-\Re[\Delta\overline{(A_K+A_D)}]\) equals \(|A_D|^2-|A_K|^2\) identically. The common signs and the two imaginary estimates show that it equals \(B(C_K^\sharp+C_D^\sharp)[1+O_n(t^2)]\) at every receiver. Division by \(|A_K|+|A_D|\), followed by (3) at the forward direction, proves (1). One can also replace \(\Re\Delta(d,d)\) there by \(|\Delta(\omega',d)|\) at any specified receiver. Therefore both the sharp [unrestricted stretched-log gap](ordered-capacity-critical-dimension.md) and its folded-passage lower examples apply to a single positive real amplitude difference instead of the full complex far-field difference.

## Forward phase from lossless scattering

For completeness the dimension-independent optical identity in this normalization is
\[
       \Im A_J(d,d)=k|g|^2\int_{S^{n-1}}|A_J(\omega,d)|^2\,d\omega .
\]
Indeed, let \(q=\partial_\nu U_J^d\) be the physical wall conormal. Its outgoing single layer has trace \(I=e^{ikd\cdot x}\) on the wall, and \(A_J(\omega,d)=-\int_{\partial J}e^{-ik\omega\cdot y}q(y)\,dS\). Green's identity for a pair of point-source fundamental solutions on large spheres gives
\(\Im G_k(x-y)=k|g|^2\int e^{ik\omega\cdot(x-y)}d\omega\), including the continuous diagonal limit of the imaginary part. Test the single-layer trace identity by \(\bar q\) and take its imaginary part. The left is \(\Im(-\overline{A_J(d,d)})=\Im A_J(d,d)\); the right gives the stated positive norm. This proof covers interior resonances since it uses the physical conormal and never inverts the single layer.

Subtract the two optical identities for \(D,K\) and integrate the second estimate of (1) over the receiver sphere. The uniform relative error against a positive constant remains \(O_n(t^2)\). This proves (2) and strict monotonicity of the total scattering cross section as well. The use of the angular identity in the proof does not require acquiring those other receivers to evaluate the left side in (2).

## An explicit three-dimensional amplitude margin

For \(t\le1/20\) the [explicit spherical guard](nested-capacity-relative-lower.md) gives \(\Re U_J^e\ge(1-20t^2)P_J,\ |\Im U_J^e|\le7.36tP_J\) and the same for the conormal. Set \(r=7.36t/(1-20t^2)<0.39\). All positive fields and conormals used in the integral for \(\Delta\) have argument in \([-\arctan r,\arctan r]\). Thus \(|\arg\Delta|\le\beta=2\arctan r\), and the ordinary one-wall integral for \(-A_J\) using the incident-plane trace gives \(|\arg(-A_J)|\le\alpha=t+\arctan r\). Let \(Q=-(A_D+A_K)\). We have \(\Re Q\ge\cos\alpha(|A_D|+|A_K|)\) and \(|\Im Q|\le\sin\alpha(|A_D|+|A_K|)\), hence
\[
 |A_D|-|A_K|\ge(\cos\alpha-\tan\beta\sin\alpha)\Re\Delta
                   >\tfrac12\Re\Delta .
\]
For elementary numerical checks, \(\arctan(0.39)<0.373\) by the alternating series through degree five, \(\cos\alpha\ge1-\alpha^2/2\), \(\sin\alpha\le\alpha\), and \(\tan\beta=2r/(1-r^2)<0.921\). The signed lower bound \(\Re\Delta\ge(1-95t^2)(C_D-C_K)\) yields
\[
 4\pi(|F_D(\omega,d)|-|F_K(\omega,d)|)>0.38(C_D-C_K)
                 \qquad(0<kR\le1/20).
\]
Here the explicit margin is deliberately rounded down.

**What worked.** The same positive interior pairing controls every receiver, including at arbitrarily large relative amplification. Subtracting the lossless identities then compares the forward quadrature to the *sum* of two capacities without division by an uncontrolled absolute error.

**What failed.** Subtraction of separate small-body approximations to the two intensities loses all accuracy if \(C_D-C_K\) is tiny. Using the actual pair difference before applying the optical identity avoids that subtraction.
