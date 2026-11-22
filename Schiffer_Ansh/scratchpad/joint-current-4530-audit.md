# Audit of the joint current certificate at \(kR=4.530\)

I reproduced the rational joint budget \(4.3370762382\), the upper angular moment \(5.4515559577\), and the lower angular moment \(5.6325003838\). The comparison therefore excludes every distinct equal-data three-dimensional soft rival throughout \(kR\le4.530\) when the measured absolute spherical-harmonic majorant at \(R\) is below one. [Joint checker](ball_joint_current.py) · [Angular and flux checker](ball_endpoint_pairing.py)

The angular and physical conventions agree. With \(H=\sum|\nabla g_i|^2\), \(Z=\sum g_i^2\), and ordinary volume in the unit ball, \(\int_Q(H+4Z)\le2(\beta^2+4)\eta\). Hence
\[
 6|Q|+\int_Q|X|^2 \le 1.71\,2(\beta^2+4)\eta+
              \int_B(6+|X|^2-1.71(H+4Z))_+ .
\]
No inference that the worst accessible volume and the worst current norm occur separately is used. Put \(s=1-t^2,\ t=|q\cdot\omega|\), \(v=j_1(\alpha r)/(\alpha r),\ D=j'_1(\alpha r)\), \(C^2=3(1+\alpha^2)\alpha^2/(2\pi)\). Then
\[
 H=C^2[D^2s+v^2(1+t^2)],\quad Z=C^2r^2v^2s,\quad
 |X|^2=C^2[r^2(D-v)^2+\alpha^2r^4v^2]s^2 .
\]
The integer cell numerator bounds the positive \(|X|^2\) using the upper endpoint of \(s\) and both Bessel errors. It bounds each subtracted term from below, using the lower endpoint of \(s\) or of \(1+t^2\) as appropriate. Its \(nt^4\) denominator is needed because \(s^2\) occurs. The positive part is taken only after combining all the signed terms. Radial mass and uniform \(t\) integration restore the correct factor \(4\pi/3\).

For each bin \(m_{\rm lo}\le |Q|\le m_{\rm hi}\), the allowed squared current norm is bounded above by the joint budget minus \(6m_{\rm lo}\), and the independent squared mass bound is evaluated at \(m_{\rm hi}\). Endpoint bins cover equality as well. The output of the Talenti routine is a squared \(L^2\) norm. Its \(6m\) factor and its series arise from \(12m\int_0^1 t^2 j_0(tz)^2\,dt/j_0(z)^2\). The numerator series ends on a positive term and its tail decreases; the \(j_0\) denominator series ends on a negative term with decreasing tail and its lower value is checked positive. The upper cube root is safe because the ratio at each fixed radial fraction grows with \(z=kR_0<\pi\), even while the prefactor remains \(m_{\rm hi}\). Both estimates increase with \(k\) on the checked range, while the incident moment lower bound decreases. The transverse dipole argument, rough-domain truncations, and enclosure from the untruncated measured harmonic series are as in the [preceding audit](dipole-pairing-audit.md).

The angular checker actually ranges through \(4.530\) inclusive and its rational flux assertion now reads \(<13\). Its printed upper bound is \(12.982311\). Thus there is no use of the earlier \(4.520\) flux certificate outside its verified interval. **Scope.** This is a single-wave measured-aperture certificate; a geometric enclosing-radius prior alone does not give the angular lower bound.

## Independent audit of the limiting antipodal patterns and the dimple example

I also checked the [companion limiting-pattern argument, Experiments 6–7](soft-angular-threshold-margin.md). For its auxiliary problems use the closed energy space obtained from functions vanishing near the interior frontier, keeping the measuring sphere free. Truncation places the physical zero extension in it; smooth cutoff multiplication preserves it. This formulation also covers a dimple whose true wall coincides with most of the measuring sphere. The real coercive part of the small-fluid variational form makes the diagonal responses nonnegative. For cross-cap localization, the negative interior harmonic DtN quadratic form tested with a cutoff squared is at most the cutoff commutator \(C\|t\|_{H^{-1/2}}^2\) by harmonic Green integration. The outgoing order-minus-one remainder obeys the same bound under smooth multiplication. Thus the localized gradient is \(O(\mu^{5/6})\), and its boundary integral is \(O(\mu^{4/3})\) by the divergence identity and fluid support of volume \(\mu\). This gives the claimed error \(O(\delta^{4/5})\) once \(\mu=O(\delta^{3/5})\).

In the dimple construction, an order-one dipole transverse to the pole has zero first jet there, so cutting it off in a radius-\(O(s)\) neighborhood costs \(O(s^5)\) in squared Dirichlet form. Ordinary linear vanishing at the central hole of radius \(s^2\) costs \(O(s^6)\). An \(O(s)\) bump about the pole lies in the dimple on the inside of the trial sphere, has energy norm \(O(s^{1/2})\), and pairs with the nonzero conormal by order \(s^2\). Coercivity therefore provides a positive response of order \(s^3\); tests vanishing at the pole cost \(O(s^4)\), so the leading far-field response really has that order. This certifies sharpness for the stated spectral-shell inputs. The small inner sphere and dimpled outer obstacle have different far fields.
