# A single forward angle orders connected nested obstacles of arbitrarily large diameter

Let \(K\subset D\) be nested admissible 3D sound-soft solids, \(\operatorname{cap}(D)=4\pi a\), \(t=ka\). For an arbitrary direction \(v\) put \(w_v=\max_D v\cdot y-\min_D v\cdot y\) and \(m_v=(\max_D v\cdot y+\min_D v\cdot y)/2\). No bound on the diameter or number of components is needed. Suppose
\[
 t\le 1/50,\qquad k\, w_d\le1 .
\]
At this one incident direction \(d\), **the real forward reading alone** obeys
\[
 4\pi\Re(F_K(d,d)-F_D(d,d))>.20\,[\operatorname{cap}(D)-\operatorname{cap}(K)]
\]
for a proper inclusion. If \(k w_d\) and \(ka\) both tend to zero, the uniform lower coefficient tends to one. Arbitrarily long *connected* objects are allowed. Unlike a common containing-ball estimate, the dimensionless transverse diameters can both be unbounded.

## Report a local phase around the convex hull

Choose any \(s>a\). Let \(Q\) be the open distance-\(s\) parallel body of the convex hull of \(D\). Its boundary is \(C^{1,1}\), and all of it is at distance at least \(s\) from \(D\). The argument also works by slightly increasing \(s\) and approximating from outside by smooth convex sets. On its boundary the Newton potential \(p_J\) of either \(J=K,D\) satisfies \(p_J\le\eta=a/s<1\), by total equilibrium mass and distance, with no diameter factor. Write \(h_J=1-p_J\), and
\[
 b_v=k(w_v/2+s),\qquad
 \delta=\frac{2t}{1-\eta}\left(1+\frac{\eta+\min(\eta,t)}{1-3t}\right).
\]
The [screened trial estimate](one-angle-ordered-capacity-gap.md) gives \(|U_J-I_v h_J|\le 2t[1+(\eta+\min(\eta,t))/(1-3t)]\) on the whole reporting boundary, independently of all phases elsewhere. Thus the normalized value \(e^{-ikm_v}U_J^v/h_J\) lies within \(\delta\) of the circular arc \(\{e^{i\varphi}:|\varphi|\le b_v\}\) there. The sign of \(m_v\) reverses under \(v\mapsto-v\).

If \(b_d<\pi/2\), the Dirichlet energy in \(Q\) is subcritical at \(k\): the width in direction \(d\) is at most \(w_d+2s<\pi/k\), and the one-dimensional Dirichlet inequality on lines gives \(\lambda_1(Q)>k^2\). Let \(H_J\) be the positive Helmholtz comparison inside \(Q\setminus J\) with zero solid data and reporting trace \(h_J\). It dominates \(h_J\), including the normal derivative at the solid. For \(b_v<\pi/2\), the maximum principle implies \(\Re(e^{-ikm_v}U_J^v)\ge(\cos b_v-\delta) H_J\) and \(|\Im(e^{-ikm_v}U_J^v)|\le(\sin b_v+\delta)H_J\). The same holds for conormals. This also gives a two-angle result. Provided the two real lower factors are positive and
\[
 g=\cos(b_d+b_\omega)-\delta(\cos b_d+\cos b_\omega+\sin b_d+\sin b_\omega)>0 ,
\]
the exact outer-wall identity and positive Newton weight yield
\[
 4\pi\Re\{e^{-ik(m_d-m_\omega)}(F_K-F_D)(\omega,d)\}
 \ge g\, [\operatorname{cap}(D)-\operatorname{cap}(K)] .
\]
The terms of order \(\delta^2\) cancel in the product estimate. The centering phase is exactly one at forward incidence. At backscatter the corresponding known phase is \(e^{-2ikm_d}\).

In the stated example take \(s=3a\). Then \(b_d\le .56\) and \(\delta\le .06[1+(1/3+.02)/.94]<.08256\). Hence \(g\ge\cos(1.12)-2(.08256)(\cos(.56)+\sin(.56))>.20\). The same cutoff and margin hold at any receiver with \(kw_\omega\le1\), after the stated phase rotation. More generally, for fixed \(kw_d,kw_\omega\) with \(k(w_d+w_\omega)/2<\pi/2\), taking \(t\) sufficiently small produces a strictly positive gap. The proof uses the Newton capacity only for the outer body. A prior on the inner body's capacity is unnecessary by monotonicity.

One way to realize large connected examples is to take any fixed smooth compact curve in the plane perpendicular to \(d\), with transverse extent as large as desired. In three dimensions its Newton capacity is zero, as follows by a logarithmic radial cutoff in thin tubular coordinates with arbitrarily small Dirichlet energy. The capacities of its closed smooth solid tubes decrease to zero with tube thickness. Two strictly nested smooth tubes around it can therefore pass this test at the fixed measured \(k\), regardless of its electrical length.

**What worked.** The outgoing field is compared to the local incident phase times the static total field. Only its phases on a virtual surface around the hull enter the sign estimate. A projection width controls these phases and the lowest Dirichlet energy while allowing unrestricted transverse extent.

**Where it stops.** A long body aligned with the incident direction can fail the width test even when its Newton capacity is tiny. Such a failure does not decide whether its full column distinguishes it. This comparison uses inclusion of the two solids.
