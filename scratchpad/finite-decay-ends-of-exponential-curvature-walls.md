# Finite decay ends exclude a silent exponential-curvature wall

For the [exponential-curvature insert](nonvanishing-curvature-resonant-insert.md), the derivatives of its two complex characteristic coordinates are
\[
             z'(t)=e^{g(t)},\qquad w'(t)=-t^{-2}e^{g(t)}.
\]
A finite Laurent polynomial \(g\) having positive degree at infinity supplies finite projection limits along each of its strict decay sectors. No nonzero holomorphic function of the two characteristic coordinates can vanish on a tail approaching either such paired limit. This gives a conditional exclusion for every amplitude and a uniform geometric exclusion for the small-deformation family described below.

## Finite ends and a necessary Taylor estimate

Write \(g(t)=A_m t^m+O(t^{m-1})\) at infinity, with \(A_m\ne0\) and \(m\ge1\). Fix \(|v|=1\) with \(\operatorname{Re}(A_m v^m)<0\) and take \(t=vr\), \(r\to\infty\). Both coordinate primitives converge to finite limits \((z_*,w_*)\). Set \(Z=z-z_*\) and \(W=w-w_*\). Then
\[
 Z=\frac{e^{g(t)}}{g'(t)}(1+O(r^{-m})),\qquad
 W=-\frac{e^{g(t)}}{t^2g'(t)}(1+O(r^{-m})).
\]
Indeed, for \(b(t)=1\) or \(-t^{-2}\), the difference between its primitive and its terminal value is
\[
 -\int_t^\infty b(s)e^{g(s)}\,ds
 =\frac{b(t)e^{g(t)}}{g'(t)}
   +\int_t^\infty e^{g(s)}\left(\frac{b(s)}{g'(s)}\right)'ds .
\]
Writing \(\ell=0,-2\), the derivative in the remainder is \(O(r^{\ell-m})\). Beyond a fixed radius, \(d\operatorname{Re}g(vr)/dr\le-c r^{m-1}\) and \(|g'(vr)|\asymp r^{m-1}\). For \(s=v(r+y)\), the modulus of the exponential is bounded by \(e^{\operatorname{Re}g(vr)}e^{-c r^{m-1}y}\). These estimates give an absolute error \(O(e^{\operatorname{Re}g(vr)}r^{\ell+1-2m})\) and the claimed relative error.

The direction ratio \(h=W/Z=-t^{-2}(1+O(r^{-m}))\) is nonzero on the tail and tends to zero, with \(|Z|=o(|h|^N)\) for every finite \(N\). More explicitly, \(\log(1/|Z|)\sim -\operatorname{Re}(A_m v^m)r^m\), so \(|h|\asymp[\log(1/|Z|)]^{-2/m}\).

For any nonzero holomorphic germ \(F(z_*+Z,w_*+W)\) with a zero at the endpoint, let \(P_j\) denote its first nonzero homogeneous Taylor polynomial, of degree \(j\). If \(F\) vanishes on the tail then
\[
                       |P_j(1,h)|=O(|Z|).
\]
But \(P_j(1,h)\) has a first nonzero coefficient of some degree \(d\le j\), giving \(|P_j(1,h)|\asymp |h|^d\). This contradicts the two scales above. In particular no holomorphic Helmholtz germ can have this zero trace, at any frequency, regardless of its vanishing order. The same obstruction holds for ordinary meromorphic germs by clearing denominators, and for finite coordinate ramification by multiplying the numerator over the local determinations. The product is a nonzero holomorphic germ downstairs and would vanish on the same tail. Under \(t\mapsto1/t\) the roles of the two coordinates exchange, giving the result at zero when \(g\) has negative Laurent degree. Changing scale, rotation or center of the physical wall preserves this exclusion.

For a physical scatterer the original wall identity must reach the tail, on a determination holomorphic at \((z_*,w_*)\). A sufficient geometric condition is a parameter access from the real wall to the tail along which \(z(t)\) and \(\overline{w(t)}\), including their terminal values, both belong to the native exterior. To see this, continue the compact boundary layer of the physical total along that path: each squared source distance factors as \((z-y)(w-\bar y)\), never zero on either the access or a small product neighborhood of its limit. The Helmholtz kernel and any first source derivatives therefore continue along the path to a holomorphic local field. On a sufficiently late tail, use the single determination in this neighborhood. The field is nontrivial by continuation back to the original total. The local Taylor contradiction then applies. A projected endpoint in a native solid, a parameter access cut off by the native boundary, or an actual singular continuation at the endpoint requires a separate access argument. Four decay sectors alone do not certify four physically accessible ends.

## Uniform access past surrounding obstacles for a small perturbation of the circle

Normalize the limiting physical circle to radius one and center zero. Suppose a family has closed primitives, the physical reality condition on \(|t|=1\), and translation normalized by \(z(1)\to1\). Assume
\[
 g(t)=c_0+\sum_{j=1}^m (A_jt^j+\bar A_j t^{-j}),\quad
 c_0\to0,\quad \delta=|A_m|^{1/m}\to0,\quad
 A_j=o(\delta^j)\quad(1\le j<m).
\]
Here \(m\) is fixed. Positive lower coefficients of order \(O(|A_m|)\) suffice. The tuned small-ripple family has \(m=4\) and satisfies this condition by the analytic dependence of its controls at the disk.

Fix \(\gamma>0\) and \(R>1+\gamma\). For all sufficiently small nonzero perturbations, no native sound-soft solids contained in \(1+\gamma\le |y|\le R\), with connected exterior, can make the wall silent. The threshold depends on the coefficient family, \(\gamma\) and \(R\); the locations, number and passage widths of the solids, the positive frequency and the traveling-wave direction may vary.

First, on each fixed compact parameter annulus one has \(z(t)\to t\) and \(w(t)\to1/t\) uniformly, also for their first derivatives. This follows by integrating their derivatives and using the normalization and physical reality. Choose a small \(\eta>0\) with \(1/(1-\eta)<1+\gamma\). Over the entire closed target annulus \(1-\eta\le|y|\le R+4\), the equation \(z(t)=y\) has a single consistently chosen near-identity inverse with \(t-y=o(1)\) uniformly. Indeed, on a fixed small circle about each \(y\), Rouché's theorem gives a unique zero close to \(y\), since \(z(t)-t=o(1)\) on a slightly larger compact annulus. The root itself obeys \(|t-y|\le\sup |z(t)-t|\), so local choices agree. Along this inverse one has \(|w(t)|<1+\gamma\) uniformly.

Choose a central decay direction \(v\) with \(A_m v^m=-|A_m|\). The starting point \(z(1)\) and the outer point \(z(v(R+2))\) lie in the native exterior. Connectedness gives a native path between them within the above target annulus: radially push any portions of a path inside \(1-\eta\) or outside \(R+4\) onto those free circles. Lifting that particular path by the near-identity inverse keeps the first projection exactly on it, while the opposite projection stays in the free disk. In particular thin physical passages impose no uniform width condition.

It remains to control \(t=vr\), \(r\ge R+2\). With \(s=\delta r\), its leading term in \(g\) is \(-s^m\). The lower positive terms have coefficients \(o(1)\) in powers of \(s\), and the constant and negative terms are uniformly \(o(1)\) for \(r\ge1\). Thus \(|e^{g(vr)}|\le C e^{-(\delta r)^m/2}\), and \(\operatorname{Im}g(vr)=o(1)\) uniformly for \(1\le r\le1/\delta\). On \([R+2,1/\delta]\), the outward projection \(\operatorname{Re}(v^{-1}z(vr))\) starts above \(R\) and has positive derivative \(\operatorname{Re}(e^{g(vr)})\). On the rest of the ray, dominated convergence in the scaled integral gives
\[
 \sup_{x\ge1}\left|\delta v^{-1}z(vx/\delta)-\int_0^x e^{-s^m}\,ds\right|\longrightarrow0 .
\]
Here uniformity in the upper limit follows from convergence in \(L^1(ds)\), with integrable majorant \(C e^{-s^m/2}\), and the omitted initial part \(0\le s\le\delta\) and the scaled starting value both tend to zero. The positive lower bound \(\int_0^1 e^{-s^m}ds\) keeps \(|z|>R\) throughout this part and at its terminal point. Finally
\[
 \sup_{r\ge1}|w(vr)-(vr)^{-1}|\longrightarrow0
\]
by dominated integration of \((e^{g(vr)}-1)/r^2\), since \(g(vr)\to0\) for bounded \(r\) and the exponential is uniformly bounded for all \(r\). The second projection and its limit therefore stay in the free central disk. This proves native accessibility of a finite decay end and the stated exclusion.

This uniform result concerns the limit of small coefficients and supplies no threshold for the previously recorded numerical amplitude \(0.01\). For a family evading it by moving the native solids, at least one assumption must fail, for example a positive common distance from the limiting circle or a uniform outer radius.
