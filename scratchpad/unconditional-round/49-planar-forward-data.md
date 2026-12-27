# Forward measurements and a possible infinite list with unknown calibration

**Update.** The [supporting-plane argument](362-projective-finiteness.md) now rules out the remaining positive-capacity case and also handles dimension three.

Fix a nonempty smooth sound-soft candidate, a positive wavenumber and one traveling incident plane with direction \(d\). Suppose its complex far-field pattern is specified up to one nonzero complex factor. An infinite projective list would have to converge to a compact zero-volume common core \(K\), and its normalized data would be the Fourier transform of a probability \(\mu\) on that core at the differences of incident and outgoing wavevectors. Each candidate contains \(K\) in its interior. Indeed if the core met its wall, the component through the contact point would be contained in each candidate at another gain by strict component nesting. Passing to a sequence of distinct gains would put the whole positive-volume component in \(K\). [Core and probability representation](48-projective-data.md)

## A planar accumulation core must have positive capacity

Use the ordinary coefficient of \(e^{ikr}/\sqrt r\) for the planar far field and define
\[
 \phi(t)=\tfrac{i}{4} H_0^{(1)}(t),\qquad
 \gamma_k=\frac{e^{i\pi/4}}{\sqrt{8\pi k}},\qquad p(x)=e^{ikd\cdot x}.
\]
Under the infinite-list assumption the outgoing potential
\[
 V(x)=\int_K \phi(k|x-y|)p(y)\,d\mu(y)
\]
has far field \(\gamma_k F(\omega)/F(d)\). For each actual candidate \(D\) with physical far field \(F_D\), Rellich and connectedness of its exterior identify its scattered field with \(F_D(d)V/\gamma_k\). Thus \(H=V/p\) is constant on the entire wall, with value \(-\gamma_k/F_D(d)\). The support is strictly inside, so this is an ordinary smooth trace. [Hankel far-field asymptotic](https://dlmf.nist.gov/10.17)

Two dimensionless constants control this wall value. Put
\[
 M_0=\sup_{t>0,\ |s|\le1}|\Im(e^{-its}\phi(t))|,\qquad
 M_1=\sup_{t>0,\ |s|\le1}|s\,\Im(e^{-its}\phi'(t))|.
\]
Both are finite. At large argument the Hankel function and its derivative decay. At zero, its real part has leading term \(-\log t/(2\pi)\), and its real derivative has leading term \(-1/(2\pi t)\). In each imaginary part these terms are multiplied by \(\sin(ts)\). The ungauged imaginary part and its derivative stay bounded. [Small-argument expansions](https://dlmf.nist.gov/10.8) · [Derivative identities](https://dlmf.nist.gov/10.6)

On the wall take a point maximizing a coordinate perpendicular to \(d\). The direction \(d\) is tangent there, so \(\partial_d H=0\). With \(t=k|x-y|\), \(s=d\cdot(x-y)/|x-y|\), differentiation gives
\[
 k\Re H(x)= k\int s\,\Im(e^{-its}\phi'(t))\,d\mu(y).
\]
Hence \(|\Re H(x)|\le M_1\). At every wall point \(|\Im H(x)|\le M_0\) directly by positivity. Consequently **all candidates in any infinite planar projective list** obey the universal lower bound
\[
 \sqrt{k}\,|F_D(d)|\ \ge\ \big(8\pi(M_0^2+M_1^2)\big)^{-1/2}>0.
\]
The bound is conditional on an infinite list; very small sound-soft disks have arbitrarily weak forward scattering. If even one physical realization falls below the bound, its projective list is finite. For any fixed attained projective data the physical forward amplitudes are bounded away from zero: a finite list has this property by the optical theorem, and an infinite one by the displayed bound. In particular an infinite list cannot converge to a core of zero capacity. Such a core would have the free-space limit and the physical far fields would tend to zero by variational convergence. The remaining possible planar limit has **positive capacity but zero area**.

One can also test the size of a physical representative directly. Uniformly for \(|s|\le1\), the same expansions give
\[
 k^{-1}\partial_{d,x}\Im[e^{-ikd\cdot(x-y)}\phi(k|x-y|)]
  = (2\pi)^{-1}\log(k|x-y|)+O(1)
  \quad (k|x-y|\downarrow0).
\]
Thus some absolute \(\epsilon>0\) makes this derivative strictly negative for all \(0<k|x-y|<\epsilon\). If one actual candidate has \(k\operatorname{diam}(D)<\epsilon\), every source-to-tangency distance passes this test, since \(K\subset \operatorname{int}D\). Integrating gives \(\partial_d\Im H<0\) at the tangency, contradicting its zero value. All candidates for this projective column, of any size, therefore form a finite list.

## A test using two angular derivatives

The probability representation also gives a data test in every dimension. Let \(v_1,\ldots,v_{n-1}\) be an orthonormal basis perpendicular to \(d\) and set
\[
 G_l(t)=F(d\cos t+v_l\sin t)/F(d).
\]
If an infinite list were possible, differentiating the representation would give \(G_l'(0)=-ik\mathbb E(v_l\cdot X)\) and
\[
 G_l''(0)=-k^2\mathbb E[(v_l\cdot X)^2]+ik\mathbb E[d\cdot X],\qquad X\sim\mu .
\]
For a candidate lying in the ball of radius \(a\) about the origin this implies
\[
  -\sum_{l=1}^{n-1}\Re G_l''(0) + (\Im G_1''(0))^2 \le k^2a^2
\]
by Jensen's inequality and \(X\in K\subset D\). The center can be chosen arbitrarily after transforming the measured phase to that origin. No numerical continuation of the exterior field and no unknown gain enter this test.

For the unit sound-soft disk at \(k=1\), the left side is greater than \(1.031\), whereas the right side is one. Thus this particular pattern leaves only finitely many arbitrary planar smooth obstacles **even when its entire complex gain is erased**. To reproduce the certified comparison, use \(c_m=J_m(1)/H_m^{(1)}(1)\). The centered disk gives \(G''(0)=-\sum_m m^2(2-\delta_{m0})c_m/\sum_m(2-\delta_{m0})c_m\), summing over nonnegative orders. The check uses directed rounding for the Bessel values through order 15 and rational interval arithmetic thereafter. For the remainder, Nicholson's integral gives \(|H_m^{(1)}(1)|\ge|H_{1/2}^{(1)}(1)|=\sqrt{2/\pi}\) for \(m\ge1\), and \(|J_m(1)|\le2^{-m}/m!\). The resulting certified transverse second moment is about 0.698297 and the axial mean about −0.577071. Their combination requires squared radius at least 1.0313078. [Reproducible check](49-forward-moment-check.py) · [Disk expansion](../../numerics/finite_list_disks.py) · [Nicholson integral](https://dlmf.nist.gov/10.9)

**Distance from the exact one-wave problem.** These tests restrict a whole family when even the calibration is unknown. They require an infinite projective list to infer positivity of a common source. Two hypothetical obstacles with exactly the same calibrated pattern do not supply such a measure. Even for the unit disk this argument bounds the size of the projective list without establishing that size is one.
