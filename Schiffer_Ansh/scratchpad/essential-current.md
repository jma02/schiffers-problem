# The two angular directions at an isolated Helmholtz singularity

Let \(U\) be the continued physical total field on a punctured disk centered at an isolated prospective core point. Write the polar Fourier coefficients as \(a_mJ_{|m|}(kr)+b_mY_{|m|}(kr)\), for \(m\in\mathbb Z\). The argument applies to every positive \(k\). A candidate hard contour in this disk forces
\[
 D=\det(\nabla\Re U,\nabla\Im U)=\Im(\overline{U_r}U_\theta/r)=0
\]
on the entire contour. The phase current \(j=\Im(\bar U\nabla U)\) is tangent there. The distinction between these two conditions matters near an essential singularity.

## 1. Necessary angular balance along every approach to a shrinking hard core

For \(n=|m|\ge1\) put \(\beta_m=-(n-1)!(2/k)^n b_m/\pi\). Define
\[
 P=\sum_{n\ge1}n\beta_n r^{-n}e^{in\theta},\qquad
 N=\sum_{n\ge1}n\beta_{-n}r^{-n}e^{-in\theta},\qquad
 L=\sum_{n\ge1} n(|\beta_n|+|\beta_{-n}|)r^{-n}.
\]
At an essential cylindrical singularity,
\[
        r^2D=|N|^2-|P|^2+o(L^2),\qquad r\downarrow0,
\]
uniformly in the angle. In particular any sequence of enclosing hard walls shrinking to the point forces
\[
        \liminf_{r\downarrow0}\frac{\big||N|^2-|P|^2\big|}{L^2}=0
\]
on *every* fixed ray. More generally along every continuous path approaching the point from the exterior of the late walls there must be a subsequence satisfying the same balance. Thus one path on which the imbalance stays bounded below by \(\delta L^2\) excludes collapse. This test requires neither curvature control nor any bound on the field energy or on the number of winding turns of the wall.

To verify the expansion, splitting the regular and singular Bessel series gives absolute convergence separately on compact annuli and an analytic regular term through zero. For example choose fixed neighboring radii \(s<t\) and solve the two scalar equations for \(a_mJ_n(kt)\), \(b_mY_n(ks)\). The two off-diagonal coefficients \(J_n(ks)/J_n(kt)\) and \(Y_n(kt)/Y_n(ks)\) are \(O((s/t)^n)\) for large \(n\); both circle traces are smooth. This also proves convergence of \(L\) at every positive radius inside the punctured disk, by taking \(s\) smaller. Since infinitely many \(\beta_m\) are nonzero, \(L\) grows faster than every fixed inverse power of \(r\).

For \(n\ge1\), uniformly in \(n\),
\[
 Y_n(x)=-\frac{(n-1)!}{\pi}(2/x)^n
             [1+O(x^2(1+|\log x|))],
\quad
 xY_n'(x)=-n\left[-\frac{(n-1)!}{\pi}(2/x)^n\right]
             [1+O(x^2(1+|\log x|))].
\]
For the first estimate divide the finite negative-power sum in the integer-order series by its leading term. Its remaining terms have total size at most \(e^{x^2/4}-1\), since \((n-1-j)!/(n-1)!\le1\); the regular and logarithmic tails are \(O(x^2(1+|\log x|))\) uniformly, from their factorial denominators and the harmonic-number bound \(H_{n+j}\le n+j\). For the derivative use \(xY_n'+nY_n=xY_{n-1}\), handling \(n=1\) with \(Y_0=O(1+|\log x|)\). Thus \(rU_r=-(P+N)+o(L)\), \(U_\theta=i(P-N)+o(L)\); the regular part and the order-zero logarithm have bounded contributions to these derivatives. The real parts of the two mixed products cancel in their determinant. [Integer-order expansions](https://dlmf.nist.gov/10.8) · [Bessel recurrences](https://dlmf.nist.gov/10.6)

One concrete certificate arises if, on a ray, the phases of the high-order positive terms lie in a fixed sector of half-angle \(\alpha<\pi/2\), and the negative tail's weighted absolute sum is eventually at most \(\rho\) times the positive one, with \(\rho<\cos\alpha\). Fixed finite initial terms are negligible relative to an essential coherent tail, so the positive directional projection dominates. The reversed-sign criterion works identically. More generally the displayed test uses both actual complex sums and can detect cancellation in the weaker angular direction.

**What worked.** A physical isolated component must satisfy both counter-rotating amplitude conditions closely enough to let its full gradient determinant vanish, even if its phase rotates many times on a wall. **Limit.** On rays where both angular sums cancel relative to \(L\), the estimate makes no exclusion. Coherence of the measured tail is an explicit extra test.

## 2. Infinitely many closed current trajectories with one pure plane at infinity

There is an exact punctured-plane Helmholtz field with the prescribed plane \(e^{ikx_1}\), an outgoing scattered part, zero net radial current in each angular channel separately, and infinitely many nested regular closed phase-current trajectories shrinking to the puncture. Their winding numbers tend to infinity. Nevertheless no sufficiently small enclosing contour can be a hard wall for this field.

Take \(A=30\). For sufficiently large positive integers \(m\) choose small positive real phase shifts \(\delta_m\) by
\[
 \sin\delta_m=\frac{\pi (k/2)^m}{(m-1)!}e^{-Am^2}.
\]
Use \(\delta_m=0\) for all other integer indices. The exact angular coefficient of \(U\), with \(n=|m|\), is
\[
 u_m=i^n e^{i\delta_m}\bigl(\cos\delta_m J_n(kr)-\sin\delta_m Y_n(kr)\bigr).
\]
This equals \(i^n[J_n(kr)+i e^{i\delta_m}\sin\delta_m H_n^{(1)}(kr)]\). The first sum is the actual traveling plane via its Fourier expansion. The second is outgoing: on any fixed circle the superfactorial coefficients give smooth Cauchy convergence; its exterior is the outgoing solution with those traces, by angular separation (equivalently, by the integral representation on the circle). The series is smooth on every compact annulus. Since each radial combination before the constant complex factor is real, \(\Im(\bar u_m u_m')=0\) for each \(m\), so \(\int_0^{2\pi}r j_r\,d\theta=0\) exactly. The closed differential \(j_\theta\,dr-rj_r\,d\theta\) has zero period. Write \(\Psi\) for its single-valued stream function. [Plane-wave Fourier series](https://dlmf.nist.gov/10.12)

Here \(\beta_m=i^m e^{i\delta_m} e^{-Am^2}\) on the positive active modes and \(\beta_{-m}=0\) there. Along \(\theta=-\pi/2\) the terms are coherent. Section 1 gives \(D\ne0\) on the small punctured ray and excludes all shrinking hard contours.

To construct the closed current trajectories, put \(r_m=e^{-2Am}\), \(r=r_me^s\), \(|s|\le 1/m\), \(T_m=e^{-Am^2}r^{-m}\). An active singular term of index \(m+h\) has leading magnitude relative to the central term \(e^{-Ah^2-hs}\). Its first angular derivative minus \(im\) times the term has relative magnitude \(|h|e^{-Ah^2-hs}\); its first log-radial derivative plus \(m\) times the term has the same bound at leading order. The exact Bessel errors cost at most \(O(mr^2(1+|\log r|))T_m\) after summing the Gaussian tails. Regular and order-zero terms are negligible. It follows uniformly for large \(m\), with a fixed \(\eta<10^{-5}\), that
\[
 |U-i^me^{i\delta_m}T_m e^{im\theta}|\le\eta T_m,\qquad
 |U_\theta-imU|+|rU_r+mU|\le\eta T_m .
\]
The weighted Gaussian sums with \(h\ne0\) are \(<10^{-6}\) for \(A=30\); the other errors tend to zero. Thus \(\partial_s\Psi=\Im(\bar U U_\theta)\ge0.9m T_m^2\), while \(|\partial_\theta\Psi|=|\Im(\bar U rU_r)|\le2\eta T_m^2\). Subtracting the *real* term \(-m|U|^2\) in the latter estimate is important. An \(O(m\eta)\) angular error would not control these long-angular-order annuli.

Writing \(M_m=T_m|_{s=0}\), the radial increase of \(\Psi\) at a fixed angle across this interval is at least \(0.45(e^2-e^{-2})M_m^2\), whereas its full angular oscillation on either endpoint circle is at most \(4\pi\eta e^2 M_m^2\). Hence the maximum on the inner endpoint lies below the minimum on the outer endpoint. Every intermediate level gives a smooth closed graph \(r(\theta)\) in this annulus, because the radial derivative is strictly positive. The current is nonzero and tangent there, and \(U/|U|\) winds exactly \(m\) times along the graph by the leading-term estimate. Taking one graph for each sufficiently large \(m\) gives the desired nested family.

**What failed.** The current flux, including channel-by-channel zero radial flux, and the existence of nested closed trajectories allow an essential singularity with a pure incident plane wave. The amplitude gradient can be transverse everywhere on a separating ray. This is a constructed outgoing column; whether it can be produced by a homogeneous obstacle elsewhere has not been established.
