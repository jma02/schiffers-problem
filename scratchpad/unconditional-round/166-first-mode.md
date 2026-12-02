# An explicit exterior estimate beyond the first disk resonance

Suppose the planar sound-soft obstacle lies in a closed disk of radius \(5/(2k)\). For a unit plane wave the scattered pressure has modulus less than one everywhere beyond the concentric radius \(10^{30}(128!)^4/k\), uniformly over the shape and the direction. Every obstacle giving the same pattern therefore fits inside that larger disk. Its dimensionless radius has 893 digits. This is far too large for the existing spectral test for uniqueness.

An [earlier project proof](../../Schiffer_Ansh/scratchpad/one-wave-second-guard-threshold.md) gives qualitative exterior trace control throughout \(kR<j_{1,1}\), with an analogue in every dimension. Here an estimate on one reporting circle makes the constants explicit beyond the first planar resonance. The argument allows the [interior pressure to diverge](168-ground-moment.md). The [rational certificate](166-first-mode.py) checks the numerical inequalities.

## Separate the possible low mode

Scale to \(k=1\), center the disk at zero and report at \(a=3\). Normalize area by \(dx/(2\pi)\) and angular measure by \(d\theta/(2\pi)\). For Fourier coefficients \(f_n\) set \(\|f\|_\pm^2=\sum_n(1+|n|)^{\pm1}|f_n|^2\); a subscript zero denotes the angular \(L^2\) norm. On the bounded fluid consider
\[
 q(v)=\int|\nabla v|^2\,dx/(2\pi)+30\|\gamma v\|_0^2,\qquad
 E(v)=q(v)-\int |v|^2\,dx/(2\pi).
\]
The trace \(\gamma\) is on the reporting circle. Extend each test by zero across the sound-soft obstacle. Harmonic extension on the filled disk minimizes Dirichlet energy and costs \(\sum_n |n||(\gamma v)_n|^2\). Thus \(\|\gamma v\|_+^2\le q(v)\).

The second eigenvalue on the filled disk with this Robin term exceeds \(1.21\). The verifier proves that \(J_1(t)>0\) through \(t=3.3\) for \(t>0\) and that \(3.3J_0(3.3)+29J_1(3.3)>0\). Before the first positive zero of \(J_1\), the logarithmic derivative \(tJ_1'(t)/J_1(t)\) decreases: differentiating the radial equation at fixed unit rim value gives a strictly negative integral of the solution squared as its derivative with respect to \(t^2\). Thus the first angular-order-one Robin root exceeds \(3.3\). Higher angular orders cost more energy. The second radial frequency is at least its Neumann counterpart, whose first positive root solves \(J_1(t)=0\). Divide the squared root by \(a^2\). Zero extension and min–max give the same gap for the punctured disk.

Write \(T_n=a(H_{|n|}^{(1)})'(a)/H_{|n|}^{(1)}(a)\) for the scaled outgoing derivative. For the native total \(U\), set \(f=\gamma U\), \(g=(a\partial_r-T)p\) for the incident plane \(p\), and \(L=(T+30)f+g\). Green's identity gives \(E(U,v)=\langle L,\gamma v\rangle\) for the associated sesquilinear form, linear in the first slot. In particular \(\Im\langle L,f\rangle=0\). If the lowest Robin eigenvalue is at least \(1.21\), set \(v=U\). Otherwise subtract from \(U\) its volume-orthogonal projection on the real positive ground state \(\phi\). The bounded fluid is connected since every exterior path to infinity meets the connected free collar before leaving the disk. The removed term is \(E\)-orthogonal to \(v\). Hence
\[
 (1-1/1.21)q(v)\le E(v)=\Re\langle L,V\rangle,\qquad
 \|V\|_+\le6\|L\|_-,\qquad V=\gamma v .
\]
The trace \(H=f-V\) is zero or a complex multiple of \(h=\gamma\phi\). The split works at the exact Robin resonance.

## Bound the high Fourier coefficients of the low mode

The positive ground state has strictly positive rim values by its Robin condition and Hopf's lemma. Write \(s=\log(a/r)\). With \(\mu<1.21\) its eigenvalue, its \(n\)-th Fourier coefficient at \(r\) is \(h_n A_n(s)\), where
\[
 A_n(0)=1,\qquad A_n'(0)=30,\qquad A_n''=(n^2-9\mu e^{-2s})A_n .
\]
The positive spherical mean makes \(A_0\) positive and concave, hence \(A_0(s)\le1+30s\). For \(|n|\ge6\) the coefficient in the equation for \(A_n\) is at least \((|n|-1)^2\), so \(A_n(s)\ge\cosh((|n|-1)s)\) by comparison. Positivity of \(\phi\) gives \(|h_n|A_n(s)\le h_0 A_0(s)\). Let \(r\downarrow5/2\) through the free collar and use \(\log(6/5)<1/5\). Then
\[
 |h_n|\le17h_0(5/6)^{|n|}\quad(|n|\ge6).
\]
At \(N=128\) the resulting complete geometric tail, including the weight \(1+|n|\), gives \(\|H_{>N}\|_+\le10^{-6}\|H\|_+\). Subscripts on projections refer to absolute angular order.

## Bound the physical exterior trace

Set \(X=\|f\|_+\), \(P=\|g\|_-\), \(M=N!\). The Bessel Wronskian gives \(\Im T_n=2/(\pi|H_{|n|}^{(1)}(3)|^2)>0\). Both starting Hankel magnitudes at orders zero and one are below one. The recurrence then bounds \(|H_n^{(1)}(3)|\le n!\) for \(n\ge1\). The imaginary flux identity gives \(\|f_{\le N}\|_0^2\le2M^2PX\).

For \(n\ge1\), \(T_n=-n+3H_{n-1}^{(1)}(3)/H_n^{(1)}(3)\), and the ratio has modulus at most one by Nicholson's integral. At order zero, \(|T_0|<4\) is certified and radial monotonicity gives \(\Re T_0\le0\). Consequently \(\|T\|_{+\to-}\le4\) and
\[
 \Re\langle(T+30)f,f\rangle\le-X^2+34\|f\|_0^2.
\]
For \(X\ge P\), one has \(\|L\|_-\le35X\), \(\|H\|_+\le211X\). In \(0\le\Re\langle L,f-H\rangle\), the term from \(H_{>N}\) costs at most \(35\cdot211\cdot10^{-6}X^2\). The low part costs at most \(211X((N+34)\sqrt{2}M\sqrt{PX}+P)\). Splitting \(\|f\|_0^2\) at \(N\) now gives
\[
 \left(1-\frac{34}{N+2}-35\cdot211\cdot10^{-6}\right)X^2
 \le (68M^2+212)PX+211(N+34)\sqrt2\,M X\sqrt{PX}.
\]
For \(P>0\), \(X\ge 10^{12}M^2P\) contradicts this inequality. For \(P=0\) it gives \(X=0\).

For a unit plane, Parseval gives \(\|\gamma p\|_+^2\le1+\|\partial_\theta p\|_0\le1+3/\sqrt2<4\), whence \(P\le11\). The outgoing trace \(w=f-\gamma p\) has norm at most \(X+2\). For \(r=|x|\ge6\) Green representation on the reporting circle yields
\[
 |u^s(x)|\le80(X+2)r^{-1/2}.
\]
Indeed for \(d=|x-y|\ge r/2\ge3\), both Hankel magnitudes at orders zero and one are at most \(\sqrt{6/r}\). Here \(|H_0|\le|H_1|\), and \(d|H_1(d)|^2\) decreases by the [scaled Nicholson integral](161-shifted-enclosure.md). The Green kernel \(iH_0^{(1)}(d)/4\) has plus norm at most \(\sqrt{10}\sqrt{6/r}/4\), by its angular derivative, and its scaled normal derivative has minus norm at most \(3\sqrt{6/r}/4\). The Green terms pair with \(Tw,w\), respectively, with normalization factor \(2\pi\). [Bessel Wronskian](https://dlmf.nist.gov/10.5.E2) · [Recurrences](https://dlmf.nist.gov/10.6) · [Nicholson integral](https://dlmf.nist.gov/10.9.E30)

At the stated radius the scattered modulus is strictly below one and stays so beyond it. If a rival reached that radius, approaching its farthest point along the outward ray would give zero native pressure there. The entire region beyond the radius also belongs to the unbounded nonzero native fluid, giving a shape-independent bound on the [finite-list count](../../finite_list_short.tex). Getting from this estimate to a singleton would require a much smaller enclosure or a direct bound on the size of the disagreement region.
