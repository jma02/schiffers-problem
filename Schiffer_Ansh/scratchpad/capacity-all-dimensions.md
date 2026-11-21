# Diameter-free one-wave uniqueness from capacity in every dimension

Fix a positive wave number \(k\) in \(\mathbb R^n,\ n\ge2\). For a compact set \(K\), write

\[
 C(K)=\inf\{\|\eta\|_{H^1(\mathbb R^n)}^2:\ \eta=1
       \text{ on a neighborhood of }K,\ \eta\in C^\infty_c(\mathbb R^n)\}.
\]

Here \(\|\eta\|_{H^1}^2=\int(|\nabla\eta|^2+|\eta|^2)\), so \(C\) is Bessel capacity. Write \(kK=\{kx:x\in K\}\). The explicit positive dimensional constant \(c_n^*\) below has the following property.

**Theorem.** If \(C(k\bar D)\le c_n^*\), one prescribed incident traveling plane wave determines the sound-soft obstacle \(D\) among all bounded \(C^2\) sound-soft competitors with connected exterior. Neither the diameter nor the component count of either obstacle enters the criterion. For \(n\ge3\), sufficiently small dimensionless Newtonian capacitary radius suffices. For \(n=2\), sufficiently small \(k\,\mathrm{cap}_{\log}(\bar D)\) suffices. Explicit sufficient thresholds for these two statements are given below.

## 1. Separate a bounded energy operator from the radiating part

Scale to \(k=1\); all sets in the proof are in the scaled variables. Set \(\nu=n/2-1\), let \(\omega_n\) be unit ball volume, and \(j_{\nu,1}\) the first positive zero of \(J_\nu\). In Fourier variables let \(R^+\) be the outgoing free resolvent with symbol \((|\xi|^2-1-i0)^{-1}\), and \(Y=(1-\Delta)^{-1}\) the Yukawa resolvent. Set

\[
 T=\log(7/6),\qquad\beta(\xi)=e^{T(1-|\xi|^2)},\qquad
 A=(1-\beta(D))(R^+-Y),\quad B=\beta(D)(R^+-Y).
\]

The product defining \(A\) cancels the outgoing shell distribution. Its multiplier divided by that of \(Y\) is the bounded smooth function

\[
 2\frac{1-e^{T(1-|\xi|^2)}}{|\xi|^2-1}
       =2\int_0^T e^{t(1-|\xi|^2)}\,dt .
\]

Thus \(\|A\|_{H^{-1}\to H^1}\le2(e^T-1)=1/3\), globally and in every dimension. The kernel of \(B\) is \(h=e^Tg_T*(\Phi-\Psi)\) where \(g_T(x)=(4\pi T)^{-n/2}e^{-|x|^2/(4T)}\), \(\Phi\) is the outgoing Helmholtz fundamental solution and \(\Psi\) the positive Yukawa kernel. In particular \(h\) and its first two spatial derivatives are globally bounded. The singularity of the unsmoothed difference in higher dimensions causes no difficulty.

Here is one fully specified bound to make the smallness condition explicit. Put

\[
\begin{split}
 P_n&=\frac{n\omega_n}{4(2\pi)^\nu}\int_0^1 r^{\nu+1}|H^{(1)}_\nu(r)|\,dr,\quad
 Q_n=\frac{|H^{(1)}_\nu(1)|}{4(2\pi)^\nu},\\
 G_\infty&=(4\pi T)^{-n/2}\big(1+1/\sqrt{2T}+3/(2T)\big),\\
 G_1&=1+\sqrt{n/(2T)}+(n+1)/(2T),\\
 M_n&=\sqrt n\,e^T\big((1+P_n)G_\infty+Q_nG_1\big).
\end{split}
\tag{1}
\]

Indeed \(\Phi(r)=\frac{i}{4}(2\pi r)^{-\nu}H_\nu^{(1)}(r)\). Its \(L^1\) norm in the unit ball is \(P_n<\infty\) and its absolute value outside is bounded by \(Q_n\): the modulus of the Hankel function is decreasing by [Nicholson's integral](https://dlmf.nist.gov/10.9.E30). Also \(\|\Psi\|_1=1\) by the positive heat-integral representation of \(Y\). The sum \(|g_T|+|\nabla g_T|+\|D^2g_T\|_{\rm op}\) has supremum at most \(G_\infty\) and integral at most \(G_1\), by direct Gaussian moments: it is bounded by \(g_T[1+r/(2T)+1/(2T)+r^2/(4T^2)]\). Splitting \(\Phi\) at radius one proves that each of \(|h|,|\nabla h|,\|D^2h\|_{\rm op}\) is bounded by \(M_n/\sqrt n\). The factor \(\sqrt n\) permits componentwise estimates on complex-valued gradients below. Set

\[
 c_n^*=\min\left\{\frac{1}{48M_n},
                \frac{9n\omega_n j_{\nu,1}^{\,n-1}}{4096}\right\}.
\tag{2}
\]

## 2. Recover the physical field with bounded global comparison energy

Let \(K=\bar D\) and \(c=C(K)>0\). Take a real capacitary trial \(\chi=1\) near \(K\), \(\|\chi\|_{H^1}\le\sqrt{2c}\). Let \(X\) be the closure of smooth complex charges on \(\partial D\) in \(H^{-1}(\mathbb R^n)\). Its elements are compactly supported distributions on that boundary. The positive form \(\langle\tau,Y\sigma\rangle\), with the usual complex conjugation, is exactly the \(H^{-1}\) inner product on \(X\). For smooth \(f\) near \(K\), the functional tested against \(\sigma\in X\) has size at most \(\|\sigma\|_{H^{-1}}\|\chi f\|_{H^1}\), and

\[
 \|\chi f\|_{H^1}\le\sqrt{2c}\,(\|f\|_\infty+\|\nabla f\|_\infty).
\]

Apply this estimate to \(h(x-\cdot)\) and to each of its first \(x\)-derivatives. By (1), \(v=B\sigma=h*\sigma\) satisfies

\[
 \max(\|v\|_\infty,\|\nabla v\|_\infty)
       \le 2M_n\sqrt{2c}\,\|\sigma\|_{H^{-1}} .
\]

Consequently \(|\langle\tau,B\sigma\rangle|\le8M_nc\|\tau\|_{H^{-1}}\|\sigma\|_{H^{-1}}\) on \(X\). The form of \(A\) has norm at most \(1/3\) by Section 1. For \(c\le c_n^*\) the two perturbations have combined norm at most \(1/2\) relative to the Yukawa form. The incident wave \(I=e^{id\cdot x}\) defines a boundary functional of norm at most \(2\sqrt{2c}\). Neumann inversion therefore gives a charge \(\sigma\in X\) solving the single-layer equation in its weak form

\[
 \langle\tau,(Y+A+B)\sigma+I\rangle=0\quad(\tau\in X),
 \qquad \|\sigma\|_{H^{-1}}\le4\sqrt{2c}.
\]

The sum \((Y+A+B)\sigma=R^+\sigma\) is the outgoing potential of this compact charge. The Fourier multiplier identity holds first on smooth compact sources, then for compact distributions, since their Fourier transforms are smooth and the resolvent is understood distributionally. The split gives an \(H^1_{\rm loc}\) trace, and testing against all smooth surface charges imposes the zero Dirichlet condition for \(R^+\sigma+I\). Away from the boundary the outgoing potential is the action of the compact distribution on \(\Phi(x-\cdot)\). Its radiation condition follows by differentiating the usual far-distance expansion on the fixed compact support. Thus it is the physical scattered field \(w\). We have proved

\[
 w=W+v,\quad W=(Y+A)\sigma,\qquad
 \|W\|_{H^1}^2\le512c/9,\quad \|v\|_\infty\le16M_nc\le1/3 .
\tag{3}
\]

All estimates above concern just the true obstacle.

## 3. Bound the full volume hidden from infinity

For any rival with equal data let \(G\) be the unbounded joint exterior and \(H=\mathbb R^n\setminus G\). All boundary points of \(G\) lie on at least one obstacle wall. Exterior limits, Rellich, the soft condition and \(|I|=1\) give \(|w|=1\) everywhere on \(\partial G\). The restriction of \(W=w-v\) to \(G\) is continuous up to this compact boundary. Estimate (3) gives \(|W|\ge2/3\) there. Define \(\zeta=1\) on \(H\), and \(\zeta=\min(1,2|W|)\) on \(G\). It equals one on an open neighborhood of \(H\), since on its approaching exterior side there is a strict margin above \(1/2\). The function \(\zeta^2\) lies in \(W^{1,1}(\mathbb R^n)\), by (3) on \(G\) and boundedness of \(H\). Thus the Euclidean \(BV\) Sobolev inequality (equivalently, coarea and isoperimetry) yields

\[
 n\omega_n^{1/n}|H|^{(n-1)/n}
 \le \|\nabla(\zeta^2)\|_1
 \le 8\int_G|W||\nabla W|
 \le4\|W\|_{H^1}^2\le2048c/9.
\tag{4}
\]

The use of an \(L^1\) gradient here handles \(n=2\) as well. Bounding just the homogeneous \(H^1\) capacity of \(H\) in the plane would give no information.

If the two regular open obstacles differ, at least one has an interior point in the other's exterior. The connected component of that exterior outside \(\bar G\) meeting such a point is bounded and open, lies in \(H\), and the physical total field on it has zero Dirichlet trace. Indeed its boundary is either on its own obstacle or is approached from \(G\) on the rival obstacle. A nonzero real component of that field belongs to \(H^1_0\) of the component: truncate its positive and negative parts at successively smaller positive heights, obtaining compactly supported \(H^1\) approximants by continuity and the boundary zero. It is a Dirichlet eigenfunction at eigenvalue 1, nonzero by continuation and the traveling-wave asymptotic. Faber–Krahn gives \(|H|\ge\omega_n j_{\nu,1}^n\). This contradicts (4) and (2), proving the theorem.

## 4. Translate it to Newtonian and planar logarithmic capacities

For \(n\ge3\) normalize Newtonian capacity by \(\operatorname{cap}(\bar B_a)=b_n a^{n-2}\), \(b_n=n(n-2)\omega_n\), and put \(a=(\operatorname{cap}(k\bar D)/b_n)^{1/(n-2)}\). The equilibrium potential \(p=1\) on \(k\bar D\) has energy \(b_na^{n-2}\). Use the trial \(\eta=\min(1,(4p-2)_+)\), which equals one on a neighborhood and has squared gradient norm at most \(16b_na^{n-2}\). Its support lies in \(\{p\ge1/2\}\), of capacity at most \(4b_na^{n-2}\) by using \((2+\delta)p\) as a trial and letting \(\delta\) decrease to zero. The isocapacitary inequality bounds the volume of this set by \(\omega_n4^{n/(n-2)}a^n\). Smooth approximation of the trial therefore gives

\[
 C(k\bar D)\le b_na^{n-2}(16+B_n^2a^2),
 \qquad B_n=4^{n/(2(n-2))}/\sqrt{n(n-2)} .
\]

In particular \(a\le\min\{1/B_n,(c_n^*/(17b_n))^{1/(n-2)}\}\) suffices. This proves a diameter-free Newtonian bound in every dimension \(n\ge3\). The previous direct three-dimensional estimate has a more favorable numerical constant.

For \(n=2\), let \(a=k\,\mathrm{cap}_{\log}(\bar D)\), normalized so the disk of radius \(r\) has logarithmic capacity \(r\). The Yukawa kernel is \(K_0(r)/(2\pi)\). The modified-Bessel identities \((rK_1)'=-rK_0<0,\ K_0'=-K_1\), and the limits at zero give

\[
 K_0(r)\ge-\log r+\log2-\gamma_E,\qquad r>0 .
\]

Indeed \(rK_1(r)\) decreases from one, so \(K_0(r)+\log r\) increases from \(\log2-\gamma_E\). [Bessel recurrences](https://dlmf.nist.gov/10.29) and [the series for \(K_0\)](https://dlmf.nist.gov/10.31.E2). The reciprocal of \(C(k\bar D)\) is the minimum Yukawa energy over probability measures on \(k\bar D\). To see the usual energy duality here, the minimizing capacitary potential has an equilibrium measure \((1-\Delta)p\ge0\) supported on \(k\bar D\), whose mass equals \(C(k\bar D)\) by testing against \(p\); the exterior solves the homogeneous Yukawa equation, while \(p=1\) on the set. Its normalization gives energy \(1/C\), and testing \(p\) against any other probability measure gives the reverse bound by Cauchy–Schwarz. For smooth solids positivity also follows directly from the exterior maximum principle and the normal derivative jump, with unit volume density in the interior. Minimizing the pointwise kernel inequality now gives

\[
 C(k\bar D)\le\frac{2\pi}{\log(1/a)+\log 2-\gamma_E}
\]

when the denominator is positive. Therefore \(a\le2\exp[-\gamma_E-2\pi/c_2^*]\) is one explicit sufficient condition in the plane, at any orientation and diameter.

**What worked.** Gaussian smoothing removes the radiating shell singularity from the part controlled in global energy. The remaining smooth field is uniformly small under the Bessel-capacity hypothesis. A \(BV\) estimate localizes every rival without a preassigned physical enclosure. These steps give a genuinely fixed-obstacle result independent of a shape perturbation.

**Where it stops.** The thresholds are conservative and apply only to a small capacitary size. The proof gives no exclusion for a general thick obstacle at large dimensionless wave number.
