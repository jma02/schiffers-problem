# An arbitrary-frequency interior point fixed by one measurement

**Proposition.** Let the true obstacle be a planar disk centered at \(c\) of radius \(a>0\), with either prescribed Dirichlet or prescribed Neumann condition. At every \(k>0\) and for each incident plane wave, every equal-data \(C^2\) obstacle contains \(c\) in its **interior**.

## Experiment 1. Read the growth of the continuation in a parabolic region

Set \(c=0\), remove the constant incident phase, and use the notation \(x=ka,\ y=k|p|,\ \theta=\angle(d,p)\). Here \(\theta\) is signed. The disk field continues to \(y>0\) by its Fourier expansion as in [the hard disk proof](hard-disk.md). Both boundary conditions give
\[
U=\sum_{n\ge0}\epsilon_n i^n\cos(n\theta)
   \big[J_n(y)+c_n H_n^{(1)}(y)\big],
\qquad c_n=-\frac{\mathcal B J_n(x)}{\mathcal B H_n^{(1)}(x)} .
\]
Here \(\mathcal B\) is evaluation or argument differentiation. All denominators are nonzero by the Wronskian. Set \(\sigma=-1\) for Dirichlet and \(\sigma=1\) for Neumann. For \(n\) sufficiently large the real ratio \(q_n=\mathcal B J_n(x)/\mathcal B Y_n(x)\) exists. The fixed-\(x\) large-order Bessel formulas and the first-derivative recurrence give
\[
q_n=(\sigma+o(1))\,\frac{\pi (x/2)^{2n}}{n!(n-1)!}\qquad(n\to\infty).
\]
In fact \(J_n'\sim nJ_n/x\), \(Y_n'\sim -nY_n/x\) for fixed \(x>0\). This sign reversal distinguishes the two cases. [Large-order asymptotics](https://dlmf.nist.gov/10.19) · [Derivative recurrences](https://dlmf.nist.gov/10.6)

Uniform control of the singular Bessel factors as \(y\downarrow0\) is needed while the important orders diverge. Put \(D_n=-\pi(y/2)^nY_n(y)/(n-1)!\) for \(n\ge1\). From the \(Y_0\) series in the hard disk proof we get \(D_1=1+O(y^2(1+|\log y|))\) and \(D_2=D_1+(\pi y^2/4)Y_0(y)\). For \(n\ge2\) the recurrence is
\[
D_{n+1}=D_n-\frac{y^2D_{n-1}}{4n(n-1)} .
\]
For \(y\le1/4\) these quantities are positive by the ratio estimates in the hard disk proof. Therefore they are bounded above uniformly, and the sum of successive decreases from \(D_2\) is at most \(Cy^2\) because \(\sum_{n\ge2}1/[n(n-1)]=1\). It follows that
\[
\sup_{n\ge1}|D_n(y)-1|=O\big(y^2(1+|\log y|)\big).
\]

Let \(s=x^2/(2y)\). For all sufficiently large \(n\), the field factor is \((J_n(y)-q_nY_n(y))/(1-iq_n)\). Its singular part \(-q_nY_n(y)/(1-iq_n)\) has the form \(\sigma s^n D_n(y)(1+e_n)/n!\) where \(e_n\to0\) is complex and depends only on \(n,x\). The regular parts have absolute sum \(O(1)\) at small \(y\) by the series bounds on \(J_n\). Each excluded finite order grows at most polynomially in \(1/y\) times \(1+|\log y|\). Consequently, uniformly in \(\theta\),
\[
U=\sigma\Big[\exp(i s e^{i\theta})+\exp(i s e^{-i\theta})\Big]+o(e^s)
\qquad(y\downarrow0).
\]
For the error estimate, the \(D_n-1\) contribution is \(O(y^2(1+|\log y|)e^s)\). Given any \(\varepsilon>0\), all but finitely many \(e_n\) satisfy \(|e_n|<\varepsilon\), contributing at most \(C\varepsilon e^s\). The remaining terms have polynomial growth. The two exponentials sum the angular factors \(2i^n\cos(n\theta)\), with a harmless constant discrepancy at order zero.

If \(\theta=\pm\pi/2+O(y)\), the larger exponential has modulus \(\exp(s|\sin\theta|)=e^s(1+O(y))\), and the smaller has modulus \(o(1)\). Therefore in this region
\[
|U|=\exp\!\left(\frac{x^2}{2y}\right)(1+o(1)).
\]
**What worked.** Scaling by factorials controls the singular factors uniformly in radial position and angular degree. The exponential growth survives a quadratic physical displacement from either transverse ray. **Where it stops.** On oblique rays the leading exponential has size \(e^{s|\sin\theta|}\), and the absolute error \(o(e^s)\) can exceed it. This bound alone gives no off-axis asymptotic there.

## Experiment 2. Rule out a smooth rival wall through the center

Rellich and connectedness identify \(U\) with the rival's field on its entire exterior with the center removed. If the center is outside the closed rival, growth along a transverse radius already contradicts regularity there. Suppose the center belongs to its boundary. If the tangent line is different from the line perpendicular to \(d\), one of the two transverse rays points strictly into the rival exterior. If the tangent is that transverse line, use signed transverse coordinate \(\rho\) and axial coordinate \(z=p\cdot d\). In a neighborhood of zero the boundary is \(z=g(\rho)\) with \(g(0)=g'(0)=0\) and \(|g(\rho)|\le C\rho^2\) by \(C^2\) regularity. Choose the exterior-side sign in \(z=\pm(C+1)\rho^2\), \(\rho>0\). These points are in the rival exterior with polar angle \(\pi/2+O(y)\), after orienting the transverse coordinate. Along either constructed approach the continued field is unbounded. This contradicts continuity of the physical rival field up to its smooth boundary and proves the proposition.

**What worked.** Resolving the tangent case needs quadratic transverse control. Nonremovability at an isolated singularity would by itself give only membership in the closure. **Where it stops.** This forces one interior point at arbitrary \(ka\). A general enclosing smooth wall through other points is still possible under this test.
