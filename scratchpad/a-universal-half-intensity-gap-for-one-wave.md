# A universal half-intensity excess for one plane wave

Let \(p(x)=e^{ikd\cdot x}\), with \(k>0\) and \(|d|=1\). Suppose \(C\) is a nonempty bounded open set, \(U\in H^1_0(C;\mathbb C)\) solves \(-\Delta U=k^2U\) weakly there, and \(w=U-p\). Then
\[
             \int_C (|w|^2-\tfrac12)_+\,dx>\frac{|C|}{72}.
\]
The coefficient is independent of dimension, multiplicity, chamber geometry and incidence direction. In a physical bounded traveling-wave chamber, the two independent real quadratures give \(|C|\ge 2v_k\), where \(v_k\) is the volume of a first-resonant ball. Each such chamber therefore costs more than \(v_k/36\) in the candidate's half-intensity excess. [Scattered energy and chamber counting](scattered-energy-cost-of-a-finite-list-split.md)

## A first-order residual

Use \(\mathbb E\) for integration over \(C\) divided by \(|C|\). Put
\[
 q=\bar p U-\tfrac12,\qquad I=|w|^2=|q-\tfrac12|^2,\qquad
 m=\mathbb E I-\tfrac12,\qquad b=\mathbb E(I-\tfrac12)_+ .
\]
The function \(q+1/2\) has zero Dirichlet trace in the variational sense. The exact identity
\[
 \mathbb E\bigl(|\partial_d q+2ikq|^2+|\nabla_\perp q|^2\bigr)=2k^2m
\]
implies \(0\le m\le b\). To check it, the first term is the squared norm of \(\partial_d U+ik(U-p)\). Integration by parts gives \(\int_C\partial_d U\,\bar p=ik\int_C U\bar p\). The imaginary part of the weak eigenfunction identity tested against \((d\cdot x)U\) gives \(\operatorname{Im}\int_C\bar U\,\partial_d U=0\). Expand the two squares and use \(\int_C|\nabla U|^2=k^2\int_C|U|^2\).

For every real 1-Lipschitz function \(f\) on \(\mathbb C\) and every \(|\theta|\le\pi\), it follows that
\[
 \left|\mathbb E f(e^{i\theta}q)-\mathbb E f(q)\right|
       \le |\theta|\sqrt{m/2}.
\]
Indeed, for smooth \(f\), \(f(e^{i\theta}q)-f(-e^{i\theta}/2)\) belongs to \(H^1_0(C)\), so its integrated directional derivative vanishes. The angular derivative of \(\mathbb E f(e^{i\theta}q)\) thus equals the expectation of the real differential \(Df(e^{i\theta}q)\) applied to \(e^{i\theta}(\partial_d q+2ikq)/(2k)\). Its magnitude is at most \(\sqrt{m/2}\) by Cauchy–Schwarz. Smoothing a Lipschitz function by convolution preserves the Lipschitz bound and gives the general case. Averaging over \([-\pi,\pi]\) costs at most \(\pi\sqrt{m}/(2\sqrt 2)\).

## Rotating a circle centered away from the origin

Choose \(t=1/\sqrt 2\) and \(f(q)=\big||q-1/2|-t\big|\). On \(I\ge t^2\), the denominator \(\sqrt I+t\) in \(f=|I-t^2|/(\sqrt I+t)\) is at least \(2t\). On the remaining set it is at least \(t\). The positive and negative parts of \(I-t^2\) have means \(b\) and \(b-m\), respectively, so
\[
                   \mathbb E f(q)\le (3b/2-m)/t.
\]
For a point of modulus \(r\), let \(D_\theta=|r e^{i\theta}-1/2|\) and let angular brackets denote the uniform angular mean. Jensen's inequality implies
\[
 \langle |D_\theta-t|\rangle\ge t-\sqrt{r^2+1/4}.
\]
Pairing opposite angles gives a second estimate. Since \(D_\theta+D_{\theta+\pi}\le2\sqrt{r^2+1/4}\) and \(|D_\theta^2-D_{\theta+\pi}^2|=2r|\cos\theta|\),
\[
 \langle |D_\theta-t|\rangle
 \ge \tfrac12\langle |D_\theta-D_{\theta+\pi}|\rangle
 \ge\frac{r}{\pi\sqrt{r^2+1/4}}.
\]
For \(r\le1/4\) the first bound is at least \(1/\sqrt2-\sqrt5/4>1/(\pi\sqrt5)\). For \(r\ge1/4\) the second bound is at least \(1/(\pi\sqrt5)\). Applying the angular-mean inequality to the law of \(q\) yields
\[
 \frac{1}{\pi\sqrt5}\le\frac{3b/2-m}{t}+\frac{\pi\sqrt m}{2\sqrt2}.
\]
If \(b\le1/72\), the right side increases with \(m\in[0,b]\), since \(\sqrt b<\pi/8\). At \(m=b\) it is at most \(1/(72\sqrt2)+\pi/24<1/(\pi\sqrt5)\), a contradiction.

The same estimate works above half intensity. For \(0\le\delta<1/72\), the pointwise inequality \((I-1/2-\delta)_+\ge (I-1/2)_+-\delta\) gives an excess strictly greater than \((1/72-\delta)|C|\). For instance, a threshold of \(0.51\) still costs more than \(7|C|/1800\). These are integrated intensities. The proof allows a portion of the excess to come from a field of large amplitude.
