# A length-1.8 sound-soft segment gives \(S>0.75\) at grazing incidence

Normalize \(k=1\). The prescribed incident plane is \(e^{ix}\). The segment \([-a,a]\times\{0\}\) with \(a=9/10\) has full outgoing norm \(S>3/4\) in the circular Fourier convention of note 203. Translating it along the horizontal axis preserves this norm. This supplies the physical scattering input for the smooth axial obstacles of minimum enclosing radius 2.23. [Spectral obstruction](229-native-capacity.md) · [Rational verifier](229-axial-screen.py)

Use \(x=a\cos t\), \(0\le t\le\pi\), and probability measure \(dt/\pi\). Let \(T\) be the integral operator with kernel \(H_0^{(1)}(a|\cos t-\cos s|)\) and these weights. Put \(v=a^2/2\). Both real and imaginary parts of \(T\) commute with the Neumann angular operator \(L=-\partial_t^2+v\cos 2t\). Indeed their kernels satisfy \(L_tK=L_sK\). On putting \(x=\cos t\), \(y=\cos s\), the difference reduces to \((x+y)((x-y)K''+K'+a^2(x-y)K)\), zero by the Bessel equation. For the logarithmic part this holds in distributions across \(x=y\) because \((x-y)K'\) is continuous there. Equivalently on the even periodic extension use the logarithmic factorization of \(\cos t-\cos s\) into sines of \((t+s)/2\) and \((t-s)/2\). Each logarithm is a one-variable distribution with locally integrable primitive and smooth coefficients. At their crossings the Bessel series has the sum of these two logarithms times a smooth multiplier and no point source. Even reflection gives the Neumann conditions. The angular ground state is simple, positive and symmetric about \(\pi/2\). Normalize it as \(\|e\|_2=1\). Thus \(Te=h e\) for a complex scalar \(h\), and the real and imaginary kernel eigenvalues are respectively \(\Re h,\Im h\).

For a line source \(\mu\), take its outgoing potential with kernel \(H_0^{(1)}\), absorbing the usual factor \(i/4\) into the source. Write \(F_\mu(\hat x)=\int e^{-i\hat x\cdot y}\,d\mu(y)\), interpreted by duality. Its squared norm in normalized observation angle is the squared norm of the outgoing coefficients, by the outgoing Hankel asymptotic and Parseval. Let \(\sigma\) be the pushforward of \(e(t)\,dt/\pi\) onto the segment. This is an admissible finite-energy test source. Its physical line density has at most inverse-square-root endpoint singularities and lies in \(H^{-1/2}\), for example by the finite integral of the logarithmic kernel against the product of the arcsine measures. If \(\mu\) is the physical sound-soft source, the screen trace equation tested against \(\sigma\) and the symmetry of the single layer yield
\[
 h\langle\mu,e\rangle=-p,\qquad
 p=\int_0^\pi \exp(ia\cos t)e(t)\,\frac{dt}{\pi}.
\]
Here the \(e\) tested against \(\mu\) is \(e(\arccos(x/a))\). This is smooth up to both endpoints by the even reflection of the smooth angular eigenfunction. Averaging the two source plane-wave factors in observation angle gives the \(J_0\) kernel, hence
\[
 \|F_\sigma\|^2=\Re h,\qquad
 (F_\mu,F_\sigma)=(\Re h)\langle\mu,e\rangle,\qquad
 S^2\ge |p|^2\frac{\Re h}{|h|^2}.
\]
All pairings extend from smooth densities by single-layer continuity. [Chandler-Wilde and Hewett, planar sound-soft screen integral equation](https://arxiv.org/abs/1407.6863)

## Certified bounds on the ground channel

Use the trial \(g=(1-\alpha\cos 2t)/\sqrt{1+\alpha^2/2}\), \(\alpha=v/4\), and \(\mu_0=-\alpha v/2\). The residual \((L-\mu_0)g\) has only a second and a fourth cosine. On the symmetric subspace \(f(t)=f(\pi-t)\), every eigenvalue above the ground is at least \(4-v\) by min–max. Consequently the squared norm \(\epsilon^2\) of the part of \(g\) perpendicular to \(e\) satisfies
\[
 \epsilon^2\le
 \frac{\mu_0^2\alpha^2+(v\alpha/2)^2}
 {2(1+\alpha^2/2)(4-v-\mu_0)^2}<175^{-2}.
\]
Both functions are positive, so \(\|e-g\|_2\le\sqrt2\epsilon<0.01\). For either commuting real kernel \(A\), its ground eigenvalue and \((g,Ag)\) differ by at most \(2\|A\|\epsilon^2\). The real kernel has norm at most one. The imaginary kernel has norm below four by the Schur test. In fact \(|J_0(z)|\le1\), the row integral of \(-\log(a|\cos t-\cos s|/2)\) is \(\log(4/a)<2\), and the remaining harmonic-number series has absolute sum bounded by \(\sum_{l\ge1} l/l!<3\). The factor on the \(Y_0\) expansion is \(2/\pi\), and \(0<\gamma<1\). [Bessel expansions](https://dlmf.nist.gov/10.8.E2)

The necessary two-variable moments require only rational arithmetic and logarithms of rational constants. Write \(x=\cos t\), \(y=\cos s\). In the quadratic forms on \(g\), expand \(J_0(a|x-y|)\) and the harmonic-number correction to \(Y_0\) through index seven. For the logarithmic term use the integrated Fourier series
\[
 -\log|x-y|=\log 2+2\sum_{n\ge1}\frac{\cos(nt)\cos(ns)}{n}.
\]
Against each polynomial only finitely many terms remain. The identity follows from the sine factorization and the cosine series of \(-\log|2\sin(t/2)|\), with Abel limiting if desired. All polynomial moments follow from the binomial expansion of \(\cos^j t\). The uniform \(J_0\) and harmonic correction tails at \(z\le1.8\) cost less than \(10^{-8}\) apiece, before the integrable logarithmic weight. An absolute allowance \(10^{-6}\) for each integrated series includes them. The plane projection uses the even cosine Taylor polynomial through degree 14. The verified bounds are
\[
 .82<\Re h<.83,\qquad -.49<\Im h<-.47,\qquad |p|>.80 .
\]
Finally \(.80^2(.82)/(.83^2+.49^2)>(3/4)^2\). Only the ground angular channel enters this lower bound. All other channels can add outgoing energy.
