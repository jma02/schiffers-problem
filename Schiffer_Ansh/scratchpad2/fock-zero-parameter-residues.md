# A positive Airy residue sum at the grazing point

For the normalization of the Fock integral in Domínguez, Graham and Smyshlyaev, the leading transition factor at the exact grazing point satisfies
\[
 \Psi(0)=2\pi i e^{-2\pi i/3}\,S,\qquad
 S=\sum_{j=1}^\infty\frac{1}{\operatorname{Ai}'(-a_j)}
 \ \ge\ \frac1{\operatorname{Ai}'(-a_1)}
          +\frac1{\operatorname{Ai}'(-a_2)}>0 .
\]
Here \(0<a_1<a_2<\cdots\) label the negative zeros of the Airy function. This gives a lower bound involving only the first two zeros. [Fock integral, equation (5.3) and Figure 2](https://api.newton.ac.uk/website/v0/events/preprints/NI07004#page=16)

Put \(t=e^{2\pi i/3}z\) in the defining integral. The new contour goes from angle \(-\pi/3-\theta\) into the origin and leaves at angle \(2\pi/3\). The reciprocal of \(\operatorname{Ai}\) decays exponentially inside the two sectors \(\pi/3<|\arg t|<\pi\). Deforming the two rays to the upward imaginary axis crosses no zero. [Sector asymptotics](https://dlmf.nist.gov/9.7.E5)

The real canonical product gives, for real \(x\) with \(\operatorname{Ai}(x)\ne0\),
\[
 \frac{|\operatorname{Ai}(x+iy)|}{|\operatorname{Ai}(x)|}
   =\prod_{j\ge1}\left(1+\frac{y^2}{(x+a_j)^2}\right)^{1/2}.
\]
Indeed this entire function has order \(3/2\) and only the indicated real zeros. Its genus-one Hadamard factorization has an exponential with real linear coefficient, as seen by differentiating its logarithm at the origin. All exponential factors therefore cancel in this modulus ratio. [Airy zeros](https://dlmf.nist.gov/9.9) · [Airy order and zeros](https://lubinsky.math.gatech.edu/Research%20papers/SloanfestVolumeApril28CorrectedRohrsVn.pdf#page=5)

Choose \(R\to\infty\) with \(2R^{3/2}/3+\pi/4=\pi(j+1/2)\). The real oscillatory Airy asymptotic gives \(|\operatorname{Ai}(-R)|\ge cR^{-1/4}\) and two neighboring zeros at distances at most \(CR^{-1/2}\) from \(-R\). For the latter assertion evaluate at the two adjacent sine extrema, where the eventual signs are opposite to the sign at \(-R\). The two factors at these zeros imply
\[
 \int_{-\infty}^{\infty}\frac{dy}{|\operatorname{Ai}(-R+iy)|}
 \le C R^{1/4}\int_{-\infty}^{\infty}\frac{dy}{1+cR y^2}
 = O(R^{-1/4}).
\]
For each fixed \(R\) the horizontal sides of the contour between the imaginary axis and \(\Re t=-R\) vanish as their heights go to infinity, by the sector asymptotic. Moving \(R\) along the selected sequence now gives the stated residue formula. [Real oscillatory asymptotic](https://dlmf.nist.gov/9.7.E9)

The residues alternate in sign, starting positive. Set \(h(x)=\operatorname{Ai}(-x)\). Its equation \(h''=-xh\) gives \((h'^2+x h^2)'=h^2\), so \(|h'(a_j)|\) increases strictly. At the zeros it tends to infinity by the real Airy derivative asymptotic. The alternating series therefore converges and is bounded below by its first two terms. [Airy derivative](https://dlmf.nist.gov/9.7.E10)

**What worked.** On each left vertical line, two real zeros control the whole complex integral. The ODE gives strict positivity after grouping consecutive residues. The argument certifies the leading factor on a neighborhood of the zero Fock parameter by continuity. It gives no bound on the size of that neighborhood.
