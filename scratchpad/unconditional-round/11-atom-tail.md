# A translated reporting circle can make a returning channel approach one atom

Fix \(k>0\) and a real direction \(e\) in the plane. There are two concentric sound-soft disks for which the simultaneous space \(W\) has complex dimension three. They are distinguished by every individual plane wave. Nevertheless, as the center of the enclosing circle recedes along \(e\), their wall-compatible incoming data approach \(\delta_e\) **strongly in every \(H^{-s}(S^1)\) with \(s>1/2\)**. These are all the Hilbert Sobolev orders containing a point mass. The statement concerns the angular coefficients after division by the nonzero radial factors in the common-sphere test. [Normalization on an enclosing sphere](common-sphere-test.md)

## Three channels on actual walls

Use the reference annulus \(a<r<1\). For angular order \(m\), let \(\lambda_{m,j}(a)\) denote its \(j\)-th radial Dirichlet eigenvalue. Multiplying the radial function by \(\sqrt r\) gives the interval operator

\[
    -\partial_r^2+(m^2-1/4)/r^2.
\]

At \(a=1/4\), interval comparison gives \(\lambda_{0,2}\le (8\pi/3)^2<81-1/4\le\lambda_{9,1}\). At \(a=3/4\), the bounds are \(\lambda_{0,2}\ge64\pi^2-4/9\) and \(\lambda_{9,1}\le16\pi^2+(81-1/4)16/9\), which reverse the order. Continuity on this compact interval gives a crossing at \(\lambda_*>0\). At the crossing the first radial levels are strictly increasing with angular order by comparison of the potentials. Every second radial level of positive angular order exceeds \(\lambda_{0,2}\), and all subsequent levels are larger. The eigenspace thus has exactly the three angular factors \(1,\cos9\theta,\sin9\theta\). Dilate both radii by \(\sqrt{\lambda_*}/k\).

Each real radial eigenfunction is a real combination of \(J_m\) and \(Y_m\), with nonzero incoming Hankel coefficient. Extend it radially outside the inner circle. It already vanishes on the outer circle, so its restrictions give a common wall-compatible pair. Subtracting the corresponding nonzero multiple of the regular \(J_m\) mode leaves only the outgoing Hankel mode. Thus the incoming densities of these three fields span

\[
   A=\operatorname{span}_{\mathbb C}\{1,\cos9\theta,\sin9\theta\}
\]

with respect to \(d\sigma=d\theta/(2\pi)\). Restriction into the annular eigenspace is injective by unique continuation, so this is the full space. No plane can match, since every density in \(A\) is smooth. These are native Dirichlet fields on each exterior and all three real modes satisfy both walls.

## Strong approximation at a moving center

Rotate coordinates to \(e=(1,0)\). With center \(z=te/k\), \(t>0\), the same incoming field written in \(x-z\) coordinates acquires the multiplier \(e^{it\cos\theta}\). The outgoing part stays outgoing. Take a reporting radius greater than \(|z|+\sqrt{\lambda_*}/k\), so it encloses both disks. The full space of normalized incoming data at this center is \(e^{it\cos\theta}A\). The plane at \(e\) acquires the scalar \(e^{it}\), which we may remove from both sides when testing membership in a linear space.

Write \(c_t=\sqrt{2\pi t}\,e^{-it+i\pi/4}/2\). One member of the translated space is the density

\[
             g_t(\theta)=c_t e^{it\cos\theta}(1+\cos9\theta).
\]

For each fixed Fourier index \(m\), the phase \(t\cos\theta\) has two stationary points. The amplitude \(1+\cos9\theta\) equals \(2\) at zero and vanishes at \(\pi\). Consequently \(\widehat g_t(m)=\int e^{-im\theta}g_t\,d\sigma\to1=\widehat{\delta_e}(m)\). One can also read this directly from the fixed-order Bessel asymptotic for \(i^mJ_m(t)\). Averaging its orders \(m-9\) and \(m+9\) preserves the contribution at zero and reverses the sign of the contribution at \(\pi\). [Jacobi–Anger expansion](https://dlmf.nist.gov/10.12) · [Hankel asymptotics](https://dlmf.nist.gov/10.17)

For \(|m|\le t/2\), the phases \(\cos\theta-(m/t)\theta\) have uniformly separated, nondegenerate stationary points, giving \(|\widehat g_t(m)|\le C\). For the bound, remove intervals of length \(O(t^{-1/2})\) about the stationary points. On the remaining finitely many monotonicity intervals the absolute phase derivative is at least \(c t^{-1/2}\), so integration by parts bounds the integral there by \(O(t^{-1/2})\) before multiplying by \(c_t\). Dominated convergence now applies to the squared Fourier differences with weights \((1+m^2)^{-s}\) over \(|m|\le t/2\). For \(|m|>t/2\), Parseval and \(\|g_t\|_2^2=3\pi t/4\) give a weighted squared norm \(O(t^{1-2s})\), and the point mass has a tail of the same order. This proves the asserted strong convergence for every \(s>1/2\).

## Cost and scope

This approximation requires a growing incident amplitude. In fact \(\|g_t\|_{L^1(d\sigma)}=\sqrt{2\pi t}/2\). Its order is necessary even for matching the constant moment. Stationary phase and finite dimensionality give

\[
  \left|\int e^{it\cos\theta}p(\theta)\,d\sigma\right|
      \le C t^{-1/2}\|p\|_{L^1(d\sigma)},\qquad p\in A,\quad t\ge1.
\]

The reporting radii also grow. For every fixed center the translated densities remain smooth, their Fourier coefficients tend to zero, and their finite-dimensional span is closed in each of these Sobolev spaces. The distance from a single atom is then strictly positive. The construction rules out a positive lower bound uniform over reporting centers even for a fixed pair of physical walls, and even when the norm retains the whole angular tail. An exact exclusion theorem for an arbitrary pair would require a further constraint at a fixed center or a suitable choice of center. No such constraint follows from the moving-circle limit.

## Higher dimensions

The same obstruction holds for concentric balls in each \(n\ge3\). Write \(p=n-1\). The radial interval potential for degree \(m\) is \(((m+(n-2)/2)^2-1/4)/r^2\). At \(a=1/2\) choose an odd \(m\) sufficiently large that its ground level exceeds the second radial level of degree zero. As \(a\uparrow1\) the first and second interval eigenvalues differ by \(3\pi^2/(1-a)^2\), whereas both fixed angular potentials remain uniformly bounded. The two levels therefore cross. The same strict comparisons show that only the radial mode and the whole degree-\(m\) harmonic space return. After dilation this gives a pair at the prescribed \(k\).

Take \(Z_m\) to be the real zonal harmonic about \(e\) with \(Z_m(e)=1\). It has \(Z_m(-e)=-1\). For probability surface measure use

\[
g_t(\omega)=\frac{|S^p|}{2}\left(\frac{t}{2\pi}\right)^{p/2}
                  e^{-it+i\pi p/4}\,e^{it\omega\cdot e}(1+Z_m(\omega)).
\]

Stationary phase at the two poles gives distributional convergence to \(\delta_e\), with zero leading term at the negative pole. To see strong convergence in \(H^{-s}(S^p)\), \(s>p/2\), localize by a finite smooth partition in coordinate charts. In small charts around the poles the phase has definite Hessian. The local Fourier transforms are uniformly bounded for \(|\xi|\le c t\), by stationary phase for the phase with the linear perturbation \(-(\xi/t)\cdot x\). On charts separated from the poles, choose \(c>0\) small enough that this perturbed phase has uniformly nonzero gradient and integrate by parts. In all charts dominated convergence applies on \(|\xi|\le ct\) since \((1+|\xi|^2)^{-s}\) is integrable. On \(|\xi|>ct\) the localized density has squared \(L^2\) norm \(O(t^p)\), so its weighted Fourier tail is \(O(t^{p-2s})\), as is the tail of the localized atom. This proves strong convergence throughout the Sobolev range containing \(\delta_e\) in each dimension.
