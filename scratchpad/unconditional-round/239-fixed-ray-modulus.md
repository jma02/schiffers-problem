# A sharp obstruction to counting the scattered modulus on fixed rays

Fix any integer \(K\ge1\) and any rotation of the grid of \(K\) equally spaced rays. In the normalization \(k=1\), there are formal outgoing Helmholtz fields with all sources inside \(B_A\), for arbitrarily large \(A\), with the following properties.

* Their outgoing coefficient norm is less than one and the exact plane-wave optical identity holds at any prescribed incidence.
* They obey the factorial envelope and the conormal bound before the forcing is estimated absolutely in [the native coefficient argument](191-all-size-planar-list.md). In fact their full high conormal has Fourier coefficient sum smaller than the measured forcing norm.
* **On every ray in the grid**, each of \(|w|^2-1\) and \(\Re(e^{-i\phi}(e^{id_0\cdot x}+w))\) has at least \(c_K A^2\log A\) distinct zeros in a common interval \([2048A,(2048+\eta_K)A]\), where \(0<\eta_K<1\). This holds simultaneously for every real phase \(\phi\), even if it is selected separately on each ray after seeing the data. The same holds after moving the initial radius by a bounded amount.

The logarithm in this radial test can therefore occur in just one inner shell. The fields below have infinite centered expansions. They do not provide matching obstacles. In particular, the two sets of scalar zeros need not coincide. A direction selected from the data or a proof using the closed wall itself remains possible. [Counting connected candidates](236-connected-wall-count.md)

## Two translated sources on each side of a test ray

Write the grid angles as \(\theta_j=\theta_0+2\pi j/K\). Put \(d=A/2\), choose \(0<\delta<\min(\pi/4,\pi/(3K))\), and place sources at angles \(\theta_j\pm\delta\) on the circle of radius \(d\). Each contributes the same positive-order outgoing multipole
\[
       \alpha H_n^{(1)}(|x-y|)e^{in\arg(x-y)}.
\]
At a point \(x=r e^{i\theta_j}\), its own pair has common distance \(D(r)=|r-de^{i\delta}|\) and contributes exactly
\[
 2\alpha H_n^{(1)}(D(r))e^{in\theta_j}\cos(n\psi(r)),\qquad
 \psi(r)=\arctan\frac{d\sin\delta}{r-d\cos\delta}.
\]
At \(r=2048A\) all other sources are strictly farther away. In units of \(A\) these distances are fixed numbers. Choose \(\eta_K>0\) sufficiently small and \(D_*=A C_K\) between the largest own-pair distance and smallest other-pair distance on the entire interval in the statement, with a strict margin proportional to \(A\). For \(K=1\) only the lower inequality is needed. Take
\[
       c=64A,\quad M=\lceil c^2\rceil,\quad N=16M,\quad
       n=K\lfloor\epsilon N\log A/K\rfloor,\qquad
       \alpha=i e^{-in\theta_0}/|H_n^{(1)}(D_*)|.
\]
Here \(\epsilon>0\) is a sufficiently small fixed constant. As \(A\to\infty\), \(n/A^2\to\infty\). Uniformly over the distances under consideration,
\[
 |H_n^{(1)}(x)|\asymp (n-1)!(2/x)^n.                           \tag{1}
\]
Indeed the alternating \(J_n\) series compares it with \((x/2)^n/n!\) when \(x^2/n\) is small. The adjacent-order Wronskian has modulus \(2/(\pi x)\) and \(|H_{n-1}|\le|H_n|\) by Nicholson. The two triangle inequalities consequently bound \(|H_n|\) above and below by \(2/(\pi x[J_{n-1}\mp J_n])\), respectively, proving (1). The same argument applies for \(x\le3A\) at order \(N+O_K(1)\). [Wronskian and coefficient estimates](191-all-size-planar-list.md)

It follows from (1) that throughout this interval the magnitude of the own-pair prefactor grows at least as \((1+\gamma_K)^n\), while the sum from all other pairs decays as \(O_K((1-\gamma_K)^n)\), for some \(0<\gamma_K<1\). The strictly decreasing phase \(\psi\) varies by a fixed positive amount independent of \(A\). There are therefore \(\Omega_K(n)\) successive alternations between a zero of the cosine and a point of unit cosine modulus. A uniformly bounded perturbation of modulus at most \(1/2\) on these rays preserves a distinct crossing of \(|w|=1\) between successive alternations.

Because \(n\) is a multiple of \(K\), the real part of the own-pair prefactor on every ray is \(-2Y_n(D(r))/|H_n^{(1)}(D_*)|\). Throughout this interval \(J_n(D(r))/|H_n^{(1)}(D(r))|=o(1)\) by (1) and the alternating series. Thus the real prefactor is also exponentially large with constant sign. The points where the cosine equals \(+1\) and \(-1\) alternate. Even after adding the unit incident wave, the other pairs and the centered correction below, their real total pressures have opposite signs. This gives the claimed number of distinct real-pressure zeros, including on a prescribed ray transverse to incidence.

## Every real quadrature of the same field

Use the same source sites at two orders \(n,2n\). The construction so far used one reference distance above the entire own-pair interval. Here use two strictly internal reference distances. In the dimensionless log-distance coordinate \(x=\log(D(r)/A)\), choose \(x_c, h>0\) such that \([x_c-3h,x_c+3h]\) lies strictly inside the image of the stated interval. Set \(D_1=Ae^{x_c+2h}\) for order \(n\) and \(D_2=Ae^{x_c+h}\) for order \(2n\). Shrink \(h\) so both reference distances are below the nearest other-pair distance throughout the interval when such a pair is present. Use coefficients
\[
  \alpha_1=i e^{-in\theta_0}/|H_n^{(1)}(D_1)|,\qquad
  \alpha_2=-e^{-2in\theta_0}/|H_{2n}^{(1)}(D_2)|.
\]
All other-pair contributions are exponentially small. The two own-pair prefactor moduli are respectively comparable to \(e^{n(x_c+2h-x)}\) and \(e^{2n(x_c+h-x)}\), and their ratio, second over first, is comparable to \(e^{n(x_c-x)}\).

On \(x_c+5h/4\le x\le x_c+7h/4\) the first prefactor grows exponentially, whereas the second decays exponentially. The modulus crossings there persist. On \(x_c-2h\le x\le x_c-h\) the second prefactor grows exponentially and exceeds the first by an exponentially large factor. By (1) the directions of the first and second prefactors approach the real and imaginary axes, respectively, uniformly on the interval, with fixed sign along each axis. Hence for any \(\phi\) one of the two prefactors has projection onto \(e^{i\phi}\) of at least half its modulus everywhere on its own subinterval. On that subinterval the alternating maxima and minima of its cosine force opposite signs after adding every other term, including the incident plane and centered modes below. Since \(\psi\) has fixed positive variation on each subinterval, every real quadrature has \(\Omega_K(n)\) distinct zeros. All estimates below apply to the superposition by replacing \(n\) by \(2n\) in the upper majorants and decreasing \(\epsilon\) by a constant factor.

## Optical balance and measured forcing

Add to the sum the centered modes
\[
        t H_L^{(1)}(r)\sin(L(\theta-\theta_0))
                    +\lambda H_0^{(1)}(r),\qquad L=K\lfloor N/K\rfloor.
\]
The sine vanishes on every test ray. Choose \(|t|=1/8\), with phase making its optical linear term \(\Re\sum\overline{a_j}b_j\) zero. Here \(a_j\) are the incident regular coefficients and \(a_0=1\). The multipoles have coefficient norm \(O_K(\alpha)\) by Parseval on the far pattern. Their optical linear term is \(o(1)\). For example, the absolute coefficient sum of one translated field is bounded by \(2|\alpha|e^{d/2}\) by the translation formula below, and (1) makes this tend to zero. Thus \(\sum|b_j|^2+\Re\sum\overline{a_j}b_j\) is positive for \(\lambda=0\) and negative for \(\lambda=-1/2\) when \(A\) is large. A real \(\lambda\in[-1/2,0]\) enforces the exact identity. The coefficient norm is then less than one. On all test rays the extra monopole has modulus \(O(A^{-1/2})\), proving the asserted root count.

It remains to check the physical coefficient majorants with their dependence on the actual low orders. For one translated source the coefficient at order \(j\), in absolute value, is \(|\alpha J_{|j-n|}(d)|\). This follows by expanding its far pattern, a constant phase times \(\alpha e^{in\theta}e^{-id\cos(\theta-\arg y)}\); all phases arising from the native Hankel normalization have unit modulus. Write \(s=c/4\), \(u=d/(2s)<1\). The real Bessel bound \(|J_h(d)|\le(d/2)^h/h!\) follows by taking absolute values in Poisson's integral for \(J_h\). Then for all integer \(j\), with \(l=|j|\),
\[
       \frac{l!}{s^l}|\alpha J_{|j-n|}(d)|\le e^{C_K n}.       \tag{2}
\]
To verify it put \(V=|\alpha|n!s^{-n}\le e^{C_K n}\) by (1). For \(j\ge n\) the left side divided by \(V\) is at most \(\binom jn u^{j-n}\le(1-u)^{-n-1}\). For \(0\le j<n\) use \(n!/j!\ge(n/e)^{n-j}\), which follows by averaging the logarithms of the largest \(n-j\) factors of \(n!\). The quotient is at most \((esd/(2n))^{n-j}/(n-j)!\le e^{esd/(2n)}\). For \(j=-l<0\) the left side is at most \(|\alpha|(d/2)^n u^l/n!\), which is bounded by one for large \(A\). This proves (2). [Poisson integral](https://dlmf.nist.gov/10.9.E4) · [Plane-wave expansion](https://dlmf.nist.gov/10.12)

On \(l>N\) only the translated sources contribute. Set \(q_j=2i b_j/(\pi cJ_l(c))\), the comparison-field conormal. Since \(J_l(c)\ge(3/4)(c/2)^l/l!\), (2) for all \(2K\) sources gives
\[
                     \sum_{|j|>N}|q_j|\le e^{C_K' n}.
\]
In contrast, the cutoff forcing \(g=(\Delta\chi)V+2\chi'\partial_rV\) of the native coefficient argument, defined from these very coefficients, obeys
\[
             E=\|g\|_2\ge \exp\{L\log A-O_K(L)\}.               \tag{3}
\]
Indeed the centered outgoing coefficient at \(L\) has modulus at least \(1/32\) for large \(A\), by the negligible far norm of the translated fields. On a fixed middle subinterval of \([2A,3A]\), \(\chi'\ge c_1/A\), \(|\Delta\chi|\le C/A^2\), and \(|H'_L|\ge(L/r-1)|H_L|\) by the derivative recurrence and Nicholson. The radial derivative term therefore dominates both the undifferentiated scattered term and the incident regular coefficient and its derivative, the latter two uniformly bounded by one. The lower bound from (1), Stirling and angular Parseval give (3). The same estimate holds for the low forcing alone.

Taking \(C_K'\epsilon<1/2\) yields \(\sum_{|j|>N}|q_j|< E\) for all sufficiently large \(A\). In particular the conormal estimate \(|q_{\pm l}|\le2^{2M+l+4}E\) holds, and (2) directly gives the absolute factorial estimate of the same native argument since its prefactor is at least \((N/A)^N\). For a grid containing a transverse ray, the real-pressure count forces the analytic row zero-count term in the [transverse-ray estimate](240-transverse-ray.md) to have order at least \(A^2\log A\) on these formal fields. The example distinguishes the numerical coefficient and flux restrictions from the geometric requirement that a native Dirichlet obstacle generate the outgoing wave.
