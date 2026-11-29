# Consecutive high dipole roots in the Poisson continuation

Fix \(k=1\). Let \(a=j_{1,N}\), \(b=j_{1,N+1}\), and use the plane-wave Poisson path and mean-zero inner wall convention of the [two-circle calculation](from-two-bessel-zero-circles-to-one-plane-wave.md). Denote its formally matched inner wall by \(a+h_N(t,\theta)\) and its outer wall by \(a+h_N+\pi+a^{-2}D_N(t,\theta)\). Both are formal at \(t=0\). For each fixed Taylor order, as \(N\to\infty\), the coefficients of \(h_N,D_N\) converge to the coefficients of the following functions:
\[
 h=-\frac{4t(1+t^2)\sin\theta+t^2\sin 2\theta}{1+4t^2+t^4},
 \qquad
 D=-\frac\pi2\left[\operatorname{Re}\frac{F''}{F}
                          +\frac14-(h')^2\right],
 \qquad F=e^{i(\theta-h)}P_t(\theta+\pi),
 \tag{1}
\]
where primes differentiate \(\theta\), and \(P_t(\alpha)=(1-t^2)/(1-2t\cos\alpha+t^2)\). In particular, no Taylor bound uniform over arbitrarily high pairs can give a disk of convergence with radius exceeding \(\sqrt{2-\sqrt3}=0.517638\ldots\). This is a statement about the branch expanded at \(t=0\). The first expression is regular on the real interval \([0,1]\). The argument does not exclude continuation by recentering at intermediate real parameters or convergence to \(1\) for any particular finite pair of roots.

## Finite-jet radial propagation

For a fixed jet order \(s\), impose the inner trace through order \(s\) for arbitrary specified height coefficients of angular degree at most their order. At order \(p\) this just subtracts the known trace Fourier coefficient in each outgoing mode \(m\in[1-p,1+p]\), with the outgoing basis normalized at \(r=a\). No inverse propagation or small denominator occurs at this step. Put \(x=r-a\) and multiply the total field by \(\sqrt r\) and a spatially constant nonzero phase and scale, chosen to normalize the limiting dipole slope to \(e^{i\theta}\). The transformed field satisfies exactly
\[
 w_{xx}+w=-(a+x)^{-2}(\partial_\theta^2+1/4)w .
\]

On every fixed interval of \(x\), the incoming and outgoing normalized Hankel modes tend with all fixed derivatives to their exponentials \(e^{-ix},e^{ix}\), after their constant phases have been extracted. There are only finitely many modes and derivatives in a fixed jet. The incoming angular profile is proportional to \(e^{i\theta}P_t(\theta+\pi)\): the multiplier \(i^{|m|}\) of the incident Bessel factor combines with its incoming Hankel phase to give \((-1)^m\) times a common constant. The factor \(e^{-ia}\) is part of the common normalization. Imposing the real inner wall at \(x=h\) then fixes the outgoing coefficient. The leading field is
\[
                   w_0(x,\theta)=F(\theta)\sin(x-h(\theta)).
\]
These finite-order limits also hold with derivatives in the finitely many input height coefficients on bounded sets. Indeed the recursive inner cancellation, evaluation at the displaced wall and differentiation are all finite sums and products in those coefficients, with convergent Hankel factors. [NIST DLMF, fixed-order Hankel expansions](https://dlmf.nist.gov/10.17)

Consider the outer trace at \(x=h+\pi+D/a^2\) for bounded formal coefficients of \(h,D\), starting at \(h(0)=0\) and \(D_N(0)=a^2(b-a-\pi)\to3\pi/8\). The last limit follows from the large-zero expansion for \(J_1\). In Duhamel's formula along a radial line, the term \(w_x(h)\sin\pi\) vanishes exactly. After multiplying the trace by \(a^2\) the limit is therefore
\[
 -FD-\int_0^\pi\sin v\,
        [(\partial_\theta^2+1/4)w_0](h+v,\theta)\,dv
   = -FD-\frac{\pi}{2}\left[F''+(1/4-(h')^2)F\right].       \tag{2}
\]
The angular derivatives inside the integral are taken at fixed \(x\) before substitution. The terms containing \(\cos v\) integrate to zero. This computation uses finite Taylor substitution about \(h=0\) and the uniform fixed-order mode bounds on a bounded \(x\)-interval. The coefficients of the scaled residual map therefore converge along with their derivatives in the finite input coordinates. [NIST DLMF, McMahon's expansion](https://dlmf.nist.gov/10.21.vi)

To justify that the matched jet coordinates actually stay bounded, use the finite linear system at each order. Divide the limiting residual (2) by \(-F\), an invertible formal multiplier since \(F(0)=e^{i\theta}\). For the finite-\(N\) residual use the same formal multiplier calculated from the input heights. At base order the limiting residual is zero. At every higher order omit the constant imaginary component, keeping all real components and the nonconstant imaginary ones. Linearization of the resulting equations in a new coefficient \(h_s,D_s\) at the base has imaginary part \(-\pi h_s''/2\), invertible on mean-zero real trigonometric polynomials of degree at most \(s\). Its real part has unit coefficient on \(D_s\). The bounded inverse of this fixed finite-dimensional triangular system persists at large \(N\). Induction now gives convergence of the exact matched coefficients to the solution of the limiting equations. One may use the existing finite-\(N\) flux identity for the omitted equation, or simply start from the already constructed matched finite jet, which necessarily solves the projected equations. Fourier support after multiplication by \(1/F\) is at most \(s\) through order \(s\), as follows by the same mode addition as in the original jet construction.

The imaginary part of (2) vanishes precisely when \((|F|^2(\arg F)')'=0\) near \(t=0\) for real \(t\). With \(P=P_t(\theta+\pi)\), this gives \(P^2(1-h')=\langle P^{-2}\rangle^{-1}\), where \(\langle\cdot\rangle\) is the angular average. Integration with \(\langle h\rangle=0\) gives the first formula in (1). The real part gives the second. At \(t=0\) it gives \(D=3\pi/8\), agreeing with the root spacing. The limiting sine-two Fourier coefficient has numerator proportional to \(t^2\), so its nearest denominator roots \(t=\pm i\sqrt{2-\sqrt3}\) are genuine poles. Any high-index uniform majorant on a larger disk would pass to every limiting coefficient and contradict these poles.

## Why the endpoint requires a different scale

At the incoming peak \(\theta=\pi\), \(P''/P=-2t/(1-t)^2\), while \(h'\) and \(1-h'\) stay bounded. Hence \(D(t,\pi)=\pi t/(1-t)^2+O(1)\) as \(t\uparrow1\). The predicted correction \(D/a^2\) grows to order one on the scale \(a(1-t)\asymp1\). This diagnoses breakdown of the expansion; the finite-jet limit supplies no uniform asymptotic beyond it.

There is an independent necessity on the same scale. On the undeformed reference circle the squared Fourier masses of a unit plane wave are \(J_m(a)^2\), with total one. Parseval applied to the first and second angular derivatives gives second moment \(a^2/2\) and fourth moment \(3a^4/8+a^2/2\). Cauchy–Schwarz on \(|m|>a/2\) gives
\[
       \sum_{|m|>a/2}J_m(a)^2\ \ge\ (6+8/a^2)^{-1}.
\]
Therefore the angular RMS difference of the incident plane and its Poisson approximation is at least \((1-t^{a/2-1})/\sqrt{6+8/a^2}\) for \(a>2\). Convergence on the growing reference circles requires \(a(1-t)\to0\). The high-index limit also loses compactness of the obstacles at fixed physical frequency. Rescaling to fix their diameters sends the wavenumber to infinity and shrinks their relative wall separation to zero.

For a direct check of the apparent low-mode loss, put \(Z_m=H_{|m|}^{(1)}(b)/H_{|m|}^{(1)}(a)\). At fixed integer \(m\ge1\), the Hankel phase correction \((4m^2-1)/(8r)\) and the \(J_1\) root spacing give
\[
 |Z_{m+1}-\overline{Z_{m-1}}|\sim \pi m^2/a^2,\qquad
 |J_1'(a)|\sim\sqrt{2/(\pi a)} .
\]
At \(m=1\), the inverse pivot on absolute trace errors already grows like \(a^{5/2}/\sqrt{2\pi}\). The particular Poisson forcing cancels most of this loss, as the bounded first-order wall shift in (1) confirms.

## Direct numerical check through eight orders

Finite-index coefficients were computed from the exact inner-trace Hankel cancellation and the two outer equations for each pair of angular sidebands. Each Taylor residual used ordinary radial derivatives of \(J_m,H_m^{(1)}\) and a 48-node angular FFT through order eight. The limiting angular profiles are single sine modes (order one or two), so their supremum norms in this table are exact. For the finite profiles these are 48-point sample maxima.

| Root index | \(s=1\) | \(s=2\) | \(s=3\) | \(s=4\) | \(s=5\) | \(s=6\) | \(s=7\) | \(s=8\) |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 10 | 3.9921 | 1.0318 | 11.9135 | 4.3066 | 43.3816 | 15.7787 | 161.0048 | 63.3993 |
| 100 | 3.9999 | 0.9998 | 11.9990 | 4.0224 | 43.9920 | 15.0101 | 163.9489 | 55.9728 |
| 300 | 4.0000 | 1.0000 | 11.9999 | 4.0078 | 43.9991 | 15.0054 | 163.9943 | 56.0012 |
| Limit | 4 | 1 | 12 | 4 | 44 | 15 | 164 | 56 |
